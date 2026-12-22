"""Full-process HPOP trajectory reconstructions for all 9 Apollo crewed lunar missions.

Historical parameters (epochs, masses, engine thrusts, parking/lunar orbits,
entry interface conditions) are grounded in NASA SP-2000-4029 ("Apollo by the Numbers").
"""

from __future__ import annotations

from dataclasses import dataclass
import math
import numpy as np
from scipy.optimize import least_squares

from .constants import GM_EARTH, GM_MOON, R_EARTH, R_MOON, SECONDS_PER_DAY
from .elements import coe_to_rv, rv_to_coe
from .forces import ForceModelConfig, HPOPForceModel, SpacecraftConfig
from .missions import (
    MissionResult,
    SpacecraftBranch,
    _execute_lunar_powered_ascent,
    _execute_lunar_powered_descent,
    _propagate_n_lunar_revs_to_perilune,
    _propagate_to_next_apolune,
)
from .propagator import HPOPPropagator, ManeuverRecord, PropagationSegment, trim_segment_before_epoch
from .targeting import (
    _make_fast_propagator,
    propagate_to_perilune,
    shoot_direct_lunar_arrival,
    shoot_free_return,
)
from .time_frames import jd_tdb_to_utc_iso, utc_to_jd_tdb, vnb_frame

LB_TO_KG = 0.45359237
LBF_TO_N = 4.4482216152605
NMI_TO_KM = 1.852
FT_TO_KM = 0.0003048

SPS_THRUST_N = 20500.0 * LBF_TO_N   # 91,188.5 N (AJ10-137)
SPS_ISP_S = 314.5
J2_ISP_S = 424.0
LMDE_THRUST_N = 9870.0 * LBF_TO_N   # 43,904.0 N (TRW LMDE)
LMDE_ISP_S = 311.0
APS_THRUST_N = 3500.0 * LBF_TO_N    # 15,568.8 N (Bell LMAE Ascent Engine)
APS_ISP_S = 311.0
EI_ALT_KM = 121.92                  # 400,000 ft Entry Interface

_APOLLO_BRANCH_META: dict[str, dict] = {
    "APOLLO_10": {"lm_name": "Snoopy (LM-4)", "site": "15.6 km Low-Pass Dress Rehearsal", "landing": False, "surface_h": 0.0, "impact": False},
    "APOLLO_11": {"lm_name": "Eagle (LM-5)", "site": "Mare Tranquillitatis", "landing": True, "surface_h": 21.60, "impact": False},
    "APOLLO_12": {"lm_name": "Intrepid (LM-6)", "site": "Oceanus Procellarum", "landing": True, "surface_h": 31.52, "impact": True},
    "APOLLO_14": {"lm_name": "Antares (LM-8)", "site": "Fra Mauro", "landing": True, "surface_h": 33.51, "impact": True},
    "APOLLO_15": {
        "lm_name": "Falcon (LM-10)", "site": "Hadley-Apennine", "landing": True, "surface_h": 66.91, "impact": True,
        "subsat": ("pfs1", "阿波罗15号环月子卫星 (PFS-1)", "Apollo 15 Subsatellite (PFS-1)"),
    },
    "APOLLO_16": {
        "lm_name": "Orion (LM-11)", "site": "Descartes Highlands", "landing": True, "surface_h": 71.03, "impact": True,
        "subsat": ("pfs2", "阿波罗16号环月子卫星 (PFS-2)", "Apollo 16 Subsatellite (PFS-2)"),
    },
    "APOLLO_17": {"lm_name": "Challenger (LM-12)", "site": "Taurus-Littrow", "landing": True, "surface_h": 74.99, "impact": True},
}


def _build_apollo_branches(
    spec: ApolloMissionSpec,
    ephem,
    eg,
    mg,
    seg_stay: PropagationSegment,
) -> list[SpacecraftBranch]:
    """Generate Lunar Module (lm_ops) and subsatellite (pfs1/pfs2) branches from CSM lunar orbit."""
    meta = _APOLLO_BRANCH_META.get(spec.mission_id)
    if meta is None or len(seg_stay.jd_tdb) < 4:
        return []

    branches: list[SpacecraftBranch] = []
    cfg_full = ForceModelConfig(earth_degree=8, moon_degree=8, adaptive_harmonics=True)
    cfg_fast = ForceModelConfig(earth_degree=0, moon_degree=4, adaptive_harmonics=False, use_srp=False, use_drag=False, use_relativity=False)

    # 1. Lunar Module (lm_ops) branch
    stay_span_d = float(seg_stay.final_jd - seg_stay.jd_tdb[0])
    jd_sep_tgt = float(seg_stay.jd_tdb[0]) + min(0.25, 0.15 * stay_span_d)
    idx_sep = int(np.argmin(np.abs(seg_stay.jd_tdb - jd_sep_tgt)))
    jd_sep = float(seg_stay.jd_tdb[idx_sep])
    r_sep = seg_stay.r_km[idx_sep].copy()
    v_sep = seg_stay.v_kms[idx_sep].copy()

    sc_lm = SpacecraftConfig(
        mass_kg=15100.0, dry_mass_kg=6800.0, area_m2=16.0,
        isp_s=LMDE_ISP_S, main_thrust_n=LMDE_THRUST_N, tcm_thrust_n=LMDE_THRUST_N, tcm_isp_s=LMDE_ISP_S,
        engine_name="TRW LMDE (43.9 kN)",
    )
    prop_lm = HPOPPropagator(HPOPForceModel(ephem, eg, mg, sc_lm, cfg_full))
    prop_lm_fast = HPOPPropagator(HPOPForceModel(ephem, eg, mg, sc_lm, cfg_fast))
    lm_segs: list[PropagationSegment] = []
    lm_mans: list[ManeuverRecord] = []

    rm_s, vm_s = ephem.moon_geocentric_state(jd_sep)
    r_s_mag = float(np.linalg.norm(r_sep - rm_s))
    doi_hp_km = 15.6 if not meta["landing"] else 18.0
    a_doi = 0.5 * (r_s_mag + (R_MOON + doi_hp_km))
    seg_doi_b, rec_doi, _ = prop_lm.execute_centered_lunar_brake(
        f"{meta['lm_name']} DOI (111x{doi_hp_km:.1f} km)", jd_sep, r_sep, v_sep, sc_lm.mass_kg,
        a_doi, LMDE_THRUST_N, LMDE_ISP_S, "TRW LMDE (43.9 kN)", prev_segment=None, phase="finite_burn_doi",
    )
    lm_segs.append(seg_doi_b)
    lm_mans.append(rec_doi)

    t_doi = 2.0 * math.pi * math.sqrt(a_doi ** 3 / GM_MOON)
    n_doi_revs = 2 if not meta["landing"] else 1
    seg_doi_p = _propagate_n_lunar_revs_to_perilune(
        prop_lm_fast, seg_doi_b.final_jd, seg_doi_b.final_r, seg_doi_b.final_v, seg_doi_b.final_mass,
        t_doi, n_doi_revs, phase="lm_descent_orbit", min_frac=0.4,
    )
    lm_segs.append(seg_doi_p)

    sc_asc = SpacecraftConfig(
        mass_kg=4700.0, dry_mass_kg=2150.0, area_m2=8.0,
        isp_s=APS_ISP_S, main_thrust_n=APS_THRUST_N, tcm_thrust_n=APS_THRUST_N, tcm_isp_s=APS_ISP_S,
        engine_name="Bell LMAE APS (15.6 kN)",
    )
    prop_asc = HPOPPropagator(HPOPForceModel(ephem, eg, mg, sc_asc, cfg_full))
    prop_asc_fast = HPOPPropagator(HPOPForceModel(ephem, eg, mg, sc_asc, cfg_fast))
    lm_summary: dict = {"lm_name": meta["lm_name"], "landing_site": meta["site"]}

    if not meta["landing"]:
        # Apollo 10 Snoopy dress rehearsal: APS staging burn at apolune back to 111 km LOR
        seg_to_apo = _propagate_to_next_apolune(
            prop_asc, seg_doi_p.final_jd, seg_doi_p.final_r, seg_doi_p.final_v, sc_asc.mass_kg, t_doi, phase="lm_low_pass_orbit",
        )
        lm_segs.append(seg_to_apo)
        rm_a, vm_a = ephem.moon_geocentric_state(seg_to_apo.final_jd)
        r_rel_a = seg_to_apo.final_r - rm_a
        v_rel_a = seg_to_apo.final_v - vm_a
        r_a_mag = float(np.linalg.norm(r_rel_a))
        v_a_mag = float(np.linalg.norm(v_rel_a))
        a_lor = 0.5 * (r_a_mag + (R_MOON + 111.0))
        v_need = math.sqrt(max(0.1, GM_MOON * (2.0 / r_a_mag - 1.0 / a_lor)))
        dv_lor = (v_need - v_a_mag) * (v_rel_a / v_a_mag)
        seg_stg, rec_stg, tr_a = prop_asc.execute_targeted_finite_burn(
            "Snoopy Staging & Phasing Burn (APS)", seg_to_apo.final_jd, seg_to_apo.final_r, seg_to_apo.final_v,
            seg_to_apo.final_mass, dv_lor, "EME2000", APS_THRUST_N, APS_ISP_S, sc_asc.engine_name,
            prev_segment=lm_segs[-1], phase="finite_burn_lor_circ",
        )
        if tr_a is not None:
            lm_segs[-1] = tr_a
        lm_segs.append(seg_stg)
        lm_mans.append(rec_stg)
        seg_lor = prop_asc_fast.propagate(
            seg_stg.final_jd, seg_stg.final_r, seg_stg.final_v, 4.0 * 3600.0,
            mass_kg=seg_stg.final_mass, phase="lunar_orbit_rendezvous", rtol=1e-8, atol=1e-8, dense_step_s=300.0, method="RK45",
        )
        lm_segs.append(seg_lor)
        term_reason = "Dress rehearsal completed; ascent stage rendezvoused with CSM Charlie Brown and jettisoned"
    else:
        rm_p0, vm_p0 = ephem.moon_geocentric_state(seg_doi_p.final_jd)
        v_rel_p0 = seg_doi_p.final_v - vm_p0
        u_asc_horiz = v_rel_p0 / float(np.linalg.norm(v_rel_p0))

        h_td_km, v_td_ms, jd_td = _execute_lunar_powered_descent(
            prop_lm, sc_lm, seg_doi_p.final_jd, seg_doi_p.final_r, seg_doi_p.final_v,
            seg_doi_p.final_mass, lm_mans, lm_segs, meta["site"],
        )
        lm_summary["touchdown_utc"] = jd_tdb_to_utc_iso(jd_td)
        lm_summary["touchdown_speed_ms"] = round(v_td_ms, 2)

        seg_td = lm_segs[-1]
        rm_td, _ = ephem.moon_geocentric_state(seg_td.final_jd)
        r_site_rel = seg_td.final_r - rm_td
        r_site_rel = r_site_rel * (R_MOON / float(np.linalg.norm(r_site_rel)))
        max_surf_d = max(0.3, float(seg_stay.final_jd) - seg_td.final_jd - 0.20)
        surf_d = min(meta["surface_h"] / 24.0, max_surf_d)
        jd_liftoff = seg_td.final_jd + surf_d
        n_surf = max(16, int(round(surf_d * 24)))
        jds_surf = np.linspace(seg_td.final_jd, jd_liftoff, n_surf)
        r_surf = np.array([ephem.moon_geocentric_pos(float(j)) + r_site_rel for j in jds_surf])
        v_surf = np.array([ephem.moon_geocentric_state(float(j))[1] for j in jds_surf])
        m_surf = np.full(n_surf, sc_asc.mass_kg)
        lm_segs.append(PropagationSegment(phase="lunar_surface_eva", jd_tdb=jds_surf, r_km=r_surf, v_kms=v_surf, mass_kg=m_surf))

        seg_asc = _execute_lunar_powered_ascent(
            prop_asc, sc_asc, jd_liftoff, r_surf[-1], v_surf[-1], sc_asc.mass_kg,
            u_asc_horiz, 111.0, lm_mans, lm_segs, f"{meta['lm_name']} Powered Liftoff (APS -> 15x111 km)",
        )
        rm_a, vm_a = ephem.moon_geocentric_state(seg_asc.final_jd)
        c_asc = rv_to_coe(seg_asc.final_r - rm_a, seg_asc.final_v - vm_a, GM_MOON)
        p_asc = abs(c_asc["period_s"]) if c_asc["a_km"] > 0 else 7100.0
        seg_to_apo = _propagate_to_next_apolune(
            prop_asc, seg_asc.final_jd, seg_asc.final_r, seg_asc.final_v, seg_asc.final_mass, p_asc, phase="lm_ascent_transfer",
        )
        lm_segs.append(seg_to_apo)
        rm_a2, vm_a2 = ephem.moon_geocentric_state(seg_to_apo.final_jd)
        r_rel_a2 = seg_to_apo.final_r - rm_a2
        v_rel_a2 = seg_to_apo.final_v - vm_a2
        r_a2_mag = float(np.linalg.norm(r_rel_a2))
        v_a2_mag = float(np.linalg.norm(v_rel_a2))
        a_lor = 0.5 * (r_a2_mag + (R_MOON + 111.0))
        v_need = math.sqrt(max(0.1, GM_MOON * (2.0 / r_a2_mag - 1.0 / a_lor)))
        dv_lor = (v_need - v_a2_mag) * (v_rel_a2 / v_a2_mag)
        seg_circ, rec_circ, tr_ca = prop_asc.execute_targeted_finite_burn(
            f"{meta['lm_name']} LOR Circularization (111 km)", seg_to_apo.final_jd, seg_to_apo.final_r,
            seg_to_apo.final_v, seg_to_apo.final_mass, dv_lor, "EME2000", APS_THRUST_N, APS_ISP_S, sc_asc.engine_name,
            prev_segment=lm_segs[-1], phase="finite_burn_lor_circ",
        )
        if tr_ca is not None:
            lm_segs[-1] = tr_ca
        lm_segs.append(seg_circ)
        lm_mans.append(rec_circ)

        seg_lor = prop_asc_fast.propagate(
            seg_circ.final_jd, seg_circ.final_r, seg_circ.final_v, 3.5 * 3600.0,
            mass_kg=seg_circ.final_mass, phase="lunar_orbit_rendezvous", rtol=1e-8, atol=1e-8, dense_step_s=300.0, method="RK45",
        )
        lm_segs.append(seg_lor)

        if meta["impact"]:
            rm_ad = ephem.moon_geocentric_pos(seg_lor.final_jd)
            a_imp = 0.5 * (float(np.linalg.norm(seg_lor.final_r - rm_ad)) + (R_MOON - 30.0))
            seg_ad, rec_ad, tr_ad = prop_asc.execute_centered_lunar_brake(
                f"{meta['lm_name']} Ascent Stage Deorbit Impact", seg_lor.final_jd, seg_lor.final_r,
                seg_lor.final_v, seg_lor.final_mass, a_imp, APS_THRUST_N, APS_ISP_S, sc_asc.engine_name,
                prev_segment=lm_segs[-1], phase="finite_burn_asc_deorbit",
            )
            if tr_ad is not None:
                lm_segs[-1] = tr_ad
            lm_segs.append(seg_ad)
            lm_mans.append(rec_ad)

            def _lm_imp_ev(t_s: float, y: np.ndarray) -> float:
                rm_i = ephem.moon_geocentric_pos(seg_ad.final_jd + t_s / SECONDS_PER_DAY)
                return float(np.linalg.norm(y[:3] - rm_i)) - R_MOON

            _lm_imp_ev.terminal = True
            _lm_imp_ev.direction = -1.0
            seg_imp = prop_asc.propagate(
                seg_ad.final_jd, seg_ad.final_r, seg_ad.final_v, 7200.0,
                mass_kg=seg_ad.final_mass, phase="lm_ascent_controlled_impact",
                rtol=1e-9, atol=1e-9, dense_step_s=30.0, events=[_lm_imp_ev],
            )
            lm_segs.append(seg_imp)
            lm_summary["impact_utc"] = jd_tdb_to_utc_iso(seg_imp.final_jd)
            term_reason = f"Ascent stage controlled lunar impact after LOR at {meta['site']}"
        else:
            term_reason = f"Ascent stage jettisoned in lunar orbit after LOR at {meta['site']}"

    branches.append(
        SpacecraftBranch(
            branch_id="lm_ops",
            name_cn=f"登月舱 {meta['lm_name']}（降落/起飞/交会）" if meta["landing"] else f"登月舱 {meta['lm_name']}（低轨演练/交会）",
            name_en=f"LM {meta['lm_name']} ({meta['site']})",
            role="lunar_module",
            sc_config=sc_lm,
            segments=lm_segs,
            maneuvers=lm_mans,
            parent_branch_id="primary",
            split_utc=jd_tdb_to_utc_iso(jd_sep),
            split_jd=jd_sep,
            termination_reason=term_reason,
            color="#f59e0b",
            summary=lm_summary,
        )
    )

    # 2. Lunar Subsatellite (PFS-1 / PFS-2) for Apollo 15 & 16
    if "subsat" in meta:
        sub_id, sub_cn, sub_en = meta["subsat"]
        jd_sub_tgt = float(seg_stay.final_jd) - min(0.15, 0.1 * stay_span_d)
        idx_sub = int(np.argmin(np.abs(seg_stay.jd_tdb - jd_sub_tgt)))
        jd_sub = float(seg_stay.jd_tdb[idx_sub])
        sc_sub = SpacecraftConfig(
            mass_kg=36.3, dry_mass_kg=36.3, area_m2=0.35,
            isp_s=0.0, main_thrust_n=0.0, tcm_thrust_n=0.0, tcm_isp_s=0.0,
            engine_name="Passive Spin-Stabilized Subsatellite",
        )
        prop_sub = HPOPPropagator(HPOPForceModel(ephem, eg, mg, sc_sub, cfg_fast))
        seg_sub = prop_sub.propagate(
            jd_sub, seg_stay.r_km[idx_sub], seg_stay.v_kms[idx_sub], 14.0 * SECONDS_PER_DAY,
            mass_kg=sc_sub.mass_kg, phase="subsatellite_lunar_orbit",
            rtol=1e-7, atol=1e-7, dense_step_s=3600.0, method="RK45",
        )
        branches.append(
            SpacecraftBranch(
                branch_id=sub_id,
                name_cn=sub_cn,
                name_en=sub_en,
                role="companion_satellite",
                sc_config=sc_sub,
                segments=[seg_sub],
                maneuvers=[],
                parent_branch_id="primary",
                split_utc=jd_tdb_to_utc_iso(jd_sub),
                split_jd=jd_sub,
                termination_reason="Natural cutoff after 14-day particles & fields lunar orbit survey",
                color="#22c55e",
                summary={"orbit_days": 14.0, "mass_kg": 36.3},
            )
        )

    return branches


@dataclass(frozen=True)
class ApolloMissionSpec:
    mission_id: str
    folder_name: str
    name_cn: str
    name_en: str
    object_id: str
    launch_utc: str
    tli_utc: str
    loi1_utc: str
    tei_utc: str
    ei_utc: str
    # Earth parking orbit
    hp_earth_km: float
    ha_earth_km: float
    inc_earth_deg: float
    earth_revs: float
    # S-IVB J-2 2nd burn
    j2_thrust_n: float
    tli_burn_hist_s: float
    # Masses (kg)
    csm_lm_eoi_kg: float
    s4b_tli_start_kg: float
    csm_lm_td_kg: float
    csm_lm_loi_kg: float
    csm_tei_kg: float
    cm_entry_kg: float
    # Lunar orbit targets (km, deg)
    loi1_hp_km: float
    loi1_ha_km: float
    loi2_hp_km: float
    loi2_ha_km: float
    lunar_inc_lci_deg: float
    # Historical EI & splashdown reference
    ei_speed_kms: float
    ei_fpa_deg: float
    is_apollo13_abort: bool = False


APOLLO_SPECS: list[ApolloMissionSpec] = [
    ApolloMissionSpec(
        mission_id="APOLLO_08",
        folder_name="01_Apollo_08",
        name_cn="阿波罗8号",
        name_en="Apollo 8",
        object_id="1968-118A",
        launch_utc="1968-12-21T12:51:00Z",
        tli_utc="1968-12-21T15:47:05Z",
        loi1_utc="1968-12-24T10:01:24Z",
        tei_utc="1968-12-25T06:11:58Z",
        ei_utc="1968-12-27T15:37:13Z",
        hp_earth_km=99.57 * NMI_TO_KM,
        ha_earth_km=99.99 * NMI_TO_KM,
        inc_earth_deg=32.509,
        earth_revs=1.5,
        j2_thrust_n=201777.0 * LBF_TO_N,
        tli_burn_hist_s=317.72,
        csm_lm_eoi_kg=87382.0 * LB_TO_KG,
        s4b_tli_start_kg=(87382.0 + 25926.0 + 4842.0 + 3951.0 + 150000.0) * LB_TO_KG,
        csm_lm_td_kg=91055.0 * LB_TO_KG,  # CSM+LTA/ballast equivalent
        csm_lm_loi_kg=62827.0 * LB_TO_KG,
        csm_tei_kg=45931.0 * LB_TO_KG,
        cm_entry_kg=12356.0 * LB_TO_KG,
        loi1_hp_km=60.0 * NMI_TO_KM,
        loi1_ha_km=168.5 * NMI_TO_KM,
        loi2_hp_km=59.7 * NMI_TO_KM,
        loi2_ha_km=60.7 * NMI_TO_KM,
        lunar_inc_lci_deg=155.0,
        ei_speed_kms=36221.1 * FT_TO_KM,
        ei_fpa_deg=-6.50,
    ),
    ApolloMissionSpec(
        mission_id="APOLLO_10",
        folder_name="02_Apollo_10",
        name_cn="阿波罗10号",
        name_en="Apollo 10",
        object_id="1969-043A",
        launch_utc="1969-05-18T16:49:00Z",
        tli_utc="1969-05-18T19:28:20Z",
        loi1_utc="1969-05-21T20:47:52Z",
        tei_utc="1969-05-24T10:26:51Z",
        ei_utc="1969-05-26T16:37:54Z",
        hp_earth_km=99.71 * NMI_TO_KM,
        ha_earth_km=100.32 * NMI_TO_KM,
        inc_earth_deg=32.546,
        earth_revs=1.5,
        j2_thrust_n=204712.0 * LBF_TO_N,
        tli_burn_hist_s=343.06,
        csm_lm_eoi_kg=98273.0 * LB_TO_KG,
        s4b_tli_start_kg=(98273.0 + 25680.0 + 4267.0 + 3969.0 + 162000.0) * LB_TO_KG,
        csm_lm_td_kg=94243.0 * LB_TO_KG,
        csm_lm_loi_kg=93319.0 * LB_TO_KG,
        csm_tei_kg=37254.0 * LB_TO_KG,
        cm_entry_kg=12171.0 * LB_TO_KG,
        loi1_hp_km=60.2 * NMI_TO_KM,
        loi1_ha_km=170.0 * NMI_TO_KM,
        loi2_hp_km=59.2 * NMI_TO_KM,
        loi2_ha_km=61.0 * NMI_TO_KM,
        lunar_inc_lci_deg=155.0,
        ei_speed_kms=36314.0 * FT_TO_KM,
        ei_fpa_deg=-6.54,
    ),
    ApolloMissionSpec(
        mission_id="APOLLO_11",
        folder_name="03_Apollo_11",
        name_cn="阿波罗11号",
        name_en="Apollo 11",
        object_id="1969-059A",
        launch_utc="1969-07-16T13:32:00Z",
        tli_utc="1969-07-16T16:22:13Z",
        loi1_utc="1969-07-19T17:24:49Z",
        tei_utc="1969-07-22T04:56:58Z",
        ei_utc="1969-07-24T16:35:06Z",
        hp_earth_km=98.9 * NMI_TO_KM,
        ha_earth_km=100.4 * NMI_TO_KM,
        inc_earth_deg=32.521,
        earth_revs=1.5,
        j2_thrust_n=201061.0 * LBF_TO_N,
        tli_burn_hist_s=346.83,
        csm_lm_eoi_kg=100756.4 * LB_TO_KG,
        s4b_tli_start_kg=(100756.4 + 24852.0 + 4275.0 + 3951.0 + 164000.0) * LB_TO_KG,
        csm_lm_td_kg=96767.5 * LB_TO_KG,
        csm_lm_loi_kg=96061.6 * LB_TO_KG,
        csm_tei_kg=36965.7 * LB_TO_KG,
        cm_entry_kg=12257.0 * LB_TO_KG,
        loi1_hp_km=60.0 * NMI_TO_KM,
        loi1_ha_km=169.7 * NMI_TO_KM,
        loi2_hp_km=54.5 * NMI_TO_KM,
        loi2_ha_km=66.1 * NMI_TO_KM,
        lunar_inc_lci_deg=155.0,
        ei_speed_kms=36194.4 * FT_TO_KM,
        ei_fpa_deg=-6.48,
    ),
    ApolloMissionSpec(
        mission_id="APOLLO_12",
        folder_name="04_Apollo_12",
        name_cn="阿波罗12号",
        name_en="Apollo 12",
        object_id="1969-099A",
        launch_utc="1969-11-14T16:22:00Z",
        tli_utc="1969-11-14T19:15:13Z",
        loi1_utc="1969-11-18T03:50:19Z",
        tei_utc="1969-11-21T20:50:22Z",
        ei_utc="1969-11-24T20:44:19Z",
        hp_earth_km=97.8 * NMI_TO_KM,
        ha_earth_km=100.1 * NMI_TO_KM,
        inc_earth_deg=32.540,
        earth_revs=1.5,
        j2_thrust_n=207668.0 * LBF_TO_N,
        tli_burn_hist_s=341.14,
        csm_lm_eoi_kg=101126.9 * LB_TO_KG,
        s4b_tli_start_kg=(101126.9 + 25064.0 + 4277.0 + 3960.0 + 164000.0) * LB_TO_KG,
        csm_lm_td_kg=97119.8 * LB_TO_KG,
        csm_lm_loi_kg=96261.1 * LB_TO_KG,
        csm_tei_kg=34130.6 * LB_TO_KG,
        cm_entry_kg=12137.0 * LB_TO_KG,
        loi1_hp_km=61.66 * NMI_TO_KM,
        loi1_ha_km=170.20 * NMI_TO_KM,
        loi2_hp_km=54.59 * NMI_TO_KM,
        loi2_ha_km=66.10 * NMI_TO_KM,
        lunar_inc_lci_deg=155.0,
        ei_speed_kms=36116.6 * FT_TO_KM,
        ei_fpa_deg=-6.48,
    ),
    ApolloMissionSpec(
        mission_id="APOLLO_13",
        folder_name="05_Apollo_13",
        name_cn="阿波罗13号",
        name_en="Apollo 13",
        object_id="1970-029A",
        launch_utc="1970-04-11T19:13:00Z",
        tli_utc="1970-04-11T21:54:47Z",
        loi1_utc="1970-04-15T00:21:00Z",  # Pericynthion flyby (~77:08 GET)
        tei_utc="1970-04-15T02:42:51Z",   # PC+2 LMDE burn (079:27:38.95 - 079:32:02.77 GET)
        ei_utc="1970-04-17T17:53:46Z",
        hp_earth_km=99.3 * NMI_TO_KM,
        ha_earth_km=100.3 * NMI_TO_KM,
        inc_earth_deg=32.547,
        earth_revs=1.5,
        j2_thrust_n=198536.0 * LBF_TO_N,
        tli_burn_hist_s=350.85,
        csm_lm_eoi_kg=101261.2 * LB_TO_KG,
        s4b_tli_start_kg=(101261.2 + 25097.0 + 4502.0 + 3947.0 + 164000.0) * LB_TO_KG,
        csm_lm_td_kg=97219.4 * LB_TO_KG,
        csm_lm_loi_kg=96038.7 * LB_TO_KG,  # Post cryo tank anomaly
        csm_tei_kg=95424.0 * LB_TO_KG,     # CSM+LM at PC+2
        cm_entry_kg=12095.5 * LB_TO_KG,
        loi1_hp_km=254.0,                  # Historical pericynthion altitude ~254 km
        loi1_ha_km=254.0,
        loi2_hp_km=254.0,
        loi2_ha_km=254.0,
        lunar_inc_lci_deg=155.0,
        ei_speed_kms=36210.6 * FT_TO_KM,
        ei_fpa_deg=-6.269,
        is_apollo13_abort=True,
    ),
    ApolloMissionSpec(
        mission_id="APOLLO_14",
        folder_name="06_Apollo_14",
        name_cn="阿波罗14号",
        name_en="Apollo 14",
        object_id="1971-008A",
        launch_utc="1971-01-31T21:03:02Z",
        tli_utc="1971-01-31T23:37:35Z",
        loi1_utc="1971-02-04T07:02:48Z",
        tei_utc="1971-02-07T01:40:19Z",
        ei_utc="1971-02-09T20:50:47Z",
        hp_earth_km=98.9 * NMI_TO_KM,
        ha_earth_km=100.1 * NMI_TO_KM,
        inc_earth_deg=31.120,
        earth_revs=1.5,
        j2_thrust_n=201738.0 * LBF_TO_N,
        tli_burn_hist_s=350.84,
        csm_lm_eoi_kg=102083.6 * LB_TO_KG,
        s4b_tli_start_kg=(102083.6 + 25030.0 + 4505.0 + 3962.0 + 164000.0) * LB_TO_KG,
        csm_lm_td_kg=98037.2 * LB_TO_KG,
        csm_lm_loi_kg=97033.1 * LB_TO_KG,
        csm_tei_kg=34554.4 * LB_TO_KG,
        cm_entry_kg=12275.5 * LB_TO_KG,
        loi1_hp_km=58.1 * NMI_TO_KM,
        loi1_ha_km=169.0 * NMI_TO_KM,
        loi2_hp_km=56.0 * NMI_TO_KM,
        loi2_ha_km=63.9 * NMI_TO_KM,
        lunar_inc_lci_deg=155.0,
        ei_speed_kms=36170.2 * FT_TO_KM,
        ei_fpa_deg=-6.370,
    ),
    ApolloMissionSpec(
        mission_id="APOLLO_15",
        folder_name="07_Apollo_15",
        name_cn="阿波罗15号",
        name_en="Apollo 15",
        object_id="1971-063A",
        launch_utc="1971-07-26T13:34:00Z",
        tli_utc="1971-07-26T16:30:03Z",
        loi1_utc="1971-07-29T20:09:06Z",
        tei_utc="1971-08-04T21:23:56Z",
        ei_utc="1971-08-07T20:32:55Z",
        hp_earth_km=89.6 * NMI_TO_KM,
        ha_earth_km=91.5 * NMI_TO_KM,
        inc_earth_deg=29.679,
        earth_revs=1.5,
        j2_thrust_n=203111.0 * LBF_TO_N,
        tli_burn_hist_s=350.71,
        csm_lm_eoi_kg=107142.0 * LB_TO_KG,
        s4b_tli_start_kg=(107142.0 + 25198.0 + 4487.0 + 3964.0 + 168000.0) * LB_TO_KG,
        csm_lm_td_kg=103105.0 * LB_TO_KG,
        csm_lm_loi_kg=102589.0 * LB_TO_KG,
        csm_tei_kg=35899.0 * LB_TO_KG,
        cm_entry_kg=12361.4 * LB_TO_KG,
        loi1_hp_km=57.7 * NMI_TO_KM,
        loi1_ha_km=170.1 * NMI_TO_KM,
        loi2_hp_km=54.8 * NMI_TO_KM,
        loi2_ha_km=65.2 * NMI_TO_KM,
        lunar_inc_lci_deg=145.0,
        ei_speed_kms=36096.4 * FT_TO_KM,
        ei_fpa_deg=-6.51,
    ),
    ApolloMissionSpec(
        mission_id="APOLLO_16",
        folder_name="08_Apollo_16",
        name_cn="阿波罗16号",
        name_en="Apollo 16",
        object_id="1972-031A",
        launch_utc="1972-04-16T17:54:00Z",
        tli_utc="1972-04-16T20:33:28Z",
        loi1_utc="1972-04-19T20:25:35Z",
        tei_utc="1972-04-25T02:16:54Z",
        ei_utc="1972-04-27T19:31:31Z",
        hp_earth_km=90.0 * NMI_TO_KM,
        ha_earth_km=91.3 * NMI_TO_KM,
        inc_earth_deg=32.542,
        earth_revs=1.5,
        j2_thrust_n=206807.0 * LBF_TO_N,
        tli_burn_hist_s=341.92,
        csm_lm_eoi_kg=107226.0 * LB_TO_KG,
        s4b_tli_start_kg=(107226.0 + 25099.0 + 4502.0 + 3961.0 + 168000.0) * LB_TO_KG,
        csm_lm_td_kg=103175.0 * LB_TO_KG,
        csm_lm_loi_kg=102642.0 * LB_TO_KG,
        csm_tei_kg=38697.0 * LB_TO_KG,
        cm_entry_kg=12703.5 * LB_TO_KG,
        loi1_hp_km=58.1 * NMI_TO_KM,
        loi1_ha_km=170.3 * NMI_TO_KM,
        loi2_hp_km=53.1 * NMI_TO_KM,
        loi2_ha_km=68.0 * NMI_TO_KM,
        lunar_inc_lci_deg=152.0,
        ei_speed_kms=36196.1 * FT_TO_KM,
        ei_fpa_deg=-6.55,
    ),
    ApolloMissionSpec(
        mission_id="APOLLO_17",
        folder_name="09_Apollo_17",
        name_cn="阿波罗17号",
        name_en="Apollo 17",
        object_id="1972-096A",
        launch_utc="1972-12-07T05:33:00Z",
        tli_utc="1972-12-07T08:51:37Z",
        loi1_utc="1972-12-10T19:50:39Z",
        tei_utc="1972-12-16T23:36:21Z",
        ei_utc="1972-12-19T19:11:38Z",
        hp_earth_km=90.0 * NMI_TO_KM,
        ha_earth_km=90.3 * NMI_TO_KM,
        inc_earth_deg=28.526,
        earth_revs=2.0,
        j2_thrust_n=205608.0 * LBF_TO_N,
        tli_burn_hist_s=351.04,
        csm_lm_eoi_kg=107161.0 * LB_TO_KG,
        s4b_tli_start_kg=(107161.0 + 25040.0 + 4470.0 + 3961.0 + 168000.0) * LB_TO_KG,
        csm_lm_td_kg=103167.0 * LB_TO_KG,
        csm_lm_loi_kg=102639.0 * LB_TO_KG,
        csm_tei_kg=36394.0 * LB_TO_KG,
        cm_entry_kg=12953.0 * LB_TO_KG,
        loi1_hp_km=52.6 * NMI_TO_KM,
        loi1_ha_km=170.0 * NMI_TO_KM,
        loi2_hp_km=54.0 * NMI_TO_KM,
        loi2_ha_km=70.0 * NMI_TO_KM,
        lunar_inc_lci_deg=148.0,
        ei_speed_kms=36090.3 * FT_TO_KM,
        ei_fpa_deg=-6.49,
    ),
]


def _target_hp_for_ei_fpa(ei_fpa_deg: float) -> float:
    """Compute Earth return perigee altitude (km) giving ei_fpa_deg at 121.92 km EI."""
    r_ei = R_EARTH + EI_ALT_KM
    # Angular momentum conservation: rp * vp = r_ei * v_ei * cos(gamma_ei), with v_ei/vp ~ 0.9935
    return r_ei * math.cos(math.radians(ei_fpa_deg)) * 0.9935 - R_EARTH


def _propagate_to_return_perigee(
    prop: HPOPPropagator,
    jd0: float,
    r0: np.ndarray,
    v0: np.ndarray,
    mass0: float,
    max_days: float = 4.5,
    rtol: float = 1e-7,
) -> tuple[float, float, float]:
    """Smoothly propagate transearth leg to Earth return perigee (for shooting without EI discontinuity)."""
    def perigee_event(t_s: float, y: np.ndarray) -> float:
        del t_s
        return float(np.dot(y[:3], y[3:6]))

    perigee_event.terminal = False
    perigee_event.direction = 1.0

    seg = prop.propagate(
        jd0, r0, v0, max_days * SECONDS_PER_DAY,
        mass_kg=mass0, phase="ret_perigee_eval", rtol=rtol, atol=rtol,
        dense_step_s=7200.0, events=[perigee_event],
        method="RK45" if rtol >= 1e-8 else "DOP853", save_dense=False,
    )
    if seg.t_events and len(seg.t_events[0]) > 0:
        for t_ev, y_ev in zip(seg.t_events[0], seg.y_events[0]):
            if t_ev >= 1.2 * SECONDS_PER_DAY and float(np.linalg.norm(y_ev[:3])) <= 80000.0:
                return float(np.linalg.norm(y_ev[:3])) - R_EARTH, float(np.linalg.norm(y_ev[3:6])), jd0 + float(t_ev) / SECONDS_PER_DAY
    hp_km = float(np.linalg.norm(seg.final_r)) - R_EARTH
    vp_kms = float(np.linalg.norm(seg.final_v))
    return hp_km, vp_kms, float(seg.final_jd)


def _propagate_to_earth_ei(
    prop: HPOPPropagator,
    jd0: float,
    r0: np.ndarray,
    v0: np.ndarray,
    mass0: float,
    max_days: float = 4.5,
    phase: str = "transearth_coast",
    rtol: float = 1e-10,
    dense_step_s: float = 1800.0,
    save_dense: bool = True,
) -> tuple[PropagationSegment, float, float, float]:
    """Propagate transearth leg to Earth Entry Interface (121.92 km) or perigee."""
    r_ei_target = R_EARTH + EI_ALT_KM

    def ei_event(t_s: float, y: np.ndarray) -> float:
        del t_s
        return float(np.linalg.norm(y[:3])) - r_ei_target

    ei_event.terminal = True
    ei_event.direction = -1.0

    def perigee_event(t_s: float, y: np.ndarray) -> float:
        del t_s
        return float(np.dot(y[:3], y[3:6]))

    perigee_event.terminal = False
    perigee_event.direction = 1.0

    seg = prop.propagate(
        jd0, r0, v0, max_days * SECONDS_PER_DAY,
        mass_kg=mass0, phase=phase, rtol=rtol, atol=rtol,
        dense_step_s=dense_step_s, events=[ei_event, perigee_event],
        method="RK45" if rtol >= 1e-8 else "DOP853", save_dense=save_dense,
    )
    if (not seg.t_events or len(seg.t_events[0]) == 0) and seg.t_events and len(seg.t_events[1]) > 0:
        for t_ev, y_ev in zip(seg.t_events[1], seg.y_events[1]):
            if t_ev >= 1.2 * SECONDS_PER_DAY and float(np.linalg.norm(y_ev[:3])) <= 80000.0:
                y_arr = np.asarray(y_ev, dtype=float)
                seg = trim_segment_before_epoch(seg, jd0 + float(t_ev) / SECONDS_PER_DAY, y_arr[:3], y_arr[3:6], mass0)
                break
    rf, vf = seg.final_r, seg.final_v
    rmag = float(np.linalg.norm(rf))
    vmag = float(np.linalg.norm(vf))
    alt_km = rmag - R_EARTH
    sin_fpa = float(np.dot(rf, vf)) / (rmag * vmag)
    fpa_deg = math.degrees(math.asin(max(-1.0, min(1.0, sin_fpa))))
    return seg, alt_km, vmag, fpa_deg


def _solve_tei_departure(
    prop: HPOPPropagator,
    jd_ref: float,
    r_ref: np.ndarray,
    v_ref: np.ndarray,
    mass_kg: float,
    est_period_s: float,
    jd_ei_target: float,
) -> tuple[PropagationSegment, np.ndarray, np.ndarray]:
    """Find optimal lunar-orbit departure epoch around jd_ref and solve 3-DOF TEI dv_vnb."""
    fast_prop = _make_fast_propagator(prop)
    tof_ret = max(2.2, jd_ei_target - jd_ref)

    # Scan 1 lunar revolution around jd_ref to pick the best prograde escape alignment (-v_moon)
    seg_scan = prop.propagate(
        jd_ref, r_ref, v_ref, est_period_s, mass_kg=mass_kg,
        phase="lunar_tei_align", rtol=1e-9, atol=1e-9, dense_step_s=120.0,
    )
    best_i = 0
    best_score = -1e18
    for i in range(len(seg_scan.jd_tdb)):
        jd_i = float(seg_scan.jd_tdb[i])
        rm_i, vm_i = prop.fm.ephem.moon_geocentric_state(jd_i)
        v_lci = seg_scan.v_km_s[i] if hasattr(seg_scan, "v_km_s") else seg_scan.v_kms[i]
        v_lci_hat = v_lci / float(np.linalg.norm(v_lci))
        vm_hat = vm_i / float(np.linalg.norm(vm_i))
        score = float(np.dot(v_lci_hat, -vm_hat))
        if score > best_score:
            best_score = score
            best_i = i

    jd_dep = float(seg_scan.jd_tdb[best_i])
    r_dep = seg_scan.r_km[best_i].copy()
    v_dep = seg_scan.v_kms[best_i].copy()
    seg_pre_tei = trim_segment_before_epoch(seg_scan, jd_dep, r_dep, v_dep, mass_kg)

    rm_d, vm_d = prop.fm.ephem.moon_geocentric_state(jd_dep)
    r_lci_d = r_dep - rm_d
    v_lci_d = v_dep - vm_d
    v_hat_lci = v_lci_d / float(np.linalg.norm(v_lci_d))
    h_lci = np.cross(r_lci_d, v_lci_d)
    n_hat_lci = h_lci / float(np.linalg.norm(h_lci))
    b_hat_lci = np.cross(v_hat_lci, n_hat_lci)
    rot_lci = np.column_stack((v_hat_lci, n_hat_lci, b_hat_lci))

    # Grid search initial dv_mag in [0.85, 1.15] km/s and slight out-of-plane / radial trim
    best_dv = np.array([1.00, 0.0, 0.0])
    best_cost = 1e18
    for dv_p in (0.90, 0.98, 1.05, 1.12):
        for dv_b in (-0.12, 0.0, 0.12):
            dv_try = np.array([dv_p, 0.0, dv_b])
            v_post = v_dep + rot_lci @ dv_try
            hp_t, _, jd_f = _propagate_to_return_perigee(
                fast_prop, jd_dep, r_dep, v_post, mass_kg,
                max_days=tof_ret + 1.2, rtol=1e-6,
            )
            cost = ((hp_t - 42.0) / 500.0) ** 2 + ((jd_f - jd_ei_target) * 2.0) ** 2
            if cost < best_cost:
                best_cost = cost
                best_dv = dv_try

    def make_tei_res(p_obj: HPOPPropagator, rtol: float):
        def res(dv_vnb: np.ndarray) -> np.ndarray:
            v_post = v_dep + rot_lci @ dv_vnb
            hp_t, _, jd_f = _propagate_to_return_perigee(
                p_obj, jd_dep, r_dep, v_post, mass_kg,
                max_days=tof_ret + 1.5, rtol=rtol,
            )
            dt_h = (jd_f - jd_ei_target) * 24.0
            return np.array([
                (hp_t - 42.0) / 25.0,
                dt_h / 6.0,
                float(dv_vnb[1]) * 2.0,
            ])
        return res

    sol_fast = least_squares(
        make_tei_res(fast_prop, 1e-7), best_dv,
        bounds=([0.65, -0.5, -0.5], [1.45, 0.5, 0.5]),
        diff_step=1e-4, ftol=1e-5, xtol=1e-5, max_nfev=18,
    )
    sol_full = least_squares(
        make_tei_res(prop, 1e-8), sol_fast.x,
        bounds=([0.65, -0.5, -0.5], [1.45, 0.5, 0.5]),
        diff_step=1e-4, ftol=1e-5, xtol=1e-5, max_nfev=10,
    )
    dv_iner = rot_lci @ sol_full.x
    return seg_pre_tei, dv_iner, sol_full.x


def run_apollo_mission(spec: ApolloMissionSpec, ephem, eg, mg) -> MissionResult:
    """Reconstruct full-process trajectory from EOI through Lunar Orbit/Flyby to Earth EI."""
    sc = SpacecraftConfig(
        mass_kg=spec.s4b_tli_start_kg,
        dry_mass_kg=spec.cm_entry_kg,
        area_m2=28.0,
        isp_s=SPS_ISP_S,
        main_thrust_n=SPS_THRUST_N,
        tcm_thrust_n=SPS_THRUST_N,
        tcm_isp_s=SPS_ISP_S,
        engine_name="SPS AJ10-137 (91.2 kN) / S-IVB J-2",
    )
    cfg = ForceModelConfig(earth_degree=8, moon_degree=8, adaptive_harmonics=True)
    prop = HPOPPropagator(HPOPForceModel(ephem, eg, mg, sc, cfg))

    jd_tli = utc_to_jd_tdb(spec.tli_utc)
    jd_loi1_real = utc_to_jd_tdb(spec.loi1_utc)
    jd_tei_real = utc_to_jd_tdb(spec.tei_utc)
    jd_ei_real = utc_to_jd_tdb(spec.ei_utc)
    tof_tl_days = jd_loi1_real - jd_tli

    # 1. Solve TLI departure targeting historical lunar perilune & retrograde inclination
    sol_tli = shoot_direct_lunar_arrival(
        prop, jd_tli,
        hp_earth_km=spec.hp_earth_km,
        inc_earth_deg=spec.inc_earth_deg,
        tof_days=tof_tl_days,
        target_hp_moon_km=spec.loi1_hp_km,
        target_inc_moon_deg=spec.lunar_inc_lci_deg,
        mass_kg=spec.csm_lm_td_kg,
    )

    rp_e = R_EARTH + spec.hp_earth_km
    ra_e = R_EARTH + spec.ha_earth_km
    a_park = 0.5 * (rp_e + ra_e)
    e_park = (ra_e - rp_e) / (ra_e + rp_e)
    t_park_s = 2.0 * math.pi * math.sqrt(a_park ** 3 / GM_EARTH)

    r_p_park, v_p_park = coe_to_rv(
        a_park, e_park,
        sol_tli["inc_e_deg"], sol_tli["raan_e_deg"], sol_tli["argp_e_deg"],
        0.0, GM_EARTH,
    )

    # Back-propagate parking orbit from TLI to EOI
    park_dur_s = spec.earth_revs * t_park_s
    seg_back = prop.propagate(
        jd_tli, r_p_park, v_p_park, -park_dur_s,
        mass_kg=spec.s4b_tli_start_kg, rtol=1e-9, atol=1e-9, dense_step_s=600.0,
    )
    jd_eoi = seg_back.final_jd

    segments: list[PropagationSegment] = []
    maneuvers: list[ManeuverRecord] = []

    # Phase 1: Earth Parking Orbit
    seg_park = prop.propagate(
        jd_eoi, seg_back.final_r, seg_back.final_v, park_dur_s,
        mass_kg=spec.s4b_tli_start_kg, phase="earth_parking_orbit",
        rtol=1e-9, atol=1e-9, dense_step_s=120.0,
    )
    segments.append(seg_park)

    # Phase 2: 7D Finite-Burn TLI (S-IVB J-2)
    seg_tli, rec_tli, tr_park = prop.execute_centered_perigee_raise(
        "TLI (S-IVB J-2)", seg_park.final_jd, seg_park.final_r, seg_park.final_v,
        spec.s4b_tli_start_kg, sol_tli["a_e_km"],
        spec.j2_thrust_n, J2_ISP_S, f"S-IVB J-2 ({spec.j2_thrust_n/1000:.1f} kN)",
        prev_segment=segments[-1], phase="finite_burn_tli",
    )
    if tr_park is not None:
        segments[-1] = tr_park
    segments.append(seg_tli)
    maneuvers.append(rec_tli)

    # Stage separation: S-IVB/SLA jettison -> CSM+LM stack mass
    m_cur = spec.csm_lm_td_kg

    # Phase 3: Translunar coast + Midcourse TCM
    seg_pre_tcm = prop.propagate(
        seg_tli.final_jd, seg_tli.final_r, seg_tli.final_v, 28.0 * 3600.0,
        mass_kg=m_cur, phase="translunar_pre_tcm", rtol=1e-10, atol=1e-10, dense_step_s=1800.0,
    )
    segments.append(seg_pre_tcm)
    jd_tcm, r_tcm, v_tcm = seg_pre_tcm.final_jd, seg_pre_tcm.final_r, seg_pre_tcm.final_v
    rot_tcm = vnb_frame(r_tcm, v_tcm)

    def tcm_out_res(dv_vnb: np.ndarray) -> np.ndarray:
        _, jd_p2, rp2, vp2 = propagate_to_perilune(
            prop, jd_tcm, r_tcm, v_tcm + rot_tcm @ dv_vnb, m_cur,
            max_days=tof_tl_days + 0.5, min_days=0.8, rtol=1e-8, atol=1e-8, method="RK45", save_dense=False,
        )
        rm2, vm2 = ephem.moon_geocentric_state(jd_p2)
        hp2 = float(np.linalg.norm(rp2 - rm2)) - R_MOON
        c2 = rv_to_coe(rp2 - rm2, vp2 - vm2, GM_MOON)
        return np.array([
            (hp2 - spec.loi1_hp_km) / 2.0,
            (c2["inc_deg"] - spec.lunar_inc_lci_deg) / 0.2,
            float(np.linalg.norm(dv_vnb)) * 5.0,
        ])

    sol_tcm = least_squares(
        tcm_out_res, np.zeros(3), bounds=(-0.35, 0.35),
        x_scale=0.01, diff_step=1e-5, ftol=1e-6, xtol=1e-6, max_nfev=10,
    )
    seg_tcm_out, rec_tcm_out, tr_pre = prop.execute_targeted_finite_burn(
        "TCM-Out (Translunar)", jd_tcm, r_tcm, v_tcm, m_cur, sol_tcm.x, "VNB",
        SPS_THRUST_N, SPS_ISP_S, "SPS AJ10-137", prev_segment=segments[-1], phase="finite_burn_tcm_out",
    )
    if tr_pre is not None:
        segments[-1] = tr_pre
    segments.append(seg_tcm_out)
    maneuvers.append(rec_tcm_out)
    m_cur = seg_tcm_out.final_mass

    # Coast to lunar perilune
    seg_tl, jd_p_moon, r_p_moon, v_p_moon = propagate_to_perilune(
        prop, seg_tcm_out.final_jd, seg_tcm_out.final_r, seg_tcm_out.final_v, m_cur,
        max_days=tof_tl_days + 1.0, min_days=0.8, rtol=1e-10, atol=1e-10, dense_step_s=1800.0,
    )
    segments.append(seg_tl)

    # Update mass to historical pre-LOI / pre-PC+2 mass (accounts for minor RCS/cryo boil-off)
    m_cur = spec.csm_lm_loi_kg

    branches: list[SpacecraftBranch] = []
    if spec.is_apollo13_abort:
        # Apollo 13: Flyby past pericynthion for 2.3 hours -> PC+2 LMDE abort burn -> Return to Earth EI
        seg_pc2_coast = prop.propagate(
            jd_p_moon, r_p_moon, v_p_moon, 2.36 * 3600.0,
            mass_kg=spec.csm_tei_kg, phase="lunar_flyby_pc2_coast",
            rtol=1e-10, atol=1e-10, dense_step_s=300.0,
        )
        segments.append(seg_pc2_coast)
        jd_pc2 = seg_pc2_coast.final_jd
        r_pc2 = seg_pc2_coast.final_r
        v_pc2 = seg_pc2_coast.final_v
        rot_pc2 = vnb_frame(r_pc2, v_pc2)
        fast_prop = _make_fast_propagator(prop)

        hp_ret_target = _target_hp_for_ei_fpa(spec.ei_fpa_deg)

        def pc2_res(dv_vnb: np.ndarray) -> np.ndarray:
            hp_t, _, jd_f = _propagate_to_return_perigee(
                fast_prop, jd_pc2, r_pc2, v_pc2 + rot_pc2 @ dv_vnb, spec.csm_tei_kg,
                max_days=3.8, rtol=1e-7,
            )
            dt_h = (jd_f - jd_ei_real) * 24.0
            return np.array([(hp_t - hp_ret_target) / 10.0, dt_h / 6.0, float(dv_vnb[1]) * 2.0])

        sol_pc2 = least_squares(
            pc2_res, np.array([0.26, 0.0, 0.0]), bounds=([0.05, -0.3, -0.3], [0.55, 0.3, 0.3]),
            diff_step=1e-4, ftol=1e-5, xtol=1e-5, max_nfev=15,
        )
        seg_pc2_burn, rec_pc2, tr_pc2 = prop.execute_targeted_finite_burn(
            "PC+2 Abort (LMDE)", jd_pc2, r_pc2, v_pc2, spec.csm_tei_kg, sol_pc2.x, "VNB",
            LMDE_THRUST_N, LMDE_ISP_S, "TRW LMDE (43.9 kN)",
            prev_segment=segments[-1], phase="finite_burn_pc2",
        )
        if tr_pc2 is not None:
            segments[-1] = tr_pc2
        segments.append(seg_pc2_burn)
        maneuvers.append(rec_pc2)
        jd_post_tei, r_post_tei, v_post_tei, m_post_tei = (
            seg_pc2_burn.final_jd, seg_pc2_burn.final_r, seg_pc2_burn.final_v, seg_pc2_burn.final_mass
        )
        hp_moon_final, ha_moon_final, inc_moon_final = spec.loi1_hp_km, spec.loi1_hp_km, 155.0
    else:
        # LOI-1: Capture into elliptical lunar orbit (~111 x 315 km)
        a_loi1 = R_MOON + 0.5 * (spec.loi1_hp_km + spec.loi1_ha_km)
        seg_loi1, rec_loi1, tr_tl = prop.execute_centered_lunar_brake(
            "LOI-1 (SPS)", jd_p_moon, r_p_moon, v_p_moon, m_cur, a_loi1,
            SPS_THRUST_N, SPS_ISP_S, "SPS AJ10-137", prev_segment=segments[-1], phase="finite_burn_loi1",
        )
        if tr_tl is not None:
            segments[-1] = tr_tl
        segments.append(seg_loi1)
        maneuvers.append(rec_loi1)
        m_cur = seg_loi1.final_mass

        # Intermediate elliptical lunar orbit (~2 revs = ~4.3 h)
        t_loi1_s = 2.0 * math.pi * math.sqrt(a_loi1 ** 3 / GM_MOON)
        def peri_ev(t_s: float, y: np.ndarray) -> float:
            rm_c, vm_c = ephem.moon_geocentric_state(seg_loi1.final_jd + t_s / SECONDS_PER_DAY)
            return float(np.dot(y[:3] - rm_c, y[3:6] - vm_c))
        peri_ev.terminal = False
        peri_ev.direction = 1.0

        seg_cap1 = prop.propagate(
            seg_loi1.final_jd, seg_loi1.final_r, seg_loi1.final_v, 2.35 * t_loi1_s,
            mass_kg=m_cur, phase="lunar_capture_1", rtol=1e-9, atol=1e-9, dense_step_s=180.0, events=[peri_ev],
        )
        if seg_cap1.t_events and len(seg_cap1.t_events[0]) > 0:
            valid = [(float(t), y) for t, y in zip(seg_cap1.t_events[0], seg_cap1.y_events[0]) if t > 1.5 * t_loi1_s]
            if valid:
                t_ev, y_ev = valid[0]
                seg_cap1 = trim_segment_before_epoch(
                    seg_cap1, seg_loi1.final_jd + t_ev / SECONDS_PER_DAY,
                    np.asarray(y_ev[:3]), np.asarray(y_ev[3:6]), m_cur,
                )
        segments.append(seg_cap1)

        # LOI-2: Circularization (~111 x 111 km)
        a_loi2 = R_MOON + 0.5 * (spec.loi2_hp_km + spec.loi2_ha_km)
        seg_loi2, rec_loi2, tr_cap1 = prop.execute_centered_lunar_brake(
            "LOI-2 Circularization (SPS)", seg_cap1.final_jd, seg_cap1.final_r, seg_cap1.final_v, m_cur, a_loi2,
            SPS_THRUST_N, SPS_ISP_S, "SPS AJ10-137", prev_segment=segments[-1], phase="finite_burn_loi2",
        )
        if tr_cap1 is not None:
            segments[-1] = tr_cap1
        segments.append(seg_loi2)
        maneuvers.append(rec_loi2)
        m_cur = seg_loi2.final_mass

        rm_f, vm_f = ephem.moon_geocentric_state(seg_loi2.final_jd)
        coe_m_final = rv_to_coe(seg_loi2.final_r - rm_f, seg_loi2.final_v - vm_f, GM_MOON)
        hp_moon_final = coe_m_final["rp_km"] - R_MOON
        ha_moon_final = coe_m_final["ra_km"] - R_MOON
        inc_moon_final = coe_m_final["inc_deg"]

        # Lunar orbit stay until ~1 rev before historical TEI
        t_loi2_s = 2.0 * math.pi * math.sqrt(a_loi2 ** 3 / GM_MOON)
        stay_s = max(t_loi2_s, (jd_tei_real - seg_loi2.final_jd) * SECONDS_PER_DAY - 0.5 * t_loi2_s)
        seg_stay = prop.propagate(
            seg_loi2.final_jd, seg_loi2.final_r, seg_loi2.final_v, stay_s,
            mass_kg=m_cur, phase="operational_lunar_orbit", rtol=1e-9, atol=1e-9, dense_step_s=600.0,
        )
        segments.append(seg_stay)
        branches = _build_apollo_branches(spec, ephem, eg, mg, seg_stay)

        # CSM mass after LM ascent-stage jettison before TEI
        m_tei = spec.csm_tei_kg
        seg_pre_tei, dv_tei_iner, _ = _solve_tei_departure(
            prop, seg_stay.final_jd, seg_stay.final_r, seg_stay.final_v, m_tei, t_loi2_s, jd_ei_real,
        )
        segments.append(seg_pre_tei)

        seg_tei, rec_tei, tr_pre_tei = prop.execute_targeted_finite_burn(
            "TEI (SPS)", seg_pre_tei.final_jd, seg_pre_tei.final_r, seg_pre_tei.final_v,
            m_tei, dv_tei_iner, "INERTIAL", SPS_THRUST_N, SPS_ISP_S, "SPS AJ10-137",
            prev_segment=segments[-1], phase="finite_burn_tei",
        )
        if tr_pre_tei is not None:
            segments[-1] = tr_pre_tei
        segments.append(seg_tei)
        maneuvers.append(rec_tei)
        jd_post_tei, r_post_tei, v_post_tei, m_post_tei = (
            seg_tei.final_jd, seg_tei.final_r, seg_tei.final_v, seg_tei.final_mass
        )

    # Transearth Coast + Return TCM to polish Earth Entry Interface (121.92 km, FPA ~ -6.5 deg)
    seg_ret_pre = prop.propagate(
        jd_post_tei, r_post_tei, v_post_tei, 22.0 * 3600.0,
        mass_kg=m_post_tei, phase="transearth_pre_tcm", rtol=1e-10, atol=1e-10, dense_step_s=1800.0,
    )
    segments.append(seg_ret_pre)
    jd_rtcm, r_rtcm, v_rtcm, m_rtcm = (
        seg_ret_pre.final_jd, seg_ret_pre.final_r, seg_ret_pre.final_v, seg_ret_pre.final_mass
    )
    rot_rtcm = vnb_frame(r_rtcm, v_rtcm)
    fast_prop = _make_fast_propagator(prop)

    hp_ret_target = _target_hp_for_ei_fpa(spec.ei_fpa_deg)

    def tcm_ret_res(dv_vnb: np.ndarray) -> np.ndarray:
        hp_t, _, _ = _propagate_to_return_perigee(
            prop, jd_rtcm, r_rtcm, v_rtcm + rot_rtcm @ dv_vnb, m_rtcm,
            max_days=3.8, rtol=1e-8,
        )
        return np.array([
            (hp_t - hp_ret_target) / 0.2,
            float(dv_vnb[0]) * 0.05,
            float(dv_vnb[1]) * 0.05,
            float(dv_vnb[2]) * 0.05,
        ])

    sol_rtcm = least_squares(
        tcm_ret_res, np.zeros(3), bounds=(-0.50, 0.50),
        x_scale=0.02, diff_step=1e-5, ftol=1e-6, xtol=1e-6, max_nfev=35,
    )
    tcm_ret_thrust = LMDE_THRUST_N if spec.is_apollo13_abort else SPS_THRUST_N
    tcm_ret_isp = LMDE_ISP_S if spec.is_apollo13_abort else SPS_ISP_S
    tcm_ret_eng = "TRW LMDE (43.9 kN)" if spec.is_apollo13_abort else "SPS AJ10-137"

    seg_rtcm, rec_rtcm, tr_ret_pre = prop.execute_targeted_finite_burn(
        "TCM-Return (Entry Corridor)", jd_rtcm, r_rtcm, v_rtcm, m_rtcm, sol_rtcm.x, "VNB",
        tcm_ret_thrust, tcm_ret_isp, tcm_ret_eng, prev_segment=segments[-1], phase="finite_burn_tcm_ret",
    )

    # Final Transearth Coast to Earth Entry Interface (121.92 km)
    seg_ei, ei_alt_km, ei_speed_kms, ei_fpa_deg = _propagate_to_earth_ei(
        prop, seg_rtcm.final_jd, seg_rtcm.final_r, seg_rtcm.final_v, seg_rtcm.final_mass,
        max_days=3.8, phase="transearth_coast", rtol=1e-10, dense_step_s=1800.0, save_dense=True,
    )

    # Stage-2 direct finite-burn EI FPA polish if residual > 0.15 deg or EI altitude missed
    if abs(ei_fpa_deg - spec.ei_fpa_deg) > 0.15 or abs(ei_alt_km - EI_ALT_KM) > 1.0:
        def tcm_fpa_res(dv_vnb: np.ndarray) -> np.ndarray:
            sb_try, _, _ = prop.execute_targeted_finite_burn(
                "TCM-Return-Try", jd_rtcm, r_rtcm, v_rtcm, m_rtcm, dv_vnb, "VNB",
                tcm_ret_thrust, tcm_ret_isp, tcm_ret_eng, prev_segment=None, phase="finite_burn_tcm_ret",
            )
            _, alt_t, _, fpa_t = _propagate_to_earth_ei(
                prop, sb_try.final_jd, sb_try.final_r, sb_try.final_v, sb_try.final_mass,
                max_days=3.8, phase="transearth_try", rtol=1e-8, dense_step_s=3600.0, save_dense=False,
            )
            return np.array([
                (alt_t - EI_ALT_KM) / 5.0,
                (fpa_t - spec.ei_fpa_deg) / 0.05,
                float(dv_vnb[0]) * 0.002,
                float(dv_vnb[1]) * 0.002,
                float(dv_vnb[2]) * 0.002,
            ])

        sol_fpa = least_squares(
            tcm_fpa_res, sol_rtcm.x, bounds=(-0.50, 0.50),
            x_scale=0.01, diff_step=1e-5, ftol=1e-5, xtol=1e-5, max_nfev=15,
        )
        seg_rtcm, rec_rtcm, tr_ret_pre = prop.execute_targeted_finite_burn(
            "TCM-Return (Entry Corridor)", jd_rtcm, r_rtcm, v_rtcm, m_rtcm, sol_fpa.x, "VNB",
            tcm_ret_thrust, tcm_ret_isp, tcm_ret_eng, prev_segment=segments[-1], phase="finite_burn_tcm_ret",
        )
        seg_ei, ei_alt_km, ei_speed_kms, ei_fpa_deg = _propagate_to_earth_ei(
            prop, seg_rtcm.final_jd, seg_rtcm.final_r, seg_rtcm.final_v, seg_rtcm.final_mass,
            max_days=3.8, phase="transearth_coast", rtol=1e-10, dense_step_s=1800.0, save_dense=True,
        )

    if tr_ret_pre is not None:
        segments[-1] = tr_ret_pre
    segments.append(seg_rtcm)
    maneuvers.append(rec_rtcm)
    segments.append(seg_ei)

    total_dv = sum(m.dv_mag_ms for m in maneuvers)
    spacecraft_dv = sum(m.dv_mag_ms for m in maneuvers if "S-IVB" not in m.name)
    prop_used = sum(m.propellant_used_kg for m in maneuvers)
    loi1_offset_h = (jd_p_moon - jd_loi1_real) * 24.0
    ei_offset_h = (float(seg_ei.final_jd) - jd_ei_real) * 24.0
    converged = (
        abs(ei_alt_km - EI_ALT_KM) < 10.0
        and abs(ei_fpa_deg - spec.ei_fpa_deg) < 1.0
        and abs(hp_moon_final - spec.loi2_hp_km) < 40.0
    )

    summary = {
        "mission_id": spec.mission_id,
        "name_cn": spec.name_cn,
        "name_en": spec.name_en,
        "launch_utc": spec.launch_utc,
        "tli_utc": spec.tli_utc,
        "lunar_arrival_utc": jd_tdb_to_utc_iso(jd_p_moon),
        "loi1_epoch_offset_h": round(loi1_offset_h, 2),
        "ei_utc": jd_tdb_to_utc_iso(float(seg_ei.final_jd)),
        "ei_epoch_offset_h": round(ei_offset_h, 2),
        "total_tof_days": round(float(seg_ei.final_jd) - utc_to_jd_tdb(spec.launch_utc), 3),
        "final_hp_moon_km": round(hp_moon_final, 2),
        "final_ha_moon_km": round(ha_moon_final, 2),
        "final_inc_moon_deg": round(inc_moon_final, 2),
        "ei_alt_km": round(ei_alt_km, 2),
        "ei_speed_kms": round(ei_speed_kms, 3),
        "ei_speed_hist_kms": round(spec.ei_speed_kms, 3),
        "ei_fpa_deg": round(ei_fpa_deg, 2),
        "ei_fpa_hist_deg": spec.ei_fpa_deg,
        "total_dv_ms": round(total_dv, 2),
        "spacecraft_dv_ms": round(spacecraft_dv, 2),
        "propellant_used_kg": round(prop_used, 2),
        "s4b_tli_mass_kg": round(spec.s4b_tli_start_kg, 1),
        "csm_lm_loi_mass_kg": round(spec.csm_lm_loi_kg, 1),
        "csm_tei_mass_kg": round(spec.csm_tei_kg, 1),
        "cm_entry_mass_kg": round(spec.cm_entry_kg, 1),
        "converged": converged,
    }
    return MissionResult(
        mission_id=spec.mission_id,
        folder_name=spec.folder_name,
        name_cn=spec.name_cn,
        name_en=spec.name_en,
        object_id=spec.object_id,
        launch_utc=spec.launch_utc,
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
        converged=converged,
        branches=branches,
    )
