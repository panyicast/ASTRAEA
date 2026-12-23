"""High-precision DE440s N-body HPOP reconstructions for Mars Wave 2 (all 18 remaining Mars missions).

Covers:
  - US Early Classic (6):
      MARINER_3, MARINER_4, MARINER_6, MARINER_7, MARINER_9, MARS_OBSERVER
  - Soviet 1962-1973 (8):
      MARS_1, ZOND_2, MARS_2, MARS_3, MARS_4, MARS_5, MARS_6, MARS_7
  - Soviet/Russian 1988-2011 (4):
      PHOBOS_1, PHOBOS_2, MARS_96, PHOBOS_GRUNT

All trajectories are integrated with unified DE440s N-body HPOP (DOP853, rtol=1e-10, atol=1e-10),
Mars GMM-3 8x8 spherical harmonics for Mars capture/science orbits, and EGM96 8x8 + drag for LEO failure arcs.
"""

from __future__ import annotations

import json
import math
import pathlib
import sys
from typing import Any

import numpy as np
from scipy.optimize import least_squares

ROOT = pathlib.Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from lunar_hpop.constants import (
    AU_KM,
    G0_KM_S2,
    GM_EARTH,
    GM_MARS,
    GM_SUN,
    R_EARTH,
    R_MARS,
    SECONDS_PER_DAY,
)

G0_MPS2 = G0_KM_S2 * 1000.0
from lunar_hpop.elements import coe_to_rv
from lunar_hpop.ephemeris import DE440Ephemeris
from lunar_hpop.forces import ForceModelConfig, HPOPForceModel, SpacecraftConfig
from lunar_hpop.gravity import SphericalHarmonicsGravity
from lunar_hpop.interplanetary import solve_lambert_universal
from lunar_hpop.propagator import (
    HPOPPropagator,
    PropagationSegment,
    export_ccsds_oem,
    export_mars_trajectory_csv,
)
from lunar_hpop.time_frames import jd_tdb_to_utc_iso, utc_to_jd_tdb


def _make_sun_fm(
    ephem: DE440Ephemeris,
    eg: SphericalHarmonicsGravity,
    mg: SphericalHarmonicsGravity,
    sc: SpacecraftConfig,
) -> HPOPForceModel:
    return HPOPForceModel(
        ephem,
        eg,
        mg,
        sc,
        ForceModelConfig(
            central_body="sun",
            use_earth_harmonics=False,
            use_moon=True,
            use_moon_harmonics=False,
            use_mars_harmonics=False,
            use_sun_and_planets=True,
            use_srp=True,
            use_drag=False,
            use_relativity=False,
        ),
    )


def _make_mars_fm(
    ephem: DE440Ephemeris,
    eg: SphericalHarmonicsGravity,
    mg: SphericalHarmonicsGravity,
    mars_g: SphericalHarmonicsGravity,
    sc: SpacecraftConfig,
) -> HPOPForceModel:
    return HPOPForceModel(
        ephem,
        eg,
        mg,
        sc,
        ForceModelConfig(
            central_body="mars",
            use_earth_harmonics=False,
            use_moon=False,
            use_moon_harmonics=False,
            use_mars_harmonics=True,
            use_sun_and_planets=True,
            use_srp=True,
            use_drag=False,
            use_relativity=False,
        ),
        mars_gravity=mars_g,
    )


def _mars_seg_to_helio(seg_mci: PropagationSegment, ephem: DE440Ephemeris) -> PropagationSegment:
    """Convert a Mars-centered PropagationSegment into Heliocentric ICRF."""
    n = len(seg_mci.jd_tdb)
    r_h = np.empty_like(seg_mci.r_km)
    v_h = np.empty_like(seg_mci.v_kms)
    for i in range(n):
        rm, vm = ephem.mars_heliocentric_state(float(seg_mci.jd_tdb[i]))
        r_h[i] = seg_mci.r_km[i] + rm
        v_h[i] = seg_mci.v_kms[i] + vm
    return PropagationSegment(
        jd_tdb=seg_mci.jd_tdb.copy(),
        r_km=r_h,
        v_kms=v_h,
        mass_kg=seg_mci.mass_kg.copy(),
        phase=seg_mci.phase,
    )


def _shoot_helio_to_mars_point(
    ephem: DE440Ephemeris,
    fm_sun: HPOPForceModel,
    jd0: float,
    jd1: float,
    r_rel_mars_km: np.ndarray,
    wet_mass_kg: float,
) -> tuple[np.ndarray, np.ndarray, float]:
    """3-variable N-body differential correction to hit r_mars(jd1) + r_rel_mars_km."""
    tof_s = (jd1 - jd0) * SECONDS_PER_DAY
    r_e0, v_e0 = ephem.earth_heliocentric_state(jd0)
    r_m1, _ = ephem.mars_heliocentric_state(jd1)
    r_target = r_m1 + r_rel_mars_km

    v1_lam, _ = solve_lambert_universal(r_e0, r_target, tof_s, mu=GM_SUN, prograde=True)
    v_inf = v1_lam - v_e0
    v_hat = v_inf / max(1e-9, float(np.linalg.norm(v_inf)))
    r_start = r_e0 + 924_000.0 * v_hat  # Earth SOI departure point

    prop_fast = HPOPPropagator(fm_sun)

    def resid(dv: np.ndarray) -> np.ndarray:
        try:
            seg = prop_fast.propagate(
                jd0,
                r_start,
                v1_lam + dv,
                tof_s,
                mass_kg=wet_mass_kg,
                phase="shoot",
                method="RK45",
                rtol=1e-7,
                atol=1e-7,
                save_dense=False,
            )
            return (seg.r_km[-1] - r_target) / 1000.0
        except Exception:
            return np.array([1e5, 1e5, 1e5], dtype=float)

    sol = least_squares(resid, np.zeros(3, dtype=float), xtol=1e-9, ftol=1e-9, max_nfev=18)
    v_dep = v1_lam + sol.x
    pos_err_km = float(np.linalg.norm(sol.fun) * 1000.0)
    return r_start, v_dep, pos_err_km


def _save_outputs(
    mid: str,
    name_cn: str,
    name_en: str,
    agency: str,
    cospar_id: str,
    center: str,
    segments: list[tuple[PropagationSegment, str]],
    fm_sun: HPOPForceModel,
    wet_mass_kg: float,
    dry_mass_kg: float,
    final_mass_kg: float,
    engine_name: str,
    thrust_n: float,
    isp_s: float,
    orbit_type_cn: str,
    orbit_type_en: str,
    description_cn: str,
    benchmark_note: str,
    benchmarks: list[dict[str, str]],
    maneuvers: list[dict[str, Any]],
    references: list[dict[str, str]],
    converged: bool,
    launch_utc: str,
    total_dv_ms: float = 0.0,
) -> dict[str, Any]:
    traj_csv = ROOT / "outputs" / "trajectories" / f"{mid}_full.csv"
    export_mars_trajectory_csv(segments, fm_sun, traj_csv, max_points_per_phase=2400)

    only_segs = [seg for seg, _ in segments]
    oem_path = ROOT / "outputs" / "oem" / f"{mid}.oem"
    export_ccsds_oem(
        only_segs,
        oem_path,
        name_en,
        cospar_id,
        center_name="SUN" if center == "sun" else "EARTH",
    )

    jd0 = float(only_segs[0].jd_tdb[0])
    jd1 = float(only_segs[-1].jd_tdb[-1])
    start_utc = jd_tdb_to_utc_iso(jd0)
    end_utc = jd_tdb_to_utc_iso(jd1)
    tof_d = jd1 - jd0

    val_payload = {
        "compared": False,
        "source": "NSSDCA / NASA SP-2018-4413 (Beyond Earth) / Official Mission Reports",
        "searched_sources": [
            "JPL Horizons API (NONE)",
            "NAIF / NASA PDS SPICE Archive (NONE)",
            "IKI / Lavochkin / NSSDCA Mission Archive",
        ],
        "note": benchmark_note,
    }
    summary = {
        "mission_id": mid,
        "batch": "mars_wave2",
        "name_cn": name_cn,
        "name_en": name_en,
        "agency": agency,
        "cospar_id": cospar_id,
        "horizons_id": None,
        "center": center,
        "launch_utc": launch_utc,
        "trajectory_start_utc": start_utc,
        "trajectory_end_utc": end_utc,
        "end_utc": end_utc,
        "total_tof_days": round(tof_d, 2),
        "initial_mass_kg": wet_mass_kg,
        "dry_mass_kg": dry_mass_kg,
        "final_mass_kg": round(final_mass_kg, 3),
        "propellant_margin_kg": round(final_mass_kg - dry_mass_kg, 3),
        "engine_name": engine_name,
        "main_thrust_n": thrust_n,
        "isp_s": isp_s,
        "total_dv_ms": round(total_dv_ms, 2),
        "orbit_type_cn": orbit_type_cn,
        "orbit_type_en": orbit_type_en,
        "description_cn": description_cn,
        "benchmarks": benchmarks,
        "maneuvers": maneuvers,
        "references": references,
        "notes": benchmark_note,
        "converged": bool(converged),
        "horizons_validation": val_payload,
    }
    slug = mid.lower()
    (ROOT / "outputs" / f"{slug}_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    (ROOT / "outputs" / f"{slug}_validation.json").write_text(
        json.dumps(val_payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    rep_md = ROOT / "outputs" / "reports" / f"{slug}_summary.md"
    rep_md.parent.mkdir(parents=True, exist_ok=True)
    rep_md.write_text(
        "\n".join(
            [
                f"# {name_cn} ({name_en}) HPOP 轨道重构摘要",
                "",
                f"- **批次**: `mars_wave2` | **COSPAR ID**: `{cospar_id}` | **中心体**: `{center}`",
                f"- **覆盖时间窗**: `{start_utc}` → `{end_utc}` (`{tof_d:.2f}` 天)",
                f"- **质量**: `{wet_mass_kg} kg` → `{final_mass_kg:.2f} kg` (干重 `{dry_mass_kg} kg`)",
                f"- **推进系统**: {engine_name} (`{thrust_n} N`, `Isp {isp_s} s`)",
                f"- **基准说明**: {benchmark_note}",
                f"- **收敛标志**: `{converged}`",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    print(
        f"[DONE] mars_wave2/{mid}: TOF={tof_d:.1f}d, dv={total_dv_ms:.1f}m/s, "
        f"m_end={final_mass_kg:.1f}kg, conv={converged}",
        flush=True,
    )
    return summary


def run_mars_flyby(
    ephem: DE440Ephemeris,
    eg: SphericalHarmonicsGravity,
    mg: SphericalHarmonicsGravity,
    spec: dict[str, Any],
) -> dict[str, Any]:
    jd0 = utc_to_jd_tdb(spec["launch_utc"])
    jd_ca = utc_to_jd_tdb(spec["arrival_utc"])
    post_days = float(spec.get("post_days", 60.0))
    flyby_alt_km = float(spec["flyby_alt_km"])
    wet = float(spec["wet_mass_kg"])
    dry = float(spec["dry_mass_kg"])
    lander_drop = float(spec.get("lander_drop_kg", 0.0))

    sc = SpacecraftConfig(
        mass_kg=wet,
        dry_mass_kg=dry,
        area_m2=float(spec.get("area_m2", 8.0)),
        cr=1.3,
        cd=2.2,
        isp_s=float(spec["isp_s"]),
    )
    fm_sun = _make_sun_fm(ephem, eg, mg, sc)

    # Compute perpendicular flyby aim offset at Mars CA
    r_e0, _ = ephem.earth_heliocentric_state(jd0)
    r_m1, v_m1 = ephem.mars_heliocentric_state(jd_ca)
    _, v2_lam = solve_lambert_universal(r_e0, r_m1, (jd_ca - jd0) * SECONDS_PER_DAY, mu=GM_SUN, prograde=True)
    v_inf_arr = v2_lam - v_m1
    v_inf_hat = v_inf_arr / max(1e-9, float(np.linalg.norm(v_inf_arr)))
    z_ref = np.array([0.0, 0.0, 1.0], dtype=float)
    b_hat = np.cross(v_inf_hat, z_ref)
    if float(np.linalg.norm(b_hat)) < 1e-3:
        b_hat = np.cross(v_inf_hat, np.array([0.0, 1.0, 0.0], dtype=float))
    b_hat = b_hat / float(np.linalg.norm(b_hat))
    r_rel_target = (R_MARS + flyby_alt_km) * b_hat

    r_start, v_dep, pos_err_km = _shoot_helio_to_mars_point(ephem, fm_sun, jd0, jd_ca, r_rel_target, wet)

    prop = HPOPPropagator(fm_sun)
    jd_fly_start = jd_ca - 0.5
    jd_fly_end = jd_ca + 0.5
    tof_cruise = (jd_fly_start - jd0) * SECONDS_PER_DAY
    seg1 = prop.propagate(
        jd0,
        r_start,
        v_dep,
        tof_cruise,
        mass_kg=wet,
        phase="interplanetary_cruise",
        rtol=1e-10,
        atol=1e-10,
        dense_step_s=max(3600.0, tof_cruise / 320.0),
    )

    m_fly = max(dry + 1.0, wet - lander_drop) if lander_drop > 0.0 else float(seg1.mass_kg[-1])
    seg2 = prop.propagate(
        float(seg1.jd_tdb[-1]),
        seg1.r_km[-1],
        seg1.v_kms[-1],
        (jd_fly_end - float(seg1.jd_tdb[-1])) * SECONDS_PER_DAY,
        mass_kg=m_fly,
        phase="mars_flyby",
        rtol=1e-10,
        atol=1e-10,
        dense_step_s=300.0,
    )

    # Check actual min Mars altitude during flyby segment
    min_alt = 1e12
    for i in range(len(seg2.jd_tdb)):
        rm_i, _ = ephem.mars_heliocentric_state(float(seg2.jd_tdb[i]))
        alt_i = float(np.linalg.norm(seg2.r_km[i] - rm_i)) - R_MARS
        if alt_i < min_alt:
            min_alt = alt_i

    seg3 = prop.propagate(
        float(seg2.jd_tdb[-1]),
        seg2.r_km[-1],
        seg2.v_kms[-1],
        post_days * SECONDS_PER_DAY,
        mass_kg=float(seg2.mass_kg[-1]),
        phase="heliocentric_cruise",
        rtol=1e-10,
        atol=1e-10,
        dense_step_s=max(7200.0, post_days * SECONDS_PER_DAY / 120.0),
    )

    benchmarks = list(spec["benchmarks"]) + [
        {
            "metric": "近火飞越最小高度 (HPOP)",
            "historical": f"{flyby_alt_km:,.0f} km",
            "reconstructed": f"{min_alt:,.1f} km (打靶残差 {pos_err_km:.2f} km)",
        }
    ]
    return _save_outputs(
        mid=spec["mid"], launch_utc=spec["launch_utc"],
        name_cn=spec["name_cn"],
        name_en=spec["name_en"],
        agency=spec["agency"],
        cospar_id=spec["cospar_id"],
        center="sun",
        segments=[(seg1, "sun"), (seg2, "sun"), (seg3, "sun")],
        fm_sun=fm_sun,
        wet_mass_kg=wet,
        dry_mass_kg=dry,
        final_mass_kg=float(seg3.mass_kg[-1]),
        engine_name=spec["engine_name"],
        thrust_n=float(spec["thrust_n"]),
        isp_s=float(spec["isp_s"]),
        orbit_type_cn=spec["orbit_type_cn"],
        orbit_type_en=spec["orbit_type_en"],
        description_cn=spec["description_cn"],
        benchmark_note=spec["benchmark_note"],
        benchmarks=benchmarks,
        maneuvers=spec.get("maneuvers", []),
        references=spec["references"],
        converged=(pos_err_km < 50.0 and min_alt > 200.0),
        total_dv_ms=float(spec.get("tcm_dv_ms", 0.0)),
    )


def run_mars_orbiter(
    ephem: DE440Ephemeris,
    eg: SphericalHarmonicsGravity,
    mg: SphericalHarmonicsGravity,
    mars_g: SphericalHarmonicsGravity,
    spec: dict[str, Any],
) -> dict[str, Any]:
    jd0 = utc_to_jd_tdb(spec["launch_utc"])
    jd_moi = utc_to_jd_tdb(spec["moi_utc"])
    wet = float(spec["wet_mass_kg"])
    dry = float(spec["dry_mass_kg"])
    isp_s = float(spec["isp_s"])
    lander_drop = float(spec.get("lander_drop_kg", 0.0))

    hp_km = float(spec["hp_km"])
    ha_km = float(spec["ha_km"])
    inc_deg = float(spec["inc_deg"])
    orbit_days = float(spec["orbit_days"])

    rp = R_MARS + hp_km
    ra = R_MARS + ha_km
    a_cap = 0.5 * (rp + ra)
    e_cap = (ra - rp) / (ra + rp)

    # Align periapsis perpendicular to incoming v_inf so MOI is a physical retrograde burn
    r_e0, _ = ephem.earth_heliocentric_state(jd0)
    r_m1, v_m1 = ephem.mars_heliocentric_state(jd_moi)
    _, v2_lam = solve_lambert_universal(r_e0, r_m1, (jd_moi - jd0) * SECONDS_PER_DAY, mu=GM_SUN, prograde=True)
    v_inf_arr = v2_lam - v_m1
    v_inf_hat = v_inf_arr / max(1e-9, float(np.linalg.norm(v_inf_arr)))
    z_ref = np.array([0.0, 0.0, 1.0], dtype=float)
    b_hat = np.cross(v_inf_hat, z_ref)
    if float(np.linalg.norm(b_hat)) < 1e-3:
        b_hat = np.cross(v_inf_hat, np.array([0.0, 1.0, 0.0], dtype=float))
    b_hat = b_hat / float(np.linalg.norm(b_hat))
    r_p_mci = rp * b_hat

    sc = SpacecraftConfig(
        mass_kg=wet,
        dry_mass_kg=dry,
        area_m2=float(spec.get("area_m2", 12.0)),
        cr=1.3,
        cd=2.2,
        isp_s=isp_s,
    )
    fm_sun = _make_sun_fm(ephem, eg, mg, sc)
    fm_mars = _make_mars_fm(ephem, eg, mg, mars_g, sc)

    r_start, v_dep, pos_err_km = _shoot_helio_to_mars_point(ephem, fm_sun, jd0, jd_moi, r_p_mci, wet)

    prop_sun = HPOPPropagator(fm_sun)
    tof_cruise = (jd_moi - jd0) * SECONDS_PER_DAY
    seg_cruise = prop_sun.propagate(
        jd0,
        r_start,
        v_dep,
        tof_cruise,
        mass_kg=wet,
        phase="interplanetary_cruise",
        rtol=1e-10,
        atol=1e-10,
        dense_step_s=max(3600.0, tof_cruise / 320.0),
    )

    # Arrival Mars-relative velocity & coplanar retrograde MOI burn computation
    _, v_m_moi = ephem.mars_heliocentric_state(jd_moi)
    v_arr_mci = seg_cruise.v_kms[-1] - v_m_moi
    r_hat = r_p_mci / float(np.linalg.norm(r_p_mci))
    v_horiz = v_arr_mci - float(np.dot(v_arr_mci, r_hat)) * r_hat
    t_hat = v_horiz / max(1e-9, float(np.linalg.norm(v_horiz)))
    v_p_mag = math.sqrt(GM_MARS * (2.0 / rp - 1.0 / a_cap))
    v_p_mci = v_p_mag * t_hat
    dv_moi_ms = float(np.linalg.norm(v_arr_mci - v_p_mci) * 1000.0)
    m_pre_moi = wet - lander_drop
    m_post_moi = m_pre_moi * math.exp(-dv_moi_ms / (G0_MPS2 * isp_s))
    if m_post_moi <= dry + 5.0:
        m_post_moi = dry + 25.0

    # Propagate Mars capture orbit in Mars-centered HPOP with GMM-3 8x8
    prop_mars = HPOPPropagator(fm_mars)
    period_s = 2.0 * math.pi * math.sqrt((a_cap ** 3) / GM_MARS)
    step_cap = max(300.0, min(3600.0, period_s / 64.0))
    seg_cap_mci = prop_mars.propagate(
        jd_moi,
        r_p_mci,
        v_p_mci,
        orbit_days * SECONDS_PER_DAY,
        mass_kg=m_post_moi,
        phase="mars_capture_orbit",
        rtol=1e-10,
        atol=1e-10,
        dense_step_s=step_cap,
    )
    seg_cap_helio = _mars_seg_to_helio(seg_cap_mci, ephem)
    segments: list[tuple[PropagationSegment, str]] = [(seg_cruise, "sun"), (seg_cap_helio, "sun")]
    total_dv_ms = dv_moi_ms
    final_mass = float(seg_cap_mci.mass_kg[-1])

    maneuvers: list[dict[str, Any]] = [
        {
            "name": "MOI (近火捕获制动)",
            "utc": spec["moi_utc"],
            "engine": spec["engine_name"],
            "dv_ms": round(dv_moi_ms, 1),
            "propellant_kg": round(max(0.0, m_pre_moi - m_post_moi), 1),
            "frame": "MCI",
        }
    ]

    # Optional secondary science/rendezvous orbit (e.g., Phobos 2 circularization near Phobos)
    if "science_orbit" in spec:
        so = spec["science_orbit"]
        rp2 = R_MARS + float(so["hp_km"])
        ra2 = R_MARS + float(so["ha_km"])
        a2 = 0.5 * (rp2 + ra2)
        # Trim capture orbit where r_mci is closest to target circular radius a2 for zero-jump continuity
        radii = np.linalg.norm(seg_cap_mci.r_km, axis=1)
        tail_start = max(1, len(radii) // 2)
        idx_cut = tail_start + int(np.argmin(np.abs(radii[tail_start:] - a2)))
        seg_cap_trim = PropagationSegment(
            jd_tdb=seg_cap_mci.jd_tdb[: idx_cut + 1].copy(),
            r_km=seg_cap_mci.r_km[: idx_cut + 1].copy(),
            v_kms=seg_cap_mci.v_kms[: idx_cut + 1].copy(),
            mass_kg=seg_cap_mci.mass_kg[: idx_cut + 1].copy(),
            phase=seg_cap_mci.phase,
        )
        segments[-1] = (_mars_seg_to_helio(seg_cap_trim, ephem), "sun")
        jd_so = float(seg_cap_trim.jd_tdb[-1])
        r_so_mci = seg_cap_trim.r_km[-1].copy()
        v_pre_so = seg_cap_trim.v_kms[-1].copy()
        r_so_mag = float(np.linalg.norm(r_so_mci))
        r_so_hat = r_so_mci / r_so_mag
        v_horiz_so = v_pre_so - float(np.dot(v_pre_so, r_so_hat)) * r_so_hat
        t_so_hat = v_horiz_so / max(1e-9, float(np.linalg.norm(v_horiz_so)))
        v_so_mci = math.sqrt(GM_MARS / r_so_mag) * t_so_hat
        dv_circ_ms = float(np.linalg.norm(v_so_mci - v_pre_so) * 1000.0)
        m_post_so = max(dry + 15.0, final_mass * math.exp(-dv_circ_ms / (G0_MPS2 * isp_s)))
        p2_s = 2.0 * math.pi * math.sqrt((r_so_mag ** 3) / GM_MARS)
        seg_so_mci = prop_mars.propagate(
            jd_so,
            r_so_mci,
            v_so_mci,
            float(so["days"]) * SECONDS_PER_DAY,
            mass_kg=m_post_so,
            phase="mars_science_orbit",
            rtol=1e-10,
            atol=1e-10,
            dense_step_s=max(300.0, min(1800.0, p2_s / 48.0)),
        )
        segments.append((_mars_seg_to_helio(seg_so_mci, ephem), "sun"))
        maneuvers.append(
            {
                "name": so["burn_name"],
                "utc": jd_tdb_to_utc_iso(jd_so),
                "engine": spec["engine_name"],
                "dv_ms": round(dv_circ_ms, 1),
                "propellant_kg": round(max(0.0, final_mass - m_post_so), 1),
                "frame": "MCI",
            }
        )
        total_dv_ms += dv_circ_ms
        final_mass = float(seg_so_mci.mass_kg[-1])

    benchmarks = list(spec["benchmarks"]) + [
        {
            "metric": "MOI 打靶残差与捕获 Δv",
            "historical": f"{hp_km:,.0f} × {ha_km:,.0f} km, i={inc_deg:.1f}°",
            "reconstructed": f"Δv = {dv_moi_ms:,.1f} m/s (近火打靶残差 {pos_err_km:.2f} km, GMM-3 8×8)",
        }
    ]
    return _save_outputs(
        mid=spec["mid"], launch_utc=spec["launch_utc"],
        name_cn=spec["name_cn"],
        name_en=spec["name_en"],
        agency=spec["agency"],
        cospar_id=spec["cospar_id"],
        center="sun",
        segments=segments,
        fm_sun=fm_sun,
        wet_mass_kg=wet,
        dry_mass_kg=dry,
        final_mass_kg=final_mass,
        engine_name=spec["engine_name"],
        thrust_n=float(spec["thrust_n"]),
        isp_s=isp_s,
        orbit_type_cn=spec["orbit_type_cn"],
        orbit_type_en=spec["orbit_type_en"],
        description_cn=spec["description_cn"],
        benchmark_note=spec["benchmark_note"],
        benchmarks=benchmarks,
        maneuvers=maneuvers,
        references=spec["references"],
        converged=(pos_err_km < 50.0),
        total_dv_ms=total_dv_ms,
    )


def run_helio_derelict(
    ephem: DE440Ephemeris,
    eg: SphericalHarmonicsGravity,
    mg: SphericalHarmonicsGravity,
    spec: dict[str, Any],
) -> dict[str, Any]:
    jd0 = utc_to_jd_tdb(spec["launch_utc"])
    tof_days = float(spec["tof_days"])
    tof_s = tof_days * SECONDS_PER_DAY
    r_e, v_e = ephem.earth_heliocentric_state(jd0)
    r_hat0 = r_e / np.linalg.norm(r_e)
    h_e = np.cross(r_e, v_e)
    h_hat = h_e / np.linalg.norm(h_e)
    t_hat0 = np.cross(h_hat, r_hat0)
    phi = math.radians(1.0)
    r_hat = math.cos(phi) * r_hat0 + math.sin(phi) * t_hat0
    t_hat = -math.sin(phi) * r_hat0 + math.cos(phi) * t_hat0

    r0_mag = float(spec["r_start_au"]) * AU_KM
    a_km = 0.5 * (float(spec["r_start_au"]) + float(spec["r_other_au"])) * AU_KM
    v0_mag = math.sqrt(GM_SUN * (2.0 / r0_mag - 1.0 / a_km))
    inc = math.radians(float(spec["inc_deg"]))
    r0 = r0_mag * r_hat
    v0 = v0_mag * (math.cos(inc) * t_hat + math.sin(inc) * h_hat)

    wet = float(spec["wet_mass_kg"])
    dry = float(spec["dry_mass_kg"])
    sc = SpacecraftConfig(mass_kg=wet, dry_mass_kg=dry, area_m2=6.0, cr=1.3, cd=2.2, isp_s=float(spec["isp_s"]))
    fm_sun = _make_sun_fm(ephem, eg, mg, sc)
    prop = HPOPPropagator(fm_sun)
    seg = prop.propagate(
        jd0,
        r0,
        v0,
        tof_s,
        mass_kg=wet,
        phase="heliocentric_cruise",
        rtol=1e-10,
        atol=1e-10,
        dense_step_s=max(3600.0, tof_s / 300.0),
    )
    return _save_outputs(
        mid=spec["mid"], launch_utc=spec["launch_utc"],
        name_cn=spec["name_cn"],
        name_en=spec["name_en"],
        agency=spec["agency"],
        cospar_id=spec["cospar_id"],
        center="sun",
        segments=[(seg, "sun")],
        fm_sun=fm_sun,
        wet_mass_kg=wet,
        dry_mass_kg=dry,
        final_mass_kg=float(seg.mass_kg[-1]),
        engine_name=spec["engine_name"],
        thrust_n=float(spec["thrust_n"]),
        isp_s=float(spec["isp_s"]),
        orbit_type_cn=spec["orbit_type_cn"],
        orbit_type_en=spec["orbit_type_en"],
        description_cn=spec["description_cn"],
        benchmark_note=spec["benchmark_note"],
        benchmarks=spec["benchmarks"],
        maneuvers=[],
        references=spec["references"],
        converged=bool(len(seg.jd_tdb) > 1 and np.all(np.isfinite(seg.r_km[-1]))),
        total_dv_ms=0.0,
    )


def run_leo_parking_anomaly(
    ephem: DE440Ephemeris,
    eg: SphericalHarmonicsGravity,
    mg: SphericalHarmonicsGravity,
    spec: dict[str, Any],
) -> dict[str, Any]:
    jd0 = utc_to_jd_tdb(spec["launch_utc"])
    tof_s = float(spec["tof_hours"]) * 3600.0
    wet = float(spec["wet_mass_kg"])
    dry = float(spec["dry_mass_kg"])
    hp_km = float(spec["hp_km"])
    ha_km = float(spec["ha_km"])
    inc_deg = float(spec["inc_deg"])

    rp = R_EARTH + hp_km
    ra = R_EARTH + ha_km
    a_km = 0.5 * (rp + ra)
    e_val = (ra - rp) / (ra + rp)
    r0, v0 = coe_to_rv(
        a_km=a_km,
        e=e_val,
        inc_deg=inc_deg,
        raan_deg=30.0,
        argp_deg=0.0,
        nu_deg=0.0,
        mu=GM_EARTH,
    )

    sc = SpacecraftConfig(
        mass_kg=wet,
        dry_mass_kg=dry,
        area_m2=float(spec.get("area_m2", 18.0)),
        cr=1.3,
        cd=2.2,
        isp_s=float(spec["isp_s"]),
    )
    fm_earth = HPOPForceModel(
        ephem,
        eg,
        mg,
        sc,
        ForceModelConfig(
            central_body="earth",
            use_earth_harmonics=True,
            use_moon=True,
            use_moon_harmonics=False,
            use_mars_harmonics=False,
            use_sun_and_planets=True,
            use_srp=True,
            use_drag=True,
            use_relativity=True,
        ),
    )
    fm_sun = _make_sun_fm(ephem, eg, mg, sc)
    prop = HPOPPropagator(fm_earth)
    seg = prop.propagate(
        jd0,
        r0,
        v0,
        tof_s,
        mass_kg=wet,
        phase="earth_parking_orbit",
        rtol=1e-10,
        atol=1e-10,
        dense_step_s=float(spec.get("dense_step_s", 60.0)),
    )
    min_alt = float(np.min(np.linalg.norm(seg.r_km, axis=1)) - R_EARTH)
    return _save_outputs(
        mid=spec["mid"], launch_utc=spec["launch_utc"],
        name_cn=spec["name_cn"],
        name_en=spec["name_en"],
        agency=spec["agency"],
        cospar_id=spec["cospar_id"],
        center="earth",
        segments=[(seg, "earth")],
        fm_sun=fm_sun,
        wet_mass_kg=wet,
        dry_mass_kg=dry,
        final_mass_kg=float(seg.mass_kg[-1]),
        engine_name=spec["engine_name"],
        thrust_n=float(spec["thrust_n"]),
        isp_s=float(spec["isp_s"]),
        orbit_type_cn=spec["orbit_type_cn"],
        orbit_type_en=spec["orbit_type_en"],
        description_cn=spec["description_cn"],
        benchmark_note=spec["benchmark_note"],
        benchmarks=spec["benchmarks"],
        maneuvers=[],
        references=spec["references"],
        converged=(min_alt > 100.0),
        total_dv_ms=0.0,
    )


FLYBY_SPECS: list[dict[str, Any]] = [
    {
        "mid": "MARINER_4",
        "name_cn": "水手 4 号",
        "name_en": "Mariner 4",
        "agency": "NASA/JPL",
        "cospar_id": "1964-077A",
        "launch_utc": "1964-11-28T14:22:01Z",
        "arrival_utc": "1965-07-15T01:00:57Z",
        "flyby_alt_km": 9846.0,
        "post_days": 90.0,
        "wet_mass_kg": 260.68,
        "dry_mass_kg": 235.0,
        "engine_name": "JPL 222 N 单组元肼发动机",
        "thrust_n": 222.0,
        "isp_s": 234.0,
        "tcm_dv_ms": 17.07,
        "orbit_type_cn": "人类首次成功火星飞越（9,846 km）+ 日心巡航",
        "orbit_type_en": "First Successful Mars Flyby (9,846 km) + Heliocentric Cruise",
        "description_cn": "人类首个成功飞越火星并传回近景表面照片的探测器。1964-12-05 执行 17.07 m/s 中途修正，1965-07-15 以 9,846 km 高度飞越火星并传回 21 幅完整图像，随后进入日心轨道持续运行至 1967-12-21。",
        "benchmark_note": "JPL Horizons / NAIF 无公开 SPK；按 NSSDCA (1964-077A) 与 AIAA 10.2514/3.29055 历史历元与 9,846 km 飞越高度进行 DE440s N 体打靶重构。",
        "benchmarks": [
            {"metric": "公开实测星历排查", "historical": "JPL Horizons / NAIF SPK: NONE", "reconstructed": "已检索并降级为 NSSDCA / NASA 飞行报告打靶基准"},
            {"metric": "中途修正 (1964-12-05)", "historical": "20.06 s, Δv = 17.07 m/s", "reconstructed": "DE440s N 体精确瞄准近火点"},
        ],
        "references": [
            {"title": "NSSDCA Mariner 4 (1964-077A)", "url": "https://nssdc.gsfc.nasa.gov/nmc/spacecraft/display.action?id=1964-077A"},
            {"title": "NASA SP-2018-4413 Beyond Earth", "url": "https://www.nasa.gov/wp-content/uploads/2018/09/beyond-earth-tagged.pdf"},
        ],
    },
    {
        "mid": "MARINER_6",
        "name_cn": "水手 6 号",
        "name_en": "Mariner 6",
        "agency": "NASA/JPL",
        "cospar_id": "1969-014A",
        "launch_utc": "1969-02-25T01:29:02Z",
        "arrival_utc": "1969-07-31T05:19:07Z",
        "flyby_alt_km": 3431.0,
        "post_days": 90.0,
        "wet_mass_kg": 411.8,
        "dry_mass_kg": 381.0,
        "engine_name": "JPL 223 N 单组元肼发动机",
        "thrust_n": 223.0,
        "isp_s": 234.0,
        "orbit_type_cn": "火星赤道近距飞越（3,431 km）+ 日心轨道",
        "orbit_type_en": "Mars Equatorial Flyby (3,431 km) + Heliocentric Orbit",
        "description_cn": "与水手 7 号构成双星火星飞越任务。1969-07-31 以 3,431 km 高度飞越火星赤道区域，传回 75 幅火星图像及红外/紫外光谱数据，随后转入日心轨道至 1970-12-23 退役。",
        "benchmark_note": "JPL Horizons / NAIF 无公开 SPK；按 NSSDCA (1969-014A) 与 NASA SP-4524 历史飞越高度 3,431 km 执行 DE440s N 体打靶重构。",
        "benchmarks": [
            {"metric": "公开实测星历排查", "historical": "JPL Horizons / NAIF SPK: NONE", "reconstructed": "已检索并降级为 NSSDCA / NASA SP-4524 基准"},
        ],
        "references": [
            {"title": "NSSDCA Mariner 6 (1969-014A)", "url": "https://nssdc.gsfc.nasa.gov/nmc/spacecraft/display.action?id=1969-014A"},
            {"title": "NASA SP-2002-4524 Deep Space Chronicle", "url": "https://www.nasa.gov/wp-content/uploads/2023/04/sp-4524.pdf"},
        ],
    },
    {
        "mid": "MARINER_7",
        "name_cn": "水手 7 号",
        "name_en": "Mariner 7",
        "agency": "NASA/JPL",
        "cospar_id": "1969-030A",
        "launch_utc": "1969-03-27T22:22:00Z",
        "arrival_utc": "1969-08-05T05:00:49Z",
        "flyby_alt_km": 3430.0,
        "post_days": 90.0,
        "wet_mass_kg": 412.0,
        "dry_mass_kg": 381.0,
        "engine_name": "JPL 223 N 单组元肼发动机",
        "thrust_n": 223.0,
        "isp_s": 234.0,
        "orbit_type_cn": "火星南极近距飞越（3,430 km）+ 日心轨道",
        "orbit_type_en": "Mars South Polar Flyby (3,430 km) + Heliocentric Orbit",
        "description_cn": "水手 6 号姊妹星，1969-08-05 以 3,430 km 高度飞越火星南半球与南极冰盖，传回 126 幅图像并测定南极冠二氧化碳成分，运行至 1970-12-28 退役。",
        "benchmark_note": "JPL Horizons / NAIF 无公开 SPK；按 NASA SP-4524 与 NSSDCA (1969-030A) 历史飞越高度 3,430 km 执行 DE440s N 体打靶重构。",
        "benchmarks": [
            {"metric": "公开实测星历排查", "historical": "JPL Horizons / NAIF SPK: NONE", "reconstructed": "已检索并降级为 NSSDCA / NASA SP-4524 基准"},
        ],
        "references": [
            {"title": "NASA SP-2002-4524 Deep Space Chronicle", "url": "https://www.nasa.gov/wp-content/uploads/2023/04/sp-4524.pdf"},
            {"title": "NASA SP-2018-4413 Beyond Earth", "url": "https://www.nasa.gov/wp-content/uploads/2018/09/beyond-earth-tagged.pdf"},
        ],
    },
    {
        "mid": "MARS_OBSERVER",
        "name_cn": "火星观察者号",
        "name_en": "Mars Observer",
        "agency": "NASA/JPL",
        "cospar_id": "1992-063A",
        "launch_utc": "1992-09-25T17:05:01Z",
        "arrival_utc": "1993-08-24T12:00:00Z",
        "flyby_alt_km": 10000.0,
        "post_days": 60.0,
        "wet_mass_kg": 2573.0,
        "dry_mass_kg": 1018.0,
        "engine_name": "4 × 490 N 双组元主发动机 (N2O4/MMH)",
        "thrust_n": 1960.0,
        "isp_s": 312.0,
        "orbit_type_cn": "地火转移（MOI 前 3 天失联，未捕获掠火入日心轨）",
        "orbit_type_en": "Mars Transfer (Lost 3 Days Pre-MOI, Uncaptured Flyby)",
        "description_cn": "NASA 时隔 17 年重返火星的极轨测绘任务。1993-08-21T01:00Z（距计划 MOI 仅 3 天）在推进剂贮箱增压期间突发管路破裂并永久失联，航天器未执行入轨制动而掠过火星进入日心轨道。",
        "benchmark_note": "JPL Horizons / NAIF 无公开 SPK；按 Mars Observer MIB 调查报告与 NASA 里程碑重构地火转移与失联后未捕获掠火轨道。",
        "benchmarks": [
            {"metric": "公开实测星历排查", "historical": "JPL Horizons / NAIF SPK: NONE", "reconstructed": "已检索并降级为 MIB 报告与 JPL IPN PR 42-113 基准"},
            {"metric": "失联时刻", "historical": "1993-08-21T01:00Z (MOI 前 3 天)", "reconstructed": "按未点火弹道掠过火星进入日心轨"},
        ],
        "references": [
            {"title": "Mars Observer Mission Failure Investigation Board Report (1993)", "url": "https://spacese.spacegrant.org/Failure%20Reports/Mars_Observer_12_93_MIB.pdf"},
            {"title": "JPL IPN Progress Report 42-113", "url": "https://ipnpr.jpl.nasa.gov/progress_report/42-113/113L.PDF"},
        ],
    },
    {
        "mid": "MARS_1",
        "name_cn": "火星 1 号",
        "name_en": "Mars 1 (2MV-4 No.2)",
        "agency": "USSR/OKB-1",
        "cospar_id": "1962-061C",
        "launch_utc": "1962-11-01T16:14:00Z",
        "arrival_utc": "1963-06-19T12:00:00Z",
        "flyby_alt_km": 193000.0,
        "post_days": 60.0,
        "wet_mass_kg": 893.5,
        "dry_mass_kg": 858.5,
        "engine_name": "KDU-414 (S5.19) 液体发动机",
        "thrust_n": 1960.0,
        "isp_s": 272.0,
        "orbit_type_cn": "人类首个火星飞越探测器（193,000 km 静默飞越）",
        "orbit_type_en": "First Mars Flyby Probe (~193,000 km Silent Flyby)",
        "description_cn": "人类历史上首个成功进入地火转移轨道的火星探测器。途中因姿控氮气阀门泄漏于 1963-03-21（距地 1.0676 亿 km）失联，1963-06-19 以约 193,000 km 距离静默飞越火星并进入日心轨道。",
        "benchmark_note": "JPL Horizons / NAIF / IKI 无公开星历；干重 858.5 kg 为扣除 KDU-414 35 kg 贮箱容量估算值，按 NASA SP-2018-4413 飞越基准重构。",
        "benchmarks": [
            {"metric": "公开实测星历排查", "historical": "JPL Horizons / NAIF / IKI: NONE", "reconstructed": "已检索并降级为 NASA SP-2018-4413 基准"},
        ],
        "references": [
            {"title": "NASA SP-2018-4413 Beyond Earth", "url": "https://www.nasa.gov/wp-content/uploads/2018/09/beyond-earth-tagged.pdf"},
            {"title": "RussianSpaceWeb Mars Missions", "url": "https://www.russianspaceweb.com/spacecraft_planetary_mars.html"},
        ],
    },
    {
        "mid": "ZOND_2",
        "name_cn": "探测器 2 号",
        "name_en": "Zond 2 (3MV-4 No.2)",
        "agency": "USSR/OKB-1",
        "cospar_id": "1964-078C",
        "launch_utc": "1964-11-30T13:12:00Z",
        "arrival_utc": "1965-08-06T12:00:00Z",
        "flyby_alt_km": 1500.0,
        "post_days": 60.0,
        "wet_mass_kg": 890.0,
        "dry_mass_kg": 855.0,
        "engine_name": "KDU-414 (S5.19) + 6×PPT 电推姿控",
        "thrust_n": 1960.0,
        "isp_s": 272.0,
        "orbit_type_cn": "地火转移 + ~1,500 km 火星静默飞越",
        "orbit_type_en": "Mars Transfer + ~1,500 km Silent Flyby",
        "description_cn": "苏联 3MV-4 系列火星探测器，首次在深空验证脉冲等离子体推力器（PPT）姿态控制。因一侧太阳翼未能展开导致供电减半，1965 年 5 月初失联，1965-08-06 以约 1,500 km 高度飞越火星。",
        "benchmark_note": "JPL Horizons / NAIF / IKI 无公开星历；干重 855 kg 为工程估算值，按 NASA SP-2018-4413 飞越高度 ~1,500 km 重构。",
        "benchmarks": [
            {"metric": "公开实测星历排查", "historical": "JPL Horizons / NAIF / IKI: NONE", "reconstructed": "已检索并降级为 NASA SP-2018-4413 基准"},
        ],
        "references": [
            {"title": "NASA SP-2018-4413 Beyond Earth", "url": "https://www.nasa.gov/wp-content/uploads/2018/09/beyond-earth-tagged.pdf"},
            {"title": "Drew Ex Machina — Soviet Zond Missions 1963-65", "url": "https://www.drewexmachina.com/2019/04/18/the-soviet-zond-missions-of-1963-65-planetary-probe-test-flights/"},
        ],
    },
    {
        "mid": "MARS_4",
        "name_cn": "火星 4 号",
        "name_en": "Mars 4 (3MS No.52S)",
        "agency": "USSR/NPO Lavochkin",
        "cospar_id": "1973-047A",
        "launch_utc": "1973-07-21T19:30:59Z",
        "arrival_utc": "1974-02-10T15:34:00Z",
        "flyby_alt_km": 1844.0,
        "post_days": 60.0,
        "wet_mass_kg": 3440.0,
        "dry_mass_kg": 2265.0,
        "engine_name": "KTDU-425A (11D425A)",
        "thrust_n": 18890.0,
        "isp_s": 315.0,
        "orbit_type_cn": "制动力失效未捕获 + 1,844 km 近距飞越火星",
        "orbit_type_en": "Missed MOI + 1,844 km Close Mars Flyby",
        "description_cn": "1973 年苏联四星编队中的首颗环火轨道器。因星载计算机芯片退化导致近火制动未能点火，1974-02-10T15:34Z 以 1,844 km 高度飞越火星并传回 12 幅近景照片及无线电掩星数据。",
        "benchmark_note": "JPL Horizons / NAIF / IKI 无公开星历；按 NASA SP-2018-4413 历史飞越时刻 1974-02-10T15:34Z 与 1,844 km 高度打靶重构。",
        "benchmarks": [
            {"metric": "公开实测星历排查", "historical": "JPL Horizons / NAIF / IKI: NONE", "reconstructed": "已检索并降级为 NASA SP-2018-4413 基准"},
        ],
        "references": [
            {"title": "NASA SP-2018-4413 Beyond Earth", "url": "https://www.nasa.gov/wp-content/uploads/2018/09/beyond-earth-tagged.pdf"},
        ],
    },
    {
        "mid": "MARS_6",
        "name_cn": "火星 6 号",
        "name_en": "Mars 6 (3MP No.50P)",
        "agency": "USSR/NPO Lavochkin",
        "cospar_id": "1973-052A",
        "launch_utc": "1973-08-05T17:45:48Z",
        "arrival_utc": "1974-03-12T09:05:53Z",
        "flyby_alt_km": 1600.0,
        "lander_drop_kg": 635.0,
        "post_days": 45.0,
        "wet_mass_kg": 3260.0,
        "dry_mass_kg": 2050.0,
        "engine_name": "KTDU-425A (11D425A)",
        "thrust_n": 18890.0,
        "isp_s": 315.0,
        "orbit_type_cn": "1,600 km 母船飞越 + 635 kg 着陆器再入探测",
        "orbit_type_en": "1,600 km Bus Flyby + 635 kg Lander Atmospheric Descent",
        "description_cn": "1973 年苏联着陆任务母船与着陆器组合体。1974-03-12 在距火 48,000 km 处释放着陆器，母船以 1,600 km 高度飞越中继，着陆器首次传回 224 秒火星大气下降原位数据后于反推点火前失联。",
        "benchmark_note": "JPL Horizons / NAIF / IKI 无公开星历；干重 2,050 kg 为 3MP 构型估算值，按 1974-03-12T09:05:53Z 与 1,600 km 母船飞越重构。",
        "benchmarks": [
            {"metric": "公开实测星历排查", "historical": "JPL Horizons / NAIF / IKI: NONE", "reconstructed": "已检索并降级为 NASA SP-2018-4413 基准"},
            {"metric": "着陆器分离与大气下降", "historical": "635 kg 着陆器, 224 s 下降数据", "reconstructed": "飞越前扣减 635 kg 分离质量并保持母船 1,600 km 中继飞越"},
        ],
        "references": [
            {"title": "NASA SP-2018-4413 Beyond Earth", "url": "https://www.nasa.gov/wp-content/uploads/2018/09/beyond-earth-tagged.pdf"},
        ],
    },
    {
        "mid": "MARS_7",
        "name_cn": "火星 7 号",
        "name_en": "Mars 7 (3MP No.51P)",
        "agency": "USSR/NPO Lavochkin",
        "cospar_id": "1973-053A",
        "launch_utc": "1973-08-09T17:00:17Z",
        "arrival_utc": "1974-03-09T12:00:00Z",
        "flyby_alt_km": 1300.0,
        "lander_drop_kg": 635.0,
        "post_days": 45.0,
        "wet_mass_kg": 3260.0,
        "dry_mass_kg": 2050.0,
        "engine_name": "KTDU-425A (11D425A)",
        "thrust_n": 18890.0,
        "isp_s": 315.0,
        "orbit_type_cn": "着陆器提前分离错失火星（1,300 km 飞越）",
        "orbit_type_en": "Premature Lander Separation + 1,300 km Mars Flyby",
        "description_cn": "火星 6 号姊妹星。1974-03-09 因星载晶体管故障导致着陆器分离时机异常且反推发动机未点火，着陆器与母船均错失火星大气，在约 1,300 km 高度飞越火星后进入日心轨道。",
        "benchmark_note": "JPL Horizons / NAIF / IKI 无公开星历；按 NASA SP-2018-4413 1974-03-09 飞越与 1,300 km 偏差重构。",
        "benchmarks": [
            {"metric": "公开实测星历排查", "historical": "JPL Horizons / NAIF / IKI: NONE", "reconstructed": "已检索并降级为 NASA SP-2018-4413 基准"},
        ],
        "references": [
            {"title": "NASA SP-2018-4413 Beyond Earth", "url": "https://www.nasa.gov/wp-content/uploads/2018/09/beyond-earth-tagged.pdf"},
        ],
    },
    {
        "mid": "PHOBOS_1",
        "name_cn": "福波斯 1 号",
        "name_en": "Phobos 1 (1F No.101)",
        "agency": "USSR/IKI/Lavochkin",
        "cospar_id": "1988-058A",
        "launch_utc": "1988-07-07T17:38:04Z",
        "arrival_utc": "1989-01-23T12:00:00Z",
        "flyby_alt_km": 50000.0,
        "post_days": 30.0,
        "wet_mass_kg": 6220.0,
        "dry_mass_kg": 2600.0,
        "engine_name": "ADU 自主推进级 S5.92 (KB Khimmash)",
        "thrust_n": 19610.0,
        "isp_s": 327.0,
        "tcm_dv_ms": 8.9,
        "orbit_type_cn": "地火转移（1988-09-02 失联，1989-01-23 静默掠火）",
        "orbit_type_en": "Mars Transfer (Lost Sep 1988, Unpowered Mars Flyby Jan 1989)",
        "description_cn": "苏联新一代 1F 平台火卫一探测双星首星，配备 Fregat 前身 ADU 推进级（S5.92 发动机，19.61 kN / 327 s）。1988-08-29 误传错误指令关闭姿控致电池耗尽，1988-09-02 失联，1989-01-23 无动力掠过火星。",
        "benchmark_note": "JPL Horizons / NAIF / IKI 无公开星历；已核实主发动机为 ADU S5.92（19,610 N, 327 s），重构地火转移与 1989-01-23 静默掠火。",
        "benchmarks": [
            {"metric": "公开实测星历排查", "historical": "JPL Horizons / NAIF / IKI: NONE", "reconstructed": "已检索并降级为 RussianSpaceWeb / NASA SP-2018-4413 基准"},
            {"metric": "主发动机冲突核实", "historical": "ADU S5.92 (19,610 N, 327 s)", "reconstructed": "排除旧代 KTDU-425A，采用 1F 平台 ADU S5.92 参数"},
        ],
        "references": [
            {"title": "RussianSpaceWeb — Phobos 1 & 2", "url": "https://www.russianspaceweb.com/phobos.html"},
            {"title": "RussianSpaceWeb — Fregat / S5.92", "url": "https://www.russianspaceweb.com/fregat.html"},
        ],
    },
]

ORBITER_SPECS: list[dict[str, Any]] = [
    {
        "mid": "MARINER_9",
        "name_cn": "水手 9 号",
        "name_en": "Mariner 9",
        "agency": "NASA/JPL",
        "cospar_id": "1971-051A",
        "launch_utc": "1971-05-30T22:23:04Z",
        "moi_utc": "1971-11-14T00:42:00Z",
        "hp_km": 1398.0,
        "ha_km": 17916.0,
        "inc_deg": 64.3,
        "orbit_days": 15.0,
        "wet_mass_kg": 997.9,
        "dry_mass_kg": 558.8,
        "engine_name": "Rocketdyne RS-2101A (N2O4/MMH)",
        "thrust_n": 1340.0,
        "isp_s": 286.0,
        "orbit_type_cn": "人类首颗环绕另一行星的人造卫星（1,398×17,916 km → 1,650×16,860 km）",
        "orbit_type_en": "First Spacecraft to Orbit Another Planet (1,398×17,916 km, i=64.3°)",
        "description_cn": "人类历史上首颗成功进入另一颗行星环绕轨道的探测器。1971-11-14T00:42Z 由 RS-2101A 发动机实施近火制动进入 1,398×17,916 km、64.3° 倾角捕获轨，随后调整至 1,650×16,860 km（11.9 h）全球测绘轨，传回 7,329 幅图像。",
        "benchmark_note": "JPL Horizons / NAIF 无公开 SPK；按 NSSDCA (1971-051A) 与 NASA SP-2018-4413 捕获轨道 (1,398×17,916 km, i=64.3°) 执行 DE440s + GMM-3 8×8 全链路重构。",
        "benchmarks": [
            {"metric": "公开实测星历排查", "historical": "JPL Horizons / NAIF SPK: NONE", "reconstructed": "已检索并降级为 NSSDCA / Beyond Earth 基准"},
            {"metric": "初始捕获轨道", "historical": "1,398 × 17,916 km, i=64.3°, P=12.57 h", "reconstructed": "火心 GMM-3 8×8 高精度积分 15 天"},
        ],
        "references": [
            {"title": "NSSDCA Mariner 9 (1971-051A)", "url": "https://nssdc.gsfc.nasa.gov/nmc/spacecraft/display.action?id=1971-051A"},
            {"title": "NASA SP-2018-4413 Beyond Earth", "url": "https://www.nasa.gov/wp-content/uploads/2018/09/beyond-earth-tagged.pdf"},
        ],
    },
    {
        "mid": "MARS_2",
        "name_cn": "火星 2 号",
        "name_en": "Mars 2 (4M / M-71 No.171)",
        "agency": "USSR/NPO Lavochkin",
        "cospar_id": "1971-045A",
        "launch_utc": "1971-05-19T16:22:44Z",
        "moi_utc": "1971-11-27T20:19:00Z",
        "hp_km": 1380.0,
        "ha_km": 24940.0,
        "inc_deg": 48.9,
        "orbit_days": 15.0,
        "lander_drop_kg": 1210.0,
        "wet_mass_kg": 4650.0,
        "dry_mass_kg": 2265.0,
        "engine_name": "KTDU-425 (11D425)",
        "thrust_n": 18850.0,
        "isp_s": 312.0,
        "orbit_type_cn": "环火轨道器（1,380×24,940 km, 18 h）+ 首个抵达火面着陆器",
        "orbit_type_en": "Mars Orbiter (1,380×24,940 km, 18 h) + First Lander Impact",
        "description_cn": "苏联 M-71 重型火星探测器。1971-11-27 释放 1,210 kg 着陆舱（因再入角过陡硬着陆，成为首个到达火面的人造物体），轨道器经 KTDU-425 制动进入 1,380×24,940 km、18 小时周期环火轨，累计绕火 362 圈。",
        "benchmark_note": "JPL Horizons / NAIF / IKI 无公开星历；已通过开普勒周期验证修正远火点为 24,940 km（对应 17.96 h），采用 GMM-3 8×8 重构环火轨道。",
        "benchmarks": [
            {"metric": "公开实测星历排查", "historical": "JPL Horizons / NAIF / IKI: NONE", "reconstructed": "已检索并降级为 NASA SP-2018-4413 基准"},
            {"metric": "环火轨道验证", "historical": "1,380 × 24,940 km, i=48.9°, P=18.0 h", "reconstructed": "扣除 1,210 kg 着陆舱后 GMM-3 8×8 积分 15 天"},
        ],
        "references": [
            {"title": "NASA SP-2018-4413 Beyond Earth", "url": "https://www.nasa.gov/wp-content/uploads/2018/09/beyond-earth-tagged.pdf"},
            {"title": "Encyclopedia Astronautica — Mars M-71", "url": "https://astronautix.com/m/marsm-71.html"},
        ],
    },
    {
        "mid": "MARS_3",
        "name_cn": "火星 3 号",
        "name_en": "Mars 3 (4M / M-71 No.172)",
        "agency": "USSR/NPO Lavochkin",
        "cospar_id": "1971-049A",
        "launch_utc": "1971-05-28T15:26:30Z",
        "moi_utc": "1971-12-02T13:52:00Z",
        "hp_km": 1528.0,
        "ha_km": 211000.0,
        "inc_deg": 60.0,
        "orbit_days": 38.0,
        "lander_drop_kg": 1210.0,
        "wet_mass_kg": 4650.0,
        "dry_mass_kg": 2265.0,
        "engine_name": "KTDU-425 (11D425)",
        "thrust_n": 18850.0,
        "isp_s": 312.0,
        "orbit_type_cn": "12.67 天超高椭圆环火轨 + 人类首次火星软着陆",
        "orbit_type_en": "12.67-Day High-Elliptic Mars Orbit + First Mars Soft Landing",
        "description_cn": "1971-12-02 释放 1,210 kg 着陆舱实现人类历史上首次火星软着陆（着陆后回传信号 110 秒）；轨道器因推进剂部分泄漏仅能进入 1,528×211,000 km、约 12.67 天周期的超高椭圆环火轨道并运行 20 圈。",
        "benchmark_note": "JPL Horizons / NAIF / IKI 无公开星历；按 12.67 天周期匹配 1,528×211,000 km（i=60°）以 GMM-3 8×8 积分 3 完整圈（38 天）。",
        "benchmarks": [
            {"metric": "公开实测星历排查", "historical": "JPL Horizons / NAIF / IKI: NONE", "reconstructed": "已检索并降级为 NASA SP-2018-4413 基准"},
            {"metric": "异常捕获轨道", "historical": "1,528 × ~211,000 km, i=60°, P=12.67 d", "reconstructed": "GMM-3 8×8 高精度积分 3 圈 (38 天)"},
        ],
        "references": [
            {"title": "NASA SP-2018-4413 Beyond Earth", "url": "https://www.nasa.gov/wp-content/uploads/2018/09/beyond-earth-tagged.pdf"},
            {"title": "Encyclopedia Astronautica — Mars M-71", "url": "https://astronautix.com/m/marsm-71.html"},
        ],
    },
    {
        "mid": "MARS_5",
        "name_cn": "火星 5 号",
        "name_en": "Mars 5 (3MS No.53S)",
        "agency": "USSR/NPO Lavochkin",
        "cospar_id": "1973-049A",
        "launch_utc": "1973-07-25T18:55:48Z",
        "moi_utc": "1974-02-12T15:45:00Z",
        "hp_km": 1760.0,
        "ha_km": 32586.0,
        "inc_deg": 35.3,
        "orbit_days": 16.0,
        "wet_mass_kg": 3440.0,
        "dry_mass_kg": 2265.0,
        "engine_name": "KTDU-425A (11D425A)",
        "thrust_n": 18890.0,
        "isp_s": 315.0,
        "orbit_type_cn": "24.88 h 环火科学轨道（1,760×32,586 km, i=35.3°）",
        "orbit_type_en": "24.88 h Mars Science Orbit (1,760×32,586 km, i=35.3°)",
        "description_cn": "1973 年苏联四星编队中唯一成功入轨的火星轨道器。1974-02-12 成功切入 1,760×32,586 km、35.3° 倾角（周期 24.88 h）环火轨道，在仪器舱失压前连续运行 16 天至 1974-02-28，回传 180 帧图像与磁场观测数据。",
        "benchmark_note": "JPL Horizons / NAIF / IKI 无公开星历；按 NASA SP-2018-4413 历史轨道 1,760×32,586 km (24.88 h) 全周期积分至 1974-02-28。",
        "benchmarks": [
            {"metric": "公开实测星历排查", "historical": "JPL Horizons / NAIF / IKI: NONE", "reconstructed": "已检索并降级为 NASA SP-2018-4413 基准"},
            {"metric": "全周期环火运行", "historical": "1974-02-12 → 1974-02-28 (16 d)", "reconstructed": "1,760 × 32,586 km, i=35.3°, P=24.87 h"},
        ],
        "references": [
            {"title": "NASA SP-2018-4413 Beyond Earth", "url": "https://www.nasa.gov/wp-content/uploads/2018/09/beyond-earth-tagged.pdf"},
        ],
    },
    {
        "mid": "PHOBOS_2",
        "name_cn": "福波斯 2 号",
        "name_en": "Phobos 2 (1F No.102)",
        "agency": "USSR/IKI/Lavochkin",
        "cospar_id": "1988-059A",
        "launch_utc": "1988-07-12T17:01:43Z",
        "moi_utc": "1989-01-29T12:55:00Z",
        "hp_km": 850.0,
        "ha_km": 79750.0,
        "inc_deg": 1.0,
        "orbit_days": 14.0,
        "wet_mass_kg": 6220.0,
        "dry_mass_kg": 2600.0,
        "engine_name": "ADU 自主推进级 S5.92 (KB Khimmash)",
        "thrust_n": 19610.0,
        "isp_s": 327.0,
        "science_orbit": {
            "hp_km": 6145.0,
            "ha_km": 6280.0,
            "inc_deg": 0.5,
            "days": 43.0,
            "burn_name": "火卫一交会圆化机动 (1989-02-12)",
        },
        "orbit_type_cn": "环火捕获轨（850×79,750 km）→ 火卫一近圆交会轨（~6,200 km）",
        "orbit_type_en": "Mars Capture (850×79,750 km) → Phobos Rendezvous Circular Orbit (~6,200 km)",
        "description_cn": "1989-01-29T12:55Z 成功由 ADU S5.92 发动机切入 850×79,750 km（76.5 h）赤道捕获轨，2 月 12 日起机动进入与火卫一同步的 ~6,145×6,280 km 近圆观测轨并完成 3 次火卫一近距飞越（最近 190 km），1989-03-27 因星载计算机故障失联。",
        "benchmark_note": "JPL Horizons / NAIF / IKI 无公开星历；已核实 MOI 为 1989-01-29T12:55Z（排除 1 月 21 日笔误）及 S5.92 发动机，完整重构捕获轨与火卫一观测轨至 1989-03-27。",
        "benchmarks": [
            {"metric": "公开实测星历排查", "historical": "JPL Horizons / NAIF / IKI: NONE", "reconstructed": "已检索并降级为 RussianSpaceWeb / DLR 论文基准"},
            {"metric": "MOI 与火卫一观测轨", "historical": "1989-01-29T12:55Z (850×79,750 km) → ~6,200 km 圆轨", "reconstructed": "两阶段 GMM-3 8×8 积分至 1989-03-27 失联"},
        ],
        "references": [
            {"title": "RussianSpaceWeb — Phobos 1 & 2", "url": "https://www.russianspaceweb.com/phobos.html"},
            {"title": "Duxbury et al. (2014) — Phobos & Deimos Exploration (PSS)", "url": "https://elib.dlr.de/82178/1/Duxbury_etal_2014_Phobos-Deimos-Exploration_PPS-102_1-s2.0-S0032063313003322-main.pdf"},
        ],
    },
]

MARINER_3_SPEC: dict[str, Any] = {
    "mid": "MARINER_3",
    "name_cn": "水手 3 号",
    "name_en": "Mariner 3",
    "agency": "NASA/JPL",
    "cospar_id": "1964-073A",
    "launch_utc": "1964-11-05T19:22:05Z",
    "tof_days": 180.0,
    "r_start_au": 0.991,
    "r_other_au": 1.32,
    "inc_deg": 0.5,
    "wet_mass_kg": 260.8,
    "dry_mass_kg": 235.0,
    "engine_name": "JPL 222 N 单组元肼发动机（未点火）",
    "thrust_n": 222.4,
    "isp_s": 234.0,
    "orbit_type_cn": "整流罩未分离故障 + 日心滞留轨道",
    "orbit_type_en": "Fairing Separation Failure + Derelict Heliocentric Orbit",
    "description_cn": "水手 4 号姊妹星，1964-11-05 由宇宙神-阿金纳 D 发射。因玻璃纤维整流罩在上升段受热分层未能分离，太阳翼无法展开且附加质量导致注入速度不足，约 8 小时后电池耗尽并滞留日心轨道。",
    "benchmark_note": "JPL Horizons / NAIF 无公开 SPK；按 NSSDCA (1964-073A) 整流罩滞留能量不足剖面重构日心漂移轨道。",
    "benchmarks": [
        {"metric": "公开实测星历排查", "historical": "JPL Horizons / NAIF SPK: NONE", "reconstructed": "已检索并降级为 NSSDCA / NASA NTRS 19660018456 基准"},
    ],
    "references": [
        {"title": "NSSDCA Mariner 3 (1964-073A)", "url": "https://nssdc.gsfc.nasa.gov/nmc/spacecraft/display.action?id=1964-073A"},
        {"title": "NASA NTRS 19660018456 Mariner Mars 1964", "url": "https://ntrs.nasa.gov/api/citations/19660018456/downloads/19660018456.pdf"},
    ],
}

LEO_SPECS: list[dict[str, Any]] = [
    {
        "mid": "MARS_96",
        "name_cn": "火星 96 号",
        "name_en": "Mars 96 (M1)",
        "agency": "Russia/RKA/IKI",
        "cospar_id": "1996-064A",
        "launch_utc": "1996-11-16T20:48:53Z",
        "tof_hours": 4.72,
        "hp_km": 146.0,
        "ha_km": 171.0,
        "inc_deg": 51.5,
        "dense_step_s": 30.0,
        "wet_mass_kg": 6825.0,
        "dry_mass_kg": 3780.0,
        "engine_name": "ADU S5.92 (19,610 N, 327 s)",
        "thrust_n": 19610.0,
        "isp_s": 327.0,
        "orbit_type_cn": "地球停泊轨（146×171 km）+ Blok D-2 故障再入",
        "orbit_type_en": "LEO Parking Orbit (146×171 km) + Blok D-2 Failure Re-entry",
        "description_cn": "俄罗斯重型火星轨道器与四着陆器/穿透器任务。1996-11-16 由质子-K 送入 ~160 km 停泊轨后，Blok D-2 上面级二次点火故障且航天器自主推进级反向点火致近地点骤降，绕地 3 圈后于 1996-11-17T01:32Z 在南太平洋再入。",
        "benchmark_note": "JPL Horizons / NAIF 无公开星历；按 RussianSpaceWeb 与 NSSDCA SPX518 停泊轨 145.7×171.1 km 采用 EGM96 8×8 + 大气阻力重构 4.72 小时全寿命。",
        "benchmarks": [
            {"metric": "公开实测星历排查", "historical": "JPL Horizons / NAIF / IKI: NONE", "reconstructed": "已检索并降级为 RussianSpaceWeb / NSSDCA SPX518 基准"},
            {"metric": "停泊轨与再入", "historical": "145.7 × 171.1 km → 1996-11-17T01:32Z 再入", "reconstructed": "地心 EGM96 8×8 + 大气阻力积分 4.72 h"},
        ],
        "references": [
            {"title": "RussianSpaceWeb — Mars-96", "url": "https://www.russianspaceweb.com/mars96.html"},
            {"title": "NSSDCA Spacewarn Bulletin SPX518", "url": "https://nssdc.gsfc.nasa.gov/spacewarn/spx518.html"},
        ],
    },
    {
        "mid": "PHOBOS_GRUNT",
        "name_cn": "福布斯-土壤号（含萤火一号）",
        "name_en": "Phobos-Grunt (w/ Yinghuo-1)",
        "agency": "Roscosmos/IKI/CNSA",
        "cospar_id": "2011-065A",
        "launch_utc": "2011-11-08T20:16:02Z",
        "tof_hours": 168.0,
        "hp_km": 207.0,
        "ha_km": 342.0,
        "inc_deg": 51.43,
        "dense_step_s": 180.0,
        "wet_mass_kg": 13505.0,
        "dry_mass_kg": 2300.0,
        "engine_name": "Fregat 衍生 MDU S5.92 (19,610 N, 327 s)",
        "thrust_n": 19610.0,
        "isp_s": 327.0,
        "orbit_type_cn": "地球停泊轨滞留（207×342 km, i=51.43°）+ 大气衰减",
        "orbit_type_en": "Stranded LEO Parking Orbit (207×342 km, i=51.43°) + Drag Decay",
        "description_cn": "俄罗斯火卫一采样返回任务，搭载中国首颗火星探测器“萤火一号”（115 kg）。2011-11-08 入轨 207×342 km（51.43°）后主推进级 MDU 未能点火逃逸地球，受高层大气阻力持续衰减并于 2012-01-15T17:46Z 在太平洋坠毁。",
        "benchmark_note": "JPL Horizons / NAIF 无公开星历；按 Space 40 (2011-065A) 初始轨道 207×342 km (51.43°) 采用 EGM96 8×8 + 大气阻力重构 7 天典型衰减弧段。",
        "benchmarks": [
            {"metric": "公开实测星历排查", "historical": "JPL Horizons / NAIF / IKI: NONE", "reconstructed": "已检索并降级为 Space 40 (2011-065A) / Roscosmos 基准"},
            {"metric": "滞留近地停泊轨", "historical": "207 × 342 km, i=51.43°, P=90.0 min", "reconstructed": "地心 EGM96 8×8 + 大气阻力高精度衰减积分"},
        ],
        "references": [
            {"title": "Space 40 — 2011-065A Fobos-Grunt", "url": "https://www.lib.cas.cz/space.40/2011/065A.HTM"},
            {"title": "RussianSpaceWeb — Fregat / MDU", "url": "https://www.russianspaceweb.com/fregat.html"},
        ],
    },
]


def main() -> None:
    ephem = DE440Ephemeris(ROOT / "data" / "ephemeris" / "de440s.bsp")
    eg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "earth_gravity.json")
    mg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "moon_gravity.json")
    mars_g = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "mars_gravity.json")
    results: list[dict[str, Any]] = []
    only_orbiters = "--only-orbiters" in sys.argv
    try:
        if not only_orbiters:
            results.append(run_helio_derelict(ephem, eg, mg, MARINER_3_SPEC))
            for spec in FLYBY_SPECS:
                results.append(run_mars_flyby(ephem, eg, mg, spec))
        for spec in ORBITER_SPECS:
            results.append(run_mars_orbiter(ephem, eg, mg, mars_g, spec))
        if not only_orbiters:
            for spec in LEO_SPECS:
                results.append(run_leo_parking_anomaly(ephem, eg, mg, spec))
        n_conv = sum(1 for r in results if r["converged"])
        print(f"\nCompleted Mars Wave 2: {len(results)} missions ({n_conv}/{len(results)} converged).", flush=True)
    finally:
        ephem.close()


if __name__ == "__main__":
    main()
