"""Full-lifecycle 7D variable-mass N-body HPOP reconstructions for Venus Wave 5 missions.

Covers the five remaining Soviet heavy 4V-series Venus missions in unified JPL DE440s N-body HPOP
(Earth 8x8 EGM96 -> Sun 8-planet ICRF -> Venus MGNP180U J2 + N-body + SRP + VIRA Venus drag + 1PN):
  1. VENERA_10 (USSR / NPO Lavochkin, 4V-1 No. 661, COSPAR 1975-054A) — Second Venus Orbiter + Surface Panorama
  2. VENERA_11 (USSR / NPO Lavochkin, 4V-1 No. 360, COSPAR 1978-084A) — Flyby Relay Bus + Lander + Signe-2MZ1
  3. VENERA_12 (USSR / NPO Lavochkin, 4V-1 No. 361, COSPAR 1978-086A) — Flyby Relay Bus + Lander + Signe-2MZ1
  4. VENERA_14 (USSR / NPO Lavochkin, 4V-1M No. 761, COSPAR 1981-110A) — Flyby Relay Bus + Color Panorama & Basalt Drill
  5. VENERA_16 (USSR / NPO Lavochkin, 4V-2 No. 861, COSPAR 1983-054A) — Twin Polar SAR Mapping Orbiter
"""

from __future__ import annotations

import math

import numpy as np

from .constants import (
    AU_KM,
    GM_SUN,
    R_VENUS,
    SECONDS_PER_DAY,
    VENUS_SOI_APPROX_KM,
)
from .ephemeris import DE440Ephemeris
from .forces import SpacecraftConfig
from .gravity import SphericalHarmonicsGravity
from .interplanetary import build_earth_hyperbolic_departure_state, solve_lambert_universal
from .propagator import (
    ManeuverRecord,
    PropagationSegment,
    maneuver_to_dict,
)
from .time_frames import jd_tdb_to_utc_iso, utc_to_jd_tdb
from .venus_missions import (
    VenusMissionResult,
    _make_venus_propagators,
    _shoot_finite_burn_to_pos,
    venus_orbital_elements,
)
from .venus_wave2_missions import (
    EARTH_SOI_KM,
    _backprop_venus_approach_target,
    _find_venus_apsis,
    _find_venus_soi_crossing,
    _trim_segment,
)
from .venus_wave3_missions import _centered_venus_voi_burn


def _heliocentric_elements(r_km: np.ndarray, v_kms: np.ndarray) -> dict[str, float]:
    """Compute osculating heliocentric perihelion/aphelion in AU and inclination in deg."""
    r = float(np.linalg.norm(r_km))
    v = float(np.linalg.norm(v_kms))
    eps = 0.5 * v * v - GM_SUN / r
    a_km = -GM_SUN / (2.0 * eps)
    h = np.cross(r_km, v_kms)
    h_norm = float(np.linalg.norm(h))
    e_vec = np.cross(v_kms, h) / GM_SUN - r_km / r
    e = float(np.linalg.norm(e_vec))
    q_au = a_km * (1.0 - e) / AU_KM
    Q_au = a_km * (1.0 + e) / AU_KM
    inc_deg = math.degrees(math.acos(max(-1.0, min(1.0, float(h[2]) / max(h_norm, 1e-12)))))
    return {
        "a_au": round(a_km / AU_KM, 4),
        "e": round(e, 5),
        "perihelion_au": round(q_au, 4),
        "aphelion_au": round(Q_au, 4),
        "inc_eq_deg": round(inc_deg, 2),
    }


def _prograde_finite_burn(
    prop_s,
    jd_start: float,
    r_km: np.ndarray,
    v_kms: np.ndarray,
    mass_kg: float,
    dv_target_ms: float,
    thrust_n: float,
    isp_s: float,
    engine_name: str,
    burn_name: str,
    phase: str,
) -> tuple[PropagationSegment, ManeuverRecord]:
    """Execute a 7D variable-mass prograde heliocentric finite burn for a given delta-v (m/s)."""
    g0 = 9.80665
    ve_ms = isp_s * g0
    mdot = thrust_n / ve_ms
    dm = mass_kg * (1.0 - math.exp(-dv_target_ms / ve_ms))
    burn_dur_s = max(dm / mdot, 1.0)
    u_hat = v_kms / max(float(np.linalg.norm(v_kms)), 1e-12)

    seg_burn = prop_s.propagate_finite_burn(
        jd_start,
        r_km,
        v_kms,
        mass_kg,
        thrust_n,
        isp_s,
        burn_dur_s,
        attitude_law="PROGRADE_VNB",
        phase=phase,
        rtol=1e-11,
        atol=1e-11,
        dense_step_s=max(burn_dur_s / 30.0, 1.0),
    )
    m_end = float(seg_burn.mass_kg[-1])
    dv_actual = ve_ms * math.log(mass_kg / max(m_end, 1e-6))
    t_ign = jd_tdb_to_utc_iso(float(seg_burn.jd_tdb[0]))
    t_cut = jd_tdb_to_utc_iso(float(seg_burn.jd_tdb[-1]))
    rec = ManeuverRecord(
        name=burn_name,
        jd_tdb=float(seg_burn.jd_tdb[0]),
        epoch_utc=t_ign,
        frame="SUN_ICRF",
        dv_vec_kms=u_hat * (dv_actual / 1000.0),
        dv_mag_ms=round(dv_actual, 3),
        mass_before_kg=round(mass_kg, 3),
        mass_after_kg=round(m_end, 3),
        r_km=seg_burn.r_km[0].copy(),
        v_before_kms=seg_burn.v_kms[0].copy(),
        v_after_kms=seg_burn.v_kms[-1].copy(),
        engine_name=engine_name,
        thrust_n=float(thrust_n),
        isp_s=float(isp_s),
        attitude_law="PROGRADE_VNB",
        ignition_utc=t_ign,
        cutoff_utc=t_cut,
        burn_duration_s=round(burn_dur_s, 3),
        propellant_used_kg=round(mass_kg - m_end, 3),
        gravity_loss_ms=0.0,
    )
    return seg_burn, rec


# =====================================================================
# 1. VENERA 10 (1975-054A) — Second Venus Orbiter + Surface Panorama
# =====================================================================

def reconstruct_venera_10(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> VenusMissionResult:
    """Reconstruct Venera 10 (1975-06-14 -> lander sep & deflection -> 1975-10-25 VOI -> 49.4 h Venus orbit)."""
    sc = SpacecraftConfig(
        mass_kg=5033.0,
        dry_mass_kg=2230.0,
        area_m2=14.0,  # Engineering estimate for 4V-1 solar panels + bus
        cr=1.30,       # Engineering estimate
        cd=2.2,        # Engineering estimate
        main_thrust_n=18890.0,
        isp_s=315.0,
        tcm_thrust_n=50.0,
        tcm_isp_s=65.0,
        engine_name="KTDU-425A (18.89 kN)",
    )
    prop_e, prop_s, prop_v = _make_venus_propagators(ephem, earth_grav, moon_grav, sc)

    jd_launch = utc_to_jd_tdb("1975-06-14T03:00:31Z")
    jd_tcm1 = utc_to_jd_tdb("1975-06-21T12:00:00Z")
    jd_tcm2 = utc_to_jd_tdb("1975-10-18T12:00:00Z")
    jd_sep = utc_to_jd_tdb("1975-10-23T04:00:00Z")
    jd_voi_nom = utc_to_jd_tdb("1975-10-25T05:17:00Z")

    r_e0, v_e0 = ephem.earth_heliocentric_state(jd_launch)
    r_v1, v_v1 = ephem.venus_heliocentric_state(jd_voi_nom)
    v_dep_h, v_arr_h = solve_lambert_universal(r_e0, r_v1, (jd_voi_nom - jd_launch) * SECONDS_PER_DAY, GM_SUN)
    v_inf_dep = v_dep_h - v_e0
    v_inf_in = v_arr_h - v_v1
    c3_launch = float(np.dot(v_inf_dep, v_inf_dep))

    r_e_dep, v_e_dep = build_earth_hyperbolic_departure_state(v_inf_dep, hp_km=185.0, inc_deg=51.54)

    def ev_esoi(t: float, y: np.ndarray) -> float:
        return float(np.linalg.norm(y[:3])) - EARTH_SOI_KM
    ev_esoi.terminal = True  # type: ignore[attr-defined]
    ev_esoi.direction = 1.0  # type: ignore[attr-defined]

    seg_dep = prop_e.propagate(
        jd_launch, r_e_dep, v_e_dep, 6.0 * SECONDS_PER_DAY,
        mass_kg=sc.mass_kg, phase="earth_departure",
        rtol=1e-11, atol=1e-11, dense_step_s=600.0, events=[ev_esoi],
    )
    jd_cur = float(seg_dep.jd_tdb[-1])
    r_es, v_es = ephem.earth_heliocentric_state(jd_cur)
    r_h = r_es + seg_dep.r_km[-1]
    v_h = v_es + seg_dep.v_kms[-1]
    m_cur = float(seg_dep.mass_kg[-1])

    segments: list[tuple[PropagationSegment, str]] = [(seg_dep, "earth")]
    maneuvers: list[ManeuverRecord] = []

    seg_c1 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_tcm1 - jd_cur) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="heliocentric_cruise_1",
        rtol=1e-11, atol=1e-11, dense_step_s=21600.0,
    )
    segments.append((seg_c1, "sun"))
    jd_cur = float(seg_c1.jd_tdb[-1])
    r_h = seg_c1.r_km[-1].copy()
    v_h = seg_c1.v_kms[-1].copy()
    m_cur = float(seg_c1.mass_kg[-1])

    jd_aim_lander, r_aim_lander = _backprop_venus_approach_target(
        prop_v, ephem, jd_voi_nom, v_inf_in, R_VENUS + 125.0, m_cur,
        target_inc_eq_deg=29.5, prograde_venus=True, lead_days=2.2,
    )
    seg_b1, rec_b1, _ = _shoot_finite_burn_to_pos(
        prop_s, jd_cur, r_h, v_h, m_cur, jd_aim_lander, r_aim_lander,
        sc.main_thrust_n, sc.isp_s, "SUN_ICRF", "KTDU-425A (18.89 kN)",
        "TCM-1 (KTDU-425A Midcourse Correction 1)", "finite_burn_tcm1",
    )
    segments.append((seg_b1, "sun"))
    maneuvers.append(rec_b1)
    jd_cur = float(seg_b1.jd_tdb[-1])
    r_h = seg_b1.r_km[-1].copy()
    v_h = seg_b1.v_kms[-1].copy()
    m_cur = float(seg_b1.mass_kg[-1])

    seg_c2 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_tcm2 - jd_cur) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="heliocentric_cruise_2",
        rtol=1e-11, atol=1e-11, dense_step_s=21600.0,
    )
    segments.append((seg_c2, "sun"))
    jd_cur = float(seg_c2.jd_tdb[-1])
    r_h = seg_c2.r_km[-1].copy()
    v_h = seg_c2.v_kms[-1].copy()
    m_cur = float(seg_c2.mass_kg[-1])

    seg_b2, rec_b2, _ = _shoot_finite_burn_to_pos(
        prop_s, jd_cur, r_h, v_h, m_cur, jd_aim_lander, r_aim_lander,
        sc.main_thrust_n, sc.isp_s, "SUN_ICRF", "KTDU-425A (18.89 kN)",
        "TCM-2 (KTDU-425A Lander Entry Targeting)", "finite_burn_tcm2",
    )
    segments.append((seg_b2, "sun"))
    maneuvers.append(rec_b2)
    jd_cur = float(seg_b2.jd_tdb[-1])
    r_h = seg_b2.r_km[-1].copy()
    v_h = seg_b2.v_kms[-1].copy()
    m_cur = float(seg_b2.mass_kg[-1])

    seg_presep = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_sep - jd_cur) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="lander_release_approach",
        rtol=1e-11, atol=1e-11, dense_step_s=7200.0,
    )
    segments.append((seg_presep, "sun"))
    jd_cur = float(seg_presep.jd_tdb[-1])
    r_h = seg_presep.r_km[-1].copy()
    v_h = seg_presep.v_kms[-1].copy()
    m_cur = float(seg_presep.mass_kg[-1]) - 1560.0

    # Pre-VOI aim (+310 km offset for finite-burn gravity-loss periapsis drop -> ~1,620 km post-VOI)
    r_p_target = R_VENUS + 1930.0
    _, v_vs_sep = ephem.venus_heliocentric_state(jd_cur)
    v_inf_ref = v_h - v_vs_sep
    for _pass in range(4):
        jd_aim_orb, r_aim_orb = _backprop_venus_approach_target(
            prop_v, ephem, jd_voi_nom, v_inf_ref, r_p_target, m_cur,
            target_inc_eq_deg=29.5, prograde_venus=True, lead_days=0.6,
        )
        seg_defl, rec_defl, _ = _shoot_finite_burn_to_pos(
            prop_s, jd_cur, r_h, v_h, m_cur, jd_aim_orb, r_aim_orb,
            sc.main_thrust_n, sc.isp_s, "SUN_ICRF", "KTDU-425A (18.89 kN)",
            "Orbiter Deflection Burn (Post-Lander Sep)", "finite_burn_deflection",
        )
        if _pass < 3:
            v_inf_ref = 0.5 * v_inf_ref + 0.5 * (seg_defl.v_kms[-1] - v_vs_sep)
    segments.append((seg_defl, "sun"))
    maneuvers.append(rec_defl)
    jd_cur = float(seg_defl.jd_tdb[-1])
    r_h = seg_defl.r_km[-1].copy()
    v_h = seg_defl.v_kms[-1].copy()
    m_cur = float(seg_defl.mass_kg[-1])

    seg_app_sun = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_voi_nom - jd_cur + 0.5) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="venus_approach_sun",
        rtol=1e-11, atol=1e-11, dense_step_s=3600.0,
    )
    jd_soi, r_soi_s, v_soi_s, m_soi = _find_venus_soi_crossing(seg_app_sun, ephem, entering=True)
    seg_app_sun = _trim_segment(seg_app_sun, jd_soi, r_soi_s, v_soi_s, m_soi)
    segments.append((seg_app_sun, "sun"))

    r_vs, v_vs = ephem.venus_heliocentric_state(jd_soi)
    r_v0 = r_soi_s - r_vs
    v_v0 = v_soi_s - v_vs
    seg_vapp = _find_venus_apsis(
        prop_v, jd_soi, r_v0, v_v0, m_soi,
        apsis="peri", max_dt_s=3.0 * SECONDS_PER_DAY, min_wait_s=1800.0,
        phase="venus_approach", dense_step_s=300.0,
    )

    seg_vapp_trim, seg_voi, rec_voi = _centered_venus_voi_burn(
        prop_v, seg_vapp, target_ha_km=113_000.0,
        thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        engine_name="KTDU-425A (18.89 kN)",
        burn_name="VOI (KTDU-425A Venus Orbit Insertion)",
    )
    segments.append((seg_vapp_trim, "venus"))
    segments.append((seg_voi, "venus"))
    maneuvers.append(rec_voi)

    jd_cur = float(seg_voi.jd_tdb[-1])
    r_v = seg_voi.r_km[-1].copy()
    v_v = seg_voi.v_kms[-1].copy()
    m_cur = float(seg_voi.mass_kg[-1])
    oe_sci = venus_orbital_elements(r_v, v_v)

    sci_dur_s = 5.0 * oe_sci["period_h"] * 3600.0
    seg_sci = prop_v.propagate(
        jd_cur, r_v, v_v, sci_dur_s,
        mass_kg=m_cur, phase="venus_science_orbit",
        rtol=1e-11, atol=1e-11, dense_step_s=600.0,
    )
    segments.append((seg_sci, "venus"))

    margin_kg = m_cur - sc.dry_mass_kg
    converged = (
        abs(oe_sci["hp_km"] - 1620.0) < 250.0
        and abs(oe_sci["ha_km"] - 113_000.0) < 1500.0
        and margin_kg > 0.0
    )

    summary = {
        "mission_id": "VENERA_10",
        "name_cn": "金星 10 号 (Venera 10 · 第二颗金星轨道器与岩石全景)",
        "name_en": "Venera 10 (Second Venus Orbiter & Surface Panorama)",
        "cospar_id": "1975-054A",
        "agency": "USSR / NPO Lavochkin",
        "launch_utc": jd_tdb_to_utc_iso(jd_launch),
        "end_utc": jd_tdb_to_utc_iso(float(seg_sci.jd_tdb[-1])),
        "extended_mission_end_utc": "1976-06-01T00:00:00Z",
        "c3_km2_s2": round(c3_launch, 3),
        "total_tof_days": round(float(seg_sci.jd_tdb[-1]) - jd_launch, 3),
        "initial_mass_kg": sc.mass_kg,
        "lander_jettison_mass_kg": 1560.0,
        "lander_separation_utc": jd_tdb_to_utc_iso(jd_sep),
        "dry_mass_kg": sc.dry_mass_kg,
        "final_mass_kg": round(m_cur, 3),
        "propellant_margin_kg": round(margin_kg, 3),
        "total_dv_ms": round(sum(m.dv_mag_ms for m in maneuvers), 2),
        "converged": bool(converged),
        "science_orbit": {
            "hp_km": round(oe_sci["hp_km"], 2),
            "ha_km": round(oe_sci["ha_km"], 2),
            "period_h": round(oe_sci["period_h"], 3),
            "inc_eq_deg": round(oe_sci["inc_eq_deg"], 2),
            "ecc": round(oe_sci["e"], 5),
            "historical_benchmark": "1,620 x 113,000 km alt, T=49.4 h, i=29.5 deg (Siddiqi 2018)",
        },
        "maneuvers": [maneuver_to_dict(m) for m in maneuvers],
        "mission_history_note": (
            "Launched 1975-06-14T03:00:31Z aboard Proton-K/D-1 (4V-1 No. 661) from Baikonur Site 81/24. "
            "After TCM-1 (June 21) and TCM-2 (Oct 18), the 1,560 kg descent module separated on 1975-10-23 "
            "while the orbiter deflected into a 1,620 x 113,000 km (49.4 h, 29.5 deg) Venus orbit on 1975-10-25. "
            "The lander touched down at 15.42N, 291.51E (05:17:06Z) and transmitted surface panoramas for 65 minutes."
        ),
        "ephemeris_search_note": (
            "Checked JPL Horizons API ('Venera 10', '1975-054A'), NAIF/PDS, and NASA NSSDCA: no public SPK "
            "ephemeris exists (NSSDCA hosts plasma/summary data only). Validated quantitatively against Siddiqi "
            "(2018) Beyond Earth and RussianSpaceWeb (1,620 x 113,000 km alt, 49.4 h period, 29.5 deg inclination)."
        ),
        "references": [
            "Siddiqi, A. A. (2018), Beyond Earth: A Chronicle of Deep Space Exploration, NASA SP-2018-4041",
            "Zak, A., RussianSpaceWeb: Venera-9 and Venera-10 (4V-1 No. 661) mission log",
            "Huntress, W. T. & Marov, M. Ya. (2011), Soviet Robots in the Solar System, Springer Praxis",
        ],
    }
    return VenusMissionResult(
        mission_id="VENERA_10",
        name_cn=summary["name_cn"],
        name_en=summary["name_en"],
        cospar_id="1975-054A",
        launch_utc=summary["launch_utc"],
        end_utc=summary["end_utc"],
        converged=bool(converged),
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
    )


# =====================================================================
# 2. VENERA 11 (1978-084A) — Flyby Relay Bus + Lander + Signe-2MZ1
# =====================================================================

def reconstruct_venera_11(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> VenusMissionResult:
    """Reconstruct Venera 11 (1978-09-09 -> lander sep -> 1978-12-25 35,000 km flyby -> 1979-02-07 Signe-2MZ1 burn)."""
    sc = SpacecraftConfig(
        mass_kg=4447.3,
        dry_mass_kg=1600.0,
        area_m2=14.0,  # Engineering estimate for 4V-1 bus
        cr=1.30,
        cd=2.2,
        main_thrust_n=18890.0,
        isp_s=315.0,
        tcm_thrust_n=50.0,
        tcm_isp_s=65.0,
        engine_name="KTDU-425A (18.89 kN)",
    )
    prop_e, prop_s, prop_v = _make_venus_propagators(ephem, earth_grav, moon_grav, sc)

    jd_launch = utc_to_jd_tdb("1978-09-09T03:25:39Z")
    jd_tcm1 = utc_to_jd_tdb("1978-09-16T12:00:00Z")
    jd_tcm2 = utc_to_jd_tdb("1978-12-17T12:00:00Z")
    jd_sep = utc_to_jd_tdb("1978-12-23T04:00:00Z")
    jd_vca = utc_to_jd_tdb("1978-12-25T03:24:00Z")
    jd_signe_burn = utc_to_jd_tdb("1979-02-07T12:00:00Z")
    jd_end = utc_to_jd_tdb("1979-05-01T00:00:00Z")

    r_e0, v_e0 = ephem.earth_heliocentric_state(jd_launch)
    r_v1, v_v1 = ephem.venus_heliocentric_state(jd_vca)
    v_dep_h, v_arr_h = solve_lambert_universal(r_e0, r_v1, (jd_vca - jd_launch) * SECONDS_PER_DAY, GM_SUN)
    v_inf_dep = v_dep_h - v_e0
    v_inf_in = v_arr_h - v_v1
    c3_launch = float(np.dot(v_inf_dep, v_inf_dep))

    r_e_dep, v_e_dep = build_earth_hyperbolic_departure_state(v_inf_dep, hp_km=185.0, inc_deg=51.54)

    def ev_esoi(t: float, y: np.ndarray) -> float:
        return float(np.linalg.norm(y[:3])) - EARTH_SOI_KM
    ev_esoi.terminal = True  # type: ignore[attr-defined]
    ev_esoi.direction = 1.0  # type: ignore[attr-defined]

    seg_dep = prop_e.propagate(
        jd_launch, r_e_dep, v_e_dep, 6.0 * SECONDS_PER_DAY,
        mass_kg=sc.mass_kg, phase="earth_departure",
        rtol=1e-11, atol=1e-11, dense_step_s=600.0, events=[ev_esoi],
    )
    jd_cur = float(seg_dep.jd_tdb[-1])
    r_es, v_es = ephem.earth_heliocentric_state(jd_cur)
    r_h = r_es + seg_dep.r_km[-1]
    v_h = v_es + seg_dep.v_kms[-1]
    m_cur = float(seg_dep.mass_kg[-1])

    segments: list[tuple[PropagationSegment, str]] = [(seg_dep, "earth")]
    maneuvers: list[ManeuverRecord] = []

    seg_c1 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_tcm1 - jd_cur) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="heliocentric_cruise_1",
        rtol=1e-11, atol=1e-11, dense_step_s=14400.0,
    )
    segments.append((seg_c1, "sun"))
    jd_cur = float(seg_c1.jd_tdb[-1])
    r_h = seg_c1.r_km[-1].copy()
    v_h = seg_c1.v_kms[-1].copy()
    m_cur = float(seg_c1.mass_kg[-1])

    jd_aim_entry, r_aim_entry = _backprop_venus_approach_target(
        prop_v, ephem, jd_vca, v_inf_in, R_VENUS + 400.0, m_cur,
        target_inc_eq_deg=15.0, prograde_venus=True, lead_days=2.2,
    )
    seg_b1, rec_b1, _ = _shoot_finite_burn_to_pos(
        prop_s, jd_cur, r_h, v_h, m_cur, jd_aim_entry, r_aim_entry,
        sc.main_thrust_n, sc.isp_s, "SUN_ICRF", "KTDU-425A (18.89 kN)",
        "TCM-1 (KTDU-425A Midcourse Correction 1)", "finite_burn_tcm1",
    )
    segments.append((seg_b1, "sun"))
    maneuvers.append(rec_b1)
    jd_cur = float(seg_b1.jd_tdb[-1])
    r_h = seg_b1.r_km[-1].copy()
    v_h = seg_b1.v_kms[-1].copy()
    m_cur = float(seg_b1.mass_kg[-1])

    seg_c2 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_tcm2 - jd_cur) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="heliocentric_cruise_2",
        rtol=1e-11, atol=1e-11, dense_step_s=21600.0,
    )
    segments.append((seg_c2, "sun"))
    jd_cur = float(seg_c2.jd_tdb[-1])
    r_h = seg_c2.r_km[-1].copy()
    v_h = seg_c2.v_kms[-1].copy()
    m_cur = float(seg_c2.mass_kg[-1])

    seg_b2, rec_b2, _ = _shoot_finite_burn_to_pos(
        prop_s, jd_cur, r_h, v_h, m_cur, jd_aim_entry, r_aim_entry,
        sc.main_thrust_n, sc.isp_s, "SUN_ICRF", "KTDU-425A (18.89 kN)",
        "TCM-2 (KTDU-425A Lander Entry Targeting)", "finite_burn_tcm2",
    )
    segments.append((seg_b2, "sun"))
    maneuvers.append(rec_b2)
    jd_cur = float(seg_b2.jd_tdb[-1])
    r_h = seg_b2.r_km[-1].copy()
    v_h = seg_b2.v_kms[-1].copy()
    m_cur = float(seg_b2.mass_kg[-1])

    seg_presep = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_sep - jd_cur) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="lander_release_approach",
        rtol=1e-11, atol=1e-11, dense_step_s=7200.0,
    )
    segments.append((seg_presep, "sun"))
    jd_cur = float(seg_presep.jd_tdb[-1])
    r_h = seg_presep.r_km[-1].copy()
    v_h = seg_presep.v_kms[-1].copy()
    m_cur = float(seg_presep.mass_kg[-1]) - 1645.0

    # 4-pass damped bus deflection burn targeting 35,000 km relay flyby
    _, v_vs_sep = ephem.venus_heliocentric_state(jd_cur)
    v_inf_ref = v_h - v_vs_sep
    for _pass in range(4):
        jd_aim_fb, r_aim_fb = _backprop_venus_approach_target(
            prop_v, ephem, jd_vca, v_inf_ref, 35_000.0, m_cur,
            target_inc_eq_deg=18.0, prograde_venus=True, lead_days=0.7,
        )
        seg_defl, rec_defl, _ = _shoot_finite_burn_to_pos(
            prop_s, jd_cur, r_h, v_h, m_cur, jd_aim_fb, r_aim_fb,
            sc.main_thrust_n, sc.isp_s, "SUN_ICRF", "KTDU-425A (18.89 kN)",
            "Bus Deflection Burn (Post-Lander Sep -> 35,000 km Relay Flyby)", "finite_burn_deflection",
        )
        if _pass < 3:
            v_inf_ref = 0.5 * v_inf_ref + 0.5 * (seg_defl.v_kms[-1] - v_vs_sep)

    segments.append((seg_defl, "sun"))
    maneuvers.append(rec_defl)
    jd_cur = float(seg_defl.jd_tdb[-1])
    r_h = seg_defl.r_km[-1].copy()
    v_h = seg_defl.v_kms[-1].copy()
    m_cur = float(seg_defl.mass_kg[-1])

    seg_app_sun = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_vca - jd_cur + 1.0) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="venus_approach_sun",
        rtol=1e-11, atol=1e-11, dense_step_s=3600.0,
    )
    jd_soi_in, r_soi_in, v_soi_in, m_soi_in = _find_venus_soi_crossing(seg_app_sun, ephem, entering=True)
    seg_app_sun = _trim_segment(seg_app_sun, jd_soi_in, r_soi_in, v_soi_in, m_soi_in)
    segments.append((seg_app_sun, "sun"))

    r_vs_in, v_vs_in = ephem.venus_heliocentric_state(jd_soi_in)
    r_v0 = r_soi_in - r_vs_in
    v_v0 = v_soi_in - v_vs_in

    def ev_vsoi_out(t: float, y: np.ndarray) -> float:
        return float(np.linalg.norm(y[:3])) - VENUS_SOI_APPROX_KM
    ev_vsoi_out.terminal = True  # type: ignore[attr-defined]
    ev_vsoi_out.direction = 1.0  # type: ignore[attr-defined]

    seg_vfb_wait = prop_v.propagate(
        jd_soi_in, r_v0, v_v0, 1800.0,
        mass_kg=m_soi_in, phase="venus_flyby",
        rtol=1e-11, atol=1e-11, dense_step_s=300.0,
    )
    segments.append((seg_vfb_wait, "venus"))
    seg_vfb = prop_v.propagate(
        seg_vfb_wait.final_jd, seg_vfb_wait.final_r, seg_vfb_wait.final_v,
        6.0 * SECONDS_PER_DAY - 1800.0,
        mass_kg=seg_vfb_wait.final_mass, phase="venus_flyby",
        rtol=1e-11, atol=1e-11, dense_step_s=300.0, events=[ev_vsoi_out],
    )
    segments.append((seg_vfb, "venus"))

    dists_v = np.linalg.norm(seg_vfb.r_km, axis=1)
    idx_vca = int(np.argmin(dists_v))
    r_min_v = float(dists_v[idx_vca])
    vfb_info = {
        "ca_utc": jd_tdb_to_utc_iso(float(seg_vfb.jd_tdb[idx_vca])),
        "r_min_km": round(r_min_v, 2),
        "alt_km": round(r_min_v - R_VENUS, 2),
        "r_min_radii": round(r_min_v / R_VENUS, 3),
        "v_rel_kms": round(float(np.linalg.norm(seg_vfb.v_kms[idx_vca])), 3),
        "historical_r_min_km": 35_000.0,
    }

    jd_cur = float(seg_vfb.jd_tdb[-1])
    r_vs_out, v_vs_out = ephem.venus_heliocentric_state(jd_cur)
    r_h = r_vs_out + seg_vfb.r_km[-1]
    v_h = v_vs_out + seg_vfb.v_kms[-1]
    m_cur = float(seg_vfb.mass_kg[-1])

    # Post-flyby heliocentric cruise to 1979-02-07 Signe-2MZ1 gamma-ray baseline maneuver (~350 m/s)
    seg_post1 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_signe_burn - jd_cur) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="heliocentric_post_flyby",
        rtol=1e-11, atol=1e-11, dense_step_s=21600.0,
    )
    segments.append((seg_post1, "sun"))
    jd_cur = float(seg_post1.jd_tdb[-1])
    r_h = seg_post1.r_km[-1].copy()
    v_h = seg_post1.v_kms[-1].copy()
    m_cur = float(seg_post1.mass_kg[-1])

    seg_signe, rec_signe = _prograde_finite_burn(
        prop_s, jd_cur, r_h, v_h, m_cur, dv_target_ms=350.0,
        thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        engine_name="KTDU-425A (18.89 kN)",
        burn_name="Post-Flyby Heliocentric Trim (Signe-2MZ1 GRB Baseline)",
        phase="finite_burn_post_flyby",
    )
    segments.append((seg_signe, "sun"))
    maneuvers.append(rec_signe)
    jd_cur = float(seg_signe.jd_tdb[-1])
    r_h = seg_signe.r_km[-1].copy()
    v_h = seg_signe.v_kms[-1].copy()
    m_cur = float(seg_signe.mass_kg[-1])

    seg_post2 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_end - jd_cur) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="heliocentric_extended_cruise",
        rtol=1e-11, atol=1e-11, dense_step_s=21600.0,
    )
    segments.append((seg_post2, "sun"))
    ho_post = _heliocentric_elements(seg_post2.r_km[-1], seg_post2.v_kms[-1])

    margin_kg = m_cur - sc.dry_mass_kg
    converged = abs(r_min_v - 35_000.0) < 3500.0 and margin_kg > 0.0

    summary = {
        "mission_id": "VENERA_11",
        "name_cn": "金星 11 号 (Venera 11 · 飞越中继母船与闪电声学着陆)",
        "name_en": "Venera 11 (Flyby Relay Bus, Lander & Signe-2MZ1 GRB Mission)",
        "cospar_id": "1978-084A",
        "agency": "USSR / NPO Lavochkin",
        "launch_utc": jd_tdb_to_utc_iso(jd_launch),
        "end_utc": jd_tdb_to_utc_iso(float(seg_post2.jd_tdb[-1])),
        "extended_mission_end_utc": "1980-02-01T00:00:00Z",
        "c3_km2_s2": round(c3_launch, 3),
        "total_tof_days": round(float(seg_post2.jd_tdb[-1]) - jd_launch, 3),
        "initial_mass_kg": sc.mass_kg,
        "descent_module_mass_kg": 1645.0,
        "lander_mass_kg": 760.0,
        "descent_separation_utc": jd_tdb_to_utc_iso(jd_sep),
        "dry_mass_kg": sc.dry_mass_kg,
        "final_mass_kg": round(m_cur, 3),
        "propellant_margin_kg": round(margin_kg, 3),
        "total_dv_ms": round(sum(m.dv_mag_ms for m in maneuvers), 2),
        "converged": bool(converged),
        "flybys": {
            "venus_flyby": vfb_info,
        },
        "heliocentric_orbit": ho_post,
        "maneuvers": [maneuver_to_dict(m) for m in maneuvers],
        "mission_history_note": (
            "Launched 1978-09-09T03:25:39Z aboard Proton-K/D-1 (4V-1 No. 360) from Baikonur Site 81/23. "
            "After TCMs on 1978-09-16 and 1978-12-17, the 1,645 kg descent sphere (760 kg lander) separated "
            "on 1978-12-23 while the bus deflected into a ~35,000 km Venus relay flyby on 1978-12-25. "
            "The lander touched down at 14S, 299E (03:24Z) and detected Venusian lightning for 95 minutes; "
            "the bus executed a ~350 m/s heliocentric trim on 1979-02-07 for Signe-2MZ1 GRB triangulation (last contact 1980-02-01)."
        ),
        "ephemeris_search_note": (
            "Checked JPL Horizons API ('Venera 11', '1978-084A'), NAIF/PDS, and NASA NSSDCA: no public SPK "
            "ephemeris exists. Validated quantitatively against Siddiqi (2018) Beyond Earth and RussianSpaceWeb "
            "(~35,000 km Venus relay flyby on 1978-12-25 and 1979-02-07 ~350 m/s post-flyby heliocentric maneuver)."
        ),
        "references": [
            "Siddiqi, A. A. (2018), Beyond Earth: A Chronicle of Deep Space Exploration, NASA SP-2018-4041",
            "Zak, A., RussianSpaceWeb: Venera-11 and Venera-12 (4V-1 No. 360/361) mission log",
            "Huntress, W. T. & Marov, M. Ya. (2011), Soviet Robots in the Solar System, Springer Praxis",
        ],
    }
    return VenusMissionResult(
        mission_id="VENERA_11",
        name_cn=summary["name_cn"],
        name_en=summary["name_en"],
        cospar_id="1978-084A",
        launch_utc=summary["launch_utc"],
        end_utc=summary["end_utc"],
        converged=bool(converged),
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
    )


# =====================================================================
# 3. VENERA 12 (1978-086A) — Flyby Relay Bus + Lander + Signe-2MZ1
# =====================================================================

def reconstruct_venera_12(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> VenusMissionResult:
    """Reconstruct Venera 12 (1978-09-14 -> lander sep -> 1978-12-21 35,000 km flyby -> 1979-02-05 Signe-2MZ1 burn)."""
    sc = SpacecraftConfig(
        mass_kg=4457.9,
        dry_mass_kg=1600.0,
        area_m2=14.0,  # Engineering estimate for 4V-1 bus
        cr=1.30,
        cd=2.2,
        main_thrust_n=18890.0,
        isp_s=315.0,
        tcm_thrust_n=50.0,
        tcm_isp_s=65.0,
        engine_name="KTDU-425A (18.89 kN)",
    )
    prop_e, prop_s, prop_v = _make_venus_propagators(ephem, earth_grav, moon_grav, sc)

    jd_launch = utc_to_jd_tdb("1978-09-14T02:25:13Z")
    jd_tcm1 = utc_to_jd_tdb("1978-09-21T12:00:00Z")
    jd_tcm2 = utc_to_jd_tdb("1978-12-14T12:00:00Z")
    jd_sep = utc_to_jd_tdb("1978-12-19T04:00:00Z")
    jd_vca = utc_to_jd_tdb("1978-12-21T03:30:00Z")
    jd_signe_burn = utc_to_jd_tdb("1979-02-05T12:00:00Z")
    jd_end = utc_to_jd_tdb("1979-05-01T00:00:00Z")

    r_e0, v_e0 = ephem.earth_heliocentric_state(jd_launch)
    r_v1, v_v1 = ephem.venus_heliocentric_state(jd_vca)
    v_dep_h, v_arr_h = solve_lambert_universal(r_e0, r_v1, (jd_vca - jd_launch) * SECONDS_PER_DAY, GM_SUN)
    v_inf_dep = v_dep_h - v_e0
    v_inf_in = v_arr_h - v_v1
    c3_launch = float(np.dot(v_inf_dep, v_inf_dep))

    r_e_dep, v_e_dep = build_earth_hyperbolic_departure_state(v_inf_dep, hp_km=185.0, inc_deg=51.54)

    def ev_esoi(t: float, y: np.ndarray) -> float:
        return float(np.linalg.norm(y[:3])) - EARTH_SOI_KM
    ev_esoi.terminal = True  # type: ignore[attr-defined]
    ev_esoi.direction = 1.0  # type: ignore[attr-defined]

    seg_dep = prop_e.propagate(
        jd_launch, r_e_dep, v_e_dep, 6.0 * SECONDS_PER_DAY,
        mass_kg=sc.mass_kg, phase="earth_departure",
        rtol=1e-11, atol=1e-11, dense_step_s=600.0, events=[ev_esoi],
    )
    jd_cur = float(seg_dep.jd_tdb[-1])
    r_es, v_es = ephem.earth_heliocentric_state(jd_cur)
    r_h = r_es + seg_dep.r_km[-1]
    v_h = v_es + seg_dep.v_kms[-1]
    m_cur = float(seg_dep.mass_kg[-1])

    segments: list[tuple[PropagationSegment, str]] = [(seg_dep, "earth")]
    maneuvers: list[ManeuverRecord] = []

    seg_c1 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_tcm1 - jd_cur) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="heliocentric_cruise_1",
        rtol=1e-11, atol=1e-11, dense_step_s=14400.0,
    )
    segments.append((seg_c1, "sun"))
    jd_cur = float(seg_c1.jd_tdb[-1])
    r_h = seg_c1.r_km[-1].copy()
    v_h = seg_c1.v_kms[-1].copy()
    m_cur = float(seg_c1.mass_kg[-1])

    jd_aim_entry, r_aim_entry = _backprop_venus_approach_target(
        prop_v, ephem, jd_vca, v_inf_in, R_VENUS + 400.0, m_cur,
        target_inc_eq_deg=15.0, prograde_venus=True, lead_days=2.2,
    )
    seg_b1, rec_b1, _ = _shoot_finite_burn_to_pos(
        prop_s, jd_cur, r_h, v_h, m_cur, jd_aim_entry, r_aim_entry,
        sc.main_thrust_n, sc.isp_s, "SUN_ICRF", "KTDU-425A (18.89 kN)",
        "TCM-1 (KTDU-425A Midcourse Correction 1)", "finite_burn_tcm1",
    )
    segments.append((seg_b1, "sun"))
    maneuvers.append(rec_b1)
    jd_cur = float(seg_b1.jd_tdb[-1])
    r_h = seg_b1.r_km[-1].copy()
    v_h = seg_b1.v_kms[-1].copy()
    m_cur = float(seg_b1.mass_kg[-1])

    seg_c2 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_tcm2 - jd_cur) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="heliocentric_cruise_2",
        rtol=1e-11, atol=1e-11, dense_step_s=21600.0,
    )
    segments.append((seg_c2, "sun"))
    jd_cur = float(seg_c2.jd_tdb[-1])
    r_h = seg_c2.r_km[-1].copy()
    v_h = seg_c2.v_kms[-1].copy()
    m_cur = float(seg_c2.mass_kg[-1])

    seg_b2, rec_b2, _ = _shoot_finite_burn_to_pos(
        prop_s, jd_cur, r_h, v_h, m_cur, jd_aim_entry, r_aim_entry,
        sc.main_thrust_n, sc.isp_s, "SUN_ICRF", "KTDU-425A (18.89 kN)",
        "TCM-2 (KTDU-425A Lander Entry Targeting)", "finite_burn_tcm2",
    )
    segments.append((seg_b2, "sun"))
    maneuvers.append(rec_b2)
    jd_cur = float(seg_b2.jd_tdb[-1])
    r_h = seg_b2.r_km[-1].copy()
    v_h = seg_b2.v_kms[-1].copy()
    m_cur = float(seg_b2.mass_kg[-1])

    seg_presep = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_sep - jd_cur) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="lander_release_approach",
        rtol=1e-11, atol=1e-11, dense_step_s=7200.0,
    )
    segments.append((seg_presep, "sun"))
    jd_cur = float(seg_presep.jd_tdb[-1])
    r_h = seg_presep.r_km[-1].copy()
    v_h = seg_presep.v_kms[-1].copy()
    m_cur = float(seg_presep.mass_kg[-1]) - 1645.0

    # 4-pass damped bus deflection burn targeting 35,000 km relay flyby
    _, v_vs_sep = ephem.venus_heliocentric_state(jd_cur)
    v_inf_ref = v_h - v_vs_sep
    for _pass in range(4):
        jd_aim_fb, r_aim_fb = _backprop_venus_approach_target(
            prop_v, ephem, jd_vca, v_inf_ref, 35_000.0, m_cur,
            target_inc_eq_deg=18.0, prograde_venus=True, lead_days=0.7,
        )
        seg_defl, rec_defl, _ = _shoot_finite_burn_to_pos(
            prop_s, jd_cur, r_h, v_h, m_cur, jd_aim_fb, r_aim_fb,
            sc.main_thrust_n, sc.isp_s, "SUN_ICRF", "KTDU-425A (18.89 kN)",
            "Bus Deflection Burn (Post-Lander Sep -> 35,000 km Relay Flyby)", "finite_burn_deflection",
        )
        if _pass < 3:
            v_inf_ref = 0.5 * v_inf_ref + 0.5 * (seg_defl.v_kms[-1] - v_vs_sep)

    segments.append((seg_defl, "sun"))
    maneuvers.append(rec_defl)
    jd_cur = float(seg_defl.jd_tdb[-1])
    r_h = seg_defl.r_km[-1].copy()
    v_h = seg_defl.v_kms[-1].copy()
    m_cur = float(seg_defl.mass_kg[-1])

    seg_app_sun = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_vca - jd_cur + 1.0) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="venus_approach_sun",
        rtol=1e-11, atol=1e-11, dense_step_s=3600.0,
    )
    jd_soi_in, r_soi_in, v_soi_in, m_soi_in = _find_venus_soi_crossing(seg_app_sun, ephem, entering=True)
    seg_app_sun = _trim_segment(seg_app_sun, jd_soi_in, r_soi_in, v_soi_in, m_soi_in)
    segments.append((seg_app_sun, "sun"))

    r_vs_in, v_vs_in = ephem.venus_heliocentric_state(jd_soi_in)
    r_v0 = r_soi_in - r_vs_in
    v_v0 = v_soi_in - v_vs_in

    def ev_vsoi_out(t: float, y: np.ndarray) -> float:
        return float(np.linalg.norm(y[:3])) - VENUS_SOI_APPROX_KM
    ev_vsoi_out.terminal = True  # type: ignore[attr-defined]
    ev_vsoi_out.direction = 1.0  # type: ignore[attr-defined]

    seg_vfb_wait = prop_v.propagate(
        jd_soi_in, r_v0, v_v0, 1800.0,
        mass_kg=m_soi_in, phase="venus_flyby",
        rtol=1e-11, atol=1e-11, dense_step_s=300.0,
    )
    segments.append((seg_vfb_wait, "venus"))
    seg_vfb = prop_v.propagate(
        seg_vfb_wait.final_jd, seg_vfb_wait.final_r, seg_vfb_wait.final_v,
        6.0 * SECONDS_PER_DAY - 1800.0,
        mass_kg=seg_vfb_wait.final_mass, phase="venus_flyby",
        rtol=1e-11, atol=1e-11, dense_step_s=300.0, events=[ev_vsoi_out],
    )
    segments.append((seg_vfb, "venus"))

    dists_v = np.linalg.norm(seg_vfb.r_km, axis=1)
    idx_vca = int(np.argmin(dists_v))
    r_min_v = float(dists_v[idx_vca])
    vfb_info = {
        "ca_utc": jd_tdb_to_utc_iso(float(seg_vfb.jd_tdb[idx_vca])),
        "r_min_km": round(r_min_v, 2),
        "alt_km": round(r_min_v - R_VENUS, 2),
        "r_min_radii": round(r_min_v / R_VENUS, 3),
        "v_rel_kms": round(float(np.linalg.norm(seg_vfb.v_kms[idx_vca])), 3),
        "historical_r_min_km": 35_000.0,
    }

    jd_cur = float(seg_vfb.jd_tdb[-1])
    r_vs_out, v_vs_out = ephem.venus_heliocentric_state(jd_cur)
    r_h = r_vs_out + seg_vfb.r_km[-1]
    v_h = v_vs_out + seg_vfb.v_kms[-1]
    m_cur = float(seg_vfb.mass_kg[-1])

    seg_post1 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_signe_burn - jd_cur) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="heliocentric_post_flyby",
        rtol=1e-11, atol=1e-11, dense_step_s=21600.0,
    )
    segments.append((seg_post1, "sun"))
    jd_cur = float(seg_post1.jd_tdb[-1])
    r_h = seg_post1.r_km[-1].copy()
    v_h = seg_post1.v_kms[-1].copy()
    m_cur = float(seg_post1.mass_kg[-1])

    seg_signe, rec_signe = _prograde_finite_burn(
        prop_s, jd_cur, r_h, v_h, m_cur, dv_target_ms=350.0,
        thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        engine_name="KTDU-425A (18.89 kN)",
        burn_name="Post-Flyby Heliocentric Trim (Signe-2MZ1 GRB Baseline)",
        phase="finite_burn_post_flyby",
    )
    segments.append((seg_signe, "sun"))
    maneuvers.append(rec_signe)
    jd_cur = float(seg_signe.jd_tdb[-1])
    r_h = seg_signe.r_km[-1].copy()
    v_h = seg_signe.v_kms[-1].copy()
    m_cur = float(seg_signe.mass_kg[-1])

    seg_post2 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_end - jd_cur) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="heliocentric_extended_cruise",
        rtol=1e-11, atol=1e-11, dense_step_s=21600.0,
    )
    segments.append((seg_post2, "sun"))
    ho_post = _heliocentric_elements(seg_post2.r_km[-1], seg_post2.v_kms[-1])

    margin_kg = m_cur - sc.dry_mass_kg
    converged = abs(r_min_v - 35_000.0) < 3500.0 and margin_kg > 0.0

    summary = {
        "mission_id": "VENERA_12",
        "name_cn": "金星 12 号 (Venera 12 · 110分钟表面续航与雷电探测)",
        "name_en": "Venera 12 (Flyby Relay Bus, 110-min Lander & Signe-2MZ1)",
        "cospar_id": "1978-086A",
        "agency": "USSR / NPO Lavochkin",
        "launch_utc": jd_tdb_to_utc_iso(jd_launch),
        "end_utc": jd_tdb_to_utc_iso(float(seg_post2.jd_tdb[-1])),
        "extended_mission_end_utc": "1980-04-18T00:00:00Z",
        "c3_km2_s2": round(c3_launch, 3),
        "total_tof_days": round(float(seg_post2.jd_tdb[-1]) - jd_launch, 3),
        "initial_mass_kg": sc.mass_kg,
        "descent_module_mass_kg": 1645.0,
        "lander_mass_kg": 750.0,
        "descent_separation_utc": jd_tdb_to_utc_iso(jd_sep),
        "dry_mass_kg": sc.dry_mass_kg,
        "final_mass_kg": round(m_cur, 3),
        "propellant_margin_kg": round(margin_kg, 3),
        "total_dv_ms": round(sum(m.dv_mag_ms for m in maneuvers), 2),
        "converged": bool(converged),
        "flybys": {
            "venus_flyby": vfb_info,
        },
        "heliocentric_orbit": ho_post,
        "maneuvers": [maneuver_to_dict(m) for m in maneuvers],
        "mission_history_note": (
            "Launched 1978-09-14T02:25:13Z aboard Proton-K/D-1 (4V-1 No. 361) from Baikonur Site 81/24, "
            "arriving at Venus four days ahead of sister craft Venera 11. After TCMs on 1978-09-21 and 1978-12-14, "
            "the 1,645 kg descent sphere separated on 1978-12-19 while the bus deflected into a ~35,000 km relay flyby "
            "on 1978-12-21. The lander touched down at 7S, 294E (03:30Z) and operated for 110 minutes; the bus executed "
            "a ~350 m/s heliocentric trim on 1979-02-05 for Signe-2MZ1 GRB triangulation (last contact 1980-04-18)."
        ),
        "ephemeris_search_note": (
            "Checked JPL Horizons API ('Venera 12', '1978-086A'), NAIF/PDS, and NASA NSSDCA: no public SPK "
            "ephemeris exists. Validated quantitatively against Siddiqi (2018) Beyond Earth and RussianSpaceWeb "
            "(~35,000 km Venus relay flyby on 1978-12-21 and 1979-02-05 ~350 m/s post-flyby heliocentric maneuver)."
        ),
        "references": [
            "Siddiqi, A. A. (2018), Beyond Earth: A Chronicle of Deep Space Exploration, NASA SP-2018-4041",
            "Zak, A., RussianSpaceWeb: Venera-11 and Venera-12 (4V-1 No. 360/361) mission log",
            "Huntress, W. T. & Marov, M. Ya. (2011), Soviet Robots in the Solar System, Springer Praxis",
        ],
    }
    return VenusMissionResult(
        mission_id="VENERA_12",
        name_cn=summary["name_cn"],
        name_en=summary["name_en"],
        cospar_id="1978-086A",
        launch_utc=summary["launch_utc"],
        end_utc=summary["end_utc"],
        converged=bool(converged),
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
    )


# =====================================================================
# 4. VENERA 14 (1981-110A) — Flyby Relay Bus + Color Panorama & Drill
# =====================================================================

def reconstruct_venera_14(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> VenusMissionResult:
    """Reconstruct Venera 14 (1981-11-04 -> lander sep -> 1982-03-05 36,000 km relay flyby -> heliocentric cruise)."""
    sc = SpacecraftConfig(
        mass_kg=4394.5,
        dry_mass_kg=1632.71,
        area_m2=14.0,  # Engineering estimate for 4V-1M bus
        cr=1.30,
        cd=2.2,
        main_thrust_n=18890.0,
        isp_s=315.0,
        tcm_thrust_n=50.0,
        tcm_isp_s=65.0,
        engine_name="KTDU-425A (18.89 kN)",
    )
    prop_e, prop_s, prop_v = _make_venus_propagators(ephem, earth_grav, moon_grav, sc)

    jd_launch = utc_to_jd_tdb("1981-11-04T05:31:00Z")
    jd_tcm1 = utc_to_jd_tdb("1981-11-14T12:00:00Z")
    jd_tcm2 = utc_to_jd_tdb("1982-02-25T12:00:00Z")
    jd_sep = utc_to_jd_tdb("1982-03-03T04:00:00Z")
    jd_vca = utc_to_jd_tdb("1982-03-05T07:00:10Z")
    jd_end = utc_to_jd_tdb("1982-05-05T00:00:00Z")

    r_e0, v_e0 = ephem.earth_heliocentric_state(jd_launch)
    r_v1, v_v1 = ephem.venus_heliocentric_state(jd_vca)
    v_dep_h, v_arr_h = solve_lambert_universal(r_e0, r_v1, (jd_vca - jd_launch) * SECONDS_PER_DAY, GM_SUN)
    v_inf_dep = v_dep_h - v_e0
    v_inf_in = v_arr_h - v_v1
    c3_launch = float(np.dot(v_inf_dep, v_inf_dep))

    r_e_dep, v_e_dep = build_earth_hyperbolic_departure_state(v_inf_dep, hp_km=185.0, inc_deg=51.54)

    def ev_esoi(t: float, y: np.ndarray) -> float:
        return float(np.linalg.norm(y[:3])) - EARTH_SOI_KM
    ev_esoi.terminal = True  # type: ignore[attr-defined]
    ev_esoi.direction = 1.0  # type: ignore[attr-defined]

    seg_dep = prop_e.propagate(
        jd_launch, r_e_dep, v_e_dep, 6.0 * SECONDS_PER_DAY,
        mass_kg=sc.mass_kg, phase="earth_departure",
        rtol=1e-11, atol=1e-11, dense_step_s=600.0, events=[ev_esoi],
    )
    jd_cur = float(seg_dep.jd_tdb[-1])
    r_es, v_es = ephem.earth_heliocentric_state(jd_cur)
    r_h = r_es + seg_dep.r_km[-1]
    v_h = v_es + seg_dep.v_kms[-1]
    m_cur = float(seg_dep.mass_kg[-1])

    segments: list[tuple[PropagationSegment, str]] = [(seg_dep, "earth")]
    maneuvers: list[ManeuverRecord] = []

    seg_c1 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_tcm1 - jd_cur) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="heliocentric_cruise_1",
        rtol=1e-11, atol=1e-11, dense_step_s=14400.0,
    )
    segments.append((seg_c1, "sun"))
    jd_cur = float(seg_c1.jd_tdb[-1])
    r_h = seg_c1.r_km[-1].copy()
    v_h = seg_c1.v_kms[-1].copy()
    m_cur = float(seg_c1.mass_kg[-1])

    jd_aim_entry, r_aim_entry = _backprop_venus_approach_target(
        prop_v, ephem, jd_vca, v_inf_in, R_VENUS + 400.0, m_cur,
        target_inc_eq_deg=15.0, prograde_venus=True, lead_days=2.2,
    )
    seg_b1, rec_b1, _ = _shoot_finite_burn_to_pos(
        prop_s, jd_cur, r_h, v_h, m_cur, jd_aim_entry, r_aim_entry,
        sc.main_thrust_n, sc.isp_s, "SUN_ICRF", "KTDU-425A (18.89 kN)",
        "TCM-1 (KTDU-425A Midcourse Correction 1)", "finite_burn_tcm1",
    )
    segments.append((seg_b1, "sun"))
    maneuvers.append(rec_b1)
    jd_cur = float(seg_b1.jd_tdb[-1])
    r_h = seg_b1.r_km[-1].copy()
    v_h = seg_b1.v_kms[-1].copy()
    m_cur = float(seg_b1.mass_kg[-1])

    seg_c2 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_tcm2 - jd_cur) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="heliocentric_cruise_2",
        rtol=1e-11, atol=1e-11, dense_step_s=21600.0,
    )
    segments.append((seg_c2, "sun"))
    jd_cur = float(seg_c2.jd_tdb[-1])
    r_h = seg_c2.r_km[-1].copy()
    v_h = seg_c2.v_kms[-1].copy()
    m_cur = float(seg_c2.mass_kg[-1])

    seg_b2, rec_b2, _ = _shoot_finite_burn_to_pos(
        prop_s, jd_cur, r_h, v_h, m_cur, jd_aim_entry, r_aim_entry,
        sc.main_thrust_n, sc.isp_s, "SUN_ICRF", "KTDU-425A (18.89 kN)",
        "TCM-2 (KTDU-425A Lander Entry Targeting)", "finite_burn_tcm2",
    )
    segments.append((seg_b2, "sun"))
    maneuvers.append(rec_b2)
    jd_cur = float(seg_b2.jd_tdb[-1])
    r_h = seg_b2.r_km[-1].copy()
    v_h = seg_b2.v_kms[-1].copy()
    m_cur = float(seg_b2.mass_kg[-1])

    seg_presep = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_sep - jd_cur) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="lander_release_approach",
        rtol=1e-11, atol=1e-11, dense_step_s=7200.0,
    )
    segments.append((seg_presep, "sun"))
    jd_cur = float(seg_presep.jd_tdb[-1])
    r_h = seg_presep.r_km[-1].copy()
    v_h = seg_presep.v_kms[-1].copy()
    m_cur = float(seg_presep.mass_kg[-1]) - 1643.72

    # 4-pass damped bus deflection burn targeting 36,000 km relay flyby
    _, v_vs_sep = ephem.venus_heliocentric_state(jd_cur)
    v_inf_ref = v_h - v_vs_sep
    for _pass in range(4):
        jd_aim_fb, r_aim_fb = _backprop_venus_approach_target(
            prop_v, ephem, jd_vca, v_inf_ref, 36_000.0, m_cur,
            target_inc_eq_deg=18.0, prograde_venus=True, lead_days=0.7,
        )
        seg_defl, rec_defl, _ = _shoot_finite_burn_to_pos(
            prop_s, jd_cur, r_h, v_h, m_cur, jd_aim_fb, r_aim_fb,
            sc.main_thrust_n, sc.isp_s, "SUN_ICRF", "KTDU-425A (18.89 kN)",
            "Bus Deflection Burn (Post-Lander Sep -> 36,000 km Relay Flyby)", "finite_burn_deflection",
        )
        if _pass < 3:
            v_inf_ref = 0.5 * v_inf_ref + 0.5 * (seg_defl.v_kms[-1] - v_vs_sep)

    segments.append((seg_defl, "sun"))
    maneuvers.append(rec_defl)
    jd_cur = float(seg_defl.jd_tdb[-1])
    r_h = seg_defl.r_km[-1].copy()
    v_h = seg_defl.v_kms[-1].copy()
    m_cur = float(seg_defl.mass_kg[-1])

    seg_app_sun = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_vca - jd_cur + 1.0) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="venus_approach_sun",
        rtol=1e-11, atol=1e-11, dense_step_s=3600.0,
    )
    jd_soi_in, r_soi_in, v_soi_in, m_soi_in = _find_venus_soi_crossing(seg_app_sun, ephem, entering=True)
    seg_app_sun = _trim_segment(seg_app_sun, jd_soi_in, r_soi_in, v_soi_in, m_soi_in)
    segments.append((seg_app_sun, "sun"))

    r_vs_in, v_vs_in = ephem.venus_heliocentric_state(jd_soi_in)
    r_v0 = r_soi_in - r_vs_in
    v_v0 = v_soi_in - v_vs_in

    def ev_vsoi_out(t: float, y: np.ndarray) -> float:
        return float(np.linalg.norm(y[:3])) - VENUS_SOI_APPROX_KM
    ev_vsoi_out.terminal = True  # type: ignore[attr-defined]
    ev_vsoi_out.direction = 1.0  # type: ignore[attr-defined]

    seg_vfb_wait = prop_v.propagate(
        jd_soi_in, r_v0, v_v0, 1800.0,
        mass_kg=m_soi_in, phase="venus_flyby",
        rtol=1e-11, atol=1e-11, dense_step_s=300.0,
    )
    segments.append((seg_vfb_wait, "venus"))
    seg_vfb = prop_v.propagate(
        seg_vfb_wait.final_jd, seg_vfb_wait.final_r, seg_vfb_wait.final_v,
        6.0 * SECONDS_PER_DAY - 1800.0,
        mass_kg=seg_vfb_wait.final_mass, phase="venus_flyby",
        rtol=1e-11, atol=1e-11, dense_step_s=300.0, events=[ev_vsoi_out],
    )
    segments.append((seg_vfb, "venus"))

    dists_v = np.linalg.norm(seg_vfb.r_km, axis=1)
    idx_vca = int(np.argmin(dists_v))
    r_min_v = float(dists_v[idx_vca])
    vfb_info = {
        "ca_utc": jd_tdb_to_utc_iso(float(seg_vfb.jd_tdb[idx_vca])),
        "r_min_km": round(r_min_v, 2),
        "alt_km": round(r_min_v - R_VENUS, 2),
        "r_min_radii": round(r_min_v / R_VENUS, 3),
        "v_rel_kms": round(float(np.linalg.norm(seg_vfb.v_kms[idx_vca])), 3),
        "historical_r_min_km": 36_000.0,
    }

    jd_cur = float(seg_vfb.jd_tdb[-1])
    r_vs_out, v_vs_out = ephem.venus_heliocentric_state(jd_cur)
    r_h = r_vs_out + seg_vfb.r_km[-1]
    v_h = v_vs_out + seg_vfb.v_kms[-1]
    m_cur = float(seg_vfb.mass_kg[-1])

    seg_post = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_end - jd_cur) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="heliocentric_post_flyby",
        rtol=1e-11, atol=1e-11, dense_step_s=21600.0,
    )
    segments.append((seg_post, "sun"))
    ho_post = _heliocentric_elements(seg_post.r_km[-1], seg_post.v_kms[-1])

    margin_kg = m_cur - sc.dry_mass_kg
    converged = abs(r_min_v - 36_000.0) < 3500.0 and margin_kg > 0.0

    summary = {
        "mission_id": "VENERA_14",
        "name_cn": "金星 14 号 (Venera 14 · 彩色玄武岩全景与钻探分析)",
        "name_en": "Venera 14 (Flyby Relay Bus & Color Basalt Surface Lander)",
        "cospar_id": "1981-110A",
        "agency": "USSR / NPO Lavochkin",
        "launch_utc": jd_tdb_to_utc_iso(jd_launch),
        "end_utc": jd_tdb_to_utc_iso(float(seg_post.jd_tdb[-1])),
        "extended_mission_end_utc": "1983-04-09T00:00:00Z",
        "c3_km2_s2": round(c3_launch, 3),
        "total_tof_days": round(float(seg_post.jd_tdb[-1]) - jd_launch, 3),
        "initial_mass_kg": sc.mass_kg,
        "descent_module_mass_kg": 1643.72,
        "lander_mass_kg": 760.0,
        "descent_separation_utc": jd_tdb_to_utc_iso(jd_sep),
        "dry_mass_kg": sc.dry_mass_kg,
        "final_mass_kg": round(m_cur, 3),
        "propellant_margin_kg": round(margin_kg, 3),
        "total_dv_ms": round(sum(m.dv_mag_ms for m in maneuvers), 2),
        "converged": bool(converged),
        "flybys": {
            "venus_flyby": vfb_info,
        },
        "heliocentric_orbit": ho_post,
        "maneuvers": [maneuver_to_dict(m) for m in maneuvers],
        "mission_history_note": (
            "Launched 1981-11-04T05:31:00Z aboard Proton-K/D-1 (4V-1M No. 761) from Baikonur Site 200/39. "
            "After TCMs on 1981-11-14 and 1982-02-25, the 1,643.72 kg descent sphere (760 kg lander) separated "
            "on 1982-03-03 while the bus deflected into a ~36,000 km Venus relay flyby on 1982-03-05. The lander "
            "touched down at 13.055S, 310.19E (07:00:10Z), survived 57 minutes, analyzed tholeiitic basalt, and "
            "returned color panoramas (bus extended cruise lasted until 1983-04-09)."
        ),
        "ephemeris_search_note": (
            "Checked JPL Horizons API ('Venera 14', '1981-110A'), NAIF/PDS, and NASA NSSDCA: no public SPK "
            "ephemeris exists. Validated quantitatively against Siddiqi (2018) Beyond Earth, NASA HEASARC, and "
            "NSSDCA 1981-110A (~36,000 km Venus relay flyby on 1982-03-05; post-flyby orbit ~0.71 x 0.99 AU)."
        ),
        "references": [
            "Siddiqi, A. A. (2018), Beyond Earth: A Chronicle of Deep Space Exploration, NASA SP-2018-4041",
            "NASA HEASARC: Venera 13 & 14 Mission Summary (1981-110A)",
            "Huntress, W. T. & Marov, M. Ya. (2011), Soviet Robots in the Solar System, Springer Praxis",
        ],
    }
    return VenusMissionResult(
        mission_id="VENERA_14",
        name_cn=summary["name_cn"],
        name_en=summary["name_en"],
        cospar_id="1981-110A",
        launch_utc=summary["launch_utc"],
        end_utc=summary["end_utc"],
        converged=bool(converged),
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
    )


# =====================================================================
# 5. VENERA 16 (1983-054A) — Twin Venus Polar SAR Mapping Orbiter
# =====================================================================

def reconstruct_venera_16(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> VenusMissionResult:
    """Reconstruct Venera 16 (1983-06-07 -> 1983-10-14 VOI -> 24 h polar SAR orbit 1,028 x 66,028 km)."""
    sc = SpacecraftConfig(
        mass_kg=5300.0,
        dry_mass_kg=2807.0,
        area_m2=16.5,  # Engineering estimate for 4V-2 SAR orbiter
        cr=1.30,
        cd=2.2,
        main_thrust_n=18890.0,
        isp_s=315.0,
        tcm_thrust_n=50.0,
        tcm_isp_s=65.0,
        engine_name="KTDU-425A (18.89 kN)",
    )
    prop_e, prop_s, prop_v = _make_venus_propagators(ephem, earth_grav, moon_grav, sc)

    jd_launch = utc_to_jd_tdb("1983-06-07T02:32:00Z")
    jd_tcm1 = utc_to_jd_tdb("1983-06-15T12:00:00Z")
    jd_tcm2 = utc_to_jd_tdb("1983-10-05T12:00:00Z")
    jd_voi_nom = utc_to_jd_tdb("1983-10-14T06:22:00Z")

    r_e0, v_e0 = ephem.earth_heliocentric_state(jd_launch)
    r_v1, v_v1 = ephem.venus_heliocentric_state(jd_voi_nom)
    v_dep_h, v_arr_h = solve_lambert_universal(r_e0, r_v1, (jd_voi_nom - jd_launch) * SECONDS_PER_DAY, GM_SUN)
    v_inf_dep = v_dep_h - v_e0
    v_inf_in = v_arr_h - v_v1
    c3_launch = float(np.dot(v_inf_dep, v_inf_dep))

    r_e_dep, v_e_dep = build_earth_hyperbolic_departure_state(v_inf_dep, hp_km=200.0, inc_deg=51.6)

    def ev_esoi(t: float, y: np.ndarray) -> float:
        return float(np.linalg.norm(y[:3])) - EARTH_SOI_KM
    ev_esoi.terminal = True  # type: ignore[attr-defined]
    ev_esoi.direction = 1.0  # type: ignore[attr-defined]

    seg_dep = prop_e.propagate(
        jd_launch, r_e_dep, v_e_dep, 6.0 * SECONDS_PER_DAY,
        mass_kg=sc.mass_kg, phase="earth_departure",
        rtol=1e-11, atol=1e-11, dense_step_s=600.0, events=[ev_esoi],
    )
    jd_cur = float(seg_dep.jd_tdb[-1])
    r_es, v_es = ephem.earth_heliocentric_state(jd_cur)
    r_h = r_es + seg_dep.r_km[-1]
    v_h = v_es + seg_dep.v_kms[-1]
    m_cur = float(seg_dep.mass_kg[-1])

    segments: list[tuple[PropagationSegment, str]] = [(seg_dep, "earth")]
    maneuvers: list[ManeuverRecord] = []

    seg_c1 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_tcm1 - jd_cur) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="heliocentric_cruise_1",
        rtol=1e-11, atol=1e-11, dense_step_s=21600.0,
    )
    segments.append((seg_c1, "sun"))
    jd_cur = float(seg_c1.jd_tdb[-1])
    r_h = seg_c1.r_km[-1].copy()
    v_h = seg_c1.v_kms[-1].copy()
    m_cur = float(seg_c1.mass_kg[-1])

    r_p_target = 6805.0  # Pre-VOI aim offset (-275 km) to hit historical 1,028 km post-VOI periapsis
    jd_aim, r_aim_sun = _backprop_venus_approach_target(
        prop_v, ephem, jd_voi_nom, v_inf_in, r_p_target, m_cur,
        target_inc_eq_deg=92.5, prograde_venus=False, lead_days=1.2,
    )
    seg_b1, rec_b1, _ = _shoot_finite_burn_to_pos(
        prop_s, jd_cur, r_h, v_h, m_cur, jd_aim, r_aim_sun,
        sc.main_thrust_n, sc.isp_s, "SUN_ICRF", "KTDU-425A (18.89 kN)",
        "TCM-1 (KTDU-425A Midcourse Correction 1)", "finite_burn_tcm1",
    )
    segments.append((seg_b1, "sun"))
    maneuvers.append(rec_b1)
    jd_cur = float(seg_b1.jd_tdb[-1])
    r_h = seg_b1.r_km[-1].copy()
    v_h = seg_b1.v_kms[-1].copy()
    m_cur = float(seg_b1.mass_kg[-1])

    seg_c2 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_tcm2 - jd_cur) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="heliocentric_cruise_2",
        rtol=1e-11, atol=1e-11, dense_step_s=21600.0,
    )
    segments.append((seg_c2, "sun"))
    jd_cur = float(seg_c2.jd_tdb[-1])
    r_h = seg_c2.r_km[-1].copy()
    v_h = seg_c2.v_kms[-1].copy()
    m_cur = float(seg_c2.mass_kg[-1])

    seg_probe = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_aim - jd_cur) * SECONDS_PER_DAY,
        mass_kg=m_cur, rtol=1e-10, atol=1e-10, save_dense=False,
    )
    _, v_vs_aim = ephem.venus_heliocentric_state(jd_aim)
    v_inf_ref = seg_probe.v_kms[-1] - v_vs_aim
    jd_aim, r_aim_sun = _backprop_venus_approach_target(
        prop_v, ephem, jd_voi_nom, v_inf_ref, r_p_target, m_cur,
        target_inc_eq_deg=92.5, prograde_venus=False, lead_days=1.2,
    )
    seg_b2, rec_b2, _ = _shoot_finite_burn_to_pos(
        prop_s, jd_cur, r_h, v_h, m_cur, jd_aim, r_aim_sun,
        sc.main_thrust_n, sc.isp_s, "SUN_ICRF", "KTDU-425A (18.89 kN)",
        "TCM-2 (KTDU-425A Polar Approach Trim)", "finite_burn_tcm2",
    )
    segments.append((seg_b2, "sun"))
    maneuvers.append(rec_b2)
    jd_cur = float(seg_b2.jd_tdb[-1])
    r_h = seg_b2.r_km[-1].copy()
    v_h = seg_b2.v_kms[-1].copy()
    m_cur = float(seg_b2.mass_kg[-1])

    seg_app_sun = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_voi_nom - jd_cur + 0.5) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="venus_approach_sun",
        rtol=1e-11, atol=1e-11, dense_step_s=3600.0,
    )
    jd_soi, r_soi_s, v_soi_s, m_soi = _find_venus_soi_crossing(seg_app_sun, ephem, entering=True)
    seg_app_sun = _trim_segment(seg_app_sun, jd_soi, r_soi_s, v_soi_s, m_soi)
    segments.append((seg_app_sun, "sun"))

    r_vs, v_vs = ephem.venus_heliocentric_state(jd_soi)
    r_v0 = r_soi_s - r_vs
    v_v0 = v_soi_s - v_vs
    seg_vapp = _find_venus_apsis(
        prop_v, jd_soi, r_v0, v_v0, m_soi,
        apsis="peri", max_dt_s=3.0 * SECONDS_PER_DAY, min_wait_s=1800.0,
        phase="venus_approach", dense_step_s=300.0,
    )

    seg_vapp_trim, seg_voi, rec_voi = _centered_venus_voi_burn(
        prop_v, seg_vapp, target_ha_km=72_080.0 - R_VENUS,
        thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        engine_name="KTDU-425A (18.89 kN)",
        burn_name="VOI (KTDU-425A Polar SAR Capture)",
    )
    segments.append((seg_vapp_trim, "venus"))
    segments.append((seg_voi, "venus"))
    maneuvers.append(rec_voi)

    jd_cur = float(seg_voi.jd_tdb[-1])
    r_v = seg_voi.r_km[-1].copy()
    v_v = seg_voi.v_kms[-1].copy()
    m_cur = float(seg_voi.mass_kg[-1])
    oe_sci = venus_orbital_elements(r_v, v_v)

    sci_dur_s = 6.0 * oe_sci["period_h"] * 3600.0
    seg_sci = prop_v.propagate(
        jd_cur, r_v, v_v, sci_dur_s,
        mass_kg=m_cur, phase="venus_science_orbit",
        rtol=1e-11, atol=1e-11, dense_step_s=300.0,
    )
    segments.append((seg_sci, "venus"))

    margin_kg = m_cur - sc.dry_mass_kg
    converged = (
        abs(oe_sci["hp_km"] - 1028.2) < 200.0
        and abs(oe_sci["ha_km"] - 66_028.2) < 1000.0
        and margin_kg > 0.0
    )

    summary = {
        "mission_id": "VENERA_16",
        "name_cn": "金星 16 号 (Venera 16 · 双星合成孔径雷达极轨测绘器)",
        "name_en": "Venera 16 (Twin Polar SAR Mapping Orbiter)",
        "cospar_id": "1983-054A",
        "agency": "USSR / NPO Lavochkin",
        "launch_utc": jd_tdb_to_utc_iso(jd_launch),
        "end_utc": jd_tdb_to_utc_iso(float(seg_sci.jd_tdb[-1])),
        "extended_mission_end_utc": "1985-06-13T00:00:00Z",
        "c3_km2_s2": round(c3_launch, 3),
        "total_tof_days": round(float(seg_sci.jd_tdb[-1]) - jd_launch, 3),
        "initial_mass_kg": sc.mass_kg,
        "dry_mass_kg": sc.dry_mass_kg,
        "final_mass_kg": round(m_cur, 3),
        "propellant_margin_kg": round(margin_kg, 3),
        "total_dv_ms": round(sum(m.dv_mag_ms for m in maneuvers), 2),
        "converged": bool(converged),
        "science_orbit": {
            "hp_km": round(oe_sci["hp_km"], 2),
            "ha_km": round(oe_sci["ha_km"], 2),
            "period_h": round(oe_sci["period_h"], 3),
            "inc_eq_deg": round(oe_sci["inc_eq_deg"], 2),
            "ecc": round(oe_sci["e"], 5),
            "historical_benchmark": "1,028 x 66,028 km alt (r_p=7,080, r_a=72,080 km), T=24.0 h, i=92.5 deg (PDS/PPI)",
        },
        "maneuvers": [maneuver_to_dict(m) for m in maneuvers],
        "mission_history_note": (
            "Launched 1983-06-07T02:32:00Z aboard Proton-K/D-1 (4V-2 No. 861) from Baikonur Site 200/40 as "
            "twin to Venera 15. Entered a 24 h near-polar Venus orbit (r_p=7,080 km, r_a=72,080 km, i=92.5 deg, "
            "offset ~4 deg in longitude from Venera 15) on 1983-10-14T06:22Z. Together with Venera 15, its Polyus-V "
            "SAR mapped the northern hemisphere down to 30N at 1-2 km resolution (last contact 1985-06-13)."
        ),
        "ephemeris_search_note": (
            "Checked JPL Horizons API ('Venera 16', '1983-054A'), NAIF/PDS, and NASA NSSDCA: no public SPK "
            "ephemeris exists (PDS/PPI hosts radar/ROE science datasets only). Validated quantitatively against "
            "PDS/PPI and Siddiqi (2018) orbital parameters (r_p=7,080 km, r_a=72,080 km, T=24 h, i=92.5 deg)."
        ),
        "references": [
            "NASA PDS/PPI Archive: Venera 15 & 16 Mission Profile (r_p=7,080 km, r_a=72,080 km, i=92.5 deg)",
            "Siddiqi, A. A. (2018), Beyond Earth: A Chronicle of Deep Space Exploration, NASA SP-2018-4041",
            "Huntress, W. T. & Marov, M. Ya. (2011), Soviet Robots in the Solar System, Springer Praxis",
        ],
    }
    return VenusMissionResult(
        mission_id="VENERA_16",
        name_cn=summary["name_cn"],
        name_en=summary["name_en"],
        cospar_id="1983-054A",
        launch_utc=summary["launch_utc"],
        end_utc=summary["end_utc"],
        converged=bool(converged),
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
    )


VENUS_WAVE5_RUNNERS = {
    "VENERA_10": reconstruct_venera_10,
    "VENERA_11": reconstruct_venera_11,
    "VENERA_12": reconstruct_venera_12,
    "VENERA_14": reconstruct_venera_14,
    "VENERA_16": reconstruct_venera_16,
}
