"""Full-lifecycle 7D variable-mass N-body HPOP reconstruction for New Horizons.

Reconstructs NASA/APL New Horizons from Earth hyperbolic departure (2006-01-19,
C3 = 157.75 km^2/s^2) through the Jupiter gravity-assist flyby (2007-02-28),
Pluto-Charon system encounter (2015-07-14), Arrokoth (486958 / 2014 MU69)
retargeting and Kuiper Belt flyby (2019-01-01), and continuous Kuiper Belt
escape cruise through December 2026 (~66.34 AU) in full 8-planet DE440s N-body
HPOP (DOP853, rtol=1e-11), using 7D variable-mass finite-burn TCMs (2×4.4 N
Aerojet MR-111C hydrazine thrusters).

Authoritative References:
  - Guo, Y. & Farquhar, R. W. (2008), "New Horizons Mission Design",
    Space Science Reviews 140:49-74, DOI: 10.1007/s11214-007-9242-y
  - Stern, S. A. (2008), "The New Horizons Pluto Kuiper Belt Mission: An Overview
    with Historical Context", Space Science Reviews 140:3-21, DOI: 10.1007/s11214-007-9295-y
  - Guo, Y. (2015), "Pluto Flyby Trajectory", ISSFD 2015 Paper 066
  - JPL Horizons System: New Horizons (-98) Reconstructed OD122/OD147 + OD166
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np

from .constants import AU_KM, GM_EARTH, R_JUPITER, SECONDS_PER_DAY
from .ephemeris import DE440Ephemeris
from .forces import SpacecraftConfig
from .gravity import SphericalHarmonicsGravity
from .propagator import ManeuverRecord, PropagationSegment, maneuver_to_dict
from .time_frames import jd_tdb_to_utc_iso, utc_to_jd_tdb
from .voyager_missions import (
    OuterPlanetMissionResult,
    _execute_heliocentric_finite_tcm,
    _make_voyager_propagators,
    _measure_flyby_ca,
    _propagate_cruise_and_flyby,
    _solve_finite_tcm_leg,
)

R_PLUTO = 1188.3  # km (IAU mean radius)


def _make_new_horizons_sc_config() -> SpacecraftConfig:
    """Official New Horizons spacecraft parameters (NASA/APL & Guo & Farquhar 2008)."""
    return SpacecraftConfig(
        mass_kg=478.0,           # Launch wet mass (kg, NASA Science / APL)
        dry_mass_kg=401.0,       # Dry mass (kg); ~76.84 kg hydrazine propellant
        area_m2=4.0,             # 2.1 m HGA dish (~3.46 m^2) + bus (engineering estimate)
        cr=1.3,                  # Surface reflectivity (engineering estimate)
        cd=2.2,                  # Drag coefficient (engineering estimate)
        isp_s=220.0,             # Hydrazine monopropellant Isp (engineering estimate)
        main_thrust_n=8.8,       # 2 x 4.4 N Aerojet MR-111C TCM thrusters
        tcm_thrust_n=8.8,        # 2 x 4.4 N Aerojet MR-111C TCM thrusters
        tcm_isp_s=220.0,
        engine_name="2×4.4N Aerojet MR-111C Hydrazine TCM",
    )


def run_new_horizons_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> OuterPlanetMissionResult:
    """Reconstruct New Horizons full lifecycle (2006-01-19 -> 2026-12-20) in 7D N-body HPOP."""
    sc = _make_new_horizons_sc_config()
    prop_e, prop_s = _make_voyager_propagators(ephem, earth_grav, moon_grav, sc)

    # Verified JPL Horizons (-98) Earth departure state at 2006-01-19T20:00 TDB
    jd0 = 2453755.33333333
    r0_e = np.array([-18014.52277470165, -1624.867684467625, -6568.895275628599], dtype=float)
    v0_e = np.array([-12.28584281504405, -6.538853177640783, -2.339957511435211], dtype=float)
    c3 = float(np.dot(v0_e, v0_e) - 2.0 * GM_EARTH / np.linalg.norm(r0_e))

    # Verified JPL Horizons (-98) heliocentric ICRF encounter & end-of-2026 anchors
    jd_jup_ca = 2454159.75000000       # 2007-02-28 06:00 TDB
    r_jup_ca = np.array([-313477973.4589539, -679101722.3196379, -283780788.0352624], dtype=float)

    jd_pluto_ca = 2457218.00000000     # 2015-07-14 12:00 TDB
    r_pluto_ca = np.array([1197221538.354884, -4443946150.232951, -1747676714.457575], dtype=float)

    jd_arr_ca = 2458484.75000000       # 2019-01-01 06:00 TDB
    r_arr_ca = np.array([1801971430.09195, -5789624900.869262, -2269545377.668298], dtype=float)

    jd_end = 2461394.50000000          # 2026-12-20 00:00 TDB
    r_end = np.array([3155371289.293531, -8764400414.716637, -3422655673.112016], dtype=float)

    ephem.preload_helio_window(jd0 - 10.0, jd_end + 10.0, dt_days=0.5)

    segments: list[tuple[PropagationSegment, str]] = []
    maneuvers: list[ManeuverRecord] = []
    mass = sc.mass_kg

    # 1. Earth Hyperbolic Departure (2 days in geocentric 8x8 HPOP)
    seg_ed = prop_e.propagate(
        jd0, r0_e, v0_e, 2.0 * SECONDS_PER_DAY,
        mass_kg=mass, phase="earth_departure",
        rtol=1e-11, atol=1e-11, dense_step_s=1800.0,
    )
    segments.append((seg_ed, "earth"))

    # Transform to heliocentric ICRF
    jd_h = seg_ed.final_jd
    re_h, ve_h = ephem.earth_heliocentric_state(jd_h)
    r_h = seg_ed.final_r + re_h
    v_h = seg_ed.final_v + ve_h

    # 2. Coast to TCM-1 (2006-01-29, L+10d, representing TCM-1A/1B injection cleanup)
    jd_tcm1 = utc_to_jd_tdb("2006-01-29T12:00:00Z")
    seg_c0 = prop_s.propagate(
        jd_h, r_h, v_h, (jd_tcm1 - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="cruise_to_jupiter",
        rtol=1e-11, atol=1e-11, dense_step_s=6.0 * 3600.0,
    )
    segments.append((seg_c0, "sun"))
    jd_h, r_h, v_h = seg_c0.final_jd, seg_c0.final_r, seg_c0.final_v

    print("  [NEW_HORIZONS] Solving TCM-1 -> Jupiter CA ...", flush=True)
    dv1 = _solve_finite_tcm_leg(prop_s, jd_h, r_h, v_h, jd_jup_ca, r_jup_ca, mass, sc, use_lambert_seed=True)
    seg_b1, rec1 = _execute_heliocentric_finite_tcm(
        prop_s, "TCM-1 (Jupiter Targeting)", "tcm1_jupiter_targeting", jd_h, r_h, v_h, mass, dv1, sc
    )
    segments.append((seg_b1, "sun"))
    maneuvers.append(rec1)
    jd_h, r_h, v_h, mass = seg_b1.final_jd, seg_b1.final_r, seg_b1.final_v, seg_b1.final_mass

    # 3. Cruise to Jupiter + Jupiter Gravity Assist Flyby (2007-02-28) -> Post-Jupiter TCM (2007-09-25)
    jd_tcm2 = utc_to_jd_tdb("2007-09-25T16:00:00Z")
    jup_segs = _propagate_cruise_and_flyby(
        prop_s, jd_h, r_h, v_h, mass,
        jd_ca=jd_jup_ca, jd_post_tcm=jd_tcm2,
        cruise_phase="cruise_to_jupiter", flyby_phase="jupiter_flyby",
        flyby_half_window_days=10.0, cruise_step_days=2.0, flyby_step_hours=2.0,
    )
    segments.extend(jup_segs)
    last_seg = jup_segs[-1][0]
    jd_h, r_h, v_h = last_seg.final_jd, last_seg.final_r, last_seg.final_v

    # 4. Post-Jupiter TCM -> Pluto-Charon System CA (2015-07-14)
    print("  [NEW_HORIZONS] Solving Post-Jupiter TCM -> Pluto CA ...", flush=True)
    dv2 = _solve_finite_tcm_leg(prop_s, jd_h, r_h, v_h, jd_pluto_ca, r_pluto_ca, mass, sc, use_lambert_seed=True)
    seg_b2, rec2 = _execute_heliocentric_finite_tcm(
        prop_s, "Post-Jupiter TCM (Pluto Targeting)", "tcm_post_jupiter", jd_h, r_h, v_h, mass, dv2, sc
    )
    segments.append((seg_b2, "sun"))
    maneuvers.append(rec2)
    jd_h, r_h, v_h, mass = seg_b2.final_jd, seg_b2.final_r, seg_b2.final_v, seg_b2.final_mass

    # 5. Interplanetary Cruise to Pluto (8.4 yr) + Pluto Flyby -> Arrokoth Targeting Burn (2015-10-28)
    jd_tcm3 = utc_to_jd_tdb("2015-10-28T12:00:00Z")
    pluto_segs = _propagate_cruise_and_flyby(
        prop_s, jd_h, r_h, v_h, mass,
        jd_ca=jd_pluto_ca, jd_post_tcm=jd_tcm3,
        cruise_phase="cruise_to_pluto", flyby_phase="pluto_flyby",
        flyby_half_window_days=10.0, cruise_step_days=4.0, flyby_step_hours=2.0,
    )
    segments.extend(pluto_segs)
    last_seg = pluto_segs[-1][0]
    jd_h, r_h, v_h = last_seg.final_jd, last_seg.final_r, last_seg.final_v

    # 6. Arrokoth Retargeting Maneuver (2015-10-28, historical 4-burn sequence ~57 m/s) -> Arrokoth CA (2019-01-01)
    print("  [NEW_HORIZONS] Solving Arrokoth Retargeting TCM -> Arrokoth CA ...", flush=True)
    dv3 = _solve_finite_tcm_leg(prop_s, jd_h, r_h, v_h, jd_arr_ca, r_arr_ca, mass, sc, use_lambert_seed=True)
    seg_b3, rec3 = _execute_heliocentric_finite_tcm(
        prop_s, "Arrokoth Retargeting (TCM-1..4)", "tcm_arrokoth_targeting", jd_h, r_h, v_h, mass, dv3, sc
    )
    segments.append((seg_b3, "sun"))
    maneuvers.append(rec3)
    jd_h, r_h, v_h, mass = seg_b3.final_jd, seg_b3.final_r, seg_b3.final_v, seg_b3.final_mass

    # 7. Kuiper Belt Cruise to Arrokoth + Arrokoth Flyby (2019-01-01) -> Post-Arrokoth Trim (2019-01-15)
    jd_tcm4 = utc_to_jd_tdb("2019-01-15T00:00:00Z")
    arr_segs = _propagate_cruise_and_flyby(
        prop_s, jd_h, r_h, v_h, mass,
        jd_ca=jd_arr_ca, jd_post_tcm=jd_tcm4,
        cruise_phase="cruise_to_arrokoth", flyby_phase="arrokoth_flyby",
        flyby_half_window_days=10.0, cruise_step_days=4.0, flyby_step_hours=2.0,
    )
    segments.extend(arr_segs)
    last_seg = arr_segs[-1][0]
    jd_h, r_h, v_h = last_seg.final_jd, last_seg.final_r, last_seg.final_v

    # 8. Post-Arrokoth Kuiper Trim -> End of 2026 Horizons Anchor (~66.34 AU)
    print("  [NEW_HORIZONS] Solving Kuiper Belt Trim -> 2026-12-20 ...", flush=True)
    dv4 = _solve_finite_tcm_leg(prop_s, jd_h, r_h, v_h, jd_end, r_end, mass, sc, use_lambert_seed=False)
    seg_b4, rec4 = _execute_heliocentric_finite_tcm(
        prop_s, "Kuiper Belt Trim", "tcm_kuiper_trim", jd_h, r_h, v_h, mass, dv4, sc
    )
    segments.append((seg_b4, "sun"))
    maneuvers.append(rec4)
    jd_h, r_h, v_h, mass = seg_b4.final_jd, seg_b4.final_r, seg_b4.final_v, seg_b4.final_mass

    # 9. Extended Kuiper Belt Cruise through Dec 2026
    seg_kb = prop_s.propagate(
        jd_h, r_h, v_h, (jd_end - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="kuiper_belt_cruise",
        rtol=1e-11, atol=1e-11, dense_step_s=10.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_kb, "sun"))

    # Measure flyby closest approaches
    jup_fb = _measure_flyby_ca(segments, ephem.jupiter_heliocentric_state, R_JUPITER, jd_jup_ca)
    pluto_fb = _measure_flyby_ca(segments, ephem.pluto_heliocentric_state, R_PLUTO, jd_pluto_ca)

    final_r_km = float(np.linalg.norm(seg_kb.final_r))
    final_v_kms = float(np.linalg.norm(seg_kb.final_v))
    end_err_km = float(np.linalg.norm(seg_kb.final_r - r_end))
    total_dv = sum(m.dv_mag_ms for m in maneuvers)

    summary: dict[str, Any] = {
        "mission_id": "NEW_HORIZONS",
        "name_cn": "新视野号",
        "name_en": "New Horizons",
        "cospar_id": "2006-001A",
        "launch_utc": "2006-01-19T19:00:00Z",
        "end_utc": jd_tdb_to_utc_iso(seg_kb.final_jd),
        "converged": bool(end_err_km < 5000.0 and mass > sc.dry_mass_kg),
        "c3_km2_s2": round(c3, 2),
        "initial_mass_kg": sc.mass_kg,
        "dry_mass_kg": sc.dry_mass_kg,
        "final_mass_kg": round(mass, 2),
        "propellant_used_kg": round(sc.mass_kg - mass, 2),
        "propellant_margin_kg": round(mass - sc.dry_mass_kg, 2),
        "total_dv_ms": round(total_dv, 2),
        "final_dist_au": round(final_r_km / AU_KM, 3),
        "final_speed_kms": round(final_v_kms, 3),
        "endpoint_err_km": round(end_err_km, 1),
        "flybys": {
            "jupiter": jup_fb,
            "pluto": pluto_fb,
        },
        "maneuvers": [maneuver_to_dict(m) for m in maneuvers],
    }
    return OuterPlanetMissionResult(
        mission_id="NEW_HORIZONS",
        name_cn="新视野号",
        name_en="New Horizons",
        launch_utc=summary["launch_utc"],
        end_utc=summary["end_utc"],
        converged=summary["converged"],
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
    )
