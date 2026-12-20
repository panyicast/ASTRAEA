"""Full-lifecycle 7D variable-mass N-body HPOP reconstruction for NASA/ESA/ASI Cassini-Huygens.

Reconstructs Cassini-Huygens (COSPAR 1997-061A) from Titan IVB/Centaur Earth
hyperbolic departure (1997-10-15, C3 ~16.6 km^2/s^2) through its 6.7-year VVEJGA
interplanetary trajectory:
  - Venus-1 Gravity Assist (V1GA, 1998-04-26, ~284-297 km altitude)
  - Aphelion Deep Space Maneuver (DSM, 1998-12-03, ~450 m/s, 445 N R-4D-11 main engine)
  - Venus-2 Gravity Assist (V2GA, 1999-06-24, ~600-638 km altitude)
  - Geocentric 8x8 Earth Gravity Assist (EGA, 1999-08-18, ~1,171 km altitude)
  - Jupiter Gravity Assist (JGA, 2000-12-30, ~9.72 million km / 137 R_J)
  - 96-minute 7D Finite-Burn Saturn Orbit Insertion (SOI, 2004-07-01, ~626 m/s)
  - Initial 117-day Saturn capture orbits (Rev 0 & Rev 1 through early 2005, Huygens era)

All in full 8-planet JPL DE440s N-body HPOP (DOP853, rtol=1e-11).

Authoritative References:
  - Peralta, F. & Flanagan, S. (1995), "Cassini Interplanetary Trajectory Design",
    Control Engineering Practice, DOI: 10.1016/0967-0661(95)00171-P
  - Goodson, T. D. et al. (1998), "Cassini Maneuver Experience: Launch and Early Cruise",
    AIAA 1998-4224, DOI: 10.2514/6.1998-4224
  - Leeds, M. W. et al. (1996), "Development of the Cassini Spacecraft Propulsion Subsystem",
    AIAA 1996-2864, DOI: 10.2514/6.1996-2864
  - JPL DESCANSO Book 17 (Rev A, 2016), "Cassini Navigation Performance Assessment"
  - NASA/JPL Horizons System: Cassini (-82) Reconstructed Flight Ephemeris
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np
from scipy.optimize import brentq, least_squares

from .constants import (
    G0_KM_S2,
    GM_EARTH,
    GM_SATURN,
    R_EARTH,
    R_JUPITER,
    R_SATURN,
    R_VENUS,
    SECONDS_PER_DAY,
)
from .ephemeris import DE440Ephemeris
from .forces import SpacecraftConfig
from .gravity import SphericalHarmonicsGravity
from .juno_mission import (
    _execute_main_engine_burn,
    _solve_main_engine_leg,
    _solve_two_stage_tcm,
)
from .propagator import ManeuverRecord, PropagationSegment, maneuver_to_dict
from .time_frames import jd_tdb_to_utc_iso, utc_to_jd_tdb
from .voyager_missions import (
    OuterPlanetMissionResult,
    _execute_heliocentric_finite_tcm,
    _make_voyager_propagators,
    _measure_flyby_ca,
)


def _make_cassini_sc_config() -> SpacecraftConfig:
    """Official Cassini-Huygens spacecraft parameters (AIAA 1996-2864 & JPL Press Kits)."""
    return SpacecraftConfig(
        mass_kg=5655.0,          # Launch wet mass incl. 3,132 kg propellant & Huygens (kg)
        dry_mass_kg=2523.0,      # Dry mass incl. 2,125 kg orbiter + 318 kg Huygens + adapter (kg)
        area_m2=18.0,            # 4 m HGA + bus equivalent cross-section (engineering estimate)
        cr=1.3,                  # Surface reflectivity (engineering estimate)
        cd=2.2,                  # Drag coefficient (engineering estimate)
        isp_s=317.0,             # R-4D-11 445 N bipropellant main engine Isp (s, AIAA 1996-2864)
        main_thrust_n=445.0,     # R-4D-11 nominal thrust (N, AIAA 1996-2864)
        tcm_thrust_n=20.0,       # Effective RCS/main-engine trim thrust for small TCMs (est.)
        tcm_isp_s=225.0,         # Hydrazine monopropellant Isp (engineering estimate)
        engine_name="Marquardt R-4D-11 445 N Bipropellant Main Engine",
    )


def _saturn_period_days(r_rel: np.ndarray, v_rel: np.ndarray) -> float:
    r = float(np.linalg.norm(r_rel))
    v2 = float(np.dot(v_rel, v_rel))
    inv_a = 2.0 / r - v2 / GM_SATURN
    if inv_a <= 0.0:
        return 1e9
    a = 1.0 / inv_a
    return float(2.0 * math.pi * math.sqrt(a**3 / GM_SATURN) / SECONDS_PER_DAY)


def run_cassini_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> OuterPlanetMissionResult:
    """Reconstruct Cassini-Huygens full VVEJGA + Saturn SOI lifecycle (1997-10-15 -> 2005-02)."""
    sc = _make_cassini_sc_config()
    prop_e, prop_s = _make_voyager_propagators(ephem, earth_grav, moon_grav, sc)

    # Verified JPL Horizons (-82) Earth departure state at 1997-10-15T10:00 TDB
    jd0 = 2450736.91666667
    r0_e = np.array([8759.64318300298, -17530.29812253309, -6993.788337626204], dtype=float)
    v0_e = np.array([6.011385380713795, -4.247589949535854, -0.8776792960442309], dtype=float)
    c3 = float(np.dot(v0_e, v0_e) - 2.0 * GM_EARTH / np.linalg.norm(r0_e))

    # Verified JPL Horizons (-82) encounter anchors
    jd_v1_start = 2450929.75000000     # 1998-04-26 06:00 TDB (~8h pre-V1GA)
    r_v1_start_v = np.array([-95972.56051892787, 162194.631859041, 17127.6175811653], dtype=float)
    jd_v1_ca = 2450930.07291667        # 1998-04-26 13:45 TDB (V1GA CA, ~284-297 km alt)
    jd_v1_end = 2450930.41666667       # 1998-04-26 22:00 TDB (~8h post-V1GA)
    r_v1_end_v = np.array([199230.4649717055, 17448.74887492935, -821.1218912752151], dtype=float)

    jd_dsm = 2451150.75000000          # 1998-12-03 06:00 TDB (Aphelion DSM, ~450 m/s)

    jd_v2_start = 2451354.00000000     # 1999-06-24 12:00 TDB (~8.5h pre-V2GA)
    r_v2_start_v = np.array([-275983.8281364859, -111526.8156763935, -36965.19383904491], dtype=float)
    jd_v2_ca = 2451354.35416667        # 1999-06-24 20:30 TDB (V2GA CA, ~600-638 km alt)
    jd_v2_end = 2451354.66666667       # 1999-06-25 04:00 TDB (~7.5h post-V2GA)
    r_v2_end_v = np.array([253624.5668197205, -72031.08247845866, 21460.10463218053], dtype=float)

    jd_ega_start = 2451408.25000000    # 1999-08-17 18:00 TDB (~553,000 km geocentric)
    r_ega_start_geo = np.array([-490017.5306903739, 226565.2891875854, 120379.2598462056], dtype=float)
    jd_ega_end = 2451409.00000000      # 1999-08-18 12:00 TDB (~496,000 km geocentric)
    r_ega_end_geo = np.array([488774.2945554726, -72098.02041286211, -46937.15660802749], dtype=float)

    jd_jga_start = 2451906.50000000    # 2000-12-28 00:00 TDB (2.5d pre-JGA)
    r_jga_start_h = np.array([277369263.8505444, 640730628.3830792, 267869496.1819445], dtype=float)
    jd_jga_ca = 2451909.00000000       # 2000-12-30 12:00 TDB (JGA CA, 137 R_J)
    r_jga_ca_h = np.array([276653111.7585655, 643228673.3897868, 268927037.4680175], dtype=float)

    jd_pre_soi_16d = 2453171.50000000  # 2004-06-15 00:00 TDB (16d pre-SOI approach asymptote)
    r_pre_soi_16d = np.array([-378010429.0112067, 1190683354.354136, 508534515.3362802], dtype=float)
    jd_soi_ca = 2453187.62500000       # 2004-07-01 03:00 TDB (SOI periapsis, ~1.33-1.40 R_S)
    r_soi_sat_ca = np.array([-383993773.8345911, 1192709796.940171, 509242845.1674106], dtype=float)

    jd_sim_end = jd_soi_ca + 240.0     # Through 2 full ~117-day capture orbits (~Feb 2005, Huygens era)
    ephem.preload_helio_window(jd0 - 10.0, jd_sim_end + 15.0, dt_days=0.25)

    # Convert planetary-centered anchors to heliocentric ICRF
    rv_v1s, _ = ephem.venus_heliocentric_state(jd_v1_start)
    r_v1_start_h = rv_v1s + r_v1_start_v
    rv_v1e, _ = ephem.venus_heliocentric_state(jd_v1_end)
    r_v1_end_h = rv_v1e + r_v1_end_v

    rv_v2s, _ = ephem.venus_heliocentric_state(jd_v2_start)
    r_v2_start_h = rv_v2s + r_v2_start_v
    rv_v2e, _ = ephem.venus_heliocentric_state(jd_v2_end)
    r_v2_end_h = rv_v2e + r_v2_end_v

    re_egas, _ = ephem.earth_heliocentric_state(jd_ega_start)
    r_ega_start_h = re_egas + r_ega_start_geo

    # Exact SOI CA heliocentric target at jd_soi_ca (2004-07-01 03:00 TDB)
    # Using Horizons saturn-centric CA state + DE440s Saturn position for consistency
    rs_soi_h, _ = ephem.saturn_heliocentric_state(jd_soi_ca)
    # Horizons SOI CA at 2453187.50000000 is 3h before 2453187.625; target 2453187.50000000 directly!
    jd_soi_anchor = 2453187.50000000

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

    jd_h = seg_ed.final_jd
    re_h, ve_h = ephem.earth_heliocentric_state(jd_h)
    r_h = seg_ed.final_r + re_h
    v_h = seg_ed.final_v + ve_h

    # 2. Early Cruise to TCM-1 (1997-11-09) -> Two-stage lock Venus-1 Flyby (1998-04-26)
    jd_tcm1 = utc_to_jd_tdb("1997-11-09T00:00:00Z")
    seg_c0 = prop_s.propagate(
        jd_h, r_h, v_h, (jd_tcm1 - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="cruise_to_venus1",
        rtol=1e-11, atol=1e-11, dense_step_s=1.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_c0, "sun"))
    jd_h, r_h, v_h = seg_c0.final_jd, seg_c0.final_r, seg_c0.final_v

    print("  [CASSINI] Solving TCM-1 -> Venus-1 approach entry ...", flush=True)
    tof_v1_in = (jd_v1_start - jd_h) * SECONDS_PER_DAY
    sol_tcm1 = least_squares(
        lambda dv: (
            prop_s.propagate(
                jd_h, r_h, v_h + dv, tof_v1_in,
                mass_kg=mass, phase="s_t1", rtol=1e-10, atol=1e-10, save_dense=False,
            ).final_r - r_v1_start_h
        ) / 1000.0,
        x0=np.zeros(3),
        bounds=(-0.08, 0.08),
        diff_step=1e-5,
        xtol=1e-10,
        ftol=1e-10,
        max_nfev=25,
    )
    seg_tcm1, rec_tcm1 = _execute_heliocentric_finite_tcm(
        prop_s, "TCM-1 (Venus-1 Targeting)", "tcm_pre_v1",
        jd_h, r_h, v_h, mass, sol_tcm1.x, sc,
    )
    segments.append((seg_tcm1, "sun"))
    maneuvers.append(rec_tcm1)
    jd_h, r_h, v_h, mass = seg_tcm1.final_jd, seg_tcm1.final_r, seg_tcm1.final_v, seg_tcm1.final_mass
    print(f"    TCM-1 = {rec_tcm1.dv_mag_ms:.2f} m/s", flush=True)

    # Coast to Venus-1 entry -> B-plane trim across 16h Venus-1 flyby -> coast to Aphelion DSM
    seg_to_v1 = prop_s.propagate(
        jd_h, r_h, v_h, (jd_v1_start - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="cruise_to_venus1",
        rtol=1e-11, atol=1e-11, dense_step_s=2.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_to_v1, "sun"))
    jd_h, r_h, v_h = seg_to_v1.final_jd, seg_to_v1.final_r, seg_to_v1.final_v

    print("  [CASSINI] Solving Pre-V1 B-Plane Trim (~297 km Venus-1 flyby) ...", flush=True)
    tof_v1 = (jd_v1_end - jd_h) * SECONDS_PER_DAY
    jd_v1_h0 = jd_h

    def _venus1_guard(t_s: float, y: np.ndarray) -> float:
        rv, _ = ephem.venus_heliocentric_state(jd_v1_h0 + t_s / SECONDS_PER_DAY)
        return float(np.linalg.norm(y[:3] - rv) - (R_VENUS + 50.0))

    _venus1_guard.terminal = True
    _venus1_guard.direction = -1.0

    def _res_v1(dv: np.ndarray) -> np.ndarray:
        try:
            seg = prop_s.propagate(
                jd_v1_h0, r_h, v_h + dv, tof_v1,
                mass_kg=mass, phase="s_v1", rtol=1e-9, atol=1e-9,
                method="RK45", events=[_venus1_guard], save_dense=False,
            )
            if seg.final_jd < jd_v1_end - 1e-4:
                return np.full(3, 1e4)
            return (seg.final_r - r_v1_end_h) / 100.0
        except RuntimeError:
            return np.full(3, 1e4)

    sol_v1_trim = least_squares(
        _res_v1,
        x0=np.zeros(3),
        bounds=(-0.05, 0.05),
        diff_step=1e-5,
        xtol=1e-9,
        ftol=1e-9,
        max_nfev=25,
    )
    seg_v1_trim, rec_v1_trim = _execute_heliocentric_finite_tcm(
        prop_s, "TCM-2 (Pre-Venus-1 B-Plane Trim)", "tcm_v1_trim",
        jd_h, r_h, v_h, mass, sol_v1_trim.x, sc,
    )
    segments.append((seg_v1_trim, "sun"))
    maneuvers.append(rec_v1_trim)
    jd_h, r_h, v_h, mass = seg_v1_trim.final_jd, seg_v1_trim.final_r, seg_v1_trim.final_v, seg_v1_trim.final_mass
    print(f"    TCM-2 = {rec_v1_trim.dv_mag_ms:.2f} m/s (res={float(np.linalg.norm(sol_v1_trim.fun))*100:.2f} km)", flush=True)

    seg_v1 = prop_s.propagate(
        jd_h, r_h, v_h, (jd_v1_end - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="venus1_flyby",
        rtol=1e-11, atol=1e-11, dense_step_s=300.0,
    )
    segments.append((seg_v1, "sun"))
    jd_h, r_h, v_h = seg_v1.final_jd, seg_v1.final_r, seg_v1.final_v

    seg_to_dsm = prop_s.propagate(
        jd_h, r_h, v_h, (jd_dsm - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="v1_to_dsm_cruise",
        rtol=1e-11, atol=1e-11, dense_step_s=2.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_to_dsm, "sun"))
    jd_h, r_h, v_h = seg_to_dsm.final_jd, seg_to_dsm.final_r, seg_to_dsm.final_v

    # 3. Aphelion Deep Space Maneuver (DSM, 1998-12-03, ~450 m/s, 445 N R-4D-11 main engine)
    print("  [CASSINI] Solving 7D Finite-Burn Aphelion DSM -> Venus-2 entry ...", flush=True)
    dv_dsm_guess = np.array([0.450, 0.0, 0.0], dtype=float)
    dv_dsm = _solve_main_engine_leg(
        prop_s, jd_h, r_h, v_h, jd_v2_start, r_v2_start_h, mass, sc,
        dv_guess_kms=dv_dsm_guess,
    )
    seg_dsm, rec_dsm = _execute_main_engine_burn(
        prop_s, "DSM (Aphelion Deep Space Maneuver)", "dsm_burn",
        jd_h, r_h, v_h, mass, dv_dsm, sc,
    )
    segments.append((seg_dsm, "sun"))
    maneuvers.append(rec_dsm)
    jd_h, r_h, v_h, mass = seg_dsm.final_jd, seg_dsm.final_r, seg_dsm.final_v, seg_dsm.final_mass
    print(f"    DSM = {rec_dsm.dv_mag_ms:.2f} m/s ({rec_dsm.burn_duration_s/60.0:.1f} min, "
          f"{rec_dsm.propellant_used_kg:.1f} kg)", flush=True)

    # 4. DSM -> Coast to Venus-2 entry -> Pre-V2 B-Plane Trim -> Venus-2 Gravity Assist (1999-06-24)
    seg_to_v2 = prop_s.propagate(
        jd_h, r_h, v_h, (jd_v2_start - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="dsm_to_venus2",
        rtol=1e-11, atol=1e-11, dense_step_s=2.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_to_v2, "sun"))
    jd_h, r_h, v_h = seg_to_v2.final_jd, seg_to_v2.final_r, seg_to_v2.final_v

    print("  [CASSINI] Solving TCM-7 Pre-V2 B-Plane Trim (~638 km Venus-2 flyby) ...", flush=True)
    tof_v2 = (jd_v2_end - jd_h) * SECONDS_PER_DAY
    jd_v2_h0 = jd_h

    def _venus2_guard(t_s: float, y: np.ndarray) -> float:
        rv, _ = ephem.venus_heliocentric_state(jd_v2_h0 + t_s / SECONDS_PER_DAY)
        return float(np.linalg.norm(y[:3] - rv) - (R_VENUS + 50.0))

    _venus2_guard.terminal = True
    _venus2_guard.direction = -1.0

    def _res_v2(dv: np.ndarray) -> np.ndarray:
        try:
            seg = prop_s.propagate(
                jd_v2_h0, r_h, v_h + dv, tof_v2,
                mass_kg=mass, phase="s_v2", rtol=1e-9, atol=1e-9,
                method="RK45", events=[_venus2_guard], save_dense=False,
            )
            if seg.final_jd < jd_v2_end - 1e-4:
                return np.full(3, 1e4)
            return (seg.final_r - r_v2_end_h) / 100.0
        except RuntimeError:
            return np.full(3, 1e4)

    sol_v2_trim = least_squares(
        _res_v2,
        x0=np.zeros(3),
        bounds=(-0.05, 0.05),
        diff_step=1e-5,
        xtol=1e-9,
        ftol=1e-9,
        max_nfev=25,
    )
    seg_tcm7, rec_tcm7 = _execute_heliocentric_finite_tcm(
        prop_s, "TCM-7 (Pre-Venus-2 B-Plane Trim)", "tcm_pre_v2",
        jd_h, r_h, v_h, mass, sol_v2_trim.x, sc,
    )
    segments.append((seg_tcm7, "sun"))
    maneuvers.append(rec_tcm7)
    jd_h, r_h, v_h, mass = seg_tcm7.final_jd, seg_tcm7.final_r, seg_tcm7.final_v, seg_tcm7.final_mass
    print(f"    TCM-7 = {rec_tcm7.dv_mag_ms:.2f} m/s (res={float(np.linalg.norm(sol_v2_trim.fun))*100:.2f} km)", flush=True)

    seg_v2 = prop_s.propagate(
        jd_h, r_h, v_h, (jd_v2_end - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="venus2_flyby",
        rtol=1e-11, atol=1e-11, dense_step_s=300.0,
    )
    segments.append((seg_v2, "sun"))
    jd_h, r_h, v_h = seg_v2.final_jd, seg_v2.final_r, seg_v2.final_v

    # 5. Venus-2 -> Earth Bias-Removal TCM-9 (1999-07-06) -> Earth Hill-Sphere Entry (1999-08-17)
    jd_tcm9 = utc_to_jd_tdb("1999-07-06T00:00:00Z")
    seg_to_tcm9 = prop_s.propagate(
        jd_h, r_h, v_h, (jd_tcm9 - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="venus2_to_earth",
        rtol=1e-11, atol=1e-11, dense_step_s=1.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_to_tcm9, "sun"))
    jd_h, r_h, v_h = seg_to_tcm9.final_jd, seg_to_tcm9.final_r, seg_to_tcm9.final_v

    print("  [CASSINI] Solving TCM-9 -> Earth Gravity Assist entry ...", flush=True)
    tof_e_in = (jd_ega_start - jd_h) * SECONDS_PER_DAY
    sol_tcm9 = least_squares(
        lambda dv: (
            prop_s.propagate(
                jd_h, r_h, v_h + dv, tof_e_in,
                mass_kg=mass, phase="s_t9", rtol=1e-10, atol=1e-10, save_dense=False,
            ).final_r - r_ega_start_h
        ) / 1000.0,
        x0=np.zeros(3),
        bounds=(-0.15, 0.15),
        diff_step=1e-5,
        xtol=1e-10,
        ftol=1e-10,
        max_nfev=25,
    )
    seg_tcm9, rec_tcm9 = _execute_heliocentric_finite_tcm(
        prop_s, "TCM-9 (Earth Bias-Removal & Targeting)", "tcm_pre_ega",
        jd_h, r_h, v_h, mass, sol_tcm9.x, sc,
    )
    segments.append((seg_tcm9, "sun"))
    maneuvers.append(rec_tcm9)
    jd_h, r_h, v_h, mass = seg_tcm9.final_jd, seg_tcm9.final_r, seg_tcm9.final_v, seg_tcm9.final_mass

    seg_to_ega = prop_s.propagate(
        jd_h, r_h, v_h, (jd_ega_start - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="venus2_to_earth",
        rtol=1e-11, atol=1e-11, dense_step_s=1.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_to_ega, "sun"))
    jd_e = seg_to_ega.final_jd
    re_in, ve_in = ephem.earth_heliocentric_state(jd_e)
    r_geo = seg_to_ega.final_r - re_in
    v_geo = seg_to_ega.final_v - ve_in

    # 6. Geocentric 8x8 Pre-EGA B-Plane Trim + 1,171 km Earth Gravity Assist (18h window)
    print("  [CASSINI] Solving Geocentric 8x8 EGA B-plane trim (~1,171 km flyby) ...", flush=True)
    tof_ega = (jd_ega_end - jd_e) * SECONDS_PER_DAY
    sol_ega = least_squares(
        lambda dv: (
            prop_e.propagate(
                jd_e, r_geo, v_geo + dv, tof_ega,
                mass_kg=mass, phase="ega_s", rtol=1e-10, atol=1e-10, save_dense=False,
            ).final_r - r_ega_end_geo
        ) / 100.0,
        x0=np.zeros(3),
        bounds=(-0.08, 0.08),
        diff_step=1e-5,
        xtol=1e-10,
        ftol=1e-10,
        max_nfev=25,
    )
    seg_ega_tcm, rec_ega_tcm = _execute_heliocentric_finite_tcm(
        prop_e, "TCM-11 (Pre-EGA B-Plane Trim)", "tcm_ega_trim",
        jd_e, r_geo, v_geo, mass, sol_ega.x, sc,
    )
    rec_ega_tcm.frame = "EME2000"
    segments.append((seg_ega_tcm, "earth"))
    maneuvers.append(rec_ega_tcm)
    jd_e, r_geo, v_geo, mass = seg_ega_tcm.final_jd, seg_ega_tcm.final_r, seg_ega_tcm.final_v, seg_ega_tcm.final_mass

    seg_ega = prop_e.propagate(
        jd_e, r_geo, v_geo, (jd_ega_end - jd_e) * SECONDS_PER_DAY,
        mass_kg=mass, phase="earth_flyby",
        rtol=1e-11, atol=1e-11, dense_step_s=120.0,
    )
    segments.append((seg_ega, "earth"))
    ega_dists = np.linalg.norm(seg_ega.r_km, axis=1)
    idx_ega_min = int(np.argmin(ega_dists))
    ega_r_min = float(ega_dists[idx_ega_min])
    ega_alt_km = ega_r_min - R_EARTH
    ega_v_rel = float(np.linalg.norm(seg_ega.v_kms[idx_ega_min]))
    ega_ca_utc = jd_tdb_to_utc_iso(float(seg_ega.jd_tdb[idx_ega_min]))
    print(f"    EGA Perigee: {ega_ca_utc}, alt={ega_alt_km:.2f} km (r={ega_r_min:.2f} km), "
          f"v={ega_v_rel:.3f} km/s, TCM-11={rec_ega_tcm.dv_mag_ms:.2f} m/s", flush=True)

    # Convert back to heliocentric ICRF after EGA
    jd_h = seg_ega.final_jd
    re_out, ve_out = ephem.earth_heliocentric_state(jd_h)
    r_h = seg_ega.final_r + re_out
    v_h = seg_ega.final_v + ve_out

    # 7. Post-EGA TCM-13 (1999-09-02) -> Jupiter Gravity Assist (2000-12-30, 137 R_J)
    jd_tcm13 = utc_to_jd_tdb("1999-09-02T00:00:00Z")
    seg_pe = prop_s.propagate(
        jd_h, r_h, v_h, (jd_tcm13 - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="earth_to_jupiter",
        rtol=1e-11, atol=1e-11, dense_step_s=1.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_pe, "sun"))
    jd_h, r_h, v_h = seg_pe.final_jd, seg_pe.final_r, seg_pe.final_v

    print("  [CASSINI] Solving TCM-13 -> Jupiter Gravity Assist (JGA, two-stage) ...", flush=True)
    dv_tcm13 = _solve_two_stage_tcm(
        prop_s, jd_h, r_h, v_h, mass,
        jd_stage1=jd_jga_start, r_stage1=r_jga_start_h,
        jd_stage2=jd_jga_ca, r_stage2=r_jga_ca_h,
        sc=sc, dv_bound_kms=0.15,
    )
    seg_tcm13, rec_tcm13 = _execute_heliocentric_finite_tcm(
        prop_s, "TCM-13 (Post-EGA Jupiter Targeting)", "tcm_post_ega",
        jd_h, r_h, v_h, mass, dv_tcm13, sc,
    )
    segments.append((seg_tcm13, "sun"))
    maneuvers.append(rec_tcm13)
    jd_h, r_h, v_h, mass = seg_tcm13.final_jd, seg_tcm13.final_r, seg_tcm13.final_v, seg_tcm13.final_mass

    seg_to_jga = prop_s.propagate(
        jd_h, r_h, v_h, (jd_jga_start - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="earth_to_jupiter",
        rtol=1e-11, atol=1e-11, dense_step_s=3.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_to_jga, "sun"))
    jd_h, r_h, v_h = seg_to_jga.final_jd, seg_to_jga.final_r, seg_to_jga.final_v

    jd_jga_end = jd_jga_ca + 2.5
    seg_jga = prop_s.propagate(
        jd_h, r_h, v_h, (jd_jga_end - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="jupiter_flyby",
        rtol=1e-11, atol=1e-11, dense_step_s=3600.0,
    )
    segments.append((seg_jga, "sun"))
    jd_h, r_h, v_h = seg_jga.final_jd, seg_jga.final_r, seg_jga.final_v

    # 8. Post-JGA TCM-17 (2001-02-28) -> Saturn Approach & SOI Periapsis (2004-07-01)
    jd_tcm17 = utc_to_jd_tdb("2001-02-28T00:00:00Z")
    seg_pj = prop_s.propagate(
        jd_h, r_h, v_h, (jd_tcm17 - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="jupiter_to_saturn",
        rtol=1e-11, atol=1e-11, dense_step_s=2.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_pj, "sun"))
    jd_h, r_h, v_h = seg_pj.final_jd, seg_pj.final_r, seg_pj.final_v

    print("  [CASSINI] Solving TCM-17 -> Saturn SOI Periapsis (two-stage) ...", flush=True)
    dv_tcm17 = _solve_two_stage_tcm(
        prop_s, jd_h, r_h, v_h, mass,
        jd_stage1=jd_pre_soi_16d, r_stage1=r_pre_soi_16d,
        jd_stage2=jd_soi_anchor, r_stage2=r_soi_sat_ca,
        sc=sc, dv_bound_kms=0.15,
    )
    seg_tcm17, rec_tcm17 = _execute_heliocentric_finite_tcm(
        prop_s, "TCM-17 (Post-JGA Saturn Targeting)", "tcm_post_jga",
        jd_h, r_h, v_h, mass, dv_tcm17, sc,
    )
    segments.append((seg_tcm17, "sun"))
    maneuvers.append(rec_tcm17)
    jd_h, r_h, v_h, mass = seg_tcm17.final_jd, seg_tcm17.final_r, seg_tcm17.final_v, seg_tcm17.final_mass

    # Outer Cruise to Saturn (3.3 yr) + Saturn Approach down to SOI ignition
    seg_j2s = prop_s.propagate(
        jd_h, r_h, v_h, (jd_pre_soi_16d - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="jupiter_to_saturn",
        rtol=1e-11, atol=1e-11, dense_step_s=4.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_j2s, "sun"))
    jd_h, r_h, v_h = seg_j2s.final_jd, seg_j2s.final_r, seg_j2s.final_v

    seg_app_probe = prop_s.propagate(
        jd_h, r_h, v_h, (jd_soi_ca + 0.5 - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="saturn_approach",
        rtol=1e-11, atol=1e-11, dense_step_s=600.0,
    )
    sat_rs = np.array([ephem.saturn_heliocentric_state(float(j))[0] for j in seg_app_probe.jd_tdb])
    d_sat = np.linalg.norm(seg_app_probe.r_km - sat_rs, axis=1)
    idx_ps = int(np.argmin(d_sat))
    jd_ps = float(seg_app_probe.jd_tdb[idx_ps])
    # Center the ~96-minute SOI burn around Saturn periapsis (-48 min)
    jd_soi_start = jd_ps - 2880.0 / SECONDS_PER_DAY

    seg_app = prop_s.propagate(
        jd_h, r_h, v_h, (jd_soi_start - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="saturn_approach",
        rtol=1e-11, atol=1e-11, dense_step_s=1800.0,
    )
    segments.append((seg_app, "sun"))
    jd_h, r_h, v_h = seg_app.final_jd, seg_app.final_r, seg_app.final_v

    # 9. Solve & Execute 7D Finite-Burn Saturn Orbit Insertion (SOI) into 117-day capture orbit
    print("  [CASSINI] Solving 7D Finite-Burn SOI -> 117-day Saturn capture orbit ...", flush=True)
    rs0, vs0 = ephem.saturn_heliocentric_state(jd_ps)
    v_rel_ps = seg_app_probe.v_kms[idx_ps] - vs0
    u_retro = -v_rel_ps / np.linalg.norm(v_rel_ps)
    ve_kms = sc.isp_s * G0_KM_S2
    mdot = sc.main_thrust_n / (sc.isp_s * 9.80665)

    def eval_soi_period(dv_ms: float) -> float:
        dv_kms = dv_ms / 1000.0
        burn_s = mass * (1.0 - math.exp(-dv_kms / ve_kms)) / mdot
        sb = prop_s.propagate_finite_burn(
            jd_h, r_h, v_h, mass,
            thrust_n=sc.main_thrust_n, isp_s=sc.isp_s, burn_sec=burn_s,
            attitude_law="INERTIAL_VEC", dir_vec=u_retro,
            phase="soi_test", rtol=1e-10, atol=1e-10, dense_step_s=max(60.0, burn_s / 8.0),
        )
        rs_end, vs_end = ephem.saturn_heliocentric_state(sb.final_jd)
        return _saturn_period_days(sb.final_r - rs_end, sb.final_v - vs_end)

    target_period_d = 117.0
    dv_lo, dv_hi = 350.0, 1200.0
    for cand in np.linspace(350.0, 1200.0, 35):
        p = eval_soi_period(float(cand))
        if p < target_period_d:
            dv_hi = float(cand)
            break
        dv_lo = float(cand)
    dv_soi_ms = float(brentq(lambda x: eval_soi_period(x) - target_period_d, dv_lo, dv_hi, xtol=0.05))
    dv_soi_vec = (dv_soi_ms / 1000.0) * u_retro
    seg_soi, rec_soi = _execute_main_engine_burn(
        prop_s, "SOI (Saturn Orbit Insertion)", "soi_burn",
        jd_h, r_h, v_h, mass, dv_soi_vec, sc,
    )
    segments.append((seg_soi, "sun"))
    maneuvers.append(rec_soi)
    jd_h, r_h, v_h, mass = seg_soi.final_jd, seg_soi.final_r, seg_soi.final_v, seg_soi.final_mass

    rs_post, vs_post = ephem.saturn_heliocentric_state(jd_h)
    r_rel_post = r_h - rs_post
    v_rel_post = v_h - vs_post
    post_period_d = _saturn_period_days(r_rel_post, v_rel_post)
    h_vec = np.cross(r_rel_post, v_rel_post)
    inc_deg = float(math.degrees(math.acos(np.clip(h_vec[2] / np.linalg.norm(h_vec), -1.0, 1.0))))
    print(f"    SOI = {rec_soi.dv_mag_ms:.2f} m/s ({rec_soi.burn_duration_s/60.0:.1f} min, "
          f"{rec_soi.propellant_used_kg:.1f} kg) -> T={post_period_d:.2f} d, inc={inc_deg:.2f} deg", flush=True)

    # 10. Propagate 2 full ~117-day Saturn capture orbits (Rev 0 & Rev 1 through Feb 2005, Huygens era)
    for orb_idx in range(1, 3):
        t_orb = post_period_d
        for dt_d, step_s in [(3.0, 1800.0), (t_orb - 6.0, 18.0 * 3600.0), (3.0, 1800.0)]:
            seg_o = prop_s.propagate(
                jd_h, r_h, v_h, dt_d * SECONDS_PER_DAY,
                mass_kg=mass, phase=f"saturn_capture_orbit_{orb_idx}",
                rtol=1e-11, atol=1e-11, dense_step_s=step_s,
            )
            segments.append((seg_o, "sun"))
            jd_h, r_h, v_h = seg_o.final_jd, seg_o.final_r, seg_o.final_v

    v1_fb = _measure_flyby_ca(segments, ephem.venus_heliocentric_state, R_VENUS, jd_v1_ca)
    v2_fb = _measure_flyby_ca(segments, ephem.venus_heliocentric_state, R_VENUS, jd_v2_ca)
    ega_fb = {
        "ca_utc": ega_ca_utc,
        "r_min_km": round(ega_r_min, 2),
        "alt_min_km": round(ega_alt_km, 2),
        "r_min_radii": round(ega_r_min / R_EARTH, 3),
        "v_rel_kms": round(ega_v_rel, 3),
    }
    jga_fb = _measure_flyby_ca(segments, ephem.jupiter_heliocentric_state, R_JUPITER, jd_jga_ca)
    soi_fb = _measure_flyby_ca(segments, ephem.saturn_heliocentric_state, R_SATURN, jd_soi_ca)

    total_dv = sum(m.dv_mag_ms for m in maneuvers)
    summary: dict[str, Any] = {
        "mission_id": "CASSINI",
        "name_cn": "卡西尼-惠更斯号",
        "name_en": "Cassini-Huygens",
        "cospar_id": "1997-061A",
        "launch_utc": "1997-10-15T08:43:00Z",
        "end_utc": jd_tdb_to_utc_iso(jd_h),
        "converged": bool(abs(post_period_d - target_period_d) < 2.0 and mass > sc.dry_mass_kg),
        "c3_km2_s2": round(c3, 2),
        "initial_mass_kg": sc.mass_kg,
        "dry_mass_kg": sc.dry_mass_kg,
        "final_mass_kg": round(mass, 2),
        "propellant_used_kg": round(sc.mass_kg - mass, 2),
        "propellant_margin_kg": round(mass - sc.dry_mass_kg, 2),
        "total_dv_ms": round(total_dv, 2),
        "dsm_dv_ms": round(rec_dsm.dv_mag_ms, 2),
        "soi_dv_ms": round(rec_soi.dv_mag_ms, 2),
        "soi_period_days": round(post_period_d, 2),
        "soi_inclination_deg": round(inc_deg, 2),
        "total_tof_days": round(jd_h - jd0, 2),
        "flybys": {
            "venus_1": v1_fb,
            "venus_2": v2_fb,
            "earth_ega": ega_fb,
            "jupiter_jga": jga_fb,
            "saturn_soi": soi_fb,
        },
        "maneuvers": [maneuver_to_dict(m) for m in maneuvers],
    }

    return OuterPlanetMissionResult(
        mission_id="CASSINI",
        name_cn="卡西尼-惠更斯号",
        name_en="Cassini-Huygens",
        launch_utc="1997-10-15T08:43:00Z",
        end_utc=jd_tdb_to_utc_iso(jd_h),
        converged=summary["converged"],
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
    )
