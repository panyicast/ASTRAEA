"""Full-lifecycle 7D variable-mass N-body HPOP reconstruction for Pioneer 10 & Pioneer 11.

Reconstructs both Pioneer outer-planet missions from Earth hyperbolic departure (1972/1973)
through Jupiter and Saturn gravity-assist flybys and continuous interstellar cruise through
December 2026 in full 8-planet DE440s N-body HPOP (DOP853, rtol=1e-11), using 7D
variable-mass finite-burn TCMs (2×4.5 N paired hydrazine thrusters from 6-thruster system,
Isp = 220 s) with 2-stage asymptote-lock + B-plane differential-correction targeting.

Authoritative References:
  - Fimmel, R. O., Swindell, W., & Burgess, E. (1974), "Pioneer Odyssey: Encounter with a Giant",
    NASA SP-349
  - Fimmel, R. O., Van Allen, J., & Burgess, E. (1980), "Pioneer: First to Jupiter, Saturn,
    and Beyond", NASA SP-446
  - Anderson, J. D. et al. (2002), "Study of the anomalous acceleration of Pioneer 10 and 11",
    Physical Review D 65, 082004, DOI: 10.1103/PhysRevD.65.082004
  - Turyshev, S. G. & Toth, V. T. (2010), "The Pioneer Anomaly", Living Reviews in Relativity 13, 4
  - NASA/JPL Horizons Pioneer 10 (-23, PN10A-G) & Pioneer 11 (-24, PN11A-G) Ephemerides
"""

from __future__ import annotations

from typing import Any

import numpy as np
from scipy.optimize import least_squares

from .constants import (
    AU_KM,
    GM_EARTH,
    R_JUPITER,
    R_SATURN,
    SECONDS_PER_DAY,
)
from .ephemeris import DE440Ephemeris
from .forces import SpacecraftConfig
from .gravity import SphericalHarmonicsGravity
from .propagator import HPOPPropagator, ManeuverRecord, PropagationSegment, maneuver_to_dict
from .time_frames import jd_tdb_to_utc_iso, utc_to_jd_tdb
from .voyager_missions import (
    OuterPlanetMissionResult,
    _execute_heliocentric_finite_tcm,
    _make_voyager_propagators,
    _measure_flyby_ca,
    _propagate_cruise_and_flyby,
    _propagate_with_finite_burn_to_target,
    _solve_finite_tcm_leg,
)


def _solve_deep_flyby_tcm(
    prop_s: HPOPPropagator,
    jd_tcm: float,
    r_tcm: np.ndarray,
    v_tcm_before: np.ndarray,
    jd_pre: float,
    r_pre_helio: np.ndarray,
    jd_ca: float,
    r_ca_helio: np.ndarray,
    mass_kg: float,
    sc: SpacecraftConfig,
) -> np.ndarray:
    """Two-stage asymptote-lock + exact B-plane CA finite-burn shooter for deep (<3 R_p) flybys.

    Stage 1 locks onto the incoming asymptote 15 days before CA (linear heliocentric cruise),
    preventing RK45 divergence inside Jupiter/Saturn's deep gravity well.
    Stage 2 polishes the exact 7D finite-burn trajectory onto (jd_ca, r_ca_helio) in DOP853.
    """
    tof_pre_s = (jd_pre - jd_tcm) * SECONDS_PER_DAY
    scale_pre = max(1e4, float(np.linalg.norm(r_pre_helio)) * 1e-4)

    def res_pre(dv: np.ndarray) -> np.ndarray:
        seg = prop_s.propagate(
            jd_tcm, r_tcm, v_tcm_before + dv, tof_pre_s,
            mass_kg=mass_kg, phase="shoot_pre",
            rtol=1e-8, atol=1e-8, method="RK45", save_dense=False,
        )
        return (seg.final_r - r_pre_helio) / scale_pre

    sol_pre = least_squares(res_pre, np.zeros(3, dtype=float), xtol=1e-10, ftol=1e-10, diff_step=1e-5, max_nfev=30)

    def res_ca(dv: np.ndarray) -> np.ndarray:
        rf = _propagate_with_finite_burn_to_target(
            prop_s, jd_tcm, r_tcm, v_tcm_before, mass_kg, dv, jd_ca, sc,
            rtol=1e-10, method="DOP853",
        )
        return (rf - r_ca_helio) / 100.0

    sol_ca = least_squares(res_ca, sol_pre.x, xtol=1e-11, ftol=1e-11, diff_step=1e-6, max_nfev=35)
    err_km = float(np.linalg.norm(sol_ca.fun)) * 100.0
    print(f"    [Deep Flyby TCM solved] |dv|={float(np.linalg.norm(sol_ca.x))*1000:.2f} m/s, CA_err={err_km:.2f} km", flush=True)
    return sol_ca.x


def _make_pioneer_sc_config() -> SpacecraftConfig:
    """Official Pioneer 10/11 spacecraft parameters (NASA SP-349/446 & Anderson et al. 2002)."""
    return SpacecraftConfig(
        mass_kg=259.0,           # Wet launch mass incl. 36 kg hydrazine (Anderson et al. 2002)
        dry_mass_kg=223.0,       # Dry spacecraft mass (kg); ~324 m/s total dV capacity
        area_m2=6.0,             # 2.74 m parabolic HGA dish (~5.90 m^2), engineering estimate
        cr=1.3,                  # Surface reflectivity (engineering estimate)
        cd=2.2,                  # Drag coefficient (engineering estimate)
        isp_s=220.0,             # Monopropellant hydrazine Isp (s)
        main_thrust_n=9.0,       # 2 x 4.5 N paired hydrazine dV cluster (of 6 thrusters)
        tcm_thrust_n=9.0,
        tcm_isp_s=220.0,
        engine_name="2×4.5N Hydrazine Monopropellant (6-Thruster ACS/TCM)",
    )


def run_pioneer_10_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> OuterPlanetMissionResult:
    """Reconstruct Pioneer 10 full lifecycle (1972-03-03 → 2026-12-19) in 7D variable-mass N-body HPOP."""
    sc = _make_pioneer_sc_config()
    prop_e, prop_s = _make_voyager_propagators(ephem, earth_grav, moon_grav, sc)

    # Initial geocentric departure state from JPL Horizons (-23, 1972-03-03 02:10 TDB)
    jd0 = 2441379.590277778
    r0_e = np.array([-8593.649061932934, -304.173647594733, -966.4221362633898], dtype=float)
    v0_e = np.array([-6.604469586031458, -9.56360407064777, -6.419520367829623], dtype=float)
    c3 = float(np.dot(v0_e, v0_e) - 2.0 * GM_EARTH / np.linalg.norm(r0_e))

    jd_jup_pre = 2442006.5
    r_jup_pre = np.array([554217814.5412084, -453429667.8558565, -208785214.674385], dtype=float)
    jd_jup_ca = 2442020.583333333  # 1973-12-04 02:00 TDB (Horizons hourly CA)
    r_rel_jup_ca = np.array([-114316.3230604461, -146178.4264810362, -92202.22341317334], dtype=float)
    jd_end = 2461393.5  # 2026-12-19 00:00 TDB
    r_end = np.array([3609355536.345966, 18803325196.18842, 9362078837.162518], dtype=float)

    ephem.preload_helio_window(jd0 - 10.0, jd_end + 10.0, dt_days=0.5)
    r_jup_ca = ephem.jupiter_heliocentric_state(jd_jup_ca)[0] + r_rel_jup_ca

    segments: list[tuple[PropagationSegment, str]] = []
    maneuvers: list[ManeuverRecord] = []
    mass = sc.mass_kg

    # 1. Earth Departure (2 days in geocentric HPOP)
    seg_ed = prop_e.propagate(
        jd0, r0_e, v0_e, 2.0 * SECONDS_PER_DAY,
        mass_kg=mass, phase="earth_departure",
        rtol=1e-11, atol=1e-11, dense_step_s=1800.0,
    )
    segments.append((seg_ed, "earth"))

    re_h, ve_h = ephem.earth_heliocentric_state(seg_ed.final_jd)
    cur_jd = seg_ed.final_jd
    cur_r = seg_ed.final_r + re_h
    cur_v = seg_ed.final_v + ve_h

    # 2. TCM-1 (day 4, historical 1972-03-07): 2-stage asymptote-lock + exact Jupiter CA
    jd_tcm1 = jd0 + 4.0
    seg_c0 = prop_s.propagate(
        cur_jd, cur_r, cur_v, (jd_tcm1 - cur_jd) * SECONDS_PER_DAY,
        mass_kg=mass, phase="cruise_to_jupiter",
        rtol=1e-11, atol=1e-11, dense_step_s=6.0 * 3600.0,
    )
    segments.append((seg_c0, "sun"))
    dv1 = _solve_deep_flyby_tcm(
        prop_s, seg_c0.final_jd, seg_c0.final_r, seg_c0.final_v,
        jd_jup_pre, r_jup_pre, jd_jup_ca, r_jup_ca, mass, sc,
    )
    seg_b1, rec1 = _execute_heliocentric_finite_tcm(
        prop_s, "TCM-1 (Jupiter Targeting)", "finite_burn_tcm_jupiter",
        seg_c0.final_jd, seg_c0.final_r, seg_c0.final_v, mass, dv1, sc,
    )
    segments.append((seg_b1, "sun"))
    maneuvers.append(rec1)
    mass = seg_b1.final_mass

    # 3. Asteroid Belt + Cruise + Jupiter Flyby (1973-12-04) → Post-Jupiter Trim TCM-2 (+30d)
    jd_tcm2 = jd_jup_ca + 30.0
    jup_segs = _propagate_cruise_and_flyby(
        prop_s, seg_b1.final_jd, seg_b1.final_r, seg_b1.final_v, mass,
        jd_jup_ca, jd_tcm2, "cruise_to_jupiter", "jupiter_flyby",
        flyby_half_window_days=10.0, cruise_step_days=2.5, flyby_step_hours=2.0,
    )
    segments.extend(jup_segs)
    last_s = jup_segs[-1][0]

    # 4. TCM-2: finite-burn targeted to 2026 Interstellar Endpoint
    dv2 = _solve_finite_tcm_leg(
        prop_s, last_s.final_jd, last_s.final_r, last_s.final_v,
        jd_end, r_end, mass, sc, use_lambert_seed=False,
    )
    seg_b2, rec2 = _execute_heliocentric_finite_tcm(
        prop_s, "TCM-2 (Post-Jupiter Interstellar Trim)", "finite_burn_tcm_interstellar",
        last_s.final_jd, last_s.final_r, last_s.final_v, mass, dv2, sc,
    )
    segments.append((seg_b2, "sun"))
    maneuvers.append(rec2)
    mass = seg_b2.final_mass

    # 5. Deep-Space Heliosphere Cruise (1974 → 2003-01-23 Last DSN Signal) → Interstellar Escape (→ 2026-12-19)
    jd_last_signal = utc_to_jd_tdb("2003-01-23T00:00:00Z")
    seg_helio = prop_s.propagate(
        seg_b2.final_jd, seg_b2.final_r, seg_b2.final_v,
        (jd_last_signal - seg_b2.final_jd) * SECONDS_PER_DAY,
        mass_kg=mass, phase="heliosphere_cruise",
        rtol=1e-11, atol=1e-11, dense_step_s=15.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_helio, "sun"))

    seg_inter = prop_s.propagate(
        seg_helio.final_jd, seg_helio.final_r, seg_helio.final_v,
        (jd_end - seg_helio.final_jd) * SECONDS_PER_DAY,
        mass_kg=mass, phase="interstellar_space",
        rtol=1e-11, atol=1e-11, dense_step_s=15.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_inter, "sun"))

    jup_ca = _measure_flyby_ca(segments, ephem.jupiter_heliocentric_state, R_JUPITER, jd_jup_ca)
    final_r_au = float(np.linalg.norm(seg_inter.final_r) / AU_KM)
    final_v_kms = float(np.linalg.norm(seg_inter.final_v))
    end_err_km = float(np.linalg.norm(seg_inter.final_r - r_end))
    total_dv = sum(m.dv_mag_ms for m in maneuvers)

    summary = {
        "mission_id": "PIONEER_10",
        "cospar_id": "1972-012A",
        "naif_id": -23,
        "name_cn": "先驱者 10 号",
        "name_en": "Pioneer 10",
        "launch_utc": "1972-03-03T01:49:04Z",
        "sim_start_utc": jd_tdb_to_utc_iso(jd0),
        "end_utc": jd_tdb_to_utc_iso(jd_end),
        "c3_km2_s2": round(c3, 2),
        "initial_mass_kg": sc.mass_kg,
        "dry_mass_kg": sc.dry_mass_kg,
        "final_mass_kg": round(mass, 3),
        "propellant_used_kg": round(sc.mass_kg - mass, 3),
        "propellant_margin_kg": round(mass - sc.dry_mass_kg, 3),
        "total_dv_ms": round(total_dv, 2),
        "final_dist_au": round(final_r_au, 3),
        "final_speed_kms": round(final_v_kms, 3),
        "endpoint_err_km": round(end_err_km, 1),
        "flybys": {
            "jupiter": jup_ca,
        },
        "maneuvers": [maneuver_to_dict(m) for m in maneuvers],
    }

    return OuterPlanetMissionResult(
        mission_id="PIONEER_10",
        name_cn="先驱者 10 号",
        name_en="Pioneer 10",
        launch_utc="1972-03-03T01:49:04Z",
        end_utc=jd_tdb_to_utc_iso(jd_end),
        converged=bool(len(segments) > 0 and mass >= sc.dry_mass_kg - 0.5 and bool(np.isfinite(end_err_km)) and end_err_km < 1e6),
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
    )


def run_pioneer_11_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> OuterPlanetMissionResult:
    """Reconstruct Pioneer 11 full lifecycle (1973-04-06 → 2026-12-16) in 7D variable-mass N-body HPOP."""
    sc = _make_pioneer_sc_config()
    prop_e, prop_s = _make_voyager_propagators(ephem, earth_grav, moon_grav, sc)

    # Initial geocentric departure state from JPL Horizons (-24, 1973-04-06 02:30 TDB)
    jd0 = 2441778.604166667
    r0_e = np.array([-6460.079992338718, -3899.536280769852, -1016.065186583337], dtype=float)
    v0_e = np.array([0.9845887084195558, -11.47263181698691, -7.731819355755796], dtype=float)
    c3 = float(np.dot(v0_e, v0_e) - 2.0 * GM_EARTH / np.linalg.norm(r0_e))

    jd_jup_pre = 2442369.5
    r_jup_pre = np.array([722519577.1136671, -103009796.6059049, -63028402.77528534], dtype=float)
    jd_jup_ca = 2442384.708333333  # 1974-12-03 05:00 TDB (Horizons hourly CA)
    r_rel_jup_ca = np.array([98560.67272034884, 12309.92147572765, -71687.75367717411], dtype=float)

    jd_sat_pre = 2444103.5
    r_sat_pre = np.array([-1354058839.796886, 270243385.0020387, 173302669.8348674], dtype=float)
    jd_sat_ca = 2444118.208333333  # 1979-09-01 17:00 TDB (Horizons hourly CA)
    r_rel_sat_ca = np.array([-83739.61403197999, 34011.68409054481, -3382.9041480041], dtype=float)

    jd_end = 2461390.5  # 2026-12-16 00:00 TDB
    r_end = np.array([4377865316.547706, -16950339996.10842, -2728625034.611922], dtype=float)

    ephem.preload_helio_window(jd0 - 10.0, jd_end + 10.0, dt_days=0.5)
    r_jup_ca = ephem.jupiter_heliocentric_state(jd_jup_ca)[0] + r_rel_jup_ca
    r_sat_ca = ephem.saturn_heliocentric_state(jd_sat_ca)[0] + r_rel_sat_ca

    segments: list[tuple[PropagationSegment, str]] = []
    maneuvers: list[ManeuverRecord] = []
    mass = sc.mass_kg

    # 1. Earth Departure (2 days in geocentric HPOP)
    seg_ed = prop_e.propagate(
        jd0, r0_e, v0_e, 2.0 * SECONDS_PER_DAY,
        mass_kg=mass, phase="earth_departure",
        rtol=1e-11, atol=1e-11, dense_step_s=1800.0,
    )
    segments.append((seg_ed, "earth"))

    re_h, ve_h = ephem.earth_heliocentric_state(seg_ed.final_jd)
    cur_jd = seg_ed.final_jd
    cur_r = seg_ed.final_r + re_h
    cur_v = seg_ed.final_v + ve_h

    # 2. TCM-1 (day 5, historical 1973-04-11): target 1974-04-26 Saturn-retargeting epoch
    jd_tcm1 = jd0 + 5.0
    jd_retarget = 2442163.5  # Historical 1974-04-26 Jupiter-to-Saturn retargeting burn
    r_retarget = np.array([532341088.8346172, -200836200.0989846, -108582054.2250639], dtype=float)
    seg_c0 = prop_s.propagate(
        cur_jd, cur_r, cur_v, (jd_tcm1 - cur_jd) * SECONDS_PER_DAY,
        mass_kg=mass, phase="cruise_to_jupiter",
        rtol=1e-11, atol=1e-11, dense_step_s=6.0 * 3600.0,
    )
    segments.append((seg_c0, "sun"))
    dv1 = _solve_finite_tcm_leg(
        prop_s, seg_c0.final_jd, seg_c0.final_r, seg_c0.final_v,
        jd_retarget, r_retarget, mass, sc, use_lambert_seed=False,
    )
    seg_b1, rec1 = _execute_heliocentric_finite_tcm(
        prop_s, "TCM-1 (Post-Launch Cruise Trim)", "finite_burn_tcm_jupiter",
        seg_c0.final_jd, seg_c0.final_r, seg_c0.final_v, mass, dv1, sc,
    )
    segments.append((seg_b1, "sun"))
    maneuvers.append(rec1)
    mass = seg_b1.final_mass

    # 2b. Coast to 1974-04-26 + Historical Saturn-Retargeting Burn (TCM-2) → exact Jupiter polar CA
    seg_c1 = prop_s.propagate(
        seg_b1.final_jd, seg_b1.final_r, seg_b1.final_v,
        (jd_retarget - seg_b1.final_jd) * SECONDS_PER_DAY,
        mass_kg=mass, phase="cruise_to_jupiter",
        rtol=1e-11, atol=1e-11, dense_step_s=2.5 * SECONDS_PER_DAY,
    )
    segments.append((seg_c1, "sun"))
    dv1b = _solve_deep_flyby_tcm(
        prop_s, seg_c1.final_jd, seg_c1.final_r, seg_c1.final_v,
        jd_jup_pre, r_jup_pre, jd_jup_ca, r_jup_ca, mass, sc,
    )
    seg_b1b, rec1b = _execute_heliocentric_finite_tcm(
        prop_s, "TCM-2 (1974-04-26 Jupiter Polar Retargeting)", "finite_burn_tcm_jupiter",
        seg_c1.final_jd, seg_c1.final_r, seg_c1.final_v, mass, dv1b, sc,
    )
    segments.append((seg_b1b, "sun"))
    maneuvers.append(rec1b)
    mass = seg_b1b.final_mass

    # 3. Cruise + Jupiter Polar Flyby (1974-12-03, 1.60 R_J) → Post-Jupiter Saturn Targeting TCM-3 (+45d)
    jd_tcm2 = jd_jup_ca + 45.0
    jup_segs = _propagate_cruise_and_flyby(
        prop_s, seg_b1b.final_jd, seg_b1b.final_r, seg_b1b.final_v, mass,
        jd_jup_ca, jd_tcm2, "cruise_to_jupiter", "jupiter_flyby",
        flyby_half_window_days=10.0, cruise_step_days=2.5, flyby_step_hours=2.0,
    )
    segments.extend(jup_segs)
    last_s = jup_segs[-1][0]

    # 4. TCM-3: 2-stage asymptote-lock + exact Saturn CA (across solar system)
    dv2 = _solve_deep_flyby_tcm(
        prop_s, last_s.final_jd, last_s.final_r, last_s.final_v,
        jd_sat_pre, r_sat_pre, jd_sat_ca, r_sat_ca, mass, sc,
    )
    seg_b2, rec2 = _execute_heliocentric_finite_tcm(
        prop_s, "TCM-3 (Post-Jupiter Saturn Targeting)", "finite_burn_tcm_saturn",
        last_s.final_jd, last_s.final_r, last_s.final_v, mass, dv2, sc,
    )
    segments.append((seg_b2, "sun"))
    maneuvers.append(rec2)
    mass = seg_b2.final_mass

    # 5. Trans-Solar Cruise + Saturn Ring-Plane Flyby (1979-09-01, 1.34 R_S) → Post-Saturn Trim TCM-4 (+30d)
    jd_tcm3 = jd_sat_ca + 30.0
    sat_segs = _propagate_cruise_and_flyby(
        prop_s, seg_b2.final_jd, seg_b2.final_r, seg_b2.final_v, mass,
        jd_sat_ca, jd_tcm3, "cruise_to_saturn", "saturn_flyby",
        flyby_half_window_days=10.0, cruise_step_days=3.0, flyby_step_hours=2.0,
    )
    segments.extend(sat_segs)
    last_s = sat_segs[-1][0]

    # 6. TCM-4: finite-burn targeted to 2026 Interstellar Endpoint
    dv3 = _solve_finite_tcm_leg(
        prop_s, last_s.final_jd, last_s.final_r, last_s.final_v,
        jd_end, r_end, mass, sc, use_lambert_seed=False,
    )
    seg_b3, rec3 = _execute_heliocentric_finite_tcm(
        prop_s, "TCM-4 (Post-Saturn Interstellar Trim)", "finite_burn_tcm_interstellar",
        last_s.final_jd, last_s.final_r, last_s.final_v, mass, dv3, sc,
    )
    segments.append((seg_b3, "sun"))
    maneuvers.append(rec3)
    mass = seg_b3.final_mass

    # 7. Deep-Space Heliosphere Cruise (1979 → 1995-11-24 Last Telemetry) → Interstellar Escape (→ 2026-12-16)
    jd_last_signal = utc_to_jd_tdb("1995-11-24T00:00:00Z")
    seg_helio = prop_s.propagate(
        seg_b3.final_jd, seg_b3.final_r, seg_b3.final_v,
        (jd_last_signal - seg_b3.final_jd) * SECONDS_PER_DAY,
        mass_kg=mass, phase="heliosphere_cruise",
        rtol=1e-11, atol=1e-11, dense_step_s=15.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_helio, "sun"))

    seg_inter = prop_s.propagate(
        seg_helio.final_jd, seg_helio.final_r, seg_helio.final_v,
        (jd_end - seg_helio.final_jd) * SECONDS_PER_DAY,
        mass_kg=mass, phase="interstellar_space",
        rtol=1e-11, atol=1e-11, dense_step_s=15.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_inter, "sun"))

    jup_ca = _measure_flyby_ca(segments, ephem.jupiter_heliocentric_state, R_JUPITER, jd_jup_ca)
    sat_ca = _measure_flyby_ca(segments, ephem.saturn_heliocentric_state, R_SATURN, jd_sat_ca)
    final_r_au = float(np.linalg.norm(seg_inter.final_r) / AU_KM)
    final_v_kms = float(np.linalg.norm(seg_inter.final_v))
    end_err_km = float(np.linalg.norm(seg_inter.final_r - r_end))
    total_dv = sum(m.dv_mag_ms for m in maneuvers)

    summary = {
        "mission_id": "PIONEER_11",
        "cospar_id": "1973-019A",
        "naif_id": -24,
        "name_cn": "先驱者 11 号",
        "name_en": "Pioneer 11",
        "launch_utc": "1973-04-06T02:11:00Z",
        "sim_start_utc": jd_tdb_to_utc_iso(jd0),
        "end_utc": jd_tdb_to_utc_iso(jd_end),
        "c3_km2_s2": round(c3, 2),
        "initial_mass_kg": sc.mass_kg,
        "dry_mass_kg": sc.dry_mass_kg,
        "final_mass_kg": round(mass, 3),
        "propellant_used_kg": round(sc.mass_kg - mass, 3),
        "propellant_margin_kg": round(mass - sc.dry_mass_kg, 3),
        "total_dv_ms": round(total_dv, 2),
        "final_dist_au": round(final_r_au, 3),
        "final_speed_kms": round(final_v_kms, 3),
        "endpoint_err_km": round(end_err_km, 1),
        "flybys": {
            "jupiter": jup_ca,
            "saturn": sat_ca,
        },
        "maneuvers": [maneuver_to_dict(m) for m in maneuvers],
    }

    return OuterPlanetMissionResult(
        mission_id="PIONEER_11",
        name_cn="先驱者 11 号",
        name_en="Pioneer 11",
        launch_utc="1973-04-06T02:11:00Z",
        end_utc=jd_tdb_to_utc_iso(jd_end),
        converged=bool(len(segments) > 0 and mass >= sc.dry_mass_kg - 0.5 and bool(np.isfinite(end_err_km)) and end_err_km < 1e6),
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
    )


PIONEER_MISSION_RUNNERS: dict[str, Any] = {
    "PIONEER_10": run_pioneer_10_mission,
    "PIONEER_11": run_pioneer_11_mission,
}
