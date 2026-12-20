"""Full-lifecycle 7D variable-mass N-body HPOP reconstruction for NASA Juno.

Reconstructs NASA/JPL Juno (New Frontiers 2, COSPAR 2011-040A) from Earth
hyperbolic departure (2011-08-05) through its 2-year inner-solar-system loop,
dual aphelion Deep Space Maneuvers (DSM-1 & DSM-2, Aug-Sep 2012, LEROS 1b
645 N bipropellant main engine), geocentric 8x8 Earth Gravity Assist (EGA,
2013-10-09, ~559 km altitude), 2.7-year outer cruise to Jupiter, 35-minute
finite-burn Jupiter Orbit Insertion (JOI, 2016-07-05), and 3 full 53.5-day
polar capture orbits (PJ1-PJ3 through Dec 2016) in full 8-planet DE440s N-body
HPOP (DOP853).

Authoritative References:
  - Bolton, S. J. & Juno Science Team (2010), "The Juno Mission",
    Proc. IAU Symp. 269, DOI: 10.1017/S1743921310007313
  - AIAA 2014-4149, "Maneuver Design for the Juno Mission: Inner Cruise",
    DOI: 10.2514/6.2014-4149
  - JPL DESCANSO Article 16 (Rev A, 2017), "Juno Telecommunications"
  - JPL Juno Launch Press Kit (2011-08-03) & JOI Press Kit (2016-06-02)
  - NASA/JPL Horizons System: Juno (-61) Reconstructed juno_rec_orbit.bsp
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np
from scipy.optimize import brentq, least_squares

from .constants import G0_KM_S2, GM_EARTH, GM_JUPITER, R_EARTH, R_JUPITER, SECONDS_PER_DAY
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
    _propagate_with_finite_burn_to_target,
)


def _make_juno_sc_config() -> SpacecraftConfig:
    """Official Juno spacecraft parameters (JPL Press Kits & AIAA 2014-4149)."""
    return SpacecraftConfig(
        mass_kg=3625.0,          # Launch wet mass (kg, JPL Juno Launch Press Kit)
        dry_mass_kg=1593.0,      # Dry mass (kg, 2,032 kg dual-mode propellant)
        area_m2=60.0,            # 3 solar wings (>60 m^2 total area, JPL Press Kit)
        cr=1.3,                  # Surface reflectivity (engineering estimate)
        cd=2.2,                  # Drag coefficient (engineering estimate)
        isp_s=318.6,             # LEROS 1b main engine Isp (s, AIAA 2014-4149)
        main_thrust_n=645.0,     # LEROS 1b nominal thrust (N, JPL JOI Press Kit)
        tcm_thrust_n=20.0,       # Hydrazine RCS/REM thrusters for small TCMs (est.)
        tcm_isp_s=225.0,         # Hydrazine monopropellant Isp (engineering estimate)
        engine_name="LEROS 1b 645 N Bipropellant Main Engine",
    )


def _execute_main_engine_burn(
    prop_s: HPOPPropagator,
    name: str,
    phase: str,
    jd_start: float,
    r_start: np.ndarray,
    v_start: np.ndarray,
    mass_start: float,
    dv_vec_kms: np.ndarray,
    sc: SpacecraftConfig,
) -> tuple[PropagationSegment, ManeuverRecord]:
    """Execute a real 7D finite burn using Juno's 645 N LEROS 1b main engine."""
    dv_mag = float(np.linalg.norm(dv_vec_kms))
    u_dir = dv_vec_kms / max(dv_mag, 1e-12)
    ve_kms = sc.isp_s * G0_KM_S2
    mdot = sc.main_thrust_n / (sc.isp_s * 9.80665)
    m_prop = mass_start * (1.0 - math.exp(-dv_mag / ve_kms))
    burn_s = max(5.0, m_prop / mdot)
    seg = prop_s.propagate_finite_burn(
        jd_start, r_start, v_start, mass_start,
        thrust_n=sc.main_thrust_n, isp_s=sc.isp_s, burn_sec=burn_s,
        attitude_law="INERTIAL_VEC", dir_vec=u_dir,
        phase=phase, rtol=1e-11, atol=1e-11,
        dense_step_s=max(30.0, burn_s / 12.0),
    )
    m_used = float(mass_start - seg.final_mass)
    dv_ideal_ms = sc.isp_s * 9.80665 * math.log(mass_start / seg.final_mass)
    rec = ManeuverRecord(
        name=name,
        jd_tdb=0.5 * (jd_start + seg.final_jd),
        epoch_utc=jd_tdb_to_utc_iso(0.5 * (jd_start + seg.final_jd)),
        frame="HELIOCENTRIC_ICRF",
        dv_vec_kms=dv_vec_kms.copy(),
        dv_mag_ms=dv_ideal_ms,
        mass_before_kg=mass_start,
        mass_after_kg=seg.final_mass,
        r_km=r_start.copy(),
        v_before_kms=v_start.copy(),
        v_after_kms=seg.final_v.copy(),
        engine_name=sc.engine_name,
        thrust_n=sc.main_thrust_n,
        isp_s=sc.isp_s,
        attitude_law="INERTIAL_VEC",
        ignition_utc=jd_tdb_to_utc_iso(jd_start),
        cutoff_utc=jd_tdb_to_utc_iso(seg.final_jd),
        burn_duration_s=burn_s,
        propellant_used_kg=m_used,
        gravity_loss_ms=0.0,
    )
    return seg, rec


def _solve_main_engine_leg(
    prop_s: HPOPPropagator,
    jd_burn: float,
    r0: np.ndarray,
    v0: np.ndarray,
    jd_target: float,
    r_target: np.ndarray,
    mass0: float,
    sc: SpacecraftConfig,
    dv_guess_kms: np.ndarray,
) -> np.ndarray:
    """Solve 3D heliocentric delta-V (km/s) with real 7D LEROS 1b finite burn to hit r_target."""
    ve_kms = sc.isp_s * G0_KM_S2
    mdot = sc.main_thrust_n / (sc.isp_s * 9.80665)

    def eval_end(dv_vec: np.ndarray, rtol: float = 1e-9) -> np.ndarray:
        dv_mag = float(np.linalg.norm(dv_vec))
        if dv_mag > 1e-9:
            u = dv_vec / dv_mag
            burn_s = max(1.0, mass0 * (1.0 - math.exp(-dv_mag / ve_kms)) / mdot)
            seg_b = prop_s.propagate_finite_burn(
                jd_burn, r0, v0, mass0,
                thrust_n=sc.main_thrust_n, isp_s=sc.isp_s, burn_sec=burn_s,
                attitude_law="INERTIAL_VEC", dir_vec=u,
                phase="shoot_me", rtol=rtol, atol=rtol,
                dense_step_s=max(60.0, burn_s / 4.0),
            )
            jc, rc, vc, mc = seg_b.final_jd, seg_b.final_r, seg_b.final_v, seg_b.final_mass
        else:
            jc, rc, vc, mc = jd_burn, r0, v0, mass0
        seg_c = prop_s.propagate(
            jc, rc, vc, (jd_target - jc) * SECONDS_PER_DAY,
            mass_kg=mc, phase="shoot_c", rtol=rtol, atol=rtol, save_dense=False,
        )
        return seg_c.final_r

    res = least_squares(
        lambda x: (eval_end(x, rtol=1e-9) - r_target) / 1000.0,
        x0=dv_guess_kms,
        bounds=(-1.2, 1.2),
        diff_step=1e-4,
        xtol=1e-9,
        ftol=1e-9,
        max_nfev=35,
    )
    return res.x


def _solve_two_stage_tcm(
    prop_s: HPOPPropagator,
    jd_tcm: float,
    r0: np.ndarray,
    v0: np.ndarray,
    mass0: float,
    jd_stage1: float,
    r_stage1: np.ndarray,
    jd_stage2: float,
    r_stage2: np.ndarray,
    sc: SpacecraftConfig,
    dv_bound_kms: float = 0.08,
) -> np.ndarray:
    """Two-stage deep-flyby TCM solver: first lock approach asymptote (stage 1),
    then polish deep-gravity-well target (stage 2) with 7D finite thrust."""
    tof1 = (jd_stage1 - jd_tcm) * SECONDS_PER_DAY
    sol1 = least_squares(
        lambda dv: (
            prop_s.propagate(
                jd_tcm, r0, v0 + dv, tof1, mass_kg=mass0,
                phase="s1", rtol=1e-9, atol=1e-9, method="RK45", save_dense=False,
            ).final_r - r_stage1
        ) / 1e4,
        x0=np.zeros(3),
        bounds=(-dv_bound_kms, dv_bound_kms),
        diff_step=1e-5,
        xtol=1e-9,
        ftol=1e-9,
        max_nfev=25,
    )
    sol2 = least_squares(
        lambda dv: (
            _propagate_with_finite_burn_to_target(
                prop_s, jd_tcm, r0, v0, mass0, dv, jd_stage2, sc,
                rtol=1e-10, method="DOP853",
            ) - r_stage2
        ) / 100.0,
        x0=sol1.x,
        bounds=(-dv_bound_kms, dv_bound_kms),
        diff_step=1e-6,
        xtol=1e-9,
        ftol=1e-9,
        max_nfev=20,
    )
    err_km = float(np.linalg.norm(sol2.fun)) * 100.0
    print(f"    [TCM solved] |dv|={float(np.linalg.norm(sol2.x))*1000:.2f} m/s, err={err_km:.2f} km", flush=True)
    return sol2.x


def _jup_period_days(r_rel: np.ndarray, v_rel: np.ndarray) -> float:
    r = float(np.linalg.norm(r_rel))
    v2 = float(np.dot(v_rel, v_rel))
    inv_a = 2.0 / r - v2 / GM_JUPITER
    if inv_a <= 0.0:
        return 1e9
    a = 1.0 / inv_a
    return float(2.0 * math.pi * math.sqrt(a**3 / GM_JUPITER) / SECONDS_PER_DAY)


def run_juno_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> OuterPlanetMissionResult:
    """Reconstruct Juno full lifecycle (2011-08-05 -> Dec 2016 PJ3) in 7D N-body HPOP."""
    sc = _make_juno_sc_config()
    prop_e, prop_s = _make_voyager_propagators(ephem, earth_grav, moon_grav, sc)

    # Verified JPL Horizons (-61) Earth departure state at 2011-08-05T18:00 TDB
    jd0 = 2455779.25000000
    r0_e = np.array([21330.73301447614, 12663.37008842782, 3226.199238689687], dtype=float)
    v0_e = np.array([4.525694425558768, 6.03730803205344, 2.45323442826385], dtype=float)
    c3 = float(np.dot(v0_e, v0_e) - 2.0 * GM_EARTH / np.linalg.norm(r0_e))

    # Verified JPL Horizons (-61) encounter anchors
    jd_dsm1 = 2456169.50000000         # 2012-08-30 00:00 TDB
    jd_dsm2 = 2456184.50000000         # 2012-09-14 00:00 TDB
    jd_ega_start = 2456575.00000000    # 2013-10-09 12:00 TDB (~287,000 km geocentric)
    r_ega_start_geo = np.array([-221317.8854004937, -165916.2968109222, -77053.85683312842], dtype=float)
    jd_ega_end = 2456575.666666667     # 2013-10-10 04:00 TDB (~334,000 km geocentric)
    r_ega_end_geo = np.array([89958.60543692326, 245077.1434094941, 208926.1775749928], dtype=float)
    re_ega_start, _ = ephem.earth_heliocentric_state(jd_ega_start)
    r_ega_start_helio = re_ega_start + r_ega_start_geo

    jd_pre_joi_15d = 2457559.50000000  # 2016-06-20 00:00 TDB (15d pre-JOI approach asymptote)
    r_pre_joi_15d = np.array([-812109681.9711353, 34049742.44163445, 36455978.90042905], dtype=float)
    jd_joi_ca = 2457574.62500000       # 2016-07-05 03:00 TDB (1.129 R_J perijove)
    r_joi_ca = np.array([-813173872.8604062, 30721215.88332615, 32929768.88517562], dtype=float)

    jd_sim_end = jd_joi_ca + 165.0     # Through 3 full 53.5-day polar orbits (~Dec 2016)
    ephem.preload_helio_window(jd0 - 10.0, jd_sim_end + 15.0, dt_days=0.25)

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

    # 2. Inner Cruise to Aphelion DSM-1 (2011-08-07 -> 2012-08-30)
    seg_c1 = prop_s.propagate(
        jd_h, r_h, v_h, (jd_dsm1 - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="inner_cruise",
        rtol=1e-11, atol=1e-11, dense_step_s=2.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_c1, "sun"))
    jd_h, r_h, v_h = seg_c1.final_jd, seg_c1.final_r, seg_c1.final_v

    # 3. Dual Aphelion Deep Space Maneuvers (DSM-1 & DSM-2) targeting EGA Hill-Sphere Entry
    print("  [JUNO] Solving DSM-1 + DSM-2 -> Earth Gravity Assist entry ...", flush=True)
    dv_total_est = _solve_main_engine_leg(
        prop_s, jd_h, r_h, v_h, jd_ega_start, r_ega_start_helio, mass, sc,
        dv_guess_kms=-0.73 * v_h / np.linalg.norm(v_h),
    )
    dv_dsm1 = 0.470 * dv_total_est
    seg_dsm1, rec_dsm1 = _execute_main_engine_burn(
        prop_s, "DSM-1 (Aphelion Deep Space Maneuver 1)", "dsm1_burn",
        jd_h, r_h, v_h, mass, dv_dsm1, sc,
    )
    segments.append((seg_dsm1, "sun"))
    maneuvers.append(rec_dsm1)
    jd_h, r_h, v_h, mass = seg_dsm1.final_jd, seg_dsm1.final_r, seg_dsm1.final_v, seg_dsm1.final_mass

    seg_between = prop_s.propagate(
        jd_h, r_h, v_h, (jd_dsm2 - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="inner_cruise",
        rtol=1e-11, atol=1e-11, dense_step_s=1.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_between, "sun"))
    jd_h, r_h, v_h = seg_between.final_jd, seg_between.final_r, seg_between.final_v

    dv_dsm2 = _solve_main_engine_leg(
        prop_s, jd_h, r_h, v_h, jd_ega_start, r_ega_start_helio, mass, sc,
        dv_guess_kms=0.530 * dv_total_est,
    )
    seg_dsm2, rec_dsm2 = _execute_main_engine_burn(
        prop_s, "DSM-2 (Aphelion Deep Space Maneuver 2)", "dsm2_burn",
        jd_h, r_h, v_h, mass, dv_dsm2, sc,
    )
    segments.append((seg_dsm2, "sun"))
    maneuvers.append(rec_dsm2)
    jd_h, r_h, v_h, mass = seg_dsm2.final_jd, seg_dsm2.final_r, seg_dsm2.final_v, seg_dsm2.final_mass
    print(f"    DSM-1 = {rec_dsm1.dv_mag_ms:.2f} m/s ({rec_dsm1.burn_duration_s:.1f}s), "
          f"DSM-2 = {rec_dsm2.dv_mag_ms:.2f} m/s ({rec_dsm2.burn_duration_s:.1f}s)", flush=True)

    # 4. Cruise to Earth Hill-Sphere Entry (2013-10-09T12:00 TDB)
    seg_to_ega = prop_s.propagate(
        jd_h, r_h, v_h, (jd_ega_start - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="cruise_to_ega",
        rtol=1e-11, atol=1e-11, dense_step_s=2.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_to_ega, "sun"))
    jd_e = seg_to_ega.final_jd
    re_in, ve_in = ephem.earth_heliocentric_state(jd_e)
    r_geo = seg_to_ega.final_r - re_in
    v_geo = seg_to_ega.final_v - ve_in

    # 5. Geocentric 8x8 Pre-EGA B-Plane Trim + Deep 559 km Earth Gravity Assist (16h window)
    print("  [JUNO] Solving Geocentric 8x8 EGA B-plane trim (559 km flyby) ...", flush=True)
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
    dv_ega_vec = sol_ega.x
    seg_ega_tcm, rec_ega_tcm = _execute_heliocentric_finite_tcm(
        prop_e, "Pre-EGA B-Plane TCM (TCM-9)", "tcm_pre_ega",
        jd_e, r_geo, v_geo, mass, dv_ega_vec, sc,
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
    print(f"    EGA Perigee: {ega_ca_utc}, alt={ega_alt_km:.2f} km (r={ega_r_min:.2f} km), v={ega_v_rel:.3f} km/s, "
          f"TCM-9={rec_ega_tcm.dv_mag_ms:.2f} m/s", flush=True)

    # Convert back to heliocentric ICRF after Earth Gravity Assist
    jd_h = seg_ega.final_jd
    re_out, ve_out = ephem.earth_heliocentric_state(jd_h)
    r_h = seg_ega.final_r + re_out
    v_h = seg_ega.final_v + ve_out

    # Coast 35 days post-EGA to Post-EGA TCM (2013-11-15)
    jd_post_ega = utc_to_jd_tdb("2013-11-15T00:00:00Z")
    seg_pe = prop_s.propagate(
        jd_h, r_h, v_h, (jd_post_ega - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="cruise_to_jupiter",
        rtol=1e-11, atol=1e-11, dense_step_s=1.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_pe, "sun"))
    jd_h, r_h, v_h = seg_pe.final_jd, seg_pe.final_r, seg_pe.final_v

    # 6. Post-EGA TCM -> Two-stage lock Jupiter approach (15d pre-JOI) then JOI Perijove (1.13 R_J)
    print("  [JUNO] Solving Post-EGA TCM -> Jupiter JOI Perijove (two-stage) ...", flush=True)
    dv_tcm_ega = _solve_two_stage_tcm(
        prop_s, jd_h, r_h, v_h, mass,
        jd_stage1=jd_pre_joi_15d, r_stage1=r_pre_joi_15d,
        jd_stage2=jd_joi_ca, r_stage2=r_joi_ca,
        sc=sc, dv_bound_kms=0.15,
    )
    seg_tcm_ega, rec_tcm_ega = _execute_heliocentric_finite_tcm(
        prop_s, "Post-EGA TCM (Jupiter Targeting)", "tcm_post_ega",
        jd_h, r_h, v_h, mass, dv_tcm_ega, sc,
    )
    segments.append((seg_tcm_ega, "sun"))
    maneuvers.append(rec_tcm_ega)
    jd_h, r_h, v_h, mass = seg_tcm_ega.final_jd, seg_tcm_ega.final_r, seg_tcm_ega.final_v, seg_tcm_ega.final_mass

    # 7. Outer Cruise to Jupiter (2.6 yr) + Jupiter Approach down to Perijove (2016-07-05)
    jd_jup_app = jd_joi_ca - 15.0
    seg_oc = prop_s.propagate(
        jd_h, r_h, v_h, (jd_jup_app - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="cruise_to_jupiter",
        rtol=1e-11, atol=1e-11, dense_step_s=3.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_oc, "sun"))
    jd_h, r_h, v_h = seg_oc.final_jd, seg_oc.final_r, seg_oc.final_v

    seg_app_probe = prop_s.propagate(
        jd_h, r_h, v_h, (jd_joi_ca + 0.5 - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="jupiter_approach",
        rtol=1e-11, atol=1e-11, dense_step_s=600.0,
    )
    jup_rs = np.array([ephem.jupiter_heliocentric_state(float(j))[0] for j in seg_app_probe.jd_tdb])
    d_jup = np.linalg.norm(seg_app_probe.r_km - jup_rs, axis=1)
    idx_pj = int(np.argmin(d_jup))
    jd_pj = float(seg_app_probe.jd_tdb[idx_pj])
    jd_joi_start = jd_pj - 1020.0 / SECONDS_PER_DAY
    seg_app = prop_s.propagate(
        jd_h, r_h, v_h, (jd_joi_start - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="jupiter_approach",
        rtol=1e-11, atol=1e-11, dense_step_s=1800.0,
    )
    segments.append((seg_app, "sun"))
    jd_h, r_h, v_h = seg_app.final_jd, seg_app.final_r, seg_app.final_v

    # 8. Solve & Execute 7D Finite-Burn Jupiter Orbit Insertion (JOI) into 53.5-day polar orbit
    print("  [JUNO] Solving 7D Finite-Burn JOI -> 53.5-day polar capture orbit ...", flush=True)
    rj0, vj0 = ephem.jupiter_heliocentric_state(jd_pj)
    v_rel_pj = seg_app_probe.v_kms[idx_pj] - vj0
    u_retro = -v_rel_pj / np.linalg.norm(v_rel_pj)
    ve_kms = sc.isp_s * G0_KM_S2
    mdot = sc.main_thrust_n / (sc.isp_s * 9.80665)

    def eval_joi_period(dv_ms: float) -> float:
        dv_kms = dv_ms / 1000.0
        burn_s = mass * (1.0 - math.exp(-dv_kms / ve_kms)) / mdot
        sb = prop_s.propagate_finite_burn(
            jd_h, r_h, v_h, mass,
            thrust_n=sc.main_thrust_n, isp_s=sc.isp_s, burn_sec=burn_s,
            attitude_law="INERTIAL_VEC", dir_vec=u_retro,
            phase="joi_test", rtol=1e-10, atol=1e-10, dense_step_s=max(60.0, burn_s / 6.0),
        )
        rj_end, vj_end = ephem.jupiter_heliocentric_state(sb.final_jd)
        return _jup_period_days(sb.final_r - rj_end, sb.final_v - vj_end)

    target_period_d = 53.5
    dv_lo, dv_hi = 300.0, 1200.0
    for cand in np.linspace(300.0, 1200.0, 37):
        p = eval_joi_period(float(cand))
        if p < target_period_d:
            dv_hi = float(cand)
            break
        dv_lo = float(cand)
    dv_joi_ms = float(brentq(lambda x: eval_joi_period(x) - target_period_d, dv_lo, dv_hi, xtol=0.05))
    dv_joi_vec = (dv_joi_ms / 1000.0) * u_retro
    seg_joi, rec_joi = _execute_main_engine_burn(
        prop_s, "JOI (Jupiter Orbit Insertion)", "joi_burn",
        jd_h, r_h, v_h, mass, dv_joi_vec, sc,
    )
    segments.append((seg_joi, "sun"))
    maneuvers.append(rec_joi)
    jd_h, r_h, v_h, mass = seg_joi.final_jd, seg_joi.final_r, seg_joi.final_v, seg_joi.final_mass

    rj_post, vj_post = ephem.jupiter_heliocentric_state(jd_h)
    r_rel_post = r_h - rj_post
    v_rel_post = v_h - vj_post
    post_period_d = _jup_period_days(r_rel_post, v_rel_post)
    h_vec = np.cross(r_rel_post, v_rel_post)
    inc_deg = float(math.degrees(math.acos(np.clip(h_vec[2] / np.linalg.norm(h_vec), -1.0, 1.0))))
    print(f"    JOI = {rec_joi.dv_mag_ms:.2f} m/s ({rec_joi.burn_duration_s/60.0:.1f} min, "
          f"{rec_joi.propellant_used_kg:.1f} kg) -> T={post_period_d:.2f} d, inc={inc_deg:.2f} deg", flush=True)

    # 9. Propagate 3 full 53.5-day polar capture orbits around Jupiter (PJ1..PJ3, ~160.5 days)
    for orb_idx in range(1, 4):
        t_orb = post_period_d
        for dt_d, step_s in [(2.0, 1800.0), (t_orb - 4.0, 12.0 * 3600.0), (2.0, 1800.0)]:
            seg_o = prop_s.propagate(
                jd_h, r_h, v_h, dt_d * SECONDS_PER_DAY,
                mass_kg=mass, phase=f"jupiter_polar_orbit_{orb_idx}",
                rtol=1e-11, atol=1e-11, dense_step_s=step_s,
            )
            segments.append((seg_o, "sun"))
            jd_h, r_h, v_h = seg_o.final_jd, seg_o.final_r, seg_o.final_v

    ega_fb = {
        "ca_utc": ega_ca_utc,
        "r_min_km": round(ega_r_min, 2),
        "alt_min_km": round(ega_alt_km, 2),
        "r_min_radii": round(ega_r_min / R_EARTH, 3),
        "v_rel_kms": round(ega_v_rel, 3),
    }
    joi_fb = _measure_flyby_ca(segments, ephem.jupiter_heliocentric_state, R_JUPITER, jd_joi_ca)

    total_dv = sum(m.dv_mag_ms for m in maneuvers)
    summary: dict[str, Any] = {
        "mission_id": "JUNO",
        "name_cn": "朱诺号",
        "name_en": "Juno",
        "cospar_id": "2011-040A",
        "launch_utc": "2011-08-05T16:25:00Z",
        "end_utc": jd_tdb_to_utc_iso(jd_h),
        "converged": bool(abs(post_period_d - target_period_d) < 1.0 and mass > sc.dry_mass_kg),
        "c3_km2_s2": round(c3, 2),
        "initial_mass_kg": sc.mass_kg,
        "dry_mass_kg": sc.dry_mass_kg,
        "final_mass_kg": round(mass, 2),
        "propellant_used_kg": round(sc.mass_kg - mass, 2),
        "propellant_margin_kg": round(mass - sc.dry_mass_kg, 2),
        "total_dv_ms": round(total_dv, 2),
        "dsm_total_dv_ms": round(rec_dsm1.dv_mag_ms + rec_dsm2.dv_mag_ms, 2),
        "joi_dv_ms": round(rec_joi.dv_mag_ms, 2),
        "joi_period_days": round(post_period_d, 2),
        "joi_inclination_deg": round(inc_deg, 2),
        "total_tof_days": round(jd_h - jd0, 2),
        "flybys": {
            "earth_ega": ega_fb,
            "jupiter_joi": joi_fb,
        },
        "maneuvers": [maneuver_to_dict(m) for m in maneuvers],
    }

    return OuterPlanetMissionResult(
        mission_id="JUNO",
        name_cn="朱诺号",
        name_en="Juno",
        launch_utc="2011-08-05T16:25:00Z",
        end_utc=jd_tdb_to_utc_iso(jd_h),
        converged=summary["converged"],
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
    )
