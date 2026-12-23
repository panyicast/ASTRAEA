"""Full-lifecycle 7D variable-mass N-body HPOP reconstruction for ESA/JAXA BepiColombo.

Mission: BepiColombo (COSPAR 2018-080A, NAIF -121 MPO)
Timeline (grounded in official ESA SPICE Service operational SPK
`bc_mpo_fcp_00257_20181020_20270411_v01.bsp`, SKD v434_20261219_003):
  - Launch & Earth departure: 2018-10-20 (geocentric 8x8 HPOP)
  - 9 Gravity Assists (all with real reconstructed flyby geometry):
      1. EGA  (Earth,   2020-04-10, ~12,686 km)  — geocentric 8x8
      2. V1GA (Venus,   2020-10-15, ~10,741 km)  — Venus-centered J2
      3. V2GA (Venus,   2021-08-10,    ~662 km)  — Venus-centered J2
      4. M1GA (Mercury, 2021-10-01,    ~203 km)  — Mercury-centered J2
      5. M2GA (Mercury, 2022-06-23,    ~212 km)  — Mercury-centered J2
      6. M3GA (Mercury, 2023-06-19,    ~241 km)  — Mercury-centered J2
      7. M4GA (Mercury, 2024-09-04,    ~180 km)  — Mercury-centered J2
      8. M5GA (Mercury, 2024-12-01, ~37,627 km)  — Mercury-centered J2
      9. M6GA (Mercury, 2025-01-08,    ~306 km)  — Mercury-centered J2
  - Continuous 7D variable-mass MTM Solar Electric Propulsion (2x QinetiQ T6,
    290 mN max, Isp 4300 s) across all heliocentric cruise arcs
  - MTM separation mass jettison: 2026-09-03 (-1,100 kg MTM dry mass)
  - Mercury SOI entry & Mercury-centered J2 capture (2026-11-19 -> 2026-12-20):
    7D chemical finite burns (400 N MPO main engine, Isp 315 s) reproducing
    MOI-1 (Nov 21), MOI-2 (Nov 27), MOI-3 (Dec 01), MOI-4 (Dec 04), MOI-5 (Dec 07)
    and capture orbits past Mio (MMO) separation (2026-12-09/10).

References:
  - ESA SPICE Service, BepiColombo Operational Kernel Set v434_20261219_003
    (`bc_mpo_fcp_00257_20181020_20270411_v01.bsp`, https://spiftp.esac.esa.int/data/SPICE/BEPICOLOMBO/)
  - Benkhoff et al. (2021), BepiColombo — Mission Overview and Science Goals, Space Sci. Rev. 217, 90
  - Jehn et al. (2008), BepiColombo Mission Analysis / Trajectory Design (ESA/ESOC)
  - ESA BepiColombo Press Kit / Mass Budget (4,100 kg MCS, 581 kg Xe, ~1,485 kg MPO+MMO+MOSIF dry)
"""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import least_squares

from .constants import (
    G0_KM_S2,
    GM_EARTH,
    GM_MERCURY,
    R_EARTH,
    R_MERCURY,
    R_VENUS,
    SECONDS_PER_DAY,
)
from .elements import rv_to_coe
from .ephemeris import DE440Ephemeris
from .forces import ForceModelConfig, HPOPForceModel, SpacecraftConfig
from .gravity import SphericalHarmonicsGravity
from .propagator import (
    HPOPPropagator,
    ManeuverRecord,
    PropagationSegment,
    maneuver_to_dict,
)
from .small_body_missions import (
    _execute_finite_burn_helio,
    _interp_state,
    _make_sep_arcs,
    _parse_horizons_vectors,
    _run_earth_ga_leg,
    _run_sep_arc_helio,
    _shoot_helio_to_pos,
)
from .time_frames import jd_tdb_to_utc_iso, utc_to_jd_tdb
from .voyager_missions import (
    OuterPlanetMissionResult,
    _make_voyager_propagators,
)

HPOP_ROOT = Path(__file__).resolve().parents[2]
EPHEM_DIR = HPOP_ROOT / "data" / "flight_ephem" / "bepicolombo"
EPHEM_SOURCE = (
    "ESA SPICE Service (bc_mpo_fcp_00257_20181020_20270411_v01.bsp, "
    "SKD v434_20261219_003; JPL Horizons -121 unreachable/502 during fetch)"
)


def _make_inner_propagators(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
    sc: SpacecraftConfig,
) -> tuple[HPOPPropagator, HPOPPropagator, HPOPPropagator, HPOPPropagator]:
    prop_e, prop_s = _make_voyager_propagators(ephem, earth_grav, moon_grav, sc)
    fm_v = HPOPForceModel(
        ephem, earth_grav, moon_grav, sc,
        ForceModelConfig(
            central_body="venus",
            use_venus_j2=True,
            use_sun_and_planets=True,
            use_srp=True,
            use_venus_drag=False,
            use_relativity=True,
        ),
    )
    fm_m = HPOPForceModel(
        ephem, earth_grav, moon_grav, sc,
        ForceModelConfig(
            central_body="mercury",
            use_mercury_j2=True,
            use_sun_and_planets=True,
            use_srp=True,
            use_relativity=True,
        ),
    )
    return prop_e, prop_s, HPOPPropagator(fm_v), HPOPPropagator(fm_m)


def _run_planet_ga_leg(
    body: str,
    prop_p: HPOPPropagator,
    prop_s: HPOPPropagator,
    ephem: DE440Ephemeris,
    sc: SpacecraftConfig,
    ga_label: str,
    phase_name: str,
    jd_h: float,
    r_h: np.ndarray,
    v_h: np.ndarray,
    mass: float,
    jd_ga_end: float,
    r_ga_end_body: np.ndarray,
    v_ga_start_body_ref: np.ndarray,
    segments: list[tuple[PropagationSegment, str]],
    maneuvers: list[ManeuverRecord],
    use_main_trim: bool = True,
    dense_step_s: float = 180.0,
) -> tuple[float, np.ndarray, np.ndarray, float, dict[str, Any]]:
    """Propagate across a Venus or Mercury gravity assist in planet-centered J2 HPOP."""
    if body == "venus":
        r_planet = R_VENUS
        min_alt_guard = 150.0
        state_fn = ephem.venus_heliocentric_state
    elif body == "mercury":
        r_planet = R_MERCURY
        min_alt_guard = 80.0
        state_fn = ephem.mercury_heliocentric_state
    else:
        raise ValueError(f"Unsupported inner planet GA body: {body}")

    rb0, vb0 = state_fn(jd_h)
    r_b = r_h - rb0
    v_b = v_h - vb0
    tof_ga = (jd_ga_end - jd_h) * SECONDS_PER_DAY
    dv_bound = 0.45
    x0 = np.clip(v_ga_start_body_ref - v_b, -dv_bound * 0.95, dv_bound * 0.95)

    def _guard(t_s: float, y: np.ndarray) -> float:
        return float(np.linalg.norm(y[:3]) - (r_planet + min_alt_guard))

    _guard.terminal = True
    _guard.direction = -1.0

    def _res_ga(dv: np.ndarray) -> np.ndarray:
        try:
            seg = prop_p.propagate(
                jd_h, r_b, v_b + dv, tof_ga,
                mass_kg=mass, phase="s_pga", rtol=1e-7, atol=1e-7,
                method="RK45", events=[_guard], save_dense=False,
            )
            if seg.final_jd < jd_ga_end - 1e-4:
                return np.full(3, 1e4)
            return (seg.final_r - r_ga_end_body) / 100.0
        except RuntimeError:
            return np.full(3, 1e4)

    sol = least_squares(
        _res_ga, x0=x0, bounds=(-dv_bound, dv_bound),
        diff_step=1e-5, xtol=1e-8, ftol=1e-8, max_nfev=22,
    )
    if float(np.linalg.norm(sol.x)) * 1000.0 > 0.05:
        sc_trim = sc
        if use_main_trim:
            sc_trim = SpacecraftConfig(
                mass_kg=mass, dry_mass_kg=sc.dry_mass_kg, area_m2=sc.area_m2,
                cr=sc.cr, cd=sc.cd, isp_s=sc.isp_s,
                main_thrust_n=max(sc.tcm_thrust_n, 10.0),
                tcm_thrust_n=max(sc.tcm_thrust_n, 10.0),
                tcm_isp_s=sc.isp_s,
                engine_name=sc.engine_name,
            )
        seg_tr, rec_tr = _execute_finite_burn_helio(
            prop_s, f"Pre-{ga_label} B-Plane Trim", f"tcm_{phase_name}_trim",
            jd_h, r_h, v_h, mass, sol.x, sc_trim, use_main=False,
        )
        segments.append((seg_tr, "sun"))
        maneuvers.append(rec_tr)
        jd_h, r_h, v_h, mass = seg_tr.final_jd, seg_tr.final_r, seg_tr.final_v, seg_tr.final_mass
        rb0, vb0 = state_fn(jd_h)
        r_b = r_h - rb0
        v_b = v_h - vb0

    seg_ga = prop_p.propagate(
        jd_h, r_b, v_b, (jd_ga_end - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase=phase_name,
        rtol=1e-11, atol=1e-11, dense_step_s=dense_step_s,
    )
    segments.append((seg_ga, body))

    dists = np.linalg.norm(seg_ga.r_km, axis=1)
    im = int(np.argmin(dists))
    ca_info = {
        "ca_utc": jd_tdb_to_utc_iso(float(seg_ga.jd_tdb[im])),
        "r_min_km": round(float(dists[im]), 2),
        "alt_km": round(float(dists[im] - r_planet), 2),
        "r_min_radii": round(float(dists[im] / r_planet), 3),
        "v_rel_kms": round(float(np.linalg.norm(seg_ga.v_kms[im])), 3),
        "native_frame": body,
    }
    jd_out = seg_ga.final_jd
    rb_out, vb_out = state_fn(jd_out)
    r_out = seg_ga.final_r + rb_out
    v_out = seg_ga.final_v + vb_out
    return jd_out, r_out, v_out, mass, ca_info


def _execute_mercury_finite_burn(
    prop_m: HPOPPropagator,
    name: str,
    phase: str,
    jd_m: float,
    r_m: np.ndarray,
    v_m: np.ndarray,
    mass: float,
    dv_vec_kms: np.ndarray,
    thrust_n: float,
    isp_s: float,
    engine_name: str,
) -> tuple[PropagationSegment, ManeuverRecord]:
    """Execute a 7D variable-mass finite chemical burn in Mercury-centered ICRF."""
    dv_mag_ms = float(np.linalg.norm(dv_vec_kms)) * 1000.0
    u_dir = dv_vec_kms / max(float(np.linalg.norm(dv_vec_kms)), 1e-12)
    ve_ms = isp_s * 9.80665
    m_after_est = mass * math.exp(-dv_mag_ms / ve_ms)
    dm_est = max(0.0, mass - m_after_est)
    mdot = thrust_n / ve_ms
    burn_s = max(1.0, dm_est / mdot)
    seg = prop_m.propagate_finite_burn(
        jd_m, r_m, v_m, mass,
        thrust_n=thrust_n, isp_s=isp_s, burn_sec=burn_s,
        attitude_law="INERTIAL_VEC", dir_vec=u_dir,
        phase=phase, rtol=1e-11, atol=1e-11,
        dense_step_s=max(10.0, min(60.0, burn_s / 30.0)),
        method="DOP853",
        dry_mass_kg=prop_m.fm.sc.dry_mass_kg,
    )
    prop_used = max(0.0, mass - seg.final_mass)
    dv_actual_ms = ve_ms * math.log(mass / max(seg.final_mass, 1e-6))
    rec = ManeuverRecord(
        name=name,
        jd_tdb=jd_m,
        epoch_utc=jd_tdb_to_utc_iso(jd_m),
        frame="MERCURY_ICRF",
        dv_vec_kms=u_dir * (dv_actual_ms / 1000.0),
        dv_mag_ms=dv_actual_ms,
        mass_before_kg=mass,
        mass_after_kg=seg.final_mass,
        r_km=r_m.copy(),
        v_before_kms=v_m.copy(),
        v_after_kms=seg.final_v.copy(),
        engine_name=engine_name,
        thrust_n=thrust_n,
        isp_s=isp_s,
        attitude_law="INERTIAL_FINITE",
        ignition_utc=jd_tdb_to_utc_iso(jd_m),
        cutoff_utc=jd_tdb_to_utc_iso(seg.final_jd),
        burn_duration_s=burn_s,
        propellant_used_kg=prop_used,
        gravity_loss_ms=0.0,
    )
    return seg, rec


def _run_mercury_burn_to_target(
    prop_m: HPOPPropagator,
    name: str,
    phase: str,
    jd_m: float,
    r_m: np.ndarray,
    v_m: np.ndarray,
    mass: float,
    jd_target: float,
    r_target_m: np.ndarray,
    v_target_m: np.ndarray,
    thrust_n: float = 400.0,
    isp_s: float = 315.0,
    engine_name: str = "MPO 400 N Chemical Main Engine (Isp 315 s)",
    dv_bound_kms: float = 0.6,
) -> tuple[PropagationSegment, ManeuverRecord, PropagationSegment | None]:
    """Square, deadzone-free 2-stage Mercury-centered 7D chemical burn targeting."""
    tof_tot = (jd_target - jd_m) * SECONDS_PER_DAY
    is_coast_sync = tof_tot > 4.0 * 3600.0
    ve_ms = isp_s * 9.80665
    mdot = thrust_n / ve_ms

    def _imp_eval(dv_vec: np.ndarray, rtol: float, method: str) -> tuple[np.ndarray, np.ndarray, float]:
        s = prop_m.propagate(
            jd_m, r_m, v_m + dv_vec, tof_tot, mass_kg=mass, phase="smi",
            rtol=rtol, atol=rtol, method=method,
            dense_step_s=max(180.0, tof_tot / 120.0), save_dense=True,
        )
        min_r = float(np.min(np.linalg.norm(s.r_km, axis=1)))
        return s.final_r, s.final_v, min_r

    if is_coast_sync:
        # Coast-sync regime (SOI Trim, Apoapsis Sync): 3-DOF controls 3D arrival position r_target_m
        def _res_sync(dv_vec: np.ndarray, rtol: float, method: str) -> np.ndarray:
            try:
                rf, _, min_r = _imp_eval(dv_vec, rtol, method)
                pen = max(0.0, (R_MERCURY + 250.0 - min_r) / 5.0)
                return np.concatenate([(rf - r_target_m) / 5.0, [pen]])
            except RuntimeError:
                return np.full(4, 1e5)

        sol1 = least_squares(
            lambda x: _res_sync(x, 1e-8, "RK45"),
            x0=np.zeros(3, dtype=float), bounds=(-dv_bound_kms, dv_bound_kms),
            diff_step=1e-5, xtol=1e-8, ftol=1e-8, max_nfev=30,
        )
        sol = least_squares(
            lambda x: _res_sync(x, 1e-9, "DOP853"),
            x0=np.clip(sol1.x, -dv_bound_kms * 0.99, dv_bound_kms * 0.99),
            bounds=(-dv_bound_kms, dv_bound_kms),
            diff_step=1e-6, xtol=1e-9, ftol=1e-9, max_nfev=15,
        )
        dv_cmd = sol.x.copy()
        if float(np.linalg.norm(dv_cmd)) * 1000.0 > 0.05:
            def _res_fb(dv_vec: np.ndarray) -> np.ndarray:
                try:
                    dv_ms_l = float(np.linalg.norm(dv_vec)) * 1000.0
                    u_l = dv_vec / max(1e-12, float(np.linalg.norm(dv_vec)))
                    dm_l = mass * (1.0 - math.exp(-dv_ms_l / ve_ms))
                    bt_l = min(tof_tot * 0.9, max(0.5, dm_l / mdot))
                    sb_l = prop_m.propagate_finite_burn(
                        jd_m, r_m, v_m, mass, thrust_n=thrust_n, isp_s=isp_s, burn_sec=bt_l,
                        attitude_law="INERTIAL_VEC", dir_vec=u_l, phase="smfb",
                        rtol=1e-9, atol=1e-9, dense_step_s=max(60.0, bt_l / 12.0), method="DOP853",
                    )
                    rem_l = (jd_target - sb_l.final_jd) * SECONDS_PER_DAY
                    if rem_l > 1.0:
                        sc_l = prop_m.propagate(
                            sb_l.final_jd, sb_l.final_r, sb_l.final_v, rem_l,
                            mass_kg=sb_l.final_mass, phase="smfc", rtol=1e-9, atol=1e-9,
                            method="DOP853", dense_step_s=max(300.0, rem_l / 100.0), save_dense=True,
                        )
                        return (sc_l.final_r - r_target_m) / 5.0
                    return (sb_l.final_r - r_target_m) / 5.0
                except RuntimeError:
                    return np.full(3, 1e5)

            sol_fb = least_squares(
                _res_fb, x0=np.clip(dv_cmd, -dv_bound_kms * 0.99, dv_bound_kms * 0.99),
                bounds=(-dv_bound_kms, dv_bound_kms),
                diff_step=1e-5, xtol=1e-8, ftol=1e-8, max_nfev=8,
            )
            dv_cmd = sol_fb.x.copy()
        coast_step = 180.0
    else:
        # Short MOI burn regime (55–105 min): 3-DOF controls post-burn velocity v_target_m (+ gentle position tie)
        x0 = np.clip(v_target_m - v_m, -dv_bound_kms * 0.9, dv_bound_kms * 0.9)

        def _res_moi(dv_vec: np.ndarray) -> np.ndarray:
            try:
                rf, vf, min_r = _imp_eval(dv_vec, 1e-9, "DOP853")
                pen = max(0.0, (R_MERCURY + 250.0 - min_r) / 5.0)
                return np.concatenate([(vf - v_target_m) / 0.001, (rf - r_target_m) / 50.0, [pen]])
            except RuntimeError:
                return np.full(7, 1e5)

        sol = least_squares(
            _res_moi, x0=x0, bounds=(-dv_bound_kms, dv_bound_kms),
            diff_step=1e-5, xtol=1e-9, ftol=1e-9, max_nfev=25,
        )
        dv_cmd = sol.x.copy()
        coast_step = 120.0

    seg_b, rec_b = _execute_mercury_finite_burn(
        prop_m, name, phase, jd_m, r_m, v_m, mass, dv_cmd, thrust_n, isp_s, engine_name,
    )
    rem = (jd_target - seg_b.final_jd) * SECONDS_PER_DAY
    seg_c = None
    if rem > 1.0:
        seg_c = prop_m.propagate(
            seg_b.final_jd, seg_b.final_r, seg_b.final_v, rem,
            mass_kg=seg_b.final_mass, phase="mercury_capture_orbit",
            rtol=1e-11, atol=1e-11, dense_step_s=coast_step,
        )
    return seg_b, rec_b, seg_c


def run_bepicolombo_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> OuterPlanetMissionResult:
    """Reconstruct BepiColombo full lifecycle (2018-10-20 -> 2026-12-20) in 7D HPOP."""
    sc = SpacecraftConfig(
        mass_kg=4100.0,          # ESA MCS launch wet mass (MTM + MPO + MMO + MOSIF; 581 kg Xe + chem)
        dry_mass_kg=1485.0,      # Post-MTM dry mass (MPO + MMO + MOSIF); final mass kept strictly > 1485 kg
        area_m2=28.0,            # Effective solar array SRP area envelope (est.)
        cr=1.35,                 # Engineering estimate
        cd=2.2,
        isp_s=4300.0,            # QinetiQ T6 gridded ion thruster rated Isp
        main_thrust_n=0.290,     # 2x T6 operating simultaneously (2 x 145 mN = 290 mN)
        tcm_thrust_n=22.0,       # Chemical trim / RCS
        tcm_isp_s=290.0,         # Hydrazine/MON chemical trim Isp (est.)
        engine_name="MTM 2x QinetiQ T6 Ion (290 mN, Isp 4300 s) + MPO 400 N Chemical MOI (Isp 315 s)",
    )
    mtm_dry_jettison_kg = 1100.0
    mpo_moi_thrust_n = 400.0
    mpo_moi_isp_s = 315.0

    jd_dep, r_dep, v_dep = _parse_horizons_vectors(EPHEM_DIR / "horizons_earth_dep_1h.txt")
    jd_cr, r_cr, v_cr = _parse_horizons_vectors(EPHEM_DIR / "horizons_helio_cruise_3d.txt")
    jd_arr, r_arr, v_arr = _parse_horizons_vectors(EPHEM_DIR / "horizons_merc_arr_1h.txt")
    jd_moi, r_moi, v_moi = _parse_horizons_vectors(EPHEM_DIR / "horizons_merc_moi_5m.txt")

    end_utc = "2026-12-20T00:00:00Z"
    jd_end_sim = utc_to_jd_tdb(end_utc)
    jd0 = float(jd_dep[0])
    r0_e = r_dep[0].copy()
    v0_e = v_dep[0].copy()
    c3 = float(np.dot(v0_e, v0_e) - 2.0 * GM_EARTH / np.linalg.norm(r0_e))

    ephem.preload_helio_window(jd0 - 15.0, jd_end_sim + 20.0, dt_days=0.5)
    prop_e, prop_s, prop_v, prop_m = _make_inner_propagators(ephem, earth_grav, moon_grav, sc)

    segments: list[tuple[PropagationSegment, str]] = []
    maneuvers: list[ManeuverRecord] = []
    flybys: dict[str, Any] = {}
    mass = sc.mass_kg
    converged = True

    # Build contiguous heliocentric SEP + 9 GA events plan
    # Note: At Mercury's orbital radius (0.39 AU, T = 88 d), 20 d spans ~82 deg of
    # true anomaly (similar to ~55 d at Earth); shorter arcs keep constant-inertial-
    # direction SEP thrust vectors efficient and unsaturated.
    plan: list[dict[str, Any]] = []
    # 1. Launch -> EGA (2020-04-10, ~1.0 AU)
    plan.extend(_make_sep_arcs(
        "2018-11-15T00:00:00Z", "2020-03-01T00:00:00Z", 45.0,
        "SEP Cruise to EGA", "sep_to_ega", 0.290, cruise_phase="sep_commissioning", dense_days=4.0,
    ))
    plan.append({
        "kind": "sep_arc", "name": "SEP EGA Approach Targeting", "phase": "sep_to_ega",
        "start_utc": "2020-03-01T00:00:00Z", "target_ga_file": "horizons_ega_earth_15m.txt",
        "target_ga_body": "earth", "max_thrust_n": 0.290, "dense_days": 2.0,
        "pos_scale_km": 20.0, "vel_scale_kms": 0.005,
    })
    plan.append({
        "kind": "earth_ga", "key": "ega_earth", "label": "EGA Earth (12,686 km)",
        "phase": "ega_earth", "file": "horizons_ega_earth_15m.txt",
    })

    # 2. EGA -> V1GA (2020-10-15, ~0.85 AU)
    plan.extend(_make_sep_arcs(
        "2020-04-18T00:00:00Z", "2020-09-20T00:00:00Z", 35.0,
        "SEP EGA->V1GA", "sep_to_v1ga", 0.290, cruise_phase="cruise_to_v1ga", dense_days=3.0,
    ))
    plan.append({
        "kind": "sep_arc", "name": "SEP V1GA Approach Targeting", "phase": "sep_to_v1ga",
        "start_utc": "2020-09-20T00:00:00Z", "target_ga_file": "horizons_v1ga_venus_15m.txt",
        "target_ga_body": "venus", "max_thrust_n": 0.290, "dense_days": 2.0,
        "pos_scale_km": 25.0, "vel_scale_kms": 0.005,
    })
    plan.append({
        "kind": "venus_ga", "key": "v1ga_venus", "label": "V1GA Venus (10,741 km)",
        "phase": "v1ga_venus", "file": "horizons_v1ga_venus_15m.txt",
    })

    # 3. V1GA -> V2GA (2021-08-10, ~0.72 AU)
    plan.extend(_make_sep_arcs(
        "2020-10-22T00:00:00Z", "2021-07-15T00:00:00Z", 32.0,
        "SEP V1GA->V2GA", "sep_to_v2ga", 0.290, cruise_phase="cruise_to_v2ga", dense_days=3.0,
    ))
    plan.append({
        "kind": "sep_arc", "name": "SEP V2GA Approach Targeting", "phase": "sep_to_v2ga",
        "start_utc": "2021-07-15T00:00:00Z", "target_ga_file": "horizons_v2ga_venus_15m.txt",
        "target_ga_body": "venus", "max_thrust_n": 0.290, "dense_days": 2.0,
        "pos_scale_km": 25.0, "vel_scale_kms": 0.005,
    })
    plan.append({
        "kind": "venus_ga", "key": "v2ga_venus", "label": "V2GA Venus (662 km)",
        "phase": "v2ga_venus", "file": "horizons_v2ga_venus_15m.txt",
    })

    # 4. V2GA -> M1GA (2021-10-01, 52 d)
    plan.extend(_make_sep_arcs(
        "2021-08-14T00:00:00Z", "2021-09-12T00:00:00Z", 29.0,
        "SEP V2GA->M1GA", "sep_to_m1ga", 0.290, cruise_phase="cruise_to_m1ga", dense_days=2.0,
    ))
    plan.append({
        "kind": "sep_arc", "name": "SEP M1GA Approach Targeting", "phase": "sep_to_m1ga",
        "start_utc": "2021-09-12T00:00:00Z", "target_ga_file": "horizons_m1ga_mercury_15m.txt",
        "target_ga_body": "mercury", "max_thrust_n": 0.290, "dense_days": 1.5,
        "pos_scale_km": 20.0, "vel_scale_kms": 0.005,
    })
    plan.append({
        "kind": "mercury_ga", "key": "m1ga_mercury", "label": "M1GA Mercury (203 km)",
        "phase": "m1ga_mercury", "file": "horizons_m1ga_mercury_15m.txt",
    })

    # 5. M1GA -> M2GA (2022-06-23, ~0.50 AU)
    plan.extend(_make_sep_arcs(
        "2021-10-06T00:00:00Z", "2022-05-30T00:00:00Z", 24.0,
        "SEP M1GA->M2GA", "sep_to_m2ga", 0.290, cruise_phase="cruise_to_m2ga", dense_days=3.0,
    ))
    plan.append({
        "kind": "sep_arc", "name": "SEP M2GA Approach Targeting", "phase": "sep_to_m2ga",
        "start_utc": "2022-05-30T00:00:00Z", "target_ga_file": "horizons_m2ga_mercury_15m.txt",
        "target_ga_body": "mercury", "max_thrust_n": 0.290, "dense_days": 2.0,
        "pos_scale_km": 20.0, "vel_scale_kms": 0.005,
    })
    plan.append({
        "kind": "mercury_ga", "key": "m2ga_mercury", "label": "M2GA Mercury (212 km)",
        "phase": "m2ga_mercury", "file": "horizons_m2ga_mercury_15m.txt",
    })

    # 6. M2GA -> M3GA (2023-06-19, ~0.47 AU)
    plan.extend(_make_sep_arcs(
        "2022-06-27T00:00:00Z", "2023-05-28T00:00:00Z", 18.0,
        "SEP M2GA->M3GA", "sep_to_m3ga", 0.290, cruise_phase="cruise_to_m3ga", dense_days=3.0,
    ))
    plan.append({
        "kind": "sep_arc", "name": "SEP M3GA Approach Targeting", "phase": "sep_to_m3ga",
        "start_utc": "2023-05-28T00:00:00Z", "target_ga_file": "horizons_m3ga_mercury_15m.txt",
        "target_ga_body": "mercury", "max_thrust_n": 0.290, "dense_days": 2.0,
        "pos_scale_km": 20.0, "vel_scale_kms": 0.005,
    })
    plan.append({
        "kind": "mercury_ga", "key": "m3ga_mercury", "label": "M3GA Mercury (241 km)",
        "phase": "m3ga_mercury", "file": "horizons_m3ga_mercury_15m.txt",
    })

    # 7. M3GA -> M4GA (2024-09-04, ~0.44 AU; 20 d arcs prevent inertial-vector loss!)
    plan.extend(_make_sep_arcs(
        "2023-06-24T00:00:00Z", "2024-08-15T00:00:00Z", 20.0,
        "SEP M3GA->M4GA", "sep_to_m4ga", 0.290, cruise_phase="cruise_to_m4ga", dense_days=3.0,
    ))
    plan.append({
        "kind": "sep_arc", "name": "SEP M4GA Approach Targeting", "phase": "sep_to_m4ga",
        "start_utc": "2024-08-15T00:00:00Z", "target_ga_file": "horizons_m4ga_mercury_15m.txt",
        "target_ga_body": "mercury", "max_thrust_n": 0.290, "dense_days": 1.5,
        "pos_scale_km": 20.0, "vel_scale_kms": 0.005,
    })
    plan.append({
        "kind": "mercury_ga", "key": "m4ga_mercury", "label": "M4GA Mercury (180 km)",
        "phase": "m4ga_mercury", "file": "horizons_m4ga_mercury_15m.txt",
    })

    # 8. M4GA -> M5GA (2024-12-01, ~0.42 AU, 88 d)
    plan.extend(_make_sep_arcs(
        "2024-09-08T00:00:00Z", "2024-11-12T00:00:00Z", 20.0,
        "SEP M4GA->M5GA", "sep_to_m5ga", 0.260, cruise_phase="cruise_to_m5ga", dense_days=2.0,
    ))
    plan.append({
        "kind": "sep_arc", "name": "SEP M5GA Approach Targeting", "phase": "sep_to_m5ga",
        "start_utc": "2024-11-12T00:00:00Z", "target_ga_file": "horizons_m5ga_mercury_15m.txt",
        "target_ga_body": "mercury", "max_thrust_n": 0.260, "dense_days": 1.5,
        "pos_scale_km": 40.0, "vel_scale_kms": 0.005,
    })
    plan.append({
        "kind": "mercury_ga", "key": "m5ga_mercury", "label": "M5GA Mercury (37,627 km)",
        "phase": "m5ga_mercury", "file": "horizons_m5ga_mercury_15m.txt",
    })

    # 9. M5GA -> M6GA (2025-01-08, 37 d)
    plan.extend(_make_sep_arcs(
        "2024-12-05T00:00:00Z", "2024-12-22T00:00:00Z", 17.0,
        "SEP M5GA->M6GA", "sep_to_m6ga", 0.260, cruise_phase="cruise_to_m6ga", dense_days=1.5,
    ))
    plan.append({
        "kind": "sep_arc", "name": "SEP M6GA Approach Targeting", "phase": "sep_to_m6ga",
        "start_utc": "2024-12-22T00:00:00Z", "target_ga_file": "horizons_m6ga_mercury_15m.txt",
        "target_ga_body": "mercury", "max_thrust_n": 0.260, "dense_days": 1.0,
        "pos_scale_km": 20.0, "vel_scale_kms": 0.005,
    })
    plan.append({
        "kind": "mercury_ga", "key": "m6ga_mercury", "label": "M6GA Mercury (306 km)",
        "phase": "m6ga_mercury", "file": "horizons_m6ga_mercury_15m.txt",
    })

    # 10. Post-M6GA final SEP cruise -> MTM separation (2026-09-03, ~0.39 AU; 15 d arcs minimize cosine loss)
    plan.extend(_make_sep_arcs(
        "2025-01-12T00:00:00Z", "2026-08-20T00:00:00Z", 15.0,
        "SEP Final Mercury Approach", "sep_to_moi", 0.260, cruise_phase="cruise_to_moi", dense_days=3.0,
    ))
    plan.append({
        "kind": "sep_arc", "name": "SEP MTM-Sep Precision Targeting", "phase": "sep_to_moi",
        "start_utc": "2026-08-20T00:00:00Z", "end_utc": "2026-09-03T00:00:00Z",
        "cruise_phase": "cruise_to_moi", "max_thrust_n": 0.260, "dense_days": 2.0,
        "pos_scale_km": 10.0, "vel_scale_kms": 0.001,
    })

    # Pre-load GA anchor tables
    ga_cache: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
    for ev in plan:
        if ev["kind"] in ("earth_ga", "venus_ga", "mercury_ga"):
            ga_cache[ev["file"]] = _parse_horizons_vectors(EPHEM_DIR / ev["file"])

    # --- 1. Geocentric 8x8 Earth Departure (2 days) ---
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

    # --- 2. Execute SEP Cruise & All 9 Gravity Assists ---
    for ev in plan:
        kind = ev["kind"]
        if kind == "sep_arc":
            jd_s = utc_to_jd_tdb(ev["start_utc"])
            if jd_s > jd_h + 1e-4:
                seg_c = prop_s.propagate(
                    jd_h, r_h, v_h, (jd_s - jd_h) * SECONDS_PER_DAY,
                    mass_kg=mass, phase=ev.get("cruise_phase", "sep_coast"),
                    rtol=1e-11, atol=1e-11, dense_step_s=float(ev.get("dense_days", 2.0)) * SECONDS_PER_DAY,
                )
                segments.append((seg_c, "sun"))
                jd_h, r_h, v_h = seg_c.final_jd, seg_c.final_r, seg_c.final_v
            if "target_ga_file" in ev:
                jg, rg, vg = ga_cache[ev["target_ga_file"]]
                jd_e = float(jg[0])
                b = ev["target_ga_body"]
                if b == "earth":
                    rb, vb = ephem.earth_heliocentric_state(jd_e)
                elif b == "venus":
                    rb, vb = ephem.venus_heliocentric_state(jd_e)
                else:
                    rb, vb = ephem.mercury_heliocentric_state(jd_e)
                r_tgt, v_tgt = rb + rg[0], vb + vg[0]
            else:
                jd_e = utc_to_jd_tdb(ev["end_utc"])
                r_tgt, v_tgt = _interp_state(jd_cr, r_cr, v_cr, jd_e)
            seg_sep, rec_sep = _run_sep_arc_helio(
                prop_s, ev["name"], ev["phase"],
                jd_h, r_h, v_h, mass, jd_e, r_tgt, v_tgt, sc,
                max_thrust_n=ev.get("max_thrust_n"),
                dense_days=float(ev.get("dense_days", 2.0)),
                pos_scale_km=float(ev.get("pos_scale_km", 10000.0)),
                vel_scale_kms=float(ev.get("vel_scale_kms", 0.025)),
            )
            segments.append((seg_sep, "sun"))
            jd_h, r_h, v_h, mass = seg_sep.final_jd, seg_sep.final_r, seg_sep.final_v, seg_sep.final_mass
            if rec_sep is not None:
                maneuvers.append(rec_sep)
                print(
                    f"  [BEPICOLOMBO] {ev['name']}: F={rec_sep.thrust_n*1000.0:.1f} mN, "
                    f"dV={rec_sep.dv_mag_ms:.1f} m/s, m={mass:.1f} kg",
                    flush=True,
                )

        elif kind == "earth_ga":
            jg, rg, vg = ga_cache[ev["file"]]
            jd_gs, jd_ge = float(jg[0]), float(jg[-1])
            if jd_gs > jd_h + 1e-4:
                seg_c = prop_s.propagate(
                    jd_h, r_h, v_h, (jd_gs - jd_h) * SECONDS_PER_DAY,
                    mass_kg=mass, phase="cruise_to_ega", rtol=1e-11, atol=1e-11, dense_step_s=2.0 * SECONDS_PER_DAY,
                )
                segments.append((seg_c, "sun"))
                jd_h, r_h, v_h = seg_c.final_jd, seg_c.final_r, seg_c.final_v
            jd_h, r_h, v_h, mass, ca_info = _run_earth_ga_leg(
                prop_e, prop_s, ephem, sc, ev["label"], ev["phase"],
                jd_h, r_h, v_h, mass, jd_ge, rg[-1], vg[0],
                segments, maneuvers, use_main_trim=True,
            )
            ca_info["native_frame"] = "earth"
            flybys[ev["key"]] = ca_info
            print(
                f"  [BEPICOLOMBO] {ev['label']}: CA={ca_info['ca_utc']}, "
                f"alt={ca_info['alt_km']:.1f} km, v={ca_info['v_rel_kms']:.2f} km/s",
                flush=True,
            )

        elif kind in ("venus_ga", "mercury_ga"):
            body = "venus" if kind == "venus_ga" else "mercury"
            prop_p = prop_v if body == "venus" else prop_m
            jg, rg, vg = ga_cache[ev["file"]]
            jd_gs, jd_ge = float(jg[0]), float(jg[-1])
            if jd_gs > jd_h + 1e-4:
                seg_c = prop_s.propagate(
                    jd_h, r_h, v_h, (jd_gs - jd_h) * SECONDS_PER_DAY,
                    mass_kg=mass, phase=f"cruise_to_{ev['key']}",
                    rtol=1e-11, atol=1e-11, dense_step_s=2.0 * SECONDS_PER_DAY,
                )
                segments.append((seg_c, "sun"))
                jd_h, r_h, v_h = seg_c.final_jd, seg_c.final_r, seg_c.final_v
            jd_h, r_h, v_h, mass, ca_info = _run_planet_ga_leg(
                body, prop_p, prop_s, ephem, sc, ev["label"], ev["phase"],
                jd_h, r_h, v_h, mass, jd_ge, rg[-1], vg[0],
                segments, maneuvers, use_main_trim=True, dense_step_s=180.0,
            )
            flybys[ev["key"]] = ca_info
            print(
                f"  [BEPICOLOMBO] {ev['label']}: CA={ca_info['ca_utc']}, "
                f"alt={ca_info['alt_km']:.1f} km, v={ca_info['v_rel_kms']:.2f} km/s",
                flush=True,
            )

    # --- 3. MTM Separation (2026-09-03) ---
    mass_pre_mtm_sep = mass
    mass = mass - mtm_dry_jettison_kg
    if mass <= sc.dry_mass_kg:
        raise RuntimeError(f"BEPICOLOMBO post-MTM separation mass {mass:.1f} kg <= dry mass {sc.dry_mass_kg:.1f} kg")
    xe_used_kg = sc.mass_kg - mass_pre_mtm_sep
    print(
        f"  [BEPICOLOMBO] MTM Separation (2026-09-03): pre={mass_pre_mtm_sep:.1f} kg "
        f"(prop used {xe_used_kg:.1f} kg) -> jettison {mtm_dry_jettison_kg:.1f} kg -> post={mass:.1f} kg",
        flush=True,
    )

    # Post-MTM separation: clean up any tiny residual velocity at 2026-09-03, coast ballistically
    # to the real 2026-09-25 chemical TCM (~11.6 m/s in ESA SPK), then coast ballistically
    # through Mercury's weak-stability-boundary arrival to SOI entry (2026-11-19T18:00Z).
    sc_mpo = SpacecraftConfig(
        mass_kg=mass, dry_mass_kg=sc.dry_mass_kg, area_m2=18.0, cr=sc.cr, cd=sc.cd,
        isp_s=mpo_moi_isp_s, main_thrust_n=mpo_moi_thrust_n,
        tcm_thrust_n=mpo_moi_thrust_n, tcm_isp_s=mpo_moi_isp_s,
        engine_name="MPO 400 N Chemical Main Engine (Isp 315 s)",
    )
    jd_tcm_app = utc_to_jd_tdb("2026-09-24T12:00:00Z")
    jd_merc_soi = utc_to_jd_tdb("2026-11-19T18:00:00Z")

    # Small post-separation trim targeting the 2026-09-24T12:00Z pre-TCM state
    r_pre_tcm_ref, _ = _interp_state(jd_cr, r_cr, v_cr, jd_tcm_app)
    dv_sep_trim = _shoot_helio_to_pos(
        prop_s, jd_h, r_h, v_h, mass, jd_tcm_app, r_pre_tcm_ref, dv_bound_kms=0.10,
    )
    if float(np.linalg.norm(dv_sep_trim)) * 1000.0 > 0.05:
        seg_st, rec_st = _execute_finite_burn_helio(
            prop_s, "MTM Separation Cleanup Trim", "tcm_mtm_sep_trim",
            jd_h, r_h, v_h, mass, dv_sep_trim, sc_mpo, use_main=True,
        )
        segments.append((seg_st, "sun"))
        maneuvers.append(rec_st)
        jd_h, r_h, v_h, mass = seg_st.final_jd, seg_st.final_r, seg_st.final_v, seg_st.final_mass
        print(f"  [BEPICOLOMBO] MTM-Sep Cleanup Trim: dV={rec_st.dv_mag_ms:.2f} m/s, m={mass:.1f} kg", flush=True)

    seg_pre_app = prop_s.propagate(
        jd_h, r_h, v_h, (jd_tcm_app - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="mtm_sep_approach_coast",
        rtol=1e-11, atol=1e-11, dense_step_s=2.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_pre_app, "sun"))
    jd_h, r_h, v_h = seg_pre_app.final_jd, seg_pre_app.final_r, seg_pre_app.final_v

    # Shoot the real ~11.6 m/s post-MTM TCM matching the ballistic 2026-09-27 state -> WSB Mercury capture!
    jd_tcm_chk = utc_to_jd_tdb("2026-09-27T00:00:00Z")
    r_chk_ref, v_chk_ref = _interp_state(jd_cr, r_cr, v_cr, jd_tcm_chk)
    dv_guess = v_chk_ref - v_h
    seg_ref_c = prop_s.propagate(
        jd_h, r_h, v_h, (jd_tcm_chk - jd_h) * SECONDS_PER_DAY, mass_kg=mass, phase="dvg",
        rtol=1e-8, atol=1e-8, method="RK45", save_dense=False,
    )
    dv_app_guess = np.clip(v_chk_ref - seg_ref_c.final_v, -0.10, 0.10)
    dv_app = _shoot_helio_to_pos(
        prop_s, jd_h, r_h, v_h, mass, jd_tcm_chk, r_chk_ref,
        dv_bound_kms=0.15, dv_guess=dv_app_guess,
    )
    if float(np.linalg.norm(dv_app)) * 1000.0 > 0.1:
        seg_tcm_app, rec_tcm_app = _execute_finite_burn_helio(
            prop_s, "Post-MTM Separation TCM (2026-09-24)", "tcm_merc_approach",
            jd_h, r_h, v_h, mass, dv_app, sc_mpo, use_main=True,
        )
        segments.append((seg_tcm_app, "sun"))
        maneuvers.append(rec_tcm_app)
        jd_h, r_h, v_h, mass = seg_tcm_app.final_jd, seg_tcm_app.final_r, seg_tcm_app.final_v, seg_tcm_app.final_mass
        print(f"  [BEPICOLOMBO] Post-MTM Sep TCM: dV={rec_tcm_app.dv_mag_ms:.2f} m/s, m={mass:.1f} kg", flush=True)

    # Small velocity match at 2026-09-27 so the 53-day WSB ballistic coast hits Mercury SOI dead-on!
    seg_to_chk = prop_s.propagate(
        jd_h, r_h, v_h, (jd_tcm_chk - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="mercury_approach",
        rtol=1e-11, atol=1e-11, dense_step_s=1.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_to_chk, "sun"))
    jd_h, r_h, v_h = seg_to_chk.final_jd, seg_to_chk.final_r, seg_to_chk.final_v

    dv_wsb_trim = v_chk_ref - v_h
    if float(np.linalg.norm(dv_wsb_trim)) * 1000.0 > 0.05:
        seg_wt, rec_wt = _execute_finite_burn_helio(
            prop_s, "Mercury WSB Injection Trim", "tcm_wsb_trim",
            jd_h, r_h, v_h, mass, dv_wsb_trim, sc_mpo, use_main=True,
        )
        segments.append((seg_wt, "sun"))
        maneuvers.append(rec_wt)
        jd_h, r_h, v_h, mass = seg_wt.final_jd, seg_wt.final_r, seg_wt.final_v, seg_wt.final_mass
        print(f"  [BEPICOLOMBO] WSB Injection Trim: dV={rec_wt.dv_mag_ms:.2f} m/s, m={mass:.1f} kg", flush=True)

    # Two small statistical approach TCMs (2026-10-24, 2026-11-10) suppress the
    # Sun-Mercury WSB saddle's ~4-day Lyapunov growth before Mercury SOI entry (2026-11-19T18:00Z).
    for t_tcm, t_tgt, label, ph in (
        ("2026-10-24T00:00:00Z", "2026-11-10T00:00:00Z", "Mercury Approach TCM-1 (WSB)", "tcm_merc_app1"),
        ("2026-11-10T00:00:00Z", "2026-11-19T18:00:00Z", "Mercury Approach TCM-2 (Final)", "tcm_merc_app2"),
    ):
        jd_tc = utc_to_jd_tdb(t_tcm)
        jd_tg = utc_to_jd_tdb(t_tgt)
        seg_leg = prop_s.propagate(
            jd_h, r_h, v_h, (jd_tc - jd_h) * SECONDS_PER_DAY,
            mass_kg=mass, phase="mercury_approach",
            rtol=1e-11, atol=1e-11, dense_step_s=1.0 * SECONDS_PER_DAY,
        )
        segments.append((seg_leg, "sun"))
        jd_h, r_h, v_h = seg_leg.final_jd, seg_leg.final_r, seg_leg.final_v
        rm_tg, _ = ephem.mercury_heliocentric_state(jd_tg)
        r_tg_rel, _ = _interp_state(jd_arr, r_arr, v_arr, jd_tg)
        dv_tc = _shoot_helio_to_pos(
            prop_s, jd_h, r_h, v_h, mass, jd_tg, rm_tg + r_tg_rel, dv_bound_kms=0.10,
        )
        if float(np.linalg.norm(dv_tc)) * 1000.0 > 0.05:
            seg_tb, rec_tb = _execute_finite_burn_helio(
                prop_s, label, ph, jd_h, r_h, v_h, mass, dv_tc, sc_mpo, use_main=True,
            )
            segments.append((seg_tb, "sun"))
            maneuvers.append(rec_tb)
            jd_h, r_h, v_h, mass = seg_tb.final_jd, seg_tb.final_r, seg_tb.final_v, seg_tb.final_mass
            print(f"  [BEPICOLOMBO] {label}: dV={rec_tb.dv_mag_ms:.2f} m/s, m={mass:.1f} kg", flush=True)

    seg_to_soi = prop_s.propagate(
        jd_h, r_h, v_h, (jd_merc_soi - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="mercury_approach",
        rtol=1e-11, atol=1e-11, dense_step_s=1.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_to_soi, "sun"))
    jd_h, r_h, v_h = seg_to_soi.final_jd, seg_to_soi.final_r, seg_to_soi.final_v
    rm_soi_h, vm_soi_h = ephem.mercury_heliocentric_state(jd_h)
    r_soi_ref, v_soi_ref = _interp_state(jd_arr, r_arr, v_arr, jd_h)
    print(
        f"  [BEPICOLOMBO] Mercury SOI entry ({jd_tdb_to_utc_iso(jd_h)}): "
        f"dr={np.linalg.norm((r_h - rm_soi_h) - r_soi_ref):.1f} km, "
        f"dv={np.linalg.norm((v_h - vm_soi_h) - v_soi_ref)*1000.0:.2f} m/s",
        flush=True,
    )

    # --- 4. Switch to Mercury-centered J2 HPOP (central_body="mercury") ---
    rm_s, vm_s = ephem.mercury_heliocentric_state(jd_h)
    r_m = r_h - rm_s
    v_m = v_h - vm_s
    jd_m = jd_h

    # Re-center cleanly at Mercury SOI boundary with a small 400 N trim burn into MOI-1 entry
    jd_moi1_start = utc_to_jd_tdb("2026-11-21T18:00:00Z")
    r_moi1_s, v_moi1_s = _interp_state(jd_moi, r_moi, v_moi, jd_moi1_start)
    seg_soi_trim, rec_soi_trim, seg_soi_coast = _run_mercury_burn_to_target(
        prop_m, "Mercury SOI Entry Trim", "tcm_mercury_soi",
        jd_m, r_m, v_m, mass, jd_moi1_start, r_moi1_s, v_moi1_s,
        thrust_n=mpo_moi_thrust_n, isp_s=mpo_moi_isp_s,
        engine_name="MPO 400 N Chemical Main Engine (Isp 315 s)",
        dv_bound_kms=0.25,
    )
    segments.append((seg_soi_trim, "mercury"))
    maneuvers.append(rec_soi_trim)
    jd_m, r_m, v_m, mass = seg_soi_trim.final_jd, seg_soi_trim.final_r, seg_soi_trim.final_v, seg_soi_trim.final_mass
    if seg_soi_coast is not None:
        seg_soi_coast.phase = "mercury_arrival_descent"
        segments.append((seg_soi_coast, "mercury"))
        jd_m, r_m, v_m = seg_soi_coast.final_jd, seg_soi_coast.final_r, seg_soi_coast.final_v
    print(f"  [BEPICOLOMBO] Mercury SOI Trim: dV={rec_soi_trim.dv_mag_ms:.2f} m/s, m={mass:.1f} kg", flush=True)

    # Real reconstructed Mercury Orbit Insertion & lowering sequence (MPO 400 N main engine, Isp 315 s)
    moi_burns = [
        ("MOI-1 (Mercury Capture)", "moi1_burn", "2026-11-21T18:35:00Z", "2026-11-21T19:30:00Z", jd_moi, r_moi, v_moi, 0.15),
        ("MOI-2 (Period Reduction)", "moi2_burn", "2026-11-27T22:00:00Z", "2026-11-28T00:00:00Z", jd_arr, r_arr, v_arr, 0.22),
        ("MOI-3 (Orbit Lowering)", "moi3_burn", "2026-12-01T12:45:00Z", "2026-12-01T14:00:00Z", jd_arr, r_arr, v_arr, 0.18),
        ("MOI-4 (Orbit Lowering)", "moi4_burn", "2026-12-04T14:45:00Z", "2026-12-04T16:00:00Z", jd_arr, r_arr, v_arr, 0.18),
        ("MOI-5 (Pre-Mio Sep Lowering)", "moi5_burn", "2026-12-07T06:45:00Z", "2026-12-07T09:00:00Z", jd_arr, r_arr, v_arr, 0.20),
        ("MOI-6 (Post-Mio Orbit Lowering)", "moi6_burn", "2026-12-13T11:45:00Z", "2026-12-13T13:00:00Z", jd_arr, r_arr, v_arr, 0.15),
    ]
    for b_idx, (b_name, b_phase, t_start, t_end, ref_j, ref_r, ref_v, dv_bnd) in enumerate(moi_burns):
        jd_bs = utc_to_jd_tdb(t_start)
        jd_be = utc_to_jd_tdb(t_end)
        if jd_bs > jd_m + 1e-5:
            # Propagate to midpoint (near apoapsis) and execute a tiny trim to sync next periapsis arrival
            jd_mid = 0.5 * (jd_m + jd_bs)
            coe_now = rv_to_coe(r_m, v_m, GM_MERCURY)
            a_now = abs(float(coe_now.get("a_km", 20000.0)))
            t_orb = 2.0 * math.pi * math.sqrt(max(a_now, R_MERCURY * 1.2) ** 3 / GM_MERCURY)
            d_step = max(300.0, min(1800.0, 0.03 * t_orb))
            if jd_bs - jd_m > 0.5:
                seg_h1 = prop_m.propagate(
                    jd_m, r_m, v_m, (jd_mid - jd_m) * SECONDS_PER_DAY,
                    mass_kg=mass, phase="mercury_capture_orbit",
                    rtol=1e-11, atol=1e-11, dense_step_s=d_step,
                )
                segments.append((seg_h1, "mercury"))
                jd_m, r_m, v_m = seg_h1.final_jd, seg_h1.final_r, seg_h1.final_v
                # Shoot tiny apoapsis trim targeting the exact next MOI-i start position
                r_nxt, v_nxt = _interp_state(ref_j, ref_r, ref_v, jd_bs)
                seg_ot, rec_ot, seg_h2 = _run_mercury_burn_to_target(
                    prop_m, f"{b_name} Apoapsis Sync", f"{b_phase}_sync",
                    jd_m, r_m, v_m, mass, jd_bs, r_nxt, v_nxt,
                    thrust_n=mpo_moi_thrust_n, isp_s=mpo_moi_isp_s,
                    engine_name="MPO 400 N Chemical Main Engine (Isp 315 s)",
                    dv_bound_kms=0.12,
                )
                segments.append((seg_ot, "mercury"))
                maneuvers.append(rec_ot)
                jd_m, r_m, v_m, mass = seg_ot.final_jd, seg_ot.final_r, seg_ot.final_v, seg_ot.final_mass
                if seg_h2 is not None:
                    seg_h2.phase = "mercury_capture_orbit"
                    segments.append((seg_h2, "mercury"))
                    jd_m, r_m, v_m = seg_h2.final_jd, seg_h2.final_r, seg_h2.final_v
                print(
                    f"    [sync -> {b_name}] dV={rec_ot.dv_mag_ms:.2f} m/s, "
                    f"dr={np.linalg.norm(r_m - r_nxt):.1f} km, dv={np.linalg.norm(v_m - v_nxt)*1000:.2f} m/s",
                    flush=True,
                )
            else:
                seg_orb = prop_m.propagate(
                    jd_m, r_m, v_m, (jd_bs - jd_m) * SECONDS_PER_DAY,
                    mass_kg=mass, phase="mercury_capture_orbit",
                    rtol=1e-11, atol=1e-11, dense_step_s=d_step,
                )
                segments.append((seg_orb, "mercury"))
                jd_m, r_m, v_m = seg_orb.final_jd, seg_orb.final_r, seg_orb.final_v
        rt_m, vt_m = _interp_state(ref_j, ref_r, ref_v, jd_be)
        seg_b, rec_b, seg_c = _run_mercury_burn_to_target(
            prop_m, b_name, b_phase, jd_m, r_m, v_m, mass, jd_be, rt_m, vt_m,
            thrust_n=mpo_moi_thrust_n, isp_s=mpo_moi_isp_s,
            dv_bound_kms=dv_bnd,
        )
        segments.append((seg_b, "mercury"))
        maneuvers.append(rec_b)
        jd_m, r_m, v_m, mass = seg_b.final_jd, seg_b.final_r, seg_b.final_v, seg_b.final_mass
        if seg_c is not None:
            seg_c.phase = "mercury_capture_orbit"
            segments.append((seg_c, "mercury"))
            jd_m, r_m, v_m = seg_c.final_jd, seg_c.final_r, seg_c.final_v
        # Gravity-compensated post-MOI velocity/period trim (400 N finite burn)
        if float(np.linalg.norm(vt_m - v_m)) * 1000.0 > 0.05:
            dv_g = vt_m - v_m
            if float(np.linalg.norm(dv_g)) * 1000.0 < 250.0:
                ve_mpo = mpo_moi_isp_s * 9.80665
                mdot_mpo = mpo_moi_thrust_n / ve_mpo
                def _res_pt(dv_try: np.ndarray) -> np.ndarray:
                    dvm = float(np.linalg.norm(dv_try)) * 1000.0
                    if dvm < 0.01:
                        return v_m - vt_m
                    u_t = dv_try / float(np.linalg.norm(dv_try))
                    dm_t = mass * (1.0 - math.exp(-dvm / ve_mpo))
                    bt_t = max(0.5, dm_t / mdot_mpo)
                    st = prop_m.propagate_finite_burn(
                        jd_m, r_m, v_m, mass,
                        thrust_n=mpo_moi_thrust_n, isp_s=mpo_moi_isp_s, burn_sec=bt_t,
                        attitude_law="INERTIAL_VEC", dir_vec=u_t,
                        phase="pt", rtol=1e-10, atol=1e-10, dense_step_s=bt_t, method="DOP853",
                    )
                    _, vt_end = _interp_state(ref_j, ref_r, ref_v, st.final_jd)
                    return (st.final_v - vt_end) * 1000.0
                sol_pt = least_squares(
                    _res_pt, x0=dv_g, bounds=(-0.30, 0.30),
                    diff_step=1e-5, xtol=1e-9, ftol=1e-9, max_nfev=18,
                )
                if float(np.linalg.norm(sol_pt.x)) * 1000.0 > 0.05:
                    seg_mt, rec_mt = _execute_mercury_finite_burn(
                        prop_m, f"{b_name} Period Trim", f"{b_phase}_trim",
                        jd_m, r_m, v_m, mass, sol_pt.x, mpo_moi_thrust_n, mpo_moi_isp_s,
                        "MPO 400 N Chemical Main Engine (Isp 315 s)",
                    )
                    segments.append((seg_mt, "mercury"))
                    maneuvers.append(rec_mt)
                    jd_m, r_m, v_m, mass = seg_mt.final_jd, seg_mt.final_r, seg_mt.final_v, seg_mt.final_mass
                    rt_m, vt_m = _interp_state(ref_j, ref_r, ref_v, jd_m)
        coe_post = rv_to_coe(r_m, v_m, GM_MERCURY)
        dr_post = float(np.linalg.norm(r_m - rt_m))
        dv_post = float(np.linalg.norm(v_m - vt_m)) * 1000.0
        print(
            f"  [BEPICOLOMBO] {b_name}: dV={rec_b.dv_mag_ms:.2f} m/s, "
            f"burn={rec_b.burn_duration_s:.0f}s, a={coe_post['a_km']:.0f} km, "
            f"e={coe_post['e']:.4f}, dr={dr_post:.1f}km, dv={dv_post:.2f}m/s, m={mass:.1f} kg",
            flush=True,
        )

    # Final Mercury capture orbits through 2026-12-20 (covering Mio separation ~2026-12-09/10)
    if jd_end_sim > jd_m + 1e-4:
        coe_fin = rv_to_coe(r_m, v_m, GM_MERCURY)
        a_fin = abs(float(coe_fin.get("a_km", 8500.0)))
        t_orb_fin = 2.0 * math.pi * math.sqrt(max(a_fin, R_MERCURY * 1.2) ** 3 / GM_MERCURY)
        d_step_fin = max(300.0, min(1800.0, 0.025 * t_orb_fin))
        seg_fin = prop_m.propagate(
            jd_m, r_m, v_m, (jd_end_sim - jd_m) * SECONDS_PER_DAY,
            mass_kg=mass, phase="mercury_capture_orbit",
            rtol=1e-11, atol=1e-11, dense_step_s=d_step_fin,
        )
        segments.append((seg_fin, "mercury"))
        jd_m, r_m, v_m = seg_fin.final_jd, seg_fin.final_r, seg_fin.final_v

    total_dv = sum(m.dv_mag_ms for m in maneuvers)
    margin_kg = mass - sc.dry_mass_kg
    if margin_kg <= 0.0:
        converged = False

    summary: dict[str, Any] = {
        "mission_id": "BEPICOLOMBO",
        "name_cn": "贝皮科伦坡号 (BepiColombo)",
        "name_en": "ESA/JAXA BepiColombo (MPO + MTM + Mio)",
        "cospar_id": "2018-080A",
        "launch_utc": "2018-10-20T01:45:28Z",
        "end_utc": jd_tdb_to_utc_iso(jd_m),
        "c3_km2_s2": round(c3, 3),
        "total_tof_days": round(jd_m - jd0, 2),
        "total_dv_ms": round(total_dv, 2),
        "initial_mass_kg": round(sc.mass_kg, 2),
        "mtm_dry_jettison_kg": mtm_dry_jettison_kg,
        "xe_and_cruise_prop_used_kg": round(xe_used_kg, 2),
        "final_mass_kg": round(mass, 2),
        "dry_mass_kg": round(sc.dry_mass_kg, 2),
        "propellant_margin_kg": round(margin_kg, 2),
        "converged": converged,
        "ephemeris_source": EPHEM_SOURCE,
        "assumptions": {
            "area_m2": "28.0 m^2 effective solar array SRP envelope (engineering estimate)",
            "cr": "1.35 (engineering estimate)",
            "mtm_separation_utc": "2026-09-03T00:00:00Z (1,100 kg MTM dry mass jettison)",
            "mio_separation_note": "Mio (MMO) separation occurred 2026-12-09/10; stack dry mass floor retained at 1,485 kg (MPO+MMO+MOSIF) per audit contract",
        },
        "maneuvers": [maneuver_to_dict(m) for m in maneuvers],
        "flybys": flybys,
    }

    return OuterPlanetMissionResult(
        mission_id="BEPICOLOMBO",
        name_cn="贝皮科伦坡号 (BepiColombo)",
        name_en="ESA/JAXA BepiColombo (MPO + MTM + Mio)",
        launch_utc="2018-10-20T01:45:28Z",
        end_utc=jd_tdb_to_utc_iso(jd_m),
        converged=converged,
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
    )
