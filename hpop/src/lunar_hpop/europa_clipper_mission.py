"""Full-lifecycle 7D variable-mass N-body HPOP reconstruction for NASA Europa Clipper.

Reconstructs Europa Clipper (COSPAR 2024-182A) from SpaceX Falcon Heavy
Earth hyperbolic departure (2024-10-14, C3 ~40.66 km^2/s^2) through its 5.5-year
MEGA (Mars-Earth Gravity Assist) trajectory to Jupiter:
  - Mars Gravity Assist (MGA, 2025-03-01, ~884 km altitude)
  - Geocentric 8x8 Earth Gravity Assist (EGA, 2026-12-03, ~3,228 km altitude)
  - 6-hour 7D Finite-Burn Jupiter Orbit Insertion (JOI, 2030-04-11, 220 N = 8x27.5 N)
    into the ~199-day initial capture orbit (11.2 R_J perijove)
  - Full initial Jupiter capture orbit (Rev 0 through late Oct 2030)

All in full 8-planet JPL DE440s N-body HPOP (DOP853, rtol=1e-11).

Authoritative References:
  - Pappalardo, R. T. et al. (2024), "Science Overview of the Europa Clipper Mission",
    Space Science Reviews, DOI: 10.1007/s11214-024-01070-5
  - Cangahuala, L. A. et al. (2025), "Europa Clipper Mission Design, Mission Plan,
    and Navigation", Space Science Reviews 221:22, DOI: 10.1007/s11214-025-01140-2
  - NASA/JPL Europa Clipper Press Kit (Sept 2024)
  - NASA/JPL Horizons System: Europa Clipper (-159) MEGA Flight & Predicted Ephemeris
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np
from scipy.optimize import brentq, least_squares

from .constants import (
    G0_KM_S2,
    GM_EARTH,
    R_EARTH,
    R_JUPITER,
    R_MARS,
    SECONDS_PER_DAY,
)
from .ephemeris import DE440Ephemeris
from .forces import SpacecraftConfig
from .gravity import SphericalHarmonicsGravity
from .juno_mission import (
    _execute_main_engine_burn,
    _jup_period_days,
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


def _make_clipper_sc_config() -> SpacecraftConfig:
    """Official Europa Clipper spacecraft parameters (JPL Press Kit & Horizons -159)."""
    return SpacecraftConfig(
        mass_kg=5991.0,          # 3,241 kg dry + 2,750 kg MMH/MON-3 propellant (Horizons -159)
        dry_mass_kg=3241.0,      # Dry mass (Horizons -159 & JPL Press Kit)
        area_m2=102.0,           # Active solar array surface area (JPL Press Kit)
        cr=1.35,                 # Solar array reflectivity (engineering estimate)
        cd=2.2,                  # Drag coefficient (engineering estimate)
        isp_s=305.0,             # 27.5 N MMH/MON-3 bipropellant Isp (engineering estimate)
        main_thrust_n=220.0,     # 8 x 27.5 N simultaneous JOI cluster thrust (JPL Press Kit)
        tcm_thrust_n=55.0,       # 2 x 27.5 N bipropellant TCM pair (JPL Press Kit)
        tcm_isp_s=305.0,         # 27.5 N bipropellant Isp (engineering estimate)
        engine_name="8x 27.5 N Bipropellant Main Cluster (220 N, MMH/MON-3)",
    )


def run_europa_clipper_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> OuterPlanetMissionResult:
    """Reconstruct Europa Clipper full MEGA + JOI lifecycle (2024-10-14 -> 2030-10-28)."""
    sc = _make_clipper_sc_config()
    prop_e, prop_s = _make_voyager_propagators(ephem, earth_grav, moon_grav, sc)

    # Verified JPL Horizons (-159) Earth departure state at 2024-10-14T18:00 TDB
    jd0 = 2460598.25000000
    r0_e = np.array([-9137.52555963987, 29367.02068848296, 13837.84863673595], dtype=float)
    v0_e = np.array([-4.123781866274525, 5.583924136518487, 4.01400315721515], dtype=float)
    c3 = float(np.dot(v0_e, v0_e) - 2.0 * GM_EARTH / np.linalg.norm(r0_e))

    # Verified JPL Horizons (-159) encounter anchors
    jd_mga_start = 2460735.87500000    # 2025-03-01 09:00 TDB (~9h pre-MGA)
    r_mga_start_m = np.array([225021.8667051558, -223337.9989640068, -97593.069867476], dtype=float)
    jd_mga_ca = 2460736.25000000       # 2025-03-01 18:00 TDB (MGA CA, ~884 km alt)
    jd_mga_end = 2460736.62500000      # 2025-03-02 03:00 TDB (~9h post-MGA)
    r_mga_end_m = np.array([-190404.5949341576, 244331.1133808088, 125219.411351904], dtype=float)

    jd_ega_start = 2461377.91666667    # 2026-12-03 10:00 TDB (~10h pre-EGA)
    r_ega_start_geo = np.array([-133.9329778497545, -379386.9315973614, -216092.0166480189], dtype=float)
    jd_ega_end = 2461378.75000000      # 2026-12-04 06:00 TDB (~10h post-EGA)
    r_ega_end_geo = np.array([-167355.2010915487, 315128.6514120447, 212277.4665569404], dtype=float)

    jd_pre_joi_16d = 2462586.50000000  # 2030-03-26 00:00 TDB (16d pre-JOI)
    r_pre_joi_16d = np.array([-526509138.3816893, -570999391.4155226, -231267330.7407012], dtype=float)
    jd_joi_entry = 2462600.50000000    # 2030-04-09 00:00 TDB (2.33d pre-JOI, ballistic)
    r_joi_entry_j = np.array([2407269.128398431, -719810.3034688769, -183940.7544298616], dtype=float)
    jd_joi_ca = 2462602.83333333       # 2030-04-11 08:00 TDB (JOI perijove, 11.22 R_J)

    jd_sim_end = jd_joi_ca + 205.0     # Full ~199-day initial capture orbit (~Oct 2030)
    ephem.preload_helio_window(jd0 - 10.0, jd_sim_end + 15.0, dt_days=0.25)

    rm_ms, _ = ephem.mars_heliocentric_state(jd_mga_start)
    r_mga_start_h = rm_ms + r_mga_start_m
    rm_me, _ = ephem.mars_heliocentric_state(jd_mga_end)
    r_mga_end_h = rm_me + r_mga_end_m

    re_es, _ = ephem.earth_heliocentric_state(jd_ega_start)
    r_ega_start_h = re_es + r_ega_start_geo

    rj_en, _ = ephem.jupiter_heliocentric_state(jd_joi_entry)
    r_joi_entry_h = rj_en + r_joi_entry_j

    segments: list[tuple[PropagationSegment, str]] = []
    maneuvers: list[ManeuverRecord] = []
    mass = sc.mass_kg

    # 1. Earth Hyperbolic Departure (2 days geocentric 8x8 HPOP)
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

    # 2. Earth -> TCM-1 (2024-11-15) -> Mars Gravity Assist (2025-03-01, 884 km alt)
    jd_tcm1 = utc_to_jd_tdb("2024-11-15T00:00:00Z")
    seg_c0 = prop_s.propagate(
        jd_h, r_h, v_h, (jd_tcm1 - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="cruise_to_mars",
        rtol=1e-11, atol=1e-11, dense_step_s=1.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_c0, "sun"))
    jd_h, r_h, v_h = seg_c0.final_jd, seg_c0.final_r, seg_c0.final_v

    print("  [EUROPA_CLIPPER] Solving TCM-1 -> Mars GA entry ...", flush=True)
    tof_m_in = (jd_mga_start - jd_h) * SECONDS_PER_DAY
    sol_tcm1 = least_squares(
        lambda dv: (
            prop_s.propagate(
                jd_h, r_h, v_h + dv, tof_m_in,
                mass_kg=mass, phase="s_t1", rtol=1e-10, atol=1e-10, save_dense=False,
            ).final_r - r_mga_start_h
        ) / 1000.0,
        x0=np.zeros(3), bounds=(-0.10, 0.10), diff_step=1e-5, xtol=1e-10, ftol=1e-10, max_nfev=25,
    )
    seg_tcm1, rec_tcm1 = _execute_heliocentric_finite_tcm(
        prop_s, "TCM-1 (Mars Targeting)", "tcm_pre_mga",
        jd_h, r_h, v_h, mass, sol_tcm1.x, sc,
    )
    segments.append((seg_tcm1, "sun"))
    maneuvers.append(rec_tcm1)
    jd_h, r_h, v_h, mass = seg_tcm1.final_jd, seg_tcm1.final_r, seg_tcm1.final_v, seg_tcm1.final_mass
    print(f"    TCM-1 = {rec_tcm1.dv_mag_ms:.2f} m/s", flush=True)

    seg_to_mga = prop_s.propagate(
        jd_h, r_h, v_h, (jd_mga_start - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="cruise_to_mars",
        rtol=1e-11, atol=1e-11, dense_step_s=2.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_to_mga, "sun"))
    jd_h, r_h, v_h = seg_to_mga.final_jd, seg_to_mga.final_r, seg_to_mga.final_v

    # Pre-MGA B-Plane Trim across 18h Mars flyby
    print("  [EUROPA_CLIPPER] Solving Pre-MGA B-Plane Trim (~884 km Mars flyby) ...", flush=True)
    tof_mga = (jd_mga_end - jd_h) * SECONDS_PER_DAY
    jd_m0 = jd_h

    def _mars_guard(t_s: float, y: np.ndarray) -> float:
        rm, _ = ephem.mars_heliocentric_state(jd_m0 + t_s / SECONDS_PER_DAY)
        return float(np.linalg.norm(y[:3] - rm) - (R_MARS + 100.0))

    _mars_guard.terminal = True
    _mars_guard.direction = -1.0

    def _res_mga(dv: np.ndarray) -> np.ndarray:
        try:
            seg = prop_s.propagate(
                jd_m0, r_h, v_h + dv, tof_mga,
                mass_kg=mass, phase="s_mga", rtol=1e-9, atol=1e-9,
                method="RK45", events=[_mars_guard], save_dense=False,
            )
            if seg.final_jd < jd_mga_end - 1e-4:
                return np.full(3, 1e4)
            return (seg.final_r - r_mga_end_h) / 100.0
        except RuntimeError:
            return np.full(3, 1e4)

    sol_mga = least_squares(
        _res_mga, x0=np.zeros(3), bounds=(-0.05, 0.05),
        diff_step=1e-5, xtol=1e-9, ftol=1e-9, max_nfev=25,
    )
    seg_mga_trim, rec_mga_trim = _execute_heliocentric_finite_tcm(
        prop_s, "TCM-2 (Pre-Mars B-Plane Trim)", "tcm_mga_trim",
        jd_h, r_h, v_h, mass, sol_mga.x, sc,
    )
    segments.append((seg_mga_trim, "sun"))
    maneuvers.append(rec_mga_trim)
    jd_h, r_h, v_h, mass = seg_mga_trim.final_jd, seg_mga_trim.final_r, seg_mga_trim.final_v, seg_mga_trim.final_mass

    seg_mga = prop_s.propagate(
        jd_h, r_h, v_h, (jd_mga_end - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="mars_flyby",
        rtol=1e-11, atol=1e-11, dense_step_s=300.0,
    )
    segments.append((seg_mga, "sun"))
    jd_h, r_h, v_h = seg_mga.final_jd, seg_mga.final_r, seg_mga.final_v

    # 3. Mars -> Earth Cruise (21 months, with mid-course TCM) -> Earth GA (2026-12-03, 3,228 km alt)
    jd_tcm4 = utc_to_jd_tdb("2025-12-01T00:00:00Z")
    seg_m2e_a = prop_s.propagate(
        jd_h, r_h, v_h, (jd_tcm4 - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="mars_to_earth",
        rtol=1e-11, atol=1e-11, dense_step_s=3.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_m2e_a, "sun"))
    jd_h, r_h, v_h = seg_m2e_a.final_jd, seg_m2e_a.final_r, seg_m2e_a.final_v

    print("  [EUROPA_CLIPPER] Solving TCM-4 -> Earth GA entry ...", flush=True)
    tof_e_in = (jd_ega_start - jd_h) * SECONDS_PER_DAY
    sol_tcm4 = least_squares(
        lambda dv: (
            prop_s.propagate(
                jd_h, r_h, v_h + dv, tof_e_in,
                mass_kg=mass, phase="s_t4", rtol=1e-10, atol=1e-10, save_dense=False,
            ).final_r - r_ega_start_h
        ) / 1000.0,
        x0=np.zeros(3), bounds=(-0.15, 0.15), diff_step=1e-5, xtol=1e-10, ftol=1e-10, max_nfev=25,
    )
    seg_tcm4, rec_tcm4 = _execute_heliocentric_finite_tcm(
        prop_s, "TCM-4 (Mars-to-Earth Targeting)", "tcm_pre_ega",
        jd_h, r_h, v_h, mass, sol_tcm4.x, sc,
    )
    segments.append((seg_tcm4, "sun"))
    maneuvers.append(rec_tcm4)
    jd_h, r_h, v_h, mass = seg_tcm4.final_jd, seg_tcm4.final_r, seg_tcm4.final_v, seg_tcm4.final_mass
    print(f"    TCM-4 = {rec_tcm4.dv_mag_ms:.2f} m/s", flush=True)

    seg_to_ega = prop_s.propagate(
        jd_h, r_h, v_h, (jd_ega_start - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="mars_to_earth",
        rtol=1e-11, atol=1e-11, dense_step_s=3.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_to_ega, "sun"))
    jd_e = seg_to_ega.final_jd
    re_in, ve_in = ephem.earth_heliocentric_state(jd_e)
    r_geo = seg_to_ega.final_r - re_in
    v_geo = seg_to_ega.final_v - ve_in

    # Geocentric 8x8 EGA B-Plane Trim & 3,228 km Earth Gravity Assist
    print("  [EUROPA_CLIPPER] Solving Geocentric 8x8 EGA B-plane trim (~3,228 km flyby) ...", flush=True)
    tof_ega = (jd_ega_end - jd_e) * SECONDS_PER_DAY

    def _earth_guard(t_s: float, y: np.ndarray) -> float:
        return float(np.linalg.norm(y[:3]) - (R_EARTH + 200.0))

    _earth_guard.terminal = True
    _earth_guard.direction = -1.0

    def _res_ega(dv: np.ndarray) -> np.ndarray:
        try:
            seg = prop_e.propagate(
                jd_e, r_geo, v_geo + dv, tof_ega,
                mass_kg=mass, phase="s_ega", rtol=1e-9, atol=1e-9,
                method="RK45", events=[_earth_guard], save_dense=False,
            )
            if seg.final_jd < jd_ega_end - 1e-4:
                return np.full(3, 1e4)
            return (seg.final_r - r_ega_end_geo) / 100.0
        except RuntimeError:
            return np.full(3, 1e4)

    sol_ega = least_squares(
        _res_ega, x0=np.zeros(3), bounds=(-0.08, 0.08),
        diff_step=1e-5, xtol=1e-9, ftol=1e-9, max_nfev=25,
    )
    seg_e_tcm, rec_e_tcm = _execute_heliocentric_finite_tcm(
        prop_e, "TCM-6 (Pre-EGA B-Plane Trim)", "tcm_ega_trim",
        jd_e, r_geo, v_geo, mass, sol_ega.x, sc,
    )
    rec_e_tcm.frame = "EME2000"
    segments.append((seg_e_tcm, "earth"))
    maneuvers.append(rec_e_tcm)
    jd_e, r_geo, v_geo, mass = seg_e_tcm.final_jd, seg_e_tcm.final_r, seg_e_tcm.final_v, seg_e_tcm.final_mass

    seg_ega = prop_e.propagate(
        jd_e, r_geo, v_geo, (jd_ega_end - jd_e) * SECONDS_PER_DAY,
        mass_kg=mass, phase="earth_flyby",
        rtol=1e-11, atol=1e-11, dense_step_s=120.0,
    )
    segments.append((seg_ega, "earth"))
    e_d = np.linalg.norm(seg_ega.r_km, axis=1)
    idx_e = int(np.argmin(e_d))
    ega_fb = {
        "ca_utc": jd_tdb_to_utc_iso(float(seg_ega.jd_tdb[idx_e])),
        "r_min_km": round(float(e_d[idx_e]), 2),
        "alt_min_km": round(float(e_d[idx_e] - R_EARTH), 2),
        "r_min_radii": round(float(e_d[idx_e] / R_EARTH), 3),
        "v_rel_kms": round(float(np.linalg.norm(seg_ega.v_kms[idx_e])), 3),
    }
    print(f"    EGA Perigee: {ega_fb['ca_utc']}, alt={ega_fb['alt_min_km']} km, v={ega_fb['v_rel_kms']} km/s", flush=True)

    # Convert back to heliocentric ICRF
    jd_h = seg_ega.final_jd
    re_out, ve_out = ephem.earth_heliocentric_state(jd_h)
    r_h = seg_ega.final_r + re_out
    v_h = seg_ega.final_v + ve_out

    # 4. Post-EGA Cruise -> Jupiter Approach & 11.22 R_J JOI (2030-04-11)
    jd_tcm8 = utc_to_jd_tdb("2027-01-15T00:00:00Z")
    seg_pe = prop_s.propagate(
        jd_h, r_h, v_h, (jd_tcm8 - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="earth_to_jupiter",
        rtol=1e-11, atol=1e-11, dense_step_s=2.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_pe, "sun"))
    jd_h, r_h, v_h = seg_pe.final_jd, seg_pe.final_r, seg_pe.final_v

    print("  [EUROPA_CLIPPER] Solving TCM-8 -> Jupiter JOI approach (two-stage) ...", flush=True)
    dv_tcm8 = _solve_two_stage_tcm(
        prop_s, jd_h, r_h, v_h, mass,
        jd_stage1=jd_pre_joi_16d, r_stage1=r_pre_joi_16d,
        jd_stage2=jd_joi_entry, r_stage2=r_joi_entry_h,
        sc=sc, dv_bound_kms=0.15,
    )
    seg_tcm8, rec_tcm8 = _execute_heliocentric_finite_tcm(
        prop_s, "TCM-8 (Post-EGA Jupiter Targeting)", "tcm_post_ega",
        jd_h, r_h, v_h, mass, dv_tcm8, sc,
    )
    segments.append((seg_tcm8, "sun"))
    maneuvers.append(rec_tcm8)
    jd_h, r_h, v_h, mass = seg_tcm8.final_jd, seg_tcm8.final_r, seg_tcm8.final_v, seg_tcm8.final_mass
    print(f"    TCM-8 = {rec_tcm8.dv_mag_ms:.2f} m/s", flush=True)

    seg_e2j = prop_s.propagate(
        jd_h, r_h, v_h, (jd_pre_joi_16d - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="earth_to_jupiter",
        rtol=1e-11, atol=1e-11, dense_step_s=4.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_e2j, "sun"))
    jd_h, r_h, v_h = seg_e2j.final_jd, seg_e2j.final_r, seg_e2j.final_v

    # Probe exact perijove time around 2030-04-11
    seg_app_probe = prop_s.propagate(
        jd_h, r_h, v_h, (jd_joi_ca + 1.0 - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="jupiter_approach",
        rtol=1e-11, atol=1e-11, dense_step_s=1800.0,
    )
    jup_rs = np.array([ephem.jupiter_heliocentric_state(float(j))[0] for j in seg_app_probe.jd_tdb])
    d_jup = np.linalg.norm(seg_app_probe.r_km - jup_rs, axis=1)
    idx_pj = int(np.argmin(d_jup))
    jd_pj = float(seg_app_probe.jd_tdb[idx_pj])
    # Center the ~6.1-hour JOI finite burn around perijove (-3.05 h = -10980 s)
    jd_joi_start = jd_pj - 10980.0 / SECONDS_PER_DAY

    seg_app = prop_s.propagate(
        jd_h, r_h, v_h, (jd_joi_start - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="jupiter_approach",
        rtol=1e-11, atol=1e-11, dense_step_s=1800.0,
    )
    segments.append((seg_app, "sun"))
    jd_h, r_h, v_h = seg_app.final_jd, seg_app.final_r, seg_app.final_v

    # 5. Solve & Execute 7D Finite-Burn JOI (220 N cluster, ~6.1 h) into 198.7-day capture orbit
    print("  [EUROPA_CLIPPER] Solving 7D Finite-Burn JOI -> 198.7-day Jupiter capture orbit ...", flush=True)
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
            phase="joi_test", rtol=1e-10, atol=1e-10, dense_step_s=max(120.0, burn_s / 12.0),
        )
        rj_end, vj_end = ephem.jupiter_heliocentric_state(sb.final_jd)
        return _jup_period_days(sb.final_r - rj_end, sb.final_v - vj_end)

    target_period_d = 198.7
    dv_lo, dv_hi = 500.0, 1800.0
    for cand in np.linspace(500.0, 1800.0, 40):
        p = eval_joi_period(float(cand))
        if p < target_period_d:
            dv_hi = float(cand)
            break
        dv_lo = float(cand)
    dv_joi_ms = float(brentq(lambda x: eval_joi_period(x) - target_period_d, dv_lo, dv_hi, xtol=0.1))
    seg_joi, rec_joi = _execute_main_engine_burn(
        prop_s, "JOI (Jupiter Orbit Insertion, 8x27.5 N)", "joi_burn",
        jd_h, r_h, v_h, mass, (dv_joi_ms / 1000.0) * u_retro, sc,
    )
    segments.append((seg_joi, "sun"))
    maneuvers.append(rec_joi)
    jd_h, r_h, v_h, mass = seg_joi.final_jd, seg_joi.final_r, seg_joi.final_v, seg_joi.final_mass

    rj_post, vj_post = ephem.jupiter_heliocentric_state(jd_h)
    post_period_d = _jup_period_days(r_h - rj_post, v_h - vj_post)
    print(f"    JOI = {rec_joi.dv_mag_ms:.2f} m/s ({rec_joi.burn_duration_s/3600.0:.2f} h, "
          f"{rec_joi.propellant_used_kg:.1f} kg) -> T={post_period_d:.2f} d, mass={mass:.2f} kg", flush=True)

    # 6. Propagate 1 full ~199-day initial Jupiter capture orbit (Rev 0 through Oct 2030)
    for dt_d, step_s in [(4.0, 1800.0), (post_period_d - 8.0, 1.0 * SECONDS_PER_DAY), (4.0, 1800.0)]:
        seg_o = prop_s.propagate(
            jd_h, r_h, v_h, dt_d * SECONDS_PER_DAY,
            mass_kg=mass, phase="jupiter_capture_orbit_1",
            rtol=1e-11, atol=1e-11, dense_step_s=step_s,
        )
        segments.append((seg_o, "sun"))
        jd_h, r_h, v_h = seg_o.final_jd, seg_o.final_r, seg_o.final_v

    mga_fb = _measure_flyby_ca(segments, ephem.mars_heliocentric_state, R_MARS, jd_mga_ca)
    joi_fb = _measure_flyby_ca(segments, ephem.jupiter_heliocentric_state, R_JUPITER, jd_joi_ca)

    total_dv = sum(m.dv_mag_ms for m in maneuvers)
    summary: dict[str, Any] = {
        "mission_id": "EUROPA_CLIPPER",
        "name_cn": "欧罗巴快船",
        "name_en": "Europa Clipper",
        "cospar_id": "2024-182A",
        "launch_utc": "2024-10-14T16:06:00Z",
        "end_utc": jd_tdb_to_utc_iso(jd_h),
        "converged": bool(abs(post_period_d - target_period_d) < 3.0 and mass > sc.dry_mass_kg),
        "c3_km2_s2": round(c3, 2),
        "initial_mass_kg": sc.mass_kg,
        "dry_mass_kg": sc.dry_mass_kg,
        "final_mass_kg": round(mass, 2),
        "propellant_used_kg": round(sc.mass_kg - mass, 2),
        "propellant_margin_kg": round(mass - sc.dry_mass_kg, 2),
        "total_dv_ms": round(total_dv, 2),
        "joi_dv_ms": round(rec_joi.dv_mag_ms, 2),
        "joi_period_days": round(post_period_d, 2),
        "total_tof_days": round(jd_h - jd0, 2),
        "flybys": {
            "mars_mga": mga_fb,
            "earth_ega": ega_fb,
            "jupiter_joi": joi_fb,
        },
        "maneuvers": [maneuver_to_dict(m) for m in maneuvers],
    }

    return OuterPlanetMissionResult(
        mission_id="EUROPA_CLIPPER",
        name_cn="欧罗巴快船",
        name_en="Europa Clipper",
        launch_utc="2024-10-14T16:06:00Z",
        end_utc=jd_tdb_to_utc_iso(jd_h),
        converged=summary["converged"],
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
    )
