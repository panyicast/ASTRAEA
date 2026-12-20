"""Full-lifecycle 7D variable-mass N-body HPOP reconstruction for NASA Galileo.

Reconstructs Galileo (COSPAR 1989-084B) from Space Shuttle Atlantis (STS-34) / IUS-19
Earth hyperbolic departure (1989-10-19) through its 6.1-year VEEGA trajectory to Jupiter:
  - Venus Gravity Assist (VGA, 1990-02-10, ~16,000 km altitude)
  - Geocentric 8x8 Earth Gravity Assist 1 (EGA-1, 1990-12-08, ~960 km altitude)
  - 2-year resonant loop past 951 Gaspra (1991-10-29)
  - Geocentric 8x8 Earth Gravity Assist 2 (EGA-2, 1992-12-08, ~303 km altitude)
  - Jupiter Atmospheric Probe release (1995-07-13, -339 kg) & Orbiter Deflection Maneuver (ODM)
  - 7D Finite-Burn Jupiter Orbit Insertion (JOI, 1995-12-07, 400 N MBB RPM main engine)
    into the ~200-day initial capture orbit (4.00 R_J perijove)
  - Apojove Perijove Raise Maneuver (PRM, 1996-03-14, ~375 m/s) raising perijove to ~10.7 R_J

All in full 8-planet JPL DE440s N-body HPOP (DOP853, rtol=1e-11).

Authoritative References:
  - JPL DESCANSO Monograph Series 13, Ch. 4: Galileo Telecommunications & Mission Overview
  - Barber, T. J. et al. (1997), "Galileo Propulsion System Performance", AIAA 1997-2946
  - JPL TDA Progress Report 42-125 (1996), Galileo Jupiter Orbit Insertion & Probe Relay
  - Meltzer, M. (2007), "Mission to Jupiter: A History of the Galileo Project", NASA SP-4231
  - NASA/JPL Horizons System: Galileo (-77) Reconstructed Flight Ephemeris
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np
from scipy.optimize import brentq, least_squares

from .constants import (
    G0_KM_S2,
    GM_EARTH,
    GM_JUPITER,
    R_EARTH,
    R_JUPITER,
    R_VENUS,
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


def _make_galileo_sc_config() -> SpacecraftConfig:
    """Official Galileo spacecraft parameters (NASA SP-4231 & DESCANSO Ch. 4)."""
    return SpacecraftConfig(
        mass_kg=2562.0,          # Composite launch wet mass: 2,223 kg orbiter + 339 kg probe
        dry_mass_kg=1298.0,      # Orbiter dry mass after probe separation (kg)
        area_m2=14.0,            # 4.8 m HGA + dual-spin bus equivalent area (eng. estimate)
        cr=1.3,                  # Surface reflectivity (engineering estimate)
        cd=2.2,                  # Drag coefficient (engineering estimate)
        isp_s=308.0,             # MBB 400 N bipropellant RPM Isp (MMH/NTO, eng. estimate)
        main_thrust_n=400.0,     # MBB 400 N bipropellant main engine (NASA SP-4231)
        tcm_thrust_n=20.0,       # 2x 10 N bipropellant RCS thruster pair (NASA SP-4231)
        tcm_isp_s=280.0,         # Bipropellant 10 N RCS Isp (engineering estimate)
        engine_name="MBB 400 N Bipropellant Retro-Propulsion Module (RPM)",
    )


def _jupiter_periapsis_radii(r_rel: np.ndarray, v_rel: np.ndarray) -> float:
    r = float(np.linalg.norm(r_rel))
    v2 = float(np.dot(v_rel, v_rel))
    h = np.cross(r_rel, v_rel)
    e_vec = np.cross(v_rel, h) / GM_JUPITER - r_rel / r
    e = float(np.linalg.norm(e_vec))
    inv_a = 2.0 / r - v2 / GM_JUPITER
    if inv_a <= 0.0:
        return 0.0
    a = 1.0 / inv_a
    rp = a * (1.0 - e)
    return float(rp / R_JUPITER)


def run_galileo_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> OuterPlanetMissionResult:
    """Reconstruct Galileo full VEEGA + JOI + PRM lifecycle (1989-10-19 -> 1996-06-27)."""
    sc = _make_galileo_sc_config()
    prop_e, prop_s = _make_voyager_propagators(ephem, earth_grav, moon_grav, sc)

    # Verified JPL Horizons (-77) Earth departure state at 1989-10-19T04:00 TDB
    jd0 = 2447818.66666667
    r0_e = np.array([31809.04075189261, -66998.52279808132, 25823.82603774125], dtype=float)
    v0_e = np.array([2.867689561284734, -3.994875855811614, 1.179365839872471], dtype=float)
    c3 = float(np.dot(v0_e, v0_e) - 2.0 * GM_EARTH / np.linalg.norm(r0_e))

    # Verified JPL Horizons (-77) encounter anchors
    jd_vga_start = 2447932.41666667    # 1990-02-09 22:00 TDB (~8h pre-VGA)
    r_vga_start_v = np.array([-116720.2024626555, 105073.3291703601, 112455.0477231281], dtype=float)
    jd_vga_ca = 2447932.75000000       # 1990-02-10 06:00 TDB (VGA CA, ~16,123 km alt)
    jd_vga_end = 2447933.08333333      # 1990-02-10 14:00 TDB (~8h post-VGA)
    r_vga_end_v = np.array([90661.382086034, -143790.0888888786, -92129.95418375309], dtype=float)

    jd_ega1_start = 2448234.00000000   # 1990-12-08 12:00 TDB (~8.5h pre-EGA1)
    r_ega1_start_geo = np.array([24767.4450588919, 281921.2267583179, 69176.00627732008], dtype=float)
    jd_ega1_end = 2448234.75000000     # 1990-12-09 06:00 TDB (~9.5h post-EGA1)
    r_ega1_end_geo = np.array([-196152.5239898238, -177940.007861208, -176070.2492795012], dtype=float)

    jd_ega2_start = 2448964.75000000   # 1992-12-08 06:00 TDB (~9h pre-EGA2)
    r_ega2_start_geo = np.array([204691.9345384249, 155979.8792902353, 170059.0953400056], dtype=float)
    jd_ega2_end = 2448965.50000000     # 1992-12-09 00:00 TDB (~9h post-EGA2)
    r_ega2_end_geo = np.array([-294694.1508691541, 21487.61666670165, -31837.42710216396], dtype=float)

    jd_pre_joi_16d = 2450043.50000000  # 1995-11-22 00:00 TDB (16d pre-JOI)
    r_pre_joi_16d = np.array([-64986114.58615441, -723840477.712772, -309455878.6737106], dtype=float)
    jd_joi_ca = 2450059.41666667       # 1995-12-07 22:00 TDB (JOI periapsis, 4.00 R_J)
    jd_joi_anchor = 2450059.50000000   # 1995-12-08 00:00 TDB
    r_joi_anchor = np.array([-59806863.66007546, -724226827.8664504, -308962262.371875], dtype=float)

    jd_sim_end = jd_joi_ca + 205.0     # Through full ~200-day initial capture orbit & PRM (~Jun 1996)
    ephem.preload_helio_window(jd0 - 10.0, jd_sim_end + 15.0, dt_days=0.25)

    # Convert planetary-centered anchors to heliocentric ICRF
    rv_vs, _ = ephem.venus_heliocentric_state(jd_vga_start)
    r_vga_start_h = rv_vs + r_vga_start_v
    rv_ve, _ = ephem.venus_heliocentric_state(jd_vga_end)
    r_vga_end_h = rv_ve + r_vga_end_v

    re_e1s, _ = ephem.earth_heliocentric_state(jd_ega1_start)
    r_ega1_start_h = re_e1s + r_ega1_start_geo
    re_e2s, _ = ephem.earth_heliocentric_state(jd_ega2_start)
    r_ega2_start_h = re_e2s + r_ega2_start_geo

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

    # 2. Cruise to TCM-1 (1989-11-09) -> Target Venus Gravity Assist entry (1990-02-09)
    jd_tcm1 = utc_to_jd_tdb("1989-11-09T00:00:00Z")
    seg_c0 = prop_s.propagate(
        jd_h, r_h, v_h, (jd_tcm1 - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="cruise_to_venus",
        rtol=1e-11, atol=1e-11, dense_step_s=1.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_c0, "sun"))
    jd_h, r_h, v_h = seg_c0.final_jd, seg_c0.final_r, seg_c0.final_v

    print("  [GALILEO] Solving TCM-1 -> Venus GA entry ...", flush=True)
    tof_v_in = (jd_vga_start - jd_h) * SECONDS_PER_DAY
    sol_tcm1 = least_squares(
        lambda dv: (
            prop_s.propagate(
                jd_h, r_h, v_h + dv, tof_v_in,
                mass_kg=mass, phase="s_t1", rtol=1e-10, atol=1e-10, save_dense=False,
            ).final_r - r_vga_start_h
        ) / 1000.0,
        x0=np.zeros(3), bounds=(-0.10, 0.10), diff_step=1e-5, xtol=1e-10, ftol=1e-10, max_nfev=25,
    )
    seg_tcm1, rec_tcm1 = _execute_heliocentric_finite_tcm(
        prop_s, "TCM-1 (Venus Targeting)", "tcm_pre_vga",
        jd_h, r_h, v_h, mass, sol_tcm1.x, sc,
    )
    segments.append((seg_tcm1, "sun"))
    maneuvers.append(rec_tcm1)
    jd_h, r_h, v_h, mass = seg_tcm1.final_jd, seg_tcm1.final_r, seg_tcm1.final_v, seg_tcm1.final_mass
    print(f"    TCM-1 = {rec_tcm1.dv_mag_ms:.2f} m/s", flush=True)

    seg_to_vga = prop_s.propagate(
        jd_h, r_h, v_h, (jd_vga_start - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="cruise_to_venus",
        rtol=1e-11, atol=1e-11, dense_step_s=2.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_to_vga, "sun"))
    jd_h, r_h, v_h = seg_to_vga.final_jd, seg_to_vga.final_r, seg_to_vga.final_v

    # Pre-VGA B-plane trim across 16h Venus flyby
    print("  [GALILEO] Solving Pre-VGA B-Plane Trim (~16,000 km Venus flyby) ...", flush=True)
    tof_vga = (jd_vga_end - jd_h) * SECONDS_PER_DAY
    jd_v0 = jd_h

    def _venus_guard(t_s: float, y: np.ndarray) -> float:
        rv, _ = ephem.venus_heliocentric_state(jd_v0 + t_s / SECONDS_PER_DAY)
        return float(np.linalg.norm(y[:3] - rv) - (R_VENUS + 100.0))

    _venus_guard.terminal = True
    _venus_guard.direction = -1.0

    def _res_vga(dv: np.ndarray) -> np.ndarray:
        try:
            seg = prop_s.propagate(
                jd_v0, r_h, v_h + dv, tof_vga,
                mass_kg=mass, phase="s_vga", rtol=1e-9, atol=1e-9,
                method="RK45", events=[_venus_guard], save_dense=False,
            )
            if seg.final_jd < jd_vga_end - 1e-4:
                return np.full(3, 1e4)
            return (seg.final_r - r_vga_end_h) / 100.0
        except RuntimeError:
            return np.full(3, 1e4)

    sol_vga = least_squares(
        _res_vga, x0=np.zeros(3), bounds=(-0.12, 0.12),
        diff_step=1e-5, xtol=1e-9, ftol=1e-9, max_nfev=35,
    )
    seg_vga_trim, rec_vga_trim = _execute_main_engine_burn(
        prop_s, "TCM-2 (Pre-Venus B-Plane Trim)", "tcm_vga_trim",
        jd_h, r_h, v_h, mass, sol_vga.x, sc,
    )
    segments.append((seg_vga_trim, "sun"))
    maneuvers.append(rec_vga_trim)
    jd_h, r_h, v_h, mass = seg_vga_trim.final_jd, seg_vga_trim.final_r, seg_vga_trim.final_v, seg_vga_trim.final_mass

    seg_vga = prop_s.propagate(
        jd_h, r_h, v_h, (jd_vga_end - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="venus_flyby",
        rtol=1e-11, atol=1e-11, dense_step_s=300.0,
    )
    segments.append((seg_vga, "sun"))
    jd_h, r_h, v_h = seg_vga.final_jd, seg_vga.final_r, seg_vga.final_v

    # 3. Venus -> TCM-4 (1990-04-12, ~35 m/s) -> Earth Gravity Assist 1 (1990-12-08)
    jd_tcm4 = utc_to_jd_tdb("1990-04-12T00:00:00Z")
    seg_v2e1a = prop_s.propagate(
        jd_h, r_h, v_h, (jd_tcm4 - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="venus_to_earth1",
        rtol=1e-11, atol=1e-11, dense_step_s=2.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_v2e1a, "sun"))
    jd_h, r_h, v_h = seg_v2e1a.final_jd, seg_v2e1a.final_r, seg_v2e1a.final_v

    print("  [GALILEO] Solving TCM-4 -> EGA-1 entry ...", flush=True)
    tof_e1_in = (jd_ega1_start - jd_h) * SECONDS_PER_DAY
    sol_tcm4 = least_squares(
        lambda dv: (
            prop_s.propagate(
                jd_h, r_h, v_h + dv, tof_e1_in,
                mass_kg=mass, phase="s_t4", rtol=1e-10, atol=1e-10, save_dense=False,
            ).final_r - r_ega1_start_h
        ) / 1000.0,
        x0=np.zeros(3), bounds=(-0.15, 0.15), diff_step=1e-5, xtol=1e-10, ftol=1e-10, max_nfev=25,
    )
    seg_tcm4, rec_tcm4 = _execute_heliocentric_finite_tcm(
        prop_s, "TCM-4 (Venus-to-Earth-1 Targeting)", "tcm_pre_ega1",
        jd_h, r_h, v_h, mass, sol_tcm4.x, sc,
    )
    segments.append((seg_tcm4, "sun"))
    maneuvers.append(rec_tcm4)
    jd_h, r_h, v_h, mass = seg_tcm4.final_jd, seg_tcm4.final_r, seg_tcm4.final_v, seg_tcm4.final_mass
    print(f"    TCM-4 = {rec_tcm4.dv_mag_ms:.2f} m/s", flush=True)

    seg_to_ega1 = prop_s.propagate(
        jd_h, r_h, v_h, (jd_ega1_start - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="venus_to_earth1",
        rtol=1e-11, atol=1e-11, dense_step_s=2.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_to_ega1, "sun"))
    jd_e1 = seg_to_ega1.final_jd
    re1_in, ve1_in = ephem.earth_heliocentric_state(jd_e1)
    r_geo1 = seg_to_ega1.final_r - re1_in
    v_geo1 = seg_to_ega1.final_v - ve1_in

    # Geocentric 8x8 EGA-1 B-Plane Trim & Flyby (~960 km alt)
    print("  [GALILEO] Solving Geocentric 8x8 EGA-1 B-plane trim (~960 km flyby) ...", flush=True)
    tof_ega1 = (jd_ega1_end - jd_e1) * SECONDS_PER_DAY

    def _earth_guard_e1(t_s: float, y: np.ndarray) -> float:
        return float(np.linalg.norm(y[:3]) - (R_EARTH + 150.0))

    _earth_guard_e1.terminal = True
    _earth_guard_e1.direction = -1.0

    def _res_ega1(dv: np.ndarray) -> np.ndarray:
        try:
            seg = prop_e.propagate(
                jd_e1, r_geo1, v_geo1 + dv, tof_ega1,
                mass_kg=mass, phase="s_e1", rtol=1e-9, atol=1e-9,
                method="RK45", events=[_earth_guard_e1], save_dense=False,
            )
            if seg.final_jd < jd_ega1_end - 1e-4:
                return np.full(3, 1e4)
            return (seg.final_r - r_ega1_end_geo) / 100.0
        except RuntimeError:
            return np.full(3, 1e4)

    sol_ega1 = least_squares(
        _res_ega1, x0=np.zeros(3), bounds=(-0.15, 0.15),
        diff_step=1e-5, xtol=1e-9, ftol=1e-9, max_nfev=35,
    )
    seg_e1_tcm, rec_e1_tcm = _execute_main_engine_burn(
        prop_e, "TCM-8 (Pre-EGA-1 B-Plane Trim)", "tcm_ega1_trim",
        jd_e1, r_geo1, v_geo1, mass, sol_ega1.x, sc,
    )
    rec_e1_tcm.frame = "EME2000"
    segments.append((seg_e1_tcm, "earth"))
    maneuvers.append(rec_e1_tcm)
    jd_e1, r_geo1, v_geo1, mass = seg_e1_tcm.final_jd, seg_e1_tcm.final_r, seg_e1_tcm.final_v, seg_e1_tcm.final_mass

    seg_ega1 = prop_e.propagate(
        jd_e1, r_geo1, v_geo1, (jd_ega1_end - jd_e1) * SECONDS_PER_DAY,
        mass_kg=mass, phase="earth_flyby_1",
        rtol=1e-11, atol=1e-11, dense_step_s=120.0,
    )
    segments.append((seg_ega1, "earth"))
    e1_d = np.linalg.norm(seg_ega1.r_km, axis=1)
    idx_e1 = int(np.argmin(e1_d))
    ega1_fb = {
        "ca_utc": jd_tdb_to_utc_iso(float(seg_ega1.jd_tdb[idx_e1])),
        "r_min_km": round(float(e1_d[idx_e1]), 2),
        "alt_min_km": round(float(e1_d[idx_e1] - R_EARTH), 2),
        "r_min_radii": round(float(e1_d[idx_e1] / R_EARTH), 3),
        "v_rel_kms": round(float(np.linalg.norm(seg_ega1.v_kms[idx_e1])), 3),
    }
    print(f"    EGA-1 Perigee: {ega1_fb['ca_utc']}, alt={ega1_fb['alt_min_km']} km, v={ega1_fb['v_rel_kms']} km/s", flush=True)

    # Convert back to heliocentric ICRF
    jd_h = seg_ega1.final_jd
    re1_out, ve1_out = ephem.earth_heliocentric_state(jd_h)
    r_h = seg_ega1.final_r + re1_out
    v_h = seg_ega1.final_v + ve1_out

    # 4. 2-Year Resonant Loop (EGA-1 -> 951 Gaspra -> EGA-2) via verified Gaspra waypoint (1991-10-30)
    jd_gaspra = 2448559.50000000
    r_gaspra_h = np.array([76098038.26615433, -298742468.4194019, -116693797.0050339], dtype=float)
    jd_tcm10 = utc_to_jd_tdb("1991-01-05T00:00:00Z")
    seg_e1_to_g = prop_s.propagate(
        jd_h, r_h, v_h, (jd_tcm10 - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="earth1_to_earth2_loop",
        rtol=1e-11, atol=1e-11, dense_step_s=2.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_e1_to_g, "sun"))
    jd_h, r_h, v_h = seg_e1_to_g.final_jd, seg_e1_to_g.final_r, seg_e1_to_g.final_v

    print("  [GALILEO] Solving TCM-10 (Post-EGA-1) -> 951 Gaspra encounter (1991-10-30) ...", flush=True)
    tof_gaspra = (jd_gaspra - jd_h) * SECONDS_PER_DAY
    sol_tcm10 = least_squares(
        lambda dv: (
            prop_s.propagate(
                jd_h, r_h, v_h + dv, tof_gaspra,
                mass_kg=mass, phase="s_t10", rtol=1e-10, atol=1e-10, save_dense=False,
            ).final_r - r_gaspra_h
        ) / 1000.0,
        x0=np.zeros(3), bounds=(-0.15, 0.15), diff_step=1e-5, xtol=1e-10, ftol=1e-10, max_nfev=25,
    )
    seg_tcm10, rec_tcm10 = _execute_heliocentric_finite_tcm(
        prop_s, "TCM-10 (Post-EGA-1 Gaspra Targeting)", "tcm_pre_ega2",
        jd_h, r_h, v_h, mass, sol_tcm10.x, sc,
    )
    segments.append((seg_tcm10, "sun"))
    maneuvers.append(rec_tcm10)
    jd_h, r_h, v_h, mass = seg_tcm10.final_jd, seg_tcm10.final_r, seg_tcm10.final_v, seg_tcm10.final_mass
    print(f"    TCM-10 = {rec_tcm10.dv_mag_ms:.2f} m/s", flush=True)

    seg_to_gaspra = prop_s.propagate(
        jd_h, r_h, v_h, (jd_gaspra - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="earth1_to_earth2_loop",
        rtol=1e-11, atol=1e-11, dense_step_s=3.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_to_gaspra, "sun"))
    jd_h, r_h, v_h = seg_to_gaspra.final_jd, seg_to_gaspra.final_r, seg_to_gaspra.final_v

    print("  [GALILEO] Solving TCM-14 (Post-Gaspra Aphelion) -> EGA-2 entry ...", flush=True)
    tof_e2_in = (jd_ega2_start - jd_h) * SECONDS_PER_DAY
    sol_tcm14 = least_squares(
        lambda dv: (
            prop_s.propagate(
                jd_h, r_h, v_h + dv, tof_e2_in,
                mass_kg=mass, phase="s_t14", rtol=1e-10, atol=1e-10, save_dense=False,
            ).final_r - r_ega2_start_h
        ) / 1000.0,
        x0=np.zeros(3), bounds=(-0.15, 0.15), diff_step=1e-5, xtol=1e-10, ftol=1e-10, max_nfev=25,
    )
    seg_tcm14, rec_tcm14 = _execute_heliocentric_finite_tcm(
        prop_s, "TCM-14 (Post-Gaspra EGA-2 Targeting)", "tcm_pre_ega2",
        jd_h, r_h, v_h, mass, sol_tcm14.x, sc,
    )
    segments.append((seg_tcm14, "sun"))
    maneuvers.append(rec_tcm14)
    jd_h, r_h, v_h, mass = seg_tcm14.final_jd, seg_tcm14.final_r, seg_tcm14.final_v, seg_tcm14.final_mass
    print(f"    TCM-14 = {rec_tcm14.dv_mag_ms:.2f} m/s", flush=True)

    # Pre-EGA-2 approach trim (1992-11-20, 18d pre-EGA2) to remove finite-burn drift
    jd_tcm16 = utc_to_jd_tdb("1992-11-20T00:00:00Z")
    seg_to_tcm16 = prop_s.propagate(
        jd_h, r_h, v_h, (jd_tcm16 - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="earth1_to_earth2_loop",
        rtol=1e-11, atol=1e-11, dense_step_s=3.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_to_tcm16, "sun"))
    jd_h, r_h, v_h = seg_to_tcm16.final_jd, seg_to_tcm16.final_r, seg_to_tcm16.final_v

    tof_e2_app = (jd_ega2_start - jd_h) * SECONDS_PER_DAY
    sol_tcm16 = least_squares(
        lambda dv: (
            prop_s.propagate(
                jd_h, r_h, v_h + dv, tof_e2_app,
                mass_kg=mass, phase="s_t16", rtol=1e-10, atol=1e-10, save_dense=False,
            ).final_r - r_ega2_start_h
        ) / 100.0,
        x0=np.zeros(3), bounds=(-0.10, 0.10), diff_step=1e-5, xtol=1e-10, ftol=1e-10, max_nfev=25,
    )
    seg_tcm16, rec_tcm16 = _execute_heliocentric_finite_tcm(
        prop_s, "TCM-16 (Pre-EGA-2 Approach Trim)", "tcm_pre_ega2",
        jd_h, r_h, v_h, mass, sol_tcm16.x, sc,
    )
    segments.append((seg_tcm16, "sun"))
    maneuvers.append(rec_tcm16)
    jd_h, r_h, v_h, mass = seg_tcm16.final_jd, seg_tcm16.final_r, seg_tcm16.final_v, seg_tcm16.final_mass
    print(f"    TCM-16 = {rec_tcm16.dv_mag_ms:.2f} m/s", flush=True)

    seg_to_ega2 = prop_s.propagate(
        jd_h, r_h, v_h, (jd_ega2_start - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="earth1_to_earth2_loop",
        rtol=1e-11, atol=1e-11, dense_step_s=1.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_to_ega2, "sun"))
    jd_e2 = seg_to_ega2.final_jd
    re2_in, ve2_in = ephem.earth_heliocentric_state(jd_e2)
    r_geo2 = seg_to_ega2.final_r - re2_in
    v_geo2 = seg_to_ega2.final_v - ve2_in

    # Geocentric 8x8 EGA-2 B-Plane Trim & Ultra-Low 303 km Flyby
    print("  [GALILEO] Solving Geocentric 8x8 EGA-2 B-plane trim (~303 km flyby) ...", flush=True)
    tof_ega2 = (jd_ega2_end - jd_e2) * SECONDS_PER_DAY

    def _earth_guard_e2(t_s: float, y: np.ndarray) -> float:
        return float(np.linalg.norm(y[:3]) - (R_EARTH + 100.0))

    _earth_guard_e2.terminal = True
    _earth_guard_e2.direction = -1.0

    def _res_ega2(dv: np.ndarray) -> np.ndarray:
        try:
            seg = prop_e.propagate(
                jd_e2, r_geo2, v_geo2 + dv, tof_ega2,
                mass_kg=mass, phase="s_e2", rtol=1e-9, atol=1e-9,
                method="RK45", events=[_earth_guard_e2], save_dense=False,
            )
            if seg.final_jd < jd_ega2_end - 1e-4:
                return np.full(3, 1e4)
            return (seg.final_r - r_ega2_end_geo) / 100.0
        except RuntimeError:
            return np.full(3, 1e4)

    sol_ega2 = least_squares(
        _res_ega2, x0=np.zeros(3), bounds=(-0.25, 0.25),
        diff_step=1e-5, xtol=1e-9, ftol=1e-9, max_nfev=35,
    )
    seg_e2_tcm, rec_e2_tcm = _execute_main_engine_burn(
        prop_e, "TCM-17 (Pre-EGA-2 B-Plane Trim)", "tcm_ega2_trim",
        jd_e2, r_geo2, v_geo2, mass, sol_ega2.x, sc,
    )
    rec_e2_tcm.frame = "EME2000"
    segments.append((seg_e2_tcm, "earth"))
    maneuvers.append(rec_e2_tcm)
    jd_e2, r_geo2, v_geo2, mass = seg_e2_tcm.final_jd, seg_e2_tcm.final_r, seg_e2_tcm.final_v, seg_e2_tcm.final_mass
    print(f"    TCM-17 = {rec_e2_tcm.dv_mag_ms:.2f} m/s (res={float(np.linalg.norm(sol_ega2.fun))*100:.2f} km)", flush=True)

    seg_ega2 = prop_e.propagate(
        jd_e2, r_geo2, v_geo2, (jd_ega2_end - jd_e2) * SECONDS_PER_DAY,
        mass_kg=mass, phase="earth_flyby_2",
        rtol=1e-11, atol=1e-11, dense_step_s=120.0,
    )
    segments.append((seg_ega2, "earth"))
    e2_d = np.linalg.norm(seg_ega2.r_km, axis=1)
    idx_e2 = int(np.argmin(e2_d))
    ega2_fb = {
        "ca_utc": jd_tdb_to_utc_iso(float(seg_ega2.jd_tdb[idx_e2])),
        "r_min_km": round(float(e2_d[idx_e2]), 2),
        "alt_min_km": round(float(e2_d[idx_e2] - R_EARTH), 2),
        "r_min_radii": round(float(e2_d[idx_e2] / R_EARTH), 3),
        "v_rel_kms": round(float(np.linalg.norm(seg_ega2.v_kms[idx_e2])), 3),
    }
    print(f"    EGA-2 Perigee: {ega2_fb['ca_utc']}, alt={ega2_fb['alt_min_km']} km, v={ega2_fb['v_rel_kms']} km/s", flush=True)

    # Convert back to heliocentric ICRF
    jd_h = seg_ega2.final_jd
    re2_out, ve2_out = ephem.earth_heliocentric_state(jd_h)
    r_h = seg_ega2.final_r + re2_out
    v_h = seg_ega2.final_v + ve2_out

    # 5. Post-EGA2 Cruise -> Probe Release (1995-07-13, -339 kg) -> ODM (1995-07-27) -> Jupiter JOI
    jd_tcm19 = utc_to_jd_tdb("1993-01-15T00:00:00Z")
    seg_pe2 = prop_s.propagate(
        jd_h, r_h, v_h, (jd_tcm19 - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="earth2_to_jupiter",
        rtol=1e-11, atol=1e-11, dense_step_s=2.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_pe2, "sun"))
    jd_h, r_h, v_h = seg_pe2.final_jd, seg_pe2.final_r, seg_pe2.final_v

    print("  [GALILEO] Solving TCM-19 -> Jupiter approach (two-stage) ...", flush=True)
    dv_tcm19 = _solve_two_stage_tcm(
        prop_s, jd_h, r_h, v_h, mass,
        jd_stage1=jd_pre_joi_16d, r_stage1=r_pre_joi_16d,
        jd_stage2=jd_joi_anchor, r_stage2=r_joi_anchor,
        sc=sc, dv_bound_kms=0.15,
    )
    seg_tcm19, rec_tcm19 = _execute_heliocentric_finite_tcm(
        prop_s, "TCM-19 (Post-EGA-2 Jupiter Targeting)", "tcm_post_ega2",
        jd_h, r_h, v_h, mass, dv_tcm19, sc,
    )
    segments.append((seg_tcm19, "sun"))
    maneuvers.append(rec_tcm19)
    jd_h, r_h, v_h, mass = seg_tcm19.final_jd, seg_tcm19.final_r, seg_tcm19.final_v, seg_tcm19.final_mass
    print(f"    TCM-19 = {rec_tcm19.dv_mag_ms:.2f} m/s", flush=True)

    # Coast to Atmospheric Probe Release (1995-07-13)
    jd_probe_sep = utc_to_jd_tdb("1995-07-13T05:30:00Z")
    seg_to_probe = prop_s.propagate(
        jd_h, r_h, v_h, (jd_probe_sep - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="earth2_to_jupiter",
        rtol=1e-11, atol=1e-11, dense_step_s=4.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_to_probe, "sun"))
    jd_h, r_h, v_h = seg_to_probe.final_jd, seg_to_probe.final_r, seg_to_probe.final_v

    # Atmospheric Probe separation (-339 kg dry probe mass)
    mass -= 339.0
    print(f"  [GALILEO] Atmospheric Probe released (1995-07-13): orbiter mass -> {mass:.2f} kg", flush=True)

    # Coast to ODM (1995-07-27) -> Fine target Jupiter perijove
    jd_odm = utc_to_jd_tdb("1995-07-27T00:00:00Z")
    seg_to_odm = prop_s.propagate(
        jd_h, r_h, v_h, (jd_odm - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="jupiter_approach",
        rtol=1e-11, atol=1e-11, dense_step_s=2.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_to_odm, "sun"))
    jd_h, r_h, v_h = seg_to_odm.final_jd, seg_to_odm.final_r, seg_to_odm.final_v

    print("  [GALILEO] Solving ODM -> Jupiter JOI Perijove (4.00 R_J) ...", flush=True)
    dv_odm = _solve_two_stage_tcm(
        prop_s, jd_h, r_h, v_h, mass,
        jd_stage1=jd_pre_joi_16d, r_stage1=r_pre_joi_16d,
        jd_stage2=jd_joi_anchor, r_stage2=r_joi_anchor,
        sc=sc, dv_bound_kms=0.10,
    )
    seg_odm, rec_odm = _execute_heliocentric_finite_tcm(
        prop_s, "ODM (Orbiter Deflection & Perijove Trim)", "odm_burn",
        jd_h, r_h, v_h, mass, dv_odm, sc,
    )
    segments.append((seg_odm, "sun"))
    maneuvers.append(rec_odm)
    jd_h, r_h, v_h, mass = seg_odm.final_jd, seg_odm.final_r, seg_odm.final_v, seg_odm.final_mass
    print(f"    ODM = {rec_odm.dv_mag_ms:.2f} m/s", flush=True)

    # Approach to Jupiter perijove
    seg_app_probe = prop_s.propagate(
        jd_h, r_h, v_h, (jd_joi_ca + 0.5 - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="jupiter_approach",
        rtol=1e-11, atol=1e-11, dense_step_s=1800.0,
    )
    jup_rs = np.array([ephem.jupiter_heliocentric_state(float(j))[0] for j in seg_app_probe.jd_tdb])
    d_jup = np.linalg.norm(seg_app_probe.r_km - jup_rs, axis=1)
    idx_pj = int(np.argmin(d_jup))
    jd_pj = float(seg_app_probe.jd_tdb[idx_pj])
    # Center the ~49-minute JOI burn around perijove (-24.5 min)
    jd_joi_start = jd_pj - 1470.0 / SECONDS_PER_DAY

    seg_app = prop_s.propagate(
        jd_h, r_h, v_h, (jd_joi_start - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="jupiter_approach",
        rtol=1e-11, atol=1e-11, dense_step_s=2.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_app, "sun"))
    jd_h, r_h, v_h = seg_app.final_jd, seg_app.final_r, seg_app.final_v

    # 6. Solve & Execute 7D Finite-Burn Jupiter Orbit Insertion (JOI, 1995-12-07) into 200-day capture orbit
    print("  [GALILEO] Solving 7D Finite-Burn JOI -> 200-day Jupiter capture orbit ...", flush=True)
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
            phase="joi_test", rtol=1e-10, atol=1e-10, dense_step_s=max(60.0, burn_s / 8.0),
        )
        rj_end, vj_end = ephem.jupiter_heliocentric_state(sb.final_jd)
        return _jup_period_days(sb.final_r - rj_end, sb.final_v - vj_end)

    target_period_d = 200.0
    dv_lo, dv_hi = 400.0, 1400.0
    for cand in np.linspace(400.0, 1400.0, 41):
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
    rp_post_rj = _jupiter_periapsis_radii(r_rel_post, v_rel_post)
    print(f"    JOI = {rec_joi.dv_mag_ms:.2f} m/s ({rec_joi.burn_duration_s/60.0:.1f} min, "
          f"{rec_joi.propellant_used_kg:.1f} kg) -> T={post_period_d:.2f} d, rp={rp_post_rj:.2f} R_J", flush=True)

    # 7. Propagate to Apojove (1996-03-14) -> Perijove Raise Maneuver (PRM, ~375 m/s) -> Ganymede-1 (1996-06-27)
    jd_prm = utc_to_jd_tdb("1996-03-14T18:00:00Z")
    seg_to_apojove = prop_s.propagate(
        jd_h, r_h, v_h, (jd_prm - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="jupiter_capture_orbit_1",
        rtol=1e-11, atol=1e-11, dense_step_s=1.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_to_apojove, "sun"))
    jd_h, r_h, v_h = seg_to_apojove.final_jd, seg_to_apojove.final_r, seg_to_apojove.final_v

    print("  [GALILEO] Solving 7D Finite-Burn PRM (1996-03-14) -> raise perijove to 10.7 R_J ...", flush=True)
    rj_apo, vj_apo = ephem.jupiter_heliocentric_state(jd_h)
    v_rel_apo = v_h - vj_apo
    u_pro = v_rel_apo / np.linalg.norm(v_rel_apo)

    def eval_prm_rp(dv_ms: float) -> float:
        dv_kms = dv_ms / 1000.0
        burn_s = mass * (1.0 - math.exp(-dv_kms / ve_kms)) / mdot
        sb = prop_s.propagate_finite_burn(
            jd_h, r_h, v_h, mass,
            thrust_n=sc.main_thrust_n, isp_s=sc.isp_s, burn_sec=burn_s,
            attitude_law="INERTIAL_VEC", dir_vec=u_pro,
            phase="prm_test", rtol=1e-10, atol=1e-10, dense_step_s=max(60.0, burn_s / 8.0),
        )
        rj_e, vj_e = ephem.jupiter_heliocentric_state(sb.final_jd)
        return _jupiter_periapsis_radii(sb.final_r - rj_e, sb.final_v - vj_e)

    target_rp_rj = 10.7
    prm_lo, prm_hi = 150.0, 550.0
    for cand in np.linspace(150.0, 550.0, 21):
        if eval_prm_rp(float(cand)) >= target_rp_rj:
            prm_hi = float(cand)
            break
        prm_lo = float(cand)
    dv_prm_ms = float(brentq(lambda x: eval_prm_rp(x) - target_rp_rj, prm_lo, prm_hi, xtol=0.1))
    seg_prm, rec_prm = _execute_main_engine_burn(
        prop_s, "PRM (Perijove Raise Maneuver)", "prm_burn",
        jd_h, r_h, v_h, mass, (dv_prm_ms / 1000.0) * u_pro, sc,
    )
    segments.append((seg_prm, "sun"))
    maneuvers.append(rec_prm)
    jd_h, r_h, v_h, mass = seg_prm.final_jd, seg_prm.final_r, seg_prm.final_v, seg_prm.final_mass

    rj_prm_post, vj_prm_post = ephem.jupiter_heliocentric_state(jd_h)
    prm_rp_rj = _jupiter_periapsis_radii(r_h - rj_prm_post, v_h - vj_prm_post)
    print(f"    PRM = {rec_prm.dv_mag_ms:.2f} m/s ({rec_prm.burn_duration_s/60.0:.1f} min, "
          f"{rec_prm.propellant_used_kg:.1f} kg) -> rp={prm_rp_rj:.2f} R_J, mass={mass:.2f} kg", flush=True)

    # Propagate back to first raised perijove / Ganymede-1 (1996-06-27)
    jd_g1 = utc_to_jd_tdb("1996-06-27T12:00:00Z")
    seg_to_g1 = prop_s.propagate(
        jd_h, r_h, v_h, (jd_g1 - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="jupiter_capture_orbit_1",
        rtol=1e-11, atol=1e-11, dense_step_s=1.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_to_g1, "sun"))
    jd_h, r_h, v_h = seg_to_g1.final_jd, seg_to_g1.final_r, seg_to_g1.final_v

    vga_fb = _measure_flyby_ca(segments, ephem.venus_heliocentric_state, R_VENUS, jd_vga_ca)
    joi_fb = _measure_flyby_ca(segments, ephem.jupiter_heliocentric_state, R_JUPITER, jd_joi_ca)

    total_dv = sum(m.dv_mag_ms for m in maneuvers)
    prop_used = sum(m.propellant_used_kg for m in maneuvers)
    summary: dict[str, Any] = {
        "mission_id": "GALILEO",
        "name_cn": "伽利略号木星探测器",
        "name_en": "Galileo",
        "cospar_id": "1989-084B",
        "launch_utc": "1989-10-18T16:53:39Z",
        "end_utc": jd_tdb_to_utc_iso(jd_h),
        "converged": bool(abs(post_period_d - target_period_d) < 3.0 and mass > sc.dry_mass_kg),
        "c3_km2_s2": round(c3, 2),
        "initial_mass_kg": sc.mass_kg,
        "probe_mass_kg": 339.0,
        "dry_mass_kg": sc.dry_mass_kg,
        "final_mass_kg": round(mass, 2),
        "propellant_used_kg": round(prop_used, 2),
        "propellant_margin_kg": round(mass - sc.dry_mass_kg, 2),
        "total_dv_ms": round(total_dv, 2),
        "joi_dv_ms": round(rec_joi.dv_mag_ms, 2),
        "prm_dv_ms": round(rec_prm.dv_mag_ms, 2),
        "joi_period_days": round(post_period_d, 2),
        "prm_perijove_rj": round(prm_rp_rj, 2),
        "total_tof_days": round(jd_h - jd0, 2),
        "flybys": {
            "venus_vga": vga_fb,
            "earth_ega1": ega1_fb,
            "earth_ega2": ega2_fb,
            "jupiter_joi": joi_fb,
        },
        "maneuvers": [maneuver_to_dict(m) for m in maneuvers],
    }

    return OuterPlanetMissionResult(
        mission_id="GALILEO",
        name_cn="伽利略号木星探测器",
        name_en="Galileo",
        launch_utc="1989-10-18T16:53:39Z",
        end_utc=jd_tdb_to_utc_iso(jd_h),
        converged=summary["converged"],
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
    )
