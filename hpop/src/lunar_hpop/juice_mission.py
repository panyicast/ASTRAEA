"""Full-lifecycle 7D variable-mass N-body HPOP reconstruction for ESA JUICE.

Reconstructs ESA JUICE (Jupiter Icy Moons Explorer, COSPAR 2023-053A) from Ariane 5 ECA+
(VA-260) Earth hyperbolic departure (2023-04-14) through its 8.3-year EVEEGA trajectory:
  - World-first Lunar-Earth Gravity Assist (LEGA, 2024-08-19 Moon ~752 km + 2024-08-20 Earth ~6,839 km)
  - Venus Gravity Assist (VGA, 2025-08-31, ~5,088 km altitude)
  - Geocentric 8x8 Earth Gravity Assist 2 (EGA-2, 2026-09-28, ~8,640 km altitude)
  - Geocentric 8x8 Earth Gravity Assist 3 (EGA-3, 2029-01-18, ~4,955 km altitude)
  - 7D Finite-Burn Jupiter Orbit Insertion (JOI, 2031-07-21, 425 N bipropellant main engine)
    into the ~180-day initial Jupiter capture orbit (Rev 0 through Jan 2032)

All in full 8-planet JPL DE440s N-body HPOP (DOP853, rtol=1e-11).

Authoritative References:
  - ESA JUICE Spacecraft Specifications (esa.int, 2023)
  - Grasset, O. et al. (2013), "JUpiter ICy moons Explorer (JUICE): An ESA mission to orbit
    Ganymede and to characterise the Jupiter system", Planetary and Space Science 78, 1-21
  - Dietz, S. et al. (2026), "JUICE Lunar-Earth Gravity Assist (LEGA) Operations", ANGEO 44:1131
  - Witasse, O. et al. (2026), "JUICE Cruise Phase & Venus/Earth Flybys", arXiv:2611.31467
  - ESA/JPL Horizons System: JUICE (-28) Flight & Predicted Ephemeris (2023-2031)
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
    R_MOON,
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


def _make_juice_sc_config() -> SpacecraftConfig:
    """Official ESA JUICE spacecraft parameters (ESA Specs 2023)."""
    return SpacecraftConfig(
        mass_kg=6070.0,          # Launch wet mass (2,420 kg dry + 3,650 kg MMH/MON, ESA Specs)
        dry_mass_kg=2420.0,      # Dry mass (ESA Specs)
        area_m2=85.0,            # 10-panel cruciform solar array area (ESA Specs)
        cr=1.35,                 # Solar array reflectivity (engineering estimate)
        cd=2.2,                  # Drag coefficient (engineering estimate)
        isp_s=318.0,             # 425 N bipropellant main engine Isp (engineering estimate)
        main_thrust_n=425.0,     # 425 N hypergolic bipropellant main engine (ESA Specs)
        tcm_thrust_n=44.0,       # 2 x 22 N bipropellant thruster pair (ESA Specs)
        tcm_isp_s=290.0,         # 22 N bipropellant thruster Isp (engineering estimate)
        engine_name="425 N Hypergolic Bipropellant Main Engine (MMH/MON)",
    )


def run_juice_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> OuterPlanetMissionResult:
    """Reconstruct ESA JUICE full LEGA + VGA + EGA2 + EGA3 + JOI lifecycle (2023 -> 2032)."""
    sc = _make_juice_sc_config()
    prop_e, prop_s = _make_voyager_propagators(ephem, earth_grav, moon_grav, sc)

    # Verified ESA/JPL Horizons (-28) Earth departure state at 2023-04-14T14:00 TDB
    jd0 = 2460049.08333333
    r0_e = np.array([-29072.73552662134, 15271.70595020801, -3017.523965280503], dtype=float)
    v0_e = np.array([-5.491743507613752, 0.3212587893293311, -0.3481618751895361], dtype=float)
    c3 = float(np.dot(v0_e, v0_e) - 2.0 * GM_EARTH / np.linalg.norm(r0_e))

    # Verified ESA/JPL Horizons (-28) encounter anchors
    jd_lega_start = 2460542.00000000   # 2024-08-19 12:00 TDB (9h pre-Moon CA)
    r_lega_start_geo = np.array([411329.1487312168, -204345.0482101291, -111795.938142363], dtype=float)
    jd_lega_end = 2460543.91666667     # 2024-08-21 10:00 TDB (12h post-Earth CA)
    r_lega_end_geo = np.array([-127773.6906603128, -134935.9068822265, -51385.90479539335], dtype=float)

    jd_vga_start = 2460918.33333333    # 2025-08-30 20:00 TDB (~9.5h pre-VGA)
    r_vga_start_v = np.array([114799.5562337413, 169192.535290584, 160045.2981170565], dtype=float)
    jd_vga_ca = 2460918.72916667       # 2025-08-31 05:30 TDB (VGA CA, 5,088 km alt)
    jd_vga_end = 2460919.08333333      # 2025-08-31 14:00 TDB (~8.5h post-VGA)
    r_vga_end_v = np.array([-201545.1870953664, -59644.18201072514, -101470.0010432452], dtype=float)

    jd_ega2_start = 2461311.58333333   # 2026-09-28 02:00 TDB (~10h pre-EGA2)
    r_ega2_start_geo = np.array([392701.1611757874, 26399.36815894209, 8501.087947282009], dtype=float)
    jd_ega2_end = 2461312.41666667     # 2026-09-28 22:00 TDB (~10h post-EGA2)
    r_ega2_end_geo = np.array([-402899.1754320562, 77461.66956396587, 34013.89371156506], dtype=float)

    jd_ega3_start = 2462154.00000000   # 2029-01-17 12:00 TDB (~6.5h pre-EGA3)
    r_ega3_start_geo = np.array([204355.8540095761, -156503.8035277575, -69178.31283622235], dtype=float)
    jd_ega3_end = 2462155.50000000     # 2029-01-19 00:00 TDB (~29h post-EGA3)
    r_ega3_end_geo = np.array([-1119224.185985371, 290920.8670473546, 170068.8669018894], dtype=float)

    jd_pre_joi_17d = 2463051.50000000  # 2031-07-04 00:00 TDB (17d pre-JOI)
    r_pre_joi_17d = np.array([-54114333.461387, -718872722.4197612, -306972896.2402512], dtype=float)
    jd_joi_entry = 2463066.50000000    # 2031-07-19 00:00 TDB (2d pre-JOI)
    r_joi_entry_j = np.array([1905093.65264786, 2044098.427138686, 838073.6647046804], dtype=float)
    jd_joi_est = 2463068.8             # ~2031-07-21 07:00 TDB (estimated perijove)

    jd_sim_end = jd_joi_est + 190.0    # Full ~180-day initial capture orbit (~Jan 2032)
    ephem.preload_helio_window(jd0 - 10.0, jd_sim_end + 15.0, dt_days=0.25)

    re_ls, _ = ephem.earth_heliocentric_state(jd_lega_start)
    r_lega_start_h = re_ls + r_lega_start_geo

    rv_vs, _ = ephem.venus_heliocentric_state(jd_vga_start)
    r_vga_start_h = rv_vs + r_vga_start_v
    rv_ve, _ = ephem.venus_heliocentric_state(jd_vga_end)
    r_vga_end_h = rv_ve + r_vga_end_v

    re_e2s, _ = ephem.earth_heliocentric_state(jd_ega2_start)
    r_ega2_start_h = re_e2s + r_ega2_start_geo
    re_e3s, _ = ephem.earth_heliocentric_state(jd_ega3_start)
    r_ega3_start_h = re_e3s + r_ega3_start_geo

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

    # 2. 1.35-yr Cruise + Big Cruise Maneuver (2023-11-17, ~195 m/s) -> LEGA Entry (2024-08-19)
    jd_bcm = utc_to_jd_tdb("2023-11-17T15:00:00Z")
    seg_c0 = prop_s.propagate(
        jd_h, r_h, v_h, (jd_bcm - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="cruise_to_lega",
        rtol=1e-11, atol=1e-11, dense_step_s=2.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_c0, "sun"))
    jd_h, r_h, v_h = seg_c0.final_jd, seg_c0.final_r, seg_c0.final_v

    print("  [JUICE] Solving Nov-2023 Big Cruise Maneuver -> LEGA entry ...", flush=True)
    tof_lega_in = (jd_lega_start - jd_h) * SECONDS_PER_DAY
    sol_bcm = least_squares(
        lambda dv: (
            prop_s.propagate(
                jd_h, r_h, v_h + dv, tof_lega_in,
                mass_kg=mass, phase="s_bcm", rtol=1e-10, atol=1e-10, save_dense=False,
            ).final_r - r_lega_start_h
        ) / 1000.0,
        x0=np.zeros(3), bounds=(-0.35, 0.35), diff_step=1e-5, xtol=1e-10, ftol=1e-10, max_nfev=30,
    )
    seg_bcm, rec_bcm = _execute_main_engine_burn(
        prop_s, "DSM-1 (Nov 2023 Big Cruise Maneuver)", "dsm_pre_lega",
        jd_h, r_h, v_h, mass, sol_bcm.x, sc,
    )
    segments.append((seg_bcm, "sun"))
    maneuvers.append(rec_bcm)
    jd_h, r_h, v_h, mass = seg_bcm.final_jd, seg_bcm.final_r, seg_bcm.final_v, seg_bcm.final_mass
    print(f"    DSM-1 = {rec_bcm.dv_mag_ms:.2f} m/s ({rec_bcm.burn_duration_s/60.0:.1f} min)", flush=True)

    seg_to_lega = prop_s.propagate(
        jd_h, r_h, v_h, (jd_lega_start - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="cruise_to_lega",
        rtol=1e-11, atol=1e-11, dense_step_s=2.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_to_lega, "sun"))
    jd_l = seg_to_lega.final_jd
    re_lin, ve_lin = ephem.earth_heliocentric_state(jd_l)
    r_geol = seg_to_lega.final_r - re_lin
    v_geol = seg_to_lega.final_v - ve_lin

    # World-first Lunar-Earth Gravity Assist (split into 16h Moon GA + 30h Earth GA in geocentric 8x8 HPOP)
    jd_moon_end = 2460542.66666667     # 2024-08-20 04:00 TDB (6.7h post-Moon CA)
    r_moon_end_m = np.array([-85504.85797403753, 24216.47956867516, 13152.63298887014], dtype=float)
    rm_me, _ = ephem.moon_geocentric_state(jd_moon_end)
    r_moon_end_geo = rm_me + r_moon_end_m

    print("  [JUICE] Solving Geocentric 8x8 LEGA Leg 1: Moon GA (~752 km alt) ...", flush=True)
    tof_lega_m = (jd_moon_end - jd_l) * SECONDS_PER_DAY

    def _lega_moon_guard(t_s: float, y: np.ndarray) -> float:
        rm, _ = ephem.moon_geocentric_state(jd_l + t_s / SECONDS_PER_DAY)
        return float(np.linalg.norm(y[:3] - rm) - (R_MOON + 100.0))

    _lega_moon_guard.terminal = True
    _lega_moon_guard.direction = -1.0

    def _res_lega_m(dv: np.ndarray) -> np.ndarray:
        try:
            seg = prop_e.propagate(
                jd_l, r_geol, v_geol + dv, tof_lega_m,
                mass_kg=mass, phase="s_lm", rtol=1e-8, atol=1e-8,
                method="RK45", events=[_lega_moon_guard], save_dense=False,
            )
            if seg.final_jd < jd_moon_end - 1e-4:
                return np.full(3, 1e4)
            return (seg.final_r - r_moon_end_geo) / 100.0
        except RuntimeError:
            return np.full(3, 1e4)

    sol_lm = least_squares(
        _res_lega_m, x0=np.zeros(3), bounds=(-0.15, 0.15),
        diff_step=1e-5, xtol=1e-8, ftol=1e-8, max_nfev=20,
    )
    seg_lm_tcm, rec_lm_tcm = _execute_heliocentric_finite_tcm(
        prop_e, "TCM-LEGA-M (Pre-Moon B-Plane Trim)", "tcm_lega_trim",
        jd_l, r_geol, v_geol, mass, sol_lm.x, sc,
    )
    rec_lm_tcm.frame = "EME2000"
    segments.append((seg_lm_tcm, "earth"))
    maneuvers.append(rec_lm_tcm)
    jd_l, r_geol, v_geol, mass = seg_lm_tcm.final_jd, seg_lm_tcm.final_r, seg_lm_tcm.final_v, seg_lm_tcm.final_mass

    seg_lega_m = prop_e.propagate(
        jd_l, r_geol, v_geol, (jd_moon_end - jd_l) * SECONDS_PER_DAY,
        mass_kg=mass, phase="lega_moon_earth_flyby",
        rtol=1e-11, atol=1e-11, dense_step_s=180.0,
    )
    segments.append((seg_lega_m, "earth"))
    jd_l, r_geol, v_geol = seg_lega_m.final_jd, seg_lega_m.final_r, seg_lega_m.final_v

    print("  [JUICE] Solving Geocentric 8x8 LEGA Leg 2: Earth GA (~6,839 km alt) ...", flush=True)
    tof_lega_e = (jd_lega_end - jd_l) * SECONDS_PER_DAY

    def _lega_earth_guard(t_s: float, y: np.ndarray) -> float:
        return float(np.linalg.norm(y[:3]) - (R_EARTH + 200.0))

    _lega_earth_guard.terminal = True
    _lega_earth_guard.direction = -1.0

    def _res_lega_e(dv: np.ndarray) -> np.ndarray:
        try:
            seg = prop_e.propagate(
                jd_l, r_geol, v_geol + dv, tof_lega_e,
                mass_kg=mass, phase="s_le", rtol=1e-8, atol=1e-8,
                method="RK45", events=[_lega_earth_guard], save_dense=False,
            )
            if seg.final_jd < jd_lega_end - 1e-4:
                return np.full(3, 1e4)
            return (seg.final_r - r_lega_end_geo) / 100.0
        except RuntimeError:
            return np.full(3, 1e4)

    sol_le = least_squares(
        _res_lega_e, x0=np.zeros(3), bounds=(-0.15, 0.15),
        diff_step=1e-5, xtol=1e-8, ftol=1e-8, max_nfev=20,
    )
    seg_le_tcm, rec_le_tcm = _execute_heliocentric_finite_tcm(
        prop_e, "TCM-LEGA-E (Moon-to-Earth B-Plane Trim)", "tcm_lega_trim",
        jd_l, r_geol, v_geol, mass, sol_le.x, sc,
    )
    rec_le_tcm.frame = "EME2000"
    segments.append((seg_le_tcm, "earth"))
    maneuvers.append(rec_le_tcm)
    jd_l, r_geol, v_geol, mass = seg_le_tcm.final_jd, seg_le_tcm.final_r, seg_le_tcm.final_v, seg_le_tcm.final_mass

    seg_lega = prop_e.propagate(
        jd_l, r_geol, v_geol, (jd_lega_end - jd_l) * SECONDS_PER_DAY,
        mass_kg=mass, phase="lega_moon_earth_flyby",
        rtol=1e-11, atol=1e-11, dense_step_s=180.0,
    )
    segments.append((seg_lega, "earth"))
    # Measure Moon CA in seg_lega_m and Earth CA in seg_lega
    moon_rs = np.array([ephem.moon_geocentric_state(float(j))[0] for j in seg_lega_m.jd_tdb])
    moon_vs = np.array([ephem.moon_geocentric_state(float(j))[1] for j in seg_lega_m.jd_tdb])
    dm = np.linalg.norm(seg_lega_m.r_km - moon_rs, axis=1)
    im_m = int(np.argmin(dm))
    lega_moon_fb = {
        "ca_utc": jd_tdb_to_utc_iso(float(seg_lega_m.jd_tdb[im_m])),
        "r_min_km": round(float(dm[im_m]), 2),
        "alt_min_km": round(float(dm[im_m] - R_MOON), 2),
        "r_min_radii": round(float(dm[im_m] / R_MOON), 3),
        "v_rel_kms": round(float(np.linalg.norm(seg_lega_m.v_kms[im_m] - moon_vs[im_m])), 3),
    }
    de = np.linalg.norm(seg_lega.r_km, axis=1)
    im_e = int(np.argmin(de))
    lega_earth_fb = {
        "ca_utc": jd_tdb_to_utc_iso(float(seg_lega.jd_tdb[im_e])),
        "r_min_km": round(float(de[im_e]), 2),
        "alt_min_km": round(float(de[im_e] - R_EARTH), 2),
        "r_min_radii": round(float(de[im_e] / R_EARTH), 3),
        "v_rel_kms": round(float(np.linalg.norm(seg_lega.v_kms[im_e])), 3),
    }
    print(f"    LEGA Moon CA: {lega_moon_fb['ca_utc']}, alt={lega_moon_fb['alt_min_km']} km | "
          f"Earth CA: {lega_earth_fb['ca_utc']}, alt={lega_earth_fb['alt_min_km']} km", flush=True)

    jd_h = seg_lega.final_jd
    re_lout, ve_lout = ephem.earth_heliocentric_state(jd_h)
    r_h = seg_lega.final_r + re_lout
    v_h = seg_lega.final_v + ve_lout

    # 3. LEGA -> Venus Gravity Assist (2025-08-31, 5,088 km alt)
    jd_tcm_v = utc_to_jd_tdb("2024-10-01T00:00:00Z")
    seg_l2v_a = prop_s.propagate(
        jd_h, r_h, v_h, (jd_tcm_v - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="lega_to_venus",
        rtol=1e-11, atol=1e-11, dense_step_s=2.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_l2v_a, "sun"))
    jd_h, r_h, v_h = seg_l2v_a.final_jd, seg_l2v_a.final_r, seg_l2v_a.final_v

    print("  [JUICE] Solving TCM-VGA -> Venus GA entry ...", flush=True)
    tof_v_in = (jd_vga_start - jd_h) * SECONDS_PER_DAY
    sol_tv = least_squares(
        lambda dv: (
            prop_s.propagate(
                jd_h, r_h, v_h + dv, tof_v_in,
                mass_kg=mass, phase="s_tv", rtol=1e-10, atol=1e-10, save_dense=False,
            ).final_r - r_vga_start_h
        ) / 1000.0,
        x0=np.zeros(3), bounds=(-0.25, 0.25), diff_step=1e-5, xtol=1e-10, ftol=1e-10, max_nfev=25,
    )
    seg_tv, rec_tv = _execute_heliocentric_finite_tcm(
        prop_s, "TCM-VGA (LEGA-to-Venus Targeting)", "tcm_pre_vga",
        jd_h, r_h, v_h, mass, sol_tv.x, sc,
    )
    segments.append((seg_tv, "sun"))
    maneuvers.append(rec_tv)
    jd_h, r_h, v_h, mass = seg_tv.final_jd, seg_tv.final_r, seg_tv.final_v, seg_tv.final_mass
    print(f"    TCM-VGA = {rec_tv.dv_mag_ms:.2f} m/s", flush=True)

    seg_to_vga = prop_s.propagate(
        jd_h, r_h, v_h, (jd_vga_start - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="lega_to_venus",
        rtol=1e-11, atol=1e-11, dense_step_s=2.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_to_vga, "sun"))
    jd_h, r_h, v_h = seg_to_vga.final_jd, seg_to_vga.final_r, seg_to_vga.final_v

    print("  [JUICE] Solving Pre-VGA B-Plane Trim (~5,088 km Venus flyby) ...", flush=True)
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
        _res_vga, x0=np.zeros(3), bounds=(-0.05, 0.05),
        diff_step=1e-5, xtol=1e-9, ftol=1e-9, max_nfev=25,
    )
    seg_vt, rec_vt = _execute_heliocentric_finite_tcm(
        prop_s, "TCM-VGA-Trim (Pre-Venus B-Plane Trim)", "tcm_vga_trim",
        jd_h, r_h, v_h, mass, sol_vga.x, sc,
    )
    segments.append((seg_vt, "sun"))
    maneuvers.append(rec_vt)
    jd_h, r_h, v_h, mass = seg_vt.final_jd, seg_vt.final_r, seg_vt.final_v, seg_vt.final_mass

    seg_vga = prop_s.propagate(
        jd_h, r_h, v_h, (jd_vga_end - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="venus_flyby",
        rtol=1e-11, atol=1e-11, dense_step_s=300.0,
    )
    segments.append((seg_vga, "sun"))
    jd_h, r_h, v_h = seg_vga.final_jd, seg_vga.final_r, seg_vga.final_v

    # 4. Venus -> EGA-2 (2026-09-28, 8,640 km alt)
    jd_tcm_e2 = utc_to_jd_tdb("2025-10-15T00:00:00Z")
    seg_v2e2a = prop_s.propagate(
        jd_h, r_h, v_h, (jd_tcm_e2 - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="venus_to_earth2",
        rtol=1e-11, atol=1e-11, dense_step_s=2.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_v2e2a, "sun"))
    jd_h, r_h, v_h = seg_v2e2a.final_jd, seg_v2e2a.final_r, seg_v2e2a.final_v

    print("  [JUICE] Solving TCM-EGA2 -> Earth GA-2 entry ...", flush=True)
    tof_e2_in = (jd_ega2_start - jd_h) * SECONDS_PER_DAY
    sol_te2 = least_squares(
        lambda dv: (
            prop_s.propagate(
                jd_h, r_h, v_h + dv, tof_e2_in,
                mass_kg=mass, phase="s_te2", rtol=1e-10, atol=1e-10, save_dense=False,
            ).final_r - r_ega2_start_h
        ) / 1000.0,
        x0=np.zeros(3), bounds=(-0.25, 0.25), diff_step=1e-5, xtol=1e-10, ftol=1e-10, max_nfev=25,
    )
    seg_te2, rec_te2 = _execute_heliocentric_finite_tcm(
        prop_s, "TCM-EGA2 (Venus-to-Earth-2 Targeting)", "tcm_pre_ega2",
        jd_h, r_h, v_h, mass, sol_te2.x, sc,
    )
    segments.append((seg_te2, "sun"))
    maneuvers.append(rec_te2)
    jd_h, r_h, v_h, mass = seg_te2.final_jd, seg_te2.final_r, seg_te2.final_v, seg_te2.final_mass
    print(f"    TCM-EGA2 = {rec_te2.dv_mag_ms:.2f} m/s", flush=True)

    seg_to_ega2 = prop_s.propagate(
        jd_h, r_h, v_h, (jd_ega2_start - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="venus_to_earth2",
        rtol=1e-11, atol=1e-11, dense_step_s=2.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_to_ega2, "sun"))
    jd_e2 = seg_to_ega2.final_jd
    re2_in, ve2_in = ephem.earth_heliocentric_state(jd_e2)
    r_geo2 = seg_to_ega2.final_r - re2_in
    v_geo2 = seg_to_ega2.final_v - ve2_in

    print("  [JUICE] Solving Geocentric 8x8 EGA-2 B-plane trim (~8,640 km flyby) ...", flush=True)
    tof_ega2 = (jd_ega2_end - jd_e2) * SECONDS_PER_DAY

    def _earth_guard2(t_s: float, y: np.ndarray) -> float:
        return float(np.linalg.norm(y[:3]) - (R_EARTH + 200.0))

    _earth_guard2.terminal = True
    _earth_guard2.direction = -1.0

    def _res_ega2(dv: np.ndarray) -> np.ndarray:
        try:
            seg = prop_e.propagate(
                jd_e2, r_geo2, v_geo2 + dv, tof_ega2,
                mass_kg=mass, phase="s_e2", rtol=1e-9, atol=1e-9,
                method="RK45", events=[_earth_guard2], save_dense=False,
            )
            if seg.final_jd < jd_ega2_end - 1e-4:
                return np.full(3, 1e4)
            return (seg.final_r - r_ega2_end_geo) / 100.0
        except RuntimeError:
            return np.full(3, 1e4)

    sol_ega2 = least_squares(
        _res_ega2, x0=np.zeros(3), bounds=(-0.08, 0.08),
        diff_step=1e-5, xtol=1e-9, ftol=1e-9, max_nfev=25,
    )
    seg_e2t, rec_e2t = _execute_heliocentric_finite_tcm(
        prop_e, "TCM-EGA2-Trim (Pre-EGA-2 B-Plane Trim)", "tcm_ega2_trim",
        jd_e2, r_geo2, v_geo2, mass, sol_ega2.x, sc,
    )
    rec_e2t.frame = "EME2000"
    segments.append((seg_e2t, "earth"))
    maneuvers.append(rec_e2t)
    jd_e2, r_geo2, v_geo2, mass = seg_e2t.final_jd, seg_e2t.final_r, seg_e2t.final_v, seg_e2t.final_mass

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
    print(f"    EGA-2 Perigee: {ega2_fb['ca_utc']}, alt={ega2_fb['alt_min_km']} km", flush=True)

    jd_h = seg_ega2.final_jd
    re2_out, ve2_out = ephem.earth_heliocentric_state(jd_h)
    r_h = seg_ega2.final_r + re2_out
    v_h = seg_ega2.final_v + ve2_out

    # 5. EGA-2 -> EGA-3 (2.3-yr resonant loop, post-EGA2 TCM at 2026-11-01) -> EGA-3 (2029-01-18)
    jd_tcm_e3 = utc_to_jd_tdb("2026-11-01T00:00:00Z")
    seg_e2_e3a = prop_s.propagate(
        jd_h, r_h, v_h, (jd_tcm_e3 - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="earth2_to_earth3",
        rtol=1e-11, atol=1e-11, dense_step_s=2.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_e2_e3a, "sun"))
    jd_h, r_h, v_h = seg_e2_e3a.final_jd, seg_e2_e3a.final_r, seg_e2_e3a.final_v

    print("  [JUICE] Solving TCM-EGA3 (Post-EGA-2) -> Earth GA-3 entry ...", flush=True)
    tof_e3_in = (jd_ega3_start - jd_h) * SECONDS_PER_DAY
    sol_te3 = least_squares(
        lambda dv: (
            prop_s.propagate(
                jd_h, r_h, v_h + dv, tof_e3_in,
                mass_kg=mass, phase="s_te3", rtol=1e-10, atol=1e-10, save_dense=False,
            ).final_r - r_ega3_start_h
        ) / 1000.0,
        x0=np.zeros(3), bounds=(-0.25, 0.25), diff_step=1e-5, xtol=1e-10, ftol=1e-10, max_nfev=30,
    )
    seg_te3, rec_te3 = _execute_heliocentric_finite_tcm(
        prop_s, "TCM-EGA3 (Earth-2-to-Earth-3 Targeting)", "tcm_pre_ega3",
        jd_h, r_h, v_h, mass, sol_te3.x, sc,
    )
    segments.append((seg_te3, "sun"))
    maneuvers.append(rec_te3)
    jd_h, r_h, v_h, mass = seg_te3.final_jd, seg_te3.final_r, seg_te3.final_v, seg_te3.final_mass
    print(f"    TCM-EGA3 = {rec_te3.dv_mag_ms:.2f} m/s", flush=True)

    seg_to_ega3 = prop_s.propagate(
        jd_h, r_h, v_h, (jd_ega3_start - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="earth2_to_earth3",
        rtol=1e-11, atol=1e-11, dense_step_s=3.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_to_ega3, "sun"))
    jd_e3 = seg_to_ega3.final_jd
    re3_in, ve3_in = ephem.earth_heliocentric_state(jd_e3)
    r_geo3 = seg_to_ega3.final_r - re3_in
    v_geo3 = seg_to_ega3.final_v - ve3_in

    print("  [JUICE] Solving Geocentric 8x8 EGA-3 B-plane trim (~4,955 km flyby) ...", flush=True)
    tof_ega3 = (jd_ega3_end - jd_e3) * SECONDS_PER_DAY

    def _earth_guard3(t_s: float, y: np.ndarray) -> float:
        return float(np.linalg.norm(y[:3]) - (R_EARTH + 200.0))

    _earth_guard3.terminal = True
    _earth_guard3.direction = -1.0

    def _res_ega3(dv: np.ndarray) -> np.ndarray:
        try:
            seg = prop_e.propagate(
                jd_e3, r_geo3, v_geo3 + dv, tof_ega3,
                mass_kg=mass, phase="s_e3", rtol=1e-9, atol=1e-9,
                method="RK45", events=[_earth_guard3], save_dense=False,
            )
            if seg.final_jd < jd_ega3_end - 1e-4:
                return np.full(3, 1e4)
            return (seg.final_r - r_ega3_end_geo) / 100.0
        except RuntimeError:
            return np.full(3, 1e4)

    sol_ega3 = least_squares(
        _res_ega3, x0=np.zeros(3), bounds=(-0.08, 0.08),
        diff_step=1e-5, xtol=1e-9, ftol=1e-9, max_nfev=25,
    )
    seg_e3t, rec_e3t = _execute_heliocentric_finite_tcm(
        prop_e, "TCM-EGA3-Trim (Pre-EGA-3 B-Plane Trim)", "tcm_ega3_trim",
        jd_e3, r_geo3, v_geo3, mass, sol_ega3.x, sc,
    )
    rec_e3t.frame = "EME2000"
    segments.append((seg_e3t, "earth"))
    maneuvers.append(rec_e3t)
    jd_e3, r_geo3, v_geo3, mass = seg_e3t.final_jd, seg_e3t.final_r, seg_e3t.final_v, seg_e3t.final_mass

    seg_ega3 = prop_e.propagate(
        jd_e3, r_geo3, v_geo3, (jd_ega3_end - jd_e3) * SECONDS_PER_DAY,
        mass_kg=mass, phase="earth_flyby_3",
        rtol=1e-11, atol=1e-11, dense_step_s=180.0,
    )
    segments.append((seg_ega3, "earth"))
    e3_d = np.linalg.norm(seg_ega3.r_km, axis=1)
    idx_e3 = int(np.argmin(e3_d))
    ega3_fb = {
        "ca_utc": jd_tdb_to_utc_iso(float(seg_ega3.jd_tdb[idx_e3])),
        "r_min_km": round(float(e3_d[idx_e3]), 2),
        "alt_min_km": round(float(e3_d[idx_e3] - R_EARTH), 2),
        "r_min_radii": round(float(e3_d[idx_e3] / R_EARTH), 3),
        "v_rel_kms": round(float(np.linalg.norm(seg_ega3.v_kms[idx_e3])), 3),
    }
    print(f"    EGA-3 Perigee: {ega3_fb['ca_utc']}, alt={ega3_fb['alt_min_km']} km", flush=True)

    jd_h = seg_ega3.final_jd
    re3_out, ve3_out = ephem.earth_heliocentric_state(jd_h)
    r_h = seg_ega3.final_r + re3_out
    v_h = seg_ega3.final_v + ve3_out

    # 6. EGA-3 -> Jupiter Approach & 7D Finite-Burn JOI (2031-07-21)
    jd_tcm_j = utc_to_jd_tdb("2029-03-01T00:00:00Z")
    seg_pe3 = prop_s.propagate(
        jd_h, r_h, v_h, (jd_tcm_j - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="earth3_to_jupiter",
        rtol=1e-11, atol=1e-11, dense_step_s=2.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_pe3, "sun"))
    jd_h, r_h, v_h = seg_pe3.final_jd, seg_pe3.final_r, seg_pe3.final_v

    print("  [JUICE] Solving TCM-JOI -> Jupiter approach (two-stage) ...", flush=True)
    dv_tj = _solve_two_stage_tcm(
        prop_s, jd_h, r_h, v_h, mass,
        jd_stage1=jd_pre_joi_17d, r_stage1=r_pre_joi_17d,
        jd_stage2=jd_joi_entry, r_stage2=r_joi_entry_h,
        sc=sc, dv_bound_kms=0.15,
    )
    seg_tj, rec_tj = _execute_heliocentric_finite_tcm(
        prop_s, "TCM-JOI (Post-EGA-3 Jupiter Targeting)", "tcm_post_ega3",
        jd_h, r_h, v_h, mass, dv_tj, sc,
    )
    segments.append((seg_tj, "sun"))
    maneuvers.append(rec_tj)
    jd_h, r_h, v_h, mass = seg_tj.final_jd, seg_tj.final_r, seg_tj.final_v, seg_tj.final_mass
    print(f"    TCM-JOI = {rec_tj.dv_mag_ms:.2f} m/s", flush=True)

    seg_e3j = prop_s.propagate(
        jd_h, r_h, v_h, (jd_pre_joi_17d - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="earth3_to_jupiter",
        rtol=1e-11, atol=1e-11, dense_step_s=4.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_e3j, "sun"))
    jd_h, r_h, v_h = seg_e3j.final_jd, seg_e3j.final_r, seg_e3j.final_v

    seg_app_probe = prop_s.propagate(
        jd_h, r_h, v_h, (jd_joi_est + 3.0 - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="jupiter_approach",
        rtol=1e-11, atol=1e-11, dense_step_s=1800.0,
    )
    jup_rs = np.array([ephem.jupiter_heliocentric_state(float(j))[0] for j in seg_app_probe.jd_tdb])
    d_jup = np.linalg.norm(seg_app_probe.r_km - jup_rs, axis=1)
    idx_pj = int(np.argmin(d_jup))
    jd_pj = float(seg_app_probe.jd_tdb[idx_pj])
    # Center ~130-min JOI burn around perijove (-65 min = -3900 s)
    jd_joi_start = jd_pj - 3900.0 / SECONDS_PER_DAY

    seg_app = prop_s.propagate(
        jd_h, r_h, v_h, (jd_joi_start - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="jupiter_approach",
        rtol=1e-11, atol=1e-11, dense_step_s=1800.0,
    )
    segments.append((seg_app, "sun"))
    jd_h, r_h, v_h = seg_app.final_jd, seg_app.final_r, seg_app.final_v

    print("  [JUICE] Solving 7D Finite-Burn JOI -> 180-day Jupiter capture orbit ...", flush=True)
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
            phase="joi_test", rtol=1e-10, atol=1e-10, dense_step_s=max(120.0, burn_s / 10.0),
        )
        rj_end, vj_end = ephem.jupiter_heliocentric_state(sb.final_jd)
        return _jup_period_days(sb.final_r - rj_end, sb.final_v - vj_end)

    target_period_d = 180.0
    dv_lo, dv_hi = 450.0, 1600.0
    for cand in np.linspace(450.0, 1600.0, 40):
        p = eval_joi_period(float(cand))
        if p < target_period_d:
            dv_hi = float(cand)
            break
        dv_lo = float(cand)
    dv_joi_ms = float(brentq(lambda x: eval_joi_period(x) - target_period_d, dv_lo, dv_hi, xtol=0.1))
    seg_joi, rec_joi = _execute_main_engine_burn(
        prop_s, "JOI (Jupiter Orbit Insertion, 425 N)", "joi_burn",
        jd_h, r_h, v_h, mass, (dv_joi_ms / 1000.0) * u_retro, sc,
    )
    segments.append((seg_joi, "sun"))
    maneuvers.append(rec_joi)
    jd_h, r_h, v_h, mass = seg_joi.final_jd, seg_joi.final_r, seg_joi.final_v, seg_joi.final_mass

    rj_post, vj_post = ephem.jupiter_heliocentric_state(jd_h)
    post_period_d = _jup_period_days(r_h - rj_post, v_h - vj_post)
    print(f"    JOI = {rec_joi.dv_mag_ms:.2f} m/s ({rec_joi.burn_duration_s/60.0:.1f} min, "
          f"{rec_joi.propellant_used_kg:.1f} kg) -> T={post_period_d:.2f} d, mass={mass:.2f} kg", flush=True)

    # 7. Propagate 1 full ~180-day Jupiter capture orbit (Rev 0 through Jan 2032)
    for dt_d, step_s in [(4.0, 1800.0), (post_period_d - 8.0, 1.0 * SECONDS_PER_DAY), (4.0, 1800.0)]:
        seg_o = prop_s.propagate(
            jd_h, r_h, v_h, dt_d * SECONDS_PER_DAY,
            mass_kg=mass, phase="jupiter_capture_orbit_1",
            rtol=1e-11, atol=1e-11, dense_step_s=step_s,
        )
        segments.append((seg_o, "sun"))
        jd_h, r_h, v_h = seg_o.final_jd, seg_o.final_r, seg_o.final_v

    vga_fb = _measure_flyby_ca(segments, ephem.venus_heliocentric_state, R_VENUS, jd_vga_ca)
    joi_fb = _measure_flyby_ca(segments, ephem.jupiter_heliocentric_state, R_JUPITER, jd_pj)

    total_dv = sum(m.dv_mag_ms for m in maneuvers)
    summary: dict[str, Any] = {
        "mission_id": "JUICE",
        "name_cn": "木星冰月探测器 (JUICE)",
        "name_en": "ESA JUICE",
        "cospar_id": "2023-053A",
        "launch_utc": "2023-04-14T12:14:36Z",
        "end_utc": jd_tdb_to_utc_iso(jd_h),
        "converged": bool(abs(post_period_d - target_period_d) < 3.0 and mass > sc.dry_mass_kg),
        "c3_km2_s2": round(c3, 2),
        "initial_mass_kg": sc.mass_kg,
        "dry_mass_kg": sc.dry_mass_kg,
        "final_mass_kg": round(mass, 2),
        "propellant_used_kg": round(sc.mass_kg - mass, 2),
        "propellant_margin_kg": round(mass - sc.dry_mass_kg, 2),
        "total_dv_ms": round(total_dv, 2),
        "dsm_dv_ms": round(rec_bcm.dv_mag_ms, 2),
        "joi_dv_ms": round(rec_joi.dv_mag_ms, 2),
        "joi_period_days": round(post_period_d, 2),
        "total_tof_days": round(jd_h - jd0, 2),
        "flybys": {
            "lega_moon": lega_moon_fb,
            "lega_earth": lega_earth_fb,
            "venus_vga": vga_fb,
            "earth_ega2": ega2_fb,
            "earth_ega3": ega3_fb,
            "jupiter_joi": joi_fb,
        },
        "maneuvers": [maneuver_to_dict(m) for m in maneuvers],
    }

    return OuterPlanetMissionResult(
        mission_id="JUICE",
        name_cn="木星冰月探测器 (JUICE)",
        name_en="ESA JUICE",
        launch_utc="2023-04-14T12:14:36Z",
        end_utc=jd_tdb_to_utc_iso(jd_h),
        converged=summary["converged"],
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
    )
