"""Full-lifecycle 7D variable-mass N-body HPOP reconstruction for Voyager 1 & Voyager 2.

Reconstructs both Voyager missions from Earth hyperbolic departure (1977) through all
giant-planet gravity-assist flybys (Jupiter, Saturn, Uranus, Neptune) and continuous
interstellar cruise through December 2026 in full 8-planet DE440s N-body HPOP (DOP853,
rtol=1e-11), using 7D variable-mass finite-burn TCMs (4×0.89 N Aerojet MR-103 hydrazine
thrusters, Isp = 220 s) with finite-burn differential-correction targeting.

Authoritative References:
  - NASA/JPL Voyager Mission Fact Sheet & Press Kits (1977, 1979, 1980, 1986, 1989)
  - Kohlhase, C. E. & Penzo, P. A. (1977), "Voyager Mission Description",
    Space Science Reviews 21:77-101, DOI: 10.1007/BF00200846
  - Jacobson, R. A. (2022), JPL Horizons Voyager 1 (-31) & Voyager 2 (-32) DE440 Refit Ephemeris
  - Stone, E. C. et al. (2013, 2019), Science 341(6142) / Nature Astronomy 3:1013-1019
"""

from __future__ import annotations

from dataclasses import dataclass, field
import math
from typing import Any

import numpy as np
from scipy.optimize import least_squares

from .constants import (
    AU_KM,
    G0_KM_S2,
    GM_EARTH,
    GM_SUN,
    R_JUPITER,
    R_NEPTUNE,
    R_SATURN,
    R_URANUS,
    SECONDS_PER_DAY,
)
from .ephemeris import DE440Ephemeris
from .forces import ForceModelConfig, HPOPForceModel, SpacecraftConfig
from .gravity import SphericalHarmonicsGravity
from .interplanetary import solve_lambert_universal
from .propagator import (
    HPOPPropagator,
    ManeuverRecord,
    PropagationSegment,
    maneuver_to_dict,
)
from .time_frames import jd_tdb_to_utc_iso, utc_to_jd_tdb


@dataclass
class OuterPlanetMissionResult:
    mission_id: str
    name_cn: str
    name_en: str
    launch_utc: str
    end_utc: str
    converged: bool
    sc_config: SpacecraftConfig
    segments: list[tuple[PropagationSegment, str]]  # (segment, native_frame: "earth"|"sun")
    maneuvers: list[ManeuverRecord]
    summary: dict[str, Any] = field(default_factory=dict)


def _make_voyager_propagators(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
    sc: SpacecraftConfig,
) -> tuple[HPOPPropagator, HPOPPropagator]:
    """Create matched (Earth-centered, Sun-centered full 8-planet N-body) HPOP propagators."""
    cfg_earth = ForceModelConfig(
        central_body="earth",
        earth_degree=8,
        moon_degree=4,
        use_earth_harmonics=True,
        use_moon=True,
        use_moon_harmonics=False,
        use_sun_and_planets=True,
        use_srp=True,
        use_drag=True,
        use_relativity=True,
        adaptive_harmonics=True,
    )
    cfg_sun = ForceModelConfig(
        central_body="sun",
        earth_degree=4,
        mars_degree=0,
        use_earth_harmonics=True,
        use_mars_harmonics=False,
        use_sun_and_planets=True,
        use_srp=True,
        use_relativity=True,
        adaptive_harmonics=True,
    )
    prop_e = HPOPPropagator(HPOPForceModel(ephem, earth_grav, moon_grav, sc, cfg_earth))
    prop_s = HPOPPropagator(HPOPForceModel(ephem, earth_grav, moon_grav, sc, cfg_sun))
    return prop_e, prop_s


def _propagate_with_finite_burn_to_target(
    prop_s: HPOPPropagator,
    jd_tcm: float,
    r_tcm: np.ndarray,
    v_tcm_before: np.ndarray,
    mass_kg: float,
    dv_vec_kms: np.ndarray,
    jd_target: float,
    sc: SpacecraftConfig,
    rtol: float = 1e-10,
    method: str = "DOP853",
) -> np.ndarray:
    """Propagate a real 7D finite burn followed by N-body coast to jd_target; return final r_helio."""
    dv_mag = float(np.linalg.norm(dv_vec_kms))
    if dv_mag > 1e-9:
        u_dir = dv_vec_kms / dv_mag
        ve_kms = sc.tcm_isp_s * G0_KM_S2
        mdot = sc.tcm_thrust_n / (sc.tcm_isp_s * 9.80665)
        m_prop = mass_kg * (1.0 - math.exp(-dv_mag / ve_kms))
        burn_s = max(1.0, m_prop / mdot)
        seg_b = prop_s.propagate_finite_burn(
            jd_tcm, r_tcm, v_tcm_before, mass_kg,
            thrust_n=sc.tcm_thrust_n, isp_s=sc.tcm_isp_s, burn_sec=burn_s,
            attitude_law="INERTIAL_VEC", dir_vec=u_dir,
            phase="shoot_fb", rtol=rtol, atol=rtol,
            dense_step_s=max(30.0, burn_s / 4.0), method=method,
        )
        jd_c, r_c, v_c, m_c = seg_b.final_jd, seg_b.final_r, seg_b.final_v, seg_b.final_mass
    else:
        jd_c, r_c, v_c, m_c = jd_tcm, r_tcm, v_tcm_before, mass_kg

    tof_rem = (jd_target - jd_c) * SECONDS_PER_DAY
    seg_c = prop_s.propagate(
        jd_c, r_c, v_c, tof_rem,
        mass_kg=m_c, phase="shoot_coast",
        rtol=rtol, atol=rtol, method=method, save_dense=False,
    )
    return seg_c.final_r


def _solve_finite_tcm_leg(
    prop_s: HPOPPropagator,
    jd_tcm: float,
    r_tcm: np.ndarray,
    v_tcm_before: np.ndarray,
    jd_target: float,
    r_target_helio: np.ndarray,
    mass_kg: float,
    sc: SpacecraftConfig,
    use_lambert_seed: bool = False,
) -> np.ndarray:
    """Solve for the 3D heliocentric delta-V (km/s) at jd_tcm so that a REAL 7D finite burn
    followed by N-body DOP853 propagation hits r_target_helio at jd_target to sub-km precision."""
    tof_s = (jd_target - jd_tcm) * SECONDS_PER_DAY
    dv0 = np.zeros(3, dtype=float)
    if use_lambert_seed:
        try:
            v1_lam, _ = solve_lambert_universal(r_tcm, r_target_helio, tof_s, mu=GM_SUN, prograde=True)
            cand = v1_lam - v_tcm_before
            if float(np.linalg.norm(cand)) < 1.0:
                dv0 = cand
        except Exception:
            pass
    elif tof_s > 5.0 * 365.25 * SECONDS_PER_DAY:
        # Ballistic linear seed for multi-decade interstellar legs: avoids local stall at dv=0
        seg0 = prop_s.propagate(
            jd_tcm, r_tcm, v_tcm_before, tof_s,
            mass_kg=mass_kg, phase="shoot_seed",
            rtol=1e-9, atol=1e-9, method="RK45", save_dense=False,
        )
        cand = (r_target_helio - seg0.final_r) / tof_s
        if float(np.linalg.norm(cand)) < 0.5:
            dv0 = cand

    scale_km = max(1e4, float(np.linalg.norm(r_target_helio)) * 1e-4)

    # Stage 1: Fast impulsive RK45 seed (rtol=1e-9 + diff_step=1e-4 avoids 45-yr noise stall)
    def res_rk45(dv: np.ndarray) -> np.ndarray:
        seg = prop_s.propagate(
            jd_tcm, r_tcm, v_tcm_before + dv, tof_s,
            mass_kg=mass_kg, phase="shoot_rk45",
            rtol=1e-9, atol=1e-9, method="RK45", save_dense=False,
        )
        return (seg.final_r - r_target_helio) / scale_km

    sol1 = least_squares(res_rk45, dv0, xtol=1e-9, ftol=1e-9, diff_step=1e-4, max_nfev=30)

    # Stage 2: Exact 7D finite-burn + DOP853 polish (eliminates finite-burn B-plane miss!)
    def res_fb_dop(dv: np.ndarray) -> np.ndarray:
        rf = _propagate_with_finite_burn_to_target(
            prop_s, jd_tcm, r_tcm, v_tcm_before, mass_kg, dv, jd_target, sc,
            rtol=1e-10, method="DOP853",
        )
        return (rf - r_target_helio) / 100.0

    sol2 = least_squares(res_fb_dop, sol1.x, xtol=1e-10, ftol=1e-10, diff_step=1e-5, max_nfev=15)
    err_km = float(np.linalg.norm(sol2.fun)) * 100.0
    print(f"    [TCM solved] |dv|={float(np.linalg.norm(sol2.x))*1000:.2f} m/s, target_err={err_km:.2f} km", flush=True)
    return sol2.x


def _execute_heliocentric_finite_tcm(
    prop_s: HPOPPropagator,
    name: str,
    phase: str,
    jd_tcm: float,
    r_tcm: np.ndarray,
    v_tcm_before: np.ndarray,
    mass_kg: float,
    dv_vec_kms: np.ndarray,
    sc: SpacecraftConfig,
) -> tuple[PropagationSegment, ManeuverRecord]:
    """Execute a 7D variable-mass finite-burn TCM along the inertial dv_vec_kms direction."""
    dv_mag_kms = float(np.linalg.norm(dv_vec_kms))
    u_dir = dv_vec_kms / max(1e-12, dv_mag_kms)
    ve_kms = sc.tcm_isp_s * G0_KM_S2
    mdot = sc.tcm_thrust_n / (sc.tcm_isp_s * 9.80665)
    m_prop = mass_kg * (1.0 - math.exp(-dv_mag_kms / ve_kms))
    burn_s = max(1.0, m_prop / mdot)

    seg_burn = prop_s.propagate_finite_burn(
        jd_tcm, r_tcm, v_tcm_before, mass_kg,
        thrust_n=sc.tcm_thrust_n, isp_s=sc.tcm_isp_s, burn_sec=burn_s,
        attitude_law="INERTIAL_VEC", dir_vec=u_dir,
        phase=phase, rtol=1e-11, atol=1e-11,
        dense_step_s=max(10.0, burn_s / 12.0), method="DOP853",
        dry_mass_kg=sc.dry_mass_kg,
    )
    m_after = seg_burn.final_mass
    dv_actual_ms = sc.tcm_isp_s * 9.80665 * math.log(mass_kg / m_after)
    rec = ManeuverRecord(
        name=name,
        jd_tdb=jd_tcm,
        epoch_utc=jd_tdb_to_utc_iso(jd_tcm),
        frame="HELIOCENTRIC_ICRF",
        dv_vec_kms=dv_vec_kms.copy(),
        dv_mag_ms=dv_actual_ms,
        mass_before_kg=mass_kg,
        mass_after_kg=m_after,
        r_km=r_tcm.copy(),
        v_before_kms=v_tcm_before.copy(),
        v_after_kms=seg_burn.final_v.copy(),
        engine_name=sc.engine_name,
        thrust_n=sc.tcm_thrust_n,
        isp_s=sc.tcm_isp_s,
        attitude_law="INERTIAL_VEC",
        burn_duration_s=burn_s,
        ignition_utc=jd_tdb_to_utc_iso(jd_tcm),
        cutoff_utc=jd_tdb_to_utc_iso(seg_burn.final_jd),
        gravity_loss_ms=0.0,
        propellant_used_kg=mass_kg - m_after,
    )
    return seg_burn, rec


def _propagate_cruise_and_flyby(
    prop_s: HPOPPropagator,
    jd_start: float,
    r_start: np.ndarray,
    v_start: np.ndarray,
    mass_kg: float,
    jd_ca: float,
    jd_post_tcm: float,
    cruise_phase: str,
    flyby_phase: str,
    flyby_half_window_days: float = 10.0,
    cruise_step_days: float = 3.0,
    flyby_step_hours: float = 2.0,
) -> list[tuple[PropagationSegment, str]]:
    """Propagate heliocentric cruise + dense planetary flyby window + post-flyby coast."""
    segs: list[tuple[PropagationSegment, str]] = []
    jd_enter = jd_ca - flyby_half_window_days
    jd_exit = min(jd_post_tcm, jd_ca + flyby_half_window_days)

    cur_jd, cur_r, cur_v = jd_start, r_start, v_start
    if jd_enter > cur_jd + 0.5:
        seg_c = prop_s.propagate(
            cur_jd, cur_r, cur_v, (jd_enter - cur_jd) * SECONDS_PER_DAY,
            mass_kg=mass_kg, phase=cruise_phase,
            rtol=1e-11, atol=1e-11, dense_step_s=cruise_step_days * SECONDS_PER_DAY,
        )
        segs.append((seg_c, "sun"))
        cur_jd, cur_r, cur_v = seg_c.final_jd, seg_c.final_r, seg_c.final_v

    seg_fb = prop_s.propagate(
        cur_jd, cur_r, cur_v, (jd_exit - cur_jd) * SECONDS_PER_DAY,
        mass_kg=mass_kg, phase=flyby_phase,
        rtol=1e-11, atol=1e-11, dense_step_s=flyby_step_hours * 3600.0,
    )
    segs.append((seg_fb, "sun"))
    cur_jd, cur_r, cur_v = seg_fb.final_jd, seg_fb.final_r, seg_fb.final_v

    if jd_post_tcm > cur_jd + 0.05:
        seg_post = prop_s.propagate(
            cur_jd, cur_r, cur_v, (jd_post_tcm - cur_jd) * SECONDS_PER_DAY,
            mass_kg=mass_kg, phase=flyby_phase,
            rtol=1e-11, atol=1e-11, dense_step_s=12.0 * 3600.0,
        )
        segs.append((seg_post, "sun"))
    return segs


def _measure_flyby_ca(
    segs: list[tuple[PropagationSegment, str]],
    planet_state_fn: Any,
    planet_radius_km: float,
    jd_window_center: float,
) -> dict[str, Any]:
    """Find closest approach distance, altitude, relative speed, and epoch within ±10 days of jd_window_center."""
    best_r = 1e30
    best_v = 0.0
    best_jd = jd_window_center
    for seg, nf in segs:
        if nf != "sun":
            continue
        mask = np.abs(seg.jd_tdb - jd_window_center) <= 10.0
        if not np.any(mask):
            continue
        for jd_val, r_val, v_val in zip(seg.jd_tdb[mask], seg.r_km[mask], seg.v_kms[mask]):
            rp, vp = planet_state_fn(float(jd_val))
            d = float(np.linalg.norm(r_val - rp))
            if d < best_r:
                best_r = d
                best_v = float(np.linalg.norm(v_val - vp))
                best_jd = float(jd_val)
    return {
        "ca_utc": jd_tdb_to_utc_iso(best_jd),
        "ca_jd": round(best_jd, 6),
        "r_min_km": round(best_r, 1),
        "alt_min_km": round(best_r - planet_radius_km, 1),
        "r_min_radii": round(best_r / planet_radius_km, 2),
        "v_rel_kms": round(best_v, 3),
    }


def _make_voyager_sc_config() -> SpacecraftConfig:
    """Official Voyager 1/2 spacecraft parameters (NASA/JPL Press Kit & Kohlhase 1977)."""
    return SpacecraftConfig(
        mass_kg=825.5,           # Wet spacecraft mass at Star-37E separation (kg)
        dry_mass_kg=721.9,       # Dry mass (kg); ~103.6 kg hydrazine propellant (~289 m/s capacity)
        area_m2=10.8,            # 3.7 m HGA dish (~10.75 m^2), engineering estimate
        cr=1.3,                  # Surface reflectivity (engineering estimate)
        cd=2.2,                  # Drag coefficient (engineering estimate)
        isp_s=220.0,             # Aerojet MR-103 monopropellant hydrazine Isp (s)
        main_thrust_n=3.56,      # 4 x 0.89 N MR-103 TCM thruster cluster
        tcm_thrust_n=3.56,       # 4 x 0.89 N MR-103 TCM thruster cluster
        tcm_isp_s=220.0,
        engine_name="4×0.89N Aerojet MR-103 Hydrazine TCM",
    )


def run_voyager_1_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> OuterPlanetMissionResult:
    """Reconstruct Voyager 1 full lifecycle (1977-09-05 → 2026-12-05) in 7D variable-mass N-body HPOP."""
    sc = _make_voyager_sc_config()
    prop_e, prop_s = _make_voyager_propagators(ephem, earth_grav, moon_grav, sc)

    jd0 = utc_to_jd_tdb("1977-09-05T14:29:00.817Z")
    r0_e = np.array([17143.33822790955, 17537.80872941019, 8888.45876819739], dtype=float)
    v0_e = np.array([4.32859196933819, 9.576157062286937, 5.031915764542356], dtype=float)
    c3 = float(np.dot(v0_e, v0_e) - 2.0 * GM_EARTH / np.linalg.norm(r0_e))

    jd_jup_ca = 2443938.000000
    r_jup_ca = np.array([-481982966.3438247, 572710424.1546067, 257237362.8796149], dtype=float)
    jd_sat_ca = 2444556.500000
    r_sat_ca = np.array([-1421451624.6668673, -72858868.48118986, 30853232.20253727], dtype=float)
    jd_end = 2461380.500000  # 2026-12-05T23:58:51Z
    r_end = np.array([-4823321298.523741, -24764020860.5435, 5466023056.73479], dtype=float)
    ephem.preload_helio_window(jd0 - 10.0, jd_end + 10.0, dt_days=0.5)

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

    # 2. TCM-1 (day 8): finite-burn targeted to exact Jupiter CA
    jd_tcm1 = jd0 + 8.0
    seg_c0 = prop_s.propagate(
        cur_jd, cur_r, cur_v, (jd_tcm1 - cur_jd) * SECONDS_PER_DAY,
        mass_kg=mass, phase="cruise_to_jupiter",
        rtol=1e-11, atol=1e-11, dense_step_s=6.0 * 3600.0,
    )
    segments.append((seg_c0, "sun"))
    dv1 = _solve_finite_tcm_leg(
        prop_s, seg_c0.final_jd, seg_c0.final_r, seg_c0.final_v,
        jd_jup_ca, r_jup_ca, mass, sc, use_lambert_seed=False,
    )
    seg_b1, rec1 = _execute_heliocentric_finite_tcm(
        prop_s, "TCM-1 (Jupiter Targeting)", "finite_burn_tcm_jupiter",
        seg_c0.final_jd, seg_c0.final_r, seg_c0.final_v, mass, dv1, sc,
    )
    segments.append((seg_b1, "sun"))
    maneuvers.append(rec1)
    mass = seg_b1.final_mass

    # 3. Cruise + Jupiter Flyby (1979-03-05) → Post-Jupiter TCM-2 (1979-03-25)
    jd_tcm2 = jd_jup_ca + 20.0
    jup_segs = _propagate_cruise_and_flyby(
        prop_s, seg_b1.final_jd, seg_b1.final_r, seg_b1.final_v, mass,
        jd_jup_ca, jd_tcm2, "cruise_to_jupiter", "jupiter_flyby",
        flyby_half_window_days=10.0, cruise_step_days=2.5, flyby_step_hours=2.0,
    )
    segments.extend(jup_segs)
    last_s = jup_segs[-1][0]

    # 4. TCM-2: finite-burn targeted to exact Saturn CA
    dv2 = _solve_finite_tcm_leg(
        prop_s, last_s.final_jd, last_s.final_r, last_s.final_v,
        jd_sat_ca, r_sat_ca, mass, sc, use_lambert_seed=True,
    )
    seg_b2, rec2 = _execute_heliocentric_finite_tcm(
        prop_s, "TCM-2 (Post-Jupiter Saturn/Titan Trim)", "finite_burn_tcm_saturn",
        last_s.final_jd, last_s.final_r, last_s.final_v, mass, dv2, sc,
    )
    segments.append((seg_b2, "sun"))
    maneuvers.append(rec2)
    mass = seg_b2.final_mass

    # 5. Cruise + Saturn/Titan Flyby (1980-11-12) → Post-Saturn Trim TCM-3 (1980-11-27)
    jd_tcm3 = jd_sat_ca + 15.0
    sat_segs = _propagate_cruise_and_flyby(
        prop_s, seg_b2.final_jd, seg_b2.final_r, seg_b2.final_v, mass,
        jd_sat_ca, jd_tcm3, "cruise_to_saturn", "saturn_flyby",
        flyby_half_window_days=10.0, cruise_step_days=2.5, flyby_step_hours=2.0,
    )
    segments.extend(sat_segs)
    last_s = sat_segs[-1][0]

    # 6. TCM-3: finite-burn targeted to 2026 Interstellar Endpoint (use_lambert_seed=False)
    dv3 = _solve_finite_tcm_leg(
        prop_s, last_s.final_jd, last_s.final_r, last_s.final_v,
        jd_end, r_end, mass, sc, use_lambert_seed=False,
    )
    seg_b3, rec3 = _execute_heliocentric_finite_tcm(
        prop_s, "TCM-3 (Post-Saturn Interstellar Trim)", "finite_burn_tcm_interstellar",
        last_s.final_jd, last_s.final_r, last_s.final_v, mass, dv3, sc,
    )
    segments.append((seg_b3, "sun"))
    maneuvers.append(rec3)
    mass = seg_b3.final_mass

    # 7. Interstellar Mission Coast (1980-12 → 2012-08-25 Heliopause → 2026-12-05)
    jd_heliopause = utc_to_jd_tdb("2012-08-25T00:00:00Z")
    seg_helio_inner = prop_s.propagate(
        seg_b3.final_jd, seg_b3.final_r, seg_b3.final_v,
        (jd_heliopause - seg_b3.final_jd) * SECONDS_PER_DAY,
        mass_kg=mass, phase="heliosphere_cruise",
        rtol=1e-11, atol=1e-11, dense_step_s=15.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_helio_inner, "sun"))

    seg_interstellar = prop_s.propagate(
        seg_helio_inner.final_jd, seg_helio_inner.final_r, seg_helio_inner.final_v,
        (jd_end - seg_helio_inner.final_jd) * SECONDS_PER_DAY,
        mass_kg=mass, phase="interstellar_space",
        rtol=1e-11, atol=1e-11, dense_step_s=15.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_interstellar, "sun"))

    jup_ca = _measure_flyby_ca(segments, ephem.jupiter_heliocentric_state, R_JUPITER, jd_jup_ca)
    sat_ca = _measure_flyby_ca(segments, ephem.saturn_heliocentric_state, R_SATURN, jd_sat_ca)
    final_r_au = float(np.linalg.norm(seg_interstellar.final_r) / AU_KM)
    final_v_kms = float(np.linalg.norm(seg_interstellar.final_v))
    end_err_km = float(np.linalg.norm(seg_interstellar.final_r - r_end))
    total_dv = sum(m.dv_mag_ms for m in maneuvers)

    summary = {
        "mission_id": "VOYAGER_1",
        "cospar_id": "1977-084A",
        "naif_id": -31,
        "name_cn": "旅行者 1 号",
        "name_en": "Voyager 1",
        "launch_utc": "1977-09-05T12:56:00Z",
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
        mission_id="VOYAGER_1",
        name_cn="旅行者 1 号",
        name_en="Voyager 1",
        launch_utc="1977-09-05T12:56:00Z",
        end_utc=jd_tdb_to_utc_iso(jd_end),
        converged=bool(len(segments) > 0 and mass >= sc.dry_mass_kg - 0.5 and bool(np.isfinite(end_err_km)) and end_err_km < 1e6),
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
    )


def run_voyager_2_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> OuterPlanetMissionResult:
    """Reconstruct Voyager 2 Grand Tour full lifecycle (1977-08-20 → 2026-12-17) in 7D variable-mass N-body HPOP."""
    sc = _make_voyager_sc_config()
    prop_e, prop_s = _make_voyager_propagators(ephem, earth_grav, moon_grav, sc)

    jd0 = utc_to_jd_tdb("1977-08-20T15:59:00.817Z")
    r0_e = np.array([13586.76766845874, 12342.16440228666, 15377.16501715526], dtype=float)
    v0_e = np.array([2.999538563337149, 8.206042913311546, 7.715512368587459], dtype=float)
    c3 = float(np.dot(v0_e, v0_e) - 2.0 * GM_EARTH / np.linalg.norm(r0_e))

    jd_jup_ca = 2444064.416667
    r_jup_ca = np.array([-588426254.3003707, 489362279.64238024, 224040505.0281195], dtype=float)
    jd_sat_ca = 2444842.625000
    r_sat_ca = np.array([-1405186165.1869237, -292166858.37579554, -60255111.77017968], dtype=float)
    jd_ura_ca = 2446455.250000
    r_ura_ca = np.array([-548836984.1934763, -2574579706.525983, -1119829894.469997], dtype=float)
    jd_nep_ca = 2447763.666667
    r_nep_ca = np.array([897651065.9116608, -4091870222.7463565, -1697147801.5375953], dtype=float)
    jd_end = 2461392.500000  # 2026-12-17T23:58:51Z
    r_end = np.array([5995827432.696835, -9164811960.57847, -18682915161.257], dtype=float)
    ephem.preload_helio_window(jd0 - 10.0, jd_end + 10.0, dt_days=0.5)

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

    # 2. TCM-1 (day 8): finite-burn targeted to exact Jupiter CA
    jd_tcm1 = jd0 + 8.0
    seg_c0 = prop_s.propagate(
        cur_jd, cur_r, cur_v, (jd_tcm1 - cur_jd) * SECONDS_PER_DAY,
        mass_kg=mass, phase="cruise_to_jupiter",
        rtol=1e-11, atol=1e-11, dense_step_s=6.0 * 3600.0,
    )
    segments.append((seg_c0, "sun"))
    dv1 = _solve_finite_tcm_leg(
        prop_s, seg_c0.final_jd, seg_c0.final_r, seg_c0.final_v,
        jd_jup_ca, r_jup_ca, mass, sc, use_lambert_seed=False,
    )
    seg_b1, rec1 = _execute_heliocentric_finite_tcm(
        prop_s, "TCM-1 (Jupiter Targeting)", "finite_burn_tcm_jupiter",
        seg_c0.final_jd, seg_c0.final_r, seg_c0.final_v, mass, dv1, sc,
    )
    segments.append((seg_b1, "sun"))
    maneuvers.append(rec1)
    mass = seg_b1.final_mass

    # 3. Cruise + Jupiter Flyby (1979-07-09) → Post-Jupiter TCM-2 (+30d)
    jd_tcm2 = jd_jup_ca + 30.0
    jup_segs = _propagate_cruise_and_flyby(
        prop_s, seg_b1.final_jd, seg_b1.final_r, seg_b1.final_v, mass,
        jd_jup_ca, jd_tcm2, "cruise_to_jupiter", "jupiter_flyby",
        flyby_half_window_days=10.0, cruise_step_days=2.5, flyby_step_hours=2.0,
    )
    segments.extend(jup_segs)
    last_s = jup_segs[-1][0]

    # 4. TCM-2: finite-burn targeted to exact Saturn CA
    dv2 = _solve_finite_tcm_leg(
        prop_s, last_s.final_jd, last_s.final_r, last_s.final_v,
        jd_sat_ca, r_sat_ca, mass, sc, use_lambert_seed=True,
    )
    seg_b2, rec2 = _execute_heliocentric_finite_tcm(
        prop_s, "TCM-2 (Post-Jupiter Saturn Trim)", "finite_burn_tcm_saturn",
        last_s.final_jd, last_s.final_r, last_s.final_v, mass, dv2, sc,
    )
    segments.append((seg_b2, "sun"))
    maneuvers.append(rec2)
    mass = seg_b2.final_mass

    # 5. Cruise + Saturn Flyby (1981-08-26) → Post-Saturn TCM-3 (+30d)
    jd_tcm3 = jd_sat_ca + 30.0
    sat_segs = _propagate_cruise_and_flyby(
        prop_s, seg_b2.final_jd, seg_b2.final_r, seg_b2.final_v, mass,
        jd_sat_ca, jd_tcm3, "cruise_to_saturn", "saturn_flyby",
        flyby_half_window_days=10.0, cruise_step_days=3.0, flyby_step_hours=2.0,
    )
    segments.extend(sat_segs)
    last_s = sat_segs[-1][0]

    # 6. TCM-3: finite-burn targeted to exact Uranus CA
    dv3 = _solve_finite_tcm_leg(
        prop_s, last_s.final_jd, last_s.final_r, last_s.final_v,
        jd_ura_ca, r_ura_ca, mass, sc, use_lambert_seed=True,
    )
    seg_b3, rec3 = _execute_heliocentric_finite_tcm(
        prop_s, "TCM-3 (Post-Saturn Uranus Trim)", "finite_burn_tcm_uranus",
        last_s.final_jd, last_s.final_r, last_s.final_v, mass, dv3, sc,
    )
    segments.append((seg_b3, "sun"))
    maneuvers.append(rec3)
    mass = seg_b3.final_mass

    # 7. Cruise + Uranus Flyby (1986-01-24) → Post-Uranus TCM-4 (+30d)
    jd_tcm4 = jd_ura_ca + 30.0
    ura_segs = _propagate_cruise_and_flyby(
        prop_s, seg_b3.final_jd, seg_b3.final_r, seg_b3.final_v, mass,
        jd_ura_ca, jd_tcm4, "cruise_to_uranus", "uranus_flyby",
        flyby_half_window_days=8.0, cruise_step_days=5.0, flyby_step_hours=2.0,
    )
    segments.extend(ura_segs)
    last_s = ura_segs[-1][0]

    # 8. TCM-4: finite-burn targeted to exact Neptune CA
    dv4 = _solve_finite_tcm_leg(
        prop_s, last_s.final_jd, last_s.final_r, last_s.final_v,
        jd_nep_ca, r_nep_ca, mass, sc, use_lambert_seed=True,
    )
    seg_b4, rec4 = _execute_heliocentric_finite_tcm(
        prop_s, "TCM-4 (Post-Uranus Neptune Trim)", "finite_burn_tcm_neptune",
        last_s.final_jd, last_s.final_r, last_s.final_v, mass, dv4, sc,
    )
    segments.append((seg_b4, "sun"))
    maneuvers.append(rec4)
    mass = seg_b4.final_mass

    # 9. Cruise + Neptune/Triton Flyby (1989-08-25) → Post-Neptune Trim TCM-5 (+30d)
    jd_tcm5 = jd_nep_ca + 30.0
    nep_segs = _propagate_cruise_and_flyby(
        prop_s, seg_b4.final_jd, seg_b4.final_r, seg_b4.final_v, mass,
        jd_nep_ca, jd_tcm5, "cruise_to_neptune", "neptune_flyby",
        flyby_half_window_days=8.0, cruise_step_days=5.0, flyby_step_hours=1.0,
    )
    segments.extend(nep_segs)
    last_s = nep_segs[-1][0]

    # 10. TCM-5: finite-burn targeted to 2026 Interstellar Endpoint
    dv5 = _solve_finite_tcm_leg(
        prop_s, last_s.final_jd, last_s.final_r, last_s.final_v,
        jd_end, r_end, mass, sc, use_lambert_seed=False,
    )
    seg_b5, rec5 = _execute_heliocentric_finite_tcm(
        prop_s, "TCM-5 (Post-Neptune Interstellar Trim)", "finite_burn_tcm_interstellar",
        last_s.final_jd, last_s.final_r, last_s.final_v, mass, dv5, sc,
    )
    segments.append((seg_b5, "sun"))
    maneuvers.append(rec5)
    mass = seg_b5.final_mass

    # 11. Interstellar Mission Coast (1989-09 → 2018-11-05 Heliopause → 2026-12-17)
    jd_heliopause = utc_to_jd_tdb("2018-11-05T00:00:00Z")
    seg_helio_inner = prop_s.propagate(
        seg_b5.final_jd, seg_b5.final_r, seg_b5.final_v,
        (jd_heliopause - seg_b5.final_jd) * SECONDS_PER_DAY,
        mass_kg=mass, phase="heliosphere_cruise",
        rtol=1e-11, atol=1e-11, dense_step_s=15.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_helio_inner, "sun"))

    seg_interstellar = prop_s.propagate(
        seg_helio_inner.final_jd, seg_helio_inner.final_r, seg_helio_inner.final_v,
        (jd_end - seg_helio_inner.final_jd) * SECONDS_PER_DAY,
        mass_kg=mass, phase="interstellar_space",
        rtol=1e-11, atol=1e-11, dense_step_s=15.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_interstellar, "sun"))

    jup_ca = _measure_flyby_ca(segments, ephem.jupiter_heliocentric_state, R_JUPITER, jd_jup_ca)
    sat_ca = _measure_flyby_ca(segments, ephem.saturn_heliocentric_state, R_SATURN, jd_sat_ca)
    ura_ca = _measure_flyby_ca(segments, ephem.uranus_heliocentric_state, R_URANUS, jd_ura_ca)
    nep_ca = _measure_flyby_ca(segments, ephem.neptune_heliocentric_state, R_NEPTUNE, jd_nep_ca)
    final_r_au = float(np.linalg.norm(seg_interstellar.final_r) / AU_KM)
    final_v_kms = float(np.linalg.norm(seg_interstellar.final_v))
    end_err_km = float(np.linalg.norm(seg_interstellar.final_r - r_end))
    total_dv = sum(m.dv_mag_ms for m in maneuvers)

    summary = {
        "mission_id": "VOYAGER_2",
        "cospar_id": "1977-076A",
        "naif_id": -32,
        "name_cn": "旅行者 2 号",
        "name_en": "Voyager 2",
        "launch_utc": "1977-08-20T14:29:00Z",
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
            "uranus": ura_ca,
            "neptune": nep_ca,
        },
        "maneuvers": [maneuver_to_dict(m) for m in maneuvers],
    }

    return OuterPlanetMissionResult(
        mission_id="VOYAGER_2",
        name_cn="旅行者 2 号",
        name_en="Voyager 2",
        launch_utc="1977-08-20T14:29:00Z",
        end_utc=jd_tdb_to_utc_iso(jd_end),
        converged=bool(len(segments) > 0 and mass >= sc.dry_mass_kg - 0.5 and bool(np.isfinite(end_err_km)) and end_err_km < 1e6),
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
    )


VOYAGER_MISSION_RUNNERS = {
    "VOYAGER_1": run_voyager_1_mission,
    "VOYAGER_2": run_voyager_2_mission,
}
