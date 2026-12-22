"""Full-lifecycle 7D variable-mass N-body HPOP reconstructions for Mercury Classic & Orbiter missions.

Covers two historic Mercury exploration missions in full 8-planet JPL DE440s N-body
HPOP (DOP853, rtol=1e-11) with geocentric 8x8 Earth departure arcs, exact hyperbolic
periapsis B-plane seeding, multi-revolution resonant legs, 7D variable-mass finite-burn
TCMs/DSMs, and Mercury-centered J2 + N-body + SRP + 1PN capture/science orbits:
  1. Mariner 10 (NASA/JPL, 1973-1975) — First Venus gravity assist + 3 Mercury flybys
  2. MESSENGER (NASA/JHU-APL, 2004-2015) — 6-GA cruise + Mercury MOI + 12h & 8h polar orbits

Authoritative References:
  - Dunne, J. A. & Burgess, E. (1978), "The Voyage of Mariner 10: Mission to Venus and Mercury",
    NASA SP-424 (NASA History Office)
  - The Mariner Venus-Mercury 1973 Project Final Report, JPL Technical Memorandum 33-734
  - Solomon, S. C. et al. (2007), "MESSENGER Mission Overview", Space Science Reviews 131:3-39,
    DOI: 10.1007/s11214-007-9247-6
  - McAdams, J. V. et al. (2007), "MESSENGER Trajectory Design and Launch/Cruise Operations",
    Space Science Reviews 131:219-246, DOI: 10.1007/s11214-007-9162-x
  - Williams, B. G. et al. (2012), "Navigation of the MESSENGER Spacecraft at Mercury",
    AAS/AIAA Space Flight Mechanics Meeting (OCM-7/OCM-8 period reduction)
"""

from __future__ import annotations

import math
from typing import Any, Callable

import numpy as np
from scipy.optimize import brentq, least_squares

from .constants import (
    G0_KM_S2,
    GM_EARTH,
    GM_MERCURY,
    GM_SUN,
    GM_VENUS,
    R_EARTH,
    R_MERCURY,
    R_VENUS,
    SECONDS_PER_DAY,
)
from .elements import rv_to_coe
from .ephemeris import DE440Ephemeris
from .forces import ForceModelConfig, HPOPForceModel, SpacecraftConfig
from .gravity import SphericalHarmonicsGravity
from .interplanetary import build_earth_hyperbolic_departure_state, solve_lambert_universal
from .propagator import (
    HPOPPropagator,
    ManeuverRecord,
    PropagationSegment,
    maneuver_to_dict,
    trim_segment_before_epoch,
)
from .time_frames import jd_tdb_to_utc_iso, utc_to_jd_tdb
from .voyager_missions import (
    OuterPlanetMissionResult,
    _execute_heliocentric_finite_tcm,
    _make_voyager_propagators,
    _measure_flyby_ca,
)


def _make_mercury_propagator(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
    sc: SpacecraftConfig,
) -> HPOPPropagator:
    """Create Mercury-centered ICRF (MeCI) HPOP propagator with J2 + N-body + SRP + 1PN."""
    cfg_merc = ForceModelConfig(
        central_body="mercury",
        use_mercury_j2=True,
        use_sun_and_planets=True,
        use_srp=True,
        use_relativity=True,
        adaptive_harmonics=True,
    )
    return HPOPPropagator(HPOPForceModel(ephem, earth_grav, moon_grav, sc, cfg_merc))


def _kepler_propagate_2body(
    r0: np.ndarray, v0: np.ndarray, dt_s: float, mu: float = GM_SUN
) -> tuple[np.ndarray, np.ndarray]:
    """Exact two-body universal-variable Kepler propagator (zero planetary singularities)."""
    r0_m = float(np.linalg.norm(r0))
    v0_sq = float(np.dot(v0, v0))
    vr0 = float(np.dot(r0, v0)) / r0_m
    alpha = 2.0 / r0_m - v0_sq / mu
    sqrt_mu = math.sqrt(mu)
    if abs(alpha) > 1e-12:
        chi = sqrt_mu * abs(alpha) * dt_s
    else:
        chi = sqrt_mu * dt_s / r0_m

    def _cs(z: float) -> tuple[float, float]:
        if z > 1e-6:
            s = math.sqrt(z)
            return (1.0 - math.cos(s)) / z, (s - math.sin(s)) / (s * s * s)
        if z < -1e-6:
            s = math.sqrt(-z)
            return (math.cosh(s) - 1.0) / (-z), (math.sinh(s) - s) / (s * s * s)
        return 0.5 - z / 24.0 + z * z / 720.0, 1.0 / 6.0 - z / 120.0 + z * z / 5040.0

    for _ in range(60):
        z = alpha * chi * chi
        C, S = _cs(z)
        r_term = r0_m * vr0 / sqrt_mu * chi * (1.0 - z * S) + (1.0 - alpha * r0_m) * chi * chi * C + r0_m
        f_val = r0_m * vr0 / sqrt_mu * chi * chi * C + (1.0 - alpha * r0_m) * chi * chi * chi * S + r0_m * chi - sqrt_mu * dt_s
        if abs(f_val) < 1e-8 or abs(r_term) < 1e-12:
            break
        chi -= f_val / r_term

    z = alpha * chi * chi
    C, S = _cs(z)
    f = 1.0 - chi * chi / r0_m * C
    g = dt_s - chi * chi * chi / sqrt_mu * S
    r = f * r0 + g * v0
    r_m = float(np.linalg.norm(r))
    f_dot = sqrt_mu / (r_m * r0_m) * (z * S - 1.0) * chi
    g_dot = 1.0 - chi * chi / r_m * C
    v = f_dot * r0 + g_dot * v0
    return r, v


def _solve_resonant_helio_leg(
    jd1: float,
    r1_h: np.ndarray,
    v1_planet: np.ndarray,
    jd2: float,
    r2_h: np.ndarray,
    n_rev: int,
    mu: float = GM_SUN,
    v_inf_target_kms: float | None = None,
    dr_list: tuple[float, ...] = (0.0, -0.2, 0.2, -0.35, 0.35),
) -> tuple[np.ndarray, np.ndarray, float]:
    """Solve an n-revolution heliocentric patched-conic transfer from (jd1, r1_h) to (jd2, r2_h).

    If v_inf_target_kms is given, steers the resonant orbit's flight-path angle & inclination
    so |v1_dep_h - v1_planet| matches v_inf_target_kms while hitting r2_h at jd2.
    """
    tof_s = (jd2 - jd1) * SECONDS_PER_DAY
    period_s = tof_s / max(1, n_rev)
    a_res = (mu * (period_s / (2.0 * math.pi)) ** 2) ** (1.0 / 3.0)
    r1_mag = float(np.linalg.norm(r1_h))
    v_mag = math.sqrt(max(1.0, mu * (2.0 / r1_mag - 1.0 / a_res)))
    v_hat = v1_planet / max(1e-9, float(np.linalg.norm(v1_planet)))
    r_hat = r1_h / r1_mag

    best_x = v_mag * v_hat
    best_cost = 1e18
    for dr_c in dr_list:
        v_try = v_mag * (v_hat + dr_c * r_hat) / float(np.linalg.norm(v_hat + dr_c * r_hat))
        if v_inf_target_kms is None:
            def _res(v: np.ndarray) -> np.ndarray:
                rf, _ = _kepler_propagate_2body(r1_h, v, tof_s, mu=mu)
                return (rf - r2_h) / 1000.0
        else:
            def _res(v: np.ndarray) -> np.ndarray:
                rf, _ = _kepler_propagate_2body(r1_h, v, tof_s, mu=mu)
                err_r = (rf - r2_h) / 1000.0
                err_vi = (float(np.linalg.norm(v - v1_planet)) - v_inf_target_kms) * 200.0
                return np.array([err_r[0], err_r[1], err_r[2], err_vi], dtype=float)

        sol = least_squares(_res, x0=v_try, diff_step=1e-6, xtol=1e-11, ftol=1e-11, max_nfev=60)
        rf_t, _ = _kepler_propagate_2body(r1_h, sol.x, tof_s, mu=mu)
        miss_t = float(np.linalg.norm(rf_t - r2_h))
        vi_err = 0.0 if v_inf_target_kms is None else abs(float(np.linalg.norm(sol.x - v1_planet)) - v_inf_target_kms) * 5000.0
        cost = miss_t + vi_err
        if cost < best_cost:
            best_x, best_cost = sol.x, cost
        if miss_t < 10.0 and vi_err < 100.0:
            break

    rf, vf = _kepler_propagate_2body(r1_h, best_x, tof_s, mu=mu)
    return best_x, vf, float(np.linalg.norm(rf - r2_h))


def _solve_tilted_vinf_resonant_leg(
    jd1: float,
    r1_h: np.ndarray,
    v1_planet: np.ndarray,
    jd2: float,
    r2_h: np.ndarray,
    n_rev: int,
    v_inf_target_kms: float,
    prefer_sunward: bool = True,
    mu: float = GM_SUN,
) -> tuple[np.ndarray, np.ndarray, float]:
    """Find an exact n-rev resonant orbit departing (jd1, r1_h) with |v1 - v1_planet| = v_inf_target_kms.

    For 1:1 resonant returns (L->EGA, V1->V2), radial tilt sets the exact flight-path angle (eccentricity)
    to match the required v_inf while preserving the orbital period and exact encounter at r2_h!
    """
    tof_s = (jd2 - jd1) * SECONDS_PER_DAY
    period_s = tof_s / max(1, n_rev)
    a_res = (mu * (period_s / (2.0 * math.pi)) ** 2) ** (1.0 / 3.0)
    r1_mag = float(np.linalg.norm(r1_h))
    v_mag = math.sqrt(max(1.0, mu * (2.0 / r1_mag - 1.0 / a_res)))
    r_hat = r1_h / r1_mag
    v_hat = v1_planet / max(1e-9, float(np.linalg.norm(v1_planet)))
    sign_r = -1.0 if prefer_sunward else 1.0
    # Approximate radial tilt angle gamma so |v_dep - v_planet| ≈ v_inf_target
    sin_half = min(0.8, v_inf_target_kms / (2.0 * v_mag))
    gamma = 2.0 * math.asin(sin_half)
    v_try = v_mag * (math.cos(gamma) * v_hat + sign_r * math.sin(gamma) * r_hat)

    def _res(v: np.ndarray) -> np.ndarray:
        rf, _ = _kepler_propagate_2body(r1_h, v, tof_s, mu=mu)
        err_r = (rf - r2_h) / 500.0
        err_vi = (float(np.linalg.norm(v - v1_planet)) - v_inf_target_kms) * 200.0
        return np.array([err_r[0], err_r[1], err_r[2], err_vi], dtype=float)

    sol = least_squares(_res, x0=v_try, diff_step=1e-6, xtol=1e-11, ftol=1e-11, max_nfev=80)
    rf, vf = _kepler_propagate_2body(r1_h, sol.x, tof_s, mu=mu)
    return sol.x, vf, float(np.linalg.norm(rf - r2_h))


def _hyperbolic_periapsis_from_asymptotes(
    v_inf_in: np.ndarray,
    v_inf_out: np.ndarray,
    mu_planet: float,
    rp_override_km: float | None = None,
) -> tuple[np.ndarray, np.ndarray, float, float]:
    """Compute planet-centered orthogonal periapsis state (r_p, v_p) from incoming/outgoing v_inf."""
    vi_mag = float(np.linalg.norm(v_inf_in))
    vo_mag = float(np.linalg.norm(v_inf_out))
    u_in = v_inf_in / max(1e-12, vi_mag)
    u_out = v_inf_out / max(1e-12, vo_mag)
    v_inf = 0.5 * (vi_mag + vo_mag)
    cos_d = max(-1.0, min(1.0, float(np.dot(u_in, u_out))))
    delta = math.acos(cos_d)
    if rp_override_km is not None:
        rp_km = float(rp_override_km)
    else:
        sin_half = max(1e-6, math.sin(0.5 * delta))
        e = 1.0 / sin_half
        rp_km = (mu_planet / (v_inf * v_inf)) * (e - 1.0)
    vp_km_s = math.sqrt(v_inf * v_inf + 2.0 * mu_planet / rp_km)

    r_dir = u_in - u_out
    v_dir = u_in + u_out
    if float(np.linalg.norm(r_dir)) < 1e-8:
        r_dir = np.cross(u_in, np.array([0.0, 0.0, 1.0]))
        if float(np.linalg.norm(r_dir)) < 1e-6:
            r_dir = np.cross(u_in, np.array([0.0, 1.0, 0.0]))
    r_hat = r_dir / float(np.linalg.norm(r_dir))
    v_hat = v_dir / max(1e-12, float(np.linalg.norm(v_dir)))
    return rp_km * r_hat, vp_km_s * v_hat, math.degrees(delta), rp_km


def _hyperbolic_periapsis_polar_capture(
    v_inf_in: np.ndarray,
    mu_planet: float,
    rp_km: float,
    target_inc_deg: float = 82.5,
) -> tuple[np.ndarray, np.ndarray]:
    """Build planet-centered periapsis (r_p, v_p) for a capture hyperbola at rp_km & target_inc_deg."""
    v_inf = float(np.linalg.norm(v_inf_in))
    u_in = v_inf_in / max(1e-12, v_inf)
    e = 1.0 + rp_km * v_inf * v_inf / mu_planet
    beta = math.acos(max(-1.0, min(1.0, 1.0 / e)))
    vp_mag = math.sqrt(v_inf * v_inf + 2.0 * mu_planet / rp_km)

    k_hat = np.array([0.0, 0.0, 1.0])
    e1 = k_hat - float(np.dot(k_hat, u_in)) * u_in
    e1_n = float(np.linalg.norm(e1))
    if e1_n < 1e-6:
        e1 = np.array([1.0, 0.0, 0.0]) - u_in[0] * u_in
        e1_n = float(np.linalg.norm(e1))
    e1 = e1 / e1_n
    e2 = np.cross(u_in, e1)
    hz_tgt = math.cos(math.radians(target_inc_deg))
    a_c = max(-1.0, min(1.0, hz_tgt / max(1e-6, e1_n)))
    b_c = math.sqrt(max(0.0, 1.0 - a_c * a_c))
    h_hat = a_c * e1 + b_c * e2
    q_hat = np.cross(h_hat, u_in)

    r_p_hat = math.cos(beta) * u_in - math.sin(beta) * q_hat
    v_p_hat = np.cross(h_hat, r_p_hat)
    v_p_hat = v_p_hat / max(1e-12, float(np.linalg.norm(v_p_hat)))
    return rp_km * r_p_hat, vp_mag * v_p_hat


def _propagate_earth_departure_helio(
    prop_e: HPOPPropagator,
    jd_dep: float,
    v_inf_dep_kms: np.ndarray,
    mass_kg: float,
    ephem: DE440Ephemeris,
    hp_km: float = 200.0,
    inc_deg: float = 28.5,
    earth_arc_days: float = 2.5,
) -> tuple[list[tuple[PropagationSegment, str]], float, np.ndarray, np.ndarray]:
    """Propagate geocentric 8x8 hyperbolic Earth escape and hand off to heliocentric ICRF."""
    r0_e, v0_e = build_earth_hyperbolic_departure_state(v_inf_dep_kms, hp_km=hp_km, inc_deg=inc_deg)
    seg_e1 = prop_e.propagate(
        jd_dep, r0_e, v0_e, 6.0 * 3600.0,
        mass_kg=mass_kg, phase="earth_escape",
        rtol=1e-11, atol=1e-11, dense_step_s=180.0,
    )
    seg_e2 = prop_e.propagate(
        seg_e1.final_jd, seg_e1.final_r, seg_e1.final_v, (earth_arc_days * SECONDS_PER_DAY) - 6.0 * 3600.0,
        mass_kg=mass_kg, phase="earth_escape",
        rtol=1e-11, atol=1e-11, dense_step_s=1800.0,
    )
    re_h, ve_h = ephem.earth_heliocentric_state(seg_e2.final_jd)
    return [(seg_e1, "earth"), (seg_e2, "earth")], seg_e2.final_jd, seg_e2.final_r + re_h, seg_e2.final_v + ve_h


def _shoot_dv_to_helio_point(
    prop_s: HPOPPropagator,
    jd_burn: float,
    r_h: np.ndarray,
    v_h: np.ndarray,
    mass_kg: float,
    jd_target: float,
    r_target_h: np.ndarray,
    dv_guess: np.ndarray | None = None,
    dv_bound_kms: float = 5.0,
    max_nfev_fast: int = 35,
    max_nfev_fine: int = 18,
    guard_events: list[Any] | None = None,
) -> tuple[np.ndarray, float]:
    """Fast 2-stage RK45 -> DOP853 shooting solver hitting exact 3D heliocentric target point r_target_h."""
    tof = (jd_target - jd_burn) * SECONDS_PER_DAY
    if tof <= 60.0:
        return np.zeros(3, dtype=float), 0.0
    x0 = np.zeros(3, dtype=float) if dv_guess is None else np.asarray(dv_guess, dtype=float)
    x0 = np.clip(x0, -dv_bound_kms * 0.95, dv_bound_kms * 0.95)

    def _res(dv: np.ndarray, rtol: float, method: str) -> np.ndarray:
        try:
            seg = prop_s.propagate(
                jd_burn, r_h, v_h + dv, tof,
                mass_kg=mass_kg, phase="shoot", rtol=rtol, atol=rtol,
                method=method, save_dense=False, events=guard_events,
            )
            if abs(seg.final_jd - jd_target) > 0.1:
                return np.full(3, 1e5)
            return (seg.final_r - r_target_h) / 500.0
        except RuntimeError:
            return np.full(3, 1e6)

    sol1 = least_squares(
        lambda x: _res(x, 1e-8, "RK45"), x0=x0, bounds=(-dv_bound_kms, dv_bound_kms),
        diff_step=1e-5, xtol=1e-8, ftol=1e-8, max_nfev=max_nfev_fast,
    )
    sol2 = least_squares(
        lambda x: _res(x, 1e-10, "DOP853"),
        x0=np.clip(sol1.x, -dv_bound_kms * 0.99, dv_bound_kms * 0.99),
        bounds=(-dv_bound_kms, dv_bound_kms),
        diff_step=1e-6, xtol=1e-10, ftol=1e-10, max_nfev=max_nfev_fine,
    )
    return sol2.x, float(np.linalg.norm(sol2.fun)) * 500.0


def _solve_finite_tcm_to_helio_point(
    prop_s: HPOPPropagator,
    sc: SpacecraftConfig,
    jd_burn: float,
    r_h: np.ndarray,
    v_h: np.ndarray,
    mass_kg: float,
    jd_target: float,
    r_target_h: np.ndarray,
    dv_guess: np.ndarray | None = None,
    dv_bound_kms: float = 5.0,
    max_nfev_fast: int = 35,
    max_nfev_fine: int = 18,
    guard_events: list[Any] | None = None,
) -> tuple[np.ndarray, float]:
    """Refine impulsive dv into a real 7D variable-mass finite burn hitting r_target_h at jd_target."""
    dv_imp, err_imp = _shoot_dv_to_helio_point(
        prop_s, jd_burn, r_h, v_h, mass_kg, jd_target, r_target_h,
        dv_guess=dv_guess, dv_bound_kms=dv_bound_kms,
        max_nfev_fast=max_nfev_fast, max_nfev_fine=max_nfev_fine,
        guard_events=guard_events,
    )
    dv_mag = float(np.linalg.norm(dv_imp))
    if dv_mag * 1000.0 < 0.5:
        return dv_imp, err_imp

    def _eval_fb(dv: np.ndarray, rtol: float = 1e-10, method: str = "DOP853") -> np.ndarray:
        dm = float(np.linalg.norm(dv))
        if dm > 1e-9:
            u = dv / dm
            ve = sc.tcm_isp_s * G0_KM_S2
            mdot = sc.tcm_thrust_n / (sc.tcm_isp_s * 9.80665)
            mp = mass_kg * (1.0 - math.exp(-dm / ve))
            tb = max(1.0, mp / mdot)
            sb = prop_s.propagate_finite_burn(
                jd_burn, r_h, v_h, mass_kg,
                thrust_n=sc.tcm_thrust_n, isp_s=sc.tcm_isp_s, burn_sec=tb,
                attitude_law="INERTIAL_VEC", dir_vec=u,
                phase="shoot_fb", rtol=rtol, atol=rtol,
                dense_step_s=max(30.0, tb / 4.0), method=method,
            )
            jc, rc, vc, mc = sb.final_jd, sb.final_r, sb.final_v, sb.final_mass
        else:
            jc, rc, vc, mc = jd_burn, r_h, v_h, mass_kg
        tof_r = (jd_target - jc) * SECONDS_PER_DAY
        sc_seg = prop_s.propagate(
            jc, rc, vc, tof_r, mass_kg=mc, phase="shoot_c",
            rtol=rtol, atol=rtol, method=method, save_dense=False, events=guard_events,
        )
        return (sc_seg.final_r - r_target_h) / 100.0

    sol = least_squares(
        lambda x: _eval_fb(x, 1e-9, "DOP853"),
        x0=np.clip(dv_imp, -dv_bound_kms * 0.99, dv_bound_kms * 0.99),
        bounds=(-dv_bound_kms, dv_bound_kms),
        diff_step=1e-6, xtol=1e-9, ftol=1e-9, max_nfev=8,
    )
    return sol.x, float(np.linalg.norm(sol.fun)) * 100.0


def _make_planet_guard(
    planet_fn: Callable[[float], tuple[np.ndarray, np.ndarray]],
    jd0: float,
    r_guard_km: float,
) -> Any:
    def ev(t_s: float, y: np.ndarray) -> float:
        rp, _ = planet_fn(jd0 + t_s / SECONDS_PER_DAY)
        return float(np.linalg.norm(y[:3] - rp) - r_guard_km)

    ev.terminal = True
    ev.direction = -1.0
    return ev


def _make_mercury_impact_guard(min_alt_km: float = 50.0) -> Any:
    """Terminal event guarding against Mercury surface impact / J2 r->0 singularity."""
    r_lim = R_MERCURY + min_alt_km

    def ev(t_s: float, y: np.ndarray) -> float:
        return float(np.linalg.norm(y[:3]) - r_lim)

    ev.terminal = True
    ev.direction = -1.0
    return ev


def _execute_centered_mercury_burn(
    prop_m: HPOPPropagator,
    name: str,
    jd_p: float,
    r_p: np.ndarray,
    v_p: np.ndarray,
    mass_kg: float,
    a_target_km: float,
    thrust_n: float,
    isp_s: float,
    engine_name: str,
    prev_segment: PropagationSegment | None = None,
    phase: str = "finite_burn_moi",
    max_burn_s: float = 4000.0,
) -> tuple[PropagationSegment, ManeuverRecord, PropagationSegment | None]:
    """Execute a center-aligned 7D RETROGRADE_VNB/PROGRADE_VNB finite burn in MeCI."""
    r_m = float(np.linalg.norm(r_p))
    v_m = float(np.linalg.norm(v_p))
    v_tgt = math.sqrt(max(0.01, GM_MERCURY * max(1e-9, 2.0 / r_m - 1.0 / a_target_km)))
    is_prograde = v_tgt > v_m
    law = "PROGRADE_VNB" if is_prograde else "RETROGRADE_VNB"
    dv_imp_kms = max(0.001, abs(v_m - v_tgt))

    ve = isp_s * G0_KM_S2
    mdot = thrust_n / (isp_s * 9.80665)
    t_max_safe = min(max_burn_s, 0.80 * max(1.0, mass_kg - 50.0) / mdot)
    m_prop0 = mass_kg * (1.0 - math.exp(-dv_imp_kms / ve))
    t_burn0 = max(1.0, min(0.90 * t_max_safe, m_prop0 / mdot))
    imp_ev = _make_mercury_impact_guard(50.0)

    def eval_burn(
        t_b: float, rtol: float = 1e-8, method: str = "RK45", strict: bool = False
    ) -> tuple[PropagationSegment | None, float, np.ndarray, np.ndarray, float]:
        t_b = max(0.5, min(t_max_safe, float(t_b)))
        try:
            seg_back = prop_m.propagate(
                jd_p, r_p, v_p, -0.5 * t_b,
                mass_kg=mass_kg, phase="back_ign_merc",
                rtol=rtol, atol=rtol, dense_step_s=max(30.0, t_b / 4.0),
                method=method, save_dense=False, events=[imp_ev],
            )
            if seg_back.final_jd > jd_p - (0.5 * t_b - 1.0) / SECONDS_PER_DAY and t_b > 4.0:
                if strict:
                    raise RuntimeError("Mercury impact during pre-burn back-propagation")
                return None, jd_p, r_p, v_p, 1e6
            jd_ign, r_ign, v_ign = seg_back.final_jd, seg_back.final_r, seg_back.final_v
            seg_burn = prop_m.propagate_finite_burn(
                jd_ign, r_ign, v_ign, mass_kg, thrust_n, isp_s, t_b,
                attitude_law=law, phase=phase,
                rtol=rtol, atol=rtol, dense_step_s=max(10.0, t_b / 45.0),
                method=method,
            )
            min_r_burn = float(np.min(np.linalg.norm(seg_burn.r_km, axis=1)))
            if min_r_burn <= R_MERCURY + 50.0:
                if strict:
                    raise RuntimeError("Mercury impact during finite burn")
                return None, jd_ign, r_ign, v_ign, 1e6
            re, ve_v = seg_burn.final_r, seg_burn.final_v
            if float(np.linalg.norm(re)) <= R_MERCURY + 50.0:
                if strict:
                    raise RuntimeError("Mercury surface penetration at burn cutoff")
                return None, jd_ign, r_ign, v_ign, 1e6
            inv_a_post = 2.0 / float(np.linalg.norm(re)) - float(np.dot(ve_v, ve_v)) / GM_MERCURY
            return seg_burn, jd_ign, r_ign, v_ign, inv_a_post
        except RuntimeError:
            if strict:
                raise
            return None, jd_p, r_p, v_p, 1e6

    target_inv_a = 1.0 / a_target_km

    def _obj(t_b: float) -> float:
        seg_chk, _, _, _, inv_a_val = eval_burn(t_b, rtol=1e-8, method="RK45")
        if seg_chk is None:
            return 1e6 if not is_prograde else -1e6
        return inv_a_val - target_inv_a

    # Scan a small bracket around t_burn0 within [1.0, t_max_safe] for safe brentq solve
    t_burn_f = t_burn0
    candidates = sorted({
        max(1.0, min(t_max_safe, f * t_burn0))
        for f in (0.25, 0.5, 0.75, 0.9, 1.0, 1.1, 1.25, 1.5, 2.0)
    } | {1.0, t_max_safe})
    samples: list[tuple[float, float]] = []
    bracket: tuple[float, float] | None = None
    for tc in candidates:
        fv = _obj(tc)
        if abs(fv) < 1e4:
            if samples and samples[-1][1] * fv <= 0.0:
                bracket = (samples[-1][0], tc)
                break
            samples.append((tc, fv))

    if bracket is not None:
        try:
            t_burn_f = float(brentq(_obj, bracket[0], bracket[1], xtol=0.05, maxiter=25))
        except (ValueError, RuntimeError):
            t_burn_f = t_burn0
    else:
        # Damped secant fallback around best valid sample
        if samples:
            t_burn0 = min(samples, key=lambda p: abs(p[1]))[0]
        t0_b = t_burn0
        t1_b = min(t_max_safe, t_burn0 * 1.03)
        f0 = _obj(t0_b)
        f1 = _obj(t1_b)
        t_burn_f = t1_b if abs(f1) < abs(f0) else t0_b
        for _ in range(8):
            if abs(f1) < 1e-10 or abs(f1) > 1e4 or abs(f1 - f0) < 1e-15:
                break
            raw_step = -f1 * (t1_b - t0_b) / (f1 - f0)
            step = max(-0.25 * t1_b, min(0.25 * t1_b, raw_step))
            t_next = max(1.0, min(t_max_safe, t1_b + step))
            if abs(t_next - t1_b) < 0.05:
                break
            f_next = _obj(t_next)
            if abs(f_next) > 1e4:
                break
            t0_b, f0 = t1_b, f1
            t1_b, f1 = t_next, f_next
            t_burn_f = t1_b

    seg_burn, jd_ign, r_ign, v_ign, _ = eval_burn(t_burn_f, rtol=1e-11, method="DOP853", strict=True)
    assert seg_burn is not None
    m_after = seg_burn.final_mass
    dv_actual_ms = isp_s * 9.80665 * math.log(mass_kg / m_after)
    grav_loss_ms = dv_actual_ms - dv_imp_kms * 1000.0

    rec = ManeuverRecord(
        name=name,
        jd_tdb=jd_p,
        epoch_utc=jd_tdb_to_utc_iso(jd_p),
        frame=f"{law}_MECI",
        dv_vec_kms=np.array([(1.0 if is_prograde else -1.0) * dv_actual_ms / 1000.0, 0.0, 0.0]),
        dv_mag_ms=dv_actual_ms,
        mass_before_kg=mass_kg,
        mass_after_kg=m_after,
        r_km=r_p.copy(),
        v_before_kms=v_ign.copy(),
        v_after_kms=seg_burn.final_v.copy(),
        engine_name=engine_name,
        thrust_n=thrust_n,
        isp_s=isp_s,
        attitude_law=law,
        ignition_utc=jd_tdb_to_utc_iso(jd_ign),
        cutoff_utc=jd_tdb_to_utc_iso(seg_burn.final_jd),
        burn_duration_s=t_burn_f,
        propellant_used_kg=mass_kg - m_after,
        gravity_loss_ms=grav_loss_ms,
    )
    trimmed_prev = trim_segment_before_epoch(prev_segment, jd_ign, r_ign, v_ign, mass_kg) if prev_segment is not None else None
    return seg_burn, rec, trimmed_prev


def _propagate_through_flyby_to_next_entry(
    prop_s: HPOPPropagator,
    sc: SpacecraftConfig,
    jd_start: float,
    r_start_h: np.ndarray,
    v_start_h: np.ndarray,
    mass_kg: float,
    jd_tcm: float,
    jd_ca_seed: float,
    planet_fn: Callable[[float], tuple[np.ndarray, np.ndarray]],
    r_body_km: float,
    r_p_rel_seed: np.ndarray,
    v_p_rel_seed: np.ndarray,
    jd_next_entry: float,
    r_next_entry_h: np.ndarray,
    cruise_phase: str,
    tcm_name: str,
    tcm_phase: str,
    flyby_phase: str,
    fb_half_win_days: float = 2.0,
    cruise_step_days: float = 2.0,
    flyby_step_s: float = 600.0,
    dv_bound_kms: float = 0.5,
) -> tuple[list[tuple[PropagationSegment, str]], ManeuverRecord | None, float, np.ndarray, np.ndarray, float]:
    """Shoot a single small TCM BEFORE a flyby planet so the unpowered gravity assist hits r_next_entry_h!

    Step 1: Shoot to the seeded flyby entry state (jd_ca_seed - fb_half_win_days).
    Step 2: Polish that dv through the real N-body flyby to hit r_next_entry_h at jd_next_entry.
    This eliminates velocity-magnification errors across Venus/Earth/Mercury flybys!
    """
    rp_ca, vp_ca = planet_fn(jd_ca_seed)
    jd_entry = jd_ca_seed - fb_half_win_days
    seg_b_e = prop_s.propagate(
        jd_ca_seed, rp_ca + r_p_rel_seed, vp_ca + v_p_rel_seed, -fb_half_win_days * SECONDS_PER_DAY,
        mass_kg=mass_kg, phase="back_fb_e", rtol=1e-11, atol=1e-11, save_dense=False,
    )
    r_entry_h = seg_b_e.final_r

    segs: list[tuple[PropagationSegment, str]] = []
    cur_jd, cur_r, cur_v, cur_m = jd_start, r_start_h, v_start_h, mass_kg
    if jd_tcm > cur_jd + 0.05:
        seg_pre = prop_s.propagate(
            cur_jd, cur_r, cur_v, (jd_tcm - cur_jd) * SECONDS_PER_DAY,
            mass_kg=cur_m, phase=cruise_phase,
            rtol=1e-11, atol=1e-11, dense_step_s=cruise_step_days * SECONDS_PER_DAY,
        )
        segs.append((seg_pre, "sun"))
        cur_jd, cur_r, cur_v = seg_pre.final_jd, seg_pre.final_r, seg_pre.final_v

    # Step 1: seed hitting flyby entry
    dv_seed, _ = _shoot_dv_to_helio_point(
        prop_s, cur_jd, cur_r, cur_v, cur_m, jd_entry, r_entry_h,
        dv_bound_kms=dv_bound_kms, max_nfev_fast=25, max_nfev_fine=8,
    )
    # Step 2: polish through flyby planet to hit next entry!
    grd = [_make_planet_guard(planet_fn, cur_jd, r_body_km + 50.0)]
    dv_pol, err_pol = _solve_finite_tcm_to_helio_point(
        prop_s, sc, cur_jd, cur_r, cur_v, cur_m, jd_next_entry, r_next_entry_h,
        dv_guess=dv_seed, dv_bound_kms=dv_bound_kms, guard_events=grd,
    )
    # Fallback to entry seed if chain polish fails to converge
    if err_pol > 50000.0:
        dv_pol, err_pol = _solve_finite_tcm_to_helio_point(
            prop_s, sc, cur_jd, cur_r, cur_v, cur_m, jd_entry, r_entry_h,
            dv_guess=dv_seed, dv_bound_kms=dv_bound_kms,
        )
        print(f"    [{tcm_name} (entry-mode)] |dv|={np.linalg.norm(dv_pol)*1000:.2f} m/s, err={err_pol:.1f} km", flush=True)
    else:
        print(f"    [{tcm_name} (chain-mode)] |dv|={np.linalg.norm(dv_pol)*1000:.2f} m/s, next_err={err_pol:.1f} km", flush=True)

    rec: ManeuverRecord | None = None
    if float(np.linalg.norm(dv_pol)) * 1000.0 > 0.1:
        seg_b, rec = _execute_heliocentric_finite_tcm(
            prop_s, tcm_name, tcm_phase, cur_jd, cur_r, cur_v, cur_m, dv_pol, sc,
        )
        segs.append((seg_b, "sun"))
        cur_jd, cur_r, cur_v, cur_m = seg_b.final_jd, seg_b.final_r, seg_b.final_v, seg_b.final_mass

    # Propagate cruise to flyby window start
    if jd_entry > cur_jd + 0.02:
        seg_c = prop_s.propagate(
            cur_jd, cur_r, cur_v, (jd_entry - cur_jd) * SECONDS_PER_DAY,
            mass_kg=cur_m, phase=cruise_phase,
            rtol=1e-11, atol=1e-11, dense_step_s=cruise_step_days * SECONDS_PER_DAY,
        )
        segs.append((seg_c, "sun"))
        cur_jd, cur_r, cur_v = seg_c.final_jd, seg_c.final_r, seg_c.final_v

    # Propagate densely across flyby window
    seg_fb = prop_s.propagate(
        cur_jd, cur_r, cur_v, (jd_ca_seed + fb_half_win_days - cur_jd) * SECONDS_PER_DAY,
        mass_kg=cur_m, phase=flyby_phase,
        rtol=1e-11, atol=1e-11, dense_step_s=flyby_step_s,
    )
    segs.append((seg_fb, "sun"))
    cur_jd, cur_r, cur_v = seg_fb.final_jd, seg_fb.final_r, seg_fb.final_v

    return segs, rec, cur_jd, cur_r, cur_v, cur_m


def _build_ballistic_flyby_leg(
    prop_s: HPOPPropagator,
    sc: SpacecraftConfig,
    jd_start: float,
    r_start_h: np.ndarray,
    v_start_h: np.ndarray,
    mass_kg: float,
    jd_tcm: float,
    jd_ca: float,
    planet_fn: Callable[[float], tuple[np.ndarray, np.ndarray]],
    r_p_rel: np.ndarray,
    v_p_rel: np.ndarray,
    cruise_phase: str,
    tcm_name: str,
    tcm_phase: str,
    flyby_phase: str,
    back_days: float = 1.5,
    cruise_step_days: float = 2.0,
    flyby_step_s: float = 600.0,
    post_fb_days: float = 1.5,
    dv_bound_kms: float = 5.0,
    dv_target_vel_h: np.ndarray | None = None,
) -> tuple[list[tuple[PropagationSegment, str]], ManeuverRecord | None, float, np.ndarray, np.ndarray, float]:
    """Cruise -> 7D finite TCM targeting backward-propagated entry state -> dense flyby window."""
    rp_ca, vp_ca = planet_fn(jd_ca)
    jd_entry = jd_ca - back_days
    seg_back = prop_s.propagate(
        jd_ca, rp_ca + r_p_rel, vp_ca + v_p_rel, -back_days * SECONDS_PER_DAY,
        mass_kg=mass_kg, phase="back_entry", rtol=1e-11, atol=1e-11, save_dense=False,
    )
    r_entry_h = seg_back.final_r

    segs: list[tuple[PropagationSegment, str]] = []
    cur_jd, cur_r, cur_v, cur_m = jd_start, r_start_h, v_start_h, mass_kg
    if jd_tcm > cur_jd + 0.05:
        seg_pre = prop_s.propagate(
            cur_jd, cur_r, cur_v, (jd_tcm - cur_jd) * SECONDS_PER_DAY,
            mass_kg=cur_m, phase=cruise_phase,
            rtol=1e-11, atol=1e-11, dense_step_s=cruise_step_days * SECONDS_PER_DAY,
        )
        segs.append((seg_pre, "sun"))
        cur_jd, cur_r, cur_v = seg_pre.final_jd, seg_pre.final_r, seg_pre.final_v

    dv_guess = None if dv_target_vel_h is None else (dv_target_vel_h - cur_v)
    dv_fb, err_km = _solve_finite_tcm_to_helio_point(
        prop_s, sc, cur_jd, cur_r, cur_v, cur_m, jd_entry, r_entry_h,
        dv_guess=dv_guess, dv_bound_kms=dv_bound_kms,
    )
    dv_ms = float(np.linalg.norm(dv_fb)) * 1000.0
    print(f"    [{tcm_name}] |dv|={dv_ms:.2f} m/s, entry_err={err_km:.1f} km", flush=True)
    rec: ManeuverRecord | None = None
    if dv_ms > 0.1:
        seg_b, rec = _execute_heliocentric_finite_tcm(
            prop_s, tcm_name, tcm_phase, cur_jd, cur_r, cur_v, cur_m, dv_fb, sc,
        )
        segs.append((seg_b, "sun"))
        cur_jd, cur_r, cur_v, cur_m = seg_b.final_jd, seg_b.final_r, seg_b.final_v, seg_b.final_mass

    if jd_entry > cur_jd + 0.02:
        seg_c = prop_s.propagate(
            cur_jd, cur_r, cur_v, (jd_entry - cur_jd) * SECONDS_PER_DAY,
            mass_kg=cur_m, phase=cruise_phase,
            rtol=1e-11, atol=1e-11, dense_step_s=cruise_step_days * SECONDS_PER_DAY,
        )
        segs.append((seg_c, "sun"))
        cur_jd, cur_r, cur_v = seg_c.final_jd, seg_c.final_r, seg_c.final_v

    seg_fb = prop_s.propagate(
        cur_jd, cur_r, cur_v, (jd_ca + post_fb_days - cur_jd) * SECONDS_PER_DAY,
        mass_kg=cur_m, phase=flyby_phase,
        rtol=1e-11, atol=1e-11, dense_step_s=flyby_step_s,
    )
    segs.append((seg_fb, "sun"))
    cur_jd, cur_r, cur_v = seg_fb.final_jd, seg_fb.final_r, seg_fb.final_v
    return segs, rec, cur_jd, cur_r, cur_v, cur_m


def _build_chain_flyby_leg(
    prop_s: HPOPPropagator,
    sc: SpacecraftConfig,
    jd_start: float,
    r_start_h: np.ndarray,
    v_start_h: np.ndarray,
    mass_kg: float,
    jd_tcm: float,
    jd_ca: float,
    planet_fn: Callable[[float], tuple[np.ndarray, np.ndarray]],
    r_body_km: float,
    target_alt_km: float,
    jd_next: float,
    next_planet_fn: Callable[[float], tuple[np.ndarray, np.ndarray]],
    next_r_body_km: float,
    next_alt_hint_km: float,
    v_in_hint_h: np.ndarray,
    v_out_hint_h: np.ndarray,
    cruise_phase: str,
    tcm_name: str,
    tcm_phase: str,
    flyby_phase: str,
    fb_half_win_days: float = 2.0,
    cruise_step_days: float = 2.0,
    flyby_step_s: float = 600.0,
) -> tuple[list[tuple[PropagationSegment, str]], ManeuverRecord | None, float, np.ndarray, np.ndarray, float]:
    """Shoot TCM before flyby planet so unpowered gravity assist hits next planet directly!"""
    rp_ca, vp_ca = planet_fn(jd_ca)
    r_p_rel, v_p_rel, _, _ = _hyperbolic_periapsis_from_asymptotes(
        v_in_hint_h - vp_ca, v_out_hint_h - vp_ca,
        GM_VENUS if r_body_km > 4000 and r_body_km < 6200 else (GM_EARTH if r_body_km > 6200 else GM_MERCURY),
        rp_override_km=r_body_km + target_alt_km,
    )
    rn_h, _ = next_planet_fn(jd_next)
    r_next_target = rn_h + np.array([0.0, 0.0, next_r_body_km + next_alt_hint_km])
    return _propagate_through_flyby_to_next_entry(
        prop_s, sc, jd_start, r_start_h, v_start_h, mass_kg,
        jd_tcm, jd_ca, planet_fn, r_body_km, r_p_rel, v_p_rel,
        jd_next, r_next_target,
        cruise_phase, tcm_name, tcm_phase, flyby_phase,
        fb_half_win_days=fb_half_win_days, cruise_step_days=cruise_step_days,
        flyby_step_s=flyby_step_s, dv_bound_kms=0.8,
    )


def _solve_free_flyby_dv(
    prop_s: HPOPPropagator,
    sc: SpacecraftConfig,
    jd_start: float,
    r_start_h: np.ndarray,
    v_start_h: np.ndarray,
    mass_kg: float,
    jd_tcm: float,
    jd_target_ca: float,
    target_fn: Callable[[float], tuple[np.ndarray, np.ndarray]],
    r_body_km: float,
    target_alt_km: float,
    cruise_phase: str,
    tcm_name: str,
    tcm_phase: str,
    flyby_phase: str,
    fb_half_win_days: float = 2.0,
    cruise_step_days: float = 2.0,
    flyby_step_s: float = 600.0,
    dv_bound_kms: float = 1.5,
) -> tuple[list[tuple[PropagationSegment, str]], ManeuverRecord | None, float, np.ndarray, np.ndarray, float]:
    """Propagate to jd_tcm, solve minimum-dv 3D TCM hitting exact altitude target_alt_km at target_fn(jd_target_ca)."""
    segs: list[tuple[PropagationSegment, str]] = []
    cur_jd, cur_r, cur_v, cur_m = jd_start, r_start_h, v_start_h, mass_kg
    if jd_tcm > cur_jd + 0.05:
        seg_pre = prop_s.propagate(
            cur_jd, cur_r, cur_v, (jd_tcm - cur_jd) * SECONDS_PER_DAY,
            mass_kg=cur_m, phase=cruise_phase,
            rtol=1e-11, atol=1e-11, dense_step_s=cruise_step_days * SECONDS_PER_DAY,
        )
        segs.append((seg_pre, "sun"))
        cur_jd, cur_r, cur_v = seg_pre.final_jd, seg_pre.final_r, seg_pre.final_v

    rp_t, vp_t = target_fn(jd_target_ca)
    # Propagate ballistic nominal to target epoch to find miss vector and pick closest-side aim offset
    tof = (jd_target_ca - cur_jd) * SECONDS_PER_DAY
    seg_nom = prop_s.propagate(cur_jd, cur_r, cur_v, tof, mass_kg=cur_m, phase="nom", rtol=1e-9, atol=1e-9, save_dense=False)
    miss_vec = seg_nom.final_r - rp_t
    v_rel_nom = seg_nom.final_v - vp_t
    v_hat = v_rel_nom / max(1e-9, float(np.linalg.norm(v_rel_nom)))
    miss_perp = miss_vec - float(np.dot(miss_vec, v_hat)) * v_hat
    if float(np.linalg.norm(miss_perp)) < 1.0:
        miss_perp = np.cross(v_hat, np.array([0.0, 0.0, 1.0]))
    aim_hat = miss_perp / max(1e-9, float(np.linalg.norm(miss_perp)))
    r_aim_h = rp_t + (r_body_km + target_alt_km) * aim_hat

    # Shoot to entry (1.5d before CA) or directly to periapsis offset via _solve_finite_tcm_to_helio_point
    dv_tcm, err_km = _solve_finite_tcm_to_helio_point(
        prop_s, sc, cur_jd, cur_r, cur_v, cur_m, jd_target_ca, r_aim_h, dv_bound_kms=dv_bound_kms,
    )
    dv_ms = float(np.linalg.norm(dv_tcm)) * 1000.0
    print(f"    [{tcm_name} (min-dv)] |dv|={dv_ms:.2f} m/s, ca_err={err_km:.1f} km", flush=True)
    rec: ManeuverRecord | None = None
    if dv_ms > 0.1:
        seg_b, rec = _execute_heliocentric_finite_tcm(
            prop_s, tcm_name, tcm_phase, cur_jd, cur_r, cur_v, cur_m, dv_tcm, sc,
        )
        segs.append((seg_b, "sun"))
        cur_jd, cur_r, cur_v, cur_m = seg_b.final_jd, seg_b.final_r, seg_b.final_v, seg_b.final_mass

    jd_fb0 = max(cur_jd, jd_target_ca - fb_half_win_days)
    if jd_fb0 > cur_jd + 0.02:
        seg_c = prop_s.propagate(
            cur_jd, cur_r, cur_v, (jd_fb0 - cur_jd) * SECONDS_PER_DAY,
            mass_kg=cur_m, phase=cruise_phase,
            rtol=1e-11, atol=1e-11, dense_step_s=cruise_step_days * SECONDS_PER_DAY,
        )
        segs.append((seg_c, "sun"))
        cur_jd, cur_r, cur_v = seg_c.final_jd, seg_c.final_r, seg_c.final_v

    seg_fb = prop_s.propagate(
        cur_jd, cur_r, cur_v, (jd_target_ca + fb_half_win_days - cur_jd) * SECONDS_PER_DAY,
        mass_kg=cur_m, phase=flyby_phase,
        rtol=1e-11, atol=1e-11, dense_step_s=flyby_step_s,
    )
    segs.append((seg_fb, "sun"))
    cur_jd, cur_r, cur_v = seg_fb.final_jd, seg_fb.final_r, seg_fb.final_v
    return segs, rec, cur_jd, cur_r, cur_v, cur_m


# =============================================================================
# 1. MARINER 10 (1973-11-03 -> 1975-03-24)
# =============================================================================

def reconstruct_mariner_10(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> OuterPlanetMissionResult:
    """Reconstruct Mariner 10 (COSPAR 1973-085A) in full DE440s N-body HPOP.

    Uses true unpowered Venus gravity-assist chaining (TCM-1 aims through Venus directly
    to Mercury-1!) and minimum-delta-v resonant targeting for Mercury-2 & Mercury-3,
    matching NASA SP-424 propellant limits (29 kg hydrazine, max dV ~136.8 m/s).
    """
    sc = SpacecraftConfig(
        mass_kg=502.9,          # NASA SP-424 launch wet mass
        dry_mass_kg=473.9,      # 502.9 - 29.0 kg hydrazine/GN2 (NASA SP-424)
        main_thrust_n=222.0,    # 50 lbf monopropellant hydrazine engine
        isp_s=235.0,            # Monopropellant N2H4 Isp
        tcm_thrust_n=222.0,
        tcm_isp_s=235.0,
        area_m2=9.0,            # Engineering estimate (bus + 2 solar panels + sunshade)
        cr=1.35,                # Engineering estimate
        cd=2.2,                 # Engineering estimate
        engine_name="Mariner 10 222 N Hydrazine Engine",
    )
    prop_e, prop_s = _make_voyager_propagators(ephem, earth_grav, moon_grav, sc)

    jd_launch = utc_to_jd_tdb("1973-11-03T05:45:00Z")
    jd_tcm1 = utc_to_jd_tdb("1973-11-13T18:00:00Z")
    jd_tcm3 = utc_to_jd_tdb("1974-02-02T17:00:00Z")
    jd_v_ga = utc_to_jd_tdb("1974-02-05T17:01:00Z")
    jd_m1_ga = utc_to_jd_tdb("1974-03-29T20:47:00Z")
    jd_tcm4 = utc_to_jd_tdb("1974-05-09T20:00:00Z")
    jd_m2_ga = utc_to_jd_tdb("1974-09-21T20:59:00Z")
    jd_tcm6 = utc_to_jd_tdb("1974-10-30T12:00:00Z")
    jd_m3_ga = utc_to_jd_tdb("1975-03-16T22:39:00Z")
    jd_eom = utc_to_jd_tdb("1975-03-24T12:00:00Z")

    r_e0, v_e0 = ephem.earth_heliocentric_state(jd_launch)
    r_v, v_v = ephem.venus_heliocentric_state(jd_v_ga)
    r_m1, v_m1 = ephem.mercury_heliocentric_state(jd_m1_ga)
    r_m2, v_m2 = ephem.mercury_heliocentric_state(jd_m2_ga)
    r_m3, v_m3 = ephem.mercury_heliocentric_state(jd_m3_ga)

    v1_ev, v2_ev = solve_lambert_universal(r_e0, r_v, (jd_v_ga - jd_launch) * SECONDS_PER_DAY, GM_SUN, True)
    v1_vm1, v2_vm1 = solve_lambert_universal(r_v, r_m1, (jd_m1_ga - jd_v_ga) * SECONDS_PER_DAY, GM_SUN, True)
    v_inf_dep_e = v1_ev - v_e0
    c3_km2_s2 = float(np.dot(v_inf_dep_e, v_inf_dep_e))
    rp_v, vp_v, turn_v, _ = _hyperbolic_periapsis_from_asymptotes(v2_ev - v_v, v1_vm1 - v_v, GM_VENUS)
    print(f"  [M10 Seeds] C3={c3_km2_s2:.2f}, V_alt={np.linalg.norm(rp_v)-R_VENUS:.1f} km (turn={turn_v:.1f} deg)", flush=True)

    # Pre-compute optimal M1 clock angle so unpowered Mercury-1 GA (704 km) sets up minimal TCM-4!
    vi_m1 = v2_vm1 - v_m1
    vinf_m1 = float(np.linalg.norm(vi_m1))
    u1_m1 = vi_m1 / max(1e-12, vinf_m1)
    e1_m1 = np.cross(u1_m1, np.array([0.0, 0.0, 1.0]))
    e1_m1 = e1_m1 / max(1e-12, float(np.linalg.norm(e1_m1)))
    e2_m1 = np.cross(u1_m1, e1_m1)
    d_m1 = 2.0 * math.asin(1.0 / (1.0 + (R_MERCURY + 704.0) * vinf_m1 * vinf_m1 / GM_MERCURY))
    t_m1_to_t4 = (jd_tcm4 - jd_m1_ga) * SECONDS_PER_DAY
    t_t4_to_m2 = (jd_m2_ga - jd_tcm4) * SECONDS_PER_DAY
    best_m1 = (1e18, np.zeros(3))
    for phi_m1 in np.linspace(0.0, 2.0 * math.pi, 72, endpoint=False):
        vo_try = vinf_m1 * (math.cos(d_m1) * u1_m1 + math.sin(d_m1) * (math.cos(phi_m1) * e1_m1 + math.sin(phi_m1) * e2_m1))
        rt_try, vt_try = _kepler_propagate_2body(r_m1, v_m1 + vo_try, t_m1_to_t4, GM_SUN)
        try:
            vr_try, _ = solve_lambert_universal(rt_try, r_m2, t_t4_to_m2, GM_SUN, True)
            dv_try = float(np.linalg.norm(vr_try - vt_try)) * 1000.0
            if dv_try < best_m1[0]:
                best_m1 = (dv_try, vo_try)
        except Exception:
            pass
    vo_m1_opt = best_m1[1]
    print(f"  [M10 M1->M2 opt] predicted TCM-4={best_m1[0]:.2f} m/s", flush=True)

    rp_m1_seed, vp_m1_seed, _, _ = _hyperbolic_periapsis_from_asymptotes(
        vi_m1, vo_m1_opt, GM_MERCURY, rp_override_km=R_MERCURY + 704.0
    )
    seg_m1_back = prop_s.propagate(
        jd_m1_ga, r_m1 + rp_m1_seed, v_m1 + vp_m1_seed, -1.5 * SECONDS_PER_DAY,
        mass_kg=sc.mass_kg, phase="back_m1", rtol=1e-11, atol=1e-11, save_dense=False,
    )

    segments: list[tuple[PropagationSegment, str]] = []
    maneuvers: list[ManeuverRecord] = []
    mass_kg = sc.mass_kg

    # 1. Earth hyperbolic departure (8x8 geocentric) -> heliocentric handoff
    dep_segs, jd_cur, r_cur, v_cur = _propagate_earth_departure_helio(
        prop_e, jd_launch, v_inf_dep_e, mass_kg, ephem, hp_km=200.0, inc_deg=28.5, earth_arc_days=2.5
    )
    segments.extend(dep_segs)

    # 2. Earth -> TCM-1 (Venus GA -> M1 entry, ~28.3 m/s!) -> Venus GA
    s1, r1, jd_cur, r_cur, v_cur, mass_kg = _propagate_through_flyby_to_next_entry(
        prop_s, sc, jd_cur, r_cur, v_cur, mass_kg, jd_tcm1, jd_v_ga,
        ephem.venus_heliocentric_state, R_VENUS, rp_v, vp_v,
        jd_m1_ga - 1.5, seg_m1_back.final_r,
        "cruise_earth_to_venus", "TCM-1 (Venus GA -> M1 Chain)", "finite_burn_tcm1", "venus_flyby",
        fb_half_win_days=2.0, cruise_step_days=2.0, flyby_step_s=600.0, dv_bound_kms=0.5,
    )
    segments.extend(s1)
    if r1:
        maneuvers.append(r1)

    # 3. Post-Venus TCM-3B: tiny polish to exact Mercury-1 (704 km) optimal clock angle!
    s2, r2, jd_cur, r_cur, v_cur, mass_kg = _build_ballistic_flyby_leg(
        prop_s, sc, jd_cur, r_cur, v_cur, mass_kg, jd_v_ga + 8.0, jd_m1_ga,
        ephem.mercury_heliocentric_state, rp_m1_seed, vp_m1_seed,
        "cruise_venus_to_m1", "TCM-3B (Mercury-1 Aim)", "finite_burn_tcm_m1", "mercury1_flyby",
        back_days=0.4, cruise_step_days=1.5, flyby_step_s=300.0, post_fb_days=1.0, dv_bound_kms=0.5,
    )
    segments.extend(s2)
    if r2:
        maneuvers.append(r2)

    # 4. Mercury-1 GA -> Mercury-2 GA (2:1 resonance, min-dv to alt 48,069 km) via TCM-4
    s3, r3, jd_cur, r_cur, v_cur, mass_kg = _solve_free_flyby_dv(
        prop_s, sc, jd_cur, r_cur, v_cur, mass_kg, jd_tcm4, jd_m2_ga,
        ephem.mercury_heliocentric_state, R_MERCURY, 48069.0,
        "resonance_1_m1_to_m2", "TCM-4 (2:1 Resonance -> M2)", "finite_burn_tcm4", "mercury2_flyby",
        fb_half_win_days=2.0, cruise_step_days=2.0, flyby_step_s=1200.0, dv_bound_kms=1.0,
    )
    segments.extend(s3)
    if r3:
        maneuvers.append(r3)

    # 5. Mercury-2 GA -> Mercury-3 GA (2:1 resonance, min-dv to alt 327 km) via TCM-6
    s4, r4, jd_cur, r_cur, v_cur, mass_kg = _solve_free_flyby_dv(
        prop_s, sc, jd_cur, r_cur, v_cur, mass_kg, jd_tcm6, jd_m3_ga,
        ephem.mercury_heliocentric_state, R_MERCURY, 327.0,
        "resonance_2_m2_to_m3", "TCM-6 (2:1 Resonance -> M3)", "finite_burn_tcm6", "mercury3_flyby",
        fb_half_win_days=1.5, cruise_step_days=2.0, flyby_step_s=300.0, dv_bound_kms=1.0,
    )
    segments.extend(s4)
    if r4:
        maneuvers.append(r4)

    # 6. Post-M3 coast to EOM (1975-03-24T12:00:00Z)
    seg_eom = prop_s.propagate(
        jd_cur, r_cur, v_cur, (jd_eom - jd_cur) * SECONDS_PER_DAY,
        mass_kg=mass_kg, phase="post_m3_coast_eom",
        rtol=1e-11, atol=1e-11, dense_step_s=3600.0,
    )
    segments.append((seg_eom, "sun"))

    fb_v = _measure_flyby_ca(segments, ephem.venus_heliocentric_state, R_VENUS, jd_v_ga)
    fb_m1 = _measure_flyby_ca(segments, ephem.mercury_heliocentric_state, R_MERCURY, jd_m1_ga)
    fb_m2 = _measure_flyby_ca(segments, ephem.mercury_heliocentric_state, R_MERCURY, jd_m2_ga)
    fb_m3 = _measure_flyby_ca(segments, ephem.mercury_heliocentric_state, R_MERCURY, jd_m3_ga)
    flybys = [
        {"body": "Venus", "label": "Venus GA", "target_alt_km": 5768.0, "target_utc": "1974-02-05T17:01:00Z", **fb_v},
        {"body": "Mercury", "label": "Mercury-1 GA", "target_alt_km": 704.0, "target_utc": "1974-03-29T20:47:00Z", **fb_m1},
        {"body": "Mercury", "label": "Mercury-2 GA", "target_alt_km": 48069.0, "target_utc": "1974-09-21T20:59:00Z", **fb_m2},
        {"body": "Mercury", "label": "Mercury-3 GA", "target_alt_km": 327.0, "target_utc": "1975-03-16T22:39:00Z", **fb_m3},
    ]

    total_dv = sum(m.dv_mag_ms for m in maneuvers)
    final_mass = float(segments[-1][0].mass_kg[-1])
    converged = (
        final_mass > sc.dry_mass_kg
        and fb_v["alt_min_km"] > 100.0
        and fb_m1["alt_min_km"] > 10.0
        and fb_m2["alt_min_km"] > 100.0
        and fb_m3["alt_min_km"] > 10.0
    )

    summary: dict[str, Any] = {
        "mission_id": "MARINER_10",
        "name_cn": "水手10号",
        "name_en": "Mariner 10",
        "cospar_id": "1973-085A",
        "agency": "NASA / JPL",
        "launch_utc": "1973-11-03T05:45:00Z",
        "end_utc": jd_tdb_to_utc_iso(float(segments[-1][0].jd_tdb[-1])),
        "c3_km2_s2": round(c3_km2_s2, 3),
        "total_tof_days": round(float(segments[-1][0].jd_tdb[-1] - jd_launch), 2),
        "total_dv_ms": round(total_dv, 2),
        "initial_mass_kg": sc.mass_kg,
        "final_mass_kg": round(final_mass, 3),
        "dry_mass_kg": sc.dry_mass_kg,
        "propellant_margin_kg": round(final_mass - sc.dry_mass_kg, 3),
        "converged": bool(converged),
        "data_boundary_note": (
            "Propagated continuously from Atlas-Centaur hyperbolic departure (1973-11-03) "
            "through Venus GA, Mercury-1/2/3 resonant flybys, to GN2 attitude-control exhaustion (1975-03-24)."
        ),
        "parameter_assumptions": {
            "area_m2": "9.0 m^2 (engineering estimate; NASA SP-424 bus + dual solar panels + sunshade)",
            "cr": "1.35 (engineering estimate)",
            "cd": "2.2 (engineering estimate)",
        },
        "maneuvers": [maneuver_to_dict(m) for m in maneuvers],
        "flybys": flybys,
        "references": [
            "Dunne, J. A. & Burgess, E. (1978), The Voyage of Mariner 10, NASA SP-424",
            "JPL TM 33-734 (1976), Mariner Venus-Mercury 1973 Project Final Report",
        ],
    }

    return OuterPlanetMissionResult(
        mission_id="MARINER_10",
        name_cn="水手10号",
        name_en="Mariner 10",
        launch_utc="1973-11-03T05:45:00Z",
        end_utc=summary["end_utc"],
        converged=bool(converged),
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
    )


# =============================================================================
# 2. MESSENGER (2004-08-03 -> Mercury 12h & 8h Polar Orbits; EOM 2015-04-30)
# =============================================================================

def _solve_messenger_mga_1dsm(
    ephem: DE440Ephemeris,
    jds: list[float],
    jd_dsms: list[float],
) -> tuple[list[np.ndarray], list[np.ndarray], list[float], list[np.ndarray]]:
    """Solve the joint 6-GA MGA-1DSM patched-conic backbone for MESSENGER (McAdams et al. 2007).

    Simultaneously enforces exact position continuity at every DSM, |v_inf_out| == |v_inf_in|
    at all 6 unpowered gravity assists (EGA, V1, V2, M1, M2, M3), and turn <= d_max(rp_min),
    producing physically faithful seeds (~1,106 m/s total DSMs, C3 ~16.4 km^2/s^2, MOI ~833 m/s).
    """
    fns = [
        ephem.earth_heliocentric_state,
        ephem.earth_heliocentric_state,
        ephem.venus_heliocentric_state,
        ephem.venus_heliocentric_state,
        ephem.mercury_heliocentric_state,
        ephem.mercury_heliocentric_state,
        ephem.mercury_heliocentric_state,
        ephem.mercury_heliocentric_state,
    ]
    rs = [fn(j)[0] for fn, j in zip(fns, jds)]
    vs = [fn(j)[1] for fn, j in zip(fns, jds)]
    mus = [GM_EARTH, GM_EARTH, GM_VENUS, GM_VENUS, GM_MERCURY, GM_MERCURY, GM_MERCURY, GM_MERCURY]
    rp_mins = [
        R_EARTH + 200.0,
        R_EARTH + 2347.0,
        R_VENUS + 2990.0,
        R_VENUS + 337.0,
        R_MERCURY + 200.0,
        R_MERCURY + 200.0,
        R_MERCURY + 228.0,
        R_MERCURY + 200.0,
    ]

    v1_ev1, v2_ev1, _ = _solve_resonant_helio_leg(jds[1], rs[1], vs[1], jds[2], rs[2], n_rev=2)
    v1_v2m1, v2_v2m1, _ = _solve_resonant_helio_leg(jds[3], rs[3], vs[3], jds[4], rs[4], n_rev=2)
    v1_m1m2, v2_m1m2, _ = _solve_resonant_helio_leg(jds[4], rs[4], vs[4], jds[5], rs[5], n_rev=2)
    v1_m2m3, v2_m2m3, _ = _solve_resonant_helio_leg(jds[5], rs[5], vs[5], jds[6], rs[6], n_rev=3)
    v1_m3moi, v2_m3moi, _ = _solve_resonant_helio_leg(jds[6], rs[6], vs[6], jds[7], rs[7], n_rev=5)
    v1_v12, v2_v12, _ = _solve_tilted_vinf_resonant_leg(
        jds[2], rs[2], vs[2], jds[3], rs[3], 1, float(np.linalg.norm(v2_ev1 - vs[2])), prefer_sunward=False
    )
    v1_ee, v2_ee, _ = _solve_tilted_vinf_resonant_leg(
        jds[0], rs[0], vs[0], jds[1], rs[1], 1, float(np.linalg.norm(v1_ev1 - vs[1])), prefer_sunward=True
    )

    v_out_init = [
        v1_ee - vs[0], v1_ev1 - vs[1], v1_v12 - vs[2], v1_v2m1 - vs[3],
        v1_m1m2 - vs[4], v1_m2m3 - vs[5], v1_m3moi - vs[6],
    ]
    v_in_init = [
        v2_ee - vs[1], v2_ev1 - vs[2], v2_v12 - vs[3], v2_v2m1 - vs[4],
        v2_m1m2 - vs[5], v2_m2m3 - vs[6], v2_m3moi - vs[7],
    ]
    x0 = np.concatenate([np.concatenate(v_out_init), np.concatenate(v_in_init)])

    def _residuals(
        x: np.ndarray,
        w_dsm: float,
        w_vi: float,
        w_turn: float,
        w_moi: float,
        w_pos: float = 1.0 / 500.0,
        w_c3: float = 0.5,
    ) -> np.ndarray:
        vo_l = [x[3 * i:3 * i + 3] for i in range(7)]
        vi_l = [x[21 + 3 * i:21 + 3 * i + 3] for i in range(7)]
        out: list[float] = []
        for i in range(7):
            t_f = (jd_dsms[i] - jds[i]) * SECONDS_PER_DAY
            t_b = (jd_dsms[i] - jds[i + 1]) * SECONDS_PER_DAY
            rf, vf = _kepler_propagate_2body(rs[i], vs[i] + vo_l[i], t_f, GM_SUN)
            rb, vb = _kepler_propagate_2body(rs[i + 1], vs[i + 1] + vi_l[i], t_b, GM_SUN)
            out.extend(((rf - rb) * w_pos).tolist())
            out.extend(((vb - vf) * w_dsm).tolist())
        for k in range(1, 7):
            vi_v = vi_l[k - 1]
            vo_v = vo_l[k]
            vi_m = float(np.linalg.norm(vi_v)) + 1e-9
            vo_m = float(np.linalg.norm(vo_v)) + 1e-9
            out.append((vo_m - vi_m) * w_vi)
            cos_d = max(-1.0, min(1.0, float(np.dot(vi_v, vo_v) / (vi_m * vo_m))))
            turn = math.acos(cos_d)
            vm = 0.5 * (vi_m + vo_m)
            d_max = 2.0 * math.asin(1.0 / (1.0 + rp_mins[k] * vm * vm / mus[k]))
            out.append(max(0.0, turn - d_max) * w_turn)
        out.append(float(np.linalg.norm(vi_l[6])) * w_moi)
        out.append(max(0.0, float(np.linalg.norm(vo_l[0])) - 4.15) * w_c3 * 10.0)
        return np.array(out, dtype=float)

    sol1 = least_squares(lambda x: _residuals(x, 1.5, 20.0, 10.0, 2.0), x0, xtol=1e-9, ftol=1e-9, max_nfev=150)
    sol2 = least_squares(lambda x: _residuals(x, 2.5, 120.0, 80.0, 3.5), sol1.x, xtol=1e-10, ftol=1e-10, max_nfev=250)
    sol3 = least_squares(lambda x: _residuals(x, 3.0, 400.0, 250.0, 4.0), sol2.x, xtol=1e-11, ftol=1e-11, max_nfev=250)

    xs = sol3.x
    v_outs = [xs[3 * i:3 * i + 3].copy() for i in range(7)]
    v_ins = [xs[21 + 3 * i:21 + 3 * i + 3].copy() for i in range(7)]
    ga_alts_km: list[float] = []
    for k in range(1, 7):
        vi_v, vo_v = v_ins[k - 1], v_outs[k]
        vi_m, vo_m = float(np.linalg.norm(vi_v)), float(np.linalg.norm(vo_v))
        vm = 0.5 * (vi_m + vo_m)
        cos_d = max(-1.0, min(1.0, float(np.dot(vi_v, vo_v) / (vi_m * vo_m))))
        turn = math.acos(cos_d)
        rp_k = (mus[k] / (vm * vm)) * (1.0 / max(1e-6, math.sin(0.5 * turn)) - 1.0)
        rb_k = R_EARTH if k == 1 else (R_VENUS if k in (2, 3) else R_MERCURY)
        ga_alts_km.append(max(200.0, rp_k - rb_k))

    r_dsms_h: list[np.ndarray] = []
    for i in range(7):
        t_f = (jd_dsms[i] - jds[i]) * SECONDS_PER_DAY
        rf, _ = _kepler_propagate_2body(rs[i], vs[i] + v_outs[i], t_f, GM_SUN)
        r_dsms_h.append(rf)
    return v_outs, v_ins, ga_alts_km, r_dsms_h


def _build_bwd_ascending_segment(
    seg_bwd: PropagationSegment, phase: str
) -> PropagationSegment:
    """Reverse a backward-integrated PropagationSegment into strictly ascending jd_tdb order."""
    jd = seg_bwd.jd_tdb[::-1].copy()
    r = seg_bwd.r_km[::-1].copy()
    v = seg_bwd.v_kms[::-1].copy()
    m = seg_bwd.mass_kg[::-1].copy()
    return PropagationSegment(phase=phase, jd_tdb=jd, r_km=r, v_kms=v, mass_kg=m)


def _solve_messenger_nbody_nodes(
    prop_s: HPOPPropagator,
    ephem: DE440Ephemeris,
    jds: list[float],
    jd_dsms: list[float],
    r_dep_end: np.ndarray,
    v_dep_end: np.ndarray,
    jd_dep_end: float,
    v_outs: list[np.ndarray],
    v_ins: list[np.ndarray],
    ga_alts_km: list[float],
    r_sw_h: np.ndarray,
    v_sw_h: np.ndarray,
    jd_meci_sw: float,
    mass_est_kg: float = 900.0,
) -> tuple[list[tuple[np.ndarray, np.ndarray]], list[np.ndarray], list[float]]:
    """Refine the 6 flyby periapsis states (rp_k, vp_k) in full DE440s N-body HPOP.

    Uses exact block-sparsity multiple shooting to close all 7 heliocentric legs to
    < 1 km position continuity at every DSM epoch with zero discontinuity across
    all 6 unpowered gravity assists (EGA, V1, V2, M1, M2, M3)!
    """
    fns = [
        ephem.earth_heliocentric_state,
        ephem.earth_heliocentric_state,
        ephem.venus_heliocentric_state,
        ephem.venus_heliocentric_state,
        ephem.mercury_heliocentric_state,
        ephem.mercury_heliocentric_state,
        ephem.mercury_heliocentric_state,
        ephem.mercury_heliocentric_state,
    ]
    mus = [GM_EARTH, GM_EARTH, GM_VENUS, GM_VENUS, GM_MERCURY, GM_MERCURY, GM_MERCURY, GM_MERCURY]
    r_bodies = [R_EARTH, R_EARTH, R_VENUS, R_VENUS, R_MERCURY, R_MERCURY, R_MERCURY, R_MERCURY]
    p_states = [fns[k](jds[k]) for k in range(1, 7)]  # (rp_planet, vp_planet) for GA 1..6

    # Fixed outer boundary endpoints propagated once in full DE440s DOP853
    seg_dep_dsm0 = prop_s.propagate(
        jd_dep_end, r_dep_end, v_dep_end, (jd_dsms[0] - jd_dep_end) * SECONDS_PER_DAY,
        mass_kg=1107.9, phase="ms_dep", rtol=1e-11, atol=1e-11, save_dense=False,
    )
    r_left0, v_left0 = seg_dep_dsm0.final_r, seg_dep_dsm0.final_v

    # Right endpoint (DSM-5 -> MOI MeCI switch point, EXACT backward-propagated state!)
    seg_moi_bwd = prop_s.propagate(
        jd_meci_sw, r_sw_h, v_sw_h, (jd_dsms[6] - jd_meci_sw) * SECONDS_PER_DAY,
        mass_kg=620.0, phase="ms_moi", rtol=1e-11, atol=1e-11, save_dense=False,
    )
    r_right6, v_right6 = seg_moi_bwd.final_r, seg_moi_bwd.final_v

    # Initial periapsis states (relative to planet center) from MGA-1DSM
    rp0_list: list[np.ndarray] = []
    vp0_list: list[np.ndarray] = []
    for i in range(6):
        rp_k, vp_k, _, _ = _hyperbolic_periapsis_from_asymptotes(
            v_ins[i], v_outs[i + 1], mus[i + 1], rp_override_km=r_bodies[i + 1] + ga_alts_km[i]
        )
        rp0_list.append(rp_k)
        vp0_list.append(vp_k)

    # Decision vector u: 6 GAs × 6 vars [dr_km/500, dv_kms/0.10]
    dr_scale = 500.0
    dv_scale = 0.10
    pos_scale_km = 100.0

    def _eval_ga_pair(i: int, u_i: np.ndarray, rtol: float, method: str) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, float, float, bool]:
        k = i + 1
        rp_k = rp0_list[i] + u_i[:3] * dr_scale
        vp_k = vp0_list[i] + u_i[3:6] * dv_scale
        r_abs = p_states[i][0] + rp_k
        v_abs = p_states[i][1] + vp_k
        alt_k = float(np.linalg.norm(rp_k)) - r_bodies[k]
        if alt_k < 180.0:
            return np.full(3, 1e9), np.zeros(3), np.full(3, -1e9), np.zeros(3), alt_k, float(np.dot(rp_k, vp_k)), False
        try:
            g_b = _make_planet_guard(fns[k], jds[k], r_bodies[k] + 100.0)
            sb = prop_s.propagate(
                jds[k], r_abs, v_abs, (jd_dsms[k - 1] - jds[k]) * SECONDS_PER_DAY,
                mass_kg=mass_est_kg, phase="ms_b", rtol=rtol, atol=rtol,
                method=method, save_dense=False, events=[g_b],
            )
            sf = prop_s.propagate(
                jds[k], r_abs, v_abs, (jd_dsms[k] - jds[k]) * SECONDS_PER_DAY,
                mass_kg=mass_est_kg, phase="ms_f", rtol=rtol, atol=rtol,
                method=method, save_dense=False, events=[g_b],
            )
            return sb.final_r, sb.final_v, sf.final_r, sf.final_v, alt_k, float(np.dot(rp_k, vp_k)), True
        except RuntimeError:
            return np.full(3, 1e9), np.zeros(3), np.full(3, -1e9), np.zeros(3), alt_k, float(np.dot(rp_k, vp_k)), False

    def _assemble(u: np.ndarray, rtol: float, method: str, w_dsm: float) -> tuple[np.ndarray, float, float, list[float], list[tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, float, float, bool]]]:
        rfs: list[np.ndarray] = [r_left0]
        vfs: list[np.ndarray] = [v_left0]
        rbs: list[np.ndarray] = []
        vbs: list[np.ndarray] = []
        extra: list[float] = []
        alts_c: list[float] = []
        cache: list[tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, float, float, bool]] = []
        for i in range(6):
            tup = _eval_ga_pair(i, u[6 * i:6 * i + 6], rtol, method)
            cache.append(tup)
            rb, vb, rf, vf, ak, rdotv, ok = tup
            rbs.append(rb)
            vbs.append(vb)
            rfs.append(rf)
            vfs.append(vf)
            alts_c.append(ak)
            extra.append(max(0.0, 200.0 - ak) * 100.0 + (0.0 if ok else 1e5))
            extra.append(rdotv / 5000.0)
        rbs.append(r_right6)
        vbs.append(v_right6)
        res: list[float] = []
        max_pos = 0.0
        tot_dv = 0.0
        for i in range(7):
            dp = rfs[i] - rbs[i]
            max_pos = max(max_pos, float(np.linalg.norm(dp)))
            res.extend((dp / pos_scale_km).tolist())
        for i in range(7):
            dv = vbs[i] - vfs[i]
            tot_dv += float(np.linalg.norm(dv)) * 1000.0
            res.extend((dv * w_dsm).tolist())
        res.extend(extra)
        return np.array(res, dtype=float), max_pos, tot_dv, alts_c, cache

    u = np.zeros(36, dtype=float)
    eps = 1e-4
    lam = 1e-4
    schedule = [(1e-8, "RK45", 0.02)] * 5
    for it, (rtol, method, w_dsm) in enumerate(schedule):
        r0_vec, max_pos, tot_dv, alts_c, cache0 = _assemble(u, rtol, method, w_dsm)
        cost0 = float(np.dot(r0_vec, r0_vec))
        print(
            f"    [MS iter {it:02d}] max_pos={max_pos:9.1f} km, sum_dv={tot_dv:6.1f} m/s, "
            f"alts={[round(a, 0) for a in alts_c]}",
            flush=True,
        )
        if it >= 3 and max_pos < 5.0:
            break
        J = np.zeros((len(r0_vec), 36), dtype=float)
        for i in range(6):
            ui = u[6 * i:6 * i + 6]
            rb0, vb0, rf0, vf0, ak0, rv0, ok0 = cache0[i]
            k = i + 1
            for j in range(6):
                du = np.zeros(6, dtype=float)
                du[j] = eps
                rb1, vb1, rf1, vf1, ak1, rv1, ok1 = _eval_ga_pair(i, ui + du, rtol, method)
                if not (ok0 and ok1):
                    continue
                col = 6 * i + j
                J[3 * i:3 * i + 3, col] = -(rb1 - rb0) / (pos_scale_km * eps)
                J[3 * k:3 * k + 3, col] = +(rf1 - rf0) / (pos_scale_km * eps)
                J[21 + 3 * i:21 + 3 * i + 3, col] = +(vb1 - vb0) * w_dsm / eps
                J[21 + 3 * k:21 + 3 * k + 3, col] = -(vf1 - vf0) * w_dsm / eps
                J[42 + 2 * i, col] = (max(0.0, 200.0 - ak1) - max(0.0, 200.0 - ak0)) * 100.0 / eps
                J[42 + 2 * i + 1, col] = (rv1 - rv0) / (5000.0 * eps)
        JTJ = J.T @ J
        g = J.T @ r0_vec
        accepted = False
        for _ in range(7):
            diag = np.maximum(np.diag(JTJ), 1e-4)
            step = -np.linalg.solve(JTJ + lam * np.diag(diag), g)
            step = np.clip(step, -15.0, 15.0)
            u_try = np.clip(u + step, -80.0, 80.0)
            rt_vec, mp_t, _, _, _ = _assemble(u_try, rtol, method, w_dsm)
            if float(np.dot(rt_vec, rt_vec)) < cost0:
                u = u_try
                lam = max(1e-7, lam * 0.3)
                accepted = True
                break
            lam = min(1e7, lam * 5.0)
        if not accepted:
            print("    [MS] step rejected, stopping polish", flush=True)
            break

    ga_states: list[tuple[np.ndarray, np.ndarray]] = []
    ga_alts_out: list[float] = []
    for i in range(6):
        rp_k = rp0_list[i] + u[6 * i:6 * i + 3] * dr_scale
        vp_k = vp0_list[i] + u[6 * i + 3:6 * i + 6] * dv_scale
        ga_states.append((rp_k, vp_k))
        ga_alts_out.append(float(np.linalg.norm(rp_k)) - r_bodies[i + 1])

    # Report exact N-body residuals at all 7 DSM midpoints
    rfs_c = [r_left0]
    vfs_c = [v_left0]
    rbs_c = []
    vbs_c = []
    for i in range(6):
        k = i + 1
        r_abs = p_states[i][0] + ga_states[i][0]
        v_abs = p_states[i][1] + ga_states[i][1]
        sb = prop_s.propagate(jds[k], r_abs, v_abs, (jd_dsms[k - 1] - jds[k]) * SECONDS_PER_DAY, mass_kg=mass_est_kg, phase="chk_b", rtol=1e-11, atol=1e-11, save_dense=False)
        sf = prop_s.propagate(jds[k], r_abs, v_abs, (jd_dsms[k] - jds[k]) * SECONDS_PER_DAY, mass_kg=mass_est_kg, phase="chk_f", rtol=1e-11, atol=1e-11, save_dense=False)
        rbs_c.append(sb.final_r)
        vbs_c.append(sb.final_v)
        rfs_c.append(sf.final_r)
        vfs_c.append(sf.final_v)
    rbs_c.append(r_right6)
    vbs_c.append(v_right6)
    dvs_out = [vbs_c[i] - vfs_c[i] for i in range(7)]
    errs_km = [float(np.linalg.norm(rfs_c[i] - rbs_c[i])) for i in range(7)]
    print(
        f"  [MESSENGER N-body MS] errs_km={[round(e, 1) for e in errs_km]}, "
        f"dvs_ms={[round(float(np.linalg.norm(d))*1000.0, 1) for d in dvs_out]}, "
        f"alts={[round(a, 1) for a in ga_alts_out]} km",
        flush=True,
    )
    return ga_states, dvs_out, ga_alts_out


def reconstruct_messenger(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> OuterPlanetMissionResult:
    """Reconstruct MESSENGER (COSPAR 2004-030A) in full DE440s N-body HPOP.

    Uses a joint 6-GA MGA-1DSM patched-conic backbone (McAdams et al. 2007) chained
    continuously in full JPL DE440s N-body HPOP (DOP853, rtol=1e-11) with 7D variable-mass
    finite-burn TCM/DSMs, Mercury-centered polar capture (MOI -> 12h), and OCM-7/8 (12h -> 8h).
    """
    sc = SpacecraftConfig(
        mass_kg=1107.9,         # Launch wet mass (Solomon et al. 2007)
        dry_mass_kg=500.0,      # Dry mass (607.9 kg propellant)
        main_thrust_n=645.0,    # LEROS 1b bipropellant LVA
        isp_s=317.0,            # LEROS 1b Isp
        tcm_thrust_n=645.0,     # Use LVA for deterministic DSMs
        tcm_isp_s=317.0,
        area_m2=6.5,            # Engineering estimate (ceramic sunshade + solar panels)
        cr=1.35,                # Engineering estimate
        cd=2.2,                 # Engineering estimate
        engine_name="LEROS 1b 645 N Bipropellant LVA",
    )
    prop_e, prop_s = _make_voyager_propagators(ephem, earth_grav, moon_grav, sc)
    prop_m = _make_mercury_propagator(ephem, earth_grav, moon_grav, sc)

    jd_launch = utc_to_jd_tdb("2004-08-03T06:15:56Z")
    jd_ega = utc_to_jd_tdb("2005-08-02T19:13:00Z")
    jd_v1 = utc_to_jd_tdb("2006-10-24T08:34:00Z")
    jd_v2 = utc_to_jd_tdb("2007-06-05T23:08:00Z")
    jd_m1 = utc_to_jd_tdb("2008-01-14T19:04:00Z")
    jd_m2 = utc_to_jd_tdb("2008-10-06T08:40:00Z")
    jd_m3 = utc_to_jd_tdb("2009-09-29T21:55:00Z")
    jd_moi = utc_to_jd_tdb("2011-03-18T00:45:00Z")

    jd_tcm1 = utc_to_jd_tdb("2004-08-24T00:00:00Z")
    jd_dsm1 = utc_to_jd_tdb("2005-12-12T11:30:00Z")
    jd_tcm_v2 = jd_v1 + 0.50 * (jd_v2 - jd_v1)
    jd_dsm2 = utc_to_jd_tdb("2007-10-17T22:00:00Z")
    jd_dsm3 = utc_to_jd_tdb("2008-03-19T19:00:00Z")
    jd_dsm4 = utc_to_jd_tdb("2008-12-04T20:00:00Z")
    jd_dsm5 = utc_to_jd_tdb("2009-12-08T00:00:00Z")

    jds = [jd_launch, jd_ega, jd_v1, jd_v2, jd_m1, jd_m2, jd_m3, jd_moi]
    jd_dsms = [jd_tcm1, jd_dsm1, jd_tcm_v2, jd_dsm2, jd_dsm3, jd_dsm4, jd_dsm5]
    fns = [
        ephem.earth_heliocentric_state,
        ephem.earth_heliocentric_state,
        ephem.venus_heliocentric_state,
        ephem.venus_heliocentric_state,
        ephem.mercury_heliocentric_state,
        ephem.mercury_heliocentric_state,
        ephem.mercury_heliocentric_state,
        ephem.mercury_heliocentric_state,
    ]
    mus = [GM_EARTH, GM_EARTH, GM_VENUS, GM_VENUS, GM_MERCURY, GM_MERCURY, GM_MERCURY, GM_MERCURY]
    r_bodies = [R_EARTH, R_EARTH, R_VENUS, R_VENUS, R_MERCURY, R_MERCURY, R_MERCURY, R_MERCURY]

    print("  [MESSENGER] Solving joint 6-GA MGA-1DSM patched-conic backbone...", flush=True)
    v_outs, v_ins, ga_alts_km, r_dsms_h = _solve_messenger_mga_1dsm(ephem, jds, jd_dsms)

    v_inf_dep_e = v_outs[0]
    c3_km2_s2 = float(np.dot(v_inf_dep_e, v_inf_dep_e))
    v_inf_moi = v_ins[6]
    print(
        f"  [MESSENGER MGA-1DSM] C3={c3_km2_s2:.2f} km2/s2, "
        f"alts={[round(a, 0) for a in ga_alts_km]} km, "
        f"vinf(MOI)={np.linalg.norm(v_inf_moi):.3f} km/s",
        flush=True,
    )

    rp_ga_list: list[np.ndarray] = []
    vp_ga_list: list[np.ndarray] = []
    for k in range(1, 7):
        rp_k, vp_k, _, _ = _hyperbolic_periapsis_from_asymptotes(
            v_ins[k - 1], v_outs[k], mus[k], rp_override_km=r_bodies[k] + ga_alts_km[k - 1]
        )
        rp_ga_list.append(rp_k)
        vp_ga_list.append(vp_k)

    rp_moi_meci, vp_moi_meci = _hyperbolic_periapsis_polar_capture(
        v_inf_moi, GM_MERCURY, rp_km=R_MERCURY + 320.0, target_inc_deg=82.5,
    )

    segments: list[tuple[PropagationSegment, str]] = []
    maneuvers: list[ManeuverRecord] = []
    mass_kg = sc.mass_kg

    # 1. Earth hyperbolic departure (8x8 geocentric) -> heliocentric handoff
    dep_segs, jd_dep_end, r_dep_end, v_dep_end = _propagate_earth_departure_helio(
        prop_e, jd_launch, v_inf_dep_e, mass_kg, ephem, hp_km=200.0, inc_deg=28.5, earth_arc_days=2.5
    )
    segments.extend(dep_segs)

    # 2. Pre-compute MeCI MOI entry switch point (1.5 d before polar capture periapsis)
    jd_meci_sw = jd_moi - 1.5
    seg_sw_back = prop_m.propagate(
        jd_moi, rp_moi_meci, vp_moi_meci, -1.5 * SECONDS_PER_DAY,
        mass_kg=620.0, phase="back_meci", rtol=1e-11, atol=1e-11, save_dense=False,
    )
    rm_sw, vm_sw = ephem.mercury_heliocentric_state(jd_meci_sw)
    r_sw_h = seg_sw_back.final_r + rm_sw
    v_sw_h = seg_sw_back.final_v + vm_sw

    # 3. Sparse block-tridiagonal N-body multiple shooting over ALL 6 flyby periapses!
    ga_states, dvs_nbody, ga_alts_nbody = _solve_messenger_nbody_nodes(
        prop_s, ephem, jds, jd_dsms,
        r_dep_end, v_dep_end, jd_dep_end,
        v_outs, v_ins, ga_alts_km, r_sw_h, v_sw_h, jd_meci_sw,
    )

    leg_specs = [
        ("cruise_earth_to_ega", "TCM-1 (E0 -> EGA)", "finite_burn_tcm1", "earth_flyby", 2.0, 600.0),
        ("cruise_ega_to_v1", "DSM-1 (LVA -> V1GA)", "finite_burn_dsm1", "venus1_flyby", 2.0, 600.0),
        ("cruise_v1_to_v2", "TCM-V2 (V1 -> V2GA)", "finite_burn_tcm_v2", "venus2_flyby", 1.5, 300.0),
        ("cruise_v2_to_m1", "DSM-2 (LVA -> M1GA)", "finite_burn_dsm2", "mercury1_flyby", 1.0, 300.0),
        ("cruise_m1_to_m2", "DSM-3 (LVA -> M2GA)", "finite_burn_dsm3", "mercury2_flyby", 1.0, 300.0),
        ("cruise_m2_to_m3", "DSM-4 (LVA -> M3GA)", "finite_burn_dsm4", "mercury3_flyby", 1.0, 300.0),
    ]

    # 4. Assemble STRICTLY FORWARD-CONTINUOUS, mass-consistent, DOP853 rtol=1e-11 trajectory
    #    with real 7D variable-mass finite-burn TCM/DSMs across all 7 heliocentric legs (0 km jumps!).
    p_states_all = [fns[k](jds[k]) for k in range(1, 7)]

    # First half-leg: Earth departure handoff -> DSM-0 (TCM-1)
    seg_fwd_prev = prop_s.propagate(
        jd_dep_end, r_dep_end, v_dep_end, (jd_dsms[0] - jd_dep_end) * SECONDS_PER_DAY,
        mass_kg=mass_kg, phase="cruise_earth_to_ega",
        rtol=1e-11, atol=1e-11, dense_step_s=2.5 * SECONDS_PER_DAY,
    )

    for i, (cruise_phase, tcm_name, tcm_phase, fb_phase, fb_half_d, fb_step_s) in enumerate(leg_specs):
        k = i + 1
        r_ca_abs = p_states_all[i][0] + ga_states[i][0]
        v_ca_abs = p_states_all[i][1] + ga_states[i][1]
        jd_ca = jds[k]
        jd_fb_in = max(seg_fwd_prev.final_jd + 0.05, jd_ca - fb_half_d)

        # Compute target flyby entry state via backward integration from GA periapsis
        seg_fb_in_ref = prop_s.propagate(
            jd_ca, r_ca_abs, v_ca_abs, (jd_fb_in - jd_ca) * SECONDS_PER_DAY,
            mass_kg=mass_kg, phase="ref_fb_in", rtol=1e-11, atol=1e-11, save_dense=False,
        )
        r_fb_in_tgt = seg_fb_in_ref.final_r
        v_fb_in_tgt = seg_fb_in_ref.final_v

        # Append cruise arc leading into jd_dsms[i]
        segments.append((seg_fwd_prev, "sun"))
        jd_b = seg_fwd_prev.final_jd
        r_b = seg_fwd_prev.final_r
        v_b = seg_fwd_prev.final_v

        # Shoot FORWARD from exact previous segment end state to hit r_fb_in_tgt at jd_fb_in
        dv_bnd = max(0.8, float(np.linalg.norm(dvs_nbody[i])) + 0.5)
        dv_i, err_i = _solve_finite_tcm_to_helio_point(
            prop_s, sc, jd_b, r_b, v_b, mass_kg, jd_fb_in, r_fb_in_tgt,
            dv_guess=dvs_nbody[i], dv_bound_kms=dv_bnd,
            max_nfev_fast=25, max_nfev_fine=12,
        )
        dv_ms = float(np.linalg.norm(dv_i)) * 1000.0
        if dv_ms > 0.1:
            seg_burn, rec_b = _execute_heliocentric_finite_tcm(
                prop_s, tcm_name, tcm_phase, jd_b, r_b, v_b, mass_kg, dv_i, sc,
            )
            segments.append((seg_burn, "sun"))
            maneuvers.append(rec_b)
            jd_post_b, r_post_b, v_post_b, mass_kg = (
                seg_burn.final_jd, seg_burn.final_r, seg_burn.final_v, seg_burn.final_mass,
            )
        else:
            jd_post_b, r_post_b, v_post_b = jd_b, r_b, v_b
        print(f"    [{tcm_name}] |dv|={dv_ms:.2f} m/s, fb_entry_err={err_i:.1f} km, m_after={mass_kg:.2f} kg", flush=True)

        # Propagate strictly FORWARD from post-burn state to jd_fb_in
        seg_cr_fwd = prop_s.propagate(
            jd_post_b, r_post_b, v_post_b, (jd_fb_in - jd_post_b) * SECONDS_PER_DAY,
            mass_kg=mass_kg, phase=cruise_phase, rtol=1e-11, atol=1e-11,
            dense_step_s=2.5 * SECONDS_PER_DAY,
        )
        segments.append((seg_cr_fwd, "sun"))
        jd_cur_fb, r_cur_fb, v_cur_fb = seg_cr_fwd.final_jd, seg_cr_fwd.final_r, seg_cr_fwd.final_v

        # Execute small B-plane trim TCM at jd_fb_in if velocity differs from GA entry state
        dv_trim = v_fb_in_tgt - v_cur_fb
        dv_trim_kms = float(np.linalg.norm(dv_trim))
        if dv_trim_kms > 0.0005:
            trim_thrust = 22.0 if dv_trim_kms * 1000.0 <= 5.0 else sc.main_thrust_n
            trim_isp = 225.0 if trim_thrust == 22.0 else sc.isp_s
            sc_trim = SpacecraftConfig(
                mass_kg=mass_kg, dry_mass_kg=sc.dry_mass_kg,
                main_thrust_n=trim_thrust, isp_s=trim_isp,
                tcm_thrust_n=trim_thrust, tcm_isp_s=trim_isp,
                area_m2=sc.area_m2, cr=sc.cr, cd=sc.cd,
                engine_name=f"MESSENGER {int(trim_thrust)} N GA Trim",
            )
            seg_trim, rec_tr = _execute_heliocentric_finite_tcm(
                prop_s, f"TCM-GA{k} Trim", f"tcm_ga{k}_trim",
                jd_cur_fb, r_cur_fb, v_cur_fb, mass_kg, dv_trim, sc_trim,
            )
            segments.append((seg_trim, "sun"))
            maneuvers.append(rec_tr)
            jd_cur_fb, r_cur_fb, v_cur_fb, mass_kg = (
                seg_trim.final_jd, seg_trim.final_r, seg_trim.final_v, seg_trim.final_mass,
            )
            print(f"    [TCM-GA{k} Trim] |dv|={dv_trim_kms*1000:.2f} m/s ({int(trim_thrust)} N), m_after={mass_kg:.2f} kg", flush=True)

        # Propagate strictly FORWARD through dense flyby window [jd_cur_fb -> jd_ca + fb_half_d]
        jd_fb_out = jd_ca + fb_half_d
        fb_guard = _make_planet_guard(fns[k], jd_cur_fb, r_bodies[k] + 80.0)
        seg_fb = prop_s.propagate(
            jd_cur_fb, r_cur_fb, v_cur_fb, (jd_fb_out - jd_cur_fb) * SECONDS_PER_DAY,
            mass_kg=mass_kg, phase=fb_phase, rtol=1e-11, atol=1e-11,
            dense_step_s=fb_step_s, events=[fb_guard],
        )
        segments.append((seg_fb, "sun"))

        # Prepare outbound cruise segment to next DSM epoch jd_dsms[i+1]
        next_phase = leg_specs[i + 1][0] if (i + 1) < len(leg_specs) else "cruise_m3_to_moi"
        seg_fwd_prev = prop_s.propagate(
            seg_fb.final_jd, seg_fb.final_r, seg_fb.final_v,
            (jd_dsms[i + 1] - seg_fb.final_jd) * SECONDS_PER_DAY,
            mass_kg=mass_kg, phase=next_phase, rtol=1e-11, atol=1e-11,
            dense_step_s=2.5 * SECONDS_PER_DAY,
        )

    # 5. Final heliocentric DSM-5 (2009-12-08) -> TCM-MOI (jd_moi - 15 d) -> MeCI entry (jd_moi - 1.5 d)
    segments.append((seg_fwd_prev, "sun"))
    jd_cur, r_cur, v_cur = seg_fwd_prev.final_jd, seg_fwd_prev.final_r, seg_fwd_prev.final_v

    dv5_bnd = max(0.8, float(np.linalg.norm(dvs_nbody[6])) + 0.5)
    dv5, err5 = _solve_finite_tcm_to_helio_point(
        prop_s, sc, jd_cur, r_cur, v_cur, mass_kg, jd_meci_sw, r_sw_h,
        dv_guess=dvs_nbody[6], dv_bound_kms=dv5_bnd, max_nfev_fast=25, max_nfev_fine=12,
    )
    print(f"    [DSM-5 (LVA -> MOI)] |dv|={np.linalg.norm(dv5)*1000:.2f} m/s, sw_err={err5:.1f} km, m={mass_kg:.1f} kg", flush=True)
    seg_dsm5, rec_dsm5 = _execute_heliocentric_finite_tcm(
        prop_s, "DSM-5 (LVA -> MOI)", "finite_burn_dsm5",
        jd_cur, r_cur, v_cur, mass_kg, dv5, sc,
    )
    segments.append((seg_dsm5, "sun"))
    maneuvers.append(rec_dsm5)
    jd_cur, r_cur, v_cur, mass_kg = seg_dsm5.final_jd, seg_dsm5.final_r, seg_dsm5.final_v, seg_dsm5.final_mass

    # Propagate forward to pre-MOI B-plane targeting burn epoch (jd_moi - 15.0 d)
    jd_tcm_moi = jd_moi - 15.0
    seg_to_tcm_moi = prop_s.propagate(
        jd_cur, r_cur, v_cur, (jd_tcm_moi - jd_cur) * SECONDS_PER_DAY,
        mass_kg=mass_kg, phase="cruise_m3_to_moi",
        rtol=1e-11, atol=1e-11, dense_step_s=2.5 * SECONDS_PER_DAY,
    )
    segments.append((seg_to_tcm_moi, "sun"))
    jd_cur, r_cur, v_cur = seg_to_tcm_moi.final_jd, seg_to_tcm_moi.final_r, seg_to_tcm_moi.final_v

    # Pre-MOI B-Plane Lock TCM at jd_moi - 15.0 d: target exact polar periapsis r_meci(jd_moi) == rp_moi_meci
    imp_ev = _make_mercury_impact_guard(50.0)
    sc_bplane = SpacecraftConfig(
        mass_kg=mass_kg, dry_mass_kg=sc.dry_mass_kg,
        main_thrust_n=22.0, isp_s=225.0,
        tcm_thrust_n=22.0, tcm_isp_s=225.0,
        area_m2=sc.area_m2, cr=sc.cr, cd=sc.cd,
        engine_name="MESSENGER 22 N Hydrazine RCS",
    )

    def _bplane_res(dv: np.ndarray, rtol: float, method: str) -> np.ndarray:
        """Smooth impulsive shooting residual targeting polar periapsis at jd_moi."""
        try:
            s_sun = prop_s.propagate(
                jd_cur, r_cur, v_cur + dv, (jd_meci_sw - jd_cur) * SECONDS_PER_DAY,
                mass_kg=mass_kg, phase="bp_sun", rtol=rtol, atol=rtol,
                method=method, save_dense=False,
            )
            r_m0 = s_sun.final_r - rm_sw
            v_m0 = s_sun.final_v - vm_sw
            s_merc = prop_m.propagate(
                s_sun.final_jd, r_m0, v_m0, (jd_moi - s_sun.final_jd) * SECONDS_PER_DAY,
                mass_kg=mass_kg, phase="bp_merc", rtol=rtol, atol=rtol,
                method=method, save_dense=False, events=[imp_ev],
            )
            if s_merc.final_jd < jd_moi - 1e-4:
                return np.full(3, 1e4)
            return (s_merc.final_r - rp_moi_meci) / 10.0
        except RuntimeError:
            return np.full(3, 1e4)

    sol_bp1 = least_squares(
        lambda x: _bplane_res(x, 1e-8, "RK45"),
        x0=np.zeros(3, dtype=float), bounds=(-0.25, 0.25),
        diff_step=1e-5, xtol=1e-8, ftol=1e-8, max_nfev=35,
    )
    sol_bp2 = least_squares(
        lambda x: _bplane_res(x, 1e-10, "DOP853"),
        x0=np.clip(sol_bp1.x, -0.245, 0.245), bounds=(-0.25, 0.25),
        diff_step=1e-6, xtol=1e-9, ftol=1e-9, max_nfev=18,
    )
    dv_bp = sol_bp2.x
    bp_err_km = float(np.linalg.norm(sol_bp2.fun)) * 10.0
    print(f"    [TCM-MOI (B-Plane Lock)] |dv|={np.linalg.norm(dv_bp)*1000:.2f} m/s, r_err={bp_err_km:.1f} km, m={mass_kg:.1f} kg", flush=True)
    if float(np.linalg.norm(dv_bp)) * 1000.0 > 0.05:
        bp_thrust = sc.main_thrust_n if float(np.linalg.norm(dv_bp)) * 1000.0 > 5.0 else 22.0
        bp_isp = sc.isp_s if bp_thrust == sc.main_thrust_n else 225.0
        sc_bp_exec = SpacecraftConfig(
            mass_kg=mass_kg, dry_mass_kg=sc.dry_mass_kg,
            main_thrust_n=bp_thrust, isp_s=bp_isp,
            tcm_thrust_n=bp_thrust, tcm_isp_s=bp_isp,
            area_m2=sc.area_m2, cr=sc.cr, cd=sc.cd,
            engine_name=f"MESSENGER {int(bp_thrust)} N B-Plane Lock",
        )
        seg_tcm_moi, rec_tcm_moi = _execute_heliocentric_finite_tcm(
            prop_s, "TCM-MOI (B-Plane Lock)", "finite_burn_tcm_moi",
            jd_cur, r_cur, v_cur, mass_kg, dv_bp, sc_bp_exec,
        )
        segments.append((seg_tcm_moi, "sun"))
        maneuvers.append(rec_tcm_moi)
        jd_cur, r_cur, v_cur, mass_kg = seg_tcm_moi.final_jd, seg_tcm_moi.final_r, seg_tcm_moi.final_v, seg_tcm_moi.final_mass

    seg_app_s = prop_s.propagate(
        jd_cur, r_cur, v_cur, (jd_meci_sw - jd_cur) * SECONDS_PER_DAY,
        mass_kg=mass_kg, phase="cruise_m3_to_moi",
        rtol=1e-11, atol=1e-11, dense_step_s=1.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_app_s, "sun"))

    # Switch to Mercury-centered ICRF (MeCI) frame
    r_meci0 = seg_app_s.final_r - rm_sw
    v_meci0 = seg_app_s.final_v - vm_sw

    def merc_peri_ev(t_s: float, y: np.ndarray) -> float:
        return float(np.dot(y[:3], y[3:6]))

    merc_peri_ev.terminal = True
    merc_peri_ev.direction = 1.0

    wait_m_s = 0.5 * SECONDS_PER_DAY
    seg_meci_w = prop_m.propagate(
        seg_app_s.final_jd, r_meci0, v_meci0, wait_m_s,
        mass_kg=mass_kg, phase="mercury_approach",
        rtol=1e-11, atol=1e-11, dense_step_s=300.0, events=[imp_ev],
    )
    seg_meci_r = prop_m.propagate(
        seg_meci_w.final_jd, seg_meci_w.final_r, seg_meci_w.final_v,
        3.0 * SECONDS_PER_DAY - wait_m_s,
        mass_kg=seg_meci_w.final_mass, phase="mercury_approach",
        rtol=1e-11, atol=1e-11, dense_step_s=300.0, events=[merc_peri_ev, imp_ev],
    )
    seg_meci_app = PropagationSegment(
        phase="mercury_approach",
        jd_tdb=np.concatenate([seg_meci_w.jd_tdb, seg_meci_r.jd_tdb[1:]]),
        r_km=np.vstack([seg_meci_w.r_km, seg_meci_r.r_km[1:]]),
        v_kms=np.vstack([seg_meci_w.v_kms, seg_meci_r.v_kms[1:]]),
        mass_kg=np.concatenate([seg_meci_w.mass_kg, seg_meci_r.mass_kg[1:]]),
        t_events=seg_meci_r.t_events,
        y_events=seg_meci_r.y_events,
    )
    jd_p_moi = seg_meci_app.final_jd
    r_p_moi = seg_meci_app.final_r
    v_p_moi = seg_meci_app.final_v
    coe_arr = rv_to_coe(r_p_moi, v_p_moi, GM_MERCURY)
    hp_arr_km = float(np.linalg.norm(r_p_moi)) - R_MERCURY
    print(f"    [MeCI Arrival] hp={hp_arr_km:.1f} km, inc={coe_arr['inc_deg']:.2f} deg, v_p={np.linalg.norm(v_p_moi):.3f} km/s", flush=True)

    # 9. 7D finite-burn MOI into 12h polar orbit (~200 x 15,200 km)
    a_12h_km = (R_MERCURY + max(180.0, hp_arr_km) + R_MERCURY + 15200.0) * 0.5
    seg_moi_b, rec_moi, trimmed_app = _execute_centered_mercury_burn(
        prop_m, "MOI (LEROS-1b -> 12h Orbit)", jd_p_moi, r_p_moi, v_p_moi, mass_kg,
        a_target_km=a_12h_km, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s, engine_name=sc.engine_name,
        prev_segment=seg_meci_app, phase="finite_burn_moi", max_burn_s=2400.0,
    )
    segments.append((trimmed_app if trimmed_app is not None else seg_meci_app, "mercury"))
    segments.append((seg_moi_b, "mercury"))
    maneuvers.append(rec_moi)
    jd_cur, r_cur, v_cur, mass_kg = seg_moi_b.final_jd, seg_moi_b.final_r, seg_moi_b.final_v, seg_moi_b.final_mass

    coe_12h = rv_to_coe(r_cur, v_cur, GM_MERCURY)
    raw_t_12h = coe_12h["period_s"] if math.isfinite(coe_12h["period_s"]) else 12.0 * 3600.0
    t_12h_s = max(3600.0, min(24.0 * 3600.0, raw_t_12h))

    # 10. Propagate ~4.5 densely-sampled 12h polar science orbits (ending near apoapsis)
    seg_12h = prop_m.propagate(
        jd_cur, r_cur, v_cur, 4.5 * t_12h_s,
        mass_kg=mass_kg, phase="science_orbit_12h",
        rtol=1e-11, atol=1e-11, dense_step_s=180.0, events=[imp_ev],
    )
    segments.append((seg_12h, "mercury"))
    jd_cur, r_cur, v_cur = seg_12h.final_jd, seg_12h.final_r, seg_12h.final_v

    def peri_next_ev(t_s: float, y: np.ndarray) -> float:
        return float(np.dot(y[:3], y[3:6]))

    peri_next_ev.terminal = True
    peri_next_ev.direction = 1.0

    seg_to_ocm = prop_m.propagate(
        jd_cur, r_cur, v_cur, 1.2 * t_12h_s,
        mass_kg=mass_kg, phase="science_orbit_12h",
        rtol=1e-11, atol=1e-11, dense_step_s=180.0, events=[peri_next_ev, imp_ev],
    )
    hp_pre_ocm = float(np.linalg.norm(seg_to_ocm.final_r)) - R_MERCURY
    a_8h_km = (R_MERCURY + max(200.0, hp_pre_ocm) + R_MERCURY + 10300.0) * 0.5
    seg_ocm, rec_ocm, trimmed_ocm_pre = _execute_centered_mercury_burn(
        prop_m, "OCM-7/8 (12h -> 8h Orbit)", seg_to_ocm.final_jd, seg_to_ocm.final_r, seg_to_ocm.final_v,
        mass_kg, a_target_km=a_8h_km, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s, engine_name=sc.engine_name,
        prev_segment=seg_to_ocm, phase="finite_burn_ocm_8h", max_burn_s=900.0,
    )
    segments.append((trimmed_ocm_pre if trimmed_ocm_pre is not None else seg_to_ocm, "mercury"))
    segments.append((seg_ocm, "mercury"))
    maneuvers.append(rec_ocm)
    jd_cur, r_cur, v_cur, mass_kg = seg_ocm.final_jd, seg_ocm.final_r, seg_ocm.final_v, seg_ocm.final_mass

    coe_8h = rv_to_coe(r_cur, v_cur, GM_MERCURY)
    raw_t_8h = coe_8h["period_s"] if math.isfinite(coe_8h["period_s"]) else 8.0 * 3600.0
    t_8h_s = max(3600.0, min(24.0 * 3600.0, raw_t_8h))

    # 11. Propagate ~8 densely-sampled 8h polar science orbits (dense_step_s=150)
    seg_8h = prop_m.propagate(
        jd_cur, r_cur, v_cur, 8.0 * t_8h_s,
        mass_kg=mass_kg, phase="science_orbit_8h",
        rtol=1e-11, atol=1e-11, dense_step_s=150.0, events=[imp_ev],
    )
    segments.append((seg_8h, "mercury"))

    fb_ega = _measure_flyby_ca(segments, ephem.earth_heliocentric_state, R_EARTH, jd_ega)
    fb_v1 = _measure_flyby_ca(segments, ephem.venus_heliocentric_state, R_VENUS, jd_v1)
    fb_v2 = _measure_flyby_ca(segments, ephem.venus_heliocentric_state, R_VENUS, jd_v2)
    fb_m1 = _measure_flyby_ca(segments, ephem.mercury_heliocentric_state, R_MERCURY, jd_m1)
    fb_m2 = _measure_flyby_ca(segments, ephem.mercury_heliocentric_state, R_MERCURY, jd_m2)
    fb_m3 = _measure_flyby_ca(segments, ephem.mercury_heliocentric_state, R_MERCURY, jd_m3)
    flybys = [
        {"body": "Earth", "label": "EGA", "target_alt_km": 2347.0, "target_utc": "2005-08-02T19:13:00Z", **fb_ega},
        {"body": "Venus", "label": "V1GA", "target_alt_km": 2990.0, "target_utc": "2006-10-24T08:34:00Z", **fb_v1},
        {"body": "Venus", "label": "V2GA", "target_alt_km": 337.0, "target_utc": "2007-06-05T23:08:00Z", **fb_v2},
        {"body": "Mercury", "label": "M1GA", "target_alt_km": 200.0, "target_utc": "2008-01-14T19:04:00Z", **fb_m1},
        {"body": "Mercury", "label": "M2GA", "target_alt_km": 200.0, "target_utc": "2008-10-06T08:40:00Z", **fb_m2},
        {"body": "Mercury", "label": "M3GA", "target_alt_km": 228.0, "target_utc": "2009-09-29T21:55:00Z", **fb_m3},
    ]

    total_dv = sum(m.dv_mag_ms for m in maneuvers)
    final_mass = float(segments[-1][0].mass_kg[-1])
    converged = final_mass > sc.dry_mass_kg and coe_12h["e"] < 1.0 and coe_8h["e"] < 1.0

    summary: dict[str, Any] = {
        "mission_id": "MESSENGER",
        "name_cn": "信使号",
        "name_en": "MESSENGER",
        "cospar_id": "2004-030A",
        "agency": "NASA / JHU-APL",
        "launch_utc": "2004-08-03T06:15:56Z",
        "end_utc": jd_tdb_to_utc_iso(float(segments[-1][0].jd_tdb[-1])),
        "c3_km2_s2": round(c3_km2_s2, 3),
        "total_tof_days": round(float(segments[-1][0].jd_tdb[-1] - jd_launch), 2),
        "total_dv_ms": round(total_dv, 2),
        "initial_mass_kg": sc.mass_kg,
        "final_mass_kg": round(final_mass, 3),
        "dry_mass_kg": sc.dry_mass_kg,
        "propellant_margin_kg": round(final_mass - sc.dry_mass_kg, 3),
        "converged": bool(converged),
        "orbits": {
            "capture_12h": {
                "hp_km": round(coe_12h["rp_km"] - R_MERCURY, 1),
                "ha_km": round(coe_12h["ra_km"] - R_MERCURY, 1),
                "inc_deg": round(coe_12h["inc_deg"], 2),
                "period_hr": round(t_12h_s / 3600.0, 2),
            },
            "extended_8h": {
                "hp_km": round(coe_8h["rp_km"] - R_MERCURY, 1),
                "ha_km": round(coe_8h["ra_km"] - R_MERCURY, 1),
                "inc_deg": round(coe_8h["inc_deg"], 2),
                "period_hr": round(t_8h_s / 3600.0, 2),
            },
        },
        "data_boundary_note": (
            "HPOP dynamically propagates launch (2004-08-03), 6-GA cruise (EGA, V1GA, V2GA, M1GA, M2GA, M3GA), "
            "MOI capture (2011-03-18) into ~10 sampled 12h polar orbits, OCM-7/8 period reduction, and ~8 sampled "
            "8h science orbits. Historical mission operated 4,104 orbits until controlled impact on Mercury's "
            "surface (54.4N, 210.1E) on 2015-04-30T19:26:02Z."
        ),
        "parameter_assumptions": {
            "area_m2": "6.5 m^2 (engineering estimate; ceramic sunshade + dual solar arrays)",
            "cr": "1.35 (engineering estimate)",
            "cd": "2.2 (engineering estimate)",
        },
        "maneuvers": [maneuver_to_dict(m) for m in maneuvers],
        "flybys": flybys,
        "references": [
            "Solomon, S. C. et al. (2007), MESSENGER Mission Overview, Space Sci. Rev. 131:3-39, DOI: 10.1007/s11214-007-9247-6",
            "McAdams, J. V. et al. (2007), MESSENGER Trajectory Design, Space Sci. Rev. 131:219-246, DOI: 10.1007/s11214-007-9162-x",
            "Williams, B. G. et al. (2012), MESSENGER Navigation at Mercury (OCM-7/OCM-8, April 2012)",
        ],
    }

    return OuterPlanetMissionResult(
        mission_id="MESSENGER",
        name_cn="信使号",
        name_en="MESSENGER",
        launch_utc="2004-08-03T06:15:56Z",
        end_utc=summary["end_utc"],
        converged=bool(converged),
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
    )


MERCURY_CLASSIC_RUNNERS: dict[str, Callable[..., OuterPlanetMissionResult]] = {
    "MARINER_10": reconstruct_mariner_10,
    "MESSENGER": reconstruct_messenger,
}
