"""Interplanetary trajectory solvers: Universal-variable Lambert & N-body Mars targeting."""

from __future__ import annotations

import math
import numpy as np
from scipy.optimize import least_squares

from .constants import GM_EARTH, GM_MARS, GM_SUN, R_EARTH, R_MARS, SECONDS_PER_DAY
from .elements import rv_to_coe
from .propagator import HPOPPropagator


def _stumpff_c(z: float) -> float:
    if z > 1e-6:
        s = math.sqrt(z)
        return (1.0 - math.cos(s)) / z
    if z < -1e-6:
        s = math.sqrt(-z)
        return (math.cosh(s) - 1.0) / (-z)
    return 0.5 - z / 24.0 + (z * z) / 720.0


def _stumpff_s(z: float) -> float:
    if z > 1e-6:
        s = math.sqrt(z)
        return (s - math.sin(s)) / (s * s * s)
    if z < -1e-6:
        s = math.sqrt(-z)
        return (math.sinh(s) - s) / (s * s * s)
    return 1.0 / 6.0 - z / 120.0 + (z * z) / 5040.0


def solve_lambert_universal(
    r1: np.ndarray,
    r2: np.ndarray,
    tof_s: float,
    mu: float = GM_SUN,
    prograde: bool = True,
) -> tuple[np.ndarray, np.ndarray]:
    """Solve the 0-revolution Lambert problem using Bate-Mueller-White universal variables.

    Returns (v1_kms, v2_kms) in the same inertial frame as r1, r2.
    """
    r1 = np.asarray(r1, dtype=float)
    r2 = np.asarray(r2, dtype=float)
    r1_mag = float(np.linalg.norm(r1))
    r2_mag = float(np.linalg.norm(r2))
    cross_z = float(r1[0] * r2[1] - r1[1] * r2[0])
    cos_dnu = max(-1.0, min(1.0, float(np.dot(r1, r2)) / (r1_mag * r2_mag)))
    if prograde:
        dnu = math.acos(cos_dnu) if cross_z >= 0.0 else 2.0 * math.pi - math.acos(cos_dnu)
    else:
        dnu = 2.0 * math.pi - math.acos(cos_dnu) if cross_z >= 0.0 else math.acos(cos_dnu)

    if 1.0 - cos_dnu < 1e-14:
        raise ValueError("Lambert transfer angle is singular (0 deg)")

    A = math.sin(dnu) * math.sqrt(r1_mag * r2_mag / (1.0 - cos_dnu))
    if abs(A) < 1e-12:
        raise ValueError("Lambert transfer angle is singular (0 or pi)")

    def tof_of_z(z: float) -> tuple[float, float, float, float]:
        C = _stumpff_c(z)
        S = _stumpff_s(z)
        y = r1_mag + r2_mag + A * (z * S - 1.0) / math.sqrt(max(1e-18, C))
        if y < 0.0:
            return -1.0, y, C, S
        chi = math.sqrt(y / C)
        t = (chi * chi * chi * S + A * math.sqrt(y)) / math.sqrt(mu)
        return t, y, C, S

    # Bracket z where y(z) > 0 and tof(z) crosses tof_s
    z_low = -4.0 * math.pi * math.pi
    z_high = 4.0 * math.pi * math.pi - 1e-3
    # Ensure y(z_low) > 0 (bounded iterations to prevent float64 stalls)
    for _ in range(120):
        if tof_of_z(z_low)[1] > 0.0 or (z_high - z_low) < 1e-14:
            break
        z_low = 0.5 * (z_low + z_high)
    # Dynamically expand z_low downward for fast hyperbolic transfers
    t_lo, y_lo, _, _ = tof_of_z(z_low)
    for _ in range(40):
        if y_lo <= 0.0 or t_lo <= tof_s or z_low < -1e6:
            break
        z_cand = z_low * 2.0
        t_c, y_c, _, _ = tof_of_z(z_cand)
        if y_c <= 0.0:
            break
        z_low, t_lo, y_lo = z_cand, t_c, y_c
    # Bracket upper bound strictly (bounded iterations)
    t_hi, _, _, _ = tof_of_z(z_high)
    z_max = (2.0 * math.pi) ** 2
    for _ in range(120):
        if t_hi >= tof_s or z_high >= z_max - 1e-7:
            break
        z_high = 0.5 * (z_high + z_max)
        t_hi, _, _, _ = tof_of_z(z_high)

    # Bisection polish for rock-solid convergence
    z = 0.5 * (z_low + z_high)
    for _ in range(120):
        t_cur, y_cur, C, S = tof_of_z(z)
        if y_cur <= 0.0 or t_cur < tof_s:
            z_low = z
        else:
            z_high = z
        z = 0.5 * (z_low + z_high)
        if abs(t_cur - tof_s) < 1e-6 or (z_high - z_low) < 1e-13:
            break

    t_final, y, C, S = tof_of_z(z)
    if y <= 0.0 or abs(t_final - tof_s) > max(1.0, 1e-3 * tof_s):
        raise RuntimeError(
            f"Lambert solver did not converge to target TOF: got {t_final:.3f} s vs {tof_s:.3f} s"
        )
    f = 1.0 - y / r1_mag
    g = A * math.sqrt(y / mu)
    g_dot = 1.0 - y / r2_mag
    v1 = (r2 - f * r1) / g
    v2 = (g_dot * r2 - r1) / g
    return v1, v2


def build_earth_hyperbolic_departure_state(
    v_inf_kms: np.ndarray,
    hp_km: float = 200.0,
    inc_deg: float = 28.5,
) -> tuple[np.ndarray, np.ndarray]:
    """Construct geocentric EME2000 periapsis state (r_p, v_p) of an Earth escape hyperbola
    whose outgoing asymptote matches v_inf_kms.

    Uses standard patched-conic turning angle delta so that r_p is at altitude hp_km
    in the orbit plane containing v_inf_kms and chosen to be prograde near inc_deg.
    """
    v_inf_vec = np.asarray(v_inf_kms, dtype=float)
    v_inf = float(np.linalg.norm(v_inf_vec))
    s_hat = v_inf_vec / v_inf  # outgoing asymptote unit vector

    r_p_mag = R_EARTH + hp_km
    v_p_mag = math.sqrt(v_inf * v_inf + 2.0 * GM_EARTH / r_p_mag)
    e = 1.0 + r_p_mag * v_inf * v_inf / GM_EARTH
    beta = math.acos(max(-1.0, min(1.0, 1.0 / e)))  # angle between r_p_hat and s_hat

    # Choose orbital angular momentum unit vector h_hat perpendicular to s_hat
    # satisfying h_hat . z_axis = cos(inc_deg) whenever inc_deg >= |dec(s_hat)|.
    z_axis = np.array([0.0, 0.0, 1.0])
    h_proj = z_axis - float(np.dot(z_axis, s_hat)) * s_hat
    cos_dec = float(np.linalg.norm(h_proj))
    if cos_dec < 1e-6:
        h_proj = np.array([0.0, 1.0, 0.0]) - s_hat[1] * s_hat
        h_hat = h_proj / float(np.linalg.norm(h_proj))
    else:
        e1 = h_proj / cos_dec  # meridian unit vector perp to s_hat (e1_z = cos_dec)
        e2 = np.cross(s_hat, e1)  # horizontal unit vector perp to s_hat (e2_z = 0)
        e2_norm = float(np.linalg.norm(e2))
        if e2_norm > 1e-12:
            e2 = e2 / e2_norm
        cos_inc = math.cos(math.radians(inc_deg))
        alpha = max(-1.0, min(1.0, cos_inc / cos_dec))
        beta_h = math.sqrt(max(0.0, 1.0 - alpha * alpha))
        h_hat = alpha * e1 + beta_h * e2
        h_hat = h_hat / float(np.linalg.norm(h_hat))

    # Build orthonormal basis in orbit plane: s_hat and q_hat = h_hat x s_hat
    q_hat = np.cross(h_hat, s_hat)
    q_hat = q_hat / float(np.linalg.norm(q_hat))

    # Outgoing asymptote is at true anomaly +nu_inf = pi - beta (cos(nu_inf) = -1/e).
    # Therefore periapsis is rotated by -nu_inf from s_hat in the prograde orbit plane:
    # r_p_hat = cos(-nu_inf) * s_hat + sin(-nu_inf) * q_hat = -cos(beta) * s_hat - sin(beta) * q_hat
    # v_p_hat = h_hat x r_p_hat = sin(beta) * s_hat - cos(beta) * q_hat
    r_p_hat = -math.cos(beta) * s_hat - math.sin(beta) * q_hat
    v_p_hat = math.sin(beta) * s_hat - math.cos(beta) * q_hat
    return r_p_mag * r_p_hat, v_p_mag * v_p_hat


def solve_heliocentric_dsm_to_mars(
    prop_sun: HPOPPropagator,
    jd_dsm: float,
    r_dsm_h: np.ndarray,
    v_dsm_h_before: np.ndarray,
    jd_moi_nom: float,
    target_hp_km: float = 400.0,
    target_inc_deg: float = 10.5,
    mass_kg: float = 4980.0,
) -> tuple[np.ndarray, float]:
    """Solve for the 3D heliocentric DSM delta-V vector (km/s) at jd_dsm that targets
    Mars periareion altitude target_hp_km and Mars-centered inclination target_inc_deg
    around jd_moi_nom in full N-body heliocentric HPOP.

    Returns (dv_dsm_kms, jd_periareion).
    """
    ephem = prop_sun.fm.ephem
    r_mars_nom, _ = ephem.mars_heliocentric_state(jd_moi_nom)
    tof_nom = (jd_moi_nom - jd_dsm) * SECONDS_PER_DAY

    # Stage 1: Lambert initial guess from r_dsm_h to Mars at jd_moi_nom
    v1_lam, v2_lam = solve_lambert_universal(r_dsm_h, r_mars_nom, tof_nom, mu=GM_SUN, prograde=True)
    dv0 = v1_lam - v_dsm_h_before
    _, v_mars_nom = ephem.mars_heliocentric_state(jd_moi_nom)
    v_inf_est = v2_lam - v_mars_nom
    v_inf_hat = v_inf_est / max(1e-9, float(np.linalg.norm(v_inf_est)))
    # B-plane orthonormal basis: b_pro gives prograde h_z > 0, b_pol gives polar h_z ~ 0
    b_pro = np.cross(v_inf_hat, np.array([0.0, 0.0, 1.0]))
    b_pro_n = float(np.linalg.norm(b_pro))
    if b_pro_n < 1e-6:
        b_pro = np.cross(v_inf_hat, np.array([0.0, 1.0, 0.0]))
        b_pro_n = float(np.linalg.norm(b_pro))
    b_pro = b_pro / b_pro_n
    b_pol = np.cross(v_inf_hat, b_pro)
    b_pol = b_pol / max(1e-9, float(np.linalg.norm(b_pol)))
    inc_rad = math.radians(target_inc_deg)
    b_aim = math.cos(inc_rad) * b_pro + math.sin(inc_rad) * b_pol
    b_aim = b_aim / max(1e-9, float(np.linalg.norm(b_aim)))

    def _make_mars_guard(jd_origin: float):
        def _mars_guard_ev(t_s: float, y: np.ndarray) -> float:
            jd_c = jd_origin + t_s / SECONDS_PER_DAY
            rm, _ = ephem.mars_heliocentric_state(jd_c)
            return float(np.linalg.norm(y[:3] - rm) - 2000.0)

        _mars_guard_ev.terminal = True
        _mars_guard_ev.direction = -1.0
        return _mars_guard_ev

    _mars_guard_ev = _make_mars_guard(jd_dsm)

    # Stage 2: 3D Mars B-plane offset hit on the correct prograde/polar/retrograde side
    r_offset_km = 8000.0 * b_aim

    def res_hit(dv: np.ndarray) -> np.ndarray:
        try:
            seg = prop_sun.propagate(
                jd_dsm, r_dsm_h, v_dsm_h_before + dv, tof_nom,
                mass_kg=mass_kg, phase="shoot_hit", rtol=1e-7, atol=1e-7,
                events=[_mars_guard_ev], method="RK45", save_dense=False,
            )
            rm, _ = ephem.mars_heliocentric_state(seg.final_jd)
            return (seg.final_r - (rm + r_offset_km)) / 1e4  # scale to 10,000 km units
        except RuntimeError:
            return np.full(3, 1e4)

    sol_hit = least_squares(res_hit, dv0, xtol=1e-9, ftol=1e-9, max_nfev=25)
    dv_seed = sol_hit.x

    # Stage 3: Exact Mars periareion targeting (hp, inc, arrival epoch)
    def eval_mars_arrival(dv: np.ndarray, rtol: float = 1e-8, method: str = "RK45") -> tuple[float, float, float, float]:
        t_wait_s = max(0.0, tof_nom - 3.0 * SECONDS_PER_DAY)
        if t_wait_s > 0.0:
            seg1 = prop_sun.propagate(
                jd_dsm, r_dsm_h, v_dsm_h_before + dv, t_wait_s,
                mass_kg=mass_kg, phase="shoot_arr_wait", rtol=rtol, atol=rtol,
                events=[_mars_guard_ev], method=method, save_dense=False,
            )
            if seg1.t_events and len(seg1.t_events[0]) > 0:
                seg = seg1
            else:
                jd_start2 = seg1.final_jd
                dt_rem_s = max(1.0, (tof_nom + 2.0 * SECONDS_PER_DAY) - (jd_start2 - jd_dsm) * SECONDS_PER_DAY)

                def periareion_ev(t_s: float, y: np.ndarray) -> float:
                    jd_c = jd_start2 + t_s / SECONDS_PER_DAY
                    rm, vm = ephem.mars_heliocentric_state(jd_c)
                    return float(np.dot(y[:3] - rm, y[3:6] - vm))

                periareion_ev.terminal = True
                periareion_ev.direction = 1.0

                seg = prop_sun.propagate(
                    jd_start2, seg1.final_r, seg1.final_v, dt_rem_s,
                    mass_kg=mass_kg, phase="shoot_arr", rtol=rtol, atol=rtol,
                    events=[periareion_ev, _make_mars_guard(jd_start2)], method=method, save_dense=False,
                )
        else:
            def periareion_ev(t_s: float, y: np.ndarray) -> float:
                jd_c = jd_dsm + t_s / SECONDS_PER_DAY
                rm, vm = ephem.mars_heliocentric_state(jd_c)
                return float(np.dot(y[:3] - rm, y[3:6] - vm))

            periareion_ev.terminal = True
            periareion_ev.direction = 1.0

            seg = prop_sun.propagate(
                jd_dsm, r_dsm_h, v_dsm_h_before + dv, tof_nom + 2.0 * SECONDS_PER_DAY,
                mass_kg=mass_kg, phase="shoot_arr", rtol=rtol, atol=rtol,
                events=[periareion_ev, _mars_guard_ev], method=method, save_dense=False,
            )
        jd_p = seg.final_jd
        rm, vm = ephem.mars_heliocentric_state(jd_p)
        r_mci = seg.final_r - rm
        v_mci = seg.final_v - vm
        hp_km = float(np.linalg.norm(r_mci)) - R_MARS
        coe = rv_to_coe(r_mci, v_mci, GM_MARS)
        inc_deg = coe["inc_deg"]
        dt_hr = (jd_p - jd_moi_nom) * 24.0
        return hp_km, inc_deg, dt_hr, jd_p

    def res_arr(dv: np.ndarray) -> np.ndarray:
        try:
            hp, inc, dt_hr, _ = eval_mars_arrival(dv, rtol=1e-8, method="RK45")
            return np.array([
                (hp - target_hp_km) / 50.0,
                (inc - target_inc_deg) / 2.0,
                dt_hr / 0.5,
            ], dtype=float)
        except RuntimeError:
            return np.full(3, 1e4)

    sol_arr = least_squares(res_arr, dv_seed, xtol=1e-10, ftol=1e-10, diff_step=1e-6, max_nfev=75)
    hp_f, inc_f, dt_f, jd_p_f = eval_mars_arrival(sol_arr.x, rtol=1e-11, method="DOP853")
    return sol_arr.x, jd_p_f
