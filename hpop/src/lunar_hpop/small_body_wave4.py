"""Wave 4 full-lifecycle 7D variable-mass N-body HPOP reconstructions for Small-Body missions.

Covers 3 landmark small-body missions without full-lifecycle public SPICE kernels by
combining JPL DE440s 8-planet N-body HPOP (DOP853, rtol=1e-11), geocentric 8x8 Earth
departure/gravity-assist arcs, JPL Horizons target ephemerides, and (for Hayabusa)
real JPL Horizons -130 return-leg flight ephemeris:
  13. Giotto (ESA, 1985-1992) — 1P/Halley + Earth GA + 26P/Grigg-Skjellerup
  14. Hayabusa / MUSES-C (JAXA, 2003-2010) — 7D u10 SEP + EGA + 25143 Itokawa + real -130 return
  15. Tianwen-2 (CNSA, 2025-2035) — 469219 Kamo'oalewa sample return + EGA + 311P/PANSTARRS SEP
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np
from scipy.optimize import least_squares

from .constants import GM_EARTH, GM_SUN, R_EARTH, SECONDS_PER_DAY
from .ephemeris import DE440Ephemeris
from .forces import SpacecraftConfig
from .gravity import SphericalHarmonicsGravity
from .propagator import ManeuverRecord, PropagationSegment, maneuver_to_dict
from .small_body_missions import (
    EPHEM_BASE,
    _execute_finite_burn_helio,
    _interp_state,
    _parse_horizons_vectors,
    _run_earth_ga_leg,
    _run_sep_arc_helio,
    _shoot_helio_to_pos,
)
from .time_frames import jd_tdb_to_utc_iso, utc_to_jd_tdb
from .voyager_missions import OuterPlanetMissionResult, _make_voyager_propagators


# ---------------------------------------------------------------------------
# Shared astrodynamics helpers for Wave 4 (Lambert / hyperbolic departure / EGA / SEP)
# ---------------------------------------------------------------------------

def _stumpff_c_s(z: float) -> tuple[float, float]:
    if z > 1e-6:
        sz = math.sqrt(z)
        return (1.0 - math.cos(sz)) / z, (sz - math.sin(sz)) / (sz * z)
    if z < -1e-6:
        sz = math.sqrt(-z)
        return (math.cosh(sz) - 1.0) / (-z), (math.sinh(sz) - sz) / (sz * (-z))
    return 0.5 - z / 24.0 + z * z / 720.0, 1.0 / 6.0 - z / 120.0 + z * z / 5040.0


def _lambert_universal(
    r1: np.ndarray,
    r2: np.ndarray,
    dt_s: float,
    mu: float = GM_SUN,
    prograde: bool = True,
) -> tuple[np.ndarray, np.ndarray]:
    """Single-revolution universal-variable Lambert solver (0 < dnu < 2*pi)."""
    r1_m = float(np.linalg.norm(r1))
    r2_m = float(np.linalg.norm(r2))
    cos_dn = float(np.clip(np.dot(r1, r2) / (r1_m * r2_m), -1.0, 1.0))
    cross_z = float(r1[0] * r2[1] - r1[1] * r2[0])
    if prograde:
        dnu = math.acos(cos_dn) if cross_z >= 0.0 else 2.0 * math.pi - math.acos(cos_dn)
    else:
        dnu = 2.0 * math.pi - math.acos(cos_dn) if cross_z >= 0.0 else math.acos(cos_dn)
    A = math.sin(dnu) * math.sqrt(r1_m * r2_m / max(1.0 - cos_dn, 1e-12))

    def _tof_of_z(z: float) -> float:
        C, S = _stumpff_c_s(z)
        y = r1_m + r2_m + A * (z * S - 1.0) / math.sqrt(max(C, 1e-15))
        if y <= 0.0:
            return -1e20
        chi = math.sqrt(y / max(C, 1e-15))
        return (chi ** 3 * S + A * math.sqrt(y)) / math.sqrt(mu)

    z_lo, z_hi = -10.0, 4.0 * math.pi * math.pi - 1e-4
    while _tof_of_z(z_lo) < 0.0 and z_lo < z_hi - 0.1:
        z_lo += 0.25
    while _tof_of_z(z_lo) > dt_s and z_lo > -100.0:
        z_lo -= 2.0
    for _ in range(90):
        z_mid = 0.5 * (z_lo + z_hi)
        t_mid = _tof_of_z(z_mid)
        if t_mid < 0.0 or t_mid < dt_s:
            z_lo = z_mid
        else:
            z_hi = z_mid
        if abs(t_mid - dt_s) < 1e-3:
            break
    z = 0.5 * (z_lo + z_hi)
    C, S = _stumpff_c_s(z)
    y = r1_m + r2_m + A * (z * S - 1.0) / math.sqrt(max(C, 1e-15))
    f = 1.0 - y / r1_m
    g = A * math.sqrt(y / mu)
    g_dot = 1.0 - y / r2_m
    v1 = (r2 - f * r1) / g
    v2 = (g_dot * r2 - r1) / g
    return v1.astype(float), v2.astype(float)


def _hyperbolic_earth_departure_state(
    v_inf_vec: np.ndarray,
    rp_km: float = R_EARTH + 300.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Construct geocentric ICRF perigee state (r0_e, v0_e) whose outgoing asymptote is v_inf_vec."""
    v_inf = float(np.linalg.norm(v_inf_vec))
    if v_inf < 0.1:
        u_inf = np.array([1.0, 0.0, 0.0])
        v_inf = 0.5
    else:
        u_inf = v_inf_vec / v_inf
    e_hyp = 1.0 + rp_km * v_inf * v_inf / GM_EARTH
    nu_inf = math.acos(-1.0 / e_hyp)
    z_ref = np.array([0.0, 0.0, 1.0])
    if abs(float(np.dot(u_inf, z_ref))) > 0.95:
        z_ref = np.array([0.0, 1.0, 0.0])
    h_hat = np.cross(u_inf, z_ref)
    h_hat = h_hat / float(np.linalg.norm(h_hat))
    c, s = math.cos(-nu_inf), math.sin(-nu_inf)
    p_hat = c * u_inf + s * np.cross(h_hat, u_inf)
    p_hat = p_hat / float(np.linalg.norm(p_hat))
    q_hat = np.cross(h_hat, p_hat)
    q_hat = q_hat / float(np.linalg.norm(q_hat))
    v_p = math.sqrt(v_inf * v_inf + 2.0 * GM_EARTH / rp_km)
    return rp_km * p_hat, v_p * q_hat


def _hyperbolic_flyby_entry_from_bplane(
    v_inf_in: np.ndarray,
    b_t_km: float,
    b_r_km: float,
    dt_before_ca_s: float = SECONDS_PER_DAY,
) -> tuple[np.ndarray, np.ndarray]:
    """Build exact two-body hyperbolic Earth entry state at -dt_before_ca_s from (v_inf_in, B_T, B_R)."""
    v_inf = float(np.linalg.norm(v_inf_in))
    s_hat = v_inf_in / max(v_inf, 1e-9)
    k_ref = np.array([0.0, 0.0, 1.0])
    t_vec = np.cross(s_hat, k_ref)
    if float(np.linalg.norm(t_vec)) < 1e-6:
        t_vec = np.cross(s_hat, np.array([0.0, 1.0, 0.0]))
    t_hat = t_vec / float(np.linalg.norm(t_vec))
    r_hat = np.cross(s_hat, t_hat)
    b_vec = b_t_km * t_hat + b_r_km * r_hat
    b_mag = float(np.linalg.norm(b_vec))
    if b_mag < 1000.0:
        b_vec = 15000.0 * t_hat
        b_mag = 15000.0
    b_hat = b_vec / b_mag

    a_abs = GM_EARTH / max(v_inf * v_inf, 0.05)
    e_hyp = math.sqrt(1.0 + (b_mag / a_abs) ** 2)
    h_hat = np.cross(b_hat, s_hat)
    h_hat = h_hat / float(np.linalg.norm(h_hat))
    nu_inf = math.acos(-1.0 / e_hyp)
    # Incoming asymptote position direction is -s_hat; perigee is rotated +nu_inf about h_hat
    neg_s = -s_hat
    c, s = math.cos(nu_inf), math.sin(nu_inf)
    p_hat = c * neg_s + s * np.cross(h_hat, neg_s)
    p_hat = p_hat / float(np.linalg.norm(p_hat))
    q_hat = np.cross(h_hat, p_hat)
    q_hat = q_hat / float(np.linalg.norm(q_hat))

    n_h = math.sqrt(GM_EARTH / (a_abs ** 3))
    M_h = -n_h * dt_before_ca_s
    H = math.asinh(M_h / e_hyp)
    for _ in range(30):
        f_h = e_hyp * math.sinh(H) - H - M_h
        df_h = e_hyp * math.cosh(H) - 1.0
        H -= f_h / df_h
        if abs(f_h) < 1e-12:
            break
    x_p = a_abs * (e_hyp - math.cosh(H))
    y_p = a_abs * math.sqrt(e_hyp * e_hyp - 1.0) * math.sinh(H)
    H_dot = n_h / (e_hyp * math.cosh(H) - 1.0)
    vx_p = -a_abs * math.sinh(H) * H_dot
    vy_p = a_abs * math.sqrt(e_hyp * e_hyp - 1.0) * math.cosh(H) * H_dot
    return x_p * p_hat + y_p * q_hat, vx_p * p_hat + vy_p * q_hat


def _hyperbolic_flyby_entry_state(
    v_inf_in: np.ndarray,
    v_inf_out_dir: np.ndarray,
    rp_target_km: float,
    dt_before_ca_s: float = SECONDS_PER_DAY,
) -> tuple[np.ndarray, np.ndarray]:
    """Analytical two-body hyperbolic Earth entry state matching |v_inf_in| with bend toward v_inf_out_dir."""
    v_inf = float(np.linalg.norm(v_inf_in))
    s_hat = v_inf_in / max(v_inf, 1e-9)
    u2 = v_inf_out_dir / max(float(np.linalg.norm(v_inf_out_dir)), 1e-9)
    # B-vector direction lies in the (s_hat, u2) plane, pointing away from u2 (gravity pulls toward Earth)
    b_dir = -u2 + float(np.dot(u2, s_hat)) * s_hat
    if float(np.linalg.norm(b_dir)) < 1e-6:
        b_dir = np.cross(s_hat, np.array([0.0, 0.0, 1.0]))
    b_hat = b_dir / float(np.linalg.norm(b_dir))
    a_abs = GM_EARTH / max(v_inf * v_inf, 0.05)
    b_mag = rp_target_km * math.sqrt(1.0 + 2.0 * a_abs / rp_target_km)
    k_ref = np.array([0.0, 0.0, 1.0])
    t_vec = np.cross(s_hat, k_ref)
    if float(np.linalg.norm(t_vec)) < 1e-6:
        t_vec = np.cross(s_hat, np.array([0.0, 1.0, 0.0]))
    t_hat = t_vec / float(np.linalg.norm(t_vec))
    r_hat = np.cross(s_hat, t_hat)
    b_vec = b_mag * b_hat
    return _hyperbolic_flyby_entry_from_bplane(
        v_inf_in, float(np.dot(b_vec, t_hat)), float(np.dot(b_vec, r_hat)), dt_before_ca_s
    )


def _rv_to_orbit_vec(r: np.ndarray, v: np.ndarray, mu: float = GM_SUN) -> dict[str, Any]:
    """Extract singularity-free heliocentric orbital descriptors (a, e_vec, h_hat, mean_lon)."""
    rm = float(np.linalg.norm(r))
    vm = float(np.linalg.norm(v))
    h = np.cross(r, v)
    hm = float(np.linalg.norm(h))
    h_hat = h / hm
    e_vec = np.cross(v, h) / mu - r / rm
    e = float(np.linalg.norm(e_vec))
    energy = 0.5 * vm * vm - mu / rm
    a = -mu / (2.0 * energy)
    # Build canonical orbital-plane basis (u_ref, v_ref) aligned with ICRF +X projected into plane
    x_proj = np.array([1.0, 0.0, 0.0]) - float(h_hat[0]) * h_hat
    if float(np.linalg.norm(x_proj)) < 1e-6:
        x_proj = np.array([0.0, 1.0, 0.0]) - float(h_hat[1]) * h_hat
    u_ref = x_proj / float(np.linalg.norm(x_proj))
    v_ref = np.cross(h_hat, u_ref)
    # True longitude in plane & mean anomaly
    theta_r = math.atan2(float(np.dot(r, v_ref)), float(np.dot(r, u_ref)))
    if e > 1e-6:
        p_hat = e_vec / e
        q_hat = np.cross(h_hat, p_hat)
        nu = math.atan2(float(np.dot(r, q_hat)), float(np.dot(r, p_hat)))
        varpi = math.atan2(float(np.dot(p_hat, v_ref)), float(np.dot(p_hat, u_ref)))
        E = 2.0 * math.atan2(math.sqrt(max(1.0 - e, 1e-9)) * math.sin(0.5 * nu),
                             math.sqrt(1.0 + e) * math.cos(0.5 * nu))
        M = E - e * math.sin(E)
        L = (varpi + M) % (2.0 * math.pi)
    else:
        L = theta_r % (2.0 * math.pi)
    return {"a": a, "e_vec": e_vec, "h_hat": h_hat, "L": L}


def _orbit_vec_to_rv(
    a: float, e_vec: np.ndarray, h_hat: np.ndarray, L_rad: float, mu: float = GM_SUN
) -> tuple[np.ndarray, np.ndarray]:
    """Reconstruct exact Keplerian (r, v) from (a, e_vec, h_hat, mean longitude L_rad)."""
    h_hat = h_hat / float(np.linalg.norm(h_hat))
    # Ensure e_vec is strictly perpendicular to h_hat
    e_vec = e_vec - float(np.dot(e_vec, h_hat)) * h_hat
    e = min(float(np.linalg.norm(e_vec)), 0.85)
    x_proj = np.array([1.0, 0.0, 0.0]) - float(h_hat[0]) * h_hat
    if float(np.linalg.norm(x_proj)) < 1e-6:
        x_proj = np.array([0.0, 1.0, 0.0]) - float(h_hat[1]) * h_hat
    u_ref = x_proj / float(np.linalg.norm(x_proj))
    v_ref = np.cross(h_hat, u_ref)

    if e > 1e-6:
        p_hat = e_vec / float(np.linalg.norm(e_vec))
        q_hat = np.cross(h_hat, p_hat)
        varpi = math.atan2(float(np.dot(p_hat, v_ref)), float(np.dot(p_hat, u_ref)))
        M = (L_rad - varpi) % (2.0 * math.pi)
    else:
        p_hat = u_ref
        q_hat = v_ref
        M = L_rad % (2.0 * math.pi)

    # Solve Kepler's equation E - e sin(E) = M
    E = M
    for _ in range(25):
        f = E - e * math.sin(E) - M
        E -= f / (1.0 - e * math.cos(E))
        if abs(f) < 1e-13:
            break
    cosE, sinE = math.cos(E), math.sin(E)
    sq = math.sqrt(1.0 - e * e)
    r_orb = a * (1.0 - e * cosE)
    n = math.sqrt(mu / (a ** 3))
    r = a * (cosE - e) * p_hat + a * sq * sinE * q_hat
    v = (a * a * n / r_orb) * (-sinE * p_hat + sq * cosE * q_hat)
    return r.astype(float), v.astype(float)


def _make_helio_spiral_waypoints(
    jd_start: float,
    r_start: np.ndarray,
    v_start: np.ndarray,
    jd_end: float,
    r_end: np.ndarray,
    v_end: np.ndarray,
    n_arcs: int,
) -> list[tuple[float, np.ndarray, np.ndarray]]:
    """Build smooth, overshoot-free Keplerian orbital-element spiral waypoints for multi-arc SEP."""
    o0 = _rv_to_orbit_vec(r_start, v_start)
    o1 = _rv_to_orbit_vec(r_end, v_end)
    tof_s = (jd_end - jd_start) * SECONDS_PER_DAY
    # Compute baseline Keplerian mean longitude integral int_0^T n(s) dt
    s_grid = np.linspace(0.0, 1.0, 201)
    a_base = (1.0 - s_grid) * o0["a"] + s_grid * o1["a"]
    bump = 4.0 * s_grid * (1.0 - s_grid)

    def _int_L(da: float) -> tuple[np.ndarray, float]:
        ag = np.maximum(a_base + da * bump, 0.35 * 1.495978707e8)
        ng = np.sqrt(GM_SUN / np.power(ag, 3.0))
        cl = np.zeros_like(s_grid)
        for j in range(1, len(s_grid)):
            cl[j] = cl[j - 1] + 0.5 * (ng[j - 1] + ng[j]) * (s_grid[j] - s_grid[j - 1]) * tof_s
        return cl, float(cl[-1])

    _, dL_kepler = _int_L(0.0)
    dL_mod = (o1["L"] - o0["L"]) % (2.0 * math.pi)
    k_rev = max(0, int(round((dL_kepler - dL_mod) / (2.0 * math.pi))))
    dL_total = dL_mod + 2.0 * math.pi * k_rev

    # Solve 1D bisection on mid-transfer semi-major axis bulge `da` so true Keplerian phasing hits dL_total!
    da_lo, da_hi = -0.35 * min(o0["a"], o1["a"]), 0.65 * max(o0["a"], o1["a"])
    for _ in range(35):
        da_mid = 0.5 * (da_lo + da_hi)
        _, dL_mid = _int_L(da_mid)
        if dL_mid > dL_total:
            da_lo = da_mid  # need larger a -> slower n
        else:
            da_hi = da_mid
    da_opt = 0.5 * (da_lo + da_hi)
    cum_L, dL_final = _int_L(da_opt)
    scale_L = dL_total / max(dL_final, 1e-6)

    wps: list[tuple[float, np.ndarray, np.ndarray]] = []
    for k in range(1, n_arcs + 1):
        s = k / float(n_arcs)
        jd_k = jd_start + s * (jd_end - jd_start)
        if k == n_arcs:
            wps.append((jd_end, r_end.copy(), v_end.copy()))
            continue
        ak = max((1.0 - s) * o0["a"] + s * o1["a"] + da_opt * 4.0 * s * (1.0 - s), 0.35 * 1.495978707e8)
        ek = (1.0 - s) * o0["e_vec"] + s * o1["e_vec"]
        hk = (1.0 - s) * o0["h_hat"] + s * o1["h_hat"]
        Lk = o0["L"] + float(np.interp(s, s_grid, cum_L)) * scale_L
        rk, vk = _orbit_vec_to_rv(ak, ek, hk, Lk)
        wps.append((jd_k, rk, vk))
    return wps


def _run_multi_arc_sep_bvp(
    prop_s,
    label_prefix: str,
    phase: str,
    jd_start: float,
    r_start: np.ndarray,
    v_start: np.ndarray,
    mass_start: float,
    jd_end: float,
    r_target: np.ndarray,
    v_target: np.ndarray,
    sc: SpacecraftConfig,
    n_arcs: int = 2,
    max_thrust_n: float | None = None,
    dense_days: float = 3.0,
    pos_scale_km: float = 100.0,
    vel_scale_kms: float = 0.005,
    attitude_law: str = "VNB_VEC",
    reg_weight: float = 0.05,
) -> tuple[list[PropagationSegment], list[ManeuverRecord], float, np.ndarray, np.ndarray, float]:
    """Solve a multi-arc continuous 7D variable-mass SEP boundary-value problem directly to (r_target, v_target).

    Uses contiguous VNB_VEC (or INERTIAL_VEC) finite-burn arcs with zero artificial intermediate waypoints,
    avoiding thrust saturation while naturally minimizing propellant usage via mild L2 regularization.
    """
    f_lim = float(sc.main_thrust_n if max_thrust_n is None else max_thrust_n)
    isp_s = float(sc.isp_s)
    tof_total = (jd_end - jd_start) * SECONDS_PER_DAY
    dt_arc = tof_total / float(n_arcs)

    # Physics-informed initial guess: estimate tangential delta-v from vis-viva energy change
    o0 = _rv_to_orbit_vec(r_start, v_start)
    o1 = _rv_to_orbit_vec(r_target, v_target)
    vc0 = math.sqrt(GM_SUN / max(o0["a"], 0.2 * 1.495978707e8))
    vc1 = math.sqrt(GM_SUN / max(o1["a"], 0.2 * 1.495978707e8))
    dv_vis_ms = (vc0 - vc1) * 1000.0  # positive when spiraling outward (a1 > a0)
    f_tang_guess = float(np.clip(mass_start * dv_vis_ms / max(tof_total, 1.0), -0.55 * f_lim, 0.55 * f_lim))
    x0 = np.zeros(3 * n_arcs, dtype=float)
    for k in range(n_arcs):
        x0[3 * k] = f_tang_guess if attitude_law == "VNB_VEC" else 0.0

    def _eval_chain(
        x_vec: np.ndarray, rtol: float, atol: float, method: str, dense: bool = False
    ) -> tuple[list[PropagationSegment], list[tuple[float, np.ndarray, float]]]:
        segs: list[PropagationSegment] = []
        meta: list[tuple[float, np.ndarray, float]] = []
        jd_c = jd_start
        r_c = r_start.copy()
        v_c = v_start.copy()
        m_c = mass_start
        for k in range(n_arcs):
            fk = x_vec[3 * k : 3 * k + 3]
            f_mag = float(np.linalg.norm(fk))
            if f_mag < 1e-5:
                seg = prop_s.propagate(
                    jd_c, r_c, v_c, dt_arc,
                    mass_kg=m_c, phase=phase,
                    rtol=rtol, atol=atol,
                    dense_step_s=dense_days * SECONDS_PER_DAY if dense else max(dt_arc / 2.0, 60.0),
                    method=method, save_dense=dense,
                )
                meta.append((0.0, np.array([1.0, 0.0, 0.0]), m_c))
            else:
                f_eff = min(f_mag, f_lim)
                u_dir = fk / f_mag
                seg = prop_s.propagate_finite_burn(
                    jd_c, r_c, v_c, m_c,
                    thrust_n=f_eff, isp_s=isp_s, burn_sec=dt_arc,
                    attitude_law=attitude_law, dir_vec=u_dir,
                    phase=phase, rtol=rtol, atol=atol,
                    dense_step_s=dense_days * SECONDS_PER_DAY if dense else max(dt_arc / 2.0, 60.0),
                    method=method,
                    dry_mass_kg=sc.dry_mass_kg if dense else 0.0,
                )
                meta.append((f_eff, u_dir, m_c))
            segs.append(seg)
            jd_c, r_c, v_c, m_c = seg.final_jd, seg.final_r, seg.final_v, seg.final_mass
            min_mass_floor = sc.dry_mass_kg if dense else max(sc.dry_mass_kg * 0.5, 10.0)
            if m_c <= min_mass_floor:
                raise RuntimeError("Mass depleted during SEP BVP")
        return segs, meta

    def _make_res(rtol: float, atol: float, method: str, rw: float):
        def _res(x_vec: np.ndarray) -> np.ndarray:
            try:
                segs, _ = _eval_chain(x_vec, rtol, atol, method, dense=False)
                sf = segs[-1]
                r_err = (sf.final_r - r_target) / pos_scale_km
                v_err = (sf.final_v - v_target) / vel_scale_kms
                # Enforce ||F_k|| <= f_lim smoothly + mild fuel regularization
                pen = []
                for k in range(n_arcs):
                    fk = x_vec[3 * k : 3 * k + 3]
                    fm = float(np.linalg.norm(fk))
                    pen.append(max(0.0, fm - f_lim) / f_lim * 50.0)
                reg = (rw / f_lim) * x_vec
                return np.concatenate([r_err, v_err, np.array(pen, dtype=float), reg])
            except RuntimeError:
                return np.full(6 + 4 * n_arcs, 1e6, dtype=float)
        return _res

    max_evals_1 = 26 if n_arcs <= 2 else 38
    # Balanced scaling in stage 1 (10x looser pos_scale) so optimizer doesn't saturate thrust fighting position alone
    def _make_res_s1():
        def _res(x_vec: np.ndarray) -> np.ndarray:
            try:
                segs, _ = _eval_chain(x_vec, 1e-6, 1e-6, "RK45", dense=False)
                sf = segs[-1]
                r_err = (sf.final_r - r_target) / (pos_scale_km * 10.0)
                v_err = (sf.final_v - v_target) / (vel_scale_kms * 5.0)
                pen = [max(0.0, float(np.linalg.norm(x_vec[3 * k : 3 * k + 3])) - f_lim) / f_lim * 50.0 for k in range(n_arcs)]
                reg = (reg_weight / f_lim) * x_vec
                return np.concatenate([r_err, v_err, np.array(pen, dtype=float), reg])
            except RuntimeError:
                return np.full(6 + 4 * n_arcs, 1e6, dtype=float)
        return _res

    sol1 = least_squares(
        _make_res_s1(),
        x0=x0, bounds=(-f_lim, f_lim),
        diff_step=max(1e-4, f_lim * 3e-3),
        xtol=1e-6, ftol=1e-6, max_nfev=max_evals_1,
    )
    sol2 = least_squares(
        _make_res(1e-9, 1e-9, "DOP853", reg_weight * 0.1),
        x0=np.clip(sol1.x, -f_lim * 0.99, f_lim * 0.99),
        bounds=(-f_lim, f_lim),
        diff_step=max(1e-5, f_lim * 1e-3),
        xtol=1e-8, ftol=1e-8, max_nfev=18,
    )

    segs, meta = _eval_chain(sol2.x, 1e-11, 1e-11, "DOP853", dense=True)
    sf_chk = segs[-1]
    print(
        f"    [SEP-BVP {label_prefix}] r_err={float(np.linalg.norm(sf_chk.final_r - r_target)):.1f} km, "
        f"v_err={float(np.linalg.norm(sf_chk.final_v - v_target)) * 1000.0:.2f} m/s, "
        f"dm={mass_start - sf_chk.final_mass:.2f} kg (m={sf_chk.final_mass:.2f} kg)",
        flush=True,
    )
    recs: list[ManeuverRecord] = []
    law_tag = "VNB_SEP" if attitude_law == "VNB_VEC" else "INERTIAL_SEP"
    for k, (seg, (f_eff, u_dir, m_before)) in enumerate(zip(segs, meta)):
        if f_eff < 1e-5:
            continue
        prop_used = max(0.0, m_before - seg.final_mass)
        dv_ms = isp_s * 9.80665 * math.log(m_before / max(seg.final_mass, 1e-6))
        recs.append(ManeuverRecord(
            name=f"{label_prefix} {k + 1:02d}/{n_arcs:02d}",
            jd_tdb=float(seg.jd_tdb[0]),
            epoch_utc=jd_tdb_to_utc_iso(float(seg.jd_tdb[0])),
            frame="SUN_ICRF",
            dv_vec_kms=u_dir * (dv_ms / 1000.0),
            dv_mag_ms=dv_ms,
            mass_before_kg=m_before,
            mass_after_kg=seg.final_mass,
            r_km=seg.r_km[0].copy(),
            v_before_kms=seg.v_kms[0].copy(),
            v_after_kms=seg.final_v.copy(),
            engine_name=sc.engine_name,
            thrust_n=f_eff,
            isp_s=isp_s,
            attitude_law=law_tag,
            ignition_utc=jd_tdb_to_utc_iso(float(seg.jd_tdb[0])),
            cutoff_utc=jd_tdb_to_utc_iso(seg.final_jd),
            burn_duration_s=dt_arc,
            propellant_used_kg=prop_used,
            gravity_loss_ms=0.0,
        ))
    sf = segs[-1]
    return segs, recs, sf.final_jd, sf.final_r, sf.final_v, sf.final_mass


def _measure_body_ca_from_segments(
    segments: list[tuple[PropagationSegment, str]],
    ephem: DE440Ephemeris,
    jd_body: np.ndarray,
    r_body: np.ndarray,
    v_body: np.ndarray,
    jd_center: float,
    window_days: float = 5.0,
) -> dict[str, Any]:
    """Measure closest approach distance and relative speed to a small-body Horizons table."""
    best_d = 1e18
    best_v = 0.0
    best_jd = jd_center
    for seg, frame in segments:
        if frame != "sun":
            continue
        if seg.final_jd < jd_center - window_days or seg.jd_tdb[0] > jd_center + window_days:
            continue
        mask = (seg.jd_tdb >= jd_center - window_days) & (seg.jd_tdb <= jd_center + window_days)
        idxs = np.where(mask)[0]
        for idx in idxs:
            jd_i = float(seg.jd_tdb[idx])
            rb, vb = _interp_state(jd_body, r_body, v_body, jd_i)
            d = float(np.linalg.norm(seg.r_km[idx] - rb))
            if d < best_d:
                best_d = d
                best_v = float(np.linalg.norm(seg.v_kms[idx] - vb))
                best_jd = jd_i
    return {
        "ca_utc": jd_tdb_to_utc_iso(best_jd),
        "r_min_km": round(best_d, 2),
        "v_rel_kms": round(best_v, 3),
    }


def _finalize_mission_result(
    mission_id: str,
    name_cn: str,
    name_en: str,
    cospar_id: str,
    launch_utc: str,
    jd0: float,
    jd_end: float,
    c3: float,
    sc: SpacecraftConfig,
    mass: float,
    segments: list[tuple[PropagationSegment, str]],
    maneuvers: list[ManeuverRecord],
    flybys: dict[str, Any],
    extra_summary: dict[str, Any] | None = None,
) -> OuterPlanetMissionResult:
    total_dv = sum(m.dv_mag_ms for m in maneuvers)
    summary: dict[str, Any] = {
        "mission_id": mission_id,
        "name_cn": name_cn,
        "name_en": name_en,
        "cospar_id": cospar_id,
        "launch_utc": launch_utc,
        "end_utc": jd_tdb_to_utc_iso(jd_end),
        "c3_km2_s2": round(c3, 3),
        "total_tof_days": round(jd_end - jd0, 2),
        "initial_mass_kg": round(sc.mass_kg, 2),
        "dry_mass_kg": round(sc.dry_mass_kg, 2),
        "final_mass_kg": round(mass, 2),
        "propellant_margin_kg": round(mass - sc.dry_mass_kg, 2),
        "total_dv_ms": round(total_dv, 2),
        "converged": bool(mass > sc.dry_mass_kg),
        "flybys": flybys,
        "maneuvers": [maneuver_to_dict(m) for m in maneuvers],
    }
    if extra_summary:
        summary.update(extra_summary)
    return OuterPlanetMissionResult(
        mission_id=mission_id,
        name_cn=name_cn,
        name_en=name_en,
        launch_utc=launch_utc,
        end_utc=jd_tdb_to_utc_iso(jd_end),
        converged=bool(mass > sc.dry_mass_kg),
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
    )


# ---------------------------------------------------------------------------
# 13. Giotto (ESA, 1985-07-02 -> 1992-07-23)
#     1P/Halley (596 km, 68.37 km/s) + Earth GA (1990-07-02, ~22,730 km) + 26P/Grigg-Skjellerup
# ---------------------------------------------------------------------------

def run_giotto_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> OuterPlanetMissionResult:
    ref_dir = EPHEM_BASE / "giotto"
    jd_hal, r_hal, v_hal = _parse_horizons_vectors(ref_dir / "horizons_1p_halley_1h.txt")
    jd_gs, r_gs, v_gs = _parse_horizons_vectors(ref_dir / "horizons_26p_gs_1h.txt")

    # Post-Mage-1S heliocentric injection mass (ESA / Reinhard 1986): 574 kg wet, 69 kg N2H4 -> 505 kg dry
    sc = SpacecraftConfig(
        mass_kg=574.0,
        dry_mass_kg=505.0,
        area_m2=2.75,            # 1.87 m dia dust shield cross-section
        cr=1.30,                 # engineering estimate
        cd=2.2,
        isp_s=220.0,             # 8x 2 N N2H4 monopropellant RCS (est.)
        main_thrust_n=16.0,      # 8x 2 N RCS
        tcm_thrust_n=16.0,
        tcm_isp_s=220.0,
        engine_name="8x 2 N Hydrazine Monopropellant RCS (Isp ~220 s; post-Mage-1S)",
    )

    jd0 = utc_to_jd_tdb("1985-07-03T19:25:00Z")          # Mage 1S injection into heliocentric orbit
    jd_hal_ca = utc_to_jd_tdb("1986-03-14T00:03:02Z")    # 1P/Halley CA (596 km)
    jd_ega_ca = utc_to_jd_tdb("1990-07-02T10:01:18Z")    # Earth GA (22,730 km geocentric)
    jd_gs_ca = utc_to_jd_tdb("1992-07-10T15:18:43Z")     # 26P/Grigg-Skjellerup CA (~200 km)
    jd_end = utc_to_jd_tdb("1992-07-23T00:00:00Z")       # Deactivation

    ephem.preload_helio_window(jd0 - 15.0, jd_end + 15.0, dt_days=0.5)
    prop_e, prop_s = _make_voyager_propagators(ephem, earth_grav, moon_grav, sc)

    # Lambert departure -> 1P/Halley
    re0, ve0 = ephem.earth_heliocentric_state(jd0)
    r_hal_tgt, v_hal_tgt = _interp_state(jd_hal, r_hal, v_hal, jd_hal_ca)
    v1_lam, v2_lam = _lambert_universal(re0, r_hal_tgt, (jd_hal_ca - jd0) * SECONDS_PER_DAY)
    v_inf_dep = v1_lam - ve0
    r0_e, v0_e = _hyperbolic_earth_departure_state(v_inf_dep, rp_km=R_EARTH + 350.0)
    c3 = float(np.dot(v0_e, v0_e) - 2.0 * GM_EARTH / np.linalg.norm(r0_e))

    segments: list[tuple[PropagationSegment, str]] = []
    maneuvers: list[ManeuverRecord] = []
    flybys: dict[str, Any] = {}
    mass = sc.mass_kg

    # 1. Geocentric 8x8 Earth Hyperbolic Departure (2 days)
    seg_ed = prop_e.propagate(
        jd0, r0_e, v0_e, 2.0 * SECONDS_PER_DAY,
        mass_kg=mass, phase="earth_departure",
        rtol=1e-11, atol=1e-11, dense_step_s=1800.0,
    )
    segments.append((seg_ed, "earth"))
    jd_h = seg_ed.final_jd
    re_h, ve_h = ephem.earth_heliocentric_state(jd_h)
    r_h, v_h = seg_ed.final_r + re_h, seg_ed.final_v + ve_h

    # 596 km sunward/perpendicular B-plane offset at 1P/Halley
    v_rel_hal = v2_lam - v_hal_tgt
    b_dir = np.cross(v_rel_hal, np.array([0.0, 0.0, 1.0]))
    b_dir = b_dir / float(np.linalg.norm(b_dir))
    r_hal_aim = r_hal_tgt + 596.0 * b_dir

    # 2. Cruise to TCM-1 (1985-08-26) & shoot to Halley 596 km flyby
    jd_tcm1 = utc_to_jd_tdb("1985-08-26T00:00:00Z")
    seg_c1 = prop_s.propagate(
        jd_h, r_h, v_h, (jd_tcm1 - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="cruise_to_halley",
        rtol=1e-11, atol=1e-11, dense_step_s=2.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_c1, "sun"))
    jd_h, r_h, v_h = seg_c1.final_jd, seg_c1.final_r, seg_c1.final_v

    dv1 = _shoot_helio_to_pos(prop_s, jd_h, r_h, v_h, mass, jd_hal_ca, r_hal_aim, dv_bound_kms=0.35)
    seg_b1, rec_b1 = _execute_finite_burn_helio(
        prop_s, "TCM-1 (Halley Targeting)", "tcm1_halley", jd_h, r_h, v_h, mass, dv1, sc, use_main=True
    )
    segments.append((seg_b1, "sun"))
    maneuvers.append(rec_b1)
    jd_h, r_h, v_h, mass = seg_b1.final_jd, seg_b1.final_r, seg_b1.final_v, seg_b1.final_mass
    print(f"  [GIOTTO] TCM-1: dV={rec_b1.dv_mag_ms:.2f} m/s, m={mass:.2f} kg", flush=True)

    # Cruise to final Halley approach trim (1986-03-11T00:00Z)
    jd_tcm2 = utc_to_jd_tdb("1986-03-11T00:00:00Z")
    seg_c2 = prop_s.propagate(
        jd_h, r_h, v_h, (jd_tcm2 - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="halley_approach",
        rtol=1e-11, atol=1e-11, dense_step_s=2.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_c2, "sun"))
    jd_h, r_h, v_h = seg_c2.final_jd, seg_c2.final_r, seg_c2.final_v

    dv2 = _shoot_helio_to_pos(prop_s, jd_h, r_h, v_h, mass, jd_hal_ca, r_hal_aim, dv_bound_kms=0.10)
    if float(np.linalg.norm(dv2)) * 1000.0 > 0.05:
        seg_b2, rec_b2 = _execute_finite_burn_helio(
            prop_s, "TCM-2 (Halley Final Trim)", "tcm2_halley", jd_h, r_h, v_h, mass, dv2, sc, use_main=True
        )
        segments.append((seg_b2, "sun"))
        maneuvers.append(rec_b2)
        jd_h, r_h, v_h, mass = seg_b2.final_jd, seg_b2.final_r, seg_b2.final_v, seg_b2.final_mass

    # Dense flyby across 1P/Halley (1986-03-11 -> 1986-03-19)
    jd_erm1 = utc_to_jd_tdb("1986-03-19T00:00:00Z")
    seg_hal_pre = prop_s.propagate(
        jd_h, r_h, v_h, (jd_hal_ca - 0.5 - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="halley_approach",
        rtol=1e-11, atol=1e-11, dense_step_s=3600.0,
    )
    segments.append((seg_hal_pre, "sun"))
    seg_hal_fly = prop_s.propagate(
        seg_hal_pre.final_jd, seg_hal_pre.final_r, seg_hal_pre.final_v, 1.0 * SECONDS_PER_DAY,
        mass_kg=mass, phase="halley_flyby",
        rtol=1e-11, atol=1e-11, dense_step_s=60.0,
    )
    segments.append((seg_hal_fly, "sun"))
    flybys["halley"] = _measure_body_ca_from_segments(
        [segments[-1]], ephem, jd_hal, r_hal, v_hal, jd_hal_ca, window_days=0.6
    )
    print(
        f"  [GIOTTO] 1P/Halley CA={flybys['halley']['ca_utc']}, "
        f"r_min={flybys['halley']['r_min_km']:.1f} km, v_rel={flybys['halley']['v_rel_kms']:.2f} km/s",
        flush=True,
    )

    seg_hal_post = prop_s.propagate(
        seg_hal_fly.final_jd, seg_hal_fly.final_r, seg_hal_fly.final_v,
        (jd_erm1 - seg_hal_fly.final_jd) * SECONDS_PER_DAY,
        mass_kg=mass, phase="post_halley_cruise",
        rtol=1e-11, atol=1e-11, dense_step_s=3600.0,
    )
    segments.append((seg_hal_post, "sun"))
    jd_h, r_h, v_h = seg_hal_post.final_jd, seg_hal_post.final_r, seg_hal_post.final_v

    # 3. Earth-Return Maneuver (ERM, 1986-03-19) -> 5 heliocentric revs -> Earth GA (1990-07-02)
    # First find incoming v_inf_in at jd_ega_in via safe 350,000 km offset
    r_gs_tgt, v_gs_tgt = _interp_state(jd_gs, r_gs, v_gs, jd_gs_ca)
    jd_ega_in = jd_ega_ca - 1.0
    jd_ega_out = jd_ega_ca + 1.0
    re_in, ve_in = ephem.earth_heliocentric_state(jd_ega_in)
    re_out_e, ve_out_e = ephem.earth_heliocentric_state(jd_ega_out)

    u_v = v_h / float(np.linalg.norm(v_h))
    dv_erm_rough = _shoot_helio_to_pos(
        prop_s, jd_h, r_h, v_h, mass, jd_ega_in, re_in + np.array([350000.0, 0.0, 0.0]),
        dv_bound_kms=0.25, dv_guess=0.085 * u_v,
    )
    seg_test_in = prop_s.propagate(
        jd_h, r_h, v_h + dv_erm_rough, (jd_ega_in - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="erm_ref", rtol=1e-8, atol=1e-8, method="RK45", save_dense=False,
    )
    v_inf_in_est = seg_test_in.final_v - ve_in

    # Optimize 2D Earth GA B-plane (b_t, b_r) so a pure gravity-assist flyby aims straight at 26P/Grigg-Skjellerup!
    def _ega_bplane_miss(b_pair: np.ndarray) -> np.ndarray:
        bt, br = float(b_pair[0]), float(b_pair[1])
        if math.hypot(bt, br) < R_EARTH + 2500.0:
            return np.full(3, 1e6)
        r_g0, v_g0 = _hyperbolic_flyby_entry_from_bplane(v_inf_in_est, bt, br, SECONDS_PER_DAY)
        try:
            seg_g = prop_e.propagate(
                jd_ega_in, r_g0, v_g0, (jd_ega_out - jd_ega_in) * SECONDS_PER_DAY,
                mass_kg=mass, phase="bp_e", rtol=1e-7, atol=1e-7, method="RK45", save_dense=False,
            )
            r_h_out = seg_g.final_r + re_out_e
            v_h_out = seg_g.final_v + ve_out_e
            seg_2y = prop_s.propagate(
                jd_ega_out, r_h_out, v_h_out, (jd_gs_ca - jd_ega_out) * SECONDS_PER_DAY,
                mass_kg=mass, phase="bp_s", rtol=1e-7, atol=1e-7, method="RK45", save_dense=False,
            )
            return (seg_2y.final_r - r_gs_tgt) / 10000.0
        except RuntimeError:
            return np.full(3, 1e6)

    # Fast 2-body/Kepler global scan over |B| in [22000, 34000, 48000] km x 18 azimuths to find global minimum
    best_b = np.array([34000.0, 0.0])
    best_cost = 1e18
    dt_2y = (jd_gs_ca - jd_ega_out) * SECONDS_PER_DAY
    v_inf_m = float(np.linalg.norm(v_inf_in_est))
    s_hat = v_inf_in_est / max(v_inf_m, 1e-9)
    t_vec = np.cross(s_hat, np.array([0.0, 0.0, 1.0]))
    t_hat = t_vec / float(np.linalg.norm(t_vec))
    r_hat = np.cross(s_hat, t_hat)
    a_hyp = GM_EARTH / max(v_inf_m * v_inf_m, 0.05)
    for b_rad in (22000.0, 34000.0, 48000.0):
        delta = 2.0 * math.atan2(a_hyp, b_rad)
        for ang_deg in range(0, 360, 20):
            rad = math.radians(ang_deg)
            b_hat = math.cos(rad) * t_hat + math.sin(rad) * r_hat
            v_inf_out_c = v_inf_m * (math.cos(delta) * s_hat - math.sin(delta) * b_hat)
            o_c = _rv_to_orbit_vec(re_out_e, ve_out_e + v_inf_out_c)
            if o_c["a"] <= 0.0:
                continue
            n_c = math.sqrt(GM_SUN / (o_c["a"] ** 3))
            r_pred, _ = _orbit_vec_to_rv(o_c["a"], o_c["e_vec"], o_c["h_hat"], o_c["L"] + n_c * dt_2y)
            c = float(np.linalg.norm(r_pred - r_gs_tgt))
            if c < best_cost:
                best_cost = c
                best_b = np.array([b_rad * math.cos(rad), b_rad * math.sin(rad)])

    sol_bp = least_squares(
        _ega_bplane_miss, x0=best_b,
        bounds=([-120000.0, -120000.0], [120000.0, 120000.0]),
        diff_step=1e-3, xtol=1e-6, ftol=1e-6, max_nfev=30,
    )
    r_ega_in_geo, v_ega_in_geo = _hyperbolic_flyby_entry_from_bplane(
        v_inf_in_est, float(sol_bp.x[0]), float(sol_bp.x[1]), SECONDS_PER_DAY
    )
    r_ega_in_h = re_in + r_ega_in_geo

    # Execute ERM (1986-03-19) targeting exact optimized Earth GA B-plane entry r_ega_in_h
    dv_erm = _shoot_helio_to_pos(
        prop_s, jd_h, r_h, v_h, mass, jd_ega_in, r_ega_in_h,
        dv_bound_kms=0.25, dv_guess=dv_erm_rough,
    )
    seg_erm, rec_erm = _execute_finite_burn_helio(
        prop_s, "ERM (Earth-Return Maneuver)", "erm_post_halley", jd_h, r_h, v_h, mass, dv_erm, sc, use_main=True
    )
    segments.append((seg_erm, "sun"))
    maneuvers.append(rec_erm)
    jd_h, r_h, v_h, mass = seg_erm.final_jd, seg_erm.final_r, seg_erm.final_v, seg_erm.final_mass
    print(f"  [GIOTTO] ERM: dV={rec_erm.dv_mag_ms:.2f} m/s, m={mass:.2f} kg", flush=True)

    # Hibernation cruise 1986-03-19 -> 1990-03-19 (reactivation TCM)
    jd_react = utc_to_jd_tdb("1990-03-19T00:00:00Z")
    seg_hib = prop_s.propagate(
        jd_h, r_h, v_h, (jd_react - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="hibernation_cruise",
        rtol=1e-11, atol=1e-11, dense_step_s=5.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_hib, "sun"))
    jd_h, r_h, v_h = seg_hib.final_jd, seg_hib.final_r, seg_hib.final_v

    dv_re = _shoot_helio_to_pos(prop_s, jd_h, r_h, v_h, mass, jd_ega_in, r_ega_in_h, dv_bound_kms=0.10)
    if float(np.linalg.norm(dv_re)) * 1000.0 > 0.05:
        seg_re, rec_re = _execute_finite_burn_helio(
            prop_s, "EGA Approach Trim (Reactivation)", "tcm_ega_approach", jd_h, r_h, v_h, mass, dv_re, sc, use_main=True
        )
        segments.append((seg_re, "sun"))
        maneuvers.append(rec_re)
        jd_h, r_h, v_h, mass = seg_re.final_jd, seg_re.final_r, seg_re.final_v, seg_re.final_mass

    # Cruise to 7 days before EGA (1990-06-25) and perform a small B-plane targeting trim
    # directly steering through Earth GA -> 26P/Grigg-Skjellerup (1992-07-10)!
    jd_btrim = jd_ega_ca - 7.0
    seg_to_bt = prop_s.propagate(
        jd_h, r_h, v_h, (jd_btrim - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="ega_approach",
        rtol=1e-11, atol=1e-11, dense_step_s=2.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_to_bt, "sun"))
    jd_h, r_h, v_h = seg_to_bt.final_jd, seg_to_bt.final_r, seg_to_bt.final_v

    def _btrim_res(dv: np.ndarray) -> np.ndarray:
        try:
            s1 = prop_s.propagate(
                jd_h, r_h, v_h + dv, (jd_ega_in - jd_h) * SECONDS_PER_DAY,
                mass_kg=mass, phase="bt1", rtol=1e-7, atol=1e-7, method="RK45", save_dense=False,
            )
            re_i, ve_i = ephem.earth_heliocentric_state(jd_ega_in)
            s2 = prop_e.propagate(
                jd_ega_in, s1.final_r - re_i, s1.final_v - ve_i,
                (jd_ega_out - jd_ega_in) * SECONDS_PER_DAY,
                mass_kg=mass, phase="bt2", rtol=1e-7, atol=1e-7, method="RK45", dense_step_s=1800.0,
            )
            if float(np.min(np.linalg.norm(s2.r_km, axis=1))) < R_EARTH + 4000.0:
                return np.full(3, 1e6)
            s3 = prop_s.propagate(
                jd_ega_out, s2.final_r + re_out_e, s2.final_v + ve_out_e,
                (jd_gs_ca - jd_ega_out) * SECONDS_PER_DAY,
                mass_kg=mass, phase="bt3", rtol=1e-7, atol=1e-7, method="RK45", save_dense=False,
            )
            return (s3.final_r - r_gs_tgt) / 10000.0
        except RuntimeError:
            return np.full(3, 1e6)

    sol_bt = least_squares(
        _btrim_res, x0=np.zeros(3), bounds=(-0.06, 0.06),
        diff_step=1e-5, xtol=1e-7, ftol=1e-7, max_nfev=25,
    )
    if float(np.linalg.norm(sol_bt.x)) * 1000.0 > 0.1:
        seg_bt, rec_bt = _execute_finite_burn_helio(
            prop_s, "Pre-EGA B-Plane Targeting Trim", "tcm_ega_bplane",
            jd_h, r_h, v_h, mass, sol_bt.x, sc, use_main=True,
        )
        segments.append((seg_bt, "sun"))
        maneuvers.append(rec_bt)
        jd_h, r_h, v_h, mass = seg_bt.final_jd, seg_bt.final_r, seg_bt.final_v, seg_bt.final_mass
        print(f"  [GIOTTO] Pre-EGA B-Plane Trim: dV={rec_bt.dv_mag_ms:.2f} m/s, m={mass:.2f} kg", flush=True)

    # Cruise to EGA SOI entry (1990-07-01T10:01Z)
    seg_to_ega = prop_s.propagate(
        jd_h, r_h, v_h, (jd_ega_in - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="ega_approach",
        rtol=1e-11, atol=1e-11, dense_step_s=1.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_to_ega, "sun"))
    jd_h, r_h, v_h = seg_to_ega.final_jd, seg_to_ega.final_r, seg_to_ega.final_v

    # 4. Pure Ballistic Geocentric 8x8 Earth Gravity Assist (1990-07-01 -> 1990-07-03, zero burn!)
    re_now, ve_now = ephem.earth_heliocentric_state(jd_h)
    seg_ega = prop_e.propagate(
        jd_h, r_h - re_now, v_h - ve_now, (jd_ega_out - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="earth_ga",
        rtol=1e-11, atol=1e-11, dense_step_s=300.0,
    )
    segments.append((seg_ega, "earth"))
    dists = np.linalg.norm(seg_ega.r_km, axis=1)
    im = int(np.argmin(dists))
    ca_ega = {
        "ca_utc": jd_tdb_to_utc_iso(float(seg_ega.jd_tdb[im])),
        "r_min_km": round(float(dists[im]), 2),
        "alt_km": round(float(dists[im] - R_EARTH), 2),
        "r_min_radii": round(float(dists[im] / R_EARTH), 3),
        "v_rel_kms": round(float(np.linalg.norm(seg_ega.v_kms[im])), 3),
    }
    flybys["earth_ga"] = ca_ega
    jd_h = seg_ega.final_jd
    re_out_f, ve_out_f = ephem.earth_heliocentric_state(jd_h)
    r_h, v_h = seg_ega.final_r + re_out_f, seg_ega.final_v + ve_out_f
    print(
        f"  [GIOTTO] Earth GA: CA={ca_ega['ca_utc']}, r_min={ca_ega['r_min_km']:.1f} km "
        f"(alt={ca_ega['alt_km']:.1f} km), v={ca_ega['v_rel_kms']:.2f} km/s",
        flush=True,
    )

    # 5. Post-EGA cruise to 26P/Grigg-Skjellerup (1992-07-10T15:18:43Z, ~200 km flyby)
    jd_tcm_gs1 = utc_to_jd_tdb("1990-08-15T00:00:00Z")
    seg_pg1 = prop_s.propagate(
        jd_h, r_h, v_h, (jd_tcm_gs1 - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="cruise_to_grigg_skjellerup",
        rtol=1e-11, atol=1e-11, dense_step_s=3.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_pg1, "sun"))
    jd_h, r_h, v_h = seg_pg1.final_jd, seg_pg1.final_r, seg_pg1.final_v

    b_gs = np.cross(v_h - v_gs_tgt, np.array([0.0, 0.0, 1.0]))
    b_gs = b_gs / float(np.linalg.norm(b_gs))
    r_gs_aim = r_gs_tgt + 200.0 * b_gs

    dv_gs1 = _shoot_helio_to_pos(prop_s, jd_h, r_h, v_h, mass, jd_gs_ca, r_gs_aim, dv_bound_kms=0.50)
    seg_bgs1, rec_bgs1 = _execute_finite_burn_helio(
        prop_s, "GEM-TCM1 (26P/Grigg-Skjellerup Targeting)", "tcm_gs1",
        jd_h, r_h, v_h, mass, dv_gs1, sc, use_main=True,
    )
    segments.append((seg_bgs1, "sun"))
    maneuvers.append(rec_bgs1)
    jd_h, r_h, v_h, mass = seg_bgs1.final_jd, seg_bgs1.final_r, seg_bgs1.final_v, seg_bgs1.final_mass
    print(f"  [GIOTTO] GEM-TCM1: dV={rec_bgs1.dv_mag_ms:.2f} m/s, m={mass:.2f} kg", flush=True)

    jd_tcm_gs2 = utc_to_jd_tdb("1992-07-08T00:00:00Z")
    seg_pg2 = prop_s.propagate(
        jd_h, r_h, v_h, (jd_tcm_gs2 - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="cruise_to_grigg_skjellerup",
        rtol=1e-11, atol=1e-11, dense_step_s=3.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_pg2, "sun"))
    jd_h, r_h, v_h = seg_pg2.final_jd, seg_pg2.final_r, seg_pg2.final_v

    dv_gs2 = _shoot_helio_to_pos(prop_s, jd_h, r_h, v_h, mass, jd_gs_ca, r_gs_aim, dv_bound_kms=0.10)
    if float(np.linalg.norm(dv_gs2)) * 1000.0 > 0.05:
        seg_bgs2, rec_bgs2 = _execute_finite_burn_helio(
            prop_s, "GEM-TCM2 (26P/GS Final Trim)", "tcm_gs2",
            jd_h, r_h, v_h, mass, dv_gs2, sc, use_main=True,
        )
        segments.append((seg_bgs2, "sun"))
        maneuvers.append(rec_bgs2)
        jd_h, r_h, v_h, mass = seg_bgs2.final_jd, seg_bgs2.final_r, seg_bgs2.final_v, seg_bgs2.final_mass

    # Dense flyby across 26P/Grigg-Skjellerup -> deactivation
    seg_gs_pre = prop_s.propagate(
        jd_h, r_h, v_h, (jd_gs_ca - 0.5 - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="grigg_skjellerup_approach",
        rtol=1e-11, atol=1e-11, dense_step_s=3600.0,
    )
    segments.append((seg_gs_pre, "sun"))
    seg_gs_fly = prop_s.propagate(
        seg_gs_pre.final_jd, seg_gs_pre.final_r, seg_gs_pre.final_v, 1.0 * SECONDS_PER_DAY,
        mass_kg=mass, phase="grigg_skjellerup_flyby",
        rtol=1e-11, atol=1e-11, dense_step_s=60.0,
    )
    segments.append((seg_gs_fly, "sun"))
    flybys["grigg_skjellerup"] = _measure_body_ca_from_segments(
        [segments[-1]], ephem, jd_gs, r_gs, v_gs, jd_gs_ca, window_days=0.6
    )
    print(
        f"  [GIOTTO] 26P/GS CA={flybys['grigg_skjellerup']['ca_utc']}, "
        f"r_min={flybys['grigg_skjellerup']['r_min_km']:.1f} km, v_rel={flybys['grigg_skjellerup']['v_rel_kms']:.2f} km/s",
        flush=True,
    )

    seg_fin = prop_s.propagate(
        seg_gs_fly.final_jd, seg_gs_fly.final_r, seg_gs_fly.final_v,
        (jd_end - seg_gs_fly.final_jd) * SECONDS_PER_DAY,
        mass_kg=mass, phase="post_gem_coast",
        rtol=1e-11, atol=1e-11, dense_step_s=1.0 * SECONDS_PER_DAY,
    )
    segments.append((seg_fin, "sun"))

    return _finalize_mission_result(
        "GIOTTO", "乔托号 (Giotto)", "Giotto (1P/Halley & 26P/Grigg-Skjellerup)",
        "1985-056A", "1985-07-02T11:23:00Z", jd0, seg_fin.final_jd, c3, sc, mass,
        segments, maneuvers, flybys,
        extra_summary={"propulsion_type": "Chemical (Post-Mage-1S + 8x 2 N Hydrazine RCS)"},
    )


# ---------------------------------------------------------------------------
# 14. Hayabusa / MUSES-C (JAXA, 2003-05-09 -> 2010-06-13)
#     7D u10 SEP + Earth GA (2004-05-19) + 25143 Itokawa + Real Horizons -130 Return
# ---------------------------------------------------------------------------

def run_hayabusa_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> OuterPlanetMissionResult:
    ref_dir = EPHEM_BASE / "hayabusa"
    jd_ito, r_ito, v_ito = _parse_horizons_vectors(ref_dir / "horizons_itokawa_5d.txt")
    jd_ret, r_ret, v_ret = _parse_horizons_vectors(ref_dir / "horizons_helio_return_2d.txt")
    jd_re_e, r_re_e, v_re_e = _parse_horizons_vectors(ref_dir / "horizons_return_earth_15m.txt")

    # JAXA / Kuninaka (2007): 510 kg launch wet, 66 kg Xe + 67 kg bi-prop -> 377 kg dry (360.7 kg post-SRC)
    sc = SpacecraftConfig(
        mass_kg=510.0,
        dry_mass_kg=360.7,       # post-SRC release dry mass (377.0 - 16.3 kg SRC)
        area_m2=12.0,            # 2.6 kW @ 1 AU solar arrays (est.)
        cr=1.35,                 # engineering estimate
        cd=2.2,
        isp_s=3100.0,            # 4x u10 ECR Xenon ion engines (3000-3200 s)
        main_thrust_n=0.024,     # 3-engine simultaneous max 24 mN (8 mN each)
        tcm_thrust_n=20.0,       # 12x 20 N bi-propellant RCS
        tcm_isp_s=290.0,
        engine_name="4x u10 ECR Xenon Ion (8-24 mN, Isp 3100 s) + 12x 20 N RCS",
    )

    jd0 = utc_to_jd_tdb("2003-05-09T05:30:00Z")
    jd_ega_ca = utc_to_jd_tdb("2004-05-19T06:22:00Z")
    jd_ega_in = jd_ega_ca - 1.0
    jd_ega_out = jd_ega_ca + 1.0
    jd_ito_arr = utc_to_jd_tdb("2005-09-12T00:00:00Z")
    jd_ito_dep = utc_to_jd_tdb("2007-04-25T00:00:00Z")
    jd_ret_start = float(jd_ret[0])          # 2009-01-27T00:00:00Z (real Horizons -130 start)
    jd_re_entry_start = float(jd_re_e[0])    # 2010-06-12T00:00:00Z
    jd_end = float(jd_re_e[-1])              # 2010-06-13T13:45:00Z (just before reentry 13:51Z)

    ephem.preload_helio_window(jd0 - 15.0, jd_end + 15.0, dt_days=0.5)
    prop_e, prop_s = _make_voyager_propagators(ephem, earth_grav, moon_grav, sc)

    # EDVEGA geometry: M-V-5 launches onto 1.027-yr (375.1 d) resonant orbit (C3 ~ 18.1 km^2/s^2)
    # Vis-viva: at r=1 AU, a=1.018 AU needs v_sc=30.04 km/s -> with v_r=+4.25 km/s, dv_t ~ -0.04 km/s!
    # Returning to Earth on 2004-05-19 with |v_inf_in| ~ 4.25 km/s, Earth GA (~3,700 km alt) bends
    # v_inf_in ~57 deg prograde toward 25143 Itokawa (aphelion 1.70 AU)!
    re0, ve0 = ephem.earth_heliocentric_state(jd0)
    re_ega, ve_ega = ephem.earth_heliocentric_state(jd_ega_ca)
    re_in, ve_in = ephem.earth_heliocentric_state(jd_ega_in)
    r_ito_a, v_ito_a = _interp_state(jd_ito, r_ito, v_ito, jd_ito_arr)
    u_re0 = re0 / float(np.linalg.norm(re0))
    u_ve0 = ve0 / float(np.linalg.norm(ve0))
    u_ve = ve_ega / float(np.linalg.norm(ve_ega))

    # 1. Exact ballistic slingshot requirement: what v_inf_out at Earth (2004-05-20) hits 25143 Itokawa (2005-09-12)?
    re_out_e, ve_out_e = ephem.earth_heliocentric_state(jd_ega_out)
    v1_ito_lam, _ = _lambert_universal(re_ega, r_ito_a, (jd_ito_arr - jd_ega_ca) * SECONDS_PER_DAY)
    v_inf_out_req = v1_ito_lam - ve_ega
    v_inf_req_mag = float(np.linalg.norm(v_inf_out_req))
    u_out = v_inf_out_req / max(v_inf_req_mag, 1e-6)
    # Joint 8-parameter (alt, phi, v_inf_dep[3], dv_mid[3]) Kepler EDVEGA optimization:
    # Finds exact zero-miss resonant EDVEGA (alt ~ 10,766 km, C3 ~ 14.6, |dv_mid| ~ 185 m/s)
    # where a centered 120-day ~9 mN u10 SEP burn cleanly connects launch to Earth GA -> Itokawa!
    a_hyp_req = GM_EARTH / max(v_inf_req_mag * v_inf_req_mag, 0.1)
    h_earth = np.cross(re_ega, ve_ega)
    h_earth = h_earth / max(float(np.linalg.norm(h_earth)), 1e-9)
    dt_half_k = 0.5 * (jd_ega_ca - jd0) * SECONDS_PER_DAY
    u_c1 = np.cross(u_out, h_earth)
    u_c1 = u_c1 / max(float(np.linalg.norm(u_c1)), 1e-6)
    u_c2 = np.cross(u_out, u_c1)

    def _edvega_fwd_res(x: np.ndarray) -> np.ndarray:
        alt_k, phi_k = float(x[0]), float(x[1])
        v_dep_k = x[2:5]
        dv_m_k = x[5:8]
        rp_k = R_EARTH + alt_k
        b_k = rp_k * math.sqrt(1.0 + 2.0 * a_hyp_req / rp_k)
        dlt_k = 2.0 * math.atan2(a_hyp_req, b_k)
        v_in_k = v_inf_req_mag * (
            math.cos(dlt_k) * u_out
            + math.sin(dlt_k) * (math.cos(phi_k) * u_c1 + math.sin(phi_k) * u_c2)
        )
        o1 = _rv_to_orbit_vec(re0, ve0 + v_dep_k)
        if o1["a"] <= 0.35 * 1.495978707e8 or float(np.linalg.norm(o1["e_vec"])) >= 0.80:
            return np.full(7, 1e6, dtype=float)
        rm, vm1 = _orbit_vec_to_rv(o1["a"], o1["e_vec"], o1["h_hat"], o1["L"] + math.sqrt(GM_SUN / (o1["a"] ** 3)) * dt_half_k)
        o2 = _rv_to_orbit_vec(rm, vm1 + dv_m_k)
        if o2["a"] <= 0.35 * 1.495978707e8 or float(np.linalg.norm(o2["e_vec"])) >= 0.80:
            return np.full(7, 1e6, dtype=float)
        r_f, v_f = _orbit_vec_to_rv(o2["a"], o2["e_vec"], o2["h_hat"], o2["L"] + math.sqrt(GM_SUN / (o2["a"] ** 3)) * dt_half_k)
        return np.concatenate([(r_f - re_ega) / 1.0e3, (v_f - (ve_ega + v_in_k)) / 0.001, [float(np.linalg.norm(dv_m_k)) / 0.5]])

    sol_edv = None
    rp0_init = R_EARTH + 3700.0
    dlt0_init = 2.0 * math.atan2(a_hyp_req, rp0_init * math.sqrt(1.0 + 2.0 * a_hyp_req / rp0_init))
    for phi0 in np.linspace(0.0, 2.0 * math.pi, 12, endpoint=False):
        vin0 = v_inf_req_mag * (
            math.cos(dlt0_init) * u_out
            + math.sin(dlt0_init) * (math.cos(float(phi0)) * u_c1 + math.sin(float(phi0)) * u_c2)
        )
        cand = least_squares(
            _edvega_fwd_res,
            x0=np.array([3700.0, float(phi0), vin0[0], vin0[1], vin0[2], 0.0, 0.0, 0.0], dtype=float),
            bounds=(
                np.array([2000.0, -2.0 * math.pi, -5.5, -5.5, -5.5, -1.0, -1.0, -1.0]),
                np.array([12000.0, 4.0 * math.pi, 5.5, 5.5, 5.5, 1.0, 1.0, 1.0]),
            ),
            xtol=1e-10, ftol=1e-10, max_nfev=300,
        )
        if sol_edv is None or cand.cost < sol_edv.cost:
            sol_edv = cand
    rp_req = R_EARTH + float(sol_edv.x[0])
    b_opt = rp_req * math.sqrt(1.0 + 2.0 * a_hyp_req / rp_req)
    dlt_opt = 2.0 * math.atan2(a_hyp_req, b_opt)
    phi_opt = float(sol_edv.x[1])
    v_inf_in_req = v_inf_req_mag * (
        math.cos(dlt_opt) * u_out
        + math.sin(dlt_opt) * (math.cos(phi_opt) * u_c1 + math.sin(phi_opt) * u_c2)
    )
    v_inf_dep = sol_edv.x[2:5].copy()
    dv_mid_guess = sol_edv.x[5:8].copy()

    # 2. Construct exact Earth GA entry state at 1 day before CA (inside Earth's Hill sphere)
    r_ega_in_geo, v_ega_in_geo = _hyperbolic_flyby_entry_state(
        v_inf_in_req, v_inf_out_req, rp_target_km=rp_req, dt_before_ca_s=SECONDS_PER_DAY
    )
    r_ega_in_h = re_in + r_ega_in_geo
    v_ega_in_h = ve_in + v_ega_in_geo

    # Joint 6-DOF N-body EDVEGA BVP: (dv_inf_dep[3], F_mid_inertial[3]) -> exact (r_ega_in_h, v_ega_in_h)
    # Centered 120-day u10 SEP burn around mid-course (aphelion) closely matches the ~185 m/s impulse!
    v_inf_dep0 = v_inf_dep.copy()
    f_lim_edv = float(sc.main_thrust_n)
    jd_edv_mid = 0.5 * (jd0 + 2.0 + jd_ega_in)
    jd_burn_s = jd_edv_mid - 60.0
    jd_burn_e = jd_edv_mid + 60.0
    dt_burn_edv = (jd_burn_e - jd_burn_s) * SECONDS_PER_DAY
    f_mid_guess = np.clip(sc.mass_kg * (dv_mid_guess * 1000.0) / dt_burn_edv, -f_lim_edv * 0.9, f_lim_edv * 0.9)
    x_sc_edv = np.array([0.05, 0.05, 0.05, 0.002, 0.002, 0.002], dtype=float)

    def _eval_edv6(z: np.ndarray, rtol: float, atol: float, method: str, dense: bool = False):
        vd = v_inf_dep0 + z[:3]
        fk = z[3:6]
        fm = float(np.linalg.norm(fk))
        r0_t, v0_t = _hyperbolic_earth_departure_state(vd, rp_km=R_EARTH + 250.0)
        s_ed = prop_e.propagate(
            jd0, r0_t, v0_t, 2.0 * SECONDS_PER_DAY,
            mass_kg=sc.mass_kg, phase="earth_departure",
            rtol=rtol, atol=atol, method=method,
            dense_step_s=1800.0 if dense else SECONDS_PER_DAY, save_dense=dense,
        )
        re_t, ve_t = ephem.earth_heliocentric_state(s_ed.final_jd)
        s_c1 = prop_s.propagate(
            s_ed.final_jd, s_ed.final_r + re_t, s_ed.final_v + ve_t,
            (jd_burn_s - s_ed.final_jd) * SECONDS_PER_DAY,
            mass_kg=sc.mass_kg, phase="edvega_coast1", rtol=rtol, atol=atol, method=method,
            dense_step_s=3.0 * SECONDS_PER_DAY if dense else 1e7, save_dense=dense,
        )
        if fm < 1e-5:
            s_b = prop_s.propagate(
                s_c1.final_jd, s_c1.final_r, s_c1.final_v, dt_burn_edv,
                mass_kg=s_c1.final_mass, phase="sep_edvega", rtol=rtol, atol=atol, method=method,
                dense_step_s=3.0 * SECONDS_PER_DAY if dense else 1e7, save_dense=dense,
            )
        else:
            s_b = prop_s.propagate_finite_burn(
                s_c1.final_jd, s_c1.final_r, s_c1.final_v, s_c1.final_mass,
                thrust_n=min(fm, f_lim_edv), isp_s=sc.isp_s, burn_sec=dt_burn_edv,
                attitude_law="INERTIAL_VEC", dir_vec=fk / fm,
                phase="sep_edvega", rtol=rtol, atol=atol, method=method,
                dense_step_s=3.0 * SECONDS_PER_DAY if dense else 1e7,
            )
        s_c2 = prop_s.propagate(
            s_b.final_jd, s_b.final_r, s_b.final_v,
            (jd_ega_in - s_b.final_jd) * SECONDS_PER_DAY,
            mass_kg=s_b.final_mass, phase="edvega_coast2", rtol=rtol, atol=atol, method=method,
            dense_step_s=3.0 * SECONDS_PER_DAY if dense else 1e7, save_dense=dense,
        )
        return s_ed, s_c1, s_b, s_c2

    def _make_edv6_res(rtol: float, atol: float, method: str, p_sc: float, v_sc: float):
        def _res(z: np.ndarray) -> np.ndarray:
            try:
                _, _, _, sf = _eval_edv6(z, rtol, atol, method, dense=False)
                p1 = max(0.0, float(np.linalg.norm(z[3:6])) - f_lim_edv) / f_lim_edv * 50.0
                return np.concatenate([(sf.final_r - r_ega_in_h) / p_sc, (sf.final_v - v_ega_in_h) / v_sc, [p1]])
            except RuntimeError:
                return np.full(7, 1e6, dtype=float)
        return _res

    lb6 = np.array([-0.8, -0.8, -0.8, -f_lim_edv, -f_lim_edv, -f_lim_edv], dtype=float)
    ub6 = np.array([0.8, 0.8, 0.8, f_lim_edv, f_lim_edv, f_lim_edv], dtype=float)
    sol_edv6_1 = least_squares(
        _make_edv6_res(1e-6, 1e-6, "RK45", 200.0, 0.01),
        x0=np.concatenate([np.zeros(3), f_mid_guess]),
        bounds=(lb6, ub6), x_scale=x_sc_edv, diff_step=1e-4, xtol=1e-7, ftol=1e-7, max_nfev=20,
    )
    sol_edv6 = least_squares(
        _make_edv6_res(1e-8, 1e-8, "RK45", 10.0, 0.001),
        x0=sol_edv6_1.x,
        bounds=(lb6, ub6), x_scale=x_sc_edv, diff_step=1e-5, xtol=1e-9, ftol=1e-9, max_nfev=15,
    )
    v_inf_dep = v_inf_dep0 + sol_edv6.x[:3]
    r0_e, v0_e = _hyperbolic_earth_departure_state(v_inf_dep, rp_km=R_EARTH + 250.0)
    c3 = float(np.dot(v0_e, v0_e) - 2.0 * GM_EARTH / np.linalg.norm(r0_e))

    segments: list[tuple[PropagationSegment, str]] = []
    maneuvers: list[ManeuverRecord] = []
    flybys: dict[str, Any] = {}
    mass = sc.mass_kg

    # 1. Geocentric 8x8 Earth Departure + 2. Centered 120-day 7D u10 SEP EDVEGA
    seg_ed, seg_c1, seg_edv, seg_c2 = _eval_edv6(sol_edv6.x, 1e-11, 1e-11, "DOP853", dense=True)
    segments.append((seg_ed, "earth"))
    segments.append((seg_c1, "sun"))
    segments.append((seg_edv, "sun"))
    segments.append((seg_c2, "sun"))
    fk_edv = sol_edv6.x[3:6]
    fm_edv = float(np.linalg.norm(fk_edv))
    if fm_edv >= 1e-5:
        f_eff_a = min(fm_edv, f_lim_edv)
        u_a = fk_edv / fm_edv
        dm_a = max(0.0, mass - seg_edv.final_mass)
        dv_a_ms = sc.isp_s * 9.80665 * math.log(mass / max(seg_edv.final_mass, 1e-6))
        maneuvers.append(ManeuverRecord(
            name="SEP EDVEGA Aphelion Burn",
            jd_tdb=float(seg_edv.jd_tdb[0]),
            epoch_utc=jd_tdb_to_utc_iso(float(seg_edv.jd_tdb[0])),
            frame="SUN_ICRF",
            dv_vec_kms=u_a * (dv_a_ms / 1000.0),
            dv_mag_ms=dv_a_ms,
            mass_before_kg=mass,
            mass_after_kg=seg_edv.final_mass,
            r_km=seg_edv.r_km[0].copy(),
            v_before_kms=seg_edv.v_kms[0].copy(),
            v_after_kms=seg_edv.final_v.copy(),
            engine_name=sc.engine_name,
            thrust_n=f_eff_a,
            isp_s=sc.isp_s,
            attitude_law="INERTIAL_SEP",
            ignition_utc=jd_tdb_to_utc_iso(float(seg_edv.jd_tdb[0])),
            cutoff_utc=jd_tdb_to_utc_iso(seg_edv.final_jd),
            burn_duration_s=dt_burn_edv,
            propellant_used_kg=dm_a,
            gravity_loss_ms=0.0,
        ))
    mass = seg_c2.final_mass
    jd_h, r_h, v_h = seg_c2.final_jd, seg_c2.final_r, seg_c2.final_v
    print(
        f"  [HAYABUSA] EDVEGA Centered 6-DOF: C3={c3:.2f}, F={fm_edv*1000:.2f} mN, "
        f"dm={sc.mass_kg - mass:.2f} kg (m={mass:.2f} kg), "
        f"r_err={float(np.linalg.norm(r_h - r_ega_in_h)):.1f} km, "
        f"v_err={float(np.linalg.norm(v_h - v_ega_in_h))*1000.0:.2f} m/s",
        flush=True,
    )

    # 2b. Pre-EGA B-Plane Targeting Trim at SOI entry (1 day before EGA, 12x 20 N bi-prop RCS):
    # Fine-tunes Earth GA deflection directly onto the 25143 Itokawa transfer corridor!
    re_i_now, ve_i_now = ephem.earth_heliocentric_state(jd_h)
    def _hay_btrim_res(dv: np.ndarray) -> np.ndarray:
        try:
            s2 = prop_e.propagate(
                jd_h, r_h - re_i_now, (v_h + dv) - ve_i_now,
                (jd_ega_out - jd_h) * SECONDS_PER_DAY,
                mass_kg=mass, phase="bt2", rtol=1e-7, atol=1e-7, method="RK45", dense_step_s=1800.0,
            )
            if float(np.min(np.linalg.norm(s2.r_km, axis=1))) < R_EARTH + 2000.0:
                return np.full(3, 1e6)
            s3 = prop_s.propagate(
                jd_ega_out, s2.final_r + re_out_e, s2.final_v + ve_out_e,
                (jd_ito_arr - jd_ega_out) * SECONDS_PER_DAY,
                mass_kg=mass, phase="bt3", rtol=1e-7, atol=1e-7, method="RK45", save_dense=False,
            )
            return (s3.final_r - r_ito_a) / 20000.0
        except RuntimeError:
            return np.full(3, 1e6)

    sol_bt = least_squares(
        _hay_btrim_res, x0=np.zeros(3), bounds=(-0.10, 0.10),
        diff_step=1e-4, xtol=1e-7, ftol=1e-7, max_nfev=30,
    )
    if float(np.linalg.norm(sol_bt.x)) * 1000.0 > 0.1:
        seg_bt, rec_bt = _execute_finite_burn_helio(
            prop_s, "Pre-EGA B-Plane Targeting Trim (RCS)", "tcm_ega_bplane",
            jd_h, r_h, v_h, mass, sol_bt.x, sc, use_main=False,
        )
        segments.append((seg_bt, "sun"))
        maneuvers.append(rec_bt)
        jd_h, r_h, v_h, mass = seg_bt.final_jd, seg_bt.final_r, seg_bt.final_v, seg_bt.final_mass
        print(f"  [HAYABUSA] Pre-EGA B-Plane Trim: dV={rec_bt.dv_mag_ms:.2f} m/s, m={mass:.2f} kg", flush=True)

    # 3. Geocentric 8x8 Earth Gravity Assist (2004-05-18 -> 2004-05-20, ~3,700 km alt)
    # Pure ballistic geocentric flyby (zero singularity risk, zero excessive chemical burn!)
    re_now, ve_now = ephem.earth_heliocentric_state(jd_h)
    seg_ega = prop_e.propagate(
        jd_h, r_h - re_now, v_h - ve_now, (jd_ega_out - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="earth_ga",
        rtol=1e-11, atol=1e-11, dense_step_s=300.0,
    )
    segments.append((seg_ega, "earth"))
    dists_e = np.linalg.norm(seg_ega.r_km, axis=1)
    im_e = int(np.argmin(dists_e))
    ca_ega = {
        "ca_utc": jd_tdb_to_utc_iso(float(seg_ega.jd_tdb[im_e])),
        "r_min_km": round(float(dists_e[im_e]), 2),
        "alt_km": round(float(dists_e[im_e] - R_EARTH), 2),
        "r_min_radii": round(float(dists_e[im_e] / R_EARTH), 3),
        "v_rel_kms": round(float(np.linalg.norm(seg_ega.v_kms[im_e])), 3),
    }
    flybys["earth_ga"] = ca_ega
    jd_h = seg_ega.final_jd
    re_out_f, ve_out_f = ephem.earth_heliocentric_state(jd_h)
    r_h, v_h = seg_ega.final_r + re_out_f, seg_ega.final_v + ve_out_f
    print(
        f"  [HAYABUSA] Earth GA: CA={ca_ega['ca_utc']}, alt={ca_ega['alt_km']:.1f} km, "
        f"v={ca_ega['v_rel_kms']:.2f} km/s, m={mass:.2f} kg",
        flush=True,
    )

    # 4. EGA -> 25143 Itokawa Rendezvous (2004-05-20 -> 2005-09-12, 3-arc continuous 7D SEP BVP)
    segs_ito, recs_ito, jd_h, r_h, v_h, mass = _run_multi_arc_sep_bvp(
        prop_s, "SEP Itokawa Transfer", "sep_to_itokawa",
        jd_h, r_h, v_h, mass, jd_ito_arr, r_ito_a, v_ito_a, sc,
        n_arcs=3, max_thrust_n=0.024, dense_days=3.0,
        pos_scale_km=200.0, vel_scale_kms=0.005, attitude_law="VNB_VEC",
    )
    for seg_s in segs_ito:
        segments.append((seg_s, "sun"))
    maneuvers.extend(recs_ito)

    flybys["itokawa_arrival"] = {
        "epoch_utc": jd_tdb_to_utc_iso(jd_h),
        "pos_err_km": round(float(np.linalg.norm(r_h - r_ito_a)), 2),
        "vel_err_ms": round(float(np.linalg.norm(v_h - v_ito_a)) * 1000.0, 2),
    }
    print(
        f"  [HAYABUSA] Itokawa Arrival: err={flybys['itokawa_arrival']['pos_err_km']:.1f} km, "
        f"dv_err={flybys['itokawa_arrival']['vel_err_ms']:.1f} m/s, m={mass:.2f} kg",
        flush=True,
    )

    # 5. Itokawa Proximity Ops & Safe-Mode Hold (2005-09-12 -> 2007-04-25, 6 station-keeping arcs)
    jds_hold = np.linspace(jd_h, jd_ito_dep, 7)
    for idx in range(6):
        jd_w = float(jds_hold[idx + 1])
        r_w, v_w = _interp_state(jd_ito, r_ito, v_ito, jd_w)
        seg_s, rec_s = _run_sep_arc_helio(
            prop_s, f"Itokawa Station-Keeping {idx + 1:02d}/06", "itokawa_ops",
            jd_h, r_h, v_h, mass, jd_w, r_w, v_w, sc,
            max_thrust_n=0.016, dense_days=5.0,
            pos_scale_km=500.0, vel_scale_kms=0.005,
        )
        segments.append((seg_s, "sun"))
        jd_h, r_h, v_h, mass = seg_s.final_jd, seg_s.final_r, seg_s.final_v, seg_s.final_mass
        if rec_s is not None:
            maneuvers.append(rec_s)

    # 6. Itokawa Departure -> Real JPL Horizons -130 Handoff (2007-04-25 -> 2009-01-27, 3-arc SEP BVP)
    r_ret0, v_ret0 = _interp_state(jd_ret, r_ret, v_ret, jd_ret_start)
    segs_dep, recs_dep, jd_h, r_h, v_h, mass = _run_multi_arc_sep_bvp(
        prop_s, "SEP Return Leg-1", "sep_return_leg1",
        jd_h, r_h, v_h, mass, jd_ret_start, r_ret0, v_ret0, sc,
        n_arcs=3, max_thrust_n=0.024, dense_days=3.0,
        pos_scale_km=200.0, vel_scale_kms=0.005, attitude_law="VNB_VEC",
    )
    for seg_s in segs_dep:
        segments.append((seg_s, "sun"))
    maneuvers.extend(recs_dep)

    # 7. Real JPL Horizons -130 Return Leg (2009-01-27 -> 2010-06-12, 14 continuous 7D SEP arcs)
    jds_r2 = np.linspace(jd_h, jd_re_entry_start, 15)
    for idx in range(14):
        jd_w = float(jds_r2[idx + 1])
        if idx == 13:
            re_w, ve_w = ephem.earth_heliocentric_state(jd_re_entry_start)
            r_w, v_w = re_w + r_re_e[0], ve_w + v_re_e[0]
            p_sc, v_sc = 50.0, 0.01
        else:
            r_w, v_w = _interp_state(jd_ret, r_ret, v_ret, jd_w)
            p_sc, v_sc = 5000.0, 0.015
        seg_s, rec_s = _run_sep_arc_helio(
            prop_s, f"SEP Return Leg-2 (-130) {idx + 1:02d}/14", "sep_return_leg2",
            jd_h, r_h, v_h, mass, jd_w, r_w, v_w, sc,
            max_thrust_n=0.024, dense_days=2.0,
            pos_scale_km=p_sc, vel_scale_kms=v_sc,
        )
        segments.append((seg_s, "sun"))
        jd_h, r_h, v_h, mass = seg_s.final_jd, seg_s.final_r, seg_s.final_v, seg_s.final_mass
        if rec_s is not None:
            maneuvers.append(rec_s)

    # 8. Pure Ballistic Geocentric 8x8 Earth Return & 16.3 kg SRC Release (2010-06-12 -> Atmospheric Entry Interface ~120 km)
    mass = mass - 16.3
    if mass <= sc.dry_mass_kg:
        raise RuntimeError(f"Hayabusa post-SRC mass {mass:.2f} kg <= dry_mass_kg {sc.dry_mass_kg:.2f} kg")
    re_ret_now, ve_ret_now = ephem.earth_heliocentric_state(jd_h)
    seg_ret_probe = prop_e.propagate(
        jd_h, r_h - re_ret_now, v_h - ve_ret_now, (jd_end - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="earth_return",
        rtol=1e-11, atol=1e-11, dense_step_s=30.0,
    )
    dists_probe = np.linalg.norm(seg_ret_probe.r_km, axis=1)
    below_ei = np.where(dists_probe <= R_EARTH + 125.0)[0]
    if len(below_ei) > 0 and int(below_ei[0]) > 1:
        jd_ei = float(seg_ret_probe.jd_tdb[int(below_ei[0]) - 1])
        seg_ret_e = prop_e.propagate(
            jd_h, r_h - re_ret_now, v_h - ve_ret_now, (jd_ei - jd_h) * SECONDS_PER_DAY,
            mass_kg=mass, phase="earth_return",
            rtol=1e-11, atol=1e-11, dense_step_s=60.0,
        )
    else:
        seg_ret_e = seg_ret_probe
    segments.append((seg_ret_e, "earth"))
    dists_ret = np.linalg.norm(seg_ret_e.r_km, axis=1)
    im_ret = int(np.argmin(dists_ret))
    ca_ret = {
        "ca_utc": jd_tdb_to_utc_iso(float(seg_ret_e.jd_tdb[im_ret])),
        "r_min_km": round(float(dists_ret[im_ret]), 2),
        "alt_km": round(float(dists_ret[im_ret] - R_EARTH), 2),
        "r_min_radii": round(float(dists_ret[im_ret] / R_EARTH), 3),
        "v_rel_kms": round(float(np.linalg.norm(seg_ret_e.v_kms[im_ret])), 3),
    }
    jd_h = seg_ret_e.final_jd
    re_end_f, ve_end_f = ephem.earth_heliocentric_state(jd_h)
    r_h, v_h = seg_ret_e.final_r + re_end_f, seg_ret_e.final_v + ve_end_f
    flybys["earth_return"] = ca_ret
    print(
        f"  [HAYABUSA] Earth Return: CA={ca_ret['ca_utc']}, alt={ca_ret['alt_km']:.1f} km, "
        f"v={ca_ret['v_rel_kms']:.2f} km/s, m_final={mass:.2f} kg",
        flush=True,
    )

    return _finalize_mission_result(
        "HAYABUSA", "隼鸟号 (Hayabusa / MUSES-C)", "Hayabusa (25143 Itokawa Sample Return, u10 SEP)",
        "2003-019A", "2003-05-09T04:29:25Z", jd0, jd_h, c3, sc, mass,
        segments, maneuvers, flybys,
        extra_summary={
            "propulsion_type": "7D Continuous SEP (4x u10 ECR Xenon Ion, 8-24 mN) + 12x 20 N Bi-Propellant RCS",
            "src_jettison_kg": 16.3,
        },
    )


# ---------------------------------------------------------------------------
# 15. Tianwen-2 (CNSA, 2025-05-28 -> 2035-01-24)
#     469219 Kamo'oalewa Sample Return (2026-2027) + Earth GA (2027-11-29) + 311P/PANSTARRS (2035-01-24)
# ---------------------------------------------------------------------------

def run_tianwen2_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> OuterPlanetMissionResult:
    ref_dir = EPHEM_BASE / "tianwen_2"
    jd_kamo, r_kamo, v_kamo = _parse_horizons_vectors(ref_dir / "horizons_kamo_5d.txt")
    jd_311p, r_311p, v_311p = _parse_horizons_vectors(ref_dir / "horizons_311p_5d.txt")

    # CNSA public launch wet mass ~2,100 kg & 2x 4.7 m circular solar wings (34 m^2).
    # Dry mass, SEP/chemical thrust & Isp, and return capsule mass are undisclosed -> transparent engineering estimates.
    sc = SpacecraftConfig(
        mass_kg=2100.0,
        dry_mass_kg=1050.0,      # engineering estimate (50% dry fraction; undisclosed by CNSA)
        area_m2=34.0,            # 2x 4.7 m dia circular flexible solar wings (~17 m^2 each)
        cr=1.35,                 # engineering estimate
        cd=2.2,
        isp_s=3500.0,            # High-Isp gridded Xenon ion SEP (LIPS-300 class, engineering estimate)
        main_thrust_n=0.240,     # Dual-mode SEP thrust ceiling 240 mN w/ 34 m^2 wings (engineering estimate)
        tcm_thrust_n=490.0,      # Main chemical engine 490 N (engineering estimate)
        tcm_isp_s=315.0,         # Bi-propellant Isp 315 s (engineering estimate)
        engine_name="Dual-Mode Xenon Ion SEP (~240 mN, Isp ~3500 s, est.) + 490 N Chemical (est.)",
    )

    jd0 = utc_to_jd_tdb("2025-05-28T17:49:00Z")          # LM-3B Y110 separation
    jd_dsm1 = utc_to_jd_tdb("2025-10-30T00:00:00Z")      # Deep Space Maneuver
    jd_kamo_arr = utc_to_jd_tdb("2026-07-04T00:00:00Z")  # 469219 Kamo'oalewa rendezvous
    jd_kamo_dep = utc_to_jd_tdb("2027-04-24T00:00:00Z")  # Planned Kamo'oalewa departure
    jd_ega_ca = utc_to_jd_tdb("2027-11-29T09:15:00Z")    # Planned SRC landing & Earth GA (~17,000 km alt)
    jd_ega_in = jd_ega_ca - 1.0
    jd_ega_out = jd_ega_ca + 1.0
    jd_311p_arr = utc_to_jd_tdb("2035-01-24T00:00:00Z")  # Planned 311P/PANSTARRS arrival

    ephem.preload_helio_window(jd0 - 15.0, jd_311p_arr + 15.0, dt_days=0.5)
    prop_e, prop_s = _make_voyager_propagators(ephem, earth_grav, moon_grav, sc)

    # 1-rev quasi-satellite transfer Earth (2025-05-28) -> Kamo'oalewa (2026-07-04, 401.3 d, ~379 deg)
    re0, ve0 = ephem.earth_heliocentric_state(jd0)
    r_ka, v_ka = _interp_state(jd_kamo, r_kamo, v_kamo, jd_kamo_arr)
    # Solve exact 1-rev heliocentric departure v_inf from outside Earth's Hill sphere (initial guess: prograde +0.8 km/s)
    u_ve0 = ve0 / float(np.linalg.norm(ve0))
    r_dep_safe = re0 + 1.5e6 * u_ve0
    v_inf_dep = _shoot_helio_to_pos(
        prop_s, jd0 + 2.0, r_dep_safe, ve0, sc.mass_kg, jd_kamo_arr, r_ka,
        dv_bound_kms=5.0, dv_guess=1.5 * u_ve0 + np.array([0.0, 0.0, 1.5]),
    )
    r0_e, v0_e = _hyperbolic_earth_departure_state(v_inf_dep, rp_km=R_EARTH + 250.0)
    c3 = float(np.dot(v0_e, v0_e) - 2.0 * GM_EARTH / np.linalg.norm(r0_e))

    segments: list[tuple[PropagationSegment, str]] = []
    maneuvers: list[ManeuverRecord] = []
    flybys: dict[str, Any] = {}
    mass = sc.mass_kg

    # 1. Geocentric 8x8 Earth Departure (2 days)
    seg_ed = prop_e.propagate(
        jd0, r0_e, v0_e, 2.0 * SECONDS_PER_DAY,
        mass_kg=mass, phase="earth_departure",
        rtol=1e-11, atol=1e-11, dense_step_s=1800.0,
    )
    segments.append((seg_ed, "earth"))
    jd_h = seg_ed.final_jd
    re_h, ve_h = ephem.earth_heliocentric_state(jd_h)
    r_h, v_h = seg_ed.final_r + re_h, seg_ed.final_v + ve_h

    # Full 399-day continuous 7D SEP transfer (2025-05-30 -> 2026-07-04, 3-arc VNB-SEP BVP)
    # directly matching 469219 Kamo'oalewa at high Isp (3000 s) without burning excessive chemical fuel!
    segs_ka, recs_ka, jd_h, r_h, v_h, mass = _run_multi_arc_sep_bvp(
        prop_s, "SEP Kamo'oalewa Transfer", "sep_kamooalewa_transfer",
        jd_h, r_h, v_h, mass, jd_kamo_arr, r_ka, v_ka, sc,
        n_arcs=3, max_thrust_n=0.240, dense_days=2.0,
        pos_scale_km=500.0, vel_scale_kms=0.002, attitude_law="VNB_VEC",
    )
    for seg_s in segs_ka:
        segments.append((seg_s, "sun"))
    maneuvers.extend(recs_ka)

    # Final rendezvous velocity trim if residual > 5 m/s
    dv_rv = v_ka - v_h
    if float(np.linalg.norm(dv_rv)) * 1000.0 > 5.0:
        seg_rv, rec_rv = _execute_finite_burn_helio(
            prop_s, "Kamo'oalewa Rendezvous Insertion", "kamooalewa_insertion",
            jd_h, r_h, v_h, mass, dv_rv, sc, use_main=False,
        )
        segments.append((seg_rv, "sun"))
        maneuvers.append(rec_rv)
        jd_h, r_h, v_h, mass = seg_rv.final_jd, seg_rv.final_r, seg_rv.final_v, seg_rv.final_mass

    flybys["kamooalewa_arrival"] = {
        "epoch_utc": jd_tdb_to_utc_iso(jd_h),
        "pos_err_km": round(float(np.linalg.norm(r_h - r_ka)), 2),
        "vel_err_ms": round(float(np.linalg.norm(v_h - v_ka)) * 1000.0, 2),
    }
    print(
        f"  [TIANWEN_2] Kamo'oalewa Rendezvous: err={flybys['kamooalewa_arrival']['pos_err_km']:.1f} km, "
        f"dv_err={flybys['kamooalewa_arrival']['vel_err_ms']:.1f} m/s, m={mass:.2f} kg",
        flush=True,
    )

    # 2. Kamo'oalewa Proximity & Sampling Ops (2026-07-04 -> 2027-04-24, 4 station-keeping arcs)
    jds_hold = np.linspace(jd_h, jd_kamo_dep, 5)
    for idx in range(4):
        jd_w = float(jds_hold[idx + 1])
        r_w, v_w = _interp_state(jd_kamo, r_kamo, v_kamo, jd_w)
        seg_s, rec_s = _run_sep_arc_helio(
            prop_s, f"Kamo'oalewa Proximity Ops {idx + 1:02d}/04", "kamooalewa_ops",
            jd_h, r_h, v_h, mass, jd_w, r_w, v_w, sc,
            max_thrust_n=0.100, dense_days=3.0,
            pos_scale_km=500.0, vel_scale_kms=0.005,
        )
        segments.append((seg_s, "sun"))
        jd_h, r_h, v_h, mass = seg_s.final_jd, seg_s.final_r, seg_s.final_v, seg_s.final_mass
        if rec_s is not None:
            maneuvers.append(rec_s)

    # 3. Kamo'oalewa Departure -> Earth SRC Release & Gravity Assist (2027-04-24 -> 2027-11-29)
    # Use continuous 7D Xenon SEP (Isp 3000 s) for the 218-day return leg to save ~240 kg propellant
    # for the 7.15-year main-belt spiral to 311P/PANSTARRS!
    re_ega, ve_ega = ephem.earth_heliocentric_state(jd_ega_ca)
    re_in, ve_in = ephem.earth_heliocentric_state(jd_ega_in)
    v1_ret_lam, v2_ret_lam = _lambert_universal(r_h, re_ega, (jd_ega_ca - jd_h) * SECONDS_PER_DAY)
    v_inf_in_est = v2_ret_lam - ve_ega
    v_inf_mag = float(np.linalg.norm(v_inf_in_est))
    u_ve = ve_ega / float(np.linalg.norm(ve_ega))
    # Bend Earth GA strongly prograde to maximize post-EGA heliocentric semi-major axis toward 311P!
    v_inf_out_est = 0.25 * (v_inf_in_est / max(v_inf_mag, 1e-6)) + 0.97 * u_ve
    v_inf_out_est = v_inf_out_est / float(np.linalg.norm(v_inf_out_est)) * v_inf_mag
    r_ega_in_geo, v_ega_in_geo = _hyperbolic_flyby_entry_state(
        v_inf_in_est, v_inf_out_est, rp_target_km=R_EARTH + 17000.0, dt_before_ca_s=SECONDS_PER_DAY
    )
    r_ega_in_h = re_in + r_ega_in_geo
    v_ega_in_h = ve_in + v_ega_in_geo

    segs_ret, recs_ret, jd_h, r_h, v_h, mass = _run_multi_arc_sep_bvp(
        prop_s, "SEP Kamo'oalewa-to-Earth Return", "sep_return_to_earth",
        jd_h, r_h, v_h, mass, jd_ega_in, r_ega_in_h, v_ega_in_h, sc,
        n_arcs=3, max_thrust_n=0.240, dense_days=2.0,
        pos_scale_km=50.0, vel_scale_kms=0.002, attitude_law="VNB_VEC",
    )
    for seg_s in segs_ret:
        segments.append((seg_s, "sun"))
    maneuvers.extend(recs_ret)

    # Pure ballistic geocentric 8x8 Earth GA + 80 kg SRC Release (est., zero chemical burn!)
    mass = mass - 80.0
    if mass <= sc.dry_mass_kg:
        raise RuntimeError(f"Tianwen-2 post-SRC mass {mass:.2f} kg <= dry_mass_kg {sc.dry_mass_kg:.2f} kg")
    re_now, ve_now = ephem.earth_heliocentric_state(jd_h)
    seg_ega = prop_e.propagate(
        jd_h, r_h - re_now, v_h - ve_now, (jd_ega_out - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase="earth_ga_src",
        rtol=1e-11, atol=1e-11, dense_step_s=300.0,
    )
    segments.append((seg_ega, "earth"))
    dists_tw = np.linalg.norm(seg_ega.r_km, axis=1)
    im_tw = int(np.argmin(dists_tw))
    ca_ega = {
        "ca_utc": jd_tdb_to_utc_iso(float(seg_ega.jd_tdb[im_tw])),
        "r_min_km": round(float(dists_tw[im_tw]), 2),
        "alt_km": round(float(dists_tw[im_tw] - R_EARTH), 2),
        "r_min_radii": round(float(dists_tw[im_tw] / R_EARTH), 3),
        "v_rel_kms": round(float(np.linalg.norm(seg_ega.v_kms[im_tw])), 3),
    }
    jd_h = seg_ega.final_jd
    re_out_f, ve_out_f = ephem.earth_heliocentric_state(jd_h)
    r_h, v_h = seg_ega.final_r + re_out_f, seg_ega.final_v + ve_out_f
    flybys["earth_ga"] = ca_ega
    print(
        f"  [TIANWEN_2] Earth GA (SRC release 80 kg est.): CA={ca_ega['ca_utc']}, "
        f"alt={ca_ega['alt_km']:.1f} km, v={ca_ega['v_rel_kms']:.2f} km/s, m={mass:.2f} kg",
        flush=True,
    )

    # 4. 7.15-Year Continuous 7D SEP Multi-Rev Spiral -> 311P/PANSTARRS (2027-11-30 -> 2035-01-24)
    #   2D grid scan over (F_prog, burn_yr): F*burn_yr sets final semi-major axis a=2.19 AU while burn_yr
    #   controls exact arrival phase L at 2035-01-24! Then Stage-2 (3-arc VNB-SEP BVP) closes the tiny
    #   remaining residual with minimal propellant so m_final > 1,050 kg dry mass!
    r_311, v_311 = _interp_state(jd_311p, r_311p, v_311p, jd_311p_arr)
    best_f_prog = 0.068
    best_burn_yr = 4.5
    best_score = 1e18
    best_d_arr = 1e18
    best_dv_arr = 1e18
    for burn_yr in (3.5, 4.0, 4.5, 5.0, 5.5):
        jd_m_try = jd_h + burn_yr * 365.25
        dt_a = (jd_m_try - jd_h) * SECONDS_PER_DAY
        dt_b = (jd_311p_arr - jd_m_try) * SECONDS_PER_DAY
        for f_try in np.linspace(0.050, 0.095, 10):
            s_4a = prop_s.propagate_finite_burn(
                jd_h, r_h, v_h, mass,
                thrust_n=float(f_try), isp_s=sc.isp_s, burn_sec=dt_a,
                attitude_law="VNB_VEC", dir_vec=np.array([1.0, 0.0, 0.0]),
                phase="s4a_scan", rtol=1e-5, atol=1e-5, dense_step_s=dt_a, method="RK45",
            )
            if s_4a.final_mass < sc.dry_mass_kg + 100.0:
                continue
            s_4b = prop_s.propagate(
                s_4a.final_jd, s_4a.final_r, s_4a.final_v, dt_b,
                mass_kg=s_4a.final_mass, phase="s4b_coast",
                rtol=1e-5, atol=1e-5, method="RK45", save_dense=False,
            )
            d_arr = float(np.linalg.norm(s_4b.final_r - r_311))
            dv_arr = float(np.linalg.norm(s_4b.final_v - v_311))
            score = d_arr / 2.0e7 + dv_arr / 1.5
            if score < best_score:
                best_score = score
                best_d_arr = d_arr
                best_dv_arr = dv_arr
                best_f_prog = float(f_try)
                best_burn_yr = float(burn_yr)

    # Fine 2D refinement around (best_f_prog, best_burn_yr)
    for burn_yr in np.linspace(max(3.0, best_burn_yr - 0.3), min(5.8, best_burn_yr + 0.3), 5):
        jd_m_try = jd_h + float(burn_yr) * 365.25
        dt_a = (jd_m_try - jd_h) * SECONDS_PER_DAY
        dt_b = (jd_311p_arr - jd_m_try) * SECONDS_PER_DAY
        for f_try in np.linspace(max(0.045, best_f_prog - 0.008), min(0.105, best_f_prog + 0.008), 5):
            s_4a = prop_s.propagate_finite_burn(
                jd_h, r_h, v_h, mass,
                thrust_n=float(f_try), isp_s=sc.isp_s, burn_sec=dt_a,
                attitude_law="VNB_VEC", dir_vec=np.array([1.0, 0.0, 0.0]),
                phase="s4a_ref", rtol=1e-5, atol=1e-5, dense_step_s=dt_a, method="RK45",
            )
            if s_4a.final_mass < sc.dry_mass_kg + 100.0:
                continue
            s_4b = prop_s.propagate(
                s_4a.final_jd, s_4a.final_r, s_4a.final_v, dt_b,
                mass_kg=s_4a.final_mass, phase="s4b_ref",
                rtol=1e-5, atol=1e-5, method="RK45", save_dense=False,
            )
            d_arr = float(np.linalg.norm(s_4b.final_r - r_311))
            dv_arr = float(np.linalg.norm(s_4b.final_v - v_311))
            score = d_arr / 2.0e7 + dv_arr / 1.5
            if score < best_score:
                best_score = score
                best_d_arr = d_arr
                best_dv_arr = dv_arr
                best_f_prog = float(f_try)
                best_burn_yr = float(burn_yr)

    jd_311_mid = jd_h + best_burn_yr * 365.25
    dt_4a = (jd_311_mid - jd_h) * SECONDS_PER_DAY
    seg_4a = prop_s.propagate_finite_burn(
        jd_h, r_h, v_h, mass,
        thrust_n=best_f_prog, isp_s=sc.isp_s, burn_sec=dt_4a,
        attitude_law="VNB_VEC", dir_vec=np.array([1.0, 0.0, 0.0]),
        phase="sep_to_311p_stage1", rtol=1e-11, atol=1e-11,
        dense_step_s=5.0 * SECONDS_PER_DAY, method="DOP853",
    )
    segments.append((seg_4a, "sun"))
    dv_4a = sc.isp_s * 9.80665 * math.log(mass / max(seg_4a.final_mass, 1e-6))
    maneuvers.append(ManeuverRecord(
        name="SEP 311P Prograde Spiral Stage-1",
        jd_tdb=jd_h, epoch_utc=jd_tdb_to_utc_iso(jd_h), frame="SUN_ICRF",
        dv_vec_kms=np.array([dv_4a / 1000.0, 0.0, 0.0]), dv_mag_ms=dv_4a,
        mass_before_kg=mass, mass_after_kg=seg_4a.final_mass,
        r_km=r_h.copy(), v_before_kms=v_h.copy(), v_after_kms=seg_4a.final_v.copy(),
        engine_name=sc.engine_name, thrust_n=best_f_prog, isp_s=sc.isp_s,
        attitude_law="VNB_SEP",
        ignition_utc=jd_tdb_to_utc_iso(jd_h), cutoff_utc=jd_tdb_to_utc_iso(seg_4a.final_jd),
        burn_duration_s=dt_4a, propellant_used_kg=mass - seg_4a.final_mass, gravity_loss_ms=0.0,
    ))
    print(
        f"  [TIANWEN_2] 311P Spiral Stage-1 (F={best_f_prog*1000:.1f} mN prograde, {best_burn_yr:.2f} yr): "
        f"dV={dv_4a:.1f} m/s, dm={mass - seg_4a.final_mass:.1f} kg, m={seg_4a.final_mass:.2f} kg, "
        f"coast_arr_dist={best_d_arr/1e6:.1f}M km, coast_dv={best_dv_arr:.2f} km/s",
        flush=True,
    )
    jd_h, r_h, v_h, mass = seg_4a.final_jd, seg_4a.final_r, seg_4a.final_v, seg_4a.final_mass

    segs_311b, recs_311b, jd_h, r_h, v_h, mass = _run_multi_arc_sep_bvp(
        prop_s, "SEP 311P Rendezvous Stage-2", "sep_to_311p_stage2",
        jd_h, r_h, v_h, mass, jd_311p_arr, r_311, v_311, sc,
        n_arcs=3, max_thrust_n=0.120, dense_days=5.0,
        pos_scale_km=500.0, vel_scale_kms=0.005, attitude_law="VNB_VEC",
    )
    for seg_s in segs_311b:
        segments.append((seg_s, "sun"))
    maneuvers.extend(recs_311b)

    flybys["311p_arrival"] = {
        "epoch_utc": jd_tdb_to_utc_iso(jd_h),
        "pos_err_km": round(float(np.linalg.norm(r_h - r_311)), 2),
        "vel_err_ms": round(float(np.linalg.norm(v_h - v_311)) * 1000.0, 2),
    }
    print(
        f"  [TIANWEN_2] 311P/PANSTARRS Arrival: err={flybys['311p_arrival']['pos_err_km']:.1f} km, "
        f"dv_err={flybys['311p_arrival']['vel_err_ms']:.1f} m/s, m_final={mass:.2f} kg",
        flush=True,
    )

    return _finalize_mission_result(
        "TIANWEN_2", "天问二号 (Tianwen-2)", "Tianwen-2 (Kamo'oalewa Sample Return & 311P/PANSTARRS)",
        "2025-114A", "2025-05-28T17:31:00Z", jd0, jd_h, c3, sc, mass,
        segments, maneuvers, flybys,
        extra_summary={
            "propulsion_type": "Dual-Mode 7D Xenon Ion SEP (~240 mN, Isp 3500 s est.) + 490 N Chemical (est.)",
            "src_jettison_kg_est": 80.0,
            "engineering_estimates_note": (
                "Dry mass (1050 kg), SEP thrust/Isp (240 mN / 3500 s), chemical thrust/Isp (490 N / 315 s), "
                "and SRC mass (80 kg) are engineering estimates; CNSA has not publicly disclosed these figures."
            ),
        },
    )


WAVE4_RUNNERS: dict[str, Any] = {
    "GIOTTO": run_giotto_mission,
    "HAYABUSA": run_hayabusa_mission,
    "TIANWEN_2": run_tianwen2_mission,
}
