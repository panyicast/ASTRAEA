"""Differential correctors & two-stage warm-start shooting solvers under the unified HPOP."""

from __future__ import annotations

import math
import numpy as np
from scipy.optimize import least_squares

from .constants import GM_EARTH, GM_MOON, R_EARTH, R_MOON, SECONDS_PER_DAY
from .elements import coe_to_rv, rv_to_coe
from .forces import ForceModelConfig, HPOPForceModel
from .propagator import (
    HPOPPropagator,
    ManeuverRecord,
    PropagationSegment,
    make_impact_events,
    trim_segment_before_epoch,
)
from .time_frames import eme2000_to_synodic, vnb_frame


def _make_fast_propagator(prop: HPOPPropagator) -> HPOPPropagator:
    """Lightweight warm-start propagator (Earth + Moon DE440s 3-body point mass)."""
    fast_cfg = ForceModelConfig(
        earth_degree=0,
        moon_degree=0,
        use_earth_harmonics=False,
        use_moon=True,
        use_moon_harmonics=False,
        use_sun_and_planets=False,
        use_srp=False,
        use_drag=False,
        use_relativity=False,
        adaptive_harmonics=True,
    )
    fast_fm = HPOPForceModel(
        prop.fm.ephem, prop.fm.earth_grav, prop.fm.moon_grav, prop.fm.sc, fast_cfg
    )
    return HPOPPropagator(fast_fm)


def _build_transfer_candidates(
    prop: HPOPPropagator,
    jd_tli: float,
    hp_earth_km: float,
    inc_earth_deg: float,
    tof_days: float,
) -> list[tuple[float, float, float, float]]:
    """Generate candidate (inc_e, raan_e, argp_e, vp_kms) guesses covering both nodal branches."""
    jd_arr = jd_tli + tof_days
    r_m_arr, _ = prop.fm.ephem.moon_geocentric_state(jd_arr)
    d_m = float(np.linalg.norm(r_m_arr))
    u_m = r_m_arr / d_m
    dec_m = math.asin(max(-1.0, min(1.0, float(u_m[2]))))
    ra_m = math.atan2(float(u_m[1]), float(u_m[0]))

    inc_e = max(inc_earth_deg, math.degrees(abs(dec_m)) + 1.5)
    inc_rad = math.radians(inc_e)
    sin_u = max(-0.995, min(0.995, math.sin(dec_m) / math.sin(inc_rad)))
    u1 = math.asin(sin_u)
    u2 = math.pi - u1

    rp_e = R_EARTH + hp_earth_km
    ra_e = d_m + 12000.0
    a_e = 0.5 * (rp_e + ra_e)
    vp_kms = math.sqrt(GM_EARTH * (2.0 / rp_e - 1.0 / a_e))

    cands = []
    for u_arr in (u1, u2):
        raan_rad = ra_m - math.atan2(math.cos(inc_rad) * math.sin(u_arr), math.cos(u_arr))
        raan_deg = math.degrees(raan_rad) % 360.0
        argp_deg = (math.degrees(u_arr) - 175.0) % 360.0
        cands.append((inc_e, raan_deg, argp_deg, vp_kms))
    return cands


def propagate_to_perilune(
    prop: HPOPPropagator,
    jd_tli: float,
    r0: np.ndarray,
    v0: np.ndarray,
    mass0: float,
    max_days: float = 8.0,
    min_days: float = 1.5,
    rtol: float = 1e-9,
    atol: float = 1e-9,
    dense_step_s: float = 1800.0,
    method: str = "DOP853",
    fast_scan: bool = False,
    save_dense: bool = True,
) -> tuple[PropagationSegment, float, np.ndarray, np.ndarray]:
    """Propagate until closest lunar approach using smooth terminal perilune event + impact guards."""
    impact_evs = make_impact_events(prop.fm.ephem, jd_tli)

    if fast_scan:
        seg = prop.propagate(
            jd_tli,
            r0,
            v0,
            max_days * SECONDS_PER_DAY,
            mass_kg=mass0,
            phase="translunar_scan",
            rtol=rtol,
            atol=atol,
            dense_step_s=dense_step_s,
            events=impact_evs,
            method=method,
            save_dense=save_dense,
        )
        t_rel_d = seg.jd_tdb - jd_tli
        valid_idx = np.where(t_rel_d >= min_days)[0]
        if len(valid_idx) == 0:
            valid_idx = np.arange(len(seg.jd_tdb))
        best_i = int(valid_idx[0])
        best_d = 1e18
        for idx in valid_idx:
            rm = prop.fm.ephem.moon_geocentric_pos(float(seg.jd_tdb[idx]))
            d = float(np.linalg.norm(seg.r_km[idx] - rm))
            if d < best_d:
                best_d = d
                best_i = int(idx)
        return seg, float(seg.jd_tdb[best_i]), seg.r_km[best_i].copy(), seg.v_kms[best_i].copy()

    t_min_s = max(0.0, min_days * SECONDS_PER_DAY)
    t_max_s = max_days * SECONDS_PER_DAY
    if t_min_s > 0.0 and t_min_s < t_max_s:
        seg1 = prop.propagate(
            jd_tli,
            r0,
            v0,
            t_min_s,
            mass_kg=mass0,
            phase="translunar_transfer",
            rtol=rtol,
            atol=atol,
            dense_step_s=dense_step_s,
            events=impact_evs,
            method=method,
            save_dense=save_dense,
        )
        # If an impact guard terminated early during the wait arc, return directly
        if seg1.t_events and any(len(te) > 0 for te in seg1.t_events):
            return seg1, seg1.final_jd, seg1.final_r, seg1.final_v
        jd_start2 = seg1.final_jd
        r_start2 = seg1.final_r
        v_start2 = seg1.final_v
        m_start2 = seg1.final_mass
        dt_rem_s = max(1.0, t_max_s - (jd_start2 - jd_tli) * SECONDS_PER_DAY)
    else:
        seg1 = None
        jd_start2 = jd_tli
        r_start2 = r0
        v_start2 = v0
        m_start2 = mass0
        dt_rem_s = t_max_s

    def perilune_event(t_s: float, y: np.ndarray) -> float:
        rm, vm = prop.fm.ephem.moon_geocentric_state(jd_start2 + t_s / SECONDS_PER_DAY)
        return float(np.dot(y[:3] - rm, y[3:6] - vm))

    perilune_event.terminal = True
    perilune_event.direction = 1.0

    impact_evs2 = make_impact_events(prop.fm.ephem, jd_start2)
    seg2 = prop.propagate(
        jd_start2,
        r_start2,
        v_start2,
        dt_rem_s,
        mass_kg=m_start2,
        phase="translunar_transfer",
        rtol=rtol,
        atol=atol,
        dense_step_s=dense_step_s,
        events=[perilune_event, *impact_evs2],
        method=method,
        save_dense=save_dense,
    )
    if seg1 is not None:
        seg = PropagationSegment(
            phase=seg2.phase,
            jd_tdb=np.concatenate((seg1.jd_tdb[:-1], seg2.jd_tdb)),
            r_km=np.vstack((seg1.r_km[:-1], seg2.r_km)),
            v_kms=np.vstack((seg1.v_kms[:-1], seg2.v_kms)),
            mass_kg=np.concatenate((seg1.mass_kg[:-1], seg2.mass_kg)),
            t_events=seg2.t_events,
            y_events=seg2.y_events,
        )
    else:
        seg = seg2
    if seg2.t_events and len(seg2.t_events[0]) > 0:
        return seg, seg.final_jd, seg.final_r, seg.final_v

    t_rel_d = seg.jd_tdb - jd_tli
    valid_idx = np.where(t_rel_d >= min_days)[0]
    if len(valid_idx) == 0:
        valid_idx = np.arange(len(seg.jd_tdb))
    best_i = int(valid_idx[0])
    best_d = 1e18
    for idx in valid_idx:
        rm = prop.fm.ephem.moon_geocentric_pos(float(seg.jd_tdb[idx]))
        d = float(np.linalg.norm(seg.r_km[idx] - rm))
        if d < best_d:
            best_d = d
            best_i = int(idx)
    return seg, float(seg.jd_tdb[best_i]), seg.r_km[best_i].copy(), seg.v_kms[best_i].copy()


def _perigee_state_from_vp(
    rp_km: float,
    vp_kms: float,
    inc_deg: float,
    raan_deg: float,
    argp_deg: float,
    mu: float = GM_EARTH,
) -> tuple[np.ndarray, np.ndarray, float, float]:
    """Build inertial perigee (r0, v0) directly from (rp, vp, inc, raan, argp).

    Handles elliptic (e < 1), parabolic (e = 1), and hyperbolic (e > 1) transfers smoothly.
    """
    inc = math.radians(inc_deg)
    raan = math.radians(raan_deg % 360.0)
    argp = math.radians(argp_deg % 360.0)
    co, so = math.cos(raan), math.sin(raan)
    cw, sw = math.cos(argp), math.sin(argp)
    ci, si = math.cos(inc), math.sin(inc)

    p_hat = np.array([
        co * cw - so * sw * ci,
        so * cw + co * sw * ci,
        sw * si,
    ], dtype=float)
    q_hat = np.array([
        -co * sw - so * cw * ci,
        -so * sw + co * cw * ci,
        cw * si,
    ], dtype=float)

    inv_a = 2.0 / rp_km - (vp_kms * vp_kms) / mu
    a_km = math.inf if abs(inv_a) < 1e-12 else 1.0 / inv_a
    ecc = 1.0 - rp_km * inv_a
    return rp_km * p_hat, vp_kms * q_hat, a_km, ecc


def shoot_direct_lunar_arrival(
    prop: HPOPPropagator,
    jd_tli: float,
    hp_earth_km: float,
    inc_earth_deg: float,
    tof_days: float,
    target_hp_moon_km: float,
    target_inc_moon_deg: float,
    mass_kg: float,
    target_argp_moon_deg: float | None = None,
) -> dict:
    """Two-stage solver (fast warm-start -> full-HPOP polish) hitting lunar perilune targets."""
    fast_prop = _make_fast_propagator(prop)
    cands = _build_transfer_candidates(prop, jd_tli, hp_earth_km, inc_earth_deg, tof_days)
    rp_e = R_EARTH + hp_earth_km

    best_inc_e = cands[0][0]
    best_x = np.array([cands[0][1], cands[0][2], cands[0][3]])
    best_cost = 1e18

    # Stage 1A: Aim smoothly at Moon's 3D position at jd_arr on both nodal branches (only 2 fast evals + 10-eval 3D polish!)
    jd_arr_nom = jd_tli + tof_days
    rm_nom = fast_prop.fm.ephem.moon_geocentric_pos(jd_arr_nom)
    dt_nom = tof_days * SECONDS_PER_DAY

    best_inc_e = cands[0][0]
    best_x = np.array([cands[0][1], cands[0][2], cands[0][3]])
    best_dist = 1e18
    for inc_e, raan0, argp0, vp0 in cands:
        for dargp in (-4.0, 2.0):
            r0, v0, _, _ = _perigee_state_from_vp(rp_e, vp0, inc_e, raan0, argp0 + dargp, GM_EARTH)
            seg_t = fast_prop.propagate(jd_tli, r0, v0, dt_nom, mass_kg=mass_kg, rtol=1e-6, atol=1e-6, dense_step_s=14400.0, method="RK45")
            d_miss = float(np.linalg.norm(seg_t.final_r - rm_nom))
            if d_miss < best_dist:
                best_dist = d_miss
                best_inc_e = inc_e
                best_x = np.array([raan0, (argp0 + dargp) % 360.0, vp0])

    # Smooth 3D Cartesian Moon-center hit in fast_prop (inclination-aware aim offset)
    inc_m_rad = math.radians(target_inc_moon_deg)
    aim_off = np.array([3500.0 * math.cos(inc_m_rad), 0.0, 3500.0 * math.sin(inc_m_rad)])
    v_circ_e = math.sqrt(GM_EARTH / rp_e)

    def hit_moon_res(x: np.ndarray) -> np.ndarray:
        raan_v, argp_v, vp_v = x
        if vp_v < v_circ_e:
            return np.array([1e4, 1e4, 1e4])
        r0, v0, _, _ = _perigee_state_from_vp(rp_e, vp_v, best_inc_e, raan_v, argp_v, GM_EARTH)
        seg_t = fast_prop.propagate(jd_tli, r0, v0, dt_nom, mass_kg=mass_kg, rtol=1e-6, atol=1e-6, dense_step_s=14400.0, method="RK45")
        return (seg_t.final_r - (rm_nom + aim_off)) / 1000.0

    sol_hit = least_squares(hit_moon_res, best_x, diff_step=1e-3, ftol=1e-4, xtol=1e-4, max_nfev=20)
    best_x = sol_hit.x

    def make_residuals(p_obj: HPOPPropagator, rtol: float, method: str):
        def residuals(x: np.ndarray) -> np.ndarray:
            raan_val, argp_val, vp_val = x
            if vp_val < v_circ_e:
                return np.array([1e4, 1e4, 1e4])
            r0, v0, _, _ = _perigee_state_from_vp(rp_e, vp_val, best_inc_e, raan_val, argp_val, GM_EARTH)
            _, jd_p, rp_vec, vp_vec = propagate_to_perilune(
                p_obj, jd_tli, r0, v0, mass_kg, max_days=tof_days + 0.9,
                rtol=rtol, atol=rtol, dense_step_s=3600.0, method=method, save_dense=False,
            )
            rm, vm = p_obj.fm.ephem.moon_geocentric_state(jd_p)
            r_lci = rp_vec - rm
            v_lci = vp_vec - vm
            hp_m = float(np.linalg.norm(r_lci)) - R_MOON
            coe_m = rv_to_coe(r_lci, v_lci, GM_MOON)
            if target_argp_moon_deg is not None:
                third_err = (((coe_m["argp_deg"] - target_argp_moon_deg + 180.0) % 360.0) - 180.0) / 5.0
            else:
                third_err = ((jd_p - jd_tli) - tof_days) * 24.0 / 12.0
            return np.array([
                (hp_m - target_hp_moon_km) / 25.0,
                (coe_m["inc_deg"] - target_inc_moon_deg) / 0.5,
                third_err,
            ])
        return residuals

    sol_fast = least_squares(
        make_residuals(fast_prop, 1e-7, "RK45"), best_x,
        x_scale=[1.0, 1.0, 0.01], diff_step=1e-4, ftol=1e-5, xtol=1e-6, max_nfev=25,
    )
    sol = least_squares(
        make_residuals(prop, 1e-8, "RK45"), sol_fast.x,
        x_scale=[1.0, 1.0, 0.01], diff_step=1e-4, ftol=1e-4, xtol=1e-5, max_nfev=20,
    )

    raan_f, argp_f, vp_f = sol.x
    r0_f, v0_f, a_f, e_f = _perigee_state_from_vp(rp_e, vp_f, best_inc_e, raan_f, argp_f, GM_EARTH)

    _, jd_p, rp_vec, vp_vec = propagate_to_perilune(
        prop, jd_tli, r0_f, v0_f, mass_kg, max_days=tof_days + 2.5, rtol=1e-10, atol=1e-10
    )
    rm, vm = prop.fm.ephem.moon_geocentric_state(jd_p)
    hp_m_chk = float(np.linalg.norm(rp_vec - rm)) - R_MOON
    coe_chk = rv_to_coe(rp_vec - rm, vp_vec - vm, GM_MOON)
    tcm_dv_vnb = np.zeros(3)
    tcm_dt_s = 0.35 * (jd_p - jd_tli) * SECONDS_PER_DAY
    need_polish = abs(hp_m_chk - target_hp_moon_km) > 5.0 or abs(coe_chk["inc_deg"] - target_inc_moon_deg) > 0.4
    if target_argp_moon_deg is not None:
        d_om_chk = abs(((coe_chk["argp_deg"] - target_argp_moon_deg + 180.0) % 360.0) - 180.0)
        if d_om_chk > 4.0:
            need_polish = True

    if need_polish:
        seg_pre = prop.propagate(jd_tli, r0_f, v0_f, tcm_dt_s, mass_kg=mass_kg, rtol=1e-9, atol=1e-9, dense_step_s=3600.0)
        jd_tcm = seg_pre.final_jd
        r_tcm = seg_pre.final_r
        v_tcm = seg_pre.final_v
        rot_tcm = vnb_frame(r_tcm, v_tcm)

        def tcm_res(dv_vnb: np.ndarray) -> np.ndarray:
            v_post = v_tcm + rot_tcm @ dv_vnb
            _, jd_p2, rp2, vp2 = propagate_to_perilune(
                prop, jd_tcm, r_tcm, v_post, mass_kg, max_days=tof_days + 0.9, min_days=0.5,
                rtol=1e-8, atol=1e-8, method="RK45", save_dense=False,
            )
            rm2, vm2 = prop.fm.ephem.moon_geocentric_state(jd_p2)
            r_l2 = rp2 - rm2
            v_l2 = vp2 - vm2
            hp2 = float(np.linalg.norm(r_l2)) - R_MOON
            c2 = rv_to_coe(r_l2, v_l2, GM_MOON)
            if target_argp_moon_deg is not None:
                e3 = (((c2["argp_deg"] - target_argp_moon_deg + 180.0) % 360.0) - 180.0) / 1.0
            else:
                e3 = float(np.linalg.norm(dv_vnb)) * 5.0
            return np.array([
                (hp2 - target_hp_moon_km) / 2.0,
                (c2["inc_deg"] - target_inc_moon_deg) / 0.1,
                e3,
            ])

        sol_tcm = least_squares(tcm_res, np.zeros(3), bounds=(-0.25, 0.25), x_scale=0.01, diff_step=1e-5, ftol=1e-6, xtol=1e-6, max_nfev=20)
        tcm_dv_vnb = sol_tcm.x
        tcm_ok = bool(float(np.linalg.norm(sol_tcm.fun)) < 1.0)
    else:
        tcm_ok = True

    return {
        "inc_e_deg": best_inc_e,
        "raan_e_deg": raan_f % 360.0,
        "argp_e_deg": argp_f % 360.0,
        "vp_kms": float(vp_f),
        "a_e_km": float(a_f),
        "e_e": float(e_f),
        "r0_km": r0_f,
        "v0_kms": v0_f,
        "tcm_dt_s": float(tcm_dt_s),
        "tcm_dv_vnb_kms": tcm_dv_vnb,
        "converged": bool((float(np.linalg.norm(sol.fun)) < 1.0) and tcm_ok),
    }


def shoot_free_return(
    prop: HPOPPropagator,
    jd_tli: float,
    hp_earth_km: float,
    inc_earth_deg: float,
    target_hp_moon_km: float = 12000.0,
    target_hp_return_km: float = 80.0,
    mass_kg: float = 2450.0,
) -> dict:
    """Two-stage solver for CE-5T1 free-return figure-8 trajectory."""
    fast_prop = _make_fast_propagator(prop)
    cands = _build_transfer_candidates(prop, jd_tli, hp_earth_km, inc_earth_deg, 3.8)
    rp_e = R_EARTH + hp_earth_km
    impact_evs = make_impact_events(prop.fm.ephem, jd_tli)

    v_circ_e = math.sqrt(GM_EARTH / rp_e)

    def eval_free_return(p_obj: HPOPPropagator, inc_val: float, raan_d: float, argp_d: float, vp_k: float, rtol: float, method: str) -> tuple[float, float, float, float]:
        if vp_k < v_circ_e:
            return 1e6, 1e6, 0.0, 0.0
        r0, v0, _, _ = _perigee_state_from_vp(rp_e, vp_k, inc_val, raan_d, argp_d, GM_EARTH)

        def return_perigee_ev(t_s: float, y: np.ndarray) -> float:
            return float(np.dot(y[:3], y[3:6]))

        return_perigee_ev.terminal = False
        return_perigee_ev.direction = 1.0

        seg = p_obj.propagate(
            jd_tli, r0, v0, 10.5 * SECONDS_PER_DAY,
            mass_kg=mass_kg, phase="fr_eval", rtol=rtol, atol=rtol,
            dense_step_s=1800.0, events=[return_perigee_ev, *impact_evs], method=method, save_dense=False,
        )
        moon_dists = np.empty(len(seg.jd_tdb))
        for i in range(len(seg.jd_tdb)):
            rm = p_obj.fm.ephem.moon_geocentric_pos(float(seg.jd_tdb[i]))
            moon_dists[i] = float(np.linalg.norm(seg.r_km[i] - rm))
        idx_m = int(np.argmin(moon_dists))
        hp_m_min = moon_dists[idx_m] - R_MOON
        t_flyby_d = float(seg.jd_tdb[idx_m] - jd_tli)

        # Find Earth return perigee from event (t > 5.5 days) or dense array
        hp_e_ret = None
        t_ret_d = float(seg.jd_tdb[-1] - jd_tli)
        if seg.t_events and len(seg.t_events[0]) > 0:
            for t_ev, y_ev in zip(seg.t_events[0], seg.y_events[0]):
                if t_ev > 5.5 * SECONDS_PER_DAY and float(np.linalg.norm(y_ev[:3])) < 80000.0:
                    hp_e_ret = float(np.linalg.norm(y_ev[:3])) - R_EARTH
                    t_ret_d = float(t_ev) / SECONDS_PER_DAY
                    break
        if hp_e_ret is None:
            # If Earth impact guard fired while plunging inward (dot(r, v) < 0), use smooth analytical vacuum perigee
            if (
                (seg.final_jd - jd_tli) > 5.0
                and float(np.dot(seg.final_r, seg.final_v)) < 0.0
                and float(np.linalg.norm(seg.final_r)) < 80000.0
            ):
                coe_imp = rv_to_coe(seg.final_r, seg.final_v, GM_EARTH)
                hp_e_ret = float(coe_imp["rp_km"]) - R_EARTH
                t_ret_d = float(seg.final_jd - jd_tli)
            else:
                mask_ret = (seg.jd_tdb - jd_tli) > 5.0
                if np.any(mask_ret):
                    r_ret = np.linalg.norm(seg.r_km[mask_ret], axis=1)
                    idx_r = int(np.argmin(r_ret))
                    hp_e_ret = float(r_ret[idx_r]) - R_EARTH
                    t_ret_d = float(seg.jd_tdb[mask_ret][idx_r] - jd_tli)
                else:
                    hp_e_ret = float(np.linalg.norm(seg.final_r)) - R_EARTH
        return hp_m_min, hp_e_ret, t_flyby_d, t_ret_d

    best_inc_saved = cands[0][0]
    best_x = np.array([cands[0][1], cands[0][2], cands[0][3]])
    best_cost = 1e18

    for inc_e, raan0, argp0, vp0 in cands:
        for draan in (-5.0, 0.0, 5.0):
            for dargp in (-6.0, 0.0):
                for dvp in (-0.012, 0.010):
                    ra_t = (raan0 + draan) % 360.0
                    ar_t = (argp0 + dargp) % 360.0
                    vp_t = vp0 + dvp
                    hp_m, hp_ret, _, _ = eval_free_return(fast_prop, inc_e, ra_t, ar_t, vp_t, rtol=1e-6, method="RK45")
                    cost = ((hp_m - target_hp_moon_km) / 500.0) ** 2 + ((hp_ret - target_hp_return_km) / 1000.0) ** 2
                    if cost < best_cost:
                        best_cost = cost
                        best_x = np.array([ra_t, ar_t, vp_t])
                        best_inc_saved = inc_e

    def make_res(p_obj: HPOPPropagator, rtol: float, method: str):
        def res(x: np.ndarray) -> np.ndarray:
            hp_m, hp_ret, _, t_ret = eval_free_return(p_obj, best_inc_saved, x[0], x[1], x[2], rtol=rtol, method=method)
            return np.array([
                (hp_m - target_hp_moon_km) / 100.0,
                (hp_ret - target_hp_return_km) / 20.0,
                (t_ret - 8.2) / 1.0,
            ])
        return res

    sol_fast = least_squares(
        make_res(fast_prop, 1e-7, "RK45"), best_x,
        x_scale=[1.0, 1.0, 0.01], diff_step=1e-4, ftol=1e-6, xtol=1e-6, max_nfev=25,
    )
    sol = least_squares(
        make_res(prop, 1e-8, "RK45"), sol_fast.x,
        x_scale=[1.0, 1.0, 0.01], diff_step=1e-4, ftol=1e-5, xtol=1e-5, max_nfev=20,
    )

    raan_f, argp_f, vp_f = sol.x
    r0_f, v0_f, a_f, e_f = _perigee_state_from_vp(rp_e, vp_f, best_inc_saved, raan_f, argp_f, GM_EARTH)
    return {
        "inc_e_deg": best_inc_saved,
        "raan_e_deg": raan_f % 360.0,
        "argp_e_deg": argp_f % 360.0,
        "vp_kms": float(vp_f),
        "a_e_km": float(a_f),
        "e_e": float(e_f),
        "r0_km": r0_f,
        "v0_kms": v0_f,
        "converged": bool(float(np.linalg.norm(sol.fun)) < 1.0),
    }


def shoot_two_point_transfer(
    prop: HPOPPropagator,
    jd0: float,
    r0: np.ndarray,
    v0_guess: np.ndarray,
    jd_target: float,
    r_target: np.ndarray,
    mass_kg: float,
) -> tuple[np.ndarray, np.ndarray, float]:
    """Two-stage 3-DOF transfer shooting hitting r_target at jd_target."""
    fast_prop = _make_fast_propagator(prop)
    dt_sec = (jd_target - jd0) * SECONDS_PER_DAY
    impact_evs = make_impact_events(prop.fm.ephem, jd0)

    def res_fast(dv: np.ndarray) -> np.ndarray:
        seg = fast_prop.propagate(
            jd0, r0, v0_guess + dv, dt_sec, mass_kg=mass_kg, phase="shoot_2pt_fast",
            rtol=1e-7, atol=1e-7, dense_step_s=7200.0, events=impact_evs, method="RK45", save_dense=False,
        )
        return (seg.final_r - r_target) / 10.0

    sol_fast = least_squares(res_fast, np.zeros(3), bounds=(-2.5, 2.5), diff_step=1e-5, ftol=1e-6, xtol=1e-6, max_nfev=25)

    def res_full(dv: np.ndarray) -> np.ndarray:
        seg = prop.propagate(
            jd0, r0, v0_guess + dv, dt_sec, mass_kg=mass_kg, phase="shoot_2pt",
            rtol=1e-8, atol=1e-8, dense_step_s=7200.0, events=impact_evs, method="RK45", save_dense=False,
        )
        return (seg.final_r - r_target) / 10.0

    sol = least_squares(res_full, sol_fast.x, bounds=(-2.5, 2.5), diff_step=1e-5, ftol=1e-6, xtol=1e-6, max_nfev=15)
    v0_solved = v0_guess + sol.x
    seg_chk = prop.propagate(jd0, r0, v0_solved, dt_sec, mass_kg=mass_kg, phase="shoot_2pt_chk", rtol=1e-10, atol=1e-10, dense_step_s=7200.0)
    pos_err = float(np.linalg.norm(seg_chk.final_r - r_target))
    return v0_solved, seg_chk.final_v, pos_err


def shoot_targeted_finite_burn_transfer(
    prop: HPOPPropagator,
    jd_center: float,
    r_center: np.ndarray,
    v_center: np.ndarray,
    mass_kg: float,
    dv_imp_guess_iner: np.ndarray,
    jd_target: float,
    r_target: np.ndarray,
    thrust_n: float,
    isp_s: float,
    engine_name: str,
    prev_segment: PropagationSegment | None = None,
    phase: str = "finite_burn_transfer",
) -> tuple[PropagationSegment, ManeuverRecord, PropagationSegment | None, PropagationSegment, float]:
    """Solve exact finite-burn magnitude & direction centered at jd_center to arrive at r_target at jd_target."""
    from .constants import G0_KM_S2
    from .time_frames import jd_tdb_to_utc_iso

    ve = isp_s * G0_KM_S2
    mdot = thrust_n / (isp_s * 9.80665)
    dry_m = prop.fm.sc.dry_mass_kg
    max_prop_s = max(0.5, (mass_kg - dry_m - 1e-6) / mdot) if mass_kg > dry_m + 1e-6 else 0.5

    def eval_fb(
        dv_vec: np.ndarray,
        rtol: float = 1e-9,
        method: str = "DOP853",
        save_dense: bool = True,
    ) -> tuple[PropagationSegment, PropagationSegment, float, float, np.ndarray, np.ndarray]:
        dv_mag = float(np.linalg.norm(dv_vec))
        u_hat = dv_vec / dv_mag if dv_mag > 1e-12 else np.array([1.0, 0.0, 0.0])
        m_prop = mass_kg * (1.0 - math.exp(-dv_mag / ve))
        t_burn = min(max(0.5, m_prop / mdot), max_prop_s)
        seg_back = prop.propagate(
            jd_center, r_center, v_center, -0.5 * t_burn, mass_kg=mass_kg, phase="back_fb",
            rtol=rtol, atol=rtol, dense_step_s=max(30.0, t_burn / 4.0), method=method, save_dense=save_dense,
        )
        jd_ign, r_ign, v_ign = seg_back.final_jd, seg_back.final_r, seg_back.final_v
        seg_burn = prop.propagate_finite_burn(
            jd_ign, r_ign, v_ign, mass_kg, thrust_n, isp_s, t_burn,
            attitude_law="INERTIAL_VEC", dir_vec=u_hat, phase=phase,
            dry_mass_kg=dry_m,
            rtol=rtol, atol=rtol, dense_step_s=max(15.0, t_burn / 30.0), method=method,
        )
        dt_rem = (jd_target - seg_burn.final_jd) * SECONDS_PER_DAY
        ev_c = None if save_dense else make_impact_events(prop.fm.ephem, seg_burn.final_jd)
        seg_coast = prop.propagate(
            seg_burn.final_jd, seg_burn.final_r, seg_burn.final_v, dt_rem,
            mass_kg=seg_burn.final_mass, phase="post_fb_coast",
            rtol=rtol, atol=rtol, dense_step_s=3600.0, events=ev_c, method=method, save_dense=save_dense,
        )
        return seg_burn, seg_coast, t_burn, jd_ign, r_ign, v_ign

    def res(dv_vec: np.ndarray) -> np.ndarray:
        _, seg_c, _, _, _, _ = eval_fb(dv_vec, rtol=1e-8, method="RK45", save_dense=False)
        return (seg_c.final_r - r_target) / 10.0

    sol = least_squares(res, dv_imp_guess_iner, bounds=(-2.5, 2.5), diff_step=1e-5, ftol=1e-6, xtol=1e-6, max_nfev=15)
    seg_burn, seg_coast, t_burn, jd_ign, r_ign, v_ign = eval_fb(sol.x, rtol=1e-11, method="DOP853", save_dense=True)
    pos_err = float(np.linalg.norm(seg_coast.final_r - r_target))
    m_after = seg_burn.final_mass
    dv_actual_ms = isp_s * 9.80665 * math.log(mass_kg / m_after)

    rec = ManeuverRecord(
        name=phase,
        jd_tdb=jd_center,
        epoch_utc=jd_tdb_to_utc_iso(jd_center),
        frame="INERTIAL_VEC",
        dv_vec_kms=sol.x,
        dv_mag_ms=dv_actual_ms,
        mass_before_kg=mass_kg,
        mass_after_kg=m_after,
        r_km=r_center.copy(),
        v_before_kms=v_ign.copy(),
        v_after_kms=seg_burn.final_v.copy(),
        engine_name=engine_name,
        thrust_n=thrust_n,
        isp_s=isp_s,
        attitude_law="INERTIAL_VEC",
        ignition_utc=jd_tdb_to_utc_iso(jd_ign),
        cutoff_utc=jd_tdb_to_utc_iso(seg_burn.final_jd),
        burn_duration_s=t_burn,
        propellant_used_kg=mass_kg - m_after,
        gravity_loss_ms=dv_actual_ms - float(np.linalg.norm(dv_imp_guess_iner)) * 1000.0,
    )
    trimmed_prev = trim_segment_before_epoch(prev_segment, jd_ign, r_ign, v_ign, mass_kg) if prev_segment is not None else None
    return seg_burn, rec, trimmed_prev, seg_coast, pos_err


def solve_l2_halo_orbit(
    prop: HPOPPropagator,
    jd_hoi: float,
    az_km: float = 13000.0,
    southern: bool = True,
    mass_kg: float = 448.7,
) -> tuple[np.ndarray, np.ndarray, float]:
    """Differentially correct an Earth-Moon L2 Halo state in full DE440s HPOP."""
    fast_prop = _make_fast_propagator(prop)
    rm, vm = prop.fm.ephem.moon_geocentric_state(jd_hoi)
    d_em = float(np.linalg.norm(rm))
    d_dot = float(np.dot(rm, vm)) / d_em
    l2_dist = 0.167833 * d_em
    h_m = np.cross(rm, vm)
    omega = float(np.linalg.norm(h_m)) / (d_em * d_em)

    x_hat = rm / d_em
    z_hat = h_m / float(np.linalg.norm(h_m))
    y_hat = np.cross(z_hat, x_hat)
    rot_t = np.column_stack((x_hat, y_hat, z_hat))

    ax_guess = 0.42 * l2_dist
    z_sign = -1.0 if southern else 1.0
    r_syn_0 = np.array([d_em + l2_dist - 0.55 * ax_guess, 0.0, z_sign * az_km])
    vy_syn_0 = 0.245 * d_em * omega

    def syn_to_iner(r_syn: np.ndarray, vy_syn: float) -> tuple[np.ndarray, np.ndarray]:
        r_i = rot_t @ r_syn
        v_syn_i = rot_t @ np.array([(d_dot / d_em) * float(r_syn[0]), vy_syn, (d_dot / d_em) * float(r_syn[2])])
        v_i = v_syn_i + np.cross(omega * z_hat, r_i)
        return r_i, v_i

    z_syn_fixed = z_sign * az_km

    def make_res(p_obj: HPOPPropagator, rtol: float, method: str):
        t_wait_s = 4.5 * SECONDS_PER_DAY
        t_rem_s = 6.0 * SECONDS_PER_DAY

        def half_period_residual(x_vars: np.ndarray) -> np.ndarray:
            rx_syn, vy_syn = x_vars
            r0, v0 = syn_to_iner(np.array([rx_syn, 0.0, z_syn_fixed]), vy_syn)
            seg1 = p_obj.propagate(
                jd_hoi, r0, v0, t_wait_s,
                mass_kg=mass_kg, phase="halo_wait", rtol=rtol, atol=rtol,
                dense_step_s=3600.0, events=None, method=method, save_dense=False,
            )
            jd_start2 = seg1.final_jd

            def xz_crossing(t_s: float, y: np.ndarray) -> float:
                jd_c = jd_start2 + t_s / SECONDS_PER_DAY
                rm_c, vm_c = p_obj.fm.ephem.moon_geocentric_state(jd_c)
                rs = eme2000_to_synodic(y[:3], rm_c, vm_c, center="earth")
                return float(rs[1])

            xz_crossing.terminal = True
            xz_crossing.direction = -1.0

            seg = p_obj.propagate(
                jd_start2, seg1.final_r, seg1.final_v, t_rem_s,
                mass_kg=mass_kg, phase="halo_half", rtol=rtol, atol=rtol,
                dense_step_s=3600.0, events=[xz_crossing], method=method, save_dense=False,
            )
            jd_f = seg.final_jd
            rm_f, vm_f = p_obj.fm.ephem.moon_geocentric_state(jd_f)
            d_f = float(np.linalg.norm(rm_f))
            d_dot_f = float(np.dot(rm_f, vm_f)) / d_f
            xf = rm_f / d_f
            hm_f = np.cross(rm_f, vm_f)
            zf = hm_f / float(np.linalg.norm(hm_f))
            yf = np.cross(zf, xf)
            rot_f = np.vstack((xf, yf, zf))
            omega_f = float(np.linalg.norm(hm_f)) / (d_f * d_f)
            v_rel_f = seg.final_v - np.cross(omega_f * zf, seg.final_r)
            v_syn_f = rot_f @ v_rel_f
            r_syn_f = rot_f @ seg.final_r
            v_puls_x = float(v_syn_f[0]) - (d_dot_f / d_f) * float(r_syn_f[0])
            v_puls_z = float(v_syn_f[2]) - (d_dot_f / d_f) * float(r_syn_f[2])
            return np.array([
                v_puls_x * 100.0,
                v_puls_z * 100.0,
                abs(float(r_syn_f[1])) / 100.0,
                max(0.0, (1.16 * d_f - float(r_syn_f[0])) / 500.0),
            ])
        return half_period_residual

    bounds_halo = (
        [d_em + 0.105 * d_em, 0.12 * d_em * omega],
        [d_em + 0.165 * d_em, 0.45 * d_em * omega],
    )
    res_fast_fn = make_res(fast_prop, 1e-7, "RK45")
    x0 = np.array([d_em + 0.135 * d_em, 0.25 * d_em * omega])
    best_r_norm = 1e18
    for rx_f in (0.115, 0.135):
        for vy_f in (0.18, 0.25, 0.33):
            cand = np.array([d_em * (1.0 + rx_f), vy_f * d_em * omega])
            rn = float(np.linalg.norm(res_fast_fn(cand)))
            if rn < best_r_norm:
                best_r_norm = rn
                x0 = cand
    sol_fast = least_squares(
        res_fast_fn, x0,
        bounds=bounds_halo, x_scale=[1000.0, 0.01], diff_step=1e-4, ftol=1e-6, xtol=1e-6, max_nfev=20,
    )
    sol = least_squares(
        make_res(prop, 1e-8, "RK45"), sol_fast.x,
        bounds=bounds_halo, x_scale=[1000.0, 0.01], diff_step=1e-4, ftol=1e-6, xtol=1e-6, max_nfev=20,
    )
    r_hoi, v_hoi = syn_to_iner(np.array([sol.x[0], 0.0, z_syn_fixed]), sol.x[1])
    return r_hoi, v_hoi, float(np.linalg.norm(sol.fun))


def solve_lunar_dro_state(
    prop: HPOPPropagator,
    jd_insert: float,
    dro_radius_km: float = 70000.0,
    mass_kg: float = 550.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute a bounded lunar Distant Retrograde Orbit (DRO) initial state in full DE440s HPOP."""
    fast_prop = _make_fast_propagator(prop)
    rm, vm = prop.fm.ephem.moon_geocentric_state(jd_insert)
    d_em = float(np.linalg.norm(rm))
    h_m = np.cross(rm, vm)
    omega = float(np.linalg.norm(h_m)) / (d_em * d_em)
    x_hat = rm / d_em
    z_hat = h_m / float(np.linalg.norm(h_m))
    y_hat = np.cross(z_hat, x_hat)
    rot_t = np.column_stack((x_hat, y_hat, z_hat))

    v_rot_guess = -math.sqrt(GM_MOON / dro_radius_km) - 1.15 * omega * dro_radius_km

    def dro_syn_to_iner(vy_rot: float) -> tuple[np.ndarray, np.ndarray]:
        r_rel_syn = np.array([dro_radius_km, 0.0, 0.0])
        r_rel_i = rot_t @ r_rel_syn
        r_sc = rm + r_rel_i
        v_syn_i = rot_t @ np.array([0.0, vy_rot, 0.0])
        v_sc = vm + v_syn_i + np.cross(omega * z_hat, r_rel_i)
        return r_sc, v_sc

    def make_res(p_obj: HPOPPropagator, rtol: float, method: str):
        def dro_res(x: np.ndarray) -> np.ndarray:
            r0, v0 = dro_syn_to_iner(float(x[0]))
            seg = p_obj.propagate(
                jd_insert, r0, v0, 14.5 * SECONDS_PER_DAY,
                mass_kg=mass_kg, phase="dro_tune", rtol=rtol, atol=rtol, dense_step_s=14400.0, method=method,
            )
            errs = []
            for i in range(len(seg.jd_tdb)):
                rm_i = p_obj.fm.ephem.moon_geocentric_pos(float(seg.jd_tdb[i]))
                d_i = float(np.linalg.norm(seg.r_km[i] - rm_i))
                errs.append((d_i - dro_radius_km) / 10000.0)
            return np.asarray(errs)
        return dro_res

    sol_fast = least_squares(make_res(fast_prop, 1e-7, "RK45"), np.array([v_rot_guess]), diff_step=1e-4, ftol=1e-5, xtol=1e-5, max_nfev=15)
    sol = least_squares(make_res(prop, 1e-8, "RK45"), sol_fast.x, diff_step=1e-4, ftol=1e-6, xtol=1e-6, max_nfev=20)
    return dro_syn_to_iner(float(sol.x[0]))
