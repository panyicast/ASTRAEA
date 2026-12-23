"""Artemis I (DRO round-trip) and Artemis II (crewed lunar free-return) full-lifecycle HPOP reconstructions.

All spacecraft engineering parameters, propulsion specifications, and flight milestones are
sourced from official NASA/ESA publications and flight telemetry:
  - Artemis I: NASA AAS 20-649 / AAS 23-363 / AAS 23-129 (Copernicus reference trajectory & flight ops)
  - Artemis II: NASA Artemis II Overview Timeline & April 2026 flight telemetry (CM-003 Integrity + ESM-2)
"""

from __future__ import annotations

import math
import pathlib
from typing import Any

import numpy as np
from scipy.optimize import least_squares

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from .constants import G0_KM_S2, GM_EARTH, GM_MOON, R_EARTH, R_MOON, SECONDS_PER_DAY
from .elements import coe_to_rv, rv_to_coe
from .ephemeris import DE440Ephemeris
from .forces import ForceModelConfig, HPOPForceModel, SpacecraftConfig
from .gravity import SphericalHarmonicsGravity
from .missions import MissionResult
from .propagator import (
    HPOPPropagator,
    ManeuverRecord,
    PropagationSegment,
    trim_segment_before_epoch,
)
from .targeting import (
    _make_fast_propagator,
    propagate_to_perilune,
    shoot_direct_lunar_arrival,
    shoot_free_return,
    shoot_two_point_transfer,
    solve_lunar_dro_state,
)
from .time_frames import eme2000_to_synodic, jd_tdb_to_utc_iso, utc_to_jd_tdb


# ---------------------------------------------------------------------------
# Engineering Specifications (NASA / ESA Orion MPCV + SLS ICPS)
# ---------------------------------------------------------------------------

ORION_ARTEMIS1_SC = SpacecraftConfig(
    mass_kg=26520.0,        # CM-002 + ESM-1 + Stage Adapter wet mass at ICPS separation
    dry_mass_kg=17500.0,    # Dry CM + ESM (propellant load ~8,600 kg MON-3/MMH)
    area_m2=35.0,           # Engineering estimate with 4 X-wing solar arrays deployed
    cr=1.3,                 # Engineering estimate
    cd=2.2,                 # Engineering estimate
    isp_s=316.0,            # OMS-E (AJ10-190) vacuum Isp
    main_thrust_n=26689.0,  # OMS-E (6,000 lbf)
    tcm_thrust_n=3920.0,    # 8 x R-4D-11 AUX thrusters (880 lbf)
    tcm_isp_s=312.0,        # R-4D-11 vacuum Isp
    engine_name="Orion ESM OMS-E (AJ10-190, 26.7 kN)",
)

ORION_ARTEMIS2_SC = SpacecraftConfig(
    mass_kg=26308.0,        # CM-003 Integrity + ESM-2 wet mass (~58,000 lbs) in HEO
    dry_mass_kg=17500.0,    # Dry CM + ESM (propellant load ~8,600 kg MON-3/MMH)
    area_m2=35.0,           # Engineering estimate with 4 X-wing solar arrays deployed
    cr=1.3,                 # Engineering estimate
    cd=2.2,                 # Engineering estimate
    isp_s=316.0,            # OMS-E (AJ10-190) vacuum Isp
    main_thrust_n=26689.0,  # OMS-E (6,000 lbf)
    tcm_thrust_n=3920.0,    # 8 x R-4D-11 AUX thrusters (880 lbf)
    tcm_isp_s=312.0,        # R-4D-11 vacuum Isp
    engine_name="Orion ESM OMS-E (AJ10-190, 26.7 kN)",
)

ICPS_RL10_THRUST_N = 110094.0   # Aerojet Rocketdyne RL10B-2 (24,750 lbf)
ICPS_RL10_ISP_S = 465.5         # LH2/LOX vacuum Isp
ICPS_STACK_MASS_KG = 54800.0    # ICPS wet (~28,280 kg) + Orion (26,520 kg) pre-TLI
EI_ALT_KM = 121.92              # 400,000 ft standard NASA Earth Entry Interface


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _make_ei_event(ei_alt_km: float = EI_ALT_KM, min_t_s: float = 60.0):
    del min_t_s  # kept for signature compatibility; smooth callback avoids step jumps
    r_ei = R_EARTH + ei_alt_km

    def ei_event(t_s: float, y: np.ndarray) -> float:
        del t_s
        return float(np.linalg.norm(y[:3]) - r_ei)

    ei_event.terminal = True
    ei_event.direction = -1.0
    return ei_event


def _make_earth_perigee_event(min_t_s: float = 1.0 * SECONDS_PER_DAY):
    del min_t_s  # filter returned events after propagation so root finder stays smooth

    def ret_peri(t_s: float, y: np.ndarray) -> float:
        del t_s
        return float(np.dot(y[:3], y[3:6]))

    ret_peri.terminal = False
    ret_peri.direction = 1.0
    return ret_peri


def _compute_ei_metrics(r_km: np.ndarray, v_kms: np.ndarray) -> tuple[float, float, float]:
    r_norm = float(np.linalg.norm(r_km))
    v_norm = float(np.linalg.norm(v_kms))
    alt_km = r_norm - R_EARTH
    sin_gamma = max(-1.0, min(1.0, float(np.dot(r_km, v_kms)) / max(r_norm * v_norm, 1e-12)))
    fpa_deg = math.degrees(math.asin(sin_gamma))
    return alt_km, v_norm, fpa_deg


def _make_centered_finite_burn(
    prop: HPOPPropagator,
    jd_center: float,
    r_center: np.ndarray,
    v_before: np.ndarray,
    dv_vec_iner: np.ndarray,
    mass_before_kg: float,
    thrust_n: float,
    isp_s: float,
    engine_name: str,
    phase: str,
    prev_segment: PropagationSegment | None = None,
) -> tuple[PropagationSegment, ManeuverRecord, PropagationSegment | None]:
    dv_mag = float(np.linalg.norm(dv_vec_iner))
    u_hat = dv_vec_iner / dv_mag if dv_mag > 1e-12 else np.array([1.0, 0.0, 0.0])
    ve = isp_s * G0_KM_S2
    mdot = thrust_n / (isp_s * 9.80665)
    m_prop = mass_before_kg * (1.0 - math.exp(-dv_mag / ve))
    t_burn = max(1.0, m_prop / mdot)

    seg_back = prop.propagate(
        jd_center, r_center, v_before, -0.5 * t_burn,
        mass_kg=mass_before_kg, phase="back_centered",
        rtol=1e-10, atol=1e-10, dense_step_s=max(30.0, t_burn / 4.0),
        method="DOP853", save_dense=False,
    )
    jd_ign, r_ign, v_ign = seg_back.final_jd, seg_back.final_r, seg_back.final_v
    seg_burn = prop.propagate_finite_burn(
        jd_ign, r_ign, v_ign, mass_before_kg, thrust_n, isp_s, t_burn,
        attitude_law="INERTIAL_VEC", dir_vec=u_hat, phase=phase,
        dry_mass_kg=prop.fm.sc.dry_mass_kg,
        rtol=1e-11, atol=1e-11, dense_step_s=max(10.0, t_burn / 30.0), method="DOP853",
    )
    m_after = seg_burn.final_mass
    dv_actual_ms = isp_s * 9.80665 * math.log(mass_before_kg / m_after)
    rec = ManeuverRecord(
        name=phase,
        jd_tdb=jd_center,
        epoch_utc=jd_tdb_to_utc_iso(jd_center),
        frame="INERTIAL_VEC",
        dv_vec_kms=dv_vec_iner.copy(),
        dv_mag_ms=dv_actual_ms,
        mass_before_kg=mass_before_kg,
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
        propellant_used_kg=mass_before_kg - m_after,
        gravity_loss_ms=dv_actual_ms - dv_mag * 1000.0,
    )
    trimmed_prev = (
        trim_segment_before_epoch(prev_segment, jd_ign, r_ign, v_ign, mass_before_kg)
        if prev_segment is not None
        else None
    )
    return seg_burn, rec, trimmed_prev


def _shoot_two_stage_finite_burn_transfer(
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
    dv_bound_kms: float = 0.8,
) -> tuple[PropagationSegment, ManeuverRecord, PropagationSegment | None, PropagationSegment, float]:
    """Two-stage (fast_prop -> full HPOP) 7D finite-burn transfer hitting r_target at jd_target to <1 km."""
    fast_prop = _make_fast_propagator(prop)
    ve = isp_s * G0_KM_S2
    mdot = thrust_n / (isp_s * 9.80665)

    def eval_fb(dv_vec: np.ndarray, p_obj: HPOPPropagator, rtol: float, method: str, save_dense: bool):
        dv_mag = float(np.linalg.norm(dv_vec))
        u_hat = dv_vec / dv_mag if dv_mag > 1e-12 else np.array([1.0, 0.0, 0.0])
        m_prop = mass_kg * (1.0 - math.exp(-dv_mag / ve))
        t_burn = min(max(0.5, m_prop / mdot), 0.4 * mass_kg / mdot)
        seg_back = p_obj.propagate(
            jd_center, r_center, v_center, -0.5 * t_burn, mass_kg=mass_kg, phase="back_fb",
            rtol=rtol, atol=rtol, dense_step_s=max(30.0, t_burn / 4.0), method=method, save_dense=False,
        )
        jd_ign, r_ign, v_ign = seg_back.final_jd, seg_back.final_r, seg_back.final_v
        seg_burn = p_obj.propagate_finite_burn(
            jd_ign, r_ign, v_ign, mass_kg, thrust_n, isp_s, t_burn,
            attitude_law="INERTIAL_VEC", dir_vec=u_hat, phase=phase,
            rtol=rtol, atol=rtol, dense_step_s=max(15.0, t_burn / 30.0), method=method,
        )
        dt_rem = (jd_target - seg_burn.final_jd) * SECONDS_PER_DAY
        seg_coast = p_obj.propagate(
            seg_burn.final_jd, seg_burn.final_r, seg_burn.final_v, dt_rem,
            mass_kg=seg_burn.final_mass, phase="post_fb_coast",
            rtol=rtol, atol=rtol, dense_step_s=1800.0, method=method, save_dense=save_dense,
        )
        return seg_burn, seg_coast, t_burn, jd_ign, r_ign, v_ign

    def make_res(p_obj: HPOPPropagator, rtol: float, method: str):
        def res(dv_vec: np.ndarray) -> np.ndarray:
            _, seg_c, _, _, _, _ = eval_fb(dv_vec, p_obj, rtol=rtol, method=method, save_dense=False)
            return (seg_c.final_r - r_target) / 10.0
        return res

    dv0 = np.clip(dv_imp_guess_iner, -dv_bound_kms + 0.01, dv_bound_kms - 0.01)
    sol_fast = least_squares(
        make_res(fast_prop, 1e-9, "RK45"), dv0,
        bounds=(-dv_bound_kms, dv_bound_kms), x_scale=0.001, diff_step=1e-6, ftol=1e-10, xtol=1e-10, max_nfev=80,
    )
    sol = least_squares(
        make_res(prop, 1e-10, "RK45"), sol_fast.x,
        bounds=(-dv_bound_kms, dv_bound_kms), x_scale=0.001, diff_step=1e-6, ftol=1e-10, xtol=1e-10, max_nfev=40,
    )
    seg_burn, seg_coast, t_burn, jd_ign, r_ign, v_ign = eval_fb(
        sol.x, prop, rtol=1e-11, method="DOP853", save_dense=True
    )
    pos_err = float(np.linalg.norm(seg_coast.final_r - r_target))
    m_after = seg_burn.final_mass
    dv_actual_ms = isp_s * 9.80665 * math.log(mass_kg / m_after)

    rec = ManeuverRecord(
        name=phase,
        jd_tdb=jd_center,
        epoch_utc=jd_tdb_to_utc_iso(jd_center),
        frame="INERTIAL_VEC",
        dv_vec_kms=sol.x.copy(),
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
    trimmed_prev = (
        trim_segment_before_epoch(prev_segment, jd_ign, r_ign, v_ign, mass_kg)
        if prev_segment is not None
        else None
    )
    return seg_burn, rec, trimmed_prev, seg_coast, pos_err


def _shoot_drd_to_perilune(
    prop: HPOPPropagator,
    jd_drd: float,
    r_drd: np.ndarray,
    v_drd: np.ndarray,
    mass_kg: float,
    jd_rpf_target: float,
    target_hp_moon_km: float,
    thrust_n: float,
    isp_s: float,
    engine_name: str,
    phase: str,
    prev_segment: PropagationSegment | None = None,
) -> tuple[PropagationSegment, ManeuverRecord, PropagationSegment | None, PropagationSegment, float]:
    ephem = prop.fm.ephem
    fast_prop = _make_fast_propagator(prop)
    tof_d = jd_rpf_target - jd_drd
    ve = isp_s * G0_KM_S2
    mdot = thrust_n / (isp_s * 9.80665)

    _, vm0 = ephem.moon_geocentric_state(jd_drd)
    v_rel0 = v_drd - vm0
    best_dv = -0.5 * v_rel0
    best_cost = 1e18
    for frac in (-0.85, -0.65, -0.45, -0.30, -0.15):
        dv_cand = frac * v_rel0
        _, jd_p, r_p, _ = propagate_to_perilune(
            fast_prop, jd_drd, r_drd, v_drd + dv_cand, mass_kg,
            max_days=tof_d + 2.5, min_days=1.5, rtol=1e-7, atol=1e-7, method="RK45", save_dense=False,
        )
        rm_p = ephem.moon_geocentric_pos(jd_p)
        hp_p = float(np.linalg.norm(r_p - rm_p)) - R_MOON
        cost = ((hp_p - target_hp_moon_km) / 500.0) ** 2 + ((jd_p - jd_rpf_target) * 24.0 / 12.0) ** 2
        if hp_p > 0.0 and cost < best_cost:
            best_cost = cost
            best_dv = dv_cand

    def eval_drd(dv_vec: np.ndarray, p_obj: HPOPPropagator, rtol: float, method: str, save_dense: bool):
        dv_mag = float(np.linalg.norm(dv_vec))
        u_hat = dv_vec / dv_mag if dv_mag > 1e-12 else np.array([1.0, 0.0, 0.0])
        m_prop = mass_kg * (1.0 - math.exp(-dv_mag / ve))
        t_burn = min(max(1.0, m_prop / mdot), 0.35 * mass_kg / mdot)
        seg_back = p_obj.propagate(
            jd_drd, r_drd, v_drd, -0.5 * t_burn,
            mass_kg=mass_kg, phase="back_drd",
            rtol=rtol, atol=rtol, dense_step_s=max(30.0, t_burn / 4.0),
            method=method, save_dense=False,
        )
        jd_ign, r_ign, v_ign = seg_back.final_jd, seg_back.final_r, seg_back.final_v
        seg_b = p_obj.propagate_finite_burn(
            jd_ign, r_ign, v_ign, mass_kg, thrust_n, isp_s, t_burn,
            attitude_law="INERTIAL_VEC", dir_vec=u_hat, phase=phase,
            rtol=rtol, atol=rtol, dense_step_s=max(10.0, t_burn / 30.0), method=method,
        )
        seg_c, jd_p, r_p, v_p = propagate_to_perilune(
            p_obj, seg_b.final_jd, seg_b.final_r, seg_b.final_v, seg_b.final_mass,
            max_days=tof_d + 2.5, min_days=1.5, rtol=rtol, atol=rtol,
            dense_step_s=1800.0, method=method, save_dense=save_dense,
        )
        return seg_b, seg_c, t_burn, jd_ign, r_ign, v_ign, jd_p, r_p, v_p

    def make_res(p_obj: HPOPPropagator, rtol: float, method: str):
        def res(dv_vec: np.ndarray) -> np.ndarray:
            _, _, _, _, _, _, jd_p, r_p, _ = eval_drd(dv_vec, p_obj, rtol=rtol, method=method, save_dense=False)
            rm_p, vm_p = ephem.moon_geocentric_state(jd_p)
            r_rel_p = r_p - rm_p
            hp_p = float(np.linalg.norm(r_rel_p)) - R_MOON
            rsyn_p = eme2000_to_synodic(r_rel_p, rm_p, vm_p, center="earth")
            dt_h = (jd_p - jd_rpf_target) * 24.0
            return np.array([
                (hp_p - target_hp_moon_km) / 10.0,
                dt_h / 1.0,
                float(rsyn_p[2]) / 200.0,
            ])
        return res

    sol_fast = least_squares(
        make_res(fast_prop, 1e-8, "RK45"), best_dv,
        bounds=(-1.2, 1.2), x_scale=0.01, diff_step=1e-5, ftol=1e-6, xtol=1e-6, max_nfev=30,
    )
    sol = least_squares(
        make_res(prop, 1e-9, "RK45"), sol_fast.x,
        bounds=(-1.2, 1.2), x_scale=0.01, diff_step=1e-5, ftol=1e-7, xtol=1e-7, max_nfev=20,
    )
    seg_b, seg_c, t_burn, jd_ign, r_ign, v_ign, jd_p, r_p, _ = eval_drd(
        sol.x, prop, rtol=1e-11, method="DOP853", save_dense=True
    )
    rm_p = ephem.moon_geocentric_pos(jd_p)
    rpf_alt_km = float(np.linalg.norm(r_p - rm_p)) - R_MOON
    m_after = seg_b.final_mass
    dv_actual_ms = isp_s * 9.80665 * math.log(mass_kg / m_after)
    rec = ManeuverRecord(
        name=phase,
        jd_tdb=jd_drd,
        epoch_utc=jd_tdb_to_utc_iso(jd_drd),
        frame="INERTIAL_VEC",
        dv_vec_kms=sol.x.copy(),
        dv_mag_ms=dv_actual_ms,
        mass_before_kg=mass_kg,
        mass_after_kg=m_after,
        r_km=r_drd.copy(),
        v_before_kms=v_ign.copy(),
        v_after_kms=seg_b.final_v.copy(),
        engine_name=engine_name,
        thrust_n=thrust_n,
        isp_s=isp_s,
        attitude_law="INERTIAL_VEC",
        ignition_utc=jd_tdb_to_utc_iso(jd_ign),
        cutoff_utc=jd_tdb_to_utc_iso(seg_b.final_jd),
        burn_duration_s=t_burn,
        propellant_used_kg=mass_kg - m_after,
        gravity_loss_ms=dv_actual_ms - float(np.linalg.norm(sol.x)) * 1000.0,
    )
    trimmed_prev = (
        trim_segment_before_epoch(prev_segment, jd_ign, r_ign, v_ign, mass_kg)
        if prev_segment is not None
        else None
    )
    return seg_b, rec, trimmed_prev, seg_c, rpf_alt_km


def _shoot_return_to_ei(
    prop: HPOPPropagator,
    jd_burn: float,
    r_burn: np.ndarray,
    v_before: np.ndarray,
    mass_kg: float,
    jd_ei_target: float,
    target_fpa_deg: float,
    thrust_n: float,
    isp_s: float,
    engine_name: str,
    phase: str,
    prev_segment: PropagationSegment | None = None,
) -> tuple[PropagationSegment, ManeuverRecord, PropagationSegment | None, PropagationSegment, float, float, float]:
    """Solve 7D finite-burn RPF from lunar perilune to Earth Entry Interface (121.92 km, target_fpa_deg)."""
    ephem = prop.fm.ephem
    fast_prop = _make_fast_propagator(prop)
    tof_d = jd_ei_target - jd_burn
    ve = isp_s * G0_KM_S2
    mdot = thrust_n / (isp_s * 9.80665)

    _, vm_b = ephem.moon_geocentric_state(jd_burn)
    v_rel_b = v_before - vm_b
    v_hat_rel = v_rel_b / max(float(np.linalg.norm(v_rel_b)), 1e-9)

    def eval_return_peri(dv_vec: np.ndarray, p_obj: HPOPPropagator, rtol: float, method: str):
        dv_mag = float(np.linalg.norm(dv_vec))
        u_hat = dv_vec / dv_mag if dv_mag > 1e-12 else np.array([1.0, 0.0, 0.0])
        m_prop = mass_kg * (1.0 - math.exp(-dv_mag / ve))
        t_burn = min(max(1.0, m_prop / mdot), 0.4 * mass_kg / mdot)
        seg_back = p_obj.propagate(
            jd_burn, r_burn, v_before, -0.5 * t_burn,
            mass_kg=mass_kg, phase="back_rpf",
            rtol=rtol, atol=rtol, dense_step_s=max(30.0, t_burn / 4.0),
            method=method, save_dense=False,
        )
        jd_ign, r_ign, v_ign = seg_back.final_jd, seg_back.final_r, seg_back.final_v
        seg_b = p_obj.propagate_finite_burn(
            jd_ign, r_ign, v_ign, mass_kg, thrust_n, isp_s, t_burn,
            attitude_law="INERTIAL_VEC", dir_vec=u_hat, phase=phase,
            rtol=rtol, atol=rtol, dense_step_s=max(10.0, t_burn / 30.0), method=method,
        )
        ev_peri = _make_earth_perigee_event(min_t_s=2.0 * SECONDS_PER_DAY)
        seg_c = p_obj.propagate(
            seg_b.final_jd, seg_b.final_r, seg_b.final_v,
            (tof_d + 2.0) * SECONDS_PER_DAY,
            mass_kg=seg_b.final_mass, phase="rpf_peri_check",
            rtol=rtol, atol=rtol, dense_step_s=1800.0,
            events=[ev_peri], method=method, save_dense=False,
        )
        if seg_c.t_events and len(seg_c.t_events[0]) > 0:
            for t_ev, y_ev in zip(seg_c.t_events[0], seg_c.y_events[0]):
                if t_ev >= 2.0 * SECONDS_PER_DAY and float(np.linalg.norm(y_ev[:3])) <= 250000.0:
                    return float(np.linalg.norm(y_ev[:3])) - R_EARTH, seg_b.final_jd + float(t_ev) / SECONDS_PER_DAY
        return float(np.linalg.norm(seg_c.final_r)) - R_EARTH, seg_c.final_jd

    # Smooth vacuum-perigee targeting: hp_e = 47.0 km yields FPA = -6.10 deg at 121.92 km EI
    hp_e_target = 47.0

    def make_peri_res(p_obj: HPOPPropagator, rtol: float, method: str, hp_tgt: float):
        def res(dv_vec: np.ndarray) -> np.ndarray:
            hp_e, t_e = eval_return_peri(dv_vec, p_obj, rtol, method)
            return np.array([
                (hp_e - hp_tgt) / 5.0,
                (t_e - jd_ei_target) * 24.0 / 0.25,
                float(np.linalg.norm(dv_vec)) * 0.10,
            ])
        return res

    best_rpf_dv = 0.29 * v_hat_rel
    best_rpf_cost = 1e18
    for frac in (0.18, 0.24, 0.30, 0.36, 0.42):
        cand = frac * v_hat_rel
        hp_c, t_c = eval_return_peri(cand, fast_prop, 1e-7, "RK45")
        c_val = abs(hp_c - hp_e_target) / 1000.0 + abs((t_c - jd_ei_target) * 24.0) / 12.0
        if c_val < best_rpf_cost:
            best_rpf_cost = c_val
            best_rpf_dv = cand

    sol_p1 = least_squares(
        make_peri_res(fast_prop, 1e-8, "RK45", hp_e_target), best_rpf_dv,
        bounds=(-0.8, 0.8), x_scale=0.005, diff_step=1e-5, ftol=1e-7, xtol=1e-7, max_nfev=40,
    )
    sol = least_squares(
        make_peri_res(prop, 1e-9, "RK45", hp_e_target), sol_p1.x,
        bounds=(-0.8, 0.8), x_scale=0.005, diff_step=1e-5, ftol=1e-8, xtol=1e-8, max_nfev=25,
    )

    def eval_return_ei(dv_vec: np.ndarray, p_obj: HPOPPropagator, rtol: float, method: str, save_dense: bool):
        dv_mag = float(np.linalg.norm(dv_vec))
        u_hat = dv_vec / dv_mag if dv_mag > 1e-12 else np.array([1.0, 0.0, 0.0])
        m_prop = mass_kg * (1.0 - math.exp(-dv_mag / ve))
        t_burn = min(max(1.0, m_prop / mdot), 0.4 * mass_kg / mdot)
        seg_back = p_obj.propagate(
            jd_burn, r_burn, v_before, -0.5 * t_burn,
            mass_kg=mass_kg, phase="back_rpf",
            rtol=rtol, atol=rtol, dense_step_s=max(30.0, t_burn / 4.0),
            method=method, save_dense=False,
        )
        jd_ign, r_ign, v_ign = seg_back.final_jd, seg_back.final_r, seg_back.final_v
        seg_b = p_obj.propagate_finite_burn(
            jd_ign, r_ign, v_ign, mass_kg, thrust_n, isp_s, t_burn,
            attitude_law="INERTIAL_VEC", dir_vec=u_hat, phase=phase,
            rtol=rtol, atol=rtol, dense_step_s=max(10.0, t_burn / 30.0), method=method,
        )
        ev_ei = _make_ei_event(EI_ALT_KM, min_t_s=2.0 * SECONDS_PER_DAY)
        seg_c = p_obj.propagate(
            seg_b.final_jd, seg_b.final_r, seg_b.final_v,
            (tof_d + 2.0) * SECONDS_PER_DAY,
            mass_kg=seg_b.final_mass, phase="transearth_coast",
            rtol=rtol, atol=rtol, dense_step_s=1800.0,
            events=[ev_ei], method=method, save_dense=save_dense,
        )
        return seg_b, seg_c, t_burn, jd_ign, r_ign, v_ign

    # Smooth 1-step FPA polish via hp_e_target (avoids discontinuous EI cliff)
    _, seg_chk, _, _, _, _ = eval_return_ei(sol.x, prop, rtol=1e-9, method="RK45", save_dense=False)
    alt_chk, _, fpa_chk = _compute_ei_metrics(seg_chk.final_r, seg_chk.final_v)
    if abs(alt_chk - EI_ALT_KM) < 5.0 and abs(fpa_chk - target_fpa_deg) > 0.08:
        hp_e_target = max(10.0, min(95.0, hp_e_target + (target_fpa_deg - fpa_chk) * 24.0))
        sol = least_squares(
            make_peri_res(prop, 1e-9, "RK45", hp_e_target), sol.x,
            bounds=(-0.8, 0.8), x_scale=0.002, diff_step=1e-6, ftol=1e-8, xtol=1e-8, max_nfev=15,
        )
    seg_b, seg_c, t_burn, jd_ign, r_ign, v_ign = eval_return_ei(
        sol.x, prop, rtol=1e-11, method="DOP853", save_dense=True
    )
    alt_ei, speed_ei, fpa_ei = _compute_ei_metrics(seg_c.final_r, seg_c.final_v)
    m_after = seg_b.final_mass
    dv_actual_ms = isp_s * 9.80665 * math.log(mass_kg / m_after)
    rec = ManeuverRecord(
        name=phase,
        jd_tdb=jd_burn,
        epoch_utc=jd_tdb_to_utc_iso(jd_burn),
        frame="INERTIAL_VEC",
        dv_vec_kms=sol.x.copy(),
        dv_mag_ms=dv_actual_ms,
        mass_before_kg=mass_kg,
        mass_after_kg=m_after,
        r_km=r_burn.copy(),
        v_before_kms=v_ign.copy(),
        v_after_kms=seg_b.final_v.copy(),
        engine_name=engine_name,
        thrust_n=thrust_n,
        isp_s=isp_s,
        attitude_law="INERTIAL_VEC",
        ignition_utc=jd_tdb_to_utc_iso(jd_ign),
        cutoff_utc=jd_tdb_to_utc_iso(seg_b.final_jd),
        burn_duration_s=t_burn,
        propellant_used_kg=mass_kg - m_after,
        gravity_loss_ms=dv_actual_ms - float(np.linalg.norm(sol.x)) * 1000.0,
    )
    trimmed_prev = (
        trim_segment_before_epoch(prev_segment, jd_ign, r_ign, v_ign, mass_kg)
        if prev_segment is not None
        else None
    )
    return seg_b, rec, trimmed_prev, seg_c, alt_ei, speed_ei, fpa_ei


# ---------------------------------------------------------------------------
# Mission 1: Artemis I (2022-11-16 -> 2022-12-11, Lunar DRO Round-Trip)
# ---------------------------------------------------------------------------

def run_artemis1_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> MissionResult:
    sc = ORION_ARTEMIS1_SC
    fm = HPOPForceModel(ephem, earth_grav, moon_grav, sc, ForceModelConfig())
    prop = HPOPPropagator(fm)

    launch_utc = "2022-11-16T06:47:44Z"
    tli_utc = "2022-11-16T08:26:11Z"
    otc1_utc = "2022-11-16T14:32:39Z"
    opf_utc = "2022-11-21T12:57:00Z"
    dri_utc = "2022-11-25T21:52:00Z"
    drd_utc = "2022-12-01T21:53:00Z"
    rpf_utc = "2022-12-05T16:43:20Z"
    ei_utc = "2022-12-11T17:20:00Z"

    jd_tli = utc_to_jd_tdb(tli_utc)
    jd_otc1 = utc_to_jd_tdb(otc1_utc)
    jd_opf = utc_to_jd_tdb(opf_utc)
    jd_dri = utc_to_jd_tdb(dri_utc)
    jd_drd = utc_to_jd_tdb(drd_utc)
    jd_rpf = utc_to_jd_tdb(rpf_utc)
    jd_ei = utc_to_jd_tdb(ei_utc)

    print("  [Artemis I] 1/5 Solving bounded Lunar DRO centered at Nov 28 max Earth distance...", flush=True)
    jd_dro_mid = 0.5 * (jd_dri + jd_drd)
    r_dro_mid, v_dro_mid = solve_lunar_dro_state(prop, jd_dro_mid, dro_radius_km=64000.0, mass_kg=24200.0)
    seg_dro_back = prop.propagate(
        jd_dro_mid, r_dro_mid, v_dro_mid, (jd_dri - jd_dro_mid) * SECONDS_PER_DAY,
        mass_kg=24200.0, phase="dro_back", rtol=1e-10, atol=1e-10, dense_step_s=3600.0, save_dense=False,
    )
    r_dro_in, v_dro_in = seg_dro_back.final_r.copy(), seg_dro_back.final_v.copy()
    dro_stay_s = (jd_drd - jd_dri) * SECONDS_PER_DAY
    seg_dro_ref = prop.propagate(
        jd_dri, r_dro_in, v_dro_in, dro_stay_s,
        mass_kg=24200.0, phase="dro_ref", rtol=1e-10, atol=1e-10, dense_step_s=3600.0,
    )
    dro_r_earth_max = float(np.max(np.linalg.norm(seg_dro_ref.r_km, axis=1)))
    dro_r_moon_arr = np.array([
        float(np.linalg.norm(seg_dro_ref.r_km[i] - ephem.moon_geocentric_pos(float(seg_dro_ref.jd_tdb[i]))))
        for i in range(len(seg_dro_ref.jd_tdb))
    ])
    print(
        f"  [Artemis I] DRO solved: r_moon={dro_r_moon_arr.min():,.0f}–{dro_r_moon_arr.max():,.0f} km, "
        f"max r_earth={dro_r_earth_max:,.0f} km",
        flush=True,
    )

    print("  [Artemis I] 2/5 Solving TLI -> Outbound Powered Flyby (130 km perilune)...", flush=True)
    tof_out_d = jd_opf - jd_tli
    sol_out = shoot_direct_lunar_arrival(
        prop,
        jd_tli=jd_tli,
        hp_earth_km=185.0,
        inc_earth_deg=30.5,
        tof_days=tof_out_d,
        target_hp_moon_km=130.0,
        target_inc_moon_deg=175.0,
        mass_kg=sc.mass_kg,
    )
    r_tli_post = sol_out["r0_km"]
    v_tli_post = sol_out["v0_kms"]
    _, jd_opf_act, r_opf_tgt, _ = propagate_to_perilune(
        prop, jd_tli, r_tli_post, v_tli_post, sc.mass_kg,
        max_days=tof_out_d + 1.5, min_days=2.0, rtol=1e-10, atol=1e-10, save_dense=False,
    )

    rp_park = R_EARTH + 185.0
    ra_park = R_EARTH + 1806.0
    a_park = 0.5 * (rp_park + ra_park)
    v_park_mag = math.sqrt(GM_EARTH * (2.0 / rp_park - 1.0 / a_park))
    v_dir_tli = v_tli_post / float(np.linalg.norm(v_tli_post))
    v_park_pre = v_park_mag * v_dir_tli

    seg_park_back = prop.propagate(
        jd_tli, r_tli_post, v_park_pre, -2700.0,
        mass_kg=ICPS_STACK_MASS_KG, phase="earth_parking_back",
        rtol=1e-10, atol=1e-10, dense_step_s=120.0, save_dense=False,
    )
    seg_park = prop.propagate(
        seg_park_back.final_jd, seg_park_back.final_r, seg_park_back.final_v, 2700.0,
        mass_kg=ICPS_STACK_MASS_KG, phase="earth_parking",
        rtol=1e-10, atol=1e-10, dense_step_s=120.0,
    )

    seg_tli, rec_tli, seg_park_trim = prop.execute_centered_perigee_raise(
        "TLI (SLS ICPS RL10B-2)",
        seg_park.final_jd, seg_park.final_r, seg_park.final_v,
        ICPS_STACK_MASS_KG, sol_out["a_e_km"],
        ICPS_RL10_THRUST_N, ICPS_RL10_ISP_S, "SLS ICPS RL10B-2 (110.1 kN)",
        prev_segment=seg_park, phase="tli_icps",
    )
    if seg_park_trim is None:
        seg_park_trim = seg_park

    dt_to_otc1 = (jd_otc1 - seg_tli.final_jd) * SECONDS_PER_DAY
    seg_post_tli = prop.propagate(
        seg_tli.final_jd, seg_tli.final_r, seg_tli.final_v, dt_to_otc1,
        mass_kg=sc.mass_kg, phase="translunar_outbound",
        rtol=1e-11, atol=1e-11, dense_step_s=600.0,
    )

    v0_otc1, _, _ = shoot_two_point_transfer(
        prop, jd_otc1, seg_post_tli.final_r, seg_post_tli.final_v,
        jd_opf_act, r_opf_tgt, mass_kg=sc.mass_kg,
    )
    dv_otc1_guess = v0_otc1 - seg_post_tli.final_v
    seg_otc1, rec_otc1, seg_post_tli_trim, seg_out_coast, otc1_err = _shoot_two_stage_finite_burn_transfer(
        prop, jd_otc1, seg_post_tli.final_r, seg_post_tli.final_v,
        mass_kg=sc.mass_kg, dv_imp_guess_iner=dv_otc1_guess,
        jd_target=jd_opf_act, r_target=r_opf_tgt,
        thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        engine_name=sc.engine_name, prev_segment=seg_post_tli, phase="finite_burn_otc1",
    )
    seg_out_coast.phase = "translunar_outbound"

    r_opf_arr = seg_out_coast.final_r
    v_opf_pre = seg_out_coast.final_v
    m_opf_pre = seg_out_coast.final_mass
    rm_opf = ephem.moon_geocentric_pos(jd_opf_act)
    opf_alt_km = float(np.linalg.norm(r_opf_arr - rm_opf)) - R_MOON
    print(f"  [Artemis I] OPF arrival: alt={opf_alt_km:.2f} km, OTC-1 dV={rec_otc1.dv_mag_ms:.2f} m/s, err={otc1_err:.3f} km", flush=True)

    print("  [Artemis I] 3/5 Solving OPF -> DRI -> 6-day DRO stay...", flush=True)
    rm_opf_s, vm_opf_s = ephem.moon_geocentric_state(jd_opf_act)
    v_rel_opf = v_opf_pre - vm_opf_s
    r_p_opf = float(np.linalg.norm(r_opf_arr - rm_opf_s))
    r_dri_m = float(np.linalg.norm(r_dro_in - ephem.moon_geocentric_pos(jd_dri)))
    a_opf_dro = 0.5 * (r_p_opf + r_dri_m)
    v_p_ellip = math.sqrt(GM_MOON * (2.0 / r_p_opf - 1.0 / a_opf_dro))
    v_opf_guess = vm_opf_s + v_p_ellip * (v_rel_opf / max(float(np.linalg.norm(v_rel_opf)), 1e-9))

    # OPF (Outbound Powered Flyby) at perilune: tangential burn (~175 m/s) toward DRO apolune
    dv_opf_vec = v_opf_guess - v_opf_pre
    seg_opf, rec_opf, seg_out_trim = _make_centered_finite_burn(
        prop, jd_opf_act, r_opf_arr, v_opf_pre, dv_opf_vec,
        mass_before_kg=m_opf_pre,
        thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        engine_name=sc.engine_name, phase="finite_burn_opf",
        prev_segment=seg_out_coast,
    )
    # Coast ~2.0 days to DRO Transit Correction (OTC-4) where plane/phase controllability is optimal
    jd_otc4 = jd_opf_act + 2.0
    seg_opf_to_otc4 = prop.propagate(
        seg_opf.final_jd, seg_opf.final_r, seg_opf.final_v,
        (jd_otc4 - seg_opf.final_jd) * SECONDS_PER_DAY,
        mass_kg=seg_opf.final_mass, phase="dro_transfer_inbound",
        rtol=1e-11, atol=1e-11, dense_step_s=1800.0,
    )
    v_otc4_2pt, _, _ = shoot_two_point_transfer(
        prop, jd_otc4, seg_opf_to_otc4.final_r, seg_opf_to_otc4.final_v,
        jd_dri, r_dro_in, mass_kg=seg_opf_to_otc4.final_mass,
    )
    dv_otc4_guess = v_otc4_2pt - seg_opf_to_otc4.final_v
    seg_otc4, rec_otc4, seg_opf_to_otc4_trim, seg_otc4_to_dri, dri_pos_err = _shoot_two_stage_finite_burn_transfer(
        prop, jd_otc4, seg_opf_to_otc4.final_r, seg_opf_to_otc4.final_v,
        mass_kg=seg_opf_to_otc4.final_mass, dv_imp_guess_iner=dv_otc4_guess,
        jd_target=jd_dri, r_target=r_dro_in,
        thrust_n=sc.tcm_thrust_n, isp_s=sc.tcm_isp_s,
        engine_name="Orion ESM 8x R-4D-11 AUX (3.92 kN)",
        prev_segment=seg_opf_to_otc4, phase="finite_burn_otc4",
        dv_bound_kms=0.4,
    )
    seg_otc4_to_dri.phase = "dro_transfer_inbound"

    dv_dri_vec = v_dro_in - seg_otc4_to_dri.final_v
    seg_dri, rec_dri, seg_opf_to_dri_trim = _make_centered_finite_burn(
        prop, jd_dri, seg_otc4_to_dri.final_r, seg_otc4_to_dri.final_v, dv_dri_vec,
        mass_before_kg=seg_otc4_to_dri.final_mass,
        thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        engine_name=sc.engine_name, phase="finite_burn_dri",
        prev_segment=seg_otc4_to_dri,
    )

    dt_dro_coast = (jd_drd - seg_dri.final_jd) * SECONDS_PER_DAY
    seg_dro = prop.propagate(
        seg_dri.final_jd, seg_dri.final_r, seg_dri.final_v, dt_dro_coast,
        mass_kg=seg_dri.final_mass, phase="dro_lunar_orbit",
        rtol=1e-11, atol=1e-11, dense_step_s=1800.0,
    )
    max_r_earth_km = float(np.max(np.linalg.norm(seg_dro.r_km, axis=1)))
    dro_dists_moon = np.array([
        float(np.linalg.norm(seg_dro.r_km[i] - ephem.moon_geocentric_pos(float(seg_dro.jd_tdb[i]))))
        for i in range(len(seg_dro.jd_tdb))
    ])
    print(
        f"  [Artemis I] OPF dV={rec_opf.dv_mag_ms:.2f} m/s, OTC-4 dV={rec_otc4.dv_mag_ms:.2f} m/s (DRI err={dri_pos_err:.3f} km), "
        f"DRI dV={rec_dri.dv_mag_ms:.2f} m/s, DRO max Earth dist={max_r_earth_km:,.1f} km",
        flush=True,
    )

    print("  [Artemis I] 4/5 Solving DRD -> Return Powered Flyby (128 km tangential perilune)...", flush=True)
    seg_drd, rec_drd, seg_dro_trim, seg_drd_to_rpf, rpf_alt_km = _shoot_drd_to_perilune(
        prop, jd_drd, seg_dro.final_r, seg_dro.final_v,
        mass_kg=seg_dro.final_mass,
        jd_rpf_target=jd_rpf,
        target_hp_moon_km=128.0,
        thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        engine_name=sc.engine_name, phase="finite_burn_drd",
        prev_segment=seg_dro,
    )
    seg_drd_to_rpf.phase = "dro_departure_transit"
    jd_rpf_act = seg_drd_to_rpf.final_jd
    print(
        f"  [Artemis I] DRD dV={rec_drd.dv_mag_ms:.2f} m/s, RPF arrival alt={rpf_alt_km:.2f} km "
        f"at {jd_tdb_to_utc_iso(jd_rpf_act)}",
        flush=True,
    )

    print("  [Artemis I] 5/5 Solving RPF -> Earth Entry Interface (121.92 km, -6.1 deg)...", flush=True)
    seg_rpf, rec_rpf, seg_drd_to_rpf_trim, seg_ret_coast, ei_alt_km, ei_speed_kms, ei_fpa_deg = _shoot_return_to_ei(
        prop, jd_rpf_act, seg_drd_to_rpf.final_r, seg_drd_to_rpf.final_v,
        mass_kg=seg_drd_to_rpf.final_mass,
        jd_ei_target=jd_ei,
        target_fpa_deg=-6.10,
        thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        engine_name=sc.engine_name, phase="finite_burn_rpf",
        prev_segment=seg_drd_to_rpf,
    )
    seg_ret_coast.phase = "transearth_return"

    segments = [
        seg_park_trim,
        seg_tli,
        seg_post_tli_trim,
        seg_otc1,
        seg_out_trim,
        seg_opf,
        seg_opf_to_otc4_trim,
        seg_otc4,
        seg_opf_to_dri_trim,
        seg_dri,
        seg_dro_trim,
        seg_drd,
        seg_drd_to_rpf_trim,
        seg_rpf,
        seg_ret_coast,
    ]
    maneuvers = [rec_tli, rec_otc1, rec_opf, rec_otc4, rec_dri, rec_drd, rec_rpf]
    sc_maneuvers = [rec_otc1, rec_opf, rec_otc4, rec_dri, rec_drd, rec_rpf]

    total_dv_ms = sum(m.dv_mag_ms for m in maneuvers)
    sc_dv_ms = sum(m.dv_mag_ms for m in sc_maneuvers)
    sc_prop_kg = sum(m.propellant_used_kg for m in sc_maneuvers)
    final_mass_kg = seg_ret_coast.final_mass
    ei_offset_h = (seg_ret_coast.final_jd - jd_ei) * 24.0
    total_tof_days = seg_ret_coast.final_jd - utc_to_jd_tdb(launch_utc)

    converged = (
        abs(ei_alt_km - EI_ALT_KM) < 1.0
        and abs(ei_fpa_deg - (-6.10)) < 0.6
        and abs(ei_offset_h) < 1.5
        and final_mass_kg > sc.dry_mass_kg
        and dri_pos_err < 10.0
        and abs(rpf_alt_km - 128.0) < 15.0
    )

    print(
        f"  [Artemis I] RPF dV={rec_rpf.dv_mag_ms:.2f} m/s | EI alt={ei_alt_km:.2f} km, "
        f"v={ei_speed_kms:.3f} km/s, FPA={ei_fpa_deg:.2f} deg (dt={ei_offset_h:+.2f} h) | "
        f"SC dV={sc_dv_ms:.1f} m/s, prop={sc_prop_kg:.1f} kg, converged={converged}",
        flush=True,
    )

    summary: dict[str, Any] = {
        "mission_id": "ARTEMIS_1",
        "name_cn": "阿尔忒弥斯一号",
        "name_en": "Artemis I (Orion CM-002 / ESM-1)",
        "launch_utc": launch_utc,
        "tli_utc": rec_tli.ignition_utc,
        "opf_utc": jd_tdb_to_utc_iso(jd_opf_act),
        "opf_alt_km": round(opf_alt_km, 2),
        "dri_utc": dri_utc,
        "drd_utc": drd_utc,
        "dro_min_r_moon_km": round(float(dro_dists_moon.min()), 1),
        "dro_max_r_moon_km": round(float(dro_dists_moon.max()), 1),
        "max_earth_dist_km": round(max_r_earth_km, 1),
        "rpf_utc": jd_tdb_to_utc_iso(jd_rpf_act),
        "rpf_alt_km": round(rpf_alt_km, 2),
        "ei_utc": jd_tdb_to_utc_iso(seg_ret_coast.final_jd),
        "ei_alt_km": round(ei_alt_km, 2),
        "ei_speed_kms": round(ei_speed_kms, 3),
        "ei_fpa_deg": round(ei_fpa_deg, 2),
        "ei_epoch_offset_h": round(ei_offset_h, 2),
        "total_tof_days": round(total_tof_days, 3),
        "total_dv_ms": round(total_dv_ms, 2),
        "spacecraft_dv_ms": round(sc_dv_ms, 2),
        "propellant_used_kg": round(sc_prop_kg, 2),
        "initial_mass_kg": sc.mass_kg,
        "final_mass_kg": round(final_mass_kg, 2),
        "converged": converged,
    }

    return MissionResult(
        mission_id="ARTEMIS_1",
        folder_name="ARTEMIS_1",
        name_cn="阿尔忒弥斯一号",
        name_en="Artemis I (Orion CM-002 / ESM-1)",
        object_id="2022-156A",
        launch_utc=launch_utc,
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
        converged=converged,
    )


# ---------------------------------------------------------------------------
# Mission 2: Artemis II (2026-04-01 -> 2026-04-11, Crewed Lunar Free-Return)
# ---------------------------------------------------------------------------

def run_artemis2_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> MissionResult:
    sc = ORION_ARTEMIS2_SC
    fm = HPOPForceModel(ephem, earth_grav, moon_grav, sc, ForceModelConfig())
    prop = HPOPPropagator(fm)
    fast_prop = _make_fast_propagator(prop)

    launch_utc = "2026-04-01T22:35:12Z"
    tli_utc = "2026-04-02T23:49:00Z"
    ei_utc = "2026-04-10T23:50:00Z"

    jd_tli = utc_to_jd_tdb(tli_utc)
    jd_ei = utc_to_jd_tdb(ei_utc)

    print("  [Artemis II] 1/3 Solving Lunar Free-Return warm-start (6,545 km far-side flyby)...", flush=True)
    sol_fr = shoot_free_return(
        prop,
        jd_tli=jd_tli,
        hp_earth_km=192.0,
        inc_earth_deg=28.5,
        target_hp_moon_km=6545.0,
        target_hp_return_km=42.0,
        mass_kg=sc.mass_kg - 3000.0,
    )
    inc_e = sol_fr["inc_e_deg"]
    rp_heo = R_EARTH + 192.0
    ra_heo = R_EARTH + 70174.0
    a_heo = 0.5 * (rp_heo + ra_heo)
    e_heo = 1.0 - rp_heo / a_heo
    t_heo_s = 2.0 * math.pi * math.sqrt((a_heo ** 3) / GM_EARTH)
    v_heo_p = math.sqrt(GM_EARTH * (2.0 / rp_heo - 1.0 / a_heo))
    dv0 = sol_fr["vp_kms"] - v_heo_p

    print("  [Artemis II] 2/3 Solving exact HEO plane + pure prograde 7D Orion OMS-E TLI -> 6,545 km Flyby -> Direct EI...", flush=True)
    ve = sc.isp_s * G0_KM_S2
    mdot = sc.main_thrust_n / (sc.isp_s * 9.80665)

    def eval_a2_tli(x: np.ndarray, p_obj: HPOPPropagator, rtol: float, method: str):
        raan_d, argp_d, dv_kms = x
        r_p, v_p = coe_to_rv(a_heo, e_heo, inc_e, raan_d % 360.0, argp_d % 360.0, 0.0, GM_EARTH)
        t_burn = sc.mass_kg * (1.0 - math.exp(-max(0.05, dv_kms) / ve)) / mdot
        sb = p_obj.propagate(
            jd_tli, r_p, v_p, -0.5 * t_burn, mass_kg=sc.mass_kg,
            rtol=rtol, atol=rtol, method=method, save_dense=False,
        )
        sburn = p_obj.propagate_finite_burn(
            sb.final_jd, sb.final_r, sb.final_v, sc.mass_kg, sc.main_thrust_n, sc.isp_s, t_burn,
            attitude_law="PROGRADE_VNB", phase="tli_orion_omse",
            rtol=rtol, atol=rtol, dense_step_s=max(10.0, t_burn / 30.0), method=method,
        )
        ev_p = _make_earth_perigee_event(min_t_s=5.5 * SECONDS_PER_DAY)
        sc_seg = p_obj.propagate(
            sburn.final_jd, sburn.final_r, sburn.final_v, 10.5 * SECONDS_PER_DAY,
            mass_kg=sburn.final_mass, rtol=rtol, atol=rtol, dense_step_s=1800.0,
            events=[ev_p], method=method, save_dense=False,
        )
        hp_e = float(np.linalg.norm(sc_seg.final_r)) - R_EARTH
        jd_e = sc_seg.final_jd
        if sc_seg.t_events and len(sc_seg.t_events[0]) > 0:
            for t_ev, y_ev in zip(sc_seg.t_events[0], sc_seg.y_events[0]):
                if t_ev >= 5.5 * SECONDS_PER_DAY and float(np.linalg.norm(y_ev[:3])) <= 250000.0:
                    hp_e = float(np.linalg.norm(y_ev[:3])) - R_EARTH
                    jd_e = sburn.final_jd + float(t_ev) / SECONDS_PER_DAY
                    break
        md = np.array([
            float(np.linalg.norm(sc_seg.r_km[i] - ephem.moon_geocentric_pos(float(sc_seg.jd_tdb[i]))))
            for i in range(len(sc_seg.jd_tdb))
            if float(sc_seg.jd_tdb[i]) <= jd_e
        ])
        return float(np.min(md)) - R_MOON, hp_e, jd_e

    def make_a2_res(p_obj: HPOPPropagator, rtol: float, method: str):
        def res(x: np.ndarray) -> np.ndarray:
            hp_m, hp_e, t_e = eval_a2_tli(x, p_obj, rtol, method)
            return np.array([
                (hp_m - 6545.0) / 10.0,
                (hp_e - 42.0) / 2.0,
                (t_e - jd_ei) * 24.0 / 6.0,
            ])
        return res

    x0 = np.array([sol_fr["raan_e_deg"], sol_fr["argp_e_deg"], dv0])
    s1 = least_squares(
        make_a2_res(fast_prop, 1e-8, "RK45"), x0,
        x_scale=[1.0, 1.0, 0.01], diff_step=1e-4, ftol=1e-6, xtol=1e-6, max_nfev=25,
    )
    s2 = least_squares(
        make_a2_res(prop, 1e-9, "RK45"), s1.x,
        x_scale=[1.0, 1.0, 0.01], diff_step=1e-4, ftol=1e-7, xtol=1e-7, max_nfev=15,
    )

    raan_f, argp_f, dv_f = s2.x
    r_tli_p, v_heo_pre = coe_to_rv(a_heo, e_heo, inc_e, raan_f % 360.0, argp_f % 360.0, 0.0, GM_EARTH)

    # Full 1-rev High Earth Orbit (192 x 70,174 km)
    seg_heo_back = prop.propagate(
        jd_tli, r_tli_p, v_heo_pre, -0.96 * t_heo_s,
        mass_kg=sc.mass_kg, phase="heo_back",
        rtol=1e-10, atol=1e-10, dense_step_s=600.0, save_dense=False,
    )
    seg_heo = prop.propagate(
        seg_heo_back.final_jd, seg_heo_back.final_r, seg_heo_back.final_v, 0.96 * t_heo_s,
        mass_kg=sc.mass_kg, phase="high_earth_orbit",
        rtol=1e-11, atol=1e-11, dense_step_s=600.0,
    )
    heo_apogee_km = float(np.max(np.linalg.norm(seg_heo.r_km, axis=1))) - R_EARTH

    # Exact DOP853 7D finite-burn Orion OMS-E TLI + full free-return loop
    t_tli = sc.mass_kg * (1.0 - math.exp(-dv_f / ve)) / mdot
    seg_back_f = prop.propagate(
        jd_tli, r_tli_p, v_heo_pre, -0.5 * t_tli,
        mass_kg=sc.mass_kg, phase="back_tli_f", rtol=1e-11, atol=1e-11, method="DOP853", save_dense=False,
    )
    jd_ign_tli, r_ign_tli, v_ign_tli = seg_back_f.final_jd, seg_back_f.final_r, seg_back_f.final_v
    seg_tli = prop.propagate_finite_burn(
        jd_ign_tli, r_ign_tli, v_ign_tli, sc.mass_kg, sc.main_thrust_n, sc.isp_s, t_tli,
        attitude_law="PROGRADE_VNB", phase="tli_orion_omse",
        rtol=1e-11, atol=1e-11, dense_step_s=max(10.0, t_tli / 30.0), method="DOP853",
    )
    ev_ei_loop = _make_ei_event(EI_ALT_KM, min_t_s=5.0 * SECONDS_PER_DAY)
    seg_fr_full = prop.propagate(
        seg_tli.final_jd, seg_tli.final_r, seg_tli.final_v, 10.5 * SECONDS_PER_DAY,
        mass_kg=seg_tli.final_mass, phase="free_return_loop",
        rtol=1e-11, atol=1e-11, dense_step_s=1800.0, events=[ev_ei_loop], method="DOP853", save_dense=True,
    )

    seg_heo_trim = trim_segment_before_epoch(seg_heo, jd_ign_tli, r_ign_tli, v_ign_tli, sc.mass_kg)
    m_tli_after = seg_tli.final_mass
    dv_tli_ms = sc.isp_s * 9.80665 * math.log(sc.mass_kg / m_tli_after)
    rec_tli = ManeuverRecord(
        name="tli_orion_omse",
        jd_tdb=jd_tli,
        epoch_utc=jd_tdb_to_utc_iso(jd_tli),
        frame="PROGRADE_VNB",
        dv_vec_kms=np.array([dv_tli_ms / 1000.0, 0.0, 0.0]),
        dv_mag_ms=dv_tli_ms,
        mass_before_kg=sc.mass_kg,
        mass_after_kg=m_tli_after,
        r_km=r_tli_p.copy(),
        v_before_kms=v_ign_tli.copy(),
        v_after_kms=seg_tli.final_v.copy(),
        engine_name=sc.engine_name,
        thrust_n=sc.main_thrust_n,
        isp_s=sc.isp_s,
        attitude_law="PROGRADE_VNB",
        ignition_utc=jd_tdb_to_utc_iso(jd_ign_tli),
        cutoff_utc=jd_tdb_to_utc_iso(seg_tli.final_jd),
        burn_duration_s=t_tli,
        propellant_used_kg=sc.mass_kg - m_tli_after,
        gravity_loss_ms=dv_tli_ms - dv_f * 1000.0,
    )

    moon_dists_full = np.array([
        float(np.linalg.norm(seg_fr_full.r_km[i] - ephem.moon_geocentric_pos(float(seg_fr_full.jd_tdb[i]))))
        for i in range(len(seg_fr_full.jd_tdb))
    ])
    idx_fb = int(np.argmin(moon_dists_full))
    jd_fb_act = float(seg_fr_full.jd_tdb[idx_fb])
    flyby_alt_km = float(moon_dists_full[idx_fb]) - R_MOON
    flyby_utc_act = jd_tdb_to_utc_iso(jd_fb_act)
    max_earth_dist_km = float(np.max(np.linalg.norm(seg_fr_full.r_km, axis=1)))

    # Flight Day 10 Final RTC ~8 hours prior to EI (matching April 10 AUX entry corridor trim)
    jd_rtc = seg_fr_full.final_jd - 8.0 / 24.0
    seg_out_to_fb = PropagationSegment(
        phase="translunar_outbound",
        jd_tdb=seg_fr_full.jd_tdb[: idx_fb + 1].copy(),
        r_km=seg_fr_full.r_km[: idx_fb + 1].copy(),
        v_kms=seg_fr_full.v_kms[: idx_fb + 1].copy(),
        mass_kg=seg_fr_full.mass_kg[: idx_fb + 1].copy(),
    )
    dt_fb_to_rtc = (jd_rtc - jd_fb_act) * SECONDS_PER_DAY
    seg_ret_pre_rtc = prop.propagate(
        jd_fb_act, seg_fr_full.r_km[idx_fb], seg_fr_full.v_kms[idx_fb], dt_fb_to_rtc,
        mass_kg=seg_tli.final_mass, phase="lunar_flyby_free_return",
        rtol=1e-11, atol=1e-11, dense_step_s=1800.0,
    )

    print("  [Artemis II] 3/3 Solving Flight Day 10 Final RTC (AUX R-4D-11) -> Direct EI...", flush=True)
    ve_aux = sc.tcm_isp_s * G0_KM_S2
    mdot_aux = sc.tcm_thrust_n / (sc.tcm_isp_s * 9.80665)

    def eval_rtc(dv_vec: np.ndarray, p_obj: HPOPPropagator, rtol: float = 1e-9, method: str = "RK45", save_dense: bool = False):
        dv_mag = float(np.linalg.norm(dv_vec))
        u_hat = dv_vec / dv_mag if dv_mag > 1e-12 else np.array([1.0, 0.0, 0.0])
        m0 = seg_ret_pre_rtc.final_mass
        m_prop = m0 * (1.0 - math.exp(-dv_mag / ve_aux))
        t_burn = max(1.0, m_prop / mdot_aux)
        seg_b = p_obj.propagate_finite_burn(
            jd_rtc, seg_ret_pre_rtc.final_r, seg_ret_pre_rtc.final_v,
            m0, sc.tcm_thrust_n, sc.tcm_isp_s, t_burn,
            attitude_law="INERTIAL_VEC", dir_vec=u_hat, phase="finite_burn_rtc",
            rtol=rtol, atol=rtol, dense_step_s=max(2.0, t_burn / 10.0), method=method,
        )
        ev_ei = _make_ei_event(EI_ALT_KM, min_t_s=60.0)
        seg_c = p_obj.propagate(
            seg_b.final_jd, seg_b.final_r, seg_b.final_v, 1.0 * SECONDS_PER_DAY,
            mass_kg=seg_b.final_mass, phase="entry_approach",
            rtol=rtol, atol=rtol, dense_step_s=300.0,
            events=[ev_ei], method=method, save_dense=save_dense,
        )
        return seg_b, seg_c, t_burn

    def rtc_res(dv_vec: np.ndarray) -> np.ndarray:
        _, seg_c, _ = eval_rtc(dv_vec, prop, rtol=1e-9, method="RK45", save_dense=False)
        alt_km, _, fpa_deg = _compute_ei_metrics(seg_c.final_r, seg_c.final_v)
        if alt_km > EI_ALT_KM + 50.0:
            dists = np.linalg.norm(seg_c.r_km, axis=1)
            return np.array([(float(np.min(dists)) - R_EARTH - 40.0) / 20.0, 2.0, float(np.linalg.norm(dv_vec)) * 10.0])
        return np.array([
            (fpa_deg - (-6.50)) / 0.02,
            (alt_km - EI_ALT_KM) / 0.5,
            float(np.linalg.norm(dv_vec)) * 1.0,
        ])

    sol_rtc = least_squares(
        rtc_res, np.array([0.0005, 0.0005, 0.0]),
        bounds=(-0.03, 0.03), diff_step=1e-6, ftol=1e-8, xtol=1e-8, max_nfev=20,
    )
    seg_rtc, seg_final_ei, t_rtc = eval_rtc(sol_rtc.x, prop, rtol=1e-11, method="DOP853", save_dense=True)
    m_rtc_before = seg_ret_pre_rtc.final_mass
    m_rtc_after = seg_rtc.final_mass
    dv_rtc_ms = sc.tcm_isp_s * 9.80665 * math.log(m_rtc_before / m_rtc_after)
    rec_rtc = ManeuverRecord(
        name="finite_burn_rtc",
        jd_tdb=jd_rtc,
        epoch_utc=jd_tdb_to_utc_iso(jd_rtc),
        frame="INERTIAL_VEC",
        dv_vec_kms=sol_rtc.x.copy(),
        dv_mag_ms=dv_rtc_ms,
        mass_before_kg=m_rtc_before,
        mass_after_kg=m_rtc_after,
        r_km=seg_ret_pre_rtc.final_r.copy(),
        v_before_kms=seg_ret_pre_rtc.final_v.copy(),
        v_after_kms=seg_rtc.final_v.copy(),
        engine_name="Orion ESM 8×R-4D-11 AUX (3.92 kN)",
        thrust_n=sc.tcm_thrust_n,
        isp_s=sc.tcm_isp_s,
        attitude_law="INERTIAL_VEC",
        ignition_utc=jd_tdb_to_utc_iso(jd_rtc),
        cutoff_utc=jd_tdb_to_utc_iso(seg_rtc.final_jd),
        burn_duration_s=t_rtc,
        propellant_used_kg=m_rtc_before - m_rtc_after,
        gravity_loss_ms=0.0,
    )

    segments = [
        seg_heo_trim,
        seg_tli,
        seg_out_to_fb,
        seg_ret_pre_rtc,
        seg_rtc,
        seg_final_ei,
    ]
    maneuvers = [rec_tli, rec_rtc]

    ei_alt_km, ei_speed_kms, ei_fpa_deg = _compute_ei_metrics(seg_final_ei.final_r, seg_final_ei.final_v)
    ei_offset_h = (seg_final_ei.final_jd - jd_ei) * 24.0
    total_dv_ms = sum(m.dv_mag_ms for m in maneuvers)
    total_prop_kg = sum(m.propellant_used_kg for m in maneuvers)
    final_mass_kg = seg_final_ei.final_mass
    total_tof_days = seg_final_ei.final_jd - utc_to_jd_tdb(launch_utc)

    converged = (
        abs(ei_alt_km - EI_ALT_KM) < 1.0
        and abs(ei_fpa_deg - (-6.50)) < 0.3
        and abs(flyby_alt_km - 6545.0) < 150.0
        and final_mass_kg > sc.dry_mass_kg
    )

    print(
        f"  [Artemis II] HEO ha={heo_apogee_km:,.1f} km | TLI dV={rec_tli.dv_mag_ms:.2f} m/s ({rec_tli.burn_duration_s:.1f} s) | "
        f"RTC dV={rec_rtc.dv_mag_ms:.2f} m/s ({rec_rtc.burn_duration_s:.1f} s) | "
        f"Flyby={flyby_alt_km:,.1f} km ({flyby_utc_act}) | Max Earth={max_earth_dist_km:,.1f} km | "
        f"EI={ei_alt_km:.2f} km, v={ei_speed_kms:.3f} km/s, FPA={ei_fpa_deg:.2f} deg | converged={converged}",
        flush=True,
    )

    summary: dict[str, Any] = {
        "mission_id": "ARTEMIS_2",
        "name_cn": "阿尔忒弥斯二号",
        "name_en": "Artemis II (Orion CM-003 Integrity / ESM-2)",
        "launch_utc": launch_utc,
        "heo_apogee_km": round(heo_apogee_km, 1),
        "tli_utc": rec_tli.ignition_utc,
        "tli_duration_s": round(rec_tli.burn_duration_s, 1),
        "tli_dv_ms": round(rec_tli.dv_mag_ms, 2),
        "flyby_utc": flyby_utc_act,
        "flyby_alt_km": round(flyby_alt_km, 1),
        "max_earth_dist_km": round(max_earth_dist_km, 1),
        "ei_utc": jd_tdb_to_utc_iso(seg_final_ei.final_jd),
        "ei_alt_km": round(ei_alt_km, 2),
        "ei_speed_kms": round(ei_speed_kms, 3),
        "ei_fpa_deg": round(ei_fpa_deg, 2),
        "ei_epoch_offset_h": round(ei_offset_h, 2),
        "total_tof_days": round(total_tof_days, 3),
        "total_dv_ms": round(total_dv_ms, 2),
        "spacecraft_dv_ms": round(total_dv_ms, 2),
        "propellant_used_kg": round(total_prop_kg, 2),
        "initial_mass_kg": sc.mass_kg,
        "final_mass_kg": round(final_mass_kg, 2),
        "converged": converged,
    }

    return MissionResult(
        mission_id="ARTEMIS_2",
        folder_name="ARTEMIS_2",
        name_cn="阿尔忒弥斯二号",
        name_en="Artemis II (Orion CM-003 Integrity / ESM-2)",
        object_id="2026-069A",
        launch_utc=launch_utc,
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
        converged=converged,
    )


# ---------------------------------------------------------------------------
# Verification Plotting
# ---------------------------------------------------------------------------

def plot_artemis_mission(res: MissionResult, ephem: DE440Ephemeris, out_path: pathlib.Path) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.2), dpi=160)
    fig.patch.set_facecolor("#0b1120")
    for ax in axes:
        ax.set_facecolor("#0f172a")
        ax.tick_params(colors="#cbd5e1", labelsize=8.5)
        for spine in ax.spines.values():
            spine.set_color("#334155")

    cmap = plt.get_cmap("tab10")
    t0_jd = res.segments[0].jd_tdb[0]

    for idx, seg in enumerate(res.segments):
        color = cmap(idx % 10)
        r_e = seg.r_km
        jds = seg.jd_tdb
        r_syn = np.zeros_like(r_e)
        d_e = np.linalg.norm(r_e, axis=1)
        d_m = np.zeros(len(jds))
        for i in range(len(jds)):
            rm, vm = ephem.moon_geocentric_state(float(jds[i]))
            r_syn[i] = eme2000_to_synodic(r_e[i], rm, vm, center="earth")
            d_m[i] = float(np.linalg.norm(r_e[i] - rm))

        axes[0].plot(r_e[:, 0] / 1e3, r_e[:, 1] / 1e3, color=color, lw=1.3, label=seg.phase)
        axes[1].plot(r_syn[:, 0] / 1e3, r_syn[:, 1] / 1e3, color=color, lw=1.3)
        axes[2].plot((jds - t0_jd), d_e / 1e3, color=color, lw=1.3)
        axes[2].plot((jds - t0_jd), d_m / 1e3, color=color, lw=0.9, ls="--", alpha=0.75)

    axes[0].scatter([0], [0], s=40, c="#38bdf8", zorder=5)
    axes[1].scatter([0], [0], s=40, c="#38bdf8", zorder=5, label="Earth")
    axes[1].scatter([384.4], [0], s=22, c="#e2e8f0", zorder=5, label="Moon (~384.4k km)")

    axes[0].set_title(f"{res.summary['name_en']} — EME2000 XY", color="#f8fafc", fontsize=10)
    axes[0].set_xlabel("X (×10³ km)", color="#cbd5e1")
    axes[0].set_ylabel("Y (×10³ km)", color="#cbd5e1")
    axes[0].axis("equal")

    axes[1].set_title("Earth-Moon Rotating (Synodic) XY", color="#f8fafc", fontsize=10)
    axes[1].set_xlabel("X_syn (×10³ km)", color="#cbd5e1")
    axes[1].set_ylabel("Y_syn (×10³ km)", color="#cbd5e1")
    axes[1].axis("equal")

    axes[2].set_title("Earth (solid) & Moon (dashed) Range", color="#f8fafc", fontsize=10)
    axes[2].set_xlabel("Elapsed Time (days)", color="#cbd5e1")
    axes[2].set_ylabel("Distance (×10³ km)", color="#cbd5e1")
    axes[2].grid(color="#1e293b", lw=0.6)

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, facecolor=fig.get_facecolor())
    plt.close(fig)
