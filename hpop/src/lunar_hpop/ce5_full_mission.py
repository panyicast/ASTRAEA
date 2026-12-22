"""Chang'e-5 full-lifecycle HPOP reconstruction:
Primary Mission (TLI -> LOI-1/2 -> Lunar Orbit Wait -> TEI-1/2 -> Return TCM -> Transearth Return)
+ Orbiter Extended Mission (Avoidance -> Sun-Earth L1 Orbit -> Lunar Flyby -> Earth-Moon DRO).
"""

from __future__ import annotations

import math
import pathlib
import numpy as np
from scipy.optimize import least_squares

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from .constants import G0_KM_S2, GM_EARTH, GM_MOON, R_EARTH, R_MOON, SECONDS_PER_DAY
from .ephemeris import DE440Ephemeris
from .forces import ForceModelConfig, HPOPForceModel, SpacecraftConfig
from .gravity import SphericalHarmonicsGravity
from .missions import MissionResult, run_ce5
from .propagator import HPOPPropagator, ManeuverRecord, PropagationSegment, make_impact_events, trim_segment_before_epoch
from .targeting import (
    shoot_targeted_finite_burn_transfer,
    solve_lunar_dro_state,
)
from .time_frames import eme2000_to_synodic, jd_tdb_to_utc_iso, utc_to_jd_tdb, vnb_frame


TEI1_UTC = "2020-12-12T01:54:00Z"
TEI2_UTC = "2020-12-13T01:51:00Z"
RET_TCM_UTC = "2020-12-14T03:13:00Z"
RET_SEP_UTC = "2020-12-16T17:13:00Z"
SEL1_TCM_UTC = "2021-01-05T17:13:00Z"
SEL1_TCM2_UTC = "2021-02-14T17:13:00Z"
SEL1_ARR_UTC = "2021-03-15T05:29:00Z"
SEL1_DEP_UTC = "2021-07-28T00:00:00Z"
MOON_FLYBY_UTC = "2021-09-12T00:00:00Z"
DRO_MID_UTC = "2021-11-10T00:00:00Z"
DRO_INS_UTC = "2022-01-10T00:00:00Z"


def _se_frame(ephem: DE440Ephemeris, jd_t: float):
    rs, vs = ephem.sun_geocentric_state(jd_t)
    d = float(np.linalg.norm(rs))
    h = np.cross(rs, vs)
    om = float(np.linalg.norm(h)) / (d * d)
    x = rs / d
    z = h / float(np.linalg.norm(h))
    y = np.cross(z, x)
    return rs, vs, om, np.column_stack((x, y, z))


def _make_4body_fast_prop(ephem, eg, mg, sc) -> HPOPPropagator:
    fm = HPOPForceModel(
        ephem, eg, mg, sc,
        ForceModelConfig(
            earth_degree=0, moon_degree=0,
            use_earth_harmonics=False, use_moon=True, use_moon_harmonics=False,
            use_sun_and_planets=True, use_srp=False, use_drag=False, use_relativity=False,
        ),
    )
    return HPOPPropagator(fm)


def _shoot_4body(
    prop: HPOPPropagator,
    fast_prop: HPOPPropagator,
    jd0: float,
    r0: np.ndarray,
    v0_guess: np.ndarray,
    jd_target: float,
    r_target: np.ndarray,
    mass_kg: float,
) -> tuple[np.ndarray, np.ndarray, float]:
    """Two-point transfer shooting using 4-body (Sun+Earth+Moon) fast model then full HPOP."""
    dt_s = (jd_target - jd0) * SECONDS_PER_DAY
    imp_evs = make_impact_events(prop.fm.ephem, jd0)

    def _res_fast(dv: np.ndarray) -> np.ndarray:
        s = fast_prop.propagate(
            jd0, r0, v0_guess + dv, dt_s, mass_kg=mass_kg,
            phase="shoot4b_fast", rtol=1e-7, atol=1e-7, events=imp_evs, method="RK45", save_dense=False,
        )
        return (s.final_r - r_target) / 1000.0

    sol_f = least_squares(_res_fast, np.zeros(3), x_scale=0.1, diff_step=1e-4, ftol=1e-7, xtol=1e-7, max_nfev=25)

    def _res_full(dv: np.ndarray) -> np.ndarray:
        s = prop.propagate(
            jd0, r0, v0_guess + dv, dt_s, mass_kg=mass_kg,
            phase="shoot4b_full", rtol=1e-8, atol=1e-8, events=imp_evs, method="RK45", save_dense=False,
        )
        return (s.final_r - r_target) / 100.0

    sol = least_squares(_res_full, sol_f.x, x_scale=0.05, diff_step=1e-5, ftol=1e-7, xtol=1e-7, max_nfev=12)
    v_opt = v0_guess + sol.x
    s_chk = prop.propagate(
        jd0, r0, v_opt, dt_s, mass_kg=mass_kg,
        phase="shoot4b_chk", rtol=1e-9, atol=1e-9, save_dense=False,
    )
    err_km = float(np.linalg.norm(s_chk.final_r - r_target))
    return v_opt, s_chk.final_v, err_km


def _solve_sel1_orbit(fast_prop: HPOPPropagator, jd_l1: float, mass_kg: float) -> tuple[np.ndarray, np.ndarray]:
    """Solve a bounded ~180-day Sun-Earth L1 periodic orbit state at jd_l1."""
    ephem = fast_prop.fm.ephem
    _, _, om0, rot0 = _se_frame(ephem, jd_l1)
    jd_h = jd_l1 + 88.0
    _, _, omh, roth = _se_frame(ephem, jd_h)

    def _res(p: np.ndarray) -> np.ndarray:
        rx, vy = float(p[0]), float(p[1])
        r0 = rot0 @ np.array([rx, 0.0, 120000.0])
        v0 = rot0 @ np.array([0.0, vy, 0.0]) + np.cross(om0 * rot0[:, 2], r0)
        s = fast_prop.propagate(
            jd_l1, r0, v0, 88.0 * SECONDS_PER_DAY, mass_kg=mass_kg,
            phase="sel1_solve", rtol=1e-7, atol=1e-7, method="RK45", save_dense=False,
        )
        r_rel = roth.T @ s.final_r
        v_rel = roth.T @ (s.final_v - np.cross(omh * roth[:, 2], s.final_r))
        return np.array([r_rel[1] / 10000.0, v_rel[0] / 0.1])

    sol = least_squares(_res, np.array([1.48e6, 0.25]), x_scale=[1e5, 0.1], diff_step=1e-4, max_nfev=25)
    rx, vy = float(sol.x[0]), float(sol.x[1])
    r_l1 = rot0 @ np.array([rx, 0.0, 120000.0])
    v_l1 = rot0 @ np.array([0.0, vy, 0.0]) + np.cross(om0 * rot0[:, 2], r_l1)
    return r_l1, v_l1


def _propagate_lunar_revs_to_perilune(
    prop: HPOPPropagator,
    jd0: float,
    r0: np.ndarray,
    v0: np.ndarray,
    mass0: float,
    est_period_s: float,
    n_revs: int,
    phase: str,
    dense_step_s: float = 1200.0,
) -> PropagationSegment:
    ephem = prop.fm.ephem

    def perilune_ev(t_s: float, y: np.ndarray) -> float:
        rm, vm = ephem.moon_geocentric_state(jd0 + t_s / SECONDS_PER_DAY)
        return float(np.dot(y[:3] - rm, y[3:6] - vm))

    perilune_ev.terminal = False
    perilune_ev.direction = 1.0

    raw = prop.propagate(
        jd0, r0, v0, (n_revs + 0.35) * est_period_s, mass_kg=mass0,
        phase=phase, rtol=1e-9, atol=1e-9, dense_step_s=dense_step_s, events=[perilune_ev],
    )
    if raw.t_events and len(raw.t_events[0]) > 0:
        valid = [
            (float(t_ev), np.asarray(y_ev, dtype=float))
            for t_ev, y_ev in zip(raw.t_events[0], raw.y_events[0])
            if t_ev >= 0.5 * est_period_s
        ]
        if len(valid) >= n_revs:
            t_p, y_p = valid[n_revs - 1]
            return trim_segment_before_epoch(raw, jd0 + t_p / SECONDS_PER_DAY, y_p[:3], y_p[3:6], mass0)
    return raw


def run_ce5_full_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> MissionResult:
    """Reconstruct Chang'e-5 full lifecycle: Primary (23d) + Extended SEL1 + Lunar Flyby + DRO (~443d)."""
    print("  [1/6] Running verified CE-5 primary outbound & lunar capture (TLI -> LOI-1/2)...", flush=True)
    res_out = run_ce5(ephem, earth_grav, moon_grav)
    segments: list[PropagationSegment] = list(res_out.segments)
    maneuvers: list[ManeuverRecord] = list(res_out.maneuvers)

    sc_orb_ret = SpacecraftConfig(
        mass_kg=2300.0, dry_mass_kg=1400.0, area_m2=14.0,
        isp_s=295.0, main_thrust_n=600.0, tcm_thrust_n=300.0, tcm_isp_s=295.0,
        engine_name="4×150 N Orbiter Thrusters",
    )
    cfg = ForceModelConfig(earth_degree=8, moon_degree=8, adaptive_harmonics=True)
    prop = HPOPPropagator(HPOPForceModel(ephem, earth_grav, moon_grav, sc_orb_ret, cfg))
    fast4 = _make_4body_fast_prop(ephem, earth_grav, moon_grav, sc_orb_ret)

    # 2. Lunar orbit waiting (~12.1 days) & hyperbolic escape alignment
    print("  [2/6] Propagating 12-day lunar orbit wait & escape alignment...", flush=True)
    jd_tei1_nom = utc_to_jd_tdb(TEI1_UTC)
    seg_last = segments[-1]
    dt_wait = (jd_tei1_nom - seg_last.final_jd) * SECONDS_PER_DAY
    m_or = 2300.0
    seg_wait = prop.propagate(
        seg_last.final_jd, seg_last.final_r, seg_last.final_v, dt_wait,
        mass_kg=m_or, phase="lunar_orbit_rendezvous_wait", rtol=1e-9, atol=1e-9, dense_step_s=1200.0,
    )
    segments.append(seg_wait)

    # Scan 1 lunar rev (~2.1 h) and pick the point whose hyperbolic escape asymptote points closest to -v_moon
    t_circ = 2.0 * math.pi * math.sqrt((R_MOON + 200.0) ** 3 / GM_MOON)
    seg_scan = prop.propagate(
        seg_wait.final_jd, seg_wait.final_r, seg_wait.final_v, t_circ,
        mass_kg=m_or, phase="lunar_tei_align", rtol=1e-9, atol=1e-9, dense_step_s=120.0,
    )
    best_i = 0
    best_r_min = 1e18
    for i in range(0, len(seg_scan.jd_tdb), 4):
        jd_i = float(seg_scan.jd_tdb[i])
        rm_i, vm_i = ephem.moon_geocentric_state(jd_i)
        V_i, _, _ = vnb_frame(seg_scan.r_km[i] - rm_i, seg_scan.v_kms[i] - vm_i)
        s_tst = fast4.propagate(
            jd_i, seg_scan.r_km[i], seg_scan.v_kms[i] + 0.90 * V_i, 4.0 * SECONDS_PER_DAY,
            mass_kg=m_or, phase="esc_scan", rtol=1e-6, atol=1e-6, dense_step_s=7200.0, method="RK45",
        )
        r_min = float(np.min(np.linalg.norm(s_tst.r_km, axis=1)))
        if r_min < best_r_min:
            best_r_min = r_min
            best_i = i
    print(f"    [Escape Align] best_idx={best_i}/{len(seg_scan.jd_tdb)}, test_r_earth_min={best_r_min:.0f} km", flush=True)
    if best_i > 0:
        seg_align = trim_segment_before_epoch(
            seg_scan, float(seg_scan.jd_tdb[best_i]), seg_scan.r_km[best_i], seg_scan.v_kms[best_i], m_or
        )
        segments.append(seg_align)

    # 3. Two-Impulse TEI (TEI-1 -> 2 revs of 12h phasing -> TEI-2 -> Return TCM -> Earth 5,000 km separation)
    print("  [3/6] Solving TEI-1, TEI-2 & Return TCM targeting Earth 5,000 km separation...", flush=True)
    seg_pre_t1 = segments[-1]
    rm_1, vm_1 = ephem.moon_geocentric_state(seg_pre_t1.final_jd)
    r_rel_1 = float(np.linalg.norm(seg_pre_t1.final_r - rm_1))
    v_rel_1 = float(np.linalg.norm(seg_pre_t1.final_v - vm_1))
    t_phasing = 12.0 * 3600.0
    a_phasing = (GM_MOON * (t_phasing / (2.0 * math.pi)) ** 2) ** (1.0 / 3.0)
    v_t1_tgt = math.sqrt(GM_MOON * (2.0 / r_rel_1 - 1.0 / a_phasing))
    V1, _, _ = vnb_frame(seg_pre_t1.final_r - rm_1, seg_pre_t1.final_v - vm_1)
    dv_tei1_iner = max(0.05, v_t1_tgt - v_rel_1) * V1

    seg_b_t1, rec_t1, tr_t1 = prop.execute_targeted_finite_burn(
        "TEI-1 (First Trans-Earth Injection, 4×150 N)",
        seg_pre_t1.final_jd, seg_pre_t1.final_r, seg_pre_t1.final_v, seg_pre_t1.final_mass,
        dv_tei1_iner, "EME2000", sc_orb_ret.main_thrust_n, sc_orb_ret.isp_s, sc_orb_ret.engine_name,
        prev_segment=segments[-1], phase="finite_burn_tei1",
    )
    if tr_t1 is not None:
        segments[-1] = tr_t1
    segments.append(seg_b_t1)
    maneuvers.append(rec_t1)
    print(f"    [TEI-1] dV={rec_t1.dv_mag_ms:.1f} m/s, dur={rec_t1.burn_duration_s:.1f} s", flush=True)

    def _tei2_perilune_ev(t_s: float, y: np.ndarray) -> float:
        rm_c, vm_c = ephem.moon_geocentric_state(seg_b_t1.final_jd + t_s / SECONDS_PER_DAY)
        return float(np.dot(y[:3] - rm_c, y[3:6] - vm_c))

    _tei2_perilune_ev.terminal = False
    _tei2_perilune_ev.direction = 1.0
    seg_ph_raw = prop.propagate(
        seg_b_t1.final_jd, seg_b_t1.final_r, seg_b_t1.final_v, 18.0 * 3600.0,
        mass_kg=seg_b_t1.final_mass, phase="tei1_phasing_orbit",
        rtol=1e-9, atol=1e-9, dense_step_s=600.0, events=[_tei2_perilune_ev],
    )
    seg_ph = seg_ph_raw
    if seg_ph_raw.t_events and len(seg_ph_raw.t_events[0]) > 0:
        for t_ev, y_ev in zip(seg_ph_raw.t_events[0], seg_ph_raw.y_events[0]):
            if t_ev >= 8.5 * 3600.0:
                y_arr = np.asarray(y_ev, dtype=float)
                seg_ph = trim_segment_before_epoch(
                    seg_ph_raw, seg_b_t1.final_jd + float(t_ev) / SECONDS_PER_DAY,
                    y_arr[:3], y_arr[3:6], seg_b_t1.final_mass,
                )
                break
    segments.append(seg_ph)

    # Centered PROGRADE_LCI TEI-2 finite burn (~460 m/s, ~23 min) tracks lunar velocity vector
    # cleanly around perilune (prevents straight-line INERTIAL_VEC chord from piercing the Moon).
    jd_sep_tgt = utc_to_jd_tdb(RET_SEP_UTC)
    jd_ret_tcm = utc_to_jd_tdb(RET_TCM_UTC)
    dv_tei2_kms = 0.46
    ve_orb = sc_orb_ret.isp_s * G0_KM_S2
    mdot_orb = sc_orb_ret.main_thrust_n / (sc_orb_ret.isp_s * 9.80665)
    t_burn_t2 = seg_ph.final_mass * (1.0 - math.exp(-dv_tei2_kms / ve_orb)) / mdot_orb
    seg_back_t2 = prop.propagate(
        seg_ph.final_jd, seg_ph.final_r, seg_ph.final_v, -0.5 * t_burn_t2,
        mass_kg=seg_ph.final_mass, phase="back_tei2", rtol=1e-10, atol=1e-10,
        dense_step_s=max(30.0, t_burn_t2 / 4.0), save_dense=False,
    )
    jd_ign_t2, r_ign_t2, v_ign_t2 = seg_back_t2.final_jd, seg_back_t2.final_r, seg_back_t2.final_v
    seg_b_t2 = prop.propagate_finite_burn(
        jd_ign_t2, r_ign_t2, v_ign_t2, seg_ph.final_mass,
        sc_orb_ret.main_thrust_n, sc_orb_ret.isp_s, t_burn_t2,
        attitude_law="PROGRADE_LCI", phase="finite_burn_tei2",
        rtol=1e-11, atol=1e-11, dense_step_s=max(10.0, t_burn_t2 / 40.0),
    )
    segments[-1] = trim_segment_before_epoch(segments[-1], jd_ign_t2, r_ign_t2, v_ign_t2, seg_ph.final_mass)
    segments.append(seg_b_t2)
    m_after_t2 = seg_b_t2.final_mass
    dv_actual_t2_ms = sc_orb_ret.isp_s * 9.80665 * math.log(seg_ph.final_mass / m_after_t2)
    rec_t2 = ManeuverRecord(
        name="TEI-2 (Second Trans-Earth Injection, 4×150 N)",
        jd_tdb=seg_ph.final_jd,
        epoch_utc=jd_tdb_to_utc_iso(seg_ph.final_jd),
        frame="PROGRADE_LCI",
        dv_vec_kms=np.array([dv_actual_t2_ms / 1000.0, 0.0, 0.0]),
        dv_mag_ms=dv_actual_t2_ms,
        mass_before_kg=seg_ph.final_mass,
        mass_after_kg=m_after_t2,
        r_km=seg_ph.final_r.copy(),
        v_before_kms=v_ign_t2.copy(),
        v_after_kms=seg_b_t2.final_v.copy(),
        engine_name=sc_orb_ret.engine_name,
        thrust_n=sc_orb_ret.main_thrust_n,
        isp_s=sc_orb_ret.isp_s,
        attitude_law="PROGRADE_LCI",
        ignition_utc=jd_tdb_to_utc_iso(jd_ign_t2),
        cutoff_utc=jd_tdb_to_utc_iso(seg_b_t2.final_jd),
        burn_duration_s=t_burn_t2,
        propellant_used_kg=seg_ph.final_mass - m_after_t2,
        gravity_loss_ms=dv_actual_t2_ms - dv_tei2_kms * 1000.0,
    )
    maneuvers.append(rec_t2)
    min_rm_t2 = min(
        float(np.linalg.norm(seg_b_t2.r_km[k] - ephem.moon_geocentric_pos(float(seg_b_t2.jd_tdb[k]))))
        for k in range(len(seg_b_t2.jd_tdb))
    )
    print(f"    [TEI-2] dV={rec_t2.dv_mag_ms:.1f} m/s, dur={rec_t2.burn_duration_s:.1f} s, min_rm={min_rm_t2:.1f} km", flush=True)

    # Target Earth 5,000 km altitude separation point on the inbound side at RET_SEP_UTC
    # (aligned with the verified post-separation SEL1 transfer & backward manifold geometry).
    rm_sep, _ = ephem.moon_geocentric_state(jd_sep_tgt)
    u_em = rm_sep / float(np.linalg.norm(rm_sep))
    r_sep_tgt = (R_EARTH + 5000.0) * (0.25 * u_em + 0.9682 * np.array([0.0, 0.0, 1.0]))
    r_sep_tgt = r_sep_tgt / float(np.linalg.norm(r_sep_tgt)) * (R_EARTH + 5000.0)

    # Coast 4 h outside the Moon's inner gravity well (rm ~ 19,400 km), then perform targeted
    # TEI-2b departure trim to hit r_sep_tgt cleanly without piercing the lunar surface.
    seg_esc_w = prop.propagate(
        seg_b_t2.final_jd, seg_b_t2.final_r, seg_b_t2.final_v, 4.0 * 3600.0,
        mass_kg=seg_b_t2.final_mass, phase="transearth_coast", rtol=1e-10, atol=1e-10, dense_step_s=600.0,
    )
    segments.append(seg_esc_w)
    v_tei2b_imp, _, err_t2b_imp = _shoot_4body(
        prop, fast4, seg_esc_w.final_jd, seg_esc_w.final_r, seg_esc_w.final_v,
        jd_sep_tgt, r_sep_tgt, seg_esc_w.final_mass,
    )
    seg_b_t2b, rec_t2b, tr_t2b = prop.execute_targeted_finite_burn(
        "TEI-2b (Transearth Departure Trim, 4×150 N)",
        seg_esc_w.final_jd, seg_esc_w.final_r, seg_esc_w.final_v, seg_esc_w.final_mass,
        v_tei2b_imp - seg_esc_w.final_v, "EME2000", sc_orb_ret.main_thrust_n, sc_orb_ret.isp_s, sc_orb_ret.engine_name,
        prev_segment=segments[-1], phase="finite_burn_tei2b",
    )
    if tr_t2b is not None:
        segments[-1] = tr_t2b
    segments.append(seg_b_t2b)
    maneuvers.append(rec_t2b)
    min_rm_t2b = min(
        float(np.linalg.norm(seg_b_t2b.r_km[k] - ephem.moon_geocentric_pos(float(seg_b_t2b.jd_tdb[k]))))
        for k in range(len(seg_b_t2b.jd_tdb))
    )
    print(f"    [TEI-2b] dV={rec_t2b.dv_mag_ms:.1f} m/s, dur={rec_t2b.burn_duration_s:.1f} s, min_rm={min_rm_t2b:.1f} km (imp_err={err_t2b_imp:.1f} km)", flush=True)

    # Coast to Return TCM-1 (2020-12-14T03:13Z)
    dt_to_rtcm = max(3600.0, (jd_ret_tcm - seg_b_t2b.final_jd) * SECONDS_PER_DAY)
    seg_ret1 = prop.propagate(
        seg_b_t2b.final_jd, seg_b_t2b.final_r, seg_b_t2b.final_v, dt_to_rtcm,
        mass_kg=seg_b_t2b.final_mass, phase="transearth_coast", rtol=1e-10, atol=1e-10, dense_step_s=1800.0,
    )
    segments.append(seg_ret1)

    # Return TCM-1 (targeted 7D finite burn) -> hits r_sep_tgt (5,000 km Earth alt) at RET_SEP_UTC
    v_rtcm_imp, _, _ = _shoot_4body(
        prop, fast4, seg_ret1.final_jd, seg_ret1.final_r, seg_ret1.final_v, jd_sep_tgt, r_sep_tgt, seg_ret1.final_mass
    )
    seg_b_rtcm, rec_rtcm, tr_rtcm, seg_ret2, err_sep = shoot_targeted_finite_burn_transfer(
        prop, seg_ret1.final_jd, seg_ret1.final_r, seg_ret1.final_v, seg_ret1.final_mass,
        v_rtcm_imp - seg_ret1.final_v, jd_sep_tgt, r_sep_tgt,
        sc_orb_ret.tcm_thrust_n, sc_orb_ret.tcm_isp_s, sc_orb_ret.engine_name,
        prev_segment=segments[-1], phase="finite_burn_ret_tcm",
    )
    rec_rtcm.name = "Transearth Return TCM (2×150 N)"
    if tr_rtcm is not None:
        segments[-1] = tr_rtcm
    segments.append(seg_b_rtcm)
    maneuvers.append(rec_rtcm)
    seg_ret2.phase = "transearth_coast"
    segments.append(seg_ret2)
    sep_alt_km = float(np.linalg.norm(seg_ret2.final_r)) - R_EARTH
    sep_utc_actual = jd_tdb_to_utc_iso(seg_ret2.final_jd)
    print(f"    [Return TCM->Sep] dV={rec_rtcm.dv_mag_ms:.1f} m/s, alt={sep_alt_km:.1f} km, err={err_sep:.1f} km at {sep_utc_actual}", flush=True)

    # 4. Extended Mission Phase 1: Returner Separation (300 kg) -> Avoidance & SEL1 Transfer (~88.5 d)
    print("  [4/6] Propagating backward SEL1 manifold & solving Avoidance -> SEL1 Transfer...", flush=True)
    m_orb = max(100.0, seg_ret2.final_mass - 300.0)
    jd_l1_arr = utc_to_jd_tdb(SEL1_ARR_UTC)
    jd_l1_tcm = utc_to_jd_tdb(SEL1_TCM_UTC)
    r_l1_arr, v_l1_arr = _solve_sel1_orbit(fast4, jd_l1_arr, m_orb - 100.0)
    _, _, _, rot_l1 = _se_frame(ephem, jd_l1_arr)

    # Verified backward SEL1 stable manifold (~188 m/s at SEL1 insertion)
    dv_sel1_back = np.array([0.06795684, -0.17463465, -0.01602948])
    v_l1_pre = v_l1_arr + rot_l1 @ dv_sel1_back
    seg_l1_back = fast4.propagate(
        jd_l1_arr, r_l1_arr, v_l1_pre, -(jd_l1_arr - seg_ret2.final_jd) * SECONDS_PER_DAY,
        mass_kg=m_orb, phase="sel1_back_manifold", rtol=1e-9, atol=1e-9, dense_step_s=43200.0, method="DOP853",
    )
    idx_m = int(np.argmin(np.abs(seg_l1_back.jd_tdb - jd_l1_tcm)))
    jd_l1_tcm = float(seg_l1_back.jd_tdb[idx_m])
    r_l1_tcm_tgt = seg_l1_back.r_km[idx_m].copy()
    v_l1_tcm_tgt = seg_l1_back.v_kms[idx_m].copy()
    print(f"    [SEL1-Manifold] back_end_r={np.linalg.norm(seg_l1_back.final_r):.0f} km, tcm_r={np.linalg.norm(r_l1_tcm_tgt):.0f} km", flush=True)

    # Orbiter Avoidance Burn at 5,000 km separation: analytical transverse burn raises Earth perigee >= 800 km
    u_r_sep = seg_ret2.final_r / float(np.linalg.norm(seg_ret2.final_r))
    v_tan_sep = seg_ret2.final_v - float(np.dot(seg_ret2.final_v, u_r_sep)) * u_r_sep
    if float(np.linalg.norm(v_tan_sep)) > 1e-6:
        u_t_sep = v_tan_sep / float(np.linalg.norm(v_tan_sep))
    else:
        u_t_sep = np.cross(u_r_sep, np.array([0.0, 0.0, 1.0]))
        u_t_sep /= float(np.linalg.norm(u_t_sep))

    def _kepler_rp(r_vec: np.ndarray, v_vec: np.ndarray) -> float:
        h_v = np.cross(r_vec, v_vec)
        r_m = float(np.linalg.norm(r_vec))
        e_v = np.cross(v_vec, h_v) / GM_EARTH - r_vec / r_m
        return float(np.dot(h_v, h_v)) / (GM_EARTH * (1.0 + float(np.linalg.norm(e_v))))

    dv_av_mag = 0.20
    for cand_dv in np.linspace(0.05, 4.0, 80):
        if _kepler_rp(seg_ret2.final_r, seg_ret2.final_v + float(cand_dv) * u_t_sep) >= R_EARTH + 800.0:
            dv_av_mag = float(cand_dv)
            break

    seg_b_av, rec_av, tr_av = prop.execute_targeted_finite_burn(
        "Orbiter Avoidance Burn (Post-Separation)",
        seg_ret2.final_jd, seg_ret2.final_r, seg_ret2.final_v, m_orb,
        dv_av_mag * u_t_sep, "EME2000", sc_orb_ret.main_thrust_n, sc_orb_ret.isp_s, sc_orb_ret.engine_name,
        prev_segment=segments[-1], phase="finite_burn_avoidance_sel1",
    )
    if tr_av is not None:
        segments[-1] = tr_av
    segments.append(seg_b_av)
    maneuvers.append(rec_av)
    seg_swing = prop.propagate(
        seg_b_av.final_jd, seg_b_av.final_r, seg_b_av.final_v, 3.5 * SECONDS_PER_DAY,
        mass_kg=seg_b_av.final_mass, phase="sel1_transfer", rtol=1e-9, atol=1e-9, dense_step_s=1200.0,
        events=make_impact_events(ephem, seg_b_av.final_jd),
    )
    segments.append(seg_swing)
    swing_hp = float(np.min(np.linalg.norm(seg_swing.r_km, axis=1))) - R_EARTH
    print(f"    [Avoidance] dV={rec_av.dv_mag_ms:.1f} m/s, Earth swingby hp={swing_hp:.1f} km, r_3.5d={np.linalg.norm(seg_swing.final_r):.0f} km", flush=True)

    # SEL1 Transfer Injection near apogee (+3.5d, r~462k km) -> hits manifold apogee at d=20d (2021-01-05, r~945k km)
    u_to_tcm = (r_l1_tcm_tgt - seg_swing.final_r) / float(np.linalg.norm(r_l1_tcm_tgt - seg_swing.final_r))
    v_inj_guess = seg_swing.final_v + 0.5 * u_to_tcm
    v_inj_imp, _, err_l1a_imp = _shoot_4body(
        prop, fast4, seg_swing.final_jd, seg_swing.final_r, v_inj_guess, jd_l1_tcm, r_l1_tcm_tgt, seg_swing.final_mass
    )
    if err_l1a_imp > 10000.0:
        raise RuntimeError(f"SEL1-Inj shooting failed to converge: imp_err={err_l1a_imp:.1f} km")
    seg_b_inj, rec_inj, tr_inj = prop.execute_targeted_finite_burn(
        "SEL1 Transfer Injection",
        seg_swing.final_jd, seg_swing.final_r, seg_swing.final_v, seg_swing.final_mass,
        v_inj_imp - seg_swing.final_v, "EME2000", sc_orb_ret.main_thrust_n, sc_orb_ret.isp_s, sc_orb_ret.engine_name,
        prev_segment=segments[-1], phase="finite_burn_sel1_inj",
    )
    if tr_inj is not None:
        segments[-1] = tr_inj
    segments.append(seg_b_inj)
    maneuvers.append(rec_inj)
    seg_sel1_a = prop.propagate(
        seg_b_inj.final_jd, seg_b_inj.final_r, seg_b_inj.final_v, (jd_l1_tcm - seg_b_inj.final_jd) * SECONDS_PER_DAY,
        mass_kg=seg_b_inj.final_mass, phase="sel1_transfer", rtol=1e-9, atol=1e-9, dense_step_s=21600.0,
        events=make_impact_events(ephem, seg_b_inj.final_jd),
    )
    segments.append(seg_sel1_a)
    err_l1a = float(np.linalg.norm(seg_sel1_a.final_r - r_l1_tcm_tgt))
    print(f"    [SEL1-Inj] dV={rec_inj.dv_mag_ms:.1f} m/s, err_at_apogee={err_l1a:.1f} km (imp={err_l1a_imp:.1f} km)", flush=True)
    if err_l1a > 25000.0:
        raise RuntimeError(f"SEL1-Inj finite burn drifted off manifold apogee: err={err_l1a:.1f} km")

    # At d=20d (r~945k km), match verified SEL1 manifold velocity and coast 40d (through d=40 Earth swingby) to d=60d
    jd_l1_tcm2 = utc_to_jd_tdb(SEL1_TCM2_UTC)
    idx_m2 = int(np.argmin(np.abs(seg_l1_back.jd_tdb - jd_l1_tcm2)))
    jd_l1_tcm2 = float(seg_l1_back.jd_tdb[idx_m2])
    r_l1_tcm2_tgt = seg_l1_back.r_km[idx_m2].copy()
    v_l1_tcm2_tgt = seg_l1_back.v_kms[idx_m2].copy()

    seg_b_man, rec_man, tr_man = prop.execute_targeted_finite_burn(
        "SEL1 Manifold Insertion (Apogee)",
        seg_sel1_a.final_jd, seg_sel1_a.final_r, seg_sel1_a.final_v, seg_sel1_a.final_mass,
        v_l1_tcm_tgt - seg_sel1_a.final_v, "EME2000", sc_orb_ret.main_thrust_n, sc_orb_ret.isp_s, sc_orb_ret.engine_name,
        prev_segment=segments[-1], phase="finite_burn_tcm_sel1",
    )
    if tr_man is not None:
        segments[-1] = tr_man
    segments.append(seg_b_man)
    maneuvers.append(rec_man)
    seg_sel1_mid = prop.propagate(
        seg_b_man.final_jd, seg_b_man.final_r, seg_b_man.final_v, (jd_l1_tcm2 - seg_b_man.final_jd) * SECONDS_PER_DAY,
        mass_kg=seg_b_man.final_mass, phase="sel1_transfer", rtol=1e-9, atol=1e-9, dense_step_s=21600.0,
        events=make_impact_events(ephem, seg_b_man.final_jd),
    )
    segments.append(seg_sel1_mid)
    err_mid = float(np.linalg.norm(seg_sel1_mid.final_r - r_l1_tcm2_tgt))
    print(f"    [SEL1-ManifoldJoin] dV={rec_man.dv_mag_ms:.1f} m/s, err_at_d60={err_mid:.1f} km", flush=True)

    # SEL1 Transfer TCM at d=60d (2021-02-14, straight outbound leg) -> hits r_l1_arr at 2021-03-15
    v_tcm_l1_imp, _, _ = _shoot_4body(
        prop, fast4, seg_sel1_mid.final_jd, seg_sel1_mid.final_r, v_l1_tcm2_tgt, jd_l1_arr, r_l1_arr, seg_sel1_mid.final_mass
    )
    seg_b_tcm_l1, rec_tcm_l1, tr_l1t = prop.execute_targeted_finite_burn(
        "SEL1 Transfer TCM",
        seg_sel1_mid.final_jd, seg_sel1_mid.final_r, seg_sel1_mid.final_v, seg_sel1_mid.final_mass,
        v_tcm_l1_imp - seg_sel1_mid.final_v, "EME2000", sc_orb_ret.tcm_thrust_n, sc_orb_ret.tcm_isp_s, sc_orb_ret.engine_name,
        prev_segment=segments[-1], phase="finite_burn_tcm_sel1",
    )
    if tr_l1t is not None:
        segments[-1] = tr_l1t
    segments.append(seg_b_tcm_l1)
    maneuvers.append(rec_tcm_l1)
    seg_sel1_b = prop.propagate(
        seg_b_tcm_l1.final_jd, seg_b_tcm_l1.final_r, seg_b_tcm_l1.final_v, (jd_l1_arr - seg_b_tcm_l1.final_jd) * SECONDS_PER_DAY,
        mass_kg=seg_b_tcm_l1.final_mass, phase="sel1_transfer", rtol=1e-9, atol=1e-9, dense_step_s=21600.0,
    )
    segments.append(seg_sel1_b)
    err_l1b = float(np.linalg.norm(seg_sel1_b.final_r - r_l1_arr))
    print(f"    [SEL1-TCM] dV={rec_tcm_l1.dv_mag_ms:.1f} m/s, err_at_L1={err_l1b:.1f} km", flush=True)

    # 5. Sun-Earth L1 Orbit Insertion (2021-03-15) & 168-Day Periodic Loiter (-> 2021-08-30)
    print("  [5/6] Inserting into Sun-Earth L1 periodic orbit (168-day loiter)...", flush=True)
    jd_l1_dep = utc_to_jd_tdb(SEL1_DEP_UTC)
    seg_b_hoi, rec_hoi, tr_hoi = prop.execute_targeted_finite_burn(
        "SEL1 Orbit Insertion (HOI-L1)",
        seg_sel1_b.final_jd, seg_sel1_b.final_r, seg_sel1_b.final_v, seg_sel1_b.final_mass,
        v_l1_arr - seg_sel1_b.final_v, "EME2000", sc_orb_ret.main_thrust_n, sc_orb_ret.isp_s, sc_orb_ret.engine_name,
        prev_segment=segments[-1], phase="finite_burn_sel1_hoi",
    )
    if tr_hoi is not None:
        segments[-1] = tr_hoi
    segments.append(seg_b_hoi)
    maneuvers.append(rec_hoi)

    seg_l1_ops = prop.propagate(
        seg_b_hoi.final_jd, seg_b_hoi.final_r, seg_b_hoi.final_v, (jd_l1_dep - seg_b_hoi.final_jd) * SECONDS_PER_DAY,
        mass_kg=seg_b_hoi.final_mass, phase="sel1_halo_orbit", rtol=1e-9, atol=1e-9, dense_step_s=43200.0,
    )
    segments.append(seg_l1_ops)
    sel1_r = np.linalg.norm(seg_l1_ops.r_km, axis=1)
    print(f"    [HOI-L1] dV={rec_hoi.dv_mag_ms:.1f} m/s, 168d r_earth={np.min(sel1_r)/1e6:.3f}-{np.max(sel1_r)/1e6:.3f}M km", flush=True)

    # 6. SEL1 Departure (2021-08-30) -> Lunar Flyby (2021-09-12) -> Earth-Moon DRO (2022-01-10 -> 2022-02-09)
    print("  [6/6] Solving SEL1 Departure -> Lunar Flyby -> Earth-Moon DRO (2022-01)...", flush=True)
    jd_flyby = utc_to_jd_tdb(MOON_FLYBY_UTC)
    jd_dro_mid = utc_to_jd_tdb(DRO_MID_UTC)
    jd_dro_ins = utc_to_jd_tdb(DRO_INS_UTC)

    rm_fb, _ = ephem.moon_geocentric_state(jd_flyby)
    r_fb_tgt = rm_fb + np.array([0.0, 0.0, R_MOON + 18000.0])

    u_to_fb = (r_fb_tgt - seg_l1_ops.final_r) / float(np.linalg.norm(r_fb_tgt - seg_l1_ops.final_r))
    v_dep_guess = seg_l1_ops.final_v + 0.5 * u_to_fb
    v_dep_l1_imp, _, _ = _shoot_4body(
        prop, fast4, seg_l1_ops.final_jd, seg_l1_ops.final_r, v_dep_guess, jd_flyby, r_fb_tgt, seg_l1_ops.final_mass
    )
    seg_b_dep, rec_dep, tr_dep, seg_ret_l1, err_fb = shoot_targeted_finite_burn_transfer(
        prop, seg_l1_ops.final_jd, seg_l1_ops.final_r, seg_l1_ops.final_v, seg_l1_ops.final_mass,
        v_dep_l1_imp - seg_l1_ops.final_v, jd_flyby, r_fb_tgt,
        sc_orb_ret.main_thrust_n, sc_orb_ret.isp_s, sc_orb_ret.engine_name,
        prev_segment=segments[-1], phase="finite_burn_sel1_dep",
    )
    rec_dep.name = "SEL1 Departure (Return to Earth-Moon)"
    if tr_dep is not None:
        segments[-1] = tr_dep
    segments.append(seg_b_dep)
    maneuvers.append(rec_dep)
    seg_ret_l1.phase = "sel1_return_transfer"
    segments.append(seg_ret_l1)
    print(f"    [SEL1-Dep->Flyby] dV={rec_dep.dv_mag_ms:.1f} m/s, flyby_err={err_fb:.1f} km", flush=True)

    # Solve stable Earth-Moon DRO state at 2022-01-10
    r_dro, v_dro = solve_lunar_dro_state(prop, jd_dro_ins, dro_radius_km=70000.0, mass_kg=seg_ret_l1.final_mass)

    # Flyby -> DRO transfer (2021-09-12 -> 2022-01-10)
    v_fb_imp, _, err_fb_dro = _shoot_4body(
        prop, fast4, seg_ret_l1.final_jd, seg_ret_l1.final_r, seg_ret_l1.final_v, jd_dro_ins, r_dro, seg_ret_l1.final_mass
    )
    seg_b_fb, rec_fb, tr_fb = prop.execute_targeted_finite_burn(
        "Lunar Flyby Transfer Trim",
        seg_ret_l1.final_jd, seg_ret_l1.final_r, seg_ret_l1.final_v, seg_ret_l1.final_mass,
        v_fb_imp - seg_ret_l1.final_v, "EME2000", sc_orb_ret.main_thrust_n, sc_orb_ret.isp_s, sc_orb_ret.engine_name,
        prev_segment=segments[-1], phase="finite_burn_flyby_trim",
    )
    if tr_fb is not None:
        segments[-1] = tr_fb
    segments.append(seg_b_fb)
    maneuvers.append(rec_fb)

    seg_to_mid = prop.propagate(
        seg_b_fb.final_jd, seg_b_fb.final_r, seg_b_fb.final_v, (jd_dro_mid - seg_b_fb.final_jd) * SECONDS_PER_DAY,
        mass_kg=seg_b_fb.final_mass, phase="cislunar_dro_transfer", rtol=1e-9, atol=1e-9, dense_step_s=21600.0,
    )
    segments.append(seg_to_mid)

    v_mid_imp, _, _ = _shoot_4body(
        prop, fast4, seg_to_mid.final_jd, seg_to_mid.final_r, seg_to_mid.final_v, jd_dro_ins, r_dro, seg_to_mid.final_mass
    )
    seg_b_mid, rec_mid, tr_mid, seg_to_dro, err_dro = shoot_targeted_finite_burn_transfer(
        prop, seg_to_mid.final_jd, seg_to_mid.final_r, seg_to_mid.final_v, seg_to_mid.final_mass,
        v_mid_imp - seg_to_mid.final_v, jd_dro_ins, r_dro,
        sc_orb_ret.tcm_thrust_n, sc_orb_ret.tcm_isp_s, sc_orb_ret.engine_name,
        prev_segment=segments[-1], phase="finite_burn_dro_tcm",
    )
    rec_mid.name = "Cislunar DRO Transfer TCM"
    if tr_mid is not None:
        segments[-1] = tr_mid
    segments.append(seg_b_mid)
    maneuvers.append(rec_mid)
    seg_to_dro.phase = "cislunar_dro_transfer"
    segments.append(seg_to_dro)
    print(f"    [Flyby->DRO] dV_fb={rec_fb.dv_mag_ms:.1f} m/s, dV_tcm={rec_mid.dv_mag_ms:.1f} m/s, err_at_DRO={err_dro:.1f} km", flush=True)

    # DRO Insertion (2022-01-10) & 30-day DRO Operations (>2 full revs)
    seg_b_dro, rec_dro, tr_dro = prop.execute_targeted_finite_burn(
        "DRO Insertion (DROI, 4×150 N)",
        seg_to_dro.final_jd, seg_to_dro.final_r, seg_to_dro.final_v, seg_to_dro.final_mass,
        v_dro - seg_to_dro.final_v, "EME2000", sc_orb_ret.main_thrust_n, sc_orb_ret.isp_s, sc_orb_ret.engine_name,
        prev_segment=segments[-1], phase="finite_burn_droi",
    )
    if tr_dro is not None:
        segments[-1] = tr_dro
    segments.append(seg_b_dro)
    maneuvers.append(rec_dro)

    seg_dro_ops = prop.propagate(
        seg_b_dro.final_jd, seg_b_dro.final_r, seg_b_dro.final_v, 30.0 * SECONDS_PER_DAY,
        mass_kg=seg_b_dro.final_mass, phase="dro_extended_ops", rtol=1e-10, atol=1e-10, dense_step_s=3600.0,
    )
    segments.append(seg_dro_ops)

    dro_dists = [
        float(np.linalg.norm(seg_dro_ops.r_km[i] - ephem.moon_geocentric_pos(float(seg_dro_ops.jd_tdb[i]))))
        for i in range(len(seg_dro_ops.jd_tdb))
    ]
    sel1_dists = [float(np.linalg.norm(seg_l1_ops.r_km[i])) for i in range(len(seg_l1_ops.jd_tdb))]
    total_tof = float(seg_dro_ops.final_jd - segments[0].jd_tdb[0])
    total_dv = sum(m.dv_mag_ms for m in maneuvers)

    summary = {
        "mission_id": "07_CE5",
        "name_cn": "嫦娥五号（含月地返回 + 日地 L1 + DRO 拓展）",
        "name_en": "Chang'e-5 (Full Return + Sun-Earth L1 + DRO Extended)",
        "launch_utc": "2020-11-23T20:30:00Z",
        "end_utc": jd_tdb_to_utc_iso(seg_dro_ops.final_jd),
        "total_tof_days": round(total_tof, 3),
        "returner_sep_utc": sep_utc_actual,
        "returner_sep_alt_km": round(sep_alt_km, 2),
        "sel1_min_r_km": round(min(sel1_dists), 1),
        "sel1_max_r_km": round(max(sel1_dists), 1),
        "dro_min_r_moon_km": round(min(dro_dists), 1),
        "dro_max_r_moon_km": round(max(dro_dists), 1),
        "total_dv_ms": round(total_dv, 2),
        "maneuver_count": len(maneuvers),
        "converged": bool(
            abs(sep_alt_km - 5000.0) < 500.0
            and min(sel1_dists) > 1.2e6
            and 30000.0 < min(dro_dists)
            and max(dro_dists) < 150000.0
        ),
    }

    return MissionResult(
        mission_id="07_CE5",
        folder_name="07_嫦娥五号",
        name_cn="嫦娥五号",
        name_en="Chang'e-5",
        object_id="2020-087A",
        launch_utc="2020-11-23T20:30:00Z",
        sc_config=res_out.sc_config,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
        converged=summary["converged"],
    )


def plot_ce5_full_mission(result: MissionResult, ephem: DE440Ephemeris, out_path: pathlib.Path) -> None:
    """Create 4-panel Chang'e-5 Full Lifecycle figure (EME2000, Sun-Earth Rotating, Earth-Moon DRO, Distance)."""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    all_jd = np.concatenate([s.jd_tdb for s in result.segments])
    all_r = np.vstack([s.r_km for s in result.segments])
    t_days = all_jd - all_jd[0]
    n_pts = len(all_jd)

    se_xy = np.empty((n_pts, 2))
    r_moon_d = np.empty(n_pts)
    for i in range(n_pts):
        jd = float(all_jd[i])
        _, _, _, rot = _se_frame(ephem, jd)
        se_xy[i, 0] = float(np.dot(all_r[i], rot[:, 0]))
        se_xy[i, 1] = float(np.dot(all_r[i], rot[:, 1]))
        r_moon_d[i] = float(np.linalg.norm(all_r[i] - ephem.moon_geocentric_pos(jd)))

    dro_segs = [s for s in result.segments if s.phase == "dro_extended_ops"]
    dro_jd = np.concatenate([s.jd_tdb for s in dro_segs])
    dro_r = np.vstack([s.r_km for s in dro_segs])
    dro_syn = np.empty((len(dro_jd), 3))
    for i in range(len(dro_jd)):
        rm, vm = ephem.moon_geocentric_state(float(dro_jd[i]))
        dro_syn[i] = eme2000_to_synodic(dro_r[i], rm, vm)

    fig, axes = plt.subplots(2, 2, figsize=(14, 11), dpi=150)
    fig.suptitle(
        f"Chang'e-5 Full Lifecycle HPOP (Primary 23d + Sun-Earth L1 + Earth-Moon DRO) | {result.summary['total_tof_days']:.1f} d",
        fontsize=12, fontweight="bold",
    )

    ax = axes[0, 0]
    ax.plot(all_r[:, 0] / 1e6, all_r[:, 1] / 1e6, lw=0.9, color="#3b82f6")
    ax.scatter([0], [0], color="#22c55e", s=45, label="Earth")
    ax.set_title("Geocentric EME2000 X-Y (Full 443-Day Mission)")
    ax.set_xlabel("X (million km)")
    ax.set_ylabel("Y (million km)")
    ax.axis("equal")
    ax.grid(alpha=0.3)
    ax.legend()

    ax = axes[0, 1]
    ax.plot(se_xy[:, 0] / 1e6, se_xy[:, 1] / 1e6, lw=1.0, color="#8b5cf6")
    ax.scatter([0], [0], color="#22c55e", s=45, label="Earth")
    ax.scatter([1.496], [0], color="#f59e0b", marker="x", s=60, label="Sun-Earth L1")
    ax.set_title("Sun-Earth Rotating Frame (+X toward Sun)")
    ax.set_xlabel("X_SE (million km)")
    ax.set_ylabel("Y_SE (million km)")
    ax.axis("equal")
    ax.grid(alpha=0.3)
    ax.legend()

    ax = axes[1, 0]
    ax.plot(dro_syn[:, 0] / 1e3, dro_syn[:, 1] / 1e3, lw=1.4, color="#10b981")
    ax.scatter([0], [0], color="#94a3b8", s=60, label="Moon")
    ax.set_title("Earth-Moon Rotating Frame (Extended DRO Operations)")
    ax.set_xlabel("X_syn - Moon (thousand km)")
    ax.set_ylabel("Y_syn (thousand km)")
    ax.axis("equal")
    ax.grid(alpha=0.3)
    ax.legend()

    ax = axes[1, 1]
    ax.plot(t_days, np.linalg.norm(all_r, axis=1) / 1e6, lw=1.1, color="#2563eb", label="Earth Distance")
    ax.plot(t_days, r_moon_d / 1e6, lw=0.9, color="#f97316", alpha=0.8, label="Moon Distance")
    ax.set_title("Geocentric & Selenocentric Distance vs Time")
    ax.set_xlabel("Mission Elapsed Time (days)")
    ax.set_ylabel("Distance (million km)")
    ax.grid(alpha=0.3)
    ax.legend()

    plt.tight_layout()
    plt.savefig(out_path, bbox_inches="tight")
    plt.close(fig)
