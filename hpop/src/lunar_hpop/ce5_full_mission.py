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

    sol_f = least_squares(_res_fast, np.zeros(3), x_scale=0.05, diff_step=5e-5, ftol=1e-7, xtol=1e-7, max_nfev=40)

    def _res_full(dv: np.ndarray) -> np.ndarray:
        s = prop.propagate(
            jd0, r0, v0_guess + dv, dt_s, mass_kg=mass_kg,
            phase="shoot4b_full", rtol=1e-8, atol=1e-8, events=imp_evs, method="RK45", save_dense=False,
        )
        return (s.final_r - r_target) / 100.0

    sol = least_squares(_res_full, sol_f.x, x_scale=0.02, diff_step=1e-5, ftol=1e-7, xtol=1e-7, max_nfev=15)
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


def _find_sel1_backward_manifold(
    fast_prop: HPOPPropagator,
    jd_l1: float,
    r_l1: np.ndarray,
    v_l1: np.ndarray,
    jd_start: float,
    mass_kg: float,
    r_ref: np.ndarray | None = None,
    v_ref: np.ndarray | None = None,
) -> tuple[PropagationSegment, np.ndarray]:
    """Search monotonic-outward Sun-Earth L1 stable manifold backward into cislunar space (~250-500k km)."""
    _, _, _, rot_l1 = _se_frame(fast_prop.fm.ephem, jd_l1)
    dt_back_s = -(jd_l1 - jd_start) * SECONDS_PER_DAY
    best_seg = None
    best_v_pre = v_l1
    best_cost = 1e18
    for dx in (-0.02, 0.0, 0.01, 0.02, 0.03, 0.04, 0.06):
        for dy in (-0.06, -0.04, -0.02, -0.01, 0.0, 0.01, 0.02, 0.04):
            dv = rot_l1 @ np.array([dx, dy, 0.0])
            sb = fast_prop.propagate(
                jd_l1, r_l1, v_l1 + dv, dt_back_s, mass_kg=mass_kg,
                phase="sel1_back_manifold", rtol=1e-7, atol=1e-7, dense_step_s=43200.0, method="RK45",
            )
            rr = np.linalg.norm(sb.r_km, axis=1)
            i_min = int(np.argmin(rr))
            r_min = float(rr[i_min])
            t_min_d = float(sb.jd_tdb[i_min] - jd_start)
            r_end = float(rr[-1])
            if r_min < R_EARTH + 500.0 or t_min_d > 15.0 or r_end > 450000.0:
                continue
            cost = abs(r_end - 375000.0) / 100000.0 + float(np.linalg.norm(dv)) * 12.0
            if cost < best_cost:
                best_cost = cost
                best_seg = sb
                best_v_pre = v_l1 + dv
    if best_seg is None:
        raise RuntimeError("No valid SEL1 backward manifold found.")
    return best_seg, best_v_pre


def _find_sel1_forward_manifold(
    fast_prop: HPOPPropagator,
    jd_dep: float,
    r_dep: np.ndarray,
    v_dep: np.ndarray,
    jd_dro: float,
    mass_kg: float,
    dro_radius_km: float = 100000.0,
) -> tuple[np.ndarray, float, float]:
    """Search low-energy Sun-Earth L1 unstable manifold minimizing total (dep + TCM + DROI) dV."""
    ephem = fast_prop.fm.ephem
    _, _, _, rot_d = _se_frame(ephem, jd_dep)
    dt_fwd_s = (jd_dro - jd_dep + 5.0) * SECONDS_PER_DAY
    cands: list[tuple[float, np.ndarray, float]] = []
    for dx in (-0.06, -0.04, -0.02, 0.0, 0.02, 0.04, 0.06):
        for dy in (-0.08, -0.06, -0.04, -0.02, 0.0, 0.02):
            dv = rot_d @ np.array([dx, dy, 0.0])
            sf = fast_prop.propagate(
                jd_dep, r_dep, v_dep + dv, dt_fwd_s, mass_kg=mass_kg,
                phase="sel1_fwd_manifold", rtol=1e-7, atol=1e-7, dense_step_s=43200.0, method="RK45",
            )
            rm_dists = np.array([
                float(np.linalg.norm(sf.r_km[k] - ephem.moon_geocentric_pos(float(sf.jd_tdb[k]))))
                for k in range(len(sf.jd_tdb))
            ])
            i_min = int(np.argmin(rm_dists))
            rmin_m = float(rm_dists[i_min])
            if rmin_m < 30000.0 or rmin_m > 130000.0:
                continue
            jd_m = float(sf.jd_tdb[i_min])
            if jd_m < jd_dep + 115.0:
                continue
            rm_m, vm_m = ephem.moon_geocentric_state(jd_m)
            v_rel = float(np.linalg.norm(sf.v_kms[i_min] - vm_m))
            score = v_rel + float(np.linalg.norm(dv)) + abs(rmin_m - dro_radius_km) / 500000.0
            cands.append((score, dv, jd_m))

    cands.sort(key=lambda x: x[0])
    best_dv = np.zeros(3)
    best_t_ins = jd_dro
    best_cost = 1e18
    for _, dv, jd_m in cands[:12]:
        for d_off in (0.0, 1.0, 2.0):
            jd_ins = jd_m + d_off
            r_dro, v_dro = solve_lunar_dro_state(fast_prop, jd_ins, dro_radius_km=dro_radius_km, mass_kg=mass_kg)
            # Verify the candidate DRO state stays strictly bounded for 30 days
            chk_dro = fast_prop.propagate(
                jd_ins, r_dro, v_dro, 30.0 * SECONDS_PER_DAY,
                mass_kg=mass_kg, phase="sel1_fwd_dro_chk", rtol=1e-8, atol=1e-8, dense_step_s=14400.0, method="RK45",
            )
            dro_r30 = [
                float(np.linalg.norm(chk_dro.r_km[k] - ephem.moon_geocentric_pos(float(chk_dro.jd_tdb[k]))))
                for k in range(len(chk_dro.jd_tdb))
            ]
            if min(dro_r30) < 35000.0 or max(dro_r30) > 148000.0:
                continue
            jd_tcm = jd_ins - 20.0
            s1 = fast_prop.propagate(
                jd_dep, r_dep, v_dep + dv, (jd_tcm - jd_dep) * SECONDS_PER_DAY,
                mass_kg=mass_kg, phase="sel1_fwd_s1", rtol=1e-7, atol=1e-7, method="RK45", save_dense=False,
            )
            dt2 = (jd_ins - jd_tcm) * SECONDS_PER_DAY

            def _res_tcm(x: np.ndarray) -> np.ndarray:
                s2 = fast_prop.propagate(
                    jd_tcm, s1.final_r, s1.final_v + x, dt2,
                    mass_kg=mass_kg, phase="sel1_fwd_s2", rtol=1e-7, atol=1e-7, method="RK45", save_dense=False,
                )
                return (s2.final_r - r_dro) / 1000.0

            sol = least_squares(_res_tcm, np.zeros(3), x_scale=0.05, diff_step=5e-5, max_nfev=20)
            s2 = fast_prop.propagate(
                jd_tcm, s1.final_r, s1.final_v + sol.x, dt2,
                mass_kg=mass_kg, phase="sel1_fwd_s2", rtol=1e-8, atol=1e-8, method="RK45", save_dense=False,
            )
            if float(np.linalg.norm(s2.final_r - r_dro)) > 50.0:
                continue
            tot_dv = float(np.linalg.norm(dv) + np.linalg.norm(sol.x) + np.linalg.norm(v_dro - s2.final_v))
            if tot_dv < best_cost:
                best_cost = tot_dv
                best_dv = dv
                best_t_ins = jd_ins
    if best_cost >= 1e17:
        raise RuntimeError("No valid SEL1 forward manifold found.")
    return best_dv, best_t_ins, best_cost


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

    # Orbiter + returner wet mass at lunar orbit departure (~2420 kg; CNSA/Zhang et al. 2021);
    # dry_mass_kg=850.0 is an engineering estimate for the post-returner-separation orbiter bus dry mass.
    sc_orb_ret = SpacecraftConfig(
        mass_kg=2420.0, dry_mass_kg=850.0, area_m2=14.0,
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
    m_or = 2420.0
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

    # Direct curved-arc / VNB TEI-2 targeting ~5,000 km Earth perigee altitude cleanly
    # (replaces the expensive 2-burn TEI-2 + TEI-2b polar plane-change split).
    jd_sep_tgt = utc_to_jd_tdb(RET_SEP_UTC)
    jd_ret_tcm = utc_to_jd_tdb(RET_TCM_UTC)
    rm_2, vm_2 = ephem.moon_geocentric_state(seg_ph.final_jd)
    V2, N2, B2 = vnb_frame(seg_ph.final_r - rm_2, seg_ph.final_v - vm_2)

    def _res_tei2_perigee(d: np.ndarray) -> np.ndarray:
        dv_c = float(d[0]) * V2 + float(d[1]) * N2 + float(d[2]) * B2
        s_t = fast4.propagate(
            seg_ph.final_jd, seg_ph.final_r, seg_ph.final_v + dv_c, 5.2 * SECONDS_PER_DAY,
            mass_kg=seg_ph.final_mass, phase="tei2_opt", rtol=1e-7, atol=1e-7,
            dense_step_s=1800.0, method="RK45",
        )
        r_min_e = float(np.min(np.linalg.norm(s_t.r_km, axis=1)))
        return np.array([
            (r_min_e - (R_EARTH + 5000.0)) / 500.0,
            float(d[0]) * 0.005,
            float(d[1]) * 0.005,
            float(d[2]) * 0.005,
        ])

    sol_t2 = least_squares(_res_tei2_perigee, np.array([0.45, -0.10, 0.0]), x_scale=0.1, max_nfev=35)
    dv_tei2_vec = float(sol_t2.x[0]) * V2 + float(sol_t2.x[1]) * N2 + float(sol_t2.x[2]) * B2
    seg_b_t2, rec_t2, tr_t2 = prop.execute_targeted_finite_burn(
        "TEI-2 (Second Trans-Earth Injection, 4×150 N)",
        seg_ph.final_jd, seg_ph.final_r, seg_ph.final_v, seg_ph.final_mass,
        dv_tei2_vec, "EME2000", sc_orb_ret.main_thrust_n, sc_orb_ret.isp_s, sc_orb_ret.engine_name,
        prev_segment=segments[-1], phase="finite_burn_tei2",
    )
    if tr_t2 is not None:
        segments[-1] = tr_t2
    segments.append(seg_b_t2)
    maneuvers.append(rec_t2)
    min_rm_t2 = min(
        float(np.linalg.norm(seg_b_t2.r_km[k] - ephem.moon_geocentric_pos(float(seg_b_t2.jd_tdb[k]))))
        for k in range(len(seg_b_t2.jd_tdb))
    )
    print(f"    [TEI-2] dV={rec_t2.dv_mag_ms:.1f} m/s, dur={rec_t2.burn_duration_s:.1f} s, min_rm={min_rm_t2:.1f} km", flush=True)

    # Compute the natural Earth perigee epoch & direction from the executed TEI-2 state
    seg_nat_ref = fast4.propagate(
        seg_b_t2.final_jd, seg_b_t2.final_r, seg_b_t2.final_v, 5.2 * SECONDS_PER_DAY,
        mass_kg=seg_b_t2.final_mass, phase="nat_sep_ref", rtol=1e-7, atol=1e-7,
        dense_step_s=1200.0, method="RK45",
    )
    rr_nat = np.linalg.norm(seg_nat_ref.r_km, axis=1)
    k_nat = int(np.argmin(rr_nat))
    jd_sep_tgt = float(seg_nat_ref.jd_tdb[k_nat])
    u_nat = seg_nat_ref.r_km[k_nat] / float(rr_nat[k_nat])
    r_sep_tgt = u_nat * (R_EARTH + 5000.0)
    jd_ret_tcm = seg_b_t2.final_jd + 0.25

    # Solve Sun-Earth L1 periodic orbit at SEL1_ARR_UTC (2021-03-15)
    jd_l1_arr = utc_to_jd_tdb(SEL1_ARR_UTC)
    jd_l1_tcm = utc_to_jd_tdb(SEL1_TCM_UTC)
    r_l1_arr, v_l1_arr = _solve_sel1_orbit(fast4, jd_l1_arr, 1150.0)
    _, _, _, rot_l1 = _se_frame(ephem, jd_l1_arr)

    # Coast to Return TCM-1
    dt_to_rtcm = max(3600.0, (jd_ret_tcm - seg_b_t2.final_jd) * SECONDS_PER_DAY)
    seg_ret1 = prop.propagate(
        seg_b_t2.final_jd, seg_b_t2.final_r, seg_b_t2.final_v, dt_to_rtcm,
        mass_kg=seg_b_t2.final_mass, phase="transearth_coast", rtol=1e-10, atol=1e-10, dense_step_s=1800.0,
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

    # Orbiter Avoidance Burn at 5,000 km separation: raise Earth perigee >= 800 km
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

    dv_av_mag = 0.15
    for cand_dv in np.linspace(0.02, 1.5, 75):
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
    # Perigee Oberth boost (+80 m/s prograde right after Avoidance at alt ~5000 km):
    # Raises outbound energy cheaply via Oberth effect so orbiter coasts ~10d to ~850-950k km
    # at low speed, cutting SEL1 manifold injection dV dramatically.
    u_v_av = seg_b_av.final_v / float(np.linalg.norm(seg_b_av.final_v))
    seg_b_ob, rec_ob, tr_ob = prop.execute_targeted_finite_burn(
        "SEL1 Perigee Oberth Boost",
        seg_b_av.final_jd, seg_b_av.final_r, seg_b_av.final_v, seg_b_av.final_mass,
        0.052 * u_v_av, "EME2000", sc_orb_ret.main_thrust_n, sc_orb_ret.isp_s, sc_orb_ret.engine_name,
        prev_segment=segments[-1], phase="finite_burn_avoidance_sel1",
    )
    if tr_ob is not None:
        segments[-1] = tr_ob
    segments.append(seg_b_ob)
    maneuvers.append(rec_ob)
    seg_swing = prop.propagate(
        seg_b_ob.final_jd, seg_b_ob.final_r, seg_b_ob.final_v, 10.0 * SECONDS_PER_DAY,
        mass_kg=seg_b_ob.final_mass, phase="sel1_transfer", rtol=1e-9, atol=1e-9, dense_step_s=3600.0,
        events=make_impact_events(ephem, seg_b_ob.final_jd),
    )
    segments.append(seg_swing)
    swing_hp = float(np.min(np.linalg.norm(seg_swing.r_km, axis=1))) - R_EARTH
    print(
        f"    [Avoidance+Oberth] dV={rec_av.dv_mag_ms:.1f}+{rec_ob.dv_mag_ms:.1f} m/s, "
        f"Earth hp={swing_hp:.1f} km, r_10d={np.linalg.norm(seg_swing.final_r):.0f} km, "
        f"v_10d={np.linalg.norm(seg_swing.final_v):.3f} km/s",
        flush=True,
    )

    # Search monotonic Sun-Earth L1 stable manifold backward into cislunar space
    seg_l1_back, v_l1_pre = _find_sel1_backward_manifold(
        fast4, jd_l1_arr, r_l1_arr, v_l1_arr, seg_b_ob.final_jd + 3.5, seg_swing.final_mass,
    )
    dv_hoi_est = float(np.linalg.norm(v_l1_pre - v_l1_arr)) * 1000.0
    print(
        f"    [SEL1-Manifold] back_end_r={np.linalg.norm(seg_l1_back.final_r):.0f} km, "
        f"est_hoi_dv={dv_hoi_est:.1f} m/s",
        flush=True,
    )

    # Target the monotonic-outward SEL1 stable manifold at d = +60d from perigee (50d past seg_swing)
    # Longer coast arc lowers lateral plane-change dV into the L1 stable manifold.
    jd_l1_join = seg_swing.final_jd + 50.0
    idx_m = int(np.argmin(np.abs(seg_l1_back.jd_tdb - jd_l1_join)))
    jd_l1_join = float(seg_l1_back.jd_tdb[idx_m])
    r_l1_join = seg_l1_back.r_km[idx_m].copy()
    v_l1_join = seg_l1_back.v_kms[idx_m].copy()
    print(f"    [SEL1-Join-Target] d={jd_l1_join - seg_swing.final_jd:.1f}d, r={float(np.linalg.norm(r_l1_join)):.0f} km", flush=True)

    # Shoot from seg_swing (r ~ 700-850k km) onto the SEL1 stable manifold join point
    idx_sw = int(np.argmin(np.abs(seg_l1_back.jd_tdb - seg_swing.final_jd)))
    v_inj_guess = seg_l1_back.v_kms[idx_sw].copy()
    v_inj_imp, _, err_l1a_imp = _shoot_4body(
        prop, fast4, seg_swing.final_jd, seg_swing.final_r, v_inj_guess, jd_l1_join, r_l1_join, seg_swing.final_mass
    )
    seg_b_inj, rec_inj, tr_inj = prop.execute_targeted_finite_burn(
        "SEL1 Manifold Transfer Burn",
        seg_swing.final_jd, seg_swing.final_r, seg_swing.final_v, seg_swing.final_mass,
        v_inj_imp - seg_swing.final_v, "EME2000", sc_orb_ret.main_thrust_n, sc_orb_ret.isp_s, sc_orb_ret.engine_name,
        prev_segment=segments[-1], phase="finite_burn_sel1_inj",
    )
    if tr_inj is not None:
        segments[-1] = tr_inj
    segments.append(seg_b_inj)
    maneuvers.append(rec_inj)
    seg_sel1_a = prop.propagate(
        seg_b_inj.final_jd, seg_b_inj.final_r, seg_b_inj.final_v, (jd_l1_join - seg_b_inj.final_jd) * SECONDS_PER_DAY,
        mass_kg=seg_b_inj.final_mass, phase="sel1_transfer", rtol=1e-9, atol=1e-9, dense_step_s=21600.0,
        events=make_impact_events(ephem, seg_b_inj.final_jd),
    )
    segments.append(seg_sel1_a)
    err_l1a = float(np.linalg.norm(seg_sel1_a.final_r - r_l1_join))
    print(f"    [SEL1-Inj] dV={rec_inj.dv_mag_ms:.1f} m/s, err_at_join={err_l1a:.1f} km (imp={err_l1a_imp:.1f} km)", flush=True)

    # Single low-dV Manifold Join TCM targeting r_l1_arr at 2021-03-15 (finite-burn corrected)
    v_tcm_l1_imp, _, _ = _shoot_4body(
        prop, fast4, seg_sel1_a.final_jd, seg_sel1_a.final_r, v_l1_join, jd_l1_arr, r_l1_arr, seg_sel1_a.final_mass
    )
    seg_b_tcm_l1, rec_tcm_l1, tr_l1t, seg_sel1_b, err_l1b = shoot_targeted_finite_burn_transfer(
        prop, seg_sel1_a.final_jd, seg_sel1_a.final_r, seg_sel1_a.final_v, seg_sel1_a.final_mass,
        v_tcm_l1_imp - seg_sel1_a.final_v, jd_l1_arr, r_l1_arr,
        sc_orb_ret.main_thrust_n, sc_orb_ret.isp_s, sc_orb_ret.engine_name,
        prev_segment=segments[-1], phase="finite_burn_tcm_sel1",
    )
    rec_tcm_l1.name = "SEL1 Manifold Join (TCM)"
    if tr_l1t is not None:
        segments[-1] = tr_l1t
    segments.append(seg_b_tcm_l1)
    maneuvers.append(rec_tcm_l1)
    seg_sel1_b.phase = "sel1_transfer"
    segments.append(seg_sel1_b)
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

    # 6. SEL1 Departure -> Low-Energy Cislunar Transfer -> Earth-Moon DRO (90,000 km)
    print("  [6/6] Solving SEL1 Departure -> Low-Energy Cislunar Transfer -> Earth-Moon DRO...", flush=True)
    jd_dro_nom = utc_to_jd_tdb(DRO_INS_UTC)

    # Low-energy SEL1 unstable manifold departure minimizing total (dep + TCM + DROI) dV
    dro_r_km = 90000.0
    dv_dep_man, jd_dro_ins, _ = _find_sel1_forward_manifold(
        fast4, seg_l1_ops.final_jd, seg_l1_ops.final_r, seg_l1_ops.final_v, jd_dro_nom, seg_l1_ops.final_mass,
        dro_radius_km=dro_r_km,
    )
    jd_dro_tcm = jd_dro_ins - 20.0
    seg_b_dep, rec_dep, tr_dep = prop.execute_targeted_finite_burn(
        "SEL1 Departure (Unstable Manifold)",
        seg_l1_ops.final_jd, seg_l1_ops.final_r, seg_l1_ops.final_v, seg_l1_ops.final_mass,
        dv_dep_man, "EME2000", sc_orb_ret.main_thrust_n, sc_orb_ret.isp_s, sc_orb_ret.engine_name,
        prev_segment=segments[-1], phase="finite_burn_sel1_dep",
    )
    if tr_dep is not None:
        segments[-1] = tr_dep
    segments.append(seg_b_dep)
    maneuvers.append(rec_dep)
    seg_ret_l1 = prop.propagate(
        seg_b_dep.final_jd, seg_b_dep.final_r, seg_b_dep.final_v, (jd_dro_tcm - seg_b_dep.final_jd) * SECONDS_PER_DAY,
        mass_kg=seg_b_dep.final_mass, phase="sel1_return_transfer", rtol=1e-9, atol=1e-9, dense_step_s=21600.0,
    )
    segments.append(seg_ret_l1)
    print(
        f"    [SEL1-Dep->Cislunar] dV={rec_dep.dv_mag_ms:.1f} m/s, "
        f"TCM_epoch={jd_tdb_to_utc_iso(jd_dro_tcm)}, DRO_ins={jd_tdb_to_utc_iso(jd_dro_ins)}",
        flush=True,
    )

    # Solve high-fidelity stable Earth-Moon DRO state (105,000 km) at lunar encounter epoch
    r_dro, v_dro = solve_lunar_dro_state(prop, jd_dro_ins, dro_radius_km=dro_r_km, mass_kg=seg_ret_l1.final_mass)

    # Single targeted finite-burn Cislunar DRO Transfer TCM (~20d before DROI)
    v_mid_imp, _, _ = _shoot_4body(
        prop, fast4, seg_ret_l1.final_jd, seg_ret_l1.final_r, seg_ret_l1.final_v, jd_dro_ins, r_dro, seg_ret_l1.final_mass
    )
    seg_b_mid, rec_mid, tr_mid, seg_to_dro, err_dro = shoot_targeted_finite_burn_transfer(
        prop, seg_ret_l1.final_jd, seg_ret_l1.final_r, seg_ret_l1.final_v, seg_ret_l1.final_mass,
        v_mid_imp - seg_ret_l1.final_v, jd_dro_ins, r_dro,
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
    print(f"    [Cislunar->DRO] dV_tcm={rec_mid.dv_mag_ms:.1f} m/s, err_at_DRO={err_dro:.1f} km", flush=True)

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
        "sel1_join_err_km": round(err_l1a, 2),
        "dro_min_r_moon_km": round(min(dro_dists), 1),
        "dro_max_r_moon_km": round(max(dro_dists), 1),
        "total_dv_ms": round(total_dv, 2),
        "maneuver_count": len(maneuvers),
        "converged": bool(
            abs(sep_alt_km - 5000.0) < 500.0
            and err_l1a < 25000.0
            and min(sel1_dists) > 1.2e6
            and 30000.0 < min(dro_dists)
            and max(dro_dists) < 150000.0
            and seg_dro_ops.final_mass >= sc_orb_ret.dry_mass_kg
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
