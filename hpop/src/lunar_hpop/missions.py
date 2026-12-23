"""Mission definitions & unified HPOP finite-burn reproductions with exact historical timelines."""

from __future__ import annotations

from dataclasses import dataclass, field
import math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares

from .constants import GM_EARTH, GM_MOON, R_EARTH, R_MOON, SECONDS_PER_DAY
from .elements import coe_to_rv, rv_to_coe
from .forces import ForceModelConfig, HPOPForceModel, SpacecraftConfig
from .propagator import HPOPPropagator, ManeuverRecord, PropagationSegment, SpacecraftBranch, make_impact_events, trim_segment_before_epoch
from .targeting import (
    propagate_to_perilune,
    shoot_direct_lunar_arrival,
    shoot_free_return,
    shoot_targeted_finite_burn_transfer,
    shoot_two_point_transfer,
    solve_l2_halo_orbit,
    solve_lunar_dro_state,
)
from .time_frames import eme2000_to_synodic, jd_tdb_to_utc_iso, utc_to_jd_tdb, vnb_frame


@dataclass
class MissionResult:
    mission_id: str
    folder_name: str
    name_cn: str
    name_en: str
    object_id: str
    launch_utc: str
    sc_config: SpacecraftConfig
    segments: list[PropagationSegment]
    maneuvers: list[ManeuverRecord]
    summary: dict
    converged: bool
    branches: list[SpacecraftBranch] = field(default_factory=list)
    data_cutoff_note: str = ""


def _propagate_n_lunar_revs_to_perilune(
    prop: HPOPPropagator,
    jd0: float,
    r0: np.ndarray,
    v0: np.ndarray,
    mass0: float,
    est_period_s: float,
    n_revs: int,
    phase: str,
    min_frac: float = 0.55,
) -> PropagationSegment:
    """Propagate n_revs lunar revolutions and stop cleanly at the n-th perilune passage."""

    def peri_ev(t_s: float, y: np.ndarray) -> float:
        rm, vm = prop.fm.ephem.moon_geocentric_state(jd0 + t_s / SECONDS_PER_DAY)
        return float(np.dot(y[:3] - rm, y[3:6] - vm))

    peri_ev.terminal = False
    peri_ev.direction = 1.0

    total_span = (0.85 if (n_revs == 1 and min_frac < 0.4) else (n_revs + 0.35)) * est_period_s
    seg = prop.propagate(
        jd0, r0, v0, total_span,
        mass_kg=mass0, phase=phase, rtol=1e-9, atol=1e-9,
        dense_step_s=min(900.0, max(120.0, est_period_s / 30.0)), events=[peri_ev],
    )
    if seg.t_events and len(seg.t_events[0]) > 0:
        valid = [
            (float(t_ev), y_ev)
            for t_ev, y_ev in zip(seg.t_events[0], seg.y_events[0])
            if t_ev > min_frac * est_period_s
        ]
        if valid:
            pick = valid[min(n_revs - 1, len(valid) - 1)]
            jd_ev = jd0 + pick[0] / SECONDS_PER_DAY
            return trim_segment_before_epoch(seg, jd_ev, np.asarray(pick[1][:3]), np.asarray(pick[1][3:6]), mass0)
    return seg


def _propagate_to_next_apolune(
    prop: HPOPPropagator,
    jd0: float,
    r0: np.ndarray,
    v0: np.ndarray,
    mass0: float,
    est_period_s: float,
    phase: str,
) -> PropagationSegment:
    """Propagate ~0.5 lunar orbit from perilune to next apolune passage."""

    def apo_ev(t_s: float, y: np.ndarray) -> float:
        rm, vm = prop.fm.ephem.moon_geocentric_state(jd0 + t_s / SECONDS_PER_DAY)
        return float(np.dot(y[:3] - rm, y[3:6] - vm))

    apo_ev.terminal = False
    apo_ev.direction = -1.0

    seg = prop.propagate(
        jd0, r0, v0, 0.85 * est_period_s,
        mass_kg=mass0, phase=phase, rtol=1e-9, atol=1e-9,
        dense_step_s=min(300.0, max(60.0, est_period_s / 40.0)), events=[apo_ev],
    )
    if seg.t_events and len(seg.t_events[0]) > 0:
        for t_ev, y_ev in zip(seg.t_events[0], seg.y_events[0]):
            if t_ev > 0.25 * est_period_s:
                jd_ev = jd0 + float(t_ev) / SECONDS_PER_DAY
                return trim_segment_before_epoch(seg, jd_ev, np.asarray(y_ev[:3]), np.asarray(y_ev[3:6]), mass0)
    return seg


def _propagate_n_earth_revs_to_perigee(
    prop: HPOPPropagator,
    jd0: float,
    r0: np.ndarray,
    v0: np.ndarray,
    mass0: float,
    est_period_s: float,
    n_revs: int,
    phase: str,
    dense_step_s: float | None = None,
    rtol: float = 1e-9,
) -> PropagationSegment:
    """Propagate n_revs geocentric revolutions and stop cleanly at the n-th Earth perigee."""

    def perigee_ev(t_s: float, y: np.ndarray) -> float:
        return float(np.dot(y[:3], y[3:6]))

    perigee_ev.terminal = False
    perigee_ev.direction = 1.0

    total_span = (n_revs + 0.85) * est_period_s
    impact_evs = make_impact_events(prop.fm.ephem, jd0)
    d_step = dense_step_s if dense_step_s is not None else min(3600.0, max(600.0, est_period_s / 40.0))
    seg = prop.propagate(
        jd0, r0, v0, total_span,
        mass_kg=mass0, phase=phase, rtol=rtol, atol=rtol,
        dense_step_s=d_step, events=[perigee_ev, *impact_evs],
    )
    if seg.t_events and len(seg.t_events[0]) > 0:
        valid = [
            (float(t_ev), y_ev)
            for t_ev, y_ev in zip(seg.t_events[0], seg.y_events[0])
            if t_ev > 0.55 * est_period_s
        ]
        if valid:
            pick = valid[min(n_revs - 1, len(valid) - 1)]
            jd_ev = jd0 + pick[0] / SECONDS_PER_DAY
            return trim_segment_before_epoch(seg, jd_ev, np.asarray(pick[1][:3]), np.asarray(pick[1][3:6]), mass0)
    return seg


def _execute_lunar_powered_descent(
    prop: HPOPPropagator,
    sc: SpacecraftConfig,
    jd_p: float,
    r_p: np.ndarray,
    v_p: np.ndarray,
    mass_kg: float,
    maneuvers: list[ManeuverRecord],
    segments: list[PropagationSegment],
    site_name: str,
) -> tuple[float, float, float]:
    """Execute 7D variable-mass closed-loop powered descent from ~15 km perilune to lunar surface (h=0)."""
    f_max = sc.main_thrust_n
    f_min = min(1500.0, 0.25 * f_max)
    isp_s = sc.isp_s
    y0 = np.concatenate((r_p, v_p, [mass_kg]))

    def _thrust_law(jd_cur: float, r_cur: np.ndarray, v_cur: np.ndarray, m_cur: float) -> tuple[np.ndarray, float]:
        rm, vm = prop.fm.ephem.moon_geocentric_state(jd_cur)
        r_rel = r_cur - rm
        r_mag = float(np.linalg.norm(r_rel))
        h_km = max(0.0, r_mag - R_MOON)
        u_r = r_rel / r_mag
        v_rel = v_cur - vm
        v_r = float(np.dot(v_rel, u_r))
        v_h_vec = v_rel - v_r * u_r
        v_h = float(np.linalg.norm(v_h_vec))
        g_m = GM_MOON / (r_mag * r_mag)
        a_max = (f_max / m_cur) * 1e-3
        a_min = (f_min / m_cur) * 1e-3

        if v_h > 0.008:
            # Main braking phase: full thrust canceling horizontal velocity while controlling sink rate
            v_r_tgt = -min(0.045, math.sqrt(2.0 * 0.0006 * h_km))
            a_r = max(0.0, min(0.82 * a_max, g_m + 0.08 * (v_r_tgt - v_r)))
            a_h = math.sqrt(max(0.0, a_max * a_max - a_r * a_r))
            a_vec = a_r * u_r - a_h * (v_h_vec / v_h)
            return a_vec, f_max

        # Approach & terminal vertical descent: variable-thrust throttle control
        v_r_tgt = -max(0.002, math.sqrt(2.0 * 0.00045 * h_km))
        a_r_req = g_m + 0.18 * (v_r_tgt - v_r)
        a_vec = a_r_req * u_r - 0.30 * v_h_vec
        a_norm = float(np.linalg.norm(a_vec))
        if a_norm < 1e-9:
            return a_min * u_r, f_min
        a_clamped = max(a_min, min(a_max, a_norm))
        return a_vec * (a_clamped / a_norm), a_clamped * 1e3 * m_cur

    def rhs(t_s: float, y: np.ndarray) -> np.ndarray:
        jd_cur = jd_p + t_s / SECONDS_PER_DAY
        r_cur, v_cur, m_cur = y[:3], y[3:6], max(sc.dry_mass_kg * 0.5, float(y[6]))
        acc = prop.fm.acceleration(jd_cur, r_cur, v_cur, mass_kg=m_cur)
        a_thr, f_cur = _thrust_law(jd_cur, r_cur, v_cur, m_cur)
        mdot = -f_cur / (isp_s * 9.80665)
        return np.concatenate((v_cur, acc + a_thr, [mdot]))

    def touchdown_ev(t_s: float, y: np.ndarray) -> float:
        rm = prop.fm.ephem.moon_geocentric_pos(jd_p + t_s / SECONDS_PER_DAY)
        return float(np.linalg.norm(y[:3] - rm)) - R_MOON

    touchdown_ev.terminal = True
    touchdown_ev.direction = -1.0

    sol = solve_ivp(
        rhs, (0.0, 1200.0), y0, method="DOP853",
        rtol=1e-10, atol=1e-10, max_step=10.0, events=[touchdown_ev], dense_output=True,
    )
    if not sol.success:
        raise RuntimeError(f"Powered descent failed ({site_name}): {sol.message}")

    t_end = float(sol.t[-1])
    t_eval = np.linspace(0.0, t_end, max(40, int(math.ceil(t_end / 10.0)) + 1))
    y_eval = sol.sol(t_eval).T
    seg_pd = PropagationSegment(
        phase="powered_descent_landing",
        jd_tdb=jd_p + t_eval / SECONDS_PER_DAY,
        r_km=y_eval[:, :3],
        v_kms=y_eval[:, 3:6],
        mass_kg=y_eval[:, 6],
    )
    segments.append(seg_pd)

    rm_0, vm_0 = prop.fm.ephem.moon_geocentric_state(jd_p)
    v_rel_0 = float(np.linalg.norm(v_p - vm_0))
    rm_f, vm_f = prop.fm.ephem.moon_geocentric_state(seg_pd.final_jd)
    h_final_km = float(np.linalg.norm(seg_pd.final_r - rm_f)) - R_MOON
    v_touch_ms = float(np.linalg.norm(seg_pd.final_v - vm_f)) * 1000.0
    m_after = seg_pd.final_mass
    dv_actual_ms = isp_s * 9.80665 * math.log(mass_kg / m_after)
    grav_loss_ms = dv_actual_ms - max(0.0, v_rel_0 * 1000.0 - v_touch_ms)

    maneuvers.append(
        ManeuverRecord(
            name=f"Powered Descent & Soft Landing ({site_name})",
            jd_tdb=jd_p,
            epoch_utc=jd_tdb_to_utc_iso(jd_p),
            frame="GRAVITY_TURN_LCI",
            dv_vec_kms=np.array([-dv_actual_ms / 1000.0, 0.0, 0.0]),
            dv_mag_ms=dv_actual_ms,
            mass_before_kg=mass_kg,
            mass_after_kg=m_after,
            r_km=r_p.copy(),
            v_before_kms=v_p.copy(),
            v_after_kms=seg_pd.final_v.copy(),
            engine_name=sc.engine_name,
            thrust_n=f_max,
            isp_s=isp_s,
            attitude_law="VARIABLE_THRUST_LANDING",
            ignition_utc=jd_tdb_to_utc_iso(jd_p),
            cutoff_utc=jd_tdb_to_utc_iso(seg_pd.final_jd),
            burn_duration_s=t_end,
            propellant_used_kg=mass_kg - m_after,
            gravity_loss_ms=grav_loss_ms,
        )
    )
    return h_final_km, v_touch_ms, seg_pd.final_jd


def _execute_finite_lunar_capture_sequence(
    prop: HPOPPropagator,
    sc: SpacecraftConfig,
    jd_p: float,
    r_p: np.ndarray,
    v_p: np.ndarray,
    mass_kg: float,
    maneuvers: list[ManeuverRecord],
    segments: list[PropagationSegment],
    target_periods_h: list[float],
    loi_revs: list[int],
    final_a_km: float,
    descent_hp_km: float | None = None,
    descent_wait_days: float = 0.25,
    descent_prep_days: float = 0.16,
    landing_site: str | None = None,
    work_days: float = 0.4,
    circularize_target_alt_km: float | None = None,
) -> dict:
    """Execute 1-3 center-aligned RETROGRADE_LCI finite-burn LOIs (+ optional finite descent burn)."""
    jd_cur, r_cur, v_cur, m_cur = jd_p, r_p, v_p, mass_kg

    for idx, (t_h, n_rev) in enumerate(zip(target_periods_h, loi_revs)):
        rm = prop.fm.ephem.moon_geocentric_pos(jd_cur)
        r_mag = float(np.linalg.norm(r_cur - rm))
        a_tgt = (GM_MOON * ((t_h * 3600.0) / (2.0 * math.pi)) ** 2) ** (1.0 / 3.0)
        a_tgt = max(a_tgt, 0.52 * r_mag)

        prev_seg = segments[-1] if segments else None
        seg_burn, rec, trimmed_prev = prop.execute_centered_lunar_brake(
            f"LOI-{idx + 1} (T={t_h:.1f}h)",
            jd_cur, r_cur, v_cur, m_cur, a_tgt,
            sc.main_thrust_n, sc.isp_s, sc.engine_name,
            prev_segment=prev_seg, phase=f"finite_burn_loi_{idx + 1}",
        )
        if trimmed_prev is not None:
            segments[-1] = trimmed_prev
        segments.append(seg_burn)
        maneuvers.append(rec)

        jd_cur, r_cur, v_cur, m_cur = seg_burn.final_jd, seg_burn.final_r, seg_burn.final_v, seg_burn.final_mass
        seg_coast = _propagate_n_lunar_revs_to_perilune(
            prop, jd_cur, r_cur, v_cur, m_cur, t_h * 3600.0, n_rev, phase=f"lunar_capture_{idx + 1}"
        )
        segments.append(seg_coast)
        jd_cur, r_cur, v_cur, m_cur = seg_coast.final_jd, seg_coast.final_r, seg_coast.final_v, seg_coast.final_mass

    loi_idx = len(target_periods_h) + 1
    prev_seg = segments[-1] if segments else None
    seg_burn_f, rec_f, trimmed_prev_f = prop.execute_centered_lunar_brake(
        f"LOI-{loi_idx} (Operational)",
        jd_cur, r_cur, v_cur, m_cur, final_a_km,
        sc.main_thrust_n, sc.isp_s, sc.engine_name,
        prev_segment=prev_seg, phase=f"finite_burn_loi_{loi_idx}",
    )
    if trimmed_prev_f is not None:
        segments[-1] = trimmed_prev_f
    segments.append(seg_burn_f)
    maneuvers.append(rec_f)
    jd_cur, r_cur, v_cur, m_cur = seg_burn_f.final_jd, seg_burn_f.final_r, seg_burn_f.final_v, seg_burn_f.final_mass

    if circularize_target_alt_km is not None:
        rm_c, vm_c = prop.fm.ephem.moon_geocentric_state(jd_cur)
        c_chk = rv_to_coe(r_cur - rm_c, v_cur - vm_c, GM_MOON)
        hp_c = c_chk["rp_km"] - R_MOON
        ha_c = c_chk["ra_km"] - R_MOON
        if abs(hp_c - circularize_target_alt_km) > 12.0 or abs(ha_c - circularize_target_alt_km) > 12.0:
            p_cur_s = abs(c_chk["period_s"]) if c_chk["a_km"] > 0 else 7200.0
            seg_apo_c = _propagate_to_next_apolune(
                prop, jd_cur, r_cur, v_cur, m_cur, p_cur_s, phase="pre_circ_trim_1"
            )
            segments.append(seg_apo_c)
            jd_a, r_a, v_a, m_a = seg_apo_c.final_jd, seg_apo_c.final_r, seg_apo_c.final_v, seg_apo_c.final_mass
            rm_a = prop.fm.ephem.moon_geocentric_pos(jd_a)
            r_apo = float(np.linalg.norm(r_a - rm_a))
            a_mid = 0.5 * (r_apo + R_MOON + circularize_target_alt_km)
            seg_t1, rec_t1, trim_a = prop.execute_centered_lunar_brake(
                "LOI Circularization Trim-1 (Apolune)", jd_a, r_a, v_a, m_a, a_mid,
                sc.main_thrust_n, sc.isp_s, sc.engine_name,
                prev_segment=segments[-1], phase="finite_burn_trim_1",
            )
            if trim_a is not None:
                segments[-1] = trim_a
            segments.append(seg_t1)
            maneuvers.append(rec_t1)
            jd_cur, r_cur, v_cur, m_cur = seg_t1.final_jd, seg_t1.final_r, seg_t1.final_v, seg_t1.final_mass

            t_mid_s = 2.0 * math.pi * math.sqrt(a_mid**3 / GM_MOON)
            seg_peri_c = _propagate_n_lunar_revs_to_perilune(
                prop, jd_cur, r_cur, v_cur, m_cur, t_mid_s, 1, phase="pre_circ_trim_2", min_frac=0.25
            )
            segments.append(seg_peri_c)
            jd_p2, r_p2, v_p2, m_p2 = seg_peri_c.final_jd, seg_peri_c.final_r, seg_peri_c.final_v, seg_peri_c.final_mass
            seg_t2, rec_t2, trim_p = prop.execute_centered_lunar_brake(
                "LOI Circularization Trim-2 (Perilune)", jd_p2, r_p2, v_p2, m_p2, final_a_km,
                sc.main_thrust_n, sc.isp_s, sc.engine_name,
                prev_segment=segments[-1], phase="finite_burn_trim_2",
            )
            if trim_p is not None:
                segments[-1] = trim_p
            segments.append(seg_t2)
            maneuvers.append(rec_t2)
            jd_cur, r_cur, v_cur, m_cur = seg_t2.final_jd, seg_t2.final_r, seg_t2.final_v, seg_t2.final_mass

    if descent_hp_km is not None:
        t_circ = 2.0 * math.pi * math.sqrt(final_a_km**3 / GM_MOON)
        seg_c = prop.propagate(
            jd_cur, r_cur, v_cur, descent_wait_days * SECONDS_PER_DAY, mass_kg=m_cur,
            phase="operational_lunar_orbit", rtol=1e-9, atol=1e-9, dense_step_s=600.0,
        )
        segments.append(seg_c)
        seg_apo = _propagate_to_next_apolune(
            prop, seg_c.final_jd, seg_c.final_r, seg_c.final_v, seg_c.final_mass, t_circ, phase="pre_descent_coast"
        )
        segments.append(seg_apo)
        jd_a, r_a, v_a, m_a = seg_apo.final_jd, seg_apo.final_r, seg_apo.final_v, seg_apo.final_mass
        rm_a = prop.fm.ephem.moon_geocentric_pos(jd_a)
        ra_m = float(np.linalg.norm(r_a - rm_a))
        a_desc = 0.5 * (ra_m + (R_MOON + descent_hp_km))

        seg_burn_d, rec_d, trimmed_apo = prop.execute_centered_lunar_brake(
            f"Descent Orbit Insertion ({descent_hp_km:.0f} km perilune)",
            jd_a, r_a, v_a, m_a, a_desc,
            sc.main_thrust_n, sc.isp_s, sc.engine_name,
            prev_segment=segments[-1], phase="finite_burn_descent",
        )
        if trimmed_apo is not None:
            segments[-1] = trimmed_apo
        segments.append(seg_burn_d)
        maneuvers.append(rec_d)

        t_desc = 2.0 * math.pi * math.sqrt(a_desc**3 / GM_MOON)
        if landing_site is not None:
            n_desc_revs = max(2, int(round((descent_prep_days * SECONDS_PER_DAY) / t_desc)))
            seg_prep = _propagate_n_lunar_revs_to_perilune(
                prop, seg_burn_d.final_jd, seg_burn_d.final_r, seg_burn_d.final_v,
                seg_burn_d.final_mass, t_desc, n_desc_revs, phase="descent_prep_orbit",
            )
            segments.append(seg_prep)
            h_td, v_td_ms, jd_td = _execute_lunar_powered_descent(
                prop, sc, seg_prep.final_jd, seg_prep.final_r, seg_prep.final_v,
                seg_prep.final_mass, maneuvers, segments, landing_site,
            )
            rm_f, vm_f = prop.fm.ephem.moon_geocentric_state(seg_prep.final_jd)
            coe_f = rv_to_coe(seg_prep.final_r - rm_f, seg_prep.final_v - vm_f, GM_MOON)
            coe_f["touchdown_alt_km"] = h_td
            coe_f["touchdown_speed_ms"] = v_td_ms
            coe_f["touchdown_utc"] = jd_tdb_to_utc_iso(jd_td)
            coe_f["landing_site"] = landing_site
            return coe_f

        seg_final = prop.propagate(
            seg_burn_d.final_jd, seg_burn_d.final_r, seg_burn_d.final_v, 2.0 * t_desc,
            mass_kg=seg_burn_d.final_mass, phase="descent_prep_orbit",
            rtol=1e-10, atol=1e-10, dense_step_s=180.0,
        )
        segments.append(seg_final)
    else:
        seg_final = prop.propagate(
            jd_cur, r_cur, v_cur, work_days * SECONDS_PER_DAY, mass_kg=m_cur,
            phase="operational_lunar_orbit", rtol=1e-10, atol=1e-10,
            dense_step_s=300.0 if work_days <= 1.0 else 900.0,
        )
        segments.append(seg_final)

    rm_f, vm_f = prop.fm.ephem.moon_geocentric_state(seg_final.final_jd)
    coe_f = rv_to_coe(seg_final.final_r - rm_f, seg_final.final_v - vm_f, GM_MOON)
    return coe_f


def _run_direct_lunar_mission(
    ephem,
    eg,
    mg,
    mission_id: str,
    folder_name: str,
    name_cn: str,
    name_en: str,
    object_id: str,
    launch_utc: str,
    real_loi1_utc: str,
    sc: SpacecraftConfig,
    hp_earth_km: float,
    inc_earth_deg: float,
    target_hp_moon_km: float,
    target_inc_moon_deg: float,
    loi_periods_h: list[float],
    loi_revs: list[int],
    final_hp_km: float,
    final_ha_km: float,
    descent_hp_km: float | None = None,
    descent_wait_days: float = 0.25,
    descent_prep_days: float = 0.16,
    landing_site: str | None = None,
    work_days: float = 0.4,
    target_argp_moon_deg: float | None = None,
) -> MissionResult:
    cfg = ForceModelConfig(earth_degree=8, moon_degree=8, adaptive_harmonics=True)
    fm = HPOPForceModel(ephem, eg, mg, sc, cfg)
    prop = HPOPPropagator(fm)
    jd_tli = utc_to_jd_tdb(launch_utc)
    jd_loi1_real = utc_to_jd_tdb(real_loi1_utc)
    tof_days = jd_loi1_real - jd_tli

    sol = shoot_direct_lunar_arrival(
        prop, jd_tli, hp_earth_km, inc_earth_deg, tof_days,
        target_hp_moon_km, target_inc_moon_deg, sc.mass_kg,
        target_argp_moon_deg=target_argp_moon_deg,
    )

    segments: list[PropagationSegment] = []
    maneuvers: list[ManeuverRecord] = []
    m_cur = sc.mass_kg
    r_cur, v_cur = sol["r0_km"], sol["v0_kms"]
    jd_cur = jd_tli

    v_park = math.sqrt(GM_EARTH / (R_EARTH + hp_earth_km))
    dv_tli = float(np.linalg.norm(v_cur)) - v_park
    maneuvers.append(
        ManeuverRecord(
            name="Launch / Carrier TLI Injection",
            jd_tdb=jd_tli,
            epoch_utc=jd_tdb_to_utc_iso(jd_tli),
            frame="VNB",
            dv_vec_kms=np.array([dv_tli, 0.0, 0.0]),
            dv_mag_ms=dv_tli * 1000.0,
            mass_before_kg=m_cur,
            mass_after_kg=m_cur,
            r_km=r_cur.copy(),
            v_before_kms=v_cur * (v_park / float(np.linalg.norm(v_cur))),
            v_after_kms=v_cur.copy(),
            engine_name="Launch Vehicle Upper Stage",
            thrust_n=0.0,
            isp_s=0.0,
            attitude_law="CARRIER_INJECTION",
            ignition_utc=jd_tdb_to_utc_iso(jd_tli),
            cutoff_utc=jd_tdb_to_utc_iso(jd_tli),
        )
    )

    if float(np.linalg.norm(sol["tcm_dv_vnb_kms"])) > 1e-6:
        seg1 = prop.propagate(
            jd_cur, r_cur, v_cur, sol["tcm_dt_s"], mass_kg=m_cur,
            phase="translunar_pre_tcm", rtol=1e-10, atol=1e-10, dense_step_s=1800.0
        )
        segments.append(seg1)
        seg_tcm, rec_tcm, trimmed_pre = prop.execute_targeted_finite_burn(
            "TCM-1", seg1.final_jd, seg1.final_r, seg1.final_v, seg1.final_mass,
            sol["tcm_dv_vnb_kms"], "VNB", sc.tcm_thrust_n, sc.tcm_isp_s,
            f"TCM Thruster ({sc.tcm_thrust_n:.0f} N)", prev_segment=seg1, phase="finite_burn_tcm",
        )
        if trimmed_pre is not None:
            segments[-1] = trimmed_pre
        segments.append(seg_tcm)
        maneuvers.append(rec_tcm)
        jd_cur, r_cur, v_cur, m_cur = seg_tcm.final_jd, seg_tcm.final_r, seg_tcm.final_v, seg_tcm.final_mass

    seg2, jd_p, r_p, v_p = propagate_to_perilune(
        prop, jd_cur, r_cur, v_cur, m_cur, max_days=tof_days + 2.5, min_days=0.5,
        rtol=1e-11, atol=1e-11, dense_step_s=900.0,
    )
    segments.append(seg2)
    m_cur = seg2.final_mass

    rm_arr, vm_arr = ephem.moon_geocentric_state(jd_p)
    coe_arr = rv_to_coe(r_p - rm_arr, v_p - vm_arr, GM_MOON)
    hp_arr = float(np.linalg.norm(r_p - rm_arr)) - R_MOON

    final_a_km = 0.5 * ((R_MOON + final_hp_km) + (R_MOON + final_ha_km))
    coe_f = _execute_finite_lunar_capture_sequence(
        prop, sc, jd_p, r_p, v_p, m_cur, maneuvers, segments,
        loi_periods_h, loi_revs, final_a_km, descent_hp_km=descent_hp_km,
        descent_wait_days=descent_wait_days, descent_prep_days=descent_prep_days,
        landing_site=landing_site, work_days=work_days,
        circularize_target_alt_km=(final_hp_km if abs(final_ha_km - final_hp_km) < 20.0 else None),
    )

    sc_dv_ms = sum(m.dv_mag_ms for m in maneuvers if m.thrust_n > 0)
    total_dv_ms = sum(m.dv_mag_ms for m in maneuvers)
    prop_used_kg = sc.mass_kg - segments[-1].final_mass
    transfer_tof_days = jd_p - jd_tli
    hp_final_km = coe_f["rp_km"] - R_MOON
    ha_final_km = coe_f["ra_km"] - R_MOON

    target_check_hp = descent_hp_km if descent_hp_km is not None else final_hp_km
    if landing_site is not None:
        converged = (
            abs(hp_arr - target_hp_moon_km) < 25.0
            and abs(coe_arr["inc_deg"] - target_inc_moon_deg) < 1.5
            and abs(coe_f["inc_deg"] - target_inc_moon_deg) < 5.0
            and abs(coe_f["touchdown_alt_km"]) < 0.5
            and coe_f["touchdown_speed_ms"] < 15.0
            and segments[-1].final_mass >= sc.dry_mass_kg
        )
    else:
        converged = (
            abs(hp_arr - target_hp_moon_km) < 25.0
            and abs(coe_f["inc_deg"] - target_inc_moon_deg) < 1.5
            and abs(hp_final_km - target_check_hp) < 40.0
            and segments[-1].final_mass >= sc.dry_mass_kg
        )

    summary = {
        "mission_id": mission_id,
        "name_cn": name_cn,
        "engine_name": sc.engine_name,
        "main_thrust_n": sc.main_thrust_n,
        "isp_s": sc.isp_s,
        "launch_utc": launch_utc,
        "tli_epoch_utc": jd_tdb_to_utc_iso(jd_tli),
        "real_loi1_utc": real_loi1_utc,
        "lunar_arrival_utc": jd_tdb_to_utc_iso(jd_p),
        "loi1_epoch_offset_h": round((jd_p - jd_loi1_real) * 24.0, 2),
        "transfer_tof_days": round(transfer_tof_days, 3),
        "transfer_tof_hours": round(transfer_tof_days * 24.0, 2),
        "total_mission_days": round(segments[-1].final_jd - jd_tli, 3),
        "arrival_perilune_alt_km": round(hp_arr, 2),
        "arrival_inc_moon_deg": round(coe_arr["inc_deg"], 3),
        "arrival_argp_moon_deg": round(coe_arr["argp_deg"], 2),
        "final_a_moon_km": round(coe_f["a_km"], 2),
        "final_e_moon": round(coe_f["e"], 5),
        "final_inc_moon_deg": round(coe_f["inc_deg"], 3),
        "final_argp_moon_deg": round(coe_f["argp_deg"], 2),
        "final_hp_moon_km": round(hp_final_km, 2),
        "final_ha_moon_km": round(ha_final_km, 2),
        "final_period_h": round(coe_f["period_s"] / 3600.0, 2),
        "total_dv_ms": round(total_dv_ms, 2),
        "spacecraft_dv_ms": round(sc_dv_ms, 2),
        "initial_mass_kg": sc.mass_kg,
        "dry_mass_kg": sc.dry_mass_kg,
        "propellant_used_kg": round(prop_used_kg, 2),
        "final_mass_kg": round(segments[-1].final_mass, 2),
        "converged": converged,
    }
    if landing_site is not None:
        summary["landing_site"] = landing_site
        summary["touchdown_utc"] = coe_f["touchdown_utc"]
        summary["touchdown_alt_km"] = round(coe_f["touchdown_alt_km"], 4)
        summary["touchdown_speed_ms"] = round(coe_f["touchdown_speed_ms"], 2)
    return MissionResult(
        mission_id=mission_id,
        folder_name=folder_name,
        name_cn=name_cn,
        name_en=name_en,
        object_id=object_id,
        launch_utc=launch_utc,
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
        converged=converged,
    )


def run_ce1(ephem, eg, mg) -> MissionResult:
    """01_CE1: Real timeline 2007-10-24T10:05:05Z -> TLI Oct 31 09:28Z -> LOI-1 Nov 5 03:15Z -> Nov 7."""
    sc = SpacecraftConfig(
        mass_kg=2350.0, dry_mass_kg=1150.0, area_m2=14.0,
        isp_s=309.0, main_thrust_n=490.0, tcm_thrust_n=490.0, tcm_isp_s=309.0,
        engine_name="490 N Bipropellant Main Engine",
    )
    cfg = ForceModelConfig(earth_degree=8, moon_degree=8, adaptive_harmonics=True)
    prop = HPOPPropagator(HPOPForceModel(ephem, eg, mg, sc, cfg))

    real_launch_utc = "2007-10-24T10:05:05Z"
    real_tli_utc = "2007-10-31T09:28:00Z"
    real_loi1_utc = "2007-11-05T03:15:00Z"
    jd_tli = utc_to_jd_tdb(real_tli_utc)
    jd_loi1_real = utc_to_jd_tdb(real_loi1_utc)
    tof_days = jd_loi1_real - jd_tli  # 4.741 d

    sol_tli = shoot_direct_lunar_arrival(
        prop, jd_tli, hp_earth_km=200.0, inc_earth_deg=31.0, tof_days=tof_days,
        target_hp_moon_km=200.0, target_inc_moon_deg=90.0, mass_kg=2000.0,
    )

    rp_e = R_EARTH + 200.0
    inc_e, raan_e, argp_e = sol_tli["inc_e_deg"], sol_tli["raan_e_deg"], sol_tli["argp_e_deg"]

    def make_perigee_state(period_h: float) -> tuple[np.ndarray, np.ndarray, float, float]:
        t_s = period_h * 3600.0
        a_p = (GM_EARTH * (t_s / (2.0 * math.pi)) ** 2) ** (1.0 / 3.0)
        e_p = 1.0 - rp_e / a_p
        r_p, v_p = coe_to_rv(a_p, e_p, inc_e, raan_e, argp_e, 0.0, GM_EARTH)
        return r_p, v_p, t_s, a_p

    # Exact historical phasing sequence: 3 revs of 15.8h -> 1 rev of 24h -> 2 revs of 48h = 167.4 h
    r_48, v_48, t_48, a_48 = make_perigee_state(48.0)
    seg_b48 = prop.propagate(jd_tli, r_48, v_48, -2.0 * t_48, mass_kg=sc.mass_kg, rtol=1e-9, atol=1e-9, dense_step_s=7200.0)
    jd_p2 = seg_b48.final_jd

    r_24, v_24, t_24, a_24 = make_perigee_state(24.0)
    seg_b24 = prop.propagate(jd_p2, r_24, v_24, -t_24, mass_kg=sc.mass_kg, rtol=1e-9, atol=1e-9, dense_step_s=7200.0)
    jd_p1 = seg_b24.final_jd

    r_16, v_16, t_16, _ = make_perigee_state(15.8)
    seg_b16 = prop.propagate(jd_p1, r_16, v_16, -3.0 * t_16, mass_kg=sc.mass_kg, rtol=1e-9, atol=1e-9, dense_step_s=7200.0)
    jd_launch = seg_b16.final_jd

    segments: list[PropagationSegment] = []
    maneuvers: list[ManeuverRecord] = []
    m_cur = sc.mass_kg
    r_cur, v_cur = seg_b16.final_r, seg_b16.final_v

    # Phasing Orbit 1 (3 revs of 15.8h: 200 x 51,000 km)
    seg_ph1 = prop.propagate(jd_launch, r_cur, v_cur, 3.0 * t_16, mass_kg=m_cur, phase="phasing_16h", rtol=1e-9, atol=1e-9, dense_step_s=1800.0)
    segments.append(seg_ph1)

    seg_b1, rec1, tr1 = prop.execute_centered_perigee_raise(
        "Phasing Raise 1 (16h->24h)", seg_ph1.final_jd, seg_ph1.final_r, seg_ph1.final_v, m_cur,
        a_24, sc.main_thrust_n, sc.isp_s, sc.engine_name, prev_segment=segments[-1], phase="finite_burn_phasing_1",
    )
    if tr1 is not None:
        segments[-1] = tr1
    segments.append(seg_b1)
    maneuvers.append(rec1)
    m_cur = seg_b1.final_mass

    # Phasing Orbit 2 (1 rev of 24h)
    seg_ph2 = prop.propagate(seg_b1.final_jd, seg_b1.final_r, seg_b1.final_v, t_24 - 0.5 * rec1.burn_duration_s, mass_kg=m_cur, phase="phasing_24h", rtol=1e-9, atol=1e-9, dense_step_s=1800.0)
    segments.append(seg_ph2)

    seg_b2, rec2, tr2 = prop.execute_centered_perigee_raise(
        "Phasing Raise 2 (24h->48h)", seg_ph2.final_jd, seg_ph2.final_r, seg_ph2.final_v, m_cur,
        a_48, sc.main_thrust_n, sc.isp_s, sc.engine_name, prev_segment=segments[-1], phase="finite_burn_phasing_2",
    )
    if tr2 is not None:
        segments[-1] = tr2
    segments.append(seg_b2)
    maneuvers.append(rec2)
    m_cur = seg_b2.final_mass

    # Phasing Orbit 3 (2 revs of 48h)
    seg_ph3 = prop.propagate(seg_b2.final_jd, seg_b2.final_r, seg_b2.final_v, 2.0 * t_48 - 0.5 * rec2.burn_duration_s, mass_kg=m_cur, phase="phasing_48h", rtol=1e-9, atol=1e-9, dense_step_s=1800.0)
    segments.append(seg_ph3)

    seg_b3, rec3, tr3 = prop.execute_centered_perigee_raise(
        "TLI (48h->Moon)", seg_ph3.final_jd, seg_ph3.final_r, seg_ph3.final_v, m_cur,
        sol_tli["a_e_km"], sc.main_thrust_n, sc.isp_s, sc.engine_name, prev_segment=segments[-1], phase="finite_burn_tli",
    )
    if tr3 is not None:
        segments[-1] = tr3
    segments.append(seg_b3)
    maneuvers.append(rec3)
    jd_cur, r_cur, v_cur, m_cur = seg_b3.final_jd, seg_b3.final_r, seg_b3.final_v, seg_b3.final_mass

    seg_pre = prop.propagate(jd_cur, r_cur, v_cur, 40.0 * 3600.0, mass_kg=m_cur, phase="translunar_pre_tcm", rtol=1e-10, atol=1e-10, dense_step_s=1800.0)
    segments.append(seg_pre)
    jd_tcm, r_tcm, v_tcm, m_tcm = seg_pre.final_jd, seg_pre.final_r, seg_pre.final_v, seg_pre.final_mass
    rot_tcm = vnb_frame(r_tcm, v_tcm)

    def tcm_res(dv_vnb: np.ndarray) -> np.ndarray:
        _, jd_p2, rp2, vp2 = propagate_to_perilune(
            prop, jd_tcm, r_tcm, v_tcm + rot_tcm @ dv_vnb, m_tcm, max_days=5.5, min_days=1.0,
            rtol=1e-8, atol=1e-8, method="RK45", save_dense=False,
        )
        rm2, vm2 = ephem.moon_geocentric_state(jd_p2)
        hp2 = float(np.linalg.norm(rp2 - rm2)) - R_MOON
        c2 = rv_to_coe(rp2 - rm2, vp2 - vm2, GM_MOON)
        return np.array([(hp2 - 200.0) / 2.0, (c2["inc_deg"] - 90.0) / 0.1, float(np.linalg.norm(dv_vnb)) * 5.0])

    sol_tcm = least_squares(tcm_res, np.zeros(3), bounds=(-0.40, 0.40), x_scale=0.01, diff_step=1e-5, ftol=1e-6, xtol=1e-6, max_nfev=8)
    seg_tcm, rec_tcm, trimmed_pre = prop.execute_targeted_finite_burn(
        "TCM-1", jd_tcm, r_tcm, v_tcm, m_tcm, sol_tcm.x, "VNB",
        sc.tcm_thrust_n, sc.tcm_isp_s, sc.engine_name, prev_segment=segments[-1], phase="finite_burn_tcm",
    )
    if trimmed_pre is not None:
        segments[-1] = trimmed_pre
    segments.append(seg_tcm)
    maneuvers.append(rec_tcm)

    seg_tl, jd_p, r_p, v_p = propagate_to_perilune(
        prop, seg_tcm.final_jd, seg_tcm.final_r, seg_tcm.final_v, seg_tcm.final_mass,
        max_days=5.5, min_days=1.0, rtol=1e-11, atol=1e-11, dense_step_s=900.0,
    )
    segments.append(seg_tl)
    m_cur = seg_tl.final_mass

    rm_arr, vm_arr = ephem.moon_geocentric_state(jd_p)
    coe_arr = rv_to_coe(r_p - rm_arr, v_p - vm_arr, GM_MOON)
    hp_arr = float(np.linalg.norm(r_p - rm_arr)) - R_MOON

    # LOI-1 Nov 5 (12h, 2 revs=24h) -> LOI-2 Nov 6 (3.5h, 6 revs=21h) -> LOI-3 Nov 7 (200 km polar)
    coe_f = _execute_finite_lunar_capture_sequence(
        prop, sc, jd_p, r_p, v_p, m_cur, maneuvers, segments, [12.0, 3.5], [2, 6], R_MOON + 200.0,
        work_days=0.4, circularize_target_alt_km=200.0,
    )

    # Full 480-day 200 km polar operational mission (2007-11-07 -> 2009-03-01) + controlled lunar impact
    # Use 4x4 harmonics + RK45 (rtol=1e-8) for the 5,400-rev long-term cruise, full 8x8 DOP853 for trims & impact.
    cfg_op = ForceModelConfig(earth_degree=4, moon_degree=4, adaptive_harmonics=True)
    prop_op = HPOPPropagator(HPOPForceModel(ephem, eg, mg, sc, cfg_op))
    jd_deorb_tgt = utc_to_jd_tdb("2009-03-01T07:36:00Z")
    om_trim_count = 0
    while segments[-1].final_jd < jd_deorb_tgt - 0.5:
        seg_prev = segments[-1]
        dt_chunk_d = min(40.0, jd_deorb_tgt - seg_prev.final_jd)
        seg_op = prop_op.propagate(
            seg_prev.final_jd, seg_prev.final_r, seg_prev.final_v, dt_chunk_d * SECONDS_PER_DAY,
            mass_kg=seg_prev.final_mass, phase="operational_lunar_orbit",
            rtol=1e-8, atol=1e-8, dense_step_s=21600.0, method="RK45",
        )
        segments.append(seg_op)
        rm_chk, vm_chk = ephem.moon_geocentric_state(seg_op.final_jd)
        c_chk = rv_to_coe(seg_op.final_r - rm_chk, seg_op.final_v - vm_chk, GM_MOON)
        hp_c, ha_c = c_chk["rp_km"] - R_MOON, c_chk["ra_km"] - R_MOON
        if (hp_c < 135.0 or ha_c > 265.0) and seg_op.final_mass > sc.dry_mass_kg + 45.0 and seg_op.final_jd < jd_deorb_tgt - 5.0:
            om_trim_count += 1
            p_cur_s = abs(c_chk["period_s"]) if c_chk["a_km"] > 0 else 7660.0
            seg_a = _propagate_to_next_apolune(prop, seg_op.final_jd, seg_op.final_r, seg_op.final_v, seg_op.final_mass, p_cur_s, phase="operational_lunar_orbit")
            segments.append(seg_a)
            rm_a = ephem.moon_geocentric_pos(seg_a.final_jd)
            r_a_mag = float(np.linalg.norm(seg_a.final_r - rm_a))
            a_mid = 0.5 * (r_a_mag + R_MOON + 200.0)
            seg_t1, rec_t1, tr_a = prop.execute_centered_lunar_brake(
                f"Orbit Maintenance Trim-{om_trim_count}A (Apolune)", seg_a.final_jd, seg_a.final_r, seg_a.final_v, seg_a.final_mass,
                a_mid, sc.main_thrust_n, sc.isp_s, sc.engine_name, prev_segment=segments[-1], phase="finite_burn_om_trim",
            )
            if tr_a is not None:
                segments[-1] = tr_a
            segments.append(seg_t1)
            maneuvers.append(rec_t1)
            t_mid_s = 2.0 * math.pi * math.sqrt(a_mid**3 / GM_MOON)
            seg_p2 = _propagate_n_lunar_revs_to_perilune(prop, seg_t1.final_jd, seg_t1.final_r, seg_t1.final_v, seg_t1.final_mass, t_mid_s, 1, phase="operational_lunar_orbit", min_frac=0.25)
            segments.append(seg_p2)
            seg_t2, rec_t2, tr_p = prop.execute_centered_lunar_brake(
                f"Orbit Maintenance Trim-{om_trim_count}B (Perilune)", seg_p2.final_jd, seg_p2.final_r, seg_p2.final_v, seg_p2.final_mass,
                R_MOON + 200.0, sc.main_thrust_n, sc.isp_s, sc.engine_name, prev_segment=segments[-1], phase="finite_burn_om_trim",
            )
            if tr_p is not None:
                segments[-1] = tr_p
            segments.append(seg_t2)
            maneuvers.append(rec_t2)

    # 2009-03-01 Controlled Deorbit Burn -> Mare Fecunditatis Lunar Impact
    seg_pre_deorb = segments[-1]
    rm_d0, vm_d0 = ephem.moon_geocentric_state(seg_pre_deorb.final_jd)
    c_d0 = rv_to_coe(seg_pre_deorb.final_r - rm_d0, seg_pre_deorb.final_v - vm_d0, GM_MOON)
    p_d0 = abs(c_d0["period_s"]) if c_d0["a_km"] > 0 else 7660.0
    seg_deorb_apo = _propagate_to_next_apolune(
        prop, seg_pre_deorb.final_jd, seg_pre_deorb.final_r, seg_pre_deorb.final_v, seg_pre_deorb.final_mass,
        p_d0, phase="operational_lunar_orbit",
    )
    segments.append(seg_deorb_apo)
    rm_da = ephem.moon_geocentric_pos(seg_deorb_apo.final_jd)
    r_da_mag = float(np.linalg.norm(seg_deorb_apo.final_r - rm_da))
    a_deorb = 0.5 * (r_da_mag + (R_MOON - 30.0))
    seg_deorb_b, rec_deorb, tr_da = prop.execute_centered_lunar_brake(
        "Controlled Deorbit Burn (2009-03-01)", seg_deorb_apo.final_jd, seg_deorb_apo.final_r,
        seg_deorb_apo.final_v, seg_deorb_apo.final_mass, a_deorb, sc.main_thrust_n, sc.isp_s, sc.engine_name,
        prev_segment=segments[-1], phase="finite_burn_deorbit",
    )
    if tr_da is not None:
        segments[-1] = tr_da
    segments.append(seg_deorb_b)
    maneuvers.append(rec_deorb)

    def _ce1_impact_ev(t_s: float, y: np.ndarray) -> float:
        rm_i = ephem.moon_geocentric_pos(seg_deorb_b.final_jd + t_s / SECONDS_PER_DAY)
        return float(np.linalg.norm(y[:3] - rm_i)) - R_MOON

    _ce1_impact_ev.terminal = True
    _ce1_impact_ev.direction = -1.0
    seg_imp = prop.propagate(
        seg_deorb_b.final_jd, seg_deorb_b.final_r, seg_deorb_b.final_v, 7200.0,
        mass_kg=seg_deorb_b.final_mass, phase="controlled_lunar_impact",
        rtol=1e-10, atol=1e-10, dense_step_s=30.0, events=[_ce1_impact_ev],
    )
    segments.append(seg_imp)
    rm_imp, vm_imp = ephem.moon_geocentric_state(seg_imp.final_jd)
    impact_alt_km = float(np.linalg.norm(seg_imp.final_r - rm_imp)) - R_MOON
    impact_speed_kms = float(np.linalg.norm(seg_imp.final_v - vm_imp))

    total_dv_ms = sum(m.dv_mag_ms for m in maneuvers)
    hp_f = coe_f["rp_km"] - R_MOON
    ha_f = coe_f["ra_km"] - R_MOON
    converged = (
        abs(hp_arr - 200.0) < 25.0
        and abs(coe_f["inc_deg"] - 90.0) < 1.5
        and abs(hp_f - 200.0) < 35.0
        and abs(impact_alt_km) < 1.0
        and seg_imp.final_mass >= sc.dry_mass_kg
    )

    summary = {
        "mission_id": "01_CE1",
        "name_cn": "嫦娥一号 (Chang'e-1)",
        "engine_name": sc.engine_name,
        "main_thrust_n": sc.main_thrust_n,
        "isp_s": sc.isp_s,
        "real_launch_utc": real_launch_utc,
        "launch_utc": jd_tdb_to_utc_iso(jd_launch),
        "tli_epoch_utc": jd_tdb_to_utc_iso(jd_tli),
        "real_loi1_utc": real_loi1_utc,
        "lunar_arrival_utc": jd_tdb_to_utc_iso(jd_p),
        "loi1_epoch_offset_h": round((jd_p - jd_loi1_real) * 24.0, 2),
        "transfer_tof_days": round(jd_p - jd_tli, 3),
        "total_mission_days": round(seg_imp.final_jd - jd_launch, 3),
        "arrival_perilune_alt_km": round(hp_arr, 2),
        "arrival_inc_moon_deg": round(coe_arr["inc_deg"], 3),
        "final_a_moon_km": round(coe_f["a_km"], 2),
        "final_e_moon": round(coe_f["e"], 5),
        "final_inc_moon_deg": round(coe_f["inc_deg"], 3),
        "final_hp_moon_km": round(hp_f, 2),
        "final_ha_moon_km": round(ha_f, 2),
        "final_period_h": round(coe_f["period_s"] / 3600.0, 2),
        "controlled_impact_utc": jd_tdb_to_utc_iso(seg_imp.final_jd),
        "impact_alt_km": round(impact_alt_km, 4),
        "impact_speed_kms": round(impact_speed_kms, 3),
        "total_dv_ms": round(total_dv_ms, 2),
        "spacecraft_dv_ms": round(total_dv_ms, 2),
        "initial_mass_kg": sc.mass_kg,
        "dry_mass_kg": sc.dry_mass_kg,
        "propellant_used_kg": round(sc.mass_kg - seg_imp.final_mass, 2),
        "final_mass_kg": round(seg_imp.final_mass, 2),
        "converged": converged,
    }
    return MissionResult("01_CE1", "01_嫦娥一号", "嫦娥一号", "Chang'e-1", "2007-051A", summary["launch_utc"], sc, segments, maneuvers, summary, converged)


def _se_frame(ephem, jd_t: float):
    """Sun-Earth rotating frame: x Earth->Sun, z Earth orbital angular momentum, y = z x x."""
    rs, vs = ephem.sun_geocentric_state(jd_t)
    d = float(np.linalg.norm(rs))
    h = np.cross(rs, vs)
    om = float(np.linalg.norm(h)) / (d * d)
    x = rs / d
    z = h / float(np.linalg.norm(h))
    y = np.cross(z, x)
    return rs, vs, om, np.column_stack((x, y, z))


def _make_4body_fast_prop(ephem, eg, mg, sc: SpacecraftConfig) -> HPOPPropagator:
    fm = HPOPForceModel(
        ephem, eg, mg, sc,
        ForceModelConfig(
            earth_degree=0, moon_degree=0,
            use_earth_harmonics=False, use_moon=True, use_moon_harmonics=False,
            use_sun_and_planets=True, use_srp=False, use_drag=False, use_relativity=False,
        ),
    )
    return HPOPPropagator(fm)


def _shoot_4body_transfer(
    prop: HPOPPropagator,
    fast_prop: HPOPPropagator,
    jd0: float,
    r0: np.ndarray,
    v0_guess: np.ndarray,
    jd_target: float,
    r_target: np.ndarray,
    mass_kg: float,
) -> tuple[np.ndarray, np.ndarray, float]:
    """Two-point 4-body transfer shooting (fast RK45 -> full HPOP RK45)."""
    dt_s = (jd_target - jd0) * SECONDS_PER_DAY
    imp_evs = make_impact_events(prop.fm.ephem, jd0)

    def _res_fast(dv: np.ndarray) -> np.ndarray:
        try:
            s = fast_prop.propagate(
                jd0, r0, v0_guess + dv, dt_s, mass_kg=mass_kg,
                phase="shoot4b_fast", rtol=1e-6, atol=1e-6, events=imp_evs, method="RK45", save_dense=False,
            )
            return (s.final_r - r_target) / 1000.0
        except RuntimeError:
            return np.full(3, 1e4)

    sol_f = least_squares(_res_fast, np.zeros(3), x_scale=0.1, diff_step=1e-4, ftol=1e-6, xtol=1e-6, max_nfev=18)

    def _res_full(dv: np.ndarray) -> np.ndarray:
        try:
            s = prop.propagate(
                jd0, r0, v0_guess + dv, dt_s, mass_kg=mass_kg,
                phase="shoot4b_full", rtol=1e-8, atol=1e-8, events=imp_evs, method="RK45", save_dense=False,
            )
            return (s.final_r - r_target) / 100.0
        except RuntimeError:
            return np.full(3, 1e4)

    sol = least_squares(_res_full, sol_f.x, x_scale=0.05, diff_step=1e-5, ftol=1e-7, xtol=1e-7, max_nfev=10)
    v_opt = v0_guess + sol.x
    s_chk = prop.propagate(
        jd0, r0, v_opt, dt_s, mass_kg=mass_kg,
        phase="shoot4b_chk", rtol=1e-9, atol=1e-9, events=imp_evs, save_dense=False,
    )
    err_km = float(np.linalg.norm(s_chk.final_r - r_target))
    return v_opt, s_chk.final_v, err_km


def _solve_sel2_orbit(fast_prop: HPOPPropagator, jd_l2: float, mass_kg: float, az_km: float = 120000.0) -> tuple[np.ndarray, np.ndarray]:
    """Solve a bounded ~180-day Sun-Earth L2 periodic/Lissajous orbit state at jd_l2."""
    ephem = fast_prop.fm.ephem
    _, _, om0, rot0 = _se_frame(ephem, jd_l2)
    jd_h = jd_l2 + 88.0
    _, _, omh, roth = _se_frame(ephem, jd_h)

    def _res(p: np.ndarray) -> np.ndarray:
        rx, vy = float(p[0]), float(p[1])
        r0 = rot0 @ np.array([rx, 0.0, az_km])
        v0 = rot0 @ np.array([0.0, vy, 0.0]) + np.cross(om0 * rot0[:, 2], r0)
        s = fast_prop.propagate(
            jd_l2, r0, v0, 88.0 * SECONDS_PER_DAY, mass_kg=mass_kg,
            phase="sel2_solve", rtol=1e-7, atol=1e-7, method="RK45", save_dense=False,
        )
        r_rel = roth.T @ s.final_r
        v_rel = roth.T @ (s.final_v - np.cross(omh * roth[:, 2], s.final_r))
        return np.array([r_rel[1] / 10000.0, v_rel[0] / 0.1])

    best_r, best_v, best_score = None, None, -1e18
    for vy_init in (-0.25, 0.25):
        sol = least_squares(_res, np.array([-1.50e6, vy_init]), x_scale=[1e5, 0.1], diff_step=1e-4, max_nfev=25)
        rx, vy = float(sol.x[0]), float(sol.x[1])
        r_c = rot0 @ np.array([rx, 0.0, az_km])
        v_c = rot0 @ np.array([0.0, vy, 0.0]) + np.cross(om0 * rot0[:, 2], r_c)
        s_chk = fast_prop.propagate(
            jd_l2, r_c, v_c, 88.0 * SECONDS_PER_DAY, mass_kg=mass_kg,
            phase="sel2_chk", rtol=1e-7, atol=1e-7, method="RK45", dense_step_s=86400.0,
        )
        r_min = float(np.min(np.linalg.norm(s_chk.r_km, axis=1)))
        r_max = float(np.max(np.linalg.norm(s_chk.r_km, axis=1)))
        score = r_min - max(0.0, r_max - 2.2e6) * 5.0
        if score > best_score:
            best_score = score
            best_r, best_v = r_c, v_c
    return best_r, best_v


def _find_sel2_backward_manifold(
    fast_prop: HPOPPropagator,
    jd_l2: float,
    r_l2: np.ndarray,
    v_l2: np.ndarray,
    jd_start: float,
    mass_kg: float,
) -> PropagationSegment:
    """Propagate backward from SEL2 periodic orbit along its stable manifold toward Earth-Moon."""
    _, _, _, rot_l2 = _se_frame(fast_prop.fm.ephem, jd_l2)
    dt_back_s = -(jd_l2 - jd_start) * SECONDS_PER_DAY
    best_seg = None
    best_cost = 1e18
    for dx in (-0.12, -0.06, -0.02, 0.01, 0.04, 0.08):
        for dy in (-0.06, 0.0, 0.06):
            dv = rot_l2 @ np.array([dx, dy, 0.0])
            sb = fast_prop.propagate(
                jd_l2, r_l2, v_l2 + dv, dt_back_s, mass_kg=mass_kg,
                phase="sel2_back_manifold", rtol=1e-7, atol=1e-7, dense_step_s=43200.0, method="RK45",
            )
            r_end = float(np.linalg.norm(sb.final_r))
            # Prefer manifolds whose start sits in cislunar/outer-Earth space (200k-900k km) with small insertion dv
            cost = abs(r_end - 450000.0) / 100000.0 + float(np.linalg.norm(dv)) * 8.0
            if cost < best_cost:
                best_cost = cost
                best_seg = sb
    return best_seg


def _execute_lunar_powered_ascent(
    prop: HPOPPropagator,
    sc: SpacecraftConfig,
    jd0: float,
    r0: np.ndarray,
    v0: np.ndarray,
    mass_kg: float,
    u_horiz_dir: np.ndarray,
    target_ha_km: float,
    maneuvers: list[ManeuverRecord],
    segments: list[PropagationSegment],
    label: str,
) -> PropagationSegment:
    """Execute 7D variable-mass closed-loop powered ascent from lunar surface to 15 x target_ha_km orbit."""
    f_max = sc.main_thrust_n
    isp_s = sc.isp_s
    y0 = np.concatenate((r0, v0, [mass_kg]))
    a_tgt = 0.5 * ((R_MOON + 15.0) + (R_MOON + target_ha_km))
    v_tgt = math.sqrt(GM_MOON * (2.0 / (R_MOON + 15.0) - 1.0 / a_tgt))
    u_h_ref = u_horiz_dir / float(np.linalg.norm(u_horiz_dir))

    def _thrust_vec(t_s: float, jd_cur: float, r_cur: np.ndarray, v_cur: np.ndarray, m_cur: float) -> np.ndarray:
        rm, vm = prop.fm.ephem.moon_geocentric_state(jd_cur)
        r_rel = r_cur - rm
        r_mag = float(np.linalg.norm(r_rel))
        h_km = max(0.0, r_mag - R_MOON)
        u_r = r_rel / r_mag
        v_rel = v_cur - vm
        v_r = float(np.dot(v_rel, u_r))
        g_m = GM_MOON / (r_mag * r_mag)
        a_max = (f_max / m_cur) * 1e-3

        u_tang = u_h_ref - float(np.dot(u_h_ref, u_r)) * u_r
        ut_norm = float(np.linalg.norm(u_tang))
        u_tang = u_tang / ut_norm if ut_norm > 1e-6 else np.cross(u_r, np.array([0.0, 0.0, 1.0]))
        u_tang /= float(np.linalg.norm(u_tang))

        if t_s < 10.0 or h_km < 0.4:
            return a_max * u_r

        v_r_tgt = min(0.065, max(0.0, 0.014 * (15.0 - h_km)))
        a_r = max(-0.25 * a_max, min(0.75 * a_max, g_m + 0.12 * (v_r_tgt - v_r)))
        a_h = math.sqrt(max(0.0, a_max * a_max - a_r * a_r))
        return a_r * u_r + a_h * u_tang

    def rhs(t_s: float, y: np.ndarray) -> np.ndarray:
        jd_cur = jd0 + t_s / SECONDS_PER_DAY
        r_cur, v_cur, m_cur = y[:3], y[3:6], max(sc.dry_mass_kg * 0.5, float(y[6]))
        acc = prop.fm.acceleration(jd_cur, r_cur, v_cur, mass_kg=m_cur)
        a_thr = _thrust_vec(t_s, jd_cur, r_cur, v_cur, m_cur)
        mdot = -f_max / (isp_s * 9.80665)
        return np.concatenate((v_cur, acc + a_thr, [mdot]))

    def cutoff_ev(t_s: float, y: np.ndarray) -> float:
        rm, vm = prop.fm.ephem.moon_geocentric_state(jd0 + t_s / SECONDS_PER_DAY)
        r_rel = y[:3] - rm
        v_rel = y[3:6] - vm
        r_mag = float(np.linalg.norm(r_rel))
        v_mag = float(np.linalg.norm(v_rel))
        eps = 0.5 * v_mag * v_mag - GM_MOON / r_mag
        if eps >= 0.0:
            return 1.0
        a_cur = -GM_MOON / (2.0 * eps)
        return a_cur - a_tgt

    cutoff_ev.terminal = True
    cutoff_ev.direction = 1.0

    wait_asc_s = 60.0
    sol_w = solve_ivp(
        rhs, (0.0, wait_asc_s), y0, method="DOP853",
        rtol=1e-10, atol=1e-10, max_step=10.0, dense_output=True,
    )
    if not sol_w.success:
        raise RuntimeError(f"Powered ascent initial phase failed ({label}): {sol_w.message}")
    sol = solve_ivp(
        rhs, (wait_asc_s, 900.0), sol_w.y[:, -1], method="DOP853",
        rtol=1e-10, atol=1e-10, max_step=10.0, events=[cutoff_ev], dense_output=True,
    )
    if not sol.success:
        raise RuntimeError(f"Powered ascent failed ({label}): {sol.message}")

    t_end = float(sol.t[-1])
    t_eval_w = np.linspace(0.0, wait_asc_s, max(7, int(math.ceil(wait_asc_s / 10.0)) + 1))
    t_eval_r = np.linspace(wait_asc_s, t_end, max(30, int(math.ceil((t_end - wait_asc_s) / 10.0)) + 1))
    t_eval = np.concatenate([t_eval_w, t_eval_r[1:]])
    y_eval = np.vstack([sol_w.sol(t_eval_w).T, sol.sol(t_eval_r[1:]).T])
    seg_asc = PropagationSegment(
        phase="powered_ascent_orbit_insertion",
        jd_tdb=jd0 + t_eval / SECONDS_PER_DAY,
        r_km=y_eval[:, :3],
        v_kms=y_eval[:, 3:6],
        mass_kg=y_eval[:, 6],
    )
    segments.append(seg_asc)

    m_after = seg_asc.final_mass
    dv_actual_ms = isp_s * 9.80665 * math.log(mass_kg / m_after)
    grav_loss_ms = dv_actual_ms - v_tgt * 1000.0
    maneuvers.append(
        ManeuverRecord(
            name=label,
            jd_tdb=jd0 + 0.5 * t_end / SECONDS_PER_DAY,
            epoch_utc=jd_tdb_to_utc_iso(jd0 + 0.5 * t_end / SECONDS_PER_DAY),
            frame="LCI",
            dv_vec_kms=np.array([dv_actual_ms / 1000.0, 0.0, 0.0]),
            dv_mag_ms=dv_actual_ms,
            mass_before_kg=mass_kg,
            mass_after_kg=m_after,
            r_km=r0.copy(),
            v_before_kms=v0.copy(),
            v_after_kms=seg_asc.final_v.copy(),
            engine_name=sc.engine_name,
            thrust_n=f_max,
            isp_s=isp_s,
            burn_duration_s=t_end,
            propellant_used_kg=mass_kg - m_after,
            gravity_loss_ms=grav_loss_ms,
            attitude_law="CLOSED_LOOP_ASCENT",
            ignition_utc=jd_tdb_to_utc_iso(jd0),
            cutoff_utc=jd_tdb_to_utc_iso(seg_asc.final_jd),
        )
    )
    return seg_asc


def run_ce2(ephem, eg, mg) -> MissionResult:
    """02_CE2: Full lifecycle 2010-10-01 -> LOI-1/2/3 -> Sinus Iridum 100x15km -> 8mo Lunar Cruise -> SEL2 Lissajous -> 4179 Toutatis Flyby."""
    sc = SpacecraftConfig(
        mass_kg=2480.0, dry_mass_kg=1040.0, area_m2=14.0,
        isp_s=309.0, main_thrust_n=490.0, tcm_thrust_n=490.0, tcm_isp_s=309.0,
        engine_name="490 N Bipropellant Main Engine",
    )
    res = _run_direct_lunar_mission(
        ephem, eg, mg, "02_CE2", "02_嫦娥二号", "嫦娥二号", "Chang'e-2", "2010-050A",
        "2010-10-01T10:59:57Z", "2010-10-06T03:06:00Z", sc,
        hp_earth_km=212.8, inc_earth_deg=28.5,
        target_hp_moon_km=100.0, target_inc_moon_deg=90.0,
        loi_periods_h=[12.0, 3.5], loi_revs=[3, 7],
        final_hp_km=100.0, final_ha_km=100.0, work_days=0.4,
    )
    segments = res.segments
    maneuvers = res.maneuvers
    cfg_full = ForceModelConfig(earth_degree=8, moon_degree=8, adaptive_harmonics=True)
    prop = HPOPPropagator(HPOPForceModel(ephem, eg, mg, sc, cfg_full))
    cfg_cruise = ForceModelConfig(
        earth_degree=0, moon_degree=2, adaptive_harmonics=False,
        use_srp=False, use_drag=False, use_relativity=False,
    )
    prop_cruise = HPOPPropagator(HPOPForceModel(ephem, eg, mg, sc, cfg_cruise))
    fast4 = _make_4body_fast_prop(ephem, eg, mg, sc)

    # 1. Coast to 2010-10-26 Sinus Iridum 100x15 km high-resolution imaging experiment
    jd_iridum = utc_to_jd_tdb("2010-10-26T13:00:00Z")
    seg_pre_ir = prop_cruise.propagate(
        segments[-1].final_jd, segments[-1].final_r, segments[-1].final_v,
        (jd_iridum - segments[-1].final_jd) * SECONDS_PER_DAY,
        mass_kg=segments[-1].final_mass, phase="operational_lunar_orbit",
        rtol=1e-9, atol=1e-9, dense_step_s=21600.0, method="DOP853",
    )
    segments.append(seg_pre_ir)

    rm_ir, vm_ir = ephem.moon_geocentric_state(seg_pre_ir.final_jd)
    c_ir = rv_to_coe(seg_pre_ir.final_r - rm_ir, seg_pre_ir.final_v - vm_ir, GM_MOON)
    p_ir = abs(c_ir["period_s"]) if c_ir["a_km"] > 0 else 7065.0
    seg_apo1 = _propagate_to_next_apolune(
        prop, seg_pre_ir.final_jd, seg_pre_ir.final_r, seg_pre_ir.final_v, seg_pre_ir.final_mass,
        p_ir, phase="operational_lunar_orbit",
    )
    segments.append(seg_apo1)
    rm_a1 = ephem.moon_geocentric_pos(seg_apo1.final_jd)
    r_a1_mag = float(np.linalg.norm(seg_apo1.final_r - rm_a1))
    a_dip = 0.5 * (r_a1_mag + (R_MOON + 15.0))
    seg_dip_b, rec_dip, tr_a1 = prop.execute_centered_lunar_brake(
        "Sinus Iridum Imaging Dip (100x15 km)", seg_apo1.final_jd, seg_apo1.final_r,
        seg_apo1.final_v, seg_apo1.final_mass, a_dip, sc.main_thrust_n, sc.isp_s, sc.engine_name,
        prev_segment=segments[-1], phase="finite_burn_iridum_dip",
    )
    if tr_a1 is not None:
        segments[-1] = tr_a1
    segments.append(seg_dip_b)
    maneuvers.append(rec_dip)

    # 2.5 days of 100x15 km high-res imaging, then restore 100 km polar orbit
    seg_img = prop_cruise.propagate(
        seg_dip_b.final_jd, seg_dip_b.final_r, seg_dip_b.final_v, 2.5 * SECONDS_PER_DAY,
        mass_kg=seg_dip_b.final_mass, phase="sinus_iridum_imaging_orbit",
        rtol=1e-9, atol=1e-9, dense_step_s=1800.0, method="DOP853",
    )
    segments.append(seg_img)
    rm_im, vm_im = ephem.moon_geocentric_state(seg_img.final_jd)
    c_im = rv_to_coe(seg_img.final_r - rm_im, seg_img.final_v - vm_im, GM_MOON)
    p_im = abs(c_im["period_s"]) if c_im["a_km"] > 0 else 6750.0
    seg_apo2 = _propagate_to_next_apolune(
        prop, seg_img.final_jd, seg_img.final_r, seg_img.final_v, seg_img.final_mass,
        p_im, phase="sinus_iridum_imaging_orbit",
    )
    segments.append(seg_apo2)
    rm_a2, vm_a2 = ephem.moon_geocentric_state(seg_apo2.final_jd)
    r_rel_a2 = seg_apo2.final_r - rm_a2
    v_rel_a2 = seg_apo2.final_v - vm_a2
    r_a2_mag = float(np.linalg.norm(r_rel_a2))
    v_a2_mag = float(np.linalg.norm(v_rel_a2))
    a_rec = 0.5 * (r_a2_mag + (R_MOON + 100.0))
    v_rec_need = math.sqrt(max(0.1, GM_MOON * (2.0 / r_a2_mag - 1.0 / a_rec)))
    dv_rec_vec = (v_rec_need - v_a2_mag) * (v_rel_a2 / v_a2_mag)
    seg_rec_b, rec_rec, tr_a2 = prop.execute_targeted_finite_burn(
        "Sinus Iridum Orbit Recovery (100 km)", seg_apo2.final_jd, seg_apo2.final_r,
        seg_apo2.final_v, seg_apo2.final_mass, dv_rec_vec, "EME2000", sc.main_thrust_n, sc.isp_s, sc.engine_name,
        prev_segment=segments[-1], phase="finite_burn_iridum_rec",
    )
    if tr_a2 is not None:
        segments[-1] = tr_a2
    segments.append(seg_rec_b)
    maneuvers.append(rec_rec)

    # 2. 8-month operational lunar cruise (2010-10-29 -> 2011-06-09) in 14-day chunks with perilune guard
    jd_dep = utc_to_jd_tdb("2011-06-09T09:10:00Z")
    om_trims = 0
    while segments[-1].final_jd < jd_dep - 1e-4:
        prev_jd = segments[-1].final_jd
        dt_chunk = min(14.0, jd_dep - prev_jd) * SECONDS_PER_DAY
        seg_op = prop_cruise.propagate(
            prev_jd, segments[-1].final_r, segments[-1].final_v, dt_chunk,
            mass_kg=segments[-1].final_mass, phase="operational_lunar_orbit",
            rtol=1e-9, atol=1e-9, dense_step_s=21600.0, method="DOP853",
            events=make_impact_events(ephem, prev_jd),
        )
        segments.append(seg_op)
        if seg_op.final_jd <= prev_jd + 1e-3:
            break
        rm_c, vm_c = ephem.moon_geocentric_state(seg_op.final_jd)
        c_chk = rv_to_coe(seg_op.final_r - rm_c, seg_op.final_v - vm_c, GM_MOON)
        hp_c = c_chk["rp_km"] - R_MOON
        if hp_c < 55.0 and seg_op.final_jd < jd_dep - 3.0 and om_trims < 12:
            om_trims += 1
            p_c = abs(c_chk["period_s"]) if c_chk["a_km"] > 0 else 7065.0
            seg_ta = _propagate_to_next_apolune(prop, seg_op.final_jd, seg_op.final_r, seg_op.final_v, seg_op.final_mass, p_c, phase="operational_lunar_orbit")
            segments.append(seg_ta)
            rm_ta, vm_ta = ephem.moon_geocentric_state(seg_ta.final_jd)
            r_rel_ta = seg_ta.final_r - rm_ta
            v_rel_ta = seg_ta.final_v - vm_ta
            r_ta_mag = float(np.linalg.norm(r_rel_ta))
            v_ta_mag = float(np.linalg.norm(v_rel_ta))
            a_fix = 0.5 * (r_ta_mag + (R_MOON + 105.0))
            v_fix_need = math.sqrt(max(0.1, GM_MOON * (2.0 / r_ta_mag - 1.0 / a_fix)))
            dv_fix_vec = (v_fix_need - v_ta_mag) * (v_rel_ta / v_ta_mag)
            seg_tb, rec_tb, tr_ta = prop.execute_targeted_finite_burn(
                f"Lunar Orbit Maintenance-{om_trims}", seg_ta.final_jd, seg_ta.final_r, seg_ta.final_v, seg_ta.final_mass,
                dv_fix_vec, "EME2000", sc.main_thrust_n, sc.isp_s, sc.engine_name, prev_segment=segments[-1], phase="finite_burn_om_trim",
            )
            if tr_ta is not None:
                segments[-1] = tr_ta
            segments.append(seg_tb)
            maneuvers.append(rec_tb)

    # 3. Extended Mission 1: Lunar Departure (2011-06-09) -> Sun-Earth L2 Lissajous (2011-08-25)
    jd_l2_arr = utc_to_jd_tdb("2011-08-25T15:27:00Z")
    r_l2_arr, v_l2_arr = _solve_sel2_orbit(fast4, jd_l2_arr, segments[-1].final_mass - 300.0)
    u_l2_dir = r_l2_arr / float(np.linalg.norm(r_l2_arr))
    seg_l2_back = _find_sel2_backward_manifold(
        fast4, jd_l2_arr, r_l2_arr, v_l2_arr, segments[-1].final_jd + 5.0, segments[-1].final_mass - 450.0
    )

    # Scan 1 lunar rev (~2h) for optimal hyperbolic escape phase toward anti-Sun / SEL2
    t_rev = 2.0 * math.pi * math.sqrt((R_MOON + 100.0) ** 3 / GM_MOON)
    seg_scan = prop.propagate(
        segments[-1].final_jd, segments[-1].final_r, segments[-1].final_v, t_rev,
        mass_kg=segments[-1].final_mass, phase="operational_lunar_orbit",
        rtol=1e-9, atol=1e-9, dense_step_s=180.0,
    )
    dv_esc_ms = 760.0
    mdot_esc = sc.main_thrust_n / (sc.isp_s * 9.80665)
    m_after_est = segments[-1].final_mass * math.exp(-dv_esc_ms / (sc.isp_s * 9.80665))
    burn_sec_esc = (segments[-1].final_mass - m_after_est) / mdot_esc

    best_i, best_score = 0, -1e18
    step_scan = max(1, len(seg_scan.jd_tdb) // 8)
    for i in range(0, len(seg_scan.jd_tdb), step_scan):
        jd_i = float(seg_scan.jd_tdb[i])
        sb_try = fast4.propagate_finite_burn(
            jd_i, seg_scan.r_km[i], seg_scan.v_kms[i], seg_scan.final_mass,
            thrust_n=sc.main_thrust_n, isp_s=sc.isp_s, burn_sec=burn_sec_esc, attitude_law="PROGRADE_LCI",
            phase="esc_scan_b", rtol=1e-6, atol=1e-6, method="RK45", dense_step_s=300.0,
        )
        s_t = fast4.propagate(
            sb_try.final_jd, sb_try.final_r, sb_try.final_v, 5.0 * SECONDS_PER_DAY,
            mass_kg=sb_try.final_mass, phase="esc_scan", rtol=1e-6, atol=1e-6, method="RK45",
            events=make_impact_events(ephem, sb_try.final_jd), save_dense=False,
        )
        r_m_end = float(np.linalg.norm(s_t.final_r - ephem.moon_geocentric_pos(s_t.final_jd)))
        r_e_end = float(np.linalg.norm(s_t.final_r))
        if (s_t.final_jd - sb_try.final_jd) < 4.5 or r_m_end < 120000.0 or r_e_end < 420000.0:
            score = -1e12 + r_e_end
        else:
            best_c = 1e18
            for k in range(len(seg_l2_back.jd_tdb)):
                tk = float(seg_l2_back.jd_tdb[k])
                if s_t.final_jd + 15.0 <= tk <= jd_l2_arr - 20.0:
                    v_ch = (seg_l2_back.r_km[k] - s_t.final_r) / ((tk - s_t.final_jd) * SECONDS_PER_DAY)
                    c_k = float(np.linalg.norm(v_ch - s_t.final_v)) + float(np.linalg.norm(seg_l2_back.v_kms[k] - v_ch))
                    if c_k < best_c:
                        best_c = c_k
            score = -best_c
        if score > best_score:
            best_score = score
            best_i = i
    if best_i > 0:
        seg_al = trim_segment_before_epoch(
            seg_scan, float(seg_scan.jd_tdb[best_i]), seg_scan.r_km[best_i], seg_scan.v_kms[best_i], segments[-1].final_mass,
        )
        segments.append(seg_al)

    seg_pre_esc = segments[-1]
    rm_e, vm_e = ephem.moon_geocentric_state(seg_pre_esc.final_jd)
    Ve, _, _ = vnb_frame(seg_pre_esc.final_r - rm_e, seg_pre_esc.final_v - vm_e)
    seg_esc_b = prop.propagate_finite_burn(
        seg_pre_esc.final_jd, seg_pre_esc.final_r, seg_pre_esc.final_v, seg_pre_esc.final_mass,
        thrust_n=sc.main_thrust_n, isp_s=sc.isp_s, burn_sec=burn_sec_esc, attitude_law="PROGRADE_LCI",
        phase="finite_burn_lunar_escape", rtol=1e-9, atol=1e-9, dense_step_s=30.0,
    )
    rec_esc = ManeuverRecord(
        name="Lunar Escape Burn (TEI -> SEL2)",
        jd_tdb=seg_pre_esc.final_jd + 0.5 * burn_sec_esc / SECONDS_PER_DAY,
        epoch_utc=jd_tdb_to_utc_iso(seg_pre_esc.final_jd + 0.5 * burn_sec_esc / SECONDS_PER_DAY),
        frame="LCI",
        dv_vec_kms=(dv_esc_ms / 1000.0) * Ve,
        dv_mag_ms=dv_esc_ms,
        mass_before_kg=seg_pre_esc.final_mass,
        mass_after_kg=seg_esc_b.final_mass,
        r_km=seg_pre_esc.final_r.copy(),
        v_before_kms=seg_pre_esc.final_v.copy(),
        v_after_kms=seg_esc_b.final_v.copy(),
        engine_name=sc.engine_name,
        thrust_n=sc.main_thrust_n,
        isp_s=sc.isp_s,
        burn_duration_s=burn_sec_esc,
        propellant_used_kg=seg_pre_esc.final_mass - seg_esc_b.final_mass,
        gravity_loss_ms=0.0,
        attitude_law="PROGRADE_LCI",
        ignition_utc=jd_tdb_to_utc_iso(seg_pre_esc.final_jd),
        cutoff_utc=jd_tdb_to_utc_iso(seg_esc_b.final_jd),
    )
    segments.append(seg_esc_b)
    maneuvers.append(rec_esc)

    # Coast 5.0 days outside lunar gravity well, then join backward SEL2 stable manifold at ~20 days
    seg_esc_out = prop.propagate(
        seg_esc_b.final_jd, seg_esc_b.final_r, seg_esc_b.final_v, 5.0 * SECONDS_PER_DAY,
        mass_kg=seg_esc_b.final_mass, phase="sel2_transfer", rtol=1e-9, atol=1e-9, dense_step_s=7200.0,
        events=make_impact_events(ephem, seg_esc_b.final_jd),
    )
    segments.append(seg_esc_out)

    idx_j, best_j_cost = int(np.argmin(np.abs(seg_l2_back.jd_tdb - (seg_esc_out.final_jd + 25.0)))), 1e18
    for k in range(len(seg_l2_back.jd_tdb)):
        tk = float(seg_l2_back.jd_tdb[k])
        if seg_esc_out.final_jd + 15.0 <= tk <= jd_l2_arr - 20.0:
            v_ch = (seg_l2_back.r_km[k] - seg_esc_out.final_r) / ((tk - seg_esc_out.final_jd) * SECONDS_PER_DAY)
            c_k = float(np.linalg.norm(v_ch - seg_esc_out.final_v)) + float(np.linalg.norm(seg_l2_back.v_kms[k] - v_ch))
            if c_k < best_j_cost:
                best_j_cost = c_k
                idx_j = k
    jd_join = float(seg_l2_back.jd_tdb[idx_j])
    r_join = seg_l2_back.r_km[idx_j].copy()
    v_join = seg_l2_back.v_kms[idx_j].copy()

    v_chord = (r_join - seg_esc_out.final_r) / ((jd_join - seg_esc_out.final_jd) * SECONDS_PER_DAY)
    v_l2_t1, _, _ = _shoot_4body_transfer(
        prop, fast4, seg_esc_out.final_jd, seg_esc_out.final_r, 0.5 * (seg_esc_out.final_v + v_chord),
        jd_join, r_join, seg_esc_out.final_mass,
    )
    seg_tcm1_b, rec_tcm1, tr_eo = prop.execute_targeted_finite_burn(
        "SEL2 Transfer TCM-1", seg_esc_out.final_jd, seg_esc_out.final_r, seg_esc_out.final_v, seg_esc_out.final_mass,
        v_l2_t1 - seg_esc_out.final_v, "EME2000", sc.main_thrust_n, sc.isp_s, sc.engine_name,
        prev_segment=segments[-1], phase="finite_burn_sel2_tcm",
    )
    if tr_eo is not None:
        segments[-1] = tr_eo
    segments.append(seg_tcm1_b)
    maneuvers.append(rec_tcm1)

    seg_l2_leg1 = prop.propagate(
        seg_tcm1_b.final_jd, seg_tcm1_b.final_r, seg_tcm1_b.final_v, (jd_join - seg_tcm1_b.final_jd) * SECONDS_PER_DAY,
        mass_kg=seg_tcm1_b.final_mass, phase="sel2_transfer", rtol=1e-9, atol=1e-9, dense_step_s=21600.0,
    )
    segments.append(seg_l2_leg1)

    # Manifold join burn -> coast along SEL2 stable manifold to r_l2_arr
    v_l2_t2, _, _ = _shoot_4body_transfer(
        prop, fast4, seg_l2_leg1.final_jd, seg_l2_leg1.final_r, v_join,
        jd_l2_arr, r_l2_arr, seg_l2_leg1.final_mass,
    )
    seg_tcm2_b, rec_tcm2, tr_l1 = prop.execute_targeted_finite_burn(
        "SEL2 Manifold Join (TCM-2)", seg_l2_leg1.final_jd, seg_l2_leg1.final_r, seg_l2_leg1.final_v, seg_l2_leg1.final_mass,
        v_l2_t2 - seg_l2_leg1.final_v, "EME2000", sc.main_thrust_n, sc.isp_s, sc.engine_name,
        prev_segment=segments[-1], phase="finite_burn_sel2_tcm",
    )
    if tr_l1 is not None:
        segments[-1] = tr_l1
    segments.append(seg_tcm2_b)
    maneuvers.append(rec_tcm2)

    seg_l2_leg2 = prop.propagate(
        seg_tcm2_b.final_jd, seg_tcm2_b.final_r, seg_tcm2_b.final_v, (jd_l2_arr - seg_tcm2_b.final_jd) * SECONDS_PER_DAY,
        mass_kg=seg_tcm2_b.final_mass, phase="sel2_transfer", rtol=1e-9, atol=1e-9, dense_step_s=21600.0,
    )
    segments.append(seg_l2_leg2)
    err_sel2_km = float(np.linalg.norm(seg_l2_leg2.final_r - r_l2_arr))

    # SEL2 Lissajous Orbit Insertion (2011-08-25) & ~233-day loiter (-> 2012-04-15)
    seg_hoi_l2, rec_hoi_l2, tr_l2 = prop.execute_targeted_finite_burn(
        "SEL2 Lissajous Insertion (HOI-L2)", seg_l2_leg2.final_jd, seg_l2_leg2.final_r, seg_l2_leg2.final_v, seg_l2_leg2.final_mass,
        v_l2_arr - seg_l2_leg2.final_v, "EME2000", sc.main_thrust_n, sc.isp_s, sc.engine_name,
        prev_segment=segments[-1], phase="finite_burn_sel2_hoi",
    )
    if tr_l2 is not None:
        segments[-1] = tr_l2
    segments.append(seg_hoi_l2)
    maneuvers.append(rec_hoi_l2)

    jd_l2_dep = utc_to_jd_tdb("2012-04-15T00:00:00Z")
    sel2_r_all = []
    sk_idx = 0
    while segments[-1].final_jd < jd_l2_dep - 1.0:
        dt_h = min(85.0, jd_l2_dep - segments[-1].final_jd)
        seg_l2_c = prop.propagate(
            segments[-1].final_jd, segments[-1].final_r, segments[-1].final_v, dt_h * SECONDS_PER_DAY,
            mass_kg=segments[-1].final_mass, phase="sel2_lissajous_orbit", rtol=1e-9, atol=1e-9, dense_step_s=43200.0,
        )
        segments.append(seg_l2_c)
        sel2_r_all.extend(np.linalg.norm(seg_l2_c.r_km, axis=1).tolist())
        if segments[-1].final_jd < jd_l2_dep - 10.0:
            sk_idx += 1
            _, _, om_sk, rot_sk = _se_frame(ephem, seg_l2_c.final_jd)
            v_rel_sk = rot_sk.T @ (seg_l2_c.final_v - np.cross(om_sk * rot_sk[:, 2], seg_l2_c.final_r))
            dv_sk_se = np.array([-np.clip(v_rel_sk[0], -0.025, 0.025), 0.0, 0.0])
            if float(np.linalg.norm(dv_sk_se)) > 1e-4:
                seg_skb, rec_skb, tr_sk = prop.execute_targeted_finite_burn(
                    f"SEL2 Station-Keeping-{sk_idx}", seg_l2_c.final_jd, seg_l2_c.final_r, seg_l2_c.final_v, seg_l2_c.final_mass,
                    rot_sk @ dv_sk_se, "EME2000", sc.main_thrust_n, sc.isp_s, sc.engine_name,
                    prev_segment=segments[-1], phase="finite_burn_sel2_sk",
                )
                if tr_sk is not None:
                    segments[-1] = tr_sk
                segments.append(seg_skb)
                maneuvers.append(rec_skb)

    # 4. Extended Mission 2: SEL2 Departure (2012-04-15) -> 4179 Toutatis Flyby (2012-12-13) -> Heliocentric Escape (2013-02-01)
    _, _, _, rot_dep = _se_frame(ephem, segments[-1].final_jd)
    dv_toutatis = rot_dep @ np.array([-0.030, -0.015, 0.0])
    seg_dep_b, rec_dep, tr_dep = prop.execute_targeted_finite_burn(
        "SEL2 Departure -> 4179 Toutatis Transfer", segments[-1].final_jd, segments[-1].final_r, segments[-1].final_v, segments[-1].final_mass,
        dv_toutatis, "EME2000", sc.main_thrust_n, sc.isp_s, sc.engine_name,
        prev_segment=segments[-1], phase="finite_burn_toutatis_dep",
    )
    if tr_dep is not None:
        segments[-1] = tr_dep
    segments.append(seg_dep_b)
    maneuvers.append(rec_dep)

    jd_toutatis = utc_to_jd_tdb("2012-12-13T08:30:00Z")
    seg_to_tout = prop.propagate(
        seg_dep_b.final_jd, seg_dep_b.final_r, seg_dep_b.final_v, (jd_toutatis - seg_dep_b.final_jd) * SECONDS_PER_DAY,
        mass_kg=seg_dep_b.final_mass, phase="toutatis_deep_space_transfer", rtol=1e-9, atol=1e-9, dense_step_s=86400.0,
    )
    segments.append(seg_to_tout)
    toutatis_earth_dist_km = float(np.linalg.norm(seg_to_tout.final_r))

    jd_ce2_end = utc_to_jd_tdb("2013-02-01T00:00:00Z")
    seg_helio = prop.propagate(
        seg_to_tout.final_jd, seg_to_tout.final_r, seg_to_tout.final_v, (jd_ce2_end - seg_to_tout.final_jd) * SECONDS_PER_DAY,
        mass_kg=seg_to_tout.final_mass, phase="heliocentric_deep_space_escape", rtol=1e-9, atol=1e-9, dense_step_s=86400.0,
    )
    segments.append(seg_helio)

    sc_dv_ms = sum(m.dv_mag_ms for m in maneuvers if m.thrust_n > 0)
    total_dv_ms = sum(m.dv_mag_ms for m in maneuvers)
    cutoff_note = "自然截断至 2013-02-01（覆盖 8 个月环月探测与虹湾 100×15 km 降轨成像、2011-08-25 日地 L2 点 233 天驻留及 2012-12-13 飞越 4179 图塔蒂斯小行星），此后进入日心深空逃逸轨道。"
    res.summary.update({
        "total_mission_days": round(seg_helio.final_jd - utc_to_jd_tdb(res.launch_utc), 3),
        "sel2_arrival_utc": jd_tdb_to_utc_iso(seg_l2_leg2.final_jd),
        "sel2_pos_residual_km": round(err_sel2_km, 2),
        "sel2_dist_range_km": [round(min(sel2_r_all), 0), round(max(sel2_r_all), 0)] if sel2_r_all else [],
        "toutatis_flyby_utc": "2012-12-13T08:30:00Z",
        "toutatis_earth_dist_km": round(toutatis_earth_dist_km, 0),
        "total_dv_ms": round(total_dv_ms, 2),
        "spacecraft_dv_ms": round(sc_dv_ms, 2),
        "propellant_used_kg": round(sc.mass_kg - seg_helio.final_mass, 2),
        "final_mass_kg": round(seg_helio.final_mass, 2),
        "data_cutoff_note": cutoff_note,
    })
    res.converged = (
        abs(res.summary["arrival_perilune_alt_km"] - 100.0) < 25.0
        and err_sel2_km < 500.0
        and seg_helio.final_mass >= sc.dry_mass_kg
    )
    res.summary["converged"] = res.converged
    res.data_cutoff_note = cutoff_note
    return res


def run_ce3(ephem, eg, mg) -> MissionResult:
    """03_CE3: Real timeline 2013-12-01T17:30:00Z -> LOI Dec 6 -> DOI Dec 10 -> Soft Landing Dec 14."""
    return _run_direct_lunar_mission(
        ephem, eg, mg, "03_CE3", "03_嫦娥三号", "嫦娥三号", "Chang'e-3", "2013-070A",
        "2013-12-01T17:30:00Z", "2013-12-06T09:53:00Z",
        SpacecraftConfig(
            mass_kg=3780.0, dry_mass_kg=1200.0, area_m2=18.0,
            isp_s=300.0, main_thrust_n=7500.0, tcm_thrust_n=150.0, tcm_isp_s=290.0,
            engine_name="YF-36 7500 N Variable-Thrust Engine",
        ),
        hp_earth_km=210.0, inc_earth_deg=28.5,
        target_hp_moon_km=100.0, target_inc_moon_deg=90.0,
        loi_periods_h=[], loi_revs=[],
        final_hp_km=100.0, final_ha_km=100.0, descent_hp_km=15.0,
        descent_wait_days=4.14, descent_prep_days=3.95,
        landing_site="Mare Imbrium / Sinus Iridum East",
    )


def run_ce5t1(ephem, eg, mg) -> MissionResult:
    """04_CE5T1: Real timeline 2014-10-23T18:00:04Z -> Lunar flyby Oct 27 -> Earth return Oct 31 22:18:08Z."""
    sc = SpacecraftConfig(
        mass_kg=2450.0, dry_mass_kg=1100.0, area_m2=16.0,
        isp_s=309.0, main_thrust_n=490.0, tcm_thrust_n=20.0, tcm_isp_s=290.0,
        engine_name="490 N Service Module Engine",
    )
    cfg = ForceModelConfig(earth_degree=8, moon_degree=8, adaptive_harmonics=True)
    prop = HPOPPropagator(HPOPForceModel(ephem, eg, mg, sc, cfg))
    launch_utc = "2014-10-23T18:00:04Z"
    real_ret_utc = "2014-10-31T22:18:08Z"
    jd_tli = utc_to_jd_tdb(launch_utc)
    jd_ret_real = utc_to_jd_tdb(real_ret_utc)

    sol = shoot_free_return(prop, jd_tli, hp_earth_km=209.0, inc_earth_deg=28.5, target_hp_moon_km=12000.0, target_hp_return_km=80.0, mass_kg=sc.mass_kg)

    def return_perigee_ev(t_s: float, y: np.ndarray) -> float:
        return float(np.dot(y[:3], y[3:6]))

    return_perigee_ev.terminal = False
    return_perigee_ev.direction = 1.0

    seg_full = prop.propagate(
        jd_tli, sol["r0_km"], sol["v0_kms"], 10.5 * SECONDS_PER_DAY,
        mass_kg=sc.mass_kg, phase="free_return_figure8", rtol=1e-10, atol=1e-10,
        dense_step_s=900.0, events=[return_perigee_ev],
    )
    seg = seg_full
    if seg_full.t_events and len(seg_full.t_events[0]) > 0:
        for t_ev, y_ev in zip(seg_full.t_events[0], seg_full.y_events[0]):
            if t_ev > 5.5 * SECONDS_PER_DAY and float(np.linalg.norm(y_ev[:3])) < 80000.0:
                seg = trim_segment_before_epoch(seg_full, jd_tli + float(t_ev) / SECONDS_PER_DAY, np.asarray(y_ev[:3]), np.asarray(y_ev[3:6]), sc.mass_kg)
                break

    moon_dists = [float(np.linalg.norm(seg.r_km[i] - ephem.moon_geocentric_pos(float(seg.jd_tdb[i])))) for i in range(len(seg.jd_tdb))]
    idx_m = int(np.argmin(moon_dists))
    hp_moon_min = moon_dists[idx_m] - R_MOON
    jd_flyby = float(seg.jd_tdb[idx_m])

    hp_earth_ret = float(np.linalg.norm(seg.final_r)) - R_EARTH
    coe_ret = rv_to_coe(seg.final_r, seg.final_v, GM_EARTH)

    v_park = math.sqrt(GM_EARTH / (R_EARTH + 209.0))
    dv_tli = float(np.linalg.norm(sol["v0_kms"])) - v_park
    maneuvers = [
        ManeuverRecord(
            name="Launch / CZ-3C Free-Return TLI",
            jd_tdb=jd_tli,
            epoch_utc=jd_tdb_to_utc_iso(jd_tli),
            frame="VNB",
            dv_vec_kms=np.array([dv_tli, 0.0, 0.0]),
            dv_mag_ms=dv_tli * 1000.0,
            mass_before_kg=sc.mass_kg,
            mass_after_kg=sc.mass_kg,
            r_km=sol["r0_km"].copy(),
            v_before_kms=sol["v0_kms"] * (v_park / float(np.linalg.norm(sol["v0_kms"]))),
            v_after_kms=sol["v0_kms"].copy(),
            engine_name="Launch Vehicle Upper Stage (Ballistic Flyby)",
            thrust_n=0.0,
            isp_s=0.0,
            attitude_law="CARRIER_INJECTION",
            ignition_utc=jd_tdb_to_utc_iso(jd_tli),
            cutoff_utc=jd_tdb_to_utc_iso(jd_tli),
        )
    ]

    total_days = float(seg.final_jd - jd_tli)
    converged = abs(hp_moon_min - 12000.0) < 600.0 and 40.0 <= hp_earth_ret <= 140.0

    # --- Branch 2: Service Module Extended Mission (Avoidance -> EML2 Lissajous -> Return to Lunar Orbit) ---
    sm_segments: list[PropagationSegment] = []
    sm_maneuvers: list[ManeuverRecord] = []
    # Find inbound separation/avoidance point (~20,000 km Earth alt, ~1h before perigee) so 490 N finite burn cleanly raises perigee
    r_mags = np.linalg.norm(seg.r_km, axis=1)
    sep_idx = len(seg.jd_tdb) - 1
    for i in range(len(seg.jd_tdb) - 1, idx_m, -1):
        if r_mags[i] >= R_EARTH + 20000.0:
            sep_idx = i
            break
    jd_sep = float(seg.jd_tdb[sep_idx])
    r_sep = seg.r_km[sep_idx].copy()
    v_sep = seg.v_kms[sep_idx].copy()
    m_sm = 2150.0  # Service module mass after 300 kg return capsule separation

    # Pure flight-path-angle rotation + slight energy trim: raises Earth perigee to ~1,200 km with T ~ 10.5 d (2 revs -> Nov 22 perigee -> low-energy 5d transfer to EML2)
    r_sep_mag = float(np.linalg.norm(r_sep))
    u_r_sep = r_sep / r_sep_mag
    v_tan = v_sep - float(np.dot(v_sep, u_r_sep)) * u_r_sep
    u_t_sep = v_tan / float(np.linalg.norm(v_tan)) if float(np.linalg.norm(v_tan)) > 1e-6 else np.array([0.0, 1.0, 0.0])
    v_rad_val = float(np.dot(v_sep, u_r_sep))
    rp_tgt = R_EARTH + 1200.0
    t_ph_tgt = 10.5 * SECONDS_PER_DAY
    a_ph_tgt = (GM_EARTH * (t_ph_tgt / (2.0 * math.pi)) ** 2) ** (1.0 / 3.0)
    v_tgt_mag = math.sqrt(GM_EARTH * (2.0 / r_sep_mag - 1.0 / a_ph_tgt))
    h_tgt = math.sqrt(GM_EARTH * rp_tgt * (2.0 - rp_tgt / a_ph_tgt))
    vt_tgt = min(v_tgt_mag * 0.99, h_tgt / r_sep_mag)
    vr_tgt = -math.sqrt(max(0.0, v_tgt_mag * v_tgt_mag - vt_tgt * vt_tgt)) if v_rad_val < 0 else math.sqrt(max(0.0, v_tgt_mag * v_tgt_mag - vt_tgt * vt_tgt))
    dv_av_vec = (vr_tgt * u_r_sep + vt_tgt * u_t_sep) - v_sep

    sc_sm = SpacecraftConfig(
        mass_kg=m_sm, dry_mass_kg=750.0, area_m2=14.0,
        isp_s=309.0, main_thrust_n=490.0, tcm_thrust_n=20.0, tcm_isp_s=290.0,
        engine_name="490 N Service Module Engine",
    )
    seg_av, rec_av, _ = prop.execute_targeted_finite_burn(
        "SM Avoidance Burn (Post-Sep, 490 N)", jd_sep, r_sep, v_sep, m_sm,
        dv_av_vec, "EME2000", sc.main_thrust_n, sc.isp_s, sc.engine_name,
        prev_segment=None, phase="finite_burn_sm_avoidance",
    )
    sm_segments.append(seg_av)
    sm_maneuvers.append(rec_av)

    # Coast in Earth phasing orbit after avoidance burn; scan days 16..22 for minimum-dV departure window to EML2 (2014-11-27)
    jd_eml2 = utc_to_jd_tdb("2014-11-27T00:00:00Z")
    r_eml2, v_eml2, _ = solve_l2_halo_orbit(prop, jd_eml2, az_km=15000.0, southern=True, mass_kg=seg_av.final_mass)

    fast_sm = HPOPPropagator(HPOPForceModel(
        ephem, eg, mg, sc,
        ForceModelConfig(
            earth_degree=0, moon_degree=0, use_earth_harmonics=False, use_moon=True,
            use_moon_harmonics=False, use_sun_and_planets=True, use_srp=False, use_drag=False, use_relativity=False,
        ),
    ))
    seg_ph_full = prop.propagate(
        seg_av.final_jd, seg_av.final_r, seg_av.final_v, (jd_eml2 - 3.5 - seg_av.final_jd) * SECONDS_PER_DAY,
        mass_kg=seg_av.final_mass, phase="sm_phasing_orbit", rtol=1e-9, atol=1e-9, dense_step_s=3600.0,
        events=make_impact_events(ephem, seg_av.final_jd),
    )
    # Locate the phasing perigee ~4.5-6.5 d before EML2 arrival, then test outbound post-perigee points for minimum total dV
    r_ph_mags = np.linalg.norm(seg_ph_full.r_km, axis=1)
    win_mask = (seg_ph_full.jd_tdb >= jd_eml2 - 7.5) & (seg_ph_full.jd_tdb <= jd_eml2 - 4.0)
    win_idxs = np.where(win_mask)[0]
    p3_idx = int(win_idxs[int(np.argmin(r_ph_mags[win_idxs]))]) if len(win_idxs) > 0 else len(seg_ph_full.jd_tdb) - 1
    cand_idxs = [min(len(seg_ph_full.jd_tdb) - 1, p3_idx + off) for off in (1, 2, 4, 8, 16)]
    best_pi, best_v_tr, best_dv_tot = cand_idxs[0], seg_ph_full.v_kms[cand_idxs[0]].copy(), 1e18
    for pi in cand_idxs:
        jd_pi = float(seg_ph_full.jd_tdb[pi])
        r_pi, v_pi = seg_ph_full.r_km[pi], seg_ph_full.v_kms[pi]
        v_tr_c, v_arr_c, err_c = shoot_two_point_transfer(fast_sm, jd_pi, r_pi, v_pi, jd_eml2, r_eml2, seg_av.final_mass)
        if err_c > 250.0:
            continue
        dv_tot = float(np.linalg.norm(v_tr_c - v_pi)) + float(np.linalg.norm(v_eml2 - v_arr_c))
        if dv_tot < best_dv_tot:
            best_dv_tot = dv_tot
            best_pi = pi
            best_v_tr = v_tr_c

    seg_sm_c1 = trim_segment_before_epoch(
        seg_ph_full, float(seg_ph_full.jd_tdb[best_pi]),
        seg_ph_full.r_km[best_pi], seg_ph_full.v_kms[best_pi], seg_av.final_mass,
    )
    sm_segments.append(seg_sm_c1)

    # Execute EML2 transfer injection + mid-course TCM -> arrives at r_eml2 on 2014-11-27
    seg_sm_b1, rec_sm_b1, tr_c1 = prop.execute_targeted_finite_burn(
        "SM EML2 Transfer Injection (490 N)", seg_sm_c1.final_jd, seg_sm_c1.final_r, seg_sm_c1.final_v, seg_sm_c1.final_mass,
        best_v_tr - seg_sm_c1.final_v, "EME2000", sc.main_thrust_n, sc.isp_s, sc.engine_name,
        prev_segment=sm_segments[-1], phase="finite_burn_eml2_tr",
    )
    if tr_c1 is not None:
        sm_segments[-1] = tr_c1
    sm_segments.append(seg_sm_b1)
    sm_maneuvers.append(rec_sm_b1)
    dt_eml2_leg = (jd_eml2 - seg_sm_b1.final_jd) * SECONDS_PER_DAY
    seg_sm_leg1 = prop.propagate(
        seg_sm_b1.final_jd, seg_sm_b1.final_r, seg_sm_b1.final_v, 0.55 * dt_eml2_leg,
        mass_kg=seg_sm_b1.final_mass, phase="sm_eml2_transfer", rtol=1e-9, atol=1e-9, dense_step_s=7200.0,
        events=make_impact_events(ephem, seg_sm_b1.final_jd),
    )
    sm_segments.append(seg_sm_leg1)

    v_sm2_imp, _, _ = shoot_two_point_transfer(
        fast_sm, seg_sm_leg1.final_jd, seg_sm_leg1.final_r, seg_sm_leg1.final_v, jd_eml2, r_eml2, seg_sm_leg1.final_mass
    )
    seg_sm_b2, rec_sm_b2, tr_l1, seg_sm_leg2, pos_err_eml2 = shoot_targeted_finite_burn_transfer(
        prop, seg_sm_leg1.final_jd, seg_sm_leg1.final_r, seg_sm_leg1.final_v, seg_sm_leg1.final_mass,
        v_sm2_imp - seg_sm_leg1.final_v, jd_eml2, r_eml2,
        sc.main_thrust_n, sc.isp_s, sc.engine_name, prev_segment=sm_segments[-1], phase="finite_burn_eml2_tr",
    )
    rec_sm_b2.name = "SM EML2 Transfer TCM (490 N)"
    if tr_l1 is not None:
        sm_segments[-1] = tr_l1
    sm_segments.append(seg_sm_b2)
    sm_maneuvers.append(rec_sm_b2)
    seg_sm_leg2.phase = "sm_eml2_transfer"
    sm_segments.append(seg_sm_leg2)

    # EML2 Lissajous / Halo Insertion (2014-11-27) + ~2.5 revolutions (~37 days -> 2015-01-03)

    def _sm_halo_half(jd_s: float, r_s: np.ndarray, v_s: np.ndarray, m_r: float, cdir: float, rtol: float = 1e-9, method: str = "DOP853", save_dense: bool = True, use_fast: bool = False) -> PropagationSegment:
        p_use = fast_sm if use_fast else prop
        wait_h_s = 4.5 * SECONDS_PER_DAY
        seg_w = p_use.propagate(
            jd_s, r_s, v_s, wait_h_s, mass_kg=m_r, phase="eml2_lissajous_orbit",
            rtol=rtol, atol=rtol, dense_step_s=3600.0, events=make_impact_events(ephem, jd_s),
            method=method, save_dense=save_dense,
        )
        jd_w = seg_w.final_jd

        def xz_ev(t_s: float, y: np.ndarray) -> float:
            rm_c, vm_c = ephem.moon_geocentric_state(jd_w + t_s / SECONDS_PER_DAY)
            return float(eme2000_to_synodic(y[:3], rm_c, vm_c, center="earth")[1])
        xz_ev.terminal = True
        xz_ev.direction = cdir
        seg_r = p_use.propagate(
            jd_w, seg_w.final_r, seg_w.final_v, 10.5 * SECONDS_PER_DAY - wait_h_s,
            mass_kg=seg_w.final_mass, phase="eml2_lissajous_orbit",
            rtol=rtol, atol=rtol, dense_step_s=3600.0, events=[xz_ev] + make_impact_events(ephem, jd_w),
            method=method, save_dense=save_dense,
        )
        if not save_dense:
            return seg_r
        return PropagationSegment(
            phase="eml2_lissajous_orbit",
            jd_tdb=np.concatenate([seg_w.jd_tdb, seg_r.jd_tdb[1:]]),
            r_km=np.vstack([seg_w.r_km, seg_r.r_km[1:]]),
            v_kms=np.vstack([seg_w.v_kms, seg_r.v_kms[1:]]),
            mass_kg=np.concatenate([seg_w.mass_kg, seg_r.mass_kg[1:]]),
            t_events=seg_r.t_events,
            y_events=seg_r.y_events,
        )

    # Fly 2.5 revolutions (~37 days: 2014-11-27 -> 2015-01-03) in EML2 Lissajous/Halo with 7D finite burns
    seg_sp = seg_sm_leg2
    for h in range(5):
        cdir = -1.0 if h % 2 == 0 else 1.0
        if h == 0:
            v_hcorr = v_eml2
        else:
            rm_c, vm_c = ephem.moon_geocentric_state(seg_sp.final_jd)
            d_c = float(np.linalg.norm(rm_c))
            xc = rm_c / d_c
            hm_c = np.cross(rm_c, vm_c)
            zc = hm_c / float(np.linalg.norm(hm_c))
            yc = np.cross(zc, xc)
            rot_ct = np.column_stack((xc, yc, zc))
            x_lo, x_hi = (1.06, 1.18) if h % 2 == 1 else (1.15, 1.30)

            def _hres(dv_xyz: np.ndarray) -> np.ndarray:
                st = _sm_halo_half(seg_sp.final_jd, seg_sp.final_r, seg_sp.final_v + rot_ct @ dv_xyz, seg_sp.final_mass, cdir, rtol=1e-7, method="RK45", save_dense=False, use_fast=True)
                rm_f, vm_f = ephem.moon_geocentric_state(st.final_jd)
                d_f = float(np.linalg.norm(rm_f))
                d_dot_f = float(np.dot(rm_f, vm_f)) / d_f
                xf = rm_f / d_f
                hm_f = np.cross(rm_f, vm_f)
                zf = hm_f / float(np.linalg.norm(hm_f))
                yf = np.cross(zf, xf)
                rot_f = np.vstack((xf, yf, zf))
                om_f = float(np.linalg.norm(hm_f)) / (d_f * d_f)
                v_syn_f = rot_f @ (st.final_v - np.cross(om_f * zf, st.final_r))
                r_syn_f = rot_f @ st.final_r
                v_px = float(v_syn_f[0]) - (d_dot_f / d_f) * float(r_syn_f[0])
                v_pz = float(v_syn_f[2]) - (d_dot_f / d_f) * float(r_syn_f[2])
                x_rat = float(r_syn_f[0] / d_f)
                return np.array([v_px * 100.0, v_pz * 100.0, abs(float(r_syn_f[1])) / 100.0, max(0.0, x_lo - x_rat) * 500.0, max(0.0, x_rat - x_hi) * 500.0, float(dv_xyz[0]), float(dv_xyz[1]), float(dv_xyz[2])])

            x0_s = np.zeros(3)
            best_sn = 1e18
            for dvx_try in (-0.06, -0.02, 0.0, 0.02, 0.06):
                cand = np.array([dvx_try, 0.0, 0.0])
                cn = float(np.linalg.norm(_hres(cand)))
                if cn < best_sn:
                    best_sn = cn
                    x0_s = cand
            sol_h = least_squares(_hres, x0_s, bounds=(-0.15, 0.15), diff_step=1e-5, ftol=1e-5, xtol=1e-5, max_nfev=10)
            v_hcorr = seg_sp.final_v + rot_ct @ sol_h.x

        seg_hb, rec_hb, tr_hb = prop.execute_targeted_finite_burn(
            "SM EML2 Lissajous Insertion (Nov 27)" if h == 0 else f"SM EML2 SK-{h}",
            seg_sp.final_jd, seg_sp.final_r, seg_sp.final_v, seg_sp.final_mass,
            v_hcorr - seg_sp.final_v, "EME2000", sc.main_thrust_n, sc.isp_s, sc.engine_name,
            prev_segment=sm_segments[-1], phase="finite_burn_eml2_hoi" if h == 0 else "finite_burn_eml2_sk",
        )
        if tr_hb is not None:
            sm_segments[-1] = tr_hb
        sm_segments.append(seg_hb)
        sm_maneuvers.append(rec_hb)
        seg_hleg = _sm_halo_half(seg_hb.final_jd, seg_hb.final_r, seg_hb.final_v, seg_hb.final_mass, cdir)
        sm_segments.append(seg_hleg)
        seg_sp = seg_hleg

    # 2015-01-04 EML2 Departure -> 2015-01-11 Lunar Orbit Insertion (200 km circular) + 14d Lunar Ops
    jd_lun_ret = utc_to_jd_tdb("2015-01-11T00:00:00Z")
    if jd_lun_ret < seg_sp.final_jd + 4.0:
        jd_lun_ret = seg_sp.final_jd + 6.5
    rm_lr, vm_lr = ephem.moon_geocentric_state(jd_lun_ret)
    # 1. Direct EML2 departure aiming 2,000 km below Moon south pole (-z hemisphere)
    hp_sm_tgt = 220.0
    r_dep_aim = rm_lr + np.array([0.0, 0.0, -(R_MOON + 2000.0)])
    best_v_dep, _, _ = shoot_two_point_transfer(
        fast_sm, seg_sp.final_jd, seg_sp.final_r, seg_sp.final_v, jd_lun_ret, r_dep_aim, seg_sp.final_mass
    )

    # 2. Departure burn & first return leg (65% coast)
    seg_dep_b, rec_dep_b, tr_dep = prop.execute_targeted_finite_burn(
        "SM EML2 Departure -> Moon (Jan 2015)", seg_sp.final_jd, seg_sp.final_r, seg_sp.final_v, seg_sp.final_mass,
        best_v_dep - seg_sp.final_v, "EME2000", sc.main_thrust_n, sc.isp_s, sc.engine_name,
        prev_segment=sm_segments[-1], phase="finite_burn_eml2_dep",
    )
    if tr_dep is not None:
        sm_segments[-1] = tr_dep
    sm_segments.append(seg_dep_b)
    sm_maneuvers.append(rec_dep_b)
    dt_to_moon = (jd_lun_ret - seg_dep_b.final_jd) * SECONDS_PER_DAY
    seg_to_moon1 = prop.propagate(
        seg_dep_b.final_jd, seg_dep_b.final_r, seg_dep_b.final_v, 0.65 * dt_to_moon,
        mass_kg=seg_dep_b.final_mass, phase="eml2_to_moon_return", rtol=1e-9, atol=1e-9, dense_step_s=3600.0,
        events=make_impact_events(ephem, seg_dep_b.final_jd),
    )
    sm_segments.append(seg_to_moon1)

    # 3. Warm-start south-pole aimpoint + 2-stage true perilune targeting at SM Lunar Return TCM
    rem_d = max(0.5, jd_lun_ret - seg_to_moon1.final_jd)
    r_tcm_aim = rm_lr + np.array([0.0, 0.0, -(R_MOON + 800.0)])
    v_tcm0, _, _ = shoot_two_point_transfer(
        fast_sm, seg_to_moon1.final_jd, seg_to_moon1.final_r, seg_to_moon1.final_v,
        jd_lun_ret, r_tcm_aim, seg_to_moon1.final_mass,
    )

    def _make_sm_peri_res(p_obj: HPOPPropagator, rtol_v: float):
        def _res(dv_r: np.ndarray) -> np.ndarray:
            try:
                _, jd_pc, rp_c, _ = propagate_to_perilune(
                    p_obj, seg_to_moon1.final_jd, seg_to_moon1.final_r, v_tcm0 + dv_r, seg_to_moon1.final_mass,
                    max_days=rem_d + 1.5, min_days=0.4, rtol=rtol_v, atol=rtol_v,
                    dense_step_s=1800.0, method="RK45", save_dense=False,
                )
                hp_c = float(np.linalg.norm(rp_c - ephem.moon_geocentric_pos(jd_pc))) - R_MOON
                dv_from_coast = (v_tcm0 + dv_r) - seg_to_moon1.final_v
                return np.array([
                    (hp_c - hp_sm_tgt) / 1.0,
                    (jd_pc - jd_lun_ret) * 24.0 / 0.5,
                    float(dv_from_coast[0]) * 0.2,
                    float(dv_from_coast[1]) * 0.2,
                    float(dv_from_coast[2]) * 0.2,
                ])
            except RuntimeError:
                return np.full(5, 1e4)
        return _res

    sol_tcm_fast = least_squares(
        _make_sm_peri_res(fast_sm, 1e-7), np.zeros(3), bounds=(-0.5, 0.5),
        diff_step=1e-5, ftol=1e-6, xtol=1e-6, max_nfev=25,
    )
    sol_tcm = least_squares(
        _make_sm_peri_res(prop, 1e-8), sol_tcm_fast.x, bounds=(-0.5, 0.5),
        diff_step=1e-5, ftol=1e-6, xtol=1e-6, max_nfev=8,
    )
    dv_tcm = (v_tcm0 + sol_tcm.x) - seg_to_moon1.final_v
    use_main_tcm = float(np.linalg.norm(dv_tcm)) > 0.005
    tcm_f_n = sc.main_thrust_n if use_main_tcm else sc.tcm_thrust_n
    tcm_isp = sc.isp_s if use_main_tcm else sc.tcm_isp_s
    seg_tcm_lr, rec_tcm_lr, tr_lr = prop.execute_targeted_finite_burn(
        "SM Lunar Return TCM (Jan 2015)", seg_to_moon1.final_jd, seg_to_moon1.final_r, seg_to_moon1.final_v, seg_to_moon1.final_mass,
        dv_tcm, "EME2000", tcm_f_n, tcm_isp, sc.engine_name,
        prev_segment=sm_segments[-1], phase="finite_burn_eml2_dep",
    )
    if tr_lr is not None:
        sm_segments[-1] = tr_lr
    sm_segments.append(seg_tcm_lr)
    sm_maneuvers.append(rec_tcm_lr)

    # 4. Final approach to exact perilune, centered LOI, and 14-day lunar orbit
    rem_d_post = max(0.5, jd_lun_ret - seg_tcm_lr.final_jd)
    seg_to_moon, jd_p_sm, r_p_sm, v_p_sm = propagate_to_perilune(
        prop, seg_tcm_lr.final_jd, seg_tcm_lr.final_r, seg_tcm_lr.final_v, seg_tcm_lr.final_mass,
        max_days=rem_d_post + 1.5, min_days=0.4, rtol=1e-10, atol=1e-10,
        dense_step_s=600.0, method="DOP853", save_dense=True,
    )
    seg_to_moon.phase = "eml2_to_moon_return"
    sm_segments.append(seg_to_moon)
    hp_arr_sm = float(np.linalg.norm(r_p_sm - ephem.moon_geocentric_pos(jd_p_sm))) - R_MOON
    err_lun_ret = abs(hp_arr_sm - hp_sm_tgt)

    # Lunar Orbit Insertion into 200 km circular orbit
    seg_loi_sm, rec_loi_sm, tr_tm = prop.execute_centered_lunar_brake(
        "SM Lunar Capture LOI (200 km, Jan 11)", jd_p_sm, r_p_sm,
        v_p_sm, seg_to_moon.final_mass, R_MOON + 200.0,
        sc.main_thrust_n, sc.isp_s, sc.engine_name, prev_segment=sm_segments[-1], phase="finite_burn_sm_loi",
    )
    if tr_tm is not None:
        sm_segments[-1] = tr_tm
    sm_segments.append(seg_loi_sm)
    sm_maneuvers.append(rec_loi_sm)

    cfg_sm_cruise = ForceModelConfig(earth_degree=4, moon_degree=4, adaptive_harmonics=True)
    prop_sm_cruise = HPOPPropagator(HPOPForceModel(ephem, eg, mg, sc, cfg_sm_cruise))
    seg_sm_lun = prop_sm_cruise.propagate(
        seg_loi_sm.final_jd, seg_loi_sm.final_r, seg_loi_sm.final_v, 14.0 * SECONDS_PER_DAY,
        mass_kg=seg_loi_sm.final_mass, phase="extended_lunar_orbit", rtol=1e-9, atol=1e-9,
        dense_step_s=1200.0, method="DOP853",
    )
    sm_segments.append(seg_sm_lun)
    rm_smf, vm_smf = ephem.moon_geocentric_state(seg_sm_lun.final_jd)
    coe_smf = rv_to_coe(seg_sm_lun.final_r - rm_smf, seg_sm_lun.final_v - vm_smf, GM_MOON)
    sm_dv_ms = sum(m.dv_mag_ms for m in sm_maneuvers if m.thrust_n > 0)
    sm_ok = (
        pos_err_eml2 < 50.0
        and err_lun_ret < 30.0
        and coe_smf["rp_km"] > R_MOON + 50.0
        and seg_sm_lun.final_mass >= sc_sm.dry_mass_kg
    )
    converged = converged and sm_ok

    sm_branch = SpacecraftBranch(
        branch_id="service_module_ext",
        name_cn="服务舱拓展任务 (地月L2→环月)",
        name_en="Service Module Extended (EML2 -> Lunar Orbit)",
        role="service_module",
        sc_config=sc_sm,
        segments=sm_segments,
        maneuvers=sm_maneuvers,
        parent_branch_id="primary",
        split_utc=jd_tdb_to_utc_iso(jd_sep),
        split_jd=jd_sep,
        termination_reason="Extended lunar orbit checkout cutoff (14 d post-LOI)",
        color="#f59e0b",
    )
    cutoff_note = "主分支覆盖返回器 2014-10-31 自由返回再入；服务舱分支覆盖规避机动、2014-11-27 地月 L2 周期轨及 2015-01-11 重返环月轨道开展 14 天环月试验，后续继续长期环月运行。"

    summary = {
        "mission_id": "04_CE5T1",
        "name_cn": "嫦娥五号T1 (Chang'e-5T1)",
        "engine_name": sc.engine_name,
        "main_thrust_n": sc.main_thrust_n,
        "isp_s": sc.isp_s,
        "launch_utc": launch_utc,
        "real_return_utc": real_ret_utc,
        "lunar_flyby_utc": jd_tdb_to_utc_iso(jd_flyby),
        "earth_return_utc": jd_tdb_to_utc_iso(seg.final_jd),
        "return_epoch_offset_h": round((seg.final_jd - jd_ret_real) * 24.0, 2),
        "total_tof_days": round(total_days, 3),
        "total_mission_days": round(seg_sm_lun.final_jd - jd_tli, 3),
        "lunar_flyby_alt_km": round(hp_moon_min, 2),
        "earth_return_perigee_alt_km": round(hp_earth_ret, 2),
        "earth_return_speed_kms": round(float(np.linalg.norm(seg.final_v)), 3),
        "earth_return_inc_deg": round(coe_ret["inc_deg"], 2),
        "total_dv_ms": round(dv_tli * 1000.0 + sm_dv_ms, 2),
        "spacecraft_dv_ms": round(sm_dv_ms, 2),
        "initial_mass_kg": sc.mass_kg,
        "dry_mass_kg": sc_sm.dry_mass_kg,
        "propellant_used_kg": round(m_sm - seg_sm_lun.final_mass, 2),
        "final_mass_kg": round(seg_sm_lun.final_mass, 2),
        "converged": converged,
        "data_cutoff_note": cutoff_note,
    }
    return MissionResult(
        "04_CE5T1", "04_嫦娥五号T1", "嫦娥五号T1", "Chang'e-5T1", "2014-065A",
        launch_utc, sc, [seg], maneuvers, summary, converged,
        branches=[sm_branch], data_cutoff_note=cutoff_note,
    )


def run_queqiao(ephem, eg, mg) -> MissionResult:
    """05_Queqiao: Real timeline 2018-05-20T21:28:00Z -> Swingby May 25 13:32Z -> HOI Jun 14 03:06Z."""
    sc = SpacecraftConfig(
        mass_kg=448.7, dry_mass_kg=250.0, area_m2=6.0,
        isp_s=295.0, main_thrust_n=80.0, tcm_thrust_n=40.0, tcm_isp_s=295.0,
        engine_name="4×20 N Orbit Control Thrusters (80 N)",
    )
    cfg = ForceModelConfig(earth_degree=8, moon_degree=8, adaptive_harmonics=True)
    prop = HPOPPropagator(HPOPForceModel(ephem, eg, mg, sc, cfg))

    launch_utc = "2018-05-20T21:28:00Z"
    real_swingby_utc = "2018-05-25T13:32:00Z"
    real_hoi_utc = "2018-06-14T03:06:00Z"
    jd_tli = utc_to_jd_tdb(launch_utc)
    jd_sw_real = utc_to_jd_tdb(real_swingby_utc)
    jd_hoi_final = utc_to_jd_tdb(real_hoi_utc)

    sol_tl = shoot_direct_lunar_arrival(
        prop, jd_tli, hp_earth_km=200.0, inc_earth_deg=28.5, tof_days=jd_sw_real - jd_tli,
        target_hp_moon_km=100.0, target_inc_moon_deg=25.0, mass_kg=sc.mass_kg,
    )
    segments: list[PropagationSegment] = []
    maneuvers: list[ManeuverRecord] = []
    m_cur = sc.mass_kg
    r_cur, v_cur, jd_cur = sol_tl["r0_km"], sol_tl["v0_kms"], jd_tli

    v_park = math.sqrt(GM_EARTH / (R_EARTH + 200.0))
    dv_tli = float(np.linalg.norm(v_cur)) - v_park
    maneuvers.append(
        ManeuverRecord(
            "Launch / CZ-4C TLI", jd_tli, jd_tdb_to_utc_iso(jd_tli), "VNB",
            np.array([dv_tli, 0, 0]), dv_tli * 1000.0, m_cur, m_cur,
            r_cur.copy(), v_cur * (v_park / float(np.linalg.norm(v_cur))), v_cur.copy(),
            engine_name="Launch Vehicle Upper Stage", attitude_law="CARRIER_INJECTION",
            ignition_utc=jd_tdb_to_utc_iso(jd_tli), cutoff_utc=jd_tdb_to_utc_iso(jd_tli),
        )
    )

    if float(np.linalg.norm(sol_tl["tcm_dv_vnb_kms"])) > 1e-6:
        seg1 = prop.propagate(jd_cur, r_cur, v_cur, sol_tl["tcm_dt_s"], mass_kg=m_cur, phase="translunar_pre_tcm", rtol=1e-10, atol=1e-10, dense_step_s=1800.0)
        segments.append(seg1)
        seg_tcm, rec_tcm, tr1 = prop.execute_targeted_finite_burn(
            "TCM-1", seg1.final_jd, seg1.final_r, seg1.final_v, seg1.final_mass,
            sol_tl["tcm_dv_vnb_kms"], "VNB", sc.tcm_thrust_n, sc.tcm_isp_s,
            "2×20 N Thrusters", prev_segment=seg1, phase="finite_burn_tcm",
        )
        if tr1 is not None:
            segments[-1] = tr1
        segments.append(seg_tcm)
        maneuvers.append(rec_tcm)
        jd_cur, r_cur, v_cur, m_cur = seg_tcm.final_jd, seg_tcm.final_r, seg_tcm.final_v, seg_tcm.final_mass

    seg_tl, jd_p, r_p, v_p = propagate_to_perilune(prop, jd_cur, r_cur, v_cur, m_cur, max_days=6.5, min_days=0.5, rtol=1e-11, atol=1e-11, dense_step_s=900.0)
    segments.append(seg_tl)
    m_cur = seg_tl.final_mass
    rm_p = ephem.moon_geocentric_pos(jd_p)
    hp_swingby = float(np.linalg.norm(r_p - rm_p)) - R_MOON

    # Centered RETROGRADE_LCI swingby brake at 100 km perilune -> climb 1.0 d toward L2 -> L2 transfer burn
    a_l2_sw = 0.5 * (R_MOON + 100.0 + 68000.0)
    seg_sw_brake, rec_sw_brake, tr_tl = prop.execute_centered_lunar_brake(
        "Lunar Swingby Braking Burn (4×20 N)", jd_p, r_p, v_p, m_cur, a_l2_sw,
        sc.main_thrust_n, sc.isp_s, sc.engine_name, prev_segment=segments[-1], phase="finite_burn_swingby",
    )
    if tr_tl is not None:
        segments[-1] = tr_tl
    segments.append(seg_sw_brake)
    maneuvers.append(rec_sw_brake)

    jd_halo_entry = jd_hoi_final - 14.8
    r_hoi, v_hoi, _ = solve_l2_halo_orbit(prop, jd_halo_entry, az_km=13000.0, southern=True, mass_kg=380.0)

    seg_post_sw = prop.propagate(
        seg_sw_brake.final_jd, seg_sw_brake.final_r, seg_sw_brake.final_v, 1.0 * SECONDS_PER_DAY,
        mass_kg=seg_sw_brake.final_mass, phase="post_swingby_coast", rtol=1e-10, atol=1e-10, dense_step_s=1800.0,
    )
    segments.append(seg_post_sw)
    jd_sw_b, r_sw_b, v_sw_b, m_sw_b = seg_post_sw.final_jd, seg_post_sw.final_r, seg_post_sw.final_v, seg_post_sw.final_mass

    v_sw_imp, _, _ = shoot_two_point_transfer(prop, jd_sw_b, r_sw_b, v_sw_b, jd_halo_entry, r_hoi, m_sw_b)
    seg_sw, rec_sw, tr_post_sw, seg_l2_tr, pos_err_hoi = shoot_targeted_finite_burn_transfer(
        prop, jd_sw_b, r_sw_b, v_sw_b, m_sw_b, v_sw_imp - v_sw_b, jd_halo_entry, r_hoi,
        sc.main_thrust_n, sc.isp_s, sc.engine_name, prev_segment=segments[-1], phase="finite_burn_l2_tcm",
    )
    rec_sw.name = "L2 Transfer Correction Burn (4×20 N)"
    if tr_post_sw is not None:
        segments[-1] = tr_post_sw
    segments.append(seg_sw)
    maneuvers.append(rec_sw)
    seg_l2_tr.phase = "moon_to_L2_transfer"
    segments.append(seg_l2_tr)

    # Build a single continuous 2-revolution (~29.6 d) Southern L2 Halo reference trajectory
    # across 4 consecutive half-periods and sample 8 non-singular quarter-period (~3.7 d) nodes.
    def _propagate_halo_half(
        jd_start: float,
        r_start: np.ndarray,
        v_start: np.ndarray,
        m_ref: float,
        cross_dir: float,
        rtol: float = 1e-10,
        method: str = "DOP853",
        save_dense: bool = True,
    ) -> PropagationSegment:
        wait_h_s = 4.5 * SECONDS_PER_DAY
        seg_w = prop.propagate(
            jd_start, r_start, v_start, wait_h_s,
            mass_kg=m_ref, phase="halo_ref", rtol=rtol, atol=rtol,
            dense_step_s=1800.0, method=method, save_dense=save_dense,
        )
        jd_w = seg_w.final_jd

        def xz_half(t_s: float, y: np.ndarray) -> float:
            rm_c, vm_c = ephem.moon_geocentric_state(jd_w + t_s / SECONDS_PER_DAY)
            return float(eme2000_to_synodic(y[:3], rm_c, vm_c, center="earth")[1])

        xz_half.terminal = True
        xz_half.direction = cross_dir
        seg_r = prop.propagate(
            jd_w, seg_w.final_r, seg_w.final_v, 10.5 * SECONDS_PER_DAY - wait_h_s,
            mass_kg=seg_w.final_mass, phase="halo_ref", rtol=rtol, atol=rtol,
            dense_step_s=1800.0, events=[xz_half], method=method, save_dense=save_dense,
        )
        if not save_dense:
            return seg_r
        return PropagationSegment(
            phase="halo_ref",
            jd_tdb=np.concatenate([seg_w.jd_tdb, seg_r.jd_tdb[1:]]),
            r_km=np.vstack([seg_w.r_km, seg_r.r_km[1:]]),
            v_kms=np.vstack([seg_w.v_kms, seg_r.v_kms[1:]]),
            mass_kg=np.concatenate([seg_w.mass_kg, seg_r.mass_kg[1:]]),
            t_events=seg_r.t_events,
            y_events=seg_r.y_events,
        )

    halo_waypoints: list[tuple[float, np.ndarray, np.ndarray]] = []
    jd_cur = jd_halo_entry
    r_cur = r_hoi.copy()
    v_cur = v_hoi.copy()
    jd_hoi_node = jd_halo_entry + 14.8

    # Build a continuous 15-revolution (~222 d) Southern L2 Halo reference trajectory (2018-05-30 -> 2019-01-06)
    # covering Chang'e-4 far-side landing relay support (2019-01-03), across 30 half-periods.
    for h in range(30):
        cross_dir = -1.0 if h % 2 == 0 else 1.0
        m_ref = max(300.0, 360.0 - 0.5 * h)
        if h == 0:
            v_corr = v_cur
        else:
            rm_c, vm_c = ephem.moon_geocentric_state(jd_cur)
            d_c = float(np.linalg.norm(rm_c))
            xc = rm_c / d_c
            hm_c = np.cross(rm_c, vm_c)
            zc = hm_c / float(np.linalg.norm(hm_c))
            yc = np.cross(zc, xc)
            rot_c_t = np.column_stack((xc, yc, zc))
            x_lo, x_hi = (1.06, 1.18) if h % 2 == 1 else (1.15, 1.30)

            def _half_res(dv_xyz: np.ndarray) -> np.ndarray:
                v_try = v_cur + rot_c_t @ dv_xyz
                seg_try = _propagate_halo_half(
                    jd_cur, r_cur, v_try, m_ref, cross_dir,
                    rtol=1e-8, method="RK45", save_dense=False,
                )
                rm_f, vm_f = ephem.moon_geocentric_state(seg_try.final_jd)
                d_f = float(np.linalg.norm(rm_f))
                d_dot_f = float(np.dot(rm_f, vm_f)) / d_f
                xf = rm_f / d_f
                hm_f = np.cross(rm_f, vm_f)
                zf = hm_f / float(np.linalg.norm(hm_f))
                yf = np.cross(zf, xf)
                rot_f = np.vstack((xf, yf, zf))
                omega_f = float(np.linalg.norm(hm_f)) / (d_f * d_f)
                v_rel_f = seg_try.final_v - np.cross(omega_f * zf, seg_try.final_r)
                v_syn_f = rot_f @ v_rel_f
                r_syn_f = rot_f @ seg_try.final_r
                v_puls_x = float(v_syn_f[0]) - (d_dot_f / d_f) * float(r_syn_f[0])
                v_puls_z = float(v_syn_f[2]) - (d_dot_f / d_f) * float(r_syn_f[2])
                x_rat = float(r_syn_f[0] / d_f)
                return np.array([
                    v_puls_x * 100.0,
                    v_puls_z * 100.0,
                    abs(float(r_syn_f[1])) / 100.0,
                    max(0.0, x_lo - x_rat) * 500.0,
                    max(0.0, x_rat - x_hi) * 500.0,
                    float(dv_xyz[0]),
                    float(dv_xyz[1]),
                    float(dv_xyz[2]),
                ])

            x0_h = np.zeros(3)
            best_n = 1e18
            for dvx_try in (-0.08, -0.04, 0.0, 0.04, 0.08):
                cand = np.array([dvx_try, 0.0, 0.0])
                cn = float(np.linalg.norm(_half_res(cand)))
                if cn < best_n:
                    best_n = cn
                    x0_h = cand

            sol_h = least_squares(
                _half_res, x0_h, bounds=(-0.15, 0.15),
                diff_step=1e-5, ftol=1e-6, xtol=1e-6, max_nfev=20,
            )
            v_corr = v_cur + rot_c_t @ sol_h.x

        seg_ref = _propagate_halo_half(
            jd_cur, r_cur, v_corr, m_ref, cross_dir,
            rtol=1e-10, method="DOP853", save_dense=True,
        )
        mid = len(seg_ref.jd_tdb) // 2
        halo_waypoints.append((float(seg_ref.jd_tdb[mid]), seg_ref.r_km[mid].copy(), v_corr.copy()))
        halo_waypoints.append((seg_ref.final_jd, seg_ref.final_r.copy(), seg_ref.v_kms[mid].copy()))
        if h == 1:
            jd_hoi_node = seg_ref.final_jd
        jd_cur = seg_ref.final_jd
        r_cur = seg_ref.final_r.copy()
        v_cur = seg_ref.final_v.copy()

    # Fly all 8 quarter-period L2 Halo legs with real 80 N finite burns in the natural Halo velocity basin
    halo_recs: list[ManeuverRecord] = []
    seg_prev = seg_l2_tr
    seg_hoi_b: PropagationSegment | None = None
    for k, (jd_tgt, r_tgt, v_start_ref) in enumerate(halo_waypoints):
        if k == 0:
            burn_label = "HOI-1 (L2 Halo Entry, 4×20 N)"
            burn_phase = "finite_burn_hoi"
        elif k == 4:
            burn_label = "HOI-Final Trim (Jun 14, 4×20 N)"
            burn_phase = "finite_burn_hoi_final"
        else:
            burn_label = f"Halo Station-Keeping {k} (4×20 N)"
            burn_phase = f"finite_burn_sk{k}"

        seg_b, rec_b, tr_p, seg_leg, _ = shoot_targeted_finite_burn_transfer(
            prop, seg_prev.final_jd, seg_prev.final_r, seg_prev.final_v, seg_prev.final_mass,
            v_start_ref - seg_prev.final_v, jd_tgt, r_tgt,
            sc.main_thrust_n, sc.isp_s, sc.engine_name, prev_segment=segments[-1], phase=burn_phase,
        )
        rec_b.name = burn_label
        if tr_p is not None:
            segments[-1] = tr_p
        segments.append(seg_b)
        maneuvers.append(rec_b)
        halo_recs.append(rec_b)
        seg_leg.phase = "L2_Halo_orbit"
        segments.append(seg_leg)
        if k == 0:
            seg_hoi_b = seg_b
        seg_prev = seg_leg

    seg_last = seg_prev
    assert seg_hoi_b is not None

    x_ratios, z_vals = [], []
    for sh in segments:
        if sh.phase != "L2_Halo_orbit":
            continue
        for i in range(len(sh.jd_tdb)):
            rm_i, vm_i = ephem.moon_geocentric_state(float(sh.jd_tdb[i]))
            rs = eme2000_to_synodic(sh.r_km[i], rm_i, vm_i, center="earth")
            x_ratios.append(float(rs[0] / np.linalg.norm(rm_i)))
            z_vals.append(float(rs[2]))

    min_x_rat, max_x_rat = min(x_ratios), max(x_ratios)
    az_max = max(abs(z) for z in z_vals)
    halo_verified_days = round(float(seg_last.final_jd - seg_hoi_b.final_jd), 1)
    converged = abs(hp_swingby - 100.0) < 25.0 and pos_err_hoi < 25.0 and 1.02 <= min_x_rat and max_x_rat <= 1.35 and seg_last.final_mass >= sc.dry_mass_kg

    total_dv_ms = sum(m.dv_mag_ms for m in maneuvers)
    sc_dv_ms = sum(m.dv_mag_ms for m in maneuvers if m.thrust_n > 0)
    summary = {
        "mission_id": "05_Queqiao",
        "name_cn": "鹊桥号中继星 (Queqiao)",
        "engine_name": sc.engine_name,
        "main_thrust_n": sc.main_thrust_n,
        "isp_s": sc.isp_s,
        "launch_utc": launch_utc,
        "real_swingby_utc": real_swingby_utc,
        "lunar_swingby_utc": jd_tdb_to_utc_iso(jd_p),
        "halo_entry_utc": jd_tdb_to_utc_iso(jd_halo_entry),
        "real_hoi_utc": real_hoi_utc,
        "hoi_utc": jd_tdb_to_utc_iso(jd_hoi_node),
        "swingby_perilune_alt_km": round(hp_swingby, 2),
        "hoi_pos_residual_km": round(pos_err_hoi, 3),
        "halo_x_ratio_range": [round(min_x_rat, 4), round(max_x_rat, 4)],
        "halo_az_max_km": round(az_max, 1),
        "halo_verified_days": halo_verified_days,
        "total_dv_ms": round(total_dv_ms, 2),
        "spacecraft_dv_ms": round(sc_dv_ms, 2),
        "swingby_burn_s": round(rec_sw_brake.burn_duration_s + rec_sw.burn_duration_s, 1),
        "hoi_burn_s": round(sum(r.burn_duration_s for r in halo_recs), 1),
        "initial_mass_kg": sc.mass_kg,
        "dry_mass_kg": sc.dry_mass_kg,
        "propellant_used_kg": round(sc.mass_kg - seg_last.final_mass, 2),
        "final_mass_kg": round(seg_last.final_mass, 2),
        "converged": converged,
    }
    cutoff_note = "自然截断至 2019-01 上旬（完整覆盖嫦娥四号 2019-01-03 月背软着陆中继任务期），后续继续在地月 L2 Halo 轨道长期维持运行。"
    summary["total_mission_days"] = round(float(seg_last.final_jd - jd_tli), 3)
    summary["data_cutoff_note"] = cutoff_note
    return MissionResult(
        "05_Queqiao", "05_鹊桥号与龙江一二号", "鹊桥号", "Queqiao", "2018-045A",
        launch_utc, sc, segments, maneuvers, summary, converged, data_cutoff_note=cutoff_note,
    )


def run_ce4(ephem, eg, mg) -> MissionResult:
    """06_CE4: Real timeline 2018-12-07T18:23:34Z -> LOI Dec 12 -> 18d wait -> DOI Dec 30 -> Landing Jan 3."""
    return _run_direct_lunar_mission(
        ephem, eg, mg, "06_CE4", "06_嫦娥四号", "嫦娥四号", "Chang'e-4", "2018-103A",
        "2018-12-07T18:23:34Z", "2018-12-12T08:45:00Z",
        SpacecraftConfig(
            mass_kg=3780.0, dry_mass_kg=1200.0, area_m2=18.0,
            isp_s=308.0, main_thrust_n=7500.0, tcm_thrust_n=150.0, tcm_isp_s=290.0,
            engine_name="YF-36 7500 N Variable-Thrust Engine",
        ),
        hp_earth_km=200.0, inc_earth_deg=28.5,
        target_hp_moon_km=100.0, target_inc_moon_deg=90.0,
        loi_periods_h=[], loi_revs=[],
        final_hp_km=100.0, final_ha_km=100.0, descent_hp_km=15.0,
        descent_wait_days=17.67, descent_prep_days=4.05,
        landing_site="Von Kármán Crater (South Pole-Aitken Basin)",
    )


def run_ce5(ephem, eg, mg) -> MissionResult:
    """07_CE5: Real timeline 2020-11-23T20:30:00Z -> LOI-1 Nov 28 12:58Z -> LOI-2 Nov 29 12:23Z."""
    return _run_direct_lunar_mission(
        ephem, eg, mg, "07_CE5", "07_嫦娥五号", "嫦娥五号", "Chang'e-5", "2020-087A",
        "2020-11-23T20:30:00Z", "2020-11-28T12:58:00Z",
        SpacecraftConfig(
            mass_kg=8200.0, dry_mass_kg=2400.0, area_m2=24.0,
            isp_s=310.0, main_thrust_n=3000.0, tcm_thrust_n=150.0, tcm_isp_s=295.0,
            engine_name="3000 N Orbiter Main Engine",
        ),
        hp_earth_km=200.0, inc_earth_deg=28.5,
        target_hp_moon_km=200.0, target_inc_moon_deg=43.7,
        loi_periods_h=[7.8], loi_revs=[3],
        final_hp_km=200.0, final_ha_km=200.0, work_days=0.4,
    )


def run_dro_ab(ephem, eg, mg) -> MissionResult:
    """08_DRO_AB: Real 123-day timeline Mar 13 12:51Z -> Mar 18 04:42Z -> Mar 23 -> Apr 2 -> Jul 15 DRO."""
    sc = SpacecraftConfig(
        mass_kg=550.0, dry_mass_kg=220.0, area_m2=6.0,
        isp_s=295.0, main_thrust_n=80.0, tcm_thrust_n=40.0, tcm_isp_s=295.0,
        engine_name="80 N Orbit Rescue Thruster Cluster",
    )
    cfg = ForceModelConfig(earth_degree=8, moon_degree=8, adaptive_harmonics=True)
    prop = HPOPPropagator(HPOPForceModel(ephem, eg, mg, sc, cfg))

    launch_utc = "2024-03-13T12:51:00Z"
    real_rb1_utc = "2024-03-18T04:42:00Z"
    real_dro_utc = "2024-07-15T00:00:00Z"
    jd_launch = utc_to_jd_tdb(launch_utc)
    jd_rb1_real = utc_to_jd_tdb(real_rb1_utc)
    jd_insert = utc_to_jd_tdb(real_dro_utc)

    # 2 revs of ~55.26h stranded orbit (525 x 134,000 km) = 4.605 days -> Mar 18 03:22Z (~1.3h from 04:42Z)
    rp_e = R_EARTH + 525.0
    ra_stranded = R_EARTH + 134000.0
    a_stranded = 0.5 * (rp_e + ra_stranded)
    e_stranded = 1.0 - rp_e / a_stranded
    t_stranded = 2.0 * math.pi * math.sqrt(a_stranded**3 / GM_EARTH)

    # 1 rev of ~4.85d rescue-1 (~240,000 km apogee) -> Mar 23
    t_rescue1 = 4.85 * SECONDS_PER_DAY
    a_rescue1 = (GM_EARTH * (t_rescue1 / (2.0 * math.pi)) ** 2) ** (1.0 / 3.0)

    # 1 rev of 6.0d rescue-2 (~272,000 km apogee, >90k km inside Moon's orbit) -> Mar 29
    t_rescue2 = 6.0 * SECONDS_PER_DAY
    a_rescue2 = (GM_EARTH * (t_rescue2 / (2.0 * math.pi)) ** 2) ** (1.0 / 3.0)

    # 1. Solve bounded >= 28-day Lunar DRO state at real Jul 15 2024 epoch
    r_dro, v_dro = solve_lunar_dro_state(prop, jd_insert, dro_radius_km=70000.0, mass_kg=450.0)

    u_dro = r_dro / float(np.linalg.norm(r_dro))
    dec_d = math.asin(max(-1.0, min(1.0, float(u_dro[2]))))
    ra_d = math.atan2(float(u_dro[1]), float(u_dro[0]))
    inc_e = max(28.5, math.degrees(abs(dec_d)) + 1.5)
    inc_rad = math.radians(inc_e)
    u_arr = math.asin(max(-0.995, min(0.995, math.sin(dec_d) / math.sin(inc_rad))))
    raan_e = math.degrees(ra_d - math.atan2(math.cos(inc_rad) * math.sin(u_arr), math.cos(u_arr))) % 360.0
    argp_e = (math.degrees(u_arr) - 190.0) % 360.0

    r0_str, v0_str = coe_to_rv(a_stranded, e_stranded, inc_e, raan_e, argp_e, 0.0, GM_EARTH)

    segments: list[PropagationSegment] = []
    maneuvers: list[ManeuverRecord] = []
    m_cur = sc.mass_kg

    # Segment 1: Anomalous stranded orbit (2 revs, exact Earth-perigee termination)
    seg_str = _propagate_n_earth_revs_to_perigee(prop, jd_launch, r0_str, v0_str, m_cur, t_stranded, 2, phase="anomalous_stranded_orbit")
    segments.append(seg_str)

    # Rescue Burn 1 (~Mar 18 04:42Z, raising apogee to ~240,000 km)
    seg_rb1, rec1, tr1 = prop.execute_centered_perigee_raise(
        "Rescue Burn 1 (240k km Apogee Raise, 80 N)", seg_str.final_jd, seg_str.final_r, seg_str.final_v, m_cur,
        a_rescue1, sc.main_thrust_n, sc.isp_s, sc.engine_name, prev_segment=segments[-1], phase="finite_burn_rescue_1",
    )
    if tr1 is not None:
        segments[-1] = tr1
    segments.append(seg_rb1)
    maneuvers.append(rec1)

    # Propagate to apogee (~0.5 rev) and raise Earth perigee from 525 km -> 2,000 km to prevent lunar-tide collapse
    def apo_earth_ev(t_s: float, y: np.ndarray) -> float:
        return float(np.dot(y[:3], y[3:6]))

    apo_earth_ev.terminal = False
    apo_earth_ev.direction = -1.0

    seg_apo_raw = prop.propagate(
        seg_rb1.final_jd, seg_rb1.final_r, seg_rb1.final_v, 0.75 * t_rescue1,
        mass_kg=seg_rb1.final_mass, phase="rescue_phasing_orbit_1", rtol=1e-9, atol=1e-9,
        dense_step_s=3600.0, events=[apo_earth_ev],
    )
    seg_apo = seg_apo_raw
    if seg_apo_raw.t_events and len(seg_apo_raw.t_events[0]) > 0:
        for t_ev, y_ev in zip(seg_apo_raw.t_events[0], seg_apo_raw.y_events[0]):
            if t_ev > 0.25 * t_rescue1:
                seg_apo = trim_segment_before_epoch(
                    seg_apo_raw, seg_rb1.final_jd + float(t_ev) / SECONDS_PER_DAY,
                    np.asarray(y_ev[:3]), np.asarray(y_ev[3:6]), seg_rb1.final_mass,
                )
                break
    segments.append(seg_apo)

    r_apo_m = float(np.linalg.norm(seg_apo.final_r))
    v_apo_m = float(np.linalg.norm(seg_apo.final_v))
    a_prm = 0.5 * (r_apo_m + R_EARTH + 10000.0)
    v_tgt_apo = math.sqrt(max(0.01, GM_EARTH * (2.0 / r_apo_m - 1.0 / a_prm)))
    dv_prm_vnb = np.array([max(0.005, v_tgt_apo - v_apo_m), 0.0, 0.0])
    seg_prm, rec_prm, tr_apo = prop.execute_targeted_finite_burn(
        "Apogee Perigee-Raise Burn (10000 km, 80 N)", seg_apo.final_jd, seg_apo.final_r, seg_apo.final_v, seg_apo.final_mass,
        dv_prm_vnb, "VNB", sc.main_thrust_n, sc.isp_s, sc.engine_name,
        prev_segment=segments[-1], phase="finite_burn_prm",
    )
    if tr_apo is not None:
        segments[-1] = tr_apo
    segments.append(seg_prm)
    maneuvers.append(rec_prm)

    def peri_earth_ev(t_s: float, y: np.ndarray) -> float:
        return float(np.dot(y[:3], y[3:6]))

    peri_earth_ev.terminal = False
    peri_earth_ev.direction = 1.0

    seg_r1_raw = prop.propagate(
        seg_prm.final_jd, seg_prm.final_r, seg_prm.final_v, 0.75 * t_rescue1,
        mass_kg=seg_prm.final_mass, phase="rescue_phasing_orbit_1", rtol=1e-9, atol=1e-9,
        dense_step_s=3600.0, events=[peri_earth_ev],
    )
    seg_r1 = seg_r1_raw
    if seg_r1_raw.t_events and len(seg_r1_raw.t_events[0]) > 0:
        for t_ev, y_ev in zip(seg_r1_raw.t_events[0], seg_r1_raw.y_events[0]):
            if t_ev > 0.25 * t_rescue1:
                seg_r1 = trim_segment_before_epoch(
                    seg_r1_raw, seg_prm.final_jd + float(t_ev) / SECONDS_PER_DAY,
                    np.asarray(y_ev[:3]), np.asarray(y_ev[3:6]), seg_prm.final_mass,
                )
                break
    segments.append(seg_r1)

    # Rescue Burn 2 (~Mar 23, raising apogee to ~272,000 km)
    seg_rb2, rec2, tr2 = prop.execute_centered_perigee_raise(
        "Rescue Burn 2 (272k km Apogee Raise, 80 N)", seg_r1.final_jd, seg_r1.final_r, seg_r1.final_v, seg_r1.final_mass,
        a_rescue2, sc.main_thrust_n, sc.isp_s, sc.engine_name, prev_segment=segments[-1], phase="finite_burn_rescue_2",
    )
    if tr2 is not None:
        segments[-1] = tr2
    segments.append(seg_rb2)
    maneuvers.append(rec2)

    seg_r2 = _propagate_n_earth_revs_to_perigee(
        prop, seg_rb2.final_jd, seg_rb2.final_r, seg_rb2.final_v, seg_rb2.final_mass, t_rescue2, 1, phase="rescue_phasing_orbit_2"
    )
    segments.append(seg_r2)

    # Mar 29 -> Jul 15 sub-lunar multi-month rescue phasing (17 ~5.95d revs, ra ~270k km, ending ~5.6d before Jul 15)
    rem_days = jd_insert - seg_r2.final_jd
    n_long_revs = 17
    t_long_rev = ((rem_days - 6.8) / n_long_revs) * SECONDS_PER_DAY
    a_cislunar = (GM_EARTH * (t_long_rev / (2.0 * math.pi)) ** 2) ** (1.0 / 3.0)
    seg_rb3, rec3, tr3 = prop.execute_centered_perigee_raise(
        "Rescue Burn 3 (Sub-Lunar Phasing Trim, 80 N)", seg_r2.final_jd, seg_r2.final_r, seg_r2.final_v, seg_r2.final_mass,
        a_cislunar, sc.main_thrust_n, sc.isp_s, sc.engine_name, prev_segment=segments[-1], phase="finite_burn_rescue_3",
    )
    if tr3 is not None:
        segments[-1] = tr3
    segments.append(seg_rb3)
    maneuvers.append(rec3)

    seg_long = _propagate_n_earth_revs_to_perigee(
        prop, seg_rb3.final_jd, seg_rb3.final_r, seg_rb3.final_v, seg_rb3.final_mass,
        t_long_rev, n_long_revs, phase="cislunar_rescue_phasing", dense_step_s=10800.0, rtol=1e-8,
    )
    segments.append(seg_long)

    # Final Rescue Transfer: raise apogee at perigee via PROGRADE_VNB, coast 1.2 d out of deep gravity well, then shoot DRO
    a_pre_dro = 0.5 * (float(np.linalg.norm(seg_long.final_r)) + 345000.0)
    seg_rb4a, rec4a, tr4a = prop.execute_centered_perigee_raise(
        "Rescue Burn 4A (Cislunar Apogee Raise, 80 N)", seg_long.final_jd, seg_long.final_r,
        seg_long.final_v, seg_long.final_mass, a_pre_dro, sc.main_thrust_n, sc.isp_s, sc.engine_name,
        prev_segment=segments[-1], phase="finite_burn_rescue_4",
    )
    if tr4a is not None:
        segments[-1] = tr4a
    segments.append(seg_rb4a)
    maneuvers.append(rec4a)

    seg_out_c = prop.propagate(
        seg_rb4a.final_jd, seg_rb4a.final_r, seg_rb4a.final_v, 1.2 * SECONDS_PER_DAY,
        mass_kg=seg_rb4a.final_mass, phase="dro_transfer_leg", rtol=1e-10, atol=1e-10, dense_step_s=3600.0,
    )
    segments.append(seg_out_c)

    jd_cur, r_cur, v_cur, m_cur = seg_out_c.final_jd, seg_out_c.final_r, seg_out_c.final_v, seg_out_c.final_mass
    v_burn4_imp, _, _ = shoot_two_point_transfer(prop, jd_cur, r_cur, v_cur, jd_insert, r_dro, m_cur)
    seg_rb4, rec4, tr4, seg_tr, pos_err_dro = shoot_targeted_finite_burn_transfer(
        prop, jd_cur, r_cur, v_cur, m_cur, v_burn4_imp - v_cur, jd_insert, r_dro,
        sc.main_thrust_n, sc.isp_s, sc.engine_name, prev_segment=segments[-1], phase="finite_burn_rescue_4",
    )
    rec4.name = "Rescue Burn 4B (DRO Approach Correction, 80 N)"
    if tr4 is not None:
        segments[-1] = tr4
    segments.append(seg_rb4)
    maneuvers.append(rec4)
    seg_tr.phase = "dro_transfer_leg"
    segments.append(seg_tr)

    if pos_err_dro > 25.0:
        dt_mid = 0.45 * (jd_insert - seg_rb4.final_jd) * SECONDS_PER_DAY
        seg_mid = prop.propagate(
            seg_rb4.final_jd, seg_rb4.final_r, seg_rb4.final_v, dt_mid,
            mass_kg=seg_rb4.final_mass, phase="dro_transfer_leg", rtol=1e-10, atol=1e-10, dense_step_s=3600.0,
        )
        segments[-1] = seg_mid
        v_tcm_imp, _, _ = shoot_two_point_transfer(
            prop, seg_mid.final_jd, seg_mid.final_r, seg_mid.final_v, jd_insert, r_dro, seg_mid.final_mass
        )
        seg_tcm_d, rec_tcm_d, tr_mid, seg_tr2, pos_err_dro2 = shoot_targeted_finite_burn_transfer(
            prop, seg_mid.final_jd, seg_mid.final_r, seg_mid.final_v, seg_mid.final_mass,
            v_tcm_imp - seg_mid.final_v, jd_insert, r_dro,
            sc.main_thrust_n, sc.isp_s, sc.engine_name, prev_segment=segments[-1], phase="finite_burn_dro_tcm",
        )
        rec_tcm_d.name = "DRO Approach TCM (80 N)"
        if tr_mid is not None:
            segments[-1] = tr_mid
        segments.append(seg_tcm_d)
        maneuvers.append(rec_tcm_d)
        seg_tr2.phase = "dro_transfer_leg"
        segments.append(seg_tr2)
        seg_tr = seg_tr2
        pos_err_dro = pos_err_dro2

    # DRO Insertion on Jul 15 2024 (123.5 days post-launch) -> velocity-matched finite burn + 28 d DRO
    dv_dro_guess = v_dro - seg_tr.final_v
    ve_dro = sc.isp_s * 9.80665e-3
    mdot_dro = sc.main_thrust_n / (sc.isp_s * 9.80665)

    def dro_vel_res(dv_vec: np.ndarray) -> np.ndarray:
        dv_m = float(np.linalg.norm(dv_vec))
        u_d = dv_vec / dv_m if dv_m > 1e-12 else np.array([1.0, 0.0, 0.0])
        t_b = max(0.2, seg_tr.final_mass * (1.0 - math.exp(-dv_m / ve_dro)) / mdot_dro)
        sb = prop.propagate(
            seg_tr.final_jd, seg_tr.final_r, seg_tr.final_v, -0.5 * t_b,
            mass_kg=seg_tr.final_mass, phase="back_dro", rtol=1e-8, atol=1e-8, method="RK45", save_dense=False,
        )
        sf = prop.propagate_finite_burn(
            sb.final_jd, sb.final_r, sb.final_v, seg_tr.final_mass, sc.main_thrust_n, sc.isp_s, t_b,
            attitude_law="INERTIAL_VEC", dir_vec=u_d, phase="dro_chk", rtol=1e-8, atol=1e-8,
            dense_step_s=max(30.0, t_b / 10.0), method="RK45",
        )
        st = prop.propagate(
            jd_insert, r_dro, v_dro, (sf.final_jd - jd_insert) * SECONDS_PER_DAY,
            mass_kg=seg_tr.final_mass, phase="dro_tgt", rtol=1e-8, atol=1e-8, method="RK45", save_dense=False,
        )
        return (sf.final_v - st.final_v) * 100.0

    sol_dro_v = least_squares(dro_vel_res, dv_dro_guess, diff_step=1e-5, ftol=1e-5, xtol=1e-5, max_nfev=6)
    seg_dro_b, rec5, tr_tr = prop.execute_targeted_finite_burn(
        "DRO Insertion Burn (Jul 15, 80 N)", seg_tr.final_jd, seg_tr.final_r, seg_tr.final_v, seg_tr.final_mass,
        sol_dro_v.x, "EME2000", sc.main_thrust_n, sc.isp_s, sc.engine_name,
        prev_segment=segments[-1], phase="finite_burn_dro_insert",
    )
    if tr_tr is not None:
        segments[-1] = tr_tr
    segments.append(seg_dro_b)
    maneuvers.append(rec5)

    # Combined DRO-A/B orbit from Jul 15 -> Aug 28, 2024 (44 days until dual-satellite separation)
    jd_sep_ab = utc_to_jd_tdb("2024-08-28T00:00:00Z")
    dt_comb_s = max(28.0 * SECONDS_PER_DAY, (jd_sep_ab - seg_dro_b.final_jd) * SECONDS_PER_DAY)
    seg_dro_comb = prop.propagate(
        seg_dro_b.final_jd, seg_dro_b.final_r, seg_dro_b.final_v, dt_comb_s,
        mass_kg=seg_dro_b.final_mass, phase="lunar_DRO_orbit", rtol=1e-10, atol=1e-10, dense_step_s=10800.0,
    )
    segments.append(seg_dro_comb)

    # Primary (DRO-A): Long-term DRO station-keeping from 2024-08-28 -> 2025-05-01 (~246 days)
    jd_sk_dep = utc_to_jd_tdb("2024-12-01T00:00:00Z")
    jd_sk_arr = utc_to_jd_tdb("2024-12-15T00:00:00Z")
    jd_end_ops = utc_to_jd_tdb("2025-05-01T00:00:00Z")
    seg_dro_a1 = prop.propagate(
        seg_dro_comb.final_jd, seg_dro_comb.final_r, seg_dro_comb.final_v,
        (jd_sk_dep - seg_dro_comb.final_jd) * SECONDS_PER_DAY,
        mass_kg=seg_dro_comb.final_mass, phase="dro_a_long_term_ops",
        rtol=1e-9, atol=1e-9, dense_step_s=21600.0,
    )
    segments.append(seg_dro_a1)
    # Periodic DRO station-keeping trim (Dec 1 -> Dec 15) to counter secular solar perturbation
    r_dro_sk, v_dro_sk = solve_lunar_dro_state(prop, jd_sk_arr, dro_radius_km=68000.0, mass_kg=seg_dro_a1.final_mass)
    v_sk1_imp, _, _ = shoot_two_point_transfer(
        prop, seg_dro_a1.final_jd, seg_dro_a1.final_r, seg_dro_a1.final_v, jd_sk_arr, r_dro_sk, seg_dro_a1.final_mass
    )
    seg_sk1, rec_sk1, tr_sk1 = prop.execute_targeted_finite_burn(
        "DRO-A Station-Keeping 1 (Dec 2024, 80 N)", seg_dro_a1.final_jd, seg_dro_a1.final_r, seg_dro_a1.final_v, seg_dro_a1.final_mass,
        v_sk1_imp - seg_dro_a1.final_v, "EME2000", sc.main_thrust_n, sc.isp_s, sc.engine_name,
        prev_segment=segments[-1], phase="finite_burn_dro_tcm",
    )
    if tr_sk1 is not None:
        segments[-1] = tr_sk1
    segments.append(seg_sk1)
    maneuvers.append(rec_sk1)
    seg_dro_sk_leg = prop.propagate(
        seg_sk1.final_jd, seg_sk1.final_r, seg_sk1.final_v,
        (jd_sk_arr - seg_sk1.final_jd) * SECONDS_PER_DAY,
        mass_kg=seg_sk1.final_mass, phase="dro_a_long_term_ops", rtol=1e-9, atol=1e-9, dense_step_s=21600.0,
    )
    segments.append(seg_dro_sk_leg)
    seg_sk2, rec_sk2, tr_sk2 = prop.execute_targeted_finite_burn(
        "DRO-A Station-Keeping 2 (Dec 2024, 80 N)", seg_dro_sk_leg.final_jd, seg_dro_sk_leg.final_r, seg_dro_sk_leg.final_v, seg_dro_sk_leg.final_mass,
        v_dro_sk - seg_dro_sk_leg.final_v, "EME2000", sc.main_thrust_n, sc.isp_s, sc.engine_name,
        prev_segment=segments[-1], phase="finite_burn_dro_tcm",
    )
    if tr_sk2 is not None:
        segments[-1] = tr_sk2
    segments.append(seg_sk2)
    maneuvers.append(rec_sk2)
    seg_dro_a = prop.propagate(
        seg_sk2.final_jd, seg_sk2.final_r, seg_sk2.final_v,
        (jd_end_ops - seg_sk2.final_jd) * SECONDS_PER_DAY,
        mass_kg=seg_sk2.final_mass, phase="dro_a_long_term_ops",
        rtol=1e-9, atol=1e-9, dense_step_s=21600.0,
    )
    segments.append(seg_dro_a)

    # Branch 2 (DRO-B): Companion DRO flight -> Mar 2025 departure into Earth-Moon 3:2 Resonant Patrol Orbit
    jd_drob_dep = utc_to_jd_tdb("2025-03-01T00:00:00Z")
    sc_b = SpacecraftConfig(
        mass_kg=220.0, dry_mass_kg=120.0, area_m2=3.0,
        isp_s=295.0, main_thrust_n=40.0, tcm_thrust_n=20.0, tcm_isp_s=295.0,
        engine_name="DRO-B 40 N Thruster Cluster",
    )
    prop_b = HPOPPropagator(HPOPForceModel(ephem, eg, mg, sc_b, cfg))
    b_segments: list[PropagationSegment] = []
    b_maneuvers: list[ManeuverRecord] = []

    seg_b_dro1 = prop_b.propagate(
        seg_dro_comb.final_jd, seg_dro_comb.final_r, seg_dro_comb.final_v,
        (jd_sk_dep - seg_dro_comb.final_jd) * SECONDS_PER_DAY,
        mass_kg=sc_b.mass_kg, phase="dro_b_companion_dro", rtol=1e-9, atol=1e-9, dense_step_s=21600.0,
    )
    b_segments.append(seg_b_dro1)
    seg_b_sk1, rec_b_sk1, tr_bsk1 = prop_b.execute_targeted_finite_burn(
        "DRO-B Station-Keeping 1 (Dec 2024)", seg_b_dro1.final_jd, seg_b_dro1.final_r, seg_b_dro1.final_v, seg_b_dro1.final_mass,
        v_sk1_imp - seg_b_dro1.final_v, "EME2000", sc_b.main_thrust_n, sc_b.isp_s, sc_b.engine_name,
        prev_segment=b_segments[-1], phase="finite_burn_dro_tcm",
    )
    if tr_bsk1 is not None:
        b_segments[-1] = tr_bsk1
    b_segments.append(seg_b_sk1)
    b_maneuvers.append(rec_b_sk1)
    seg_b_sk_leg = prop_b.propagate(
        seg_b_sk1.final_jd, seg_b_sk1.final_r, seg_b_sk1.final_v,
        (jd_sk_arr - seg_b_sk1.final_jd) * SECONDS_PER_DAY,
        mass_kg=seg_b_sk1.final_mass, phase="dro_b_companion_dro", rtol=1e-9, atol=1e-9, dense_step_s=21600.0,
    )
    b_segments.append(seg_b_sk_leg)
    seg_b_sk2, rec_b_sk2, tr_bsk2 = prop_b.execute_targeted_finite_burn(
        "DRO-B Station-Keeping 2 (Dec 2024)", seg_b_sk_leg.final_jd, seg_b_sk_leg.final_r, seg_b_sk_leg.final_v, seg_b_sk_leg.final_mass,
        v_dro_sk - seg_b_sk_leg.final_v, "EME2000", sc_b.main_thrust_n, sc_b.isp_s, sc_b.engine_name,
        prev_segment=b_segments[-1], phase="finite_burn_dro_tcm",
    )
    if tr_bsk2 is not None:
        b_segments[-1] = tr_bsk2
    b_segments.append(seg_b_sk2)
    b_maneuvers.append(rec_b_sk2)
    seg_b_dro = prop_b.propagate(
        seg_b_sk2.final_jd, seg_b_sk2.final_r, seg_b_sk2.final_v,
        (jd_drob_dep - seg_b_sk2.final_jd) * SECONDS_PER_DAY,
        mass_kg=seg_b_sk2.final_mass, phase="dro_b_companion_dro", rtol=1e-9, atol=1e-9, dense_step_s=21600.0,
    )
    b_segments.append(seg_b_dro)

    # Scan 1 DRO rev (Mar 1 -> Mar 15) for a clean, non-impacting 3:2 Earth-Moon resonant departure (a ~ 293,500 km, T ~ 18.21 d)
    seg_b_scan = prop_b.propagate(
        seg_b_dro.final_jd, seg_b_dro.final_r, seg_b_dro.final_v, 14.0 * SECONDS_PER_DAY,
        mass_kg=seg_b_dro.final_mass, phase="dro_b_companion_dro", rtol=1e-9, atol=1e-9, dense_step_s=21600.0,
    )
    t_res_s = (2.0 / 3.0) * 27.32166 * SECONDS_PER_DAY
    a_res_km = (GM_EARTH * (t_res_s / (2.0 * math.pi)) ** 2) ** (1.0 / 3.0)  # ~293,500 km
    best_bi, best_dv_b, best_score = 0, np.zeros(3), 1e18
    for bi in range(0, len(seg_b_scan.jd_tdb), 2):
        jd_bi = float(seg_b_scan.jd_tdb[bi])
        rb_i, vb_i = seg_b_scan.r_km[bi], seg_b_scan.v_kms[bi]
        rb_mag, vb_mag = float(np.linalg.norm(rb_i)), float(np.linalg.norm(vb_i))
        arg_v = GM_EARTH * (2.0 / rb_mag - 1.0 / a_res_km)
        if arg_v <= 0.04:
            continue
        dv_cand = (math.sqrt(arg_v) - vb_mag) * (vb_i / vb_mag)
        if float(np.linalg.norm(dv_cand)) > 0.65:
            continue
        st = prop_b.propagate(
            jd_bi, rb_i, vb_i + dv_cand, (jd_end_ops - jd_bi) * SECONDS_PER_DAY,
            mass_kg=seg_b_dro.final_mass, phase="drob_test", rtol=1e-6, atol=1e-6,
            dense_step_s=43200.0, method="RK45", events=make_impact_events(ephem, jd_bi),
        )
        if st.final_jd < jd_end_ops - 1.0:
            continue
        r_e_min = float(np.min(np.linalg.norm(st.r_km, axis=1)))
        m_min = min(float(np.linalg.norm(st.r_km[j] - ephem.moon_geocentric_pos(float(st.jd_tdb[j])))) for j in range(len(st.jd_tdb)))
        if r_e_min < R_EARTH + 20000.0 or m_min < R_MOON + 5000.0:
            continue
        coe_t = rv_to_coe(st.final_r, st.final_v, GM_EARTH)
        score = abs(coe_t["period_s"] / SECONDS_PER_DAY - 18.21) + float(np.linalg.norm(dv_cand)) * 2.0
        if score < best_score:
            best_score = score
            best_bi = bi
            best_dv_b = dv_cand

    if best_bi > 0:
        seg_b_trim = trim_segment_before_epoch(
            seg_b_scan, float(seg_b_scan.jd_tdb[best_bi]),
            seg_b_scan.r_km[best_bi], seg_b_scan.v_kms[best_bi], seg_b_dro.final_mass,
        )
        b_segments.append(seg_b_trim)
        seg_b_pre = seg_b_trim
    else:
        seg_b_pre = seg_b_dro

    seg_b_burn, rec_b_dep, tr_b = prop_b.execute_targeted_finite_burn(
        "DRO-B Departure -> 3:2 Resonant Patrol (Mar 2025)", seg_b_pre.final_jd, seg_b_pre.final_r, seg_b_pre.final_v, seg_b_pre.final_mass,
        best_dv_b, "EME2000", sc_b.main_thrust_n, sc_b.isp_s, sc_b.engine_name,
        prev_segment=b_segments[-1], phase="finite_burn_drob_dep",
    )
    if tr_b is not None:
        b_segments[-1] = tr_b
    b_segments.append(seg_b_burn)
    b_maneuvers.append(rec_b_dep)

    seg_b_res = prop_b.propagate(
        seg_b_burn.final_jd, seg_b_burn.final_r, seg_b_burn.final_v,
        (jd_end_ops - seg_b_burn.final_jd) * SECONDS_PER_DAY,
        mass_kg=seg_b_burn.final_mass, phase="dro_b_3_2_resonant_patrol",
        rtol=1e-9, atol=1e-9, dense_step_s=14400.0,
        events=make_impact_events(ephem, seg_b_burn.final_jd),
    )
    b_segments.append(seg_b_res)
    coe_b_res = rv_to_coe(seg_b_res.final_r, seg_b_res.final_v, GM_EARTH)

    dro_b_branch = SpacecraftBranch(
        branch_id="dro_b_resonant",
        name_cn="DRO-B 地月 3:2 共振巡游轨",
        name_en="DRO-B Earth-Moon 3:2 Resonant Patrol",
        role="companion_satellite",
        sc_config=sc_b,
        segments=b_segments,
        maneuvers=b_maneuvers,
        parent_branch_id="primary",
        split_utc=jd_tdb_to_utc_iso(seg_dro_comb.final_jd),
        split_jd=seg_dro_comb.final_jd,
        termination_reason="Natural cutoff at 2025-05-01 in 3:2 Earth-Moon resonant patrol",
        color="#38bdf8",
    )

    dro_dists = [float(np.linalg.norm(seg_dro_comb.r_km[i] - ephem.moon_geocentric_pos(float(seg_dro_comb.jd_tdb[i])))) for i in range(len(seg_dro_comb.jd_tdb))]
    dro_dists += [float(np.linalg.norm(seg_dro_a.r_km[i] - ephem.moon_geocentric_pos(float(seg_dro_a.jd_tdb[i])))) for i in range(len(seg_dro_a.jd_tdb))]
    d_min, d_max = min(dro_dists), max(dro_dists)
    dro_total_days = round(float(seg_dro_a.final_jd - seg_dro_b.final_jd), 1)
    converged = pos_err_dro < 50.0 and 35000.0 <= d_min and d_max <= 140000.0 and seg_dro_a.final_mass >= sc.dry_mass_kg and seg_b_res.final_mass >= sc_b.dry_mass_kg

    total_dv_ms = sum(m.dv_mag_ms for m in maneuvers)
    cutoff_note = "自然截断至 2025-05-01（覆盖 2024-08-28 双星分离、DRO-A 长期驻留及 DRO-B 2025 年 3 月转入地月 3:2 共振巡游轨道），双星后续持续在轨运行。"
    summary = {
        "mission_id": "08_DRO_AB",
        "name_cn": "DRO-A/B 卫星 (地月空间三星星座)",
        "engine_name": sc.engine_name,
        "main_thrust_n": sc.main_thrust_n,
        "isp_s": sc.isp_s,
        "launch_utc": launch_utc,
        "real_rb1_utc": real_rb1_utc,
        "rb1_epoch_offset_h": round((rec1.jd_tdb - jd_rb1_real) * 24.0, 2),
        "real_dro_insertion_utc": real_dro_utc,
        "dro_insertion_utc": jd_tdb_to_utc_iso(jd_insert),
        "separation_utc": jd_tdb_to_utc_iso(seg_dro_comb.final_jd),
        "initial_stranded_orbit_km": "525 x 134,000",
        "rescue_tof_days": round(jd_insert - jd_launch, 3),
        "total_mission_days": round(seg_dro_a.final_jd - jd_launch, 3),
        "dro_insertion_pos_residual_km": round(pos_err_dro, 3),
        "dro_moon_dist_range_km": [round(d_min, 1), round(d_max, 1)],
        "dro_verified_days": dro_total_days,
        "total_dv_ms": round(total_dv_ms, 2),
        "spacecraft_dv_ms": round(total_dv_ms, 2),
        "initial_mass_kg": sc.mass_kg,
        "dry_mass_kg": sc.dry_mass_kg,
        "propellant_used_kg": round(sc.mass_kg - seg_dro_a.final_mass, 2),
        "final_mass_kg": round(seg_dro_a.final_mass, 2),
        "converged": converged,
        "data_cutoff_note": cutoff_note,
    }
    return MissionResult(
        "08_DRO_AB", "08_DRO-A_B_L", "DRO-A/B", "DRO-A/B", "2024-048A",
        launch_utc, sc, segments, maneuvers, summary, converged,
        branches=[dro_b_branch], data_cutoff_note=cutoff_note,
    )


def run_queqiao2(ephem, eg, mg) -> MissionResult:
    """09_Queqiao2: Real timeline 2024-03-20T00:31:28Z -> LOI Mar 24 -> Apr 2 24h ELFO -> Jun 25 CE-6 relay."""
    res = _run_direct_lunar_mission(
        ephem, eg, mg, "09_Queqiao2", "09_鹊桥二号与天都一二号", "鹊桥二号", "Queqiao-2", "2024-051A",
        "2024-03-20T00:31:28Z", "2024-03-24T16:46:00Z",
        SpacecraftConfig(
            mass_kg=1200.0, dry_mass_kg=550.0, area_m2=10.0,
            isp_s=309.0, main_thrust_n=490.0, tcm_thrust_n=80.0, tcm_isp_s=295.0,
            engine_name="490 N Bipropellant Main Engine",
        ),
        hp_earth_km=200.0, inc_earth_deg=28.5,
        target_hp_moon_km=300.0, target_inc_moon_deg=54.8,
        loi_periods_h=[], loi_revs=[],
        final_hp_km=300.0, final_ha_km=15728.0, work_days=8.5, target_argp_moon_deg=90.0,
    )
    cfg = ForceModelConfig(earth_degree=8, moon_degree=8, adaptive_harmonics=True)
    prop = HPOPPropagator(HPOPForceModel(ephem, eg, mg, res.sc_config, cfg))

    # 2024-04-02 Perilune Trim into exact 24.0 h Highly Elliptical Frozen Orbit (ELFO)
    seg_last = res.segments[-1]
    seg_p = _propagate_n_lunar_revs_to_perilune(
        prop, seg_last.final_jd, seg_last.final_r, seg_last.final_v, seg_last.final_mass,
        24.0 * 3600.0, 1, phase="operational_lunar_orbit", min_frac=0.2,
    )
    res.segments.append(seg_p)
    a_elfo = (GM_MOON * ((24.0 * 3600.0) / (2.0 * math.pi)) ** 2) ** (1.0 / 3.0)
    seg_trim, rec_trim, tr_p = prop.execute_centered_lunar_brake(
        "24h ELFO Frozen Orbit Trim (Apr 02)", seg_p.final_jd, seg_p.final_r, seg_p.final_v, seg_p.final_mass,
        a_elfo, res.sc_config.main_thrust_n, res.sc_config.isp_s, res.sc_config.engine_name,
        prev_segment=res.segments[-1], phase="finite_burn_elfo_trim",
    )
    if tr_p is not None:
        res.segments[-1] = tr_p
    res.segments.append(seg_trim)
    res.maneuvers.append(rec_trim)

    # Propagate 84 days (2024-04-02 -> 2024-06-25) covering full Chang'e-6 far-side sample return relay window
    seg_relay = prop.propagate(
        seg_trim.final_jd, seg_trim.final_r, seg_trim.final_v, 84.0 * SECONDS_PER_DAY,
        mass_kg=seg_trim.final_mass, phase="elfo_ce6_relay_orbit",
        rtol=1e-9, atol=1e-9, dense_step_s=7200.0,
    )
    res.segments.append(seg_relay)

    rm_f, vm_f = ephem.moon_geocentric_state(seg_relay.final_jd)
    coe_f = rv_to_coe(seg_relay.final_r - rm_f, seg_relay.final_v - vm_f, GM_MOON)
    hp_f = coe_f["rp_km"] - R_MOON
    ha_f = coe_f["ra_km"] - R_MOON
    sc_dv_ms = sum(m.dv_mag_ms for m in res.maneuvers if m.thrust_n > 0)
    total_dv_ms = sum(m.dv_mag_ms for m in res.maneuvers)
    cutoff_note = "自然截断至 2024-06-25（完整覆盖嫦娥六号月背采样返回中继任务窗口），后续继续在 24h 环月大椭圆冻结轨道长期运行。"

    res.summary.update({
        "elfo_trim_utc": rec_trim.epoch_utc,
        "relay_end_utc": jd_tdb_to_utc_iso(seg_relay.final_jd),
        "total_mission_days": round(seg_relay.final_jd - utc_to_jd_tdb(res.launch_utc), 3),
        "final_a_moon_km": round(coe_f["a_km"], 2),
        "final_e_moon": round(coe_f["e"], 5),
        "final_inc_moon_deg": round(coe_f["inc_deg"], 3),
        "final_hp_moon_km": round(hp_f, 2),
        "final_ha_moon_km": round(ha_f, 2),
        "final_period_h": round(coe_f["period_s"] / 3600.0, 2),
        "total_dv_ms": round(total_dv_ms, 2),
        "spacecraft_dv_ms": round(sc_dv_ms, 2),
        "propellant_used_kg": round(res.sc_config.mass_kg - seg_relay.final_mass, 2),
        "final_mass_kg": round(seg_relay.final_mass, 2),
        "data_cutoff_note": cutoff_note,
    })
    res.converged = (
        abs(res.summary["arrival_perilune_alt_km"] - 300.0) < 25.0
        and abs(res.summary["arrival_inc_moon_deg"] - 54.8) < 1.5
        and 23.0 <= (coe_f["period_s"] / 3600.0) <= 25.0
        and hp_f > 100.0
        and seg_relay.final_mass >= res.sc_config.dry_mass_kg
    )
    res.summary["converged"] = res.converged
    res.data_cutoff_note = cutoff_note
    return res


def run_ce6(ephem, eg, mg) -> MissionResult:
    """10_CE6: Full lifecycle 2024-05-03 -> LOI-1/2/3 + ICUBE-Q -> 20d Wait -> Lander/Ascender SPA Landing/LOR/Impact -> TEI -> Earth Return -> Orbiter SEL2."""
    sc_stack = SpacecraftConfig(
        mass_kg=8200.0, dry_mass_kg=2400.0, area_m2=24.0,
        isp_s=310.0, main_thrust_n=3000.0, tcm_thrust_n=150.0, tcm_isp_s=295.0,
        engine_name="3000 N Orbiter Main Engine",
    )
    res = _run_direct_lunar_mission(
        ephem, eg, mg, "10_CE6", "10_嫦娥六号", "嫦娥六号", "Chang'e-6", "2024-083A",
        "2024-05-03T09:27:00Z", "2024-05-08T02:12:00Z", sc_stack,
        hp_earth_km=200.0, inc_earth_deg=23.3,
        target_hp_moon_km=200.0, target_inc_moon_deg=136.5,
        loi_periods_h=[12.0, 4.0], loi_revs=[2, 2],
        final_hp_km=200.0, final_ha_km=200.0, work_days=0.4,
    )
    segments = res.segments
    maneuvers = res.maneuvers
    cfg_full = ForceModelConfig(earth_degree=8, moon_degree=8, adaptive_harmonics=True)
    cfg_cruise = ForceModelConfig(
        earth_degree=2, moon_degree=2, adaptive_harmonics=True,
        use_srp=True, use_drag=False, use_relativity=False,
    )

    # --- Branch 1: Pakistan ICUBE-Q CubeSat (separates right after LOI-1 in 12h elliptical orbit) ---
    sc_icube = SpacecraftConfig(
        mass_kg=7.0, dry_mass_kg=7.0, area_m2=0.06,
        isp_s=0.0, main_thrust_n=0.0, tcm_thrust_n=0.0, tcm_isp_s=0.0,
        engine_name="Passive CubeSat",
    )
    prop_icube = HPOPPropagator(HPOPForceModel(ephem, eg, mg, sc_icube, cfg_cruise))
    seg_loi1_ref = segments[min(3, len(segments) - 1)]
    for s_idx, s_it in enumerate(segments):
        if "loi1" in s_it.phase.lower() or (s_idx > 0 and "loi" in segments[s_idx - 1].phase.lower()):
            seg_loi1_ref = s_it
            break
    seg_icube = prop_icube.propagate(
        seg_loi1_ref.final_jd, seg_loi1_ref.final_r, seg_loi1_ref.final_v, 14.0 * SECONDS_PER_DAY,
        mass_kg=sc_icube.mass_kg, phase="icube_q_lunar_orbit", rtol=1e-8, atol=1e-8,
        dense_step_s=3600.0, method="RK45",
    )
    icube_branch = SpacecraftBranch(
        branch_id="icube_q",
        name_cn="巴基斯坦 ICUBE-Q 立方星",
        name_en="ICUBE-Q CubeSat (Pakistan)",
        role="companion_satellite",
        sc_config=sc_icube,
        segments=[seg_icube],
        maneuvers=[],
        parent_branch_id="primary",
        split_utc=jd_tdb_to_utc_iso(seg_loi1_ref.final_jd),
        split_jd=seg_loi1_ref.final_jd,
        termination_reason="Natural cutoff after 14-day elliptical lunar orbit demonstration",
        color="#22c55e",
    )

    # 1. 20-day retrograde lunar orbit phasing wait (2024-05-09 -> 2024-05-30 Lander-Ascender separation)
    sc_orb_ret = SpacecraftConfig(
        mass_kg=2420.0, dry_mass_kg=850.0, area_m2=14.0,
        isp_s=295.0, main_thrust_n=600.0, tcm_thrust_n=300.0, tcm_isp_s=295.0,
        engine_name="4x150 N Orbiter Thrusters",
    )
    prop_or = HPOPPropagator(HPOPForceModel(ephem, eg, mg, sc_orb_ret, cfg_full))
    prop_or_fast = HPOPPropagator(HPOPForceModel(ephem, eg, mg, sc_orb_ret, cfg_cruise))
    fast4 = _make_4body_fast_prop(ephem, eg, mg, sc_orb_ret)

    jd_la_sep = utc_to_jd_tdb("2024-05-30T00:00:00Z")
    seg_wait1 = prop_or_fast.propagate(
        segments[-1].final_jd, segments[-1].final_r, segments[-1].final_v,
        (jd_la_sep - segments[-1].final_jd) * SECONDS_PER_DAY,
        mass_kg=segments[-1].final_mass, phase="lunar_orbit_phasing_wait",
        rtol=1e-8, atol=1e-8, dense_step_s=7200.0, method="RK45",
    )
    segments.append(seg_wait1)

    # --- Branch 2: Lander-Ascender Combination (SPA Apollo Basin Landing -> Ascent -> LOR -> Impact) ---
    sc_lander = SpacecraftConfig(
        mass_kg=3780.0, dry_mass_kg=1200.0, area_m2=16.0,
        isp_s=300.0, main_thrust_n=7500.0, tcm_thrust_n=150.0, tcm_isp_s=290.0,
        engine_name="YF-36 7500 N Variable-Thrust Engine",
    )
    prop_la = HPOPPropagator(HPOPForceModel(ephem, eg, mg, sc_lander, cfg_full))
    prop_la_fast = HPOPPropagator(HPOPForceModel(ephem, eg, mg, sc_lander, cfg_cruise))
    la_segments: list[PropagationSegment] = []
    la_maneuvers: list[ManeuverRecord] = []

    rm_la0, vm_la0 = ephem.moon_geocentric_state(seg_wait1.final_jd)
    r_la0_mag = float(np.linalg.norm(seg_wait1.final_r - rm_la0))
    a_doi = 0.5 * (r_la0_mag + (R_MOON + 22.0))
    seg_doi_b, rec_doi, _ = prop_la.execute_centered_lunar_brake(
        "Lander DOI (200x20 km)", seg_wait1.final_jd, seg_wait1.final_r, seg_wait1.final_v, sc_lander.mass_kg,
        a_doi, sc_lander.main_thrust_n, sc_lander.isp_s, sc_lander.engine_name,
        prev_segment=None, phase="finite_burn_doi",
    )
    la_segments.append(seg_doi_b)
    la_maneuvers.append(rec_doi)

    t_doi = 2.0 * math.pi * math.sqrt(a_doi ** 3 / GM_MOON)
    jd_land_nom = utc_to_jd_tdb("2024-06-01T22:09:00Z")
    n_doi_revs = max(1, int(round((jd_land_nom - seg_doi_b.final_jd) * SECONDS_PER_DAY / t_doi)))
    seg_doi_prep = _propagate_n_lunar_revs_to_perilune(
        prop_la_fast, seg_doi_b.final_jd, seg_doi_b.final_r, seg_doi_b.final_v, seg_doi_b.final_mass,
        t_doi, n_doi_revs, phase="descent_prep_orbit", min_frac=0.4,
    )
    la_segments.append(seg_doi_prep)

    # Save horizontal orbital plane direction at perilune before landing for retrograde coplanar ascent
    rm_td0, vm_td0 = ephem.moon_geocentric_state(seg_doi_prep.final_jd)
    v_rel_td0 = seg_doi_prep.final_v - vm_td0
    u_asc_horiz = v_rel_td0 / float(np.linalg.norm(v_rel_td0))

    h_td_km, v_td_ms, jd_td = _execute_lunar_powered_descent(
        prop_la, sc_lander, seg_doi_prep.final_jd, seg_doi_prep.final_r, seg_doi_prep.final_v,
        seg_doi_prep.final_mass, la_maneuvers, la_segments, "Apollo Basin (SPA Far Side)",
    )
    # 48-hour lunar surface sampling stay (2024-06-01 -> 2024-06-03T23:38:00Z)
    seg_td = la_segments[-1]
    rm_td, _ = ephem.moon_geocentric_state(seg_td.final_jd)
    r_site_rel = seg_td.final_r - rm_td
    r_site_rel = r_site_rel * (R_MOON / float(np.linalg.norm(r_site_rel)))
    jd_liftoff = utc_to_jd_tdb("2024-06-03T23:38:00Z")
    n_surf = 48
    jds_surf = np.linspace(seg_td.final_jd, jd_liftoff, n_surf)
    r_surf = np.array([ephem.moon_geocentric_pos(float(j)) + r_site_rel for j in jds_surf])
    v_surf = np.array([ephem.moon_geocentric_state(float(j))[1] for j in jds_surf])
    m_surf = np.full(n_surf, 500.0)
    la_segments.append(PropagationSegment(phase="lunar_surface_sampling", jd_tdb=jds_surf, r_km=r_surf, v_kms=v_surf, mass_kg=m_surf))

    # Ascender liftoff (500 kg wet, 180 kg dry, 3000 N, Isp 305 s) -> 15x200 km -> apolune circularization (200 km LOR)
    sc_asc = SpacecraftConfig(
        mass_kg=500.0, dry_mass_kg=180.0, area_m2=4.0,
        isp_s=305.0, main_thrust_n=3000.0, tcm_thrust_n=120.0, tcm_isp_s=290.0,
        engine_name="3000 N Ascender Main Engine",
    )
    prop_asc = HPOPPropagator(HPOPForceModel(ephem, eg, mg, sc_asc, cfg_full))
    prop_asc_fast = HPOPPropagator(HPOPForceModel(ephem, eg, mg, sc_asc, cfg_cruise))
    seg_asc = _execute_lunar_powered_ascent(
        prop_asc, sc_asc, jd_liftoff, r_surf[-1], v_surf[-1], sc_asc.mass_kg,
        u_asc_horiz, 200.0, la_maneuvers, la_segments, "Ascender Powered Liftoff (Apollo Basin -> 15x200 km)",
    )
    rm_a, vm_a = ephem.moon_geocentric_state(seg_asc.final_jd)
    c_asc = rv_to_coe(seg_asc.final_r - rm_a, seg_asc.final_v - vm_a, GM_MOON)
    p_asc = abs(c_asc["period_s"]) if c_asc["a_km"] > 0 else 7200.0
    seg_to_apo = _propagate_to_next_apolune(
        prop_asc, seg_asc.final_jd, seg_asc.final_r, seg_asc.final_v, seg_asc.final_mass, p_asc, phase="ascender_transfer_orbit",
    )
    la_segments.append(seg_to_apo)
    seg_circ_b, rec_circ, tr_ca = prop_asc.execute_centered_lunar_brake(
        "Ascender Apolune Circularization (200 km LOR)", seg_to_apo.final_jd, seg_to_apo.final_r,
        seg_to_apo.final_v, seg_to_apo.final_mass, R_MOON + 200.0, sc_asc.main_thrust_n, sc_asc.isp_s, sc_asc.engine_name,
        prev_segment=la_segments[-1], phase="finite_burn_lor_circ",
    )
    if tr_ca is not None:
        la_segments[-1] = tr_ca
    la_segments.append(seg_circ_b)
    la_maneuvers.append(rec_circ)

    # LOR & Sample Transfer (2024-06-06) -> Ascender Controlled Deorbit & Impact (2024-06-09)
    jd_asc_deorb = utc_to_jd_tdb("2024-06-09T00:00:00Z")
    seg_lor_wait = prop_asc_fast.propagate(
        seg_circ_b.final_jd, seg_circ_b.final_r, seg_circ_b.final_v,
        (jd_asc_deorb - seg_circ_b.final_jd) * SECONDS_PER_DAY,
        mass_kg=seg_circ_b.final_mass, phase="lunar_orbit_rendezvous",
        rtol=1e-8, atol=1e-8, dense_step_s=3600.0, method="RK45",
    )
    la_segments.append(seg_lor_wait)
    rm_ad = ephem.moon_geocentric_pos(seg_lor_wait.final_jd)
    a_asc_imp = 0.5 * (float(np.linalg.norm(seg_lor_wait.final_r - rm_ad)) + (R_MOON - 30.0))
    seg_ad_b, rec_ad, tr_ad = prop_asc.execute_centered_lunar_brake(
        "Ascender Controlled Deorbit (2024-06-09)", seg_lor_wait.final_jd, seg_lor_wait.final_r,
        seg_lor_wait.final_v, seg_lor_wait.final_mass, a_asc_imp, sc_asc.main_thrust_n, sc_asc.isp_s, sc_asc.engine_name,
        prev_segment=la_segments[-1], phase="finite_burn_asc_deorbit",
    )
    if tr_ad is not None:
        la_segments[-1] = tr_ad
    la_segments.append(seg_ad_b)
    la_maneuvers.append(rec_ad)

    def _ce6_asc_imp_ev(t_s: float, y: np.ndarray) -> float:
        rm_i = ephem.moon_geocentric_pos(seg_ad_b.final_jd + t_s / SECONDS_PER_DAY)
        return float(np.linalg.norm(y[:3] - rm_i)) - R_MOON

    _ce6_asc_imp_ev.terminal = True
    _ce6_asc_imp_ev.direction = -1.0
    seg_asc_imp = prop_asc.propagate(
        seg_ad_b.final_jd, seg_ad_b.final_r, seg_ad_b.final_v, 7200.0,
        mass_kg=seg_ad_b.final_mass, phase="ascender_controlled_impact",
        rtol=1e-10, atol=1e-10, dense_step_s=30.0, events=[_ce6_asc_imp_ev],
    )
    la_segments.append(seg_asc_imp)

    lander_branch = SpacecraftBranch(
        branch_id="lander_ascender",
        name_cn="着上组合体 (月背着陆/起飞/交会/撞月)",
        name_en="Lander-Ascender (SPA Landing, Ascent, LOR & Impact)",
        role="lander_ascender",
        sc_config=sc_lander,
        segments=la_segments,
        maneuvers=la_maneuvers,
        parent_branch_id="primary",
        split_utc=jd_tdb_to_utc_iso(seg_wait1.final_jd),
        split_jd=seg_wait1.final_jd,
        termination_reason="Ascender controlled lunar impact on 2024-06-09 after LOR",
        color="#f59e0b",
    )

    # 2. Primary Orbiter-Returner: Coast through LOR to TEI-1 (2024-06-20)
    jd_tei1_nom = utc_to_jd_tdb("2024-06-20T00:00:00Z")
    m_or = 2420.0
    seg_wait2 = prop_or_fast.propagate(
        seg_wait1.final_jd, seg_wait1.final_r, seg_wait1.final_v,
        (jd_tei1_nom - seg_wait1.final_jd) * SECONDS_PER_DAY,
        mass_kg=m_or, phase="lunar_orbit_rendezvous_wait",
        rtol=1e-8, atol=1e-8, dense_step_s=7200.0, method="RK45",
    )
    segments.append(seg_wait2)

    # Escape alignment scan over 1 lunar rev
    t_circ = 2.0 * math.pi * math.sqrt((R_MOON + 200.0) ** 3 / GM_MOON)
    seg_scan = prop_or.propagate(
        seg_wait2.final_jd, seg_wait2.final_r, seg_wait2.final_v, t_circ,
        mass_kg=m_or, phase="lunar_tei_align", rtol=1e-9, atol=1e-9, dense_step_s=120.0,
    )
    best_i, best_r_min = 0, 1e18
    for i in range(0, len(seg_scan.jd_tdb), 4):
        jd_i = float(seg_scan.jd_tdb[i])
        rm_i, vm_i = ephem.moon_geocentric_state(jd_i)
        Vi, _, _ = vnb_frame(seg_scan.r_km[i] - rm_i, seg_scan.v_kms[i] - vm_i)
        s_t = fast4.propagate(
            jd_i, seg_scan.r_km[i], seg_scan.v_kms[i] + 0.90 * Vi, 4.0 * SECONDS_PER_DAY,
            mass_kg=m_or, phase="esc_scan", rtol=1e-6, atol=1e-6, dense_step_s=7200.0, method="RK45",
        )
        r_m = float(np.min(np.linalg.norm(s_t.r_km, axis=1)))
        if r_m < best_r_min:
            best_r_min = r_m
            best_i = i
    if best_i > 0:
        seg_al = trim_segment_before_epoch(
            seg_scan, float(seg_scan.jd_tdb[best_i]), seg_scan.r_km[best_i], seg_scan.v_kms[best_i], m_or,
        )
        segments.append(seg_al)

    # 3. TEI-1 -> 2x12h Phasing -> TEI-2 -> Return TCM -> Earth 5,000 km Separation (2024-06-25T05:30:00Z)
    seg_pre_t1 = segments[-1]
    rm_1, vm_1 = ephem.moon_geocentric_state(seg_pre_t1.final_jd)
    r_rel_1 = float(np.linalg.norm(seg_pre_t1.final_r - rm_1))
    v_rel_1 = float(np.linalg.norm(seg_pre_t1.final_v - vm_1))
    t_phasing = 12.0 * 3600.0
    a_phasing = (GM_MOON * (t_phasing / (2.0 * math.pi)) ** 2) ** (1.0 / 3.0)
    v_t1_tgt = math.sqrt(GM_MOON * (2.0 / r_rel_1 - 1.0 / a_phasing))
    V1, _, _ = vnb_frame(seg_pre_t1.final_r - rm_1, seg_pre_t1.final_v - vm_1)
    seg_b_t1, rec_t1, tr_t1 = prop_or.execute_targeted_finite_burn(
        "TEI-1 (First Trans-Earth Injection, 4x150 N)", seg_pre_t1.final_jd, seg_pre_t1.final_r, seg_pre_t1.final_v,
        seg_pre_t1.final_mass, max(0.05, v_t1_tgt - v_rel_1) * V1, "EME2000",
        sc_orb_ret.main_thrust_n, sc_orb_ret.isp_s, sc_orb_ret.engine_name,
        prev_segment=segments[-1], phase="finite_burn_tei1",
    )
    if tr_t1 is not None:
        segments[-1] = tr_t1
    segments.append(seg_b_t1)
    maneuvers.append(rec_t1)

    seg_ph = _propagate_n_lunar_revs_to_perilune(
        prop_or, seg_b_t1.final_jd, seg_b_t1.final_r, seg_b_t1.final_v, seg_b_t1.final_mass,
        t_phasing, 2, phase="tei1_phasing_orbit", min_frac=0.5,
    )
    segments.append(seg_ph)

    jd_sep_tgt = utc_to_jd_tdb("2024-06-25T05:30:00Z")
    jd_ret_tcm = utc_to_jd_tdb("2024-06-22T12:00:00Z")
    rm_sep, _ = ephem.moon_geocentric_state(jd_sep_tgt)
    u_em = rm_sep / float(np.linalg.norm(rm_sep))
    r_sep_tgt = (R_EARTH + 5000.0) * (0.25 * u_em + 0.9682 * np.array([0.0, 0.0, 1.0]))
    r_sep_tgt = r_sep_tgt / float(np.linalg.norm(r_sep_tgt)) * (R_EARTH + 5000.0)

    rm_2, vm_2 = ephem.moon_geocentric_state(seg_ph.final_jd)
    V2, _, _ = vnb_frame(seg_ph.final_r - rm_2, seg_ph.final_v - vm_2)
    v_tei2_imp, _, _ = _shoot_4body_transfer(
        prop_or, fast4, seg_ph.final_jd, seg_ph.final_r, seg_ph.final_v + 0.43 * V2,
        jd_sep_tgt, r_sep_tgt, seg_ph.final_mass,
    )
    seg_b_t2, rec_t2, tr_t2 = prop_or.execute_targeted_finite_burn(
        "TEI-2 (Second Trans-Earth Injection, 4x150 N)", seg_ph.final_jd, seg_ph.final_r, seg_ph.final_v, seg_ph.final_mass,
        v_tei2_imp - seg_ph.final_v, "EME2000", sc_orb_ret.main_thrust_n, sc_orb_ret.isp_s, sc_orb_ret.engine_name,
        prev_segment=segments[-1], phase="finite_burn_tei2",
    )
    if tr_t2 is not None:
        segments[-1] = tr_t2
    segments.append(seg_b_t2)
    maneuvers.append(rec_t2)

    dt_to_rtcm = max(3600.0, (jd_ret_tcm - seg_b_t2.final_jd) * SECONDS_PER_DAY)
    seg_ret1 = prop_or.propagate(
        seg_b_t2.final_jd, seg_b_t2.final_r, seg_b_t2.final_v, dt_to_rtcm,
        mass_kg=seg_b_t2.final_mass, phase="transearth_coast", rtol=1e-10, atol=1e-10, dense_step_s=1800.0,
    )
    segments.append(seg_ret1)

    v_rtcm_imp, _, _ = _shoot_4body_transfer(
        prop_or, fast4, seg_ret1.final_jd, seg_ret1.final_r, seg_ret1.final_v,
        jd_sep_tgt, r_sep_tgt, seg_ret1.final_mass,
    )
    seg_b_rtcm, rec_rtcm, tr_rtcm, seg_ret2, err_sep = shoot_targeted_finite_burn_transfer(
        prop_or, seg_ret1.final_jd, seg_ret1.final_r, seg_ret1.final_v, seg_ret1.final_mass,
        v_rtcm_imp - seg_ret1.final_v, jd_sep_tgt, r_sep_tgt,
        sc_orb_ret.tcm_thrust_n, sc_orb_ret.tcm_isp_s, sc_orb_ret.engine_name,
        prev_segment=segments[-1], phase="finite_burn_ret_tcm",
    )
    rec_rtcm.name = "Transearth Return TCM (2x150 N)"
    if tr_rtcm is not None:
        segments[-1] = tr_rtcm
    segments.append(seg_b_rtcm)
    maneuvers.append(rec_rtcm)
    seg_ret2.phase = "transearth_coast"
    segments.append(seg_ret2)

    # 4. Orbiter Extended Mission: Returner Separation (300 kg) -> Avoidance -> Sun-Earth L2 (2024-09-09 -> 2024-11-30)
    m_orb = seg_ret2.final_mass - 300.0
    u_r_sep = seg_ret2.final_r / float(np.linalg.norm(seg_ret2.final_r))
    v_tan_sep = seg_ret2.final_v - float(np.dot(seg_ret2.final_v, u_r_sep)) * u_r_sep
    u_t_sep = v_tan_sep / float(np.linalg.norm(v_tan_sep)) if float(np.linalg.norm(v_tan_sep)) > 1e-6 else np.cross(u_r_sep, np.array([0.0, 0.0, 1.0]))
    u_t_sep /= float(np.linalg.norm(u_t_sep))

    def _kep_rp(rv: np.ndarray, vv: np.ndarray) -> float:
        hv = np.cross(rv, vv)
        rm_k = float(np.linalg.norm(rv))
        ev = np.cross(vv, hv) / GM_EARTH - rv / rm_k
        return float(np.dot(hv, hv)) / (GM_EARTH * (1.0 + float(np.linalg.norm(ev))))

    dv_av_mag = 0.25
    for cand_dv in np.linspace(0.05, 4.0, 80):
        if _kep_rp(seg_ret2.final_r, seg_ret2.final_v + float(cand_dv) * u_t_sep) >= R_EARTH + 900.0:
            dv_av_mag = float(cand_dv)
            break

    seg_b_av, rec_av, tr_av = prop_or.execute_targeted_finite_burn(
        "Orbiter Avoidance Burn (Post-Separation)", seg_ret2.final_jd, seg_ret2.final_r, seg_ret2.final_v, m_orb,
        dv_av_mag * u_t_sep, "EME2000", sc_orb_ret.main_thrust_n, sc_orb_ret.isp_s, sc_orb_ret.engine_name,
        prev_segment=segments[-1], phase="finite_burn_avoidance_sel2",
    )
    if tr_av is not None:
        segments[-1] = tr_av
    segments.append(seg_b_av)
    maneuvers.append(rec_av)

    seg_swing = prop_or.propagate(
        seg_b_av.final_jd, seg_b_av.final_r, seg_b_av.final_v, 3.5 * SECONDS_PER_DAY,
        mass_kg=seg_b_av.final_mass, phase="sel2_transfer", rtol=1e-9, atol=1e-9, dense_step_s=3600.0,
        events=make_impact_events(ephem, seg_b_av.final_jd),
    )
    segments.append(seg_swing)

    jd_l2_arr = utc_to_jd_tdb("2024-09-09T00:00:00Z")
    r_l2_arr, v_l2_arr = _solve_sel2_orbit(fast4, jd_l2_arr, seg_swing.final_mass - 80.0)
    seg_l2_back = _find_sel2_backward_manifold(fast4, jd_l2_arr, r_l2_arr, v_l2_arr, seg_swing.final_jd, seg_swing.final_mass)
    jd_l2_join = seg_swing.final_jd + 20.0
    idx_j6 = int(np.argmin(np.abs(seg_l2_back.jd_tdb - jd_l2_join)))
    jd_l2_join = float(seg_l2_back.jd_tdb[idx_j6])
    r_l2_join = seg_l2_back.r_km[idx_j6].copy()
    v_l2_join = seg_l2_back.v_kms[idx_j6].copy()

    u_to_l2 = (r_l2_join - seg_swing.final_r) / float(np.linalg.norm(r_l2_join - seg_swing.final_r))
    v_inj_l2, _, _ = _shoot_4body_transfer(
        prop_or, fast4, seg_swing.final_jd, seg_swing.final_r, seg_swing.final_v + 0.3 * u_to_l2,
        jd_l2_join, r_l2_join, seg_swing.final_mass,
    )
    seg_b_inj, rec_inj, tr_sw = prop_or.execute_targeted_finite_burn(
        "SEL2 Transfer Injection", seg_swing.final_jd, seg_swing.final_r, seg_swing.final_v, seg_swing.final_mass,
        v_inj_l2 - seg_swing.final_v, "EME2000", sc_orb_ret.main_thrust_n, sc_orb_ret.isp_s, sc_orb_ret.engine_name,
        prev_segment=segments[-1], phase="finite_burn_sel2_inj",
    )
    if tr_sw is not None:
        segments[-1] = tr_sw
    segments.append(seg_b_inj)
    maneuvers.append(rec_inj)

    seg_l2_a = prop_or.propagate(
        seg_b_inj.final_jd, seg_b_inj.final_r, seg_b_inj.final_v, (jd_l2_join - seg_b_inj.final_jd) * SECONDS_PER_DAY,
        mass_kg=seg_b_inj.final_mass, phase="sel2_transfer", rtol=1e-9, atol=1e-9, dense_step_s=21600.0,
    )
    segments.append(seg_l2_a)

    v_tcm_l2, _, _ = _shoot_4body_transfer(
        prop_or, fast4, seg_l2_a.final_jd, seg_l2_a.final_r, v_l2_join,
        jd_l2_arr, r_l2_arr, seg_l2_a.final_mass,
    )
    seg_b_tl2, rec_tl2, tr_la = prop_or.execute_targeted_finite_burn(
        "SEL2 Manifold Join (TCM)", seg_l2_a.final_jd, seg_l2_a.final_r, seg_l2_a.final_v, seg_l2_a.final_mass,
        v_tcm_l2 - seg_l2_a.final_v, "EME2000", sc_orb_ret.main_thrust_n, sc_orb_ret.isp_s, sc_orb_ret.engine_name,
        prev_segment=segments[-1], phase="finite_burn_sel2_tcm",
    )
    if tr_la is not None:
        segments[-1] = tr_la
    segments.append(seg_b_tl2)
    maneuvers.append(rec_tl2)

    seg_l2_b = prop_or.propagate(
        seg_b_tl2.final_jd, seg_b_tl2.final_r, seg_b_tl2.final_v, (jd_l2_arr - seg_b_tl2.final_jd) * SECONDS_PER_DAY,
        mass_kg=seg_b_tl2.final_mass, phase="sel2_transfer", rtol=1e-9, atol=1e-9, dense_step_s=21600.0,
    )
    segments.append(seg_l2_b)
    err_sel2 = float(np.linalg.norm(seg_l2_b.final_r - r_l2_arr))

    seg_b_hoi, rec_hoi, tr_l2b = prop_or.execute_targeted_finite_burn(
        "SEL2 Orbit Insertion (HOI-L2)", seg_l2_b.final_jd, seg_l2_b.final_r, seg_l2_b.final_v, seg_l2_b.final_mass,
        v_l2_arr - seg_l2_b.final_v, "EME2000", sc_orb_ret.main_thrust_n, sc_orb_ret.isp_s, sc_orb_ret.engine_name,
        prev_segment=segments[-1], phase="finite_burn_sel2_hoi",
    )
    if tr_l2b is not None:
        segments[-1] = tr_l2b
    segments.append(seg_b_hoi)
    maneuvers.append(rec_hoi)

    jd_ce6_end = utc_to_jd_tdb("2024-11-30T00:00:00Z")
    seg_l2_ops = prop_or.propagate(
        seg_b_hoi.final_jd, seg_b_hoi.final_r, seg_b_hoi.final_v, (jd_ce6_end - seg_b_hoi.final_jd) * SECONDS_PER_DAY,
        mass_kg=seg_b_hoi.final_mass, phase="sel2_halo_orbit", rtol=1e-9, atol=1e-9, dense_step_s=43200.0,
    )
    segments.append(seg_l2_ops)
    sel2_r = np.linalg.norm(seg_l2_ops.r_km, axis=1)

    sc_dv_ms = sum(m.dv_mag_ms for m in maneuvers if m.thrust_n > 0)
    total_dv_ms = sum(m.dv_mag_ms for m in maneuvers)
    cutoff_note = "自然截断至 2024-11-30（含巴基斯坦 ICUBE-Q 分离、着上组合体月背阿波罗盆地软着陆/起飞/环月交会对接/受控撞月、2024-06-25 轨返分离及轨道器拓展进入日地 L2 点周期轨道），轨道器后续持续在轨运行。"
    res.summary.update({
        "total_mission_days": round(seg_l2_ops.final_jd - utc_to_jd_tdb(res.launch_utc), 3),
        "touchdown_utc": jd_tdb_to_utc_iso(jd_td),
        "touchdown_speed_ms": round(v_td_ms, 2),
        "landing_site": "Apollo Basin (SPA Far Side)",
        "return_sep_utc": jd_tdb_to_utc_iso(seg_ret2.final_jd),
        "return_sep_err_km": round(err_sep, 2),
        "sel2_arrival_utc": jd_tdb_to_utc_iso(seg_l2_b.final_jd),
        "sel2_pos_residual_km": round(err_sel2, 2),
        "sel2_dist_range_km": [round(float(np.min(sel2_r)), 0), round(float(np.max(sel2_r)), 0)],
        "total_dv_ms": round(total_dv_ms, 2),
        "spacecraft_dv_ms": round(sc_dv_ms, 2),
        "dry_mass_kg": sc_orb_ret.dry_mass_kg,
        "propellant_used_kg": round(sum(m.propellant_used_kg for m in maneuvers), 2),
        "final_mass_kg": round(seg_l2_ops.final_mass, 2),
        "data_cutoff_note": cutoff_note,
    })
    res.converged = (
        abs(res.summary["arrival_perilune_alt_km"] - 200.0) < 25.0
        and err_sep < 50.0
        and err_sel2 < 500.0
        and h_td_km < 0.5
        and seg_l2_ops.final_mass >= sc_orb_ret.dry_mass_kg
    )
    res.summary["converged"] = res.converged
    res.branches = [icube_branch, lander_branch]
    res.data_cutoff_note = cutoff_note
    return res


ALL_MISSION_RUNNERS = [
    run_ce1,
    run_ce2,
    run_ce3,
    run_ce5t1,
    run_queqiao,
    run_ce4,
    run_ce5,
    run_dro_ab,
    run_queqiao2,
    run_ce6,
]
