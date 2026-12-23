"""Adaptive DOP853 orbit propagator, finite-burn execution, and CSV/CCSDS OEM exporters."""

from __future__ import annotations

from dataclasses import dataclass, field
from datetime import datetime, timezone
import math
import pathlib
from typing import Callable

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares

from .constants import G0_KM_S2, GM_EARTH, GM_MARS, GM_MOON, R_EARTH, R_MARS, SECONDS_PER_DAY
from .ephemeris import DE440Ephemeris
from .forces import HPOPForceModel
from .time_frames import eme2000_to_synodic, jd_tdb_to_utc_iso, vnb_frame


@dataclass
class ManeuverRecord:
    name: str
    jd_tdb: float
    epoch_utc: str
    frame: str
    dv_vec_kms: np.ndarray
    dv_mag_ms: float
    mass_before_kg: float
    mass_after_kg: float
    r_km: np.ndarray
    v_before_kms: np.ndarray
    v_after_kms: np.ndarray
    engine_name: str = "Impulsive"
    thrust_n: float = 0.0
    isp_s: float = 0.0
    attitude_law: str = "IMPULSIVE"
    ignition_utc: str = ""
    cutoff_utc: str = ""
    burn_duration_s: float = 0.0
    propellant_used_kg: float = 0.0
    gravity_loss_ms: float = 0.0


@dataclass
class PropagationSegment:
    phase: str
    jd_tdb: np.ndarray
    r_km: np.ndarray
    v_kms: np.ndarray
    mass_kg: np.ndarray
    t_events: list[np.ndarray] = field(default_factory=list)
    y_events: list[np.ndarray] = field(default_factory=list)

    @property
    def final_jd(self) -> float:
        return float(self.jd_tdb[-1])

    @property
    def final_r(self) -> np.ndarray:
        return self.r_km[-1].copy()

    @property
    def final_v(self) -> np.ndarray:
        return self.v_kms[-1].copy()

    @property
    def final_mass(self) -> float:
        return float(self.mass_kg[-1])


@dataclass
class SpacecraftBranch:
    """Independent trajectory branch for multi-spacecraft / separated module stages."""

    branch_id: str
    name_cn: str
    name_en: str
    role: str
    sc_config: object
    segments: list[PropagationSegment]
    maneuvers: list[ManeuverRecord] = field(default_factory=list)
    parent_branch_id: str | None = None
    split_utc: str = ""
    split_jd: float | None = None
    rejoin_jd: float | None = None
    termination_reason: str = ""
    color: str = ""
    summary: dict = field(default_factory=dict)


def maneuver_to_dict(m: ManeuverRecord) -> dict:
    """Serialize a ManeuverRecord into a standardized JSON-compatible dictionary."""
    return {
        "name": m.name,
        "jd_tdb": round(float(m.jd_tdb), 9),
        "epoch_utc": m.epoch_utc,
        "frame": m.frame,
        "engine_name": m.engine_name,
        "thrust_n": round(float(m.thrust_n), 3),
        "isp_s": round(float(m.isp_s), 2),
        "attitude_law": m.attitude_law,
        "ignition_utc": m.ignition_utc or m.epoch_utc,
        "cutoff_utc": m.cutoff_utc or m.epoch_utc,
        "burn_duration_s": round(float(m.burn_duration_s), 2),
        "dv_mag_ms": round(float(m.dv_mag_ms), 3),
        "gravity_loss_ms": round(float(m.gravity_loss_ms), 3),
        "mass_before_kg": round(float(m.mass_before_kg), 3),
        "mass_after_kg": round(float(m.mass_after_kg), 3),
        "propellant_used_kg": round(float(m.propellant_used_kg), 4),
    }


def make_impact_events(ephem, jd0_tdb: float) -> list[Callable]:
    """Return smooth terminal impact-guard events for Moon (500 km) and Earth (R_EARTH + 40 km)."""

    def moon_impact(t_s: float, y: np.ndarray) -> float:
        rm = ephem.moon_geocentric_pos(jd0_tdb + t_s / SECONDS_PER_DAY)
        return float(np.linalg.norm(y[:3] - rm) - 500.0)

    moon_impact.terminal = True
    moon_impact.direction = -1.0

    r_earth_guard = R_EARTH + 40.0

    def earth_impact(t_s: float, y: np.ndarray) -> float:
        return float(np.linalg.norm(y[:3]) - r_earth_guard)

    earth_impact.terminal = True
    earth_impact.direction = -1.0
    return [moon_impact, earth_impact]


def make_mars_impact_events(min_alt_km: float = 0.0) -> list[Callable]:
    """Return terminal Mars surface/altitude guard event in Mars-centered ICRF (MCI)."""
    r_guard = R_MARS + min_alt_km

    def mars_impact(t_s: float, y: np.ndarray) -> float:
        return float(np.linalg.norm(y[:3]) - r_guard)

    mars_impact.terminal = True
    mars_impact.direction = -1.0
    return [mars_impact]


def trim_segment_before_epoch(
    seg: PropagationSegment,
    jd_cutoff: float,
    r_end: np.ndarray,
    v_end: np.ndarray,
    mass_end: float,
) -> PropagationSegment:
    """Trim a coast segment so it ends cleanly at jd_cutoff (strictly monotonic timestamps)."""
    mask = seg.jd_tdb < jd_cutoff - 1e-10
    if np.any(mask):
        jd_new = np.append(seg.jd_tdb[mask], jd_cutoff)
        r_new = np.vstack((seg.r_km[mask], r_end.reshape(1, 3)))
        v_new = np.vstack((seg.v_kms[mask], v_end.reshape(1, 3)))
        m_new = np.append(seg.mass_kg[mask], mass_end)
    else:
        if jd_cutoff <= float(seg.jd_tdb[0]) + 1e-12:
            jd_new = np.array([jd_cutoff], dtype=float)
            r_new = r_end.reshape(1, 3).copy()
            v_new = v_end.reshape(1, 3).copy()
            m_new = np.array([mass_end], dtype=float)
        else:
            jd_new = np.array([float(seg.jd_tdb[0]), jd_cutoff], dtype=float)
            r_new = np.vstack((seg.r_km[0], r_end))
            v_new = np.vstack((seg.v_kms[0], v_end))
            m_new = np.array([float(seg.mass_kg[0]), mass_end], dtype=float)
    return PropagationSegment(phase=seg.phase, jd_tdb=jd_new, r_km=r_new, v_kms=v_new, mass_kg=m_new)


class HPOPPropagator:
    """DOP853 high-precision trajectory propagator coupled to HPOPForceModel."""

    def __init__(self, force_model: HPOPForceModel) -> None:
        self.fm = force_model

    def propagate(
        self,
        jd0_tdb: float,
        r0_km: np.ndarray,
        v0_kms: np.ndarray,
        dt_sec: float,
        mass_kg: float | None = None,
        phase: str = "coast",
        rtol: float = 1e-11,
        atol: float = 1e-11,
        dense_step_s: float = 600.0,
        events: list[Callable] | None = None,
        max_step_s: float = np.inf,
        method: str = "DOP853",
        save_dense: bool = True,
    ) -> PropagationSegment:
        """Propagate 6D state over dt_sec (can be negative for backward propagation)."""
        m_kg = self.fm.sc.mass_kg if mass_kg is None else float(mass_kg)
        y0 = np.concatenate((np.asarray(r0_km, dtype=float), np.asarray(v0_kms, dtype=float)))

        if abs(dt_sec) < 1e-9:
            return PropagationSegment(
                phase=phase,
                jd_tdb=np.array([jd0_tdb], dtype=float),
                r_km=y0[:3].reshape(1, 3),
                v_kms=y0[3:].reshape(1, 3),
                mass_kg=np.array([m_kg], dtype=float),
            )

        def rhs(t_s: float, y: np.ndarray) -> np.ndarray:
            jd_cur = jd0_tdb + t_s / SECONDS_PER_DAY
            acc = self.fm.acceleration(jd_cur, y[:3], y[3:], mass_kg=m_kg)
            return np.concatenate((y[3:], acc))

        n_steps = max(2, int(math.ceil(abs(dt_sec) / dense_step_s)) + 1)
        t_eval = np.linspace(0.0, dt_sec, n_steps)

        need_dense = (events is not None) and save_dense
        sol = solve_ivp(
            rhs,
            (0.0, dt_sec),
            y0,
            method=method,
            t_eval=(t_eval if (events is None and save_dense) else None),
            dense_output=need_dense,
            events=events,
            rtol=rtol,
            atol=atol,
            max_step=max_step_s,
        )
        if not sol.success:
            raise RuntimeError(f"{method} propagation failed ({phase}): {sol.message}")

        t_end = float(sol.t[-1])
        if not save_dense or events is None or abs(t_end) <= 1e-12:
            t_out = sol.t
            y_out = sol.y.T
        else:
            n_ev_steps = max(2, int(math.ceil(abs(t_end) / dense_step_s)) + 1)
            t_out = np.linspace(0.0, t_end, n_ev_steps)
            y_out = sol.sol(t_out).T

        jd_arr = jd0_tdb + t_out / SECONDS_PER_DAY
        masses = np.full(len(t_out), m_kg, dtype=float)
        return PropagationSegment(
            phase=phase,
            jd_tdb=jd_arr,
            r_km=y_out[:, :3],
            v_kms=y_out[:, 3:],
            mass_kg=masses,
            t_events=list(sol.t_events) if sol.t_events is not None else [],
            y_events=list(sol.y_events) if sol.y_events is not None else [],
        )

    def apply_impulsive_burn(
        self,
        name: str,
        jd_tdb: float,
        r_km: np.ndarray,
        v_kms: np.ndarray,
        dv_vec_kms: np.ndarray,
        frame: str = "VNB",
        mass_kg: float | None = None,
        isp_s: float | None = None,
    ) -> tuple[np.ndarray, float, ManeuverRecord]:
        """Apply an impulsive delta-V in VNB or EME2000 frame and update propellant mass."""
        m_before = self.fm.sc.mass_kg if mass_kg is None else float(mass_kg)
        isp = self.fm.sc.isp_s if isp_s is None else float(isp_s)
        dv_arr = np.asarray(dv_vec_kms, dtype=float)

        if frame.upper() == "VNB":
            dv_inertial = vnb_frame(r_km, v_kms) @ dv_arr
        elif frame.upper() in ("EME2000", "ICRF", "INERTIAL"):
            dv_inertial = dv_arr
        else:
            raise ValueError(f"Unsupported maneuver frame: {frame}")

        dv_mag_kms = float(np.linalg.norm(dv_inertial))
        v_after = v_kms + dv_inertial
        m_after = m_before * math.exp(-dv_mag_kms / (isp * G0_KM_S2))
        utc = jd_tdb_to_utc_iso(jd_tdb)
        rec = ManeuverRecord(
            name=name,
            jd_tdb=jd_tdb,
            epoch_utc=utc,
            frame=frame.upper(),
            dv_vec_kms=dv_arr,
            dv_mag_ms=dv_mag_kms * 1000.0,
            mass_before_kg=m_before,
            mass_after_kg=m_after,
            r_km=r_km.copy(),
            v_before_kms=v_kms.copy(),
            v_after_kms=v_after.copy(),
            ignition_utc=utc,
            cutoff_utc=utc,
            propellant_used_kg=m_before - m_after,
        )
        return v_after, m_after, rec

    def propagate_finite_burn(
        self,
        jd0_tdb: float,
        r0_km: np.ndarray,
        v0_kms: np.ndarray,
        mass0_kg: float,
        thrust_n: float,
        isp_s: float,
        burn_sec: float,
        attitude_law: str = "RETROGRADE_LCI",
        dir_vec: np.ndarray = np.array([1.0, 0.0, 0.0]),
        phase: str = "finite_burn",
        rtol: float = 1e-11,
        atol: float = 1e-11,
        dense_step_s: float = 30.0,
        method: str = "DOP853",
        dry_mass_kg: float = 0.0,
    ) -> PropagationSegment:
        """Propagate 7D state [r, v, m] under constant-thrust finite burn with real attitude law."""
        if burn_sec <= 1e-3:
            return PropagationSegment(
                phase=phase,
                jd_tdb=np.array([jd0_tdb], dtype=float),
                r_km=np.asarray(r0_km, dtype=float).reshape(1, 3),
                v_kms=np.asarray(v0_kms, dtype=float).reshape(1, 3),
                mass_kg=np.array([mass0_kg], dtype=float),
            )

        u_dir = np.asarray(dir_vec, dtype=float)
        u_norm = float(np.linalg.norm(u_dir))
        u_dir = u_dir / u_norm if u_norm > 1e-12 else np.array([1.0, 0.0, 0.0])
        mdot = -thrust_n / (isp_s * 9.80665)  # kg/s
        m_end_pred = mass0_kg + mdot * burn_sec
        min_allowed_mass = max(1.0, float(dry_mass_kg))
        if m_end_pred < min_allowed_mass:
            raise ValueError(
                f"Propellant exhausted in finite burn ({phase}): predicted end mass "
                f"{m_end_pred:.2f} kg < minimum allowed {min_allowed_mass:.2f} kg "
                f"(m0={mass0_kg:.2f} kg, burn_sec={burn_sec:.2f} s, mdot={mdot:.4f} kg/s)"
            )
        y0 = np.concatenate((r0_km, v0_kms, [mass0_kg]))
        law = attitude_law.upper()

        def rhs(t_s: float, y: np.ndarray) -> np.ndarray:
            jd_cur = jd0_tdb + t_s / SECONDS_PER_DAY
            r_cur, v_cur, m_cur = y[:3], y[3:6], max(1.0, float(y[6]))
            acc = self.fm.acceleration(jd_cur, r_cur, v_cur, mass_kg=m_cur)
            if law == "PROGRADE_VNB":
                t_hat = v_cur / float(np.linalg.norm(v_cur))
            elif law == "RETROGRADE_VNB":
                t_hat = -v_cur / float(np.linalg.norm(v_cur))
            elif law == "RETROGRADE_LCI":
                _, vm = self.fm.ephem.moon_geocentric_state(jd_cur)
                v_lci = v_cur - vm
                t_hat = -v_lci / float(np.linalg.norm(v_lci))
            elif law == "PROGRADE_LCI":
                _, vm = self.fm.ephem.moon_geocentric_state(jd_cur)
                v_lci = v_cur - vm
                t_hat = v_lci / float(np.linalg.norm(v_lci))
            elif law == "RETROGRADE_MCI":
                if self.fm.cfg.central_body.lower() == "mars":
                    v_mci = v_cur
                elif self.fm.cfg.central_body.lower() == "sun":
                    _, vm = self.fm.ephem.mars_heliocentric_state(jd_cur)
                    v_mci = v_cur - vm
                else:
                    _, vm = self.fm.ephem.mars_geocentric_state(jd_cur)
                    v_mci = v_cur - vm
                t_hat = -v_mci / float(np.linalg.norm(v_mci))
            elif law == "PROGRADE_MCI":
                if self.fm.cfg.central_body.lower() == "mars":
                    v_mci = v_cur
                elif self.fm.cfg.central_body.lower() == "sun":
                    _, vm = self.fm.ephem.mars_heliocentric_state(jd_cur)
                    v_mci = v_cur - vm
                else:
                    _, vm = self.fm.ephem.mars_geocentric_state(jd_cur)
                    v_mci = v_cur - vm
                t_hat = v_mci / float(np.linalg.norm(v_mci))
            elif law == "VNB_VEC":
                t_hat = vnb_frame(r_cur, v_cur) @ u_dir
            elif law == "INERTIAL_VEC":
                t_hat = u_dir
            else:
                raise ValueError(f"Unsupported finite-burn attitude law: {attitude_law}")
            a_thrust = (thrust_n / m_cur) * 1e-3 * t_hat  # km/s^2
            return np.concatenate((v_cur, acc + a_thrust, [mdot]))

        n_steps = max(3, int(math.ceil(burn_sec / dense_step_s)) + 1)
        t_eval = np.linspace(0.0, burn_sec, n_steps)
        sol = solve_ivp(rhs, (0.0, burn_sec), y0, method=method, t_eval=t_eval, rtol=rtol, atol=atol)
        if not sol.success:
            raise RuntimeError(f"Finite-burn propagation failed ({phase}): {sol.message}")
        y_out = sol.y.T
        return PropagationSegment(
            phase=phase,
            jd_tdb=jd0_tdb + sol.t / SECONDS_PER_DAY,
            r_km=y_out[:, :3],
            v_kms=y_out[:, 3:6],
            mass_kg=y_out[:, 6],
        )

    def execute_centered_lunar_brake(
        self,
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
        phase: str = "finite_burn_loi",
    ) -> tuple[PropagationSegment, ManeuverRecord, PropagationSegment | None]:
        """Execute a center-aligned RETROGRADE_LCI finite burn straddling lunar perilune."""
        rm, vm = self.fm.ephem.moon_geocentric_state(jd_p)
        r_lci = r_p - rm
        v_lci = v_p - vm
        r_m = float(np.linalg.norm(r_lci))
        v_m = float(np.linalg.norm(v_lci))
        v_tgt = math.sqrt(max(0.01, GM_MOON * (2.0 / r_m - 1.0 / a_target_km)))
        is_prograde = v_tgt > v_m
        law = "PROGRADE_LCI" if is_prograde else "RETROGRADE_LCI"
        dv_imp_kms = max(0.001, abs(v_m - v_tgt))

        ve = isp_s * G0_KM_S2
        mdot = thrust_n / (isp_s * 9.80665)
        m_prop0 = mass_kg * (1.0 - math.exp(-dv_imp_kms / ve))
        t_burn0 = max(1.0, m_prop0 / mdot)

        def eval_burn(t_b: float, rtol: float = 1e-7, method: str = "RK45") -> tuple[PropagationSegment, float, np.ndarray, np.ndarray, float]:
            seg_back = self.propagate(
                jd_p, r_p, v_p, -0.5 * t_b, mass_kg=mass_kg, phase="back_ign", rtol=rtol, atol=rtol,
                dense_step_s=max(30.0, t_b / 4.0), method=method, save_dense=False,
            )
            jd_ign = seg_back.final_jd
            r_ign = seg_back.final_r
            v_ign = seg_back.final_v
            seg_burn = self.propagate_finite_burn(
                jd_ign, r_ign, v_ign, mass_kg, thrust_n, isp_s, t_b,
                attitude_law=law, phase=phase, rtol=rtol, atol=rtol,
                dense_step_s=max(15.0, t_b / 30.0), method=method,
                dry_mass_kg=self.fm.sc.dry_mass_kg,
            )
            rm_e, vm_e = self.fm.ephem.moon_geocentric_state(seg_burn.final_jd)
            re_l = seg_burn.final_r - rm_e
            ve_l = seg_burn.final_v - vm_e
            inv_a_post = 2.0 / float(np.linalg.norm(re_l)) - float(np.dot(ve_l, ve_l)) / GM_MOON
            return seg_burn, jd_ign, r_ign, v_ign, inv_a_post

        target_inv_a = 1.0 / a_target_km
        # Fast 1D secant root-finder with RK45 (4-6 evals total, <0.6s)
        max_burn_cap_s = min(5000.0, max(0.5, (mass_kg - self.fm.sc.dry_mass_kg - 1e-6) / mdot))
        t0_b = max(0.5, min(max_burn_cap_s, t_burn0))
        t1_b = max(0.5, min(max_burn_cap_s, t_burn0 * 1.02))
        if abs(t1_b - t0_b) < 1e-6:
            t1_b = max(0.5, t0_b * 0.98)
        f0 = eval_burn(t0_b, rtol=1e-7, method="RK45")[4] - target_inv_a
        f1 = eval_burn(t1_b, rtol=1e-7, method="RK45")[4] - target_inv_a
        t_burn_f = t1_b
        for _ in range(5):
            if abs(f1) < 1e-8 or abs(f1 - f0) < 1e-14:
                break
            t_next = max(0.5, min(max_burn_cap_s, t1_b - f1 * (t1_b - t0_b) / (f1 - f0)))
            f_next = eval_burn(t_next, rtol=1e-7, method="RK45")[4] - target_inv_a
            t0_b, f0 = t1_b, f1
            t1_b, f1 = t_next, f_next
            t_burn_f = t1_b

        seg_burn, jd_ign, r_ign, v_ign, _ = eval_burn(t_burn_f, rtol=1e-11, method="DOP853")
        m_after = seg_burn.final_mass
        dv_actual_ms = isp_s * 9.80665 * math.log(mass_kg / m_after)
        grav_loss_ms = dv_actual_ms - dv_imp_kms * 1000.0

        rec = ManeuverRecord(
            name=name,
            jd_tdb=jd_p,
            epoch_utc=jd_tdb_to_utc_iso(jd_p),
            frame=law,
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

    def execute_centered_perigee_raise(
        self,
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
        phase: str = "finite_burn_perigee",
    ) -> tuple[PropagationSegment, ManeuverRecord, PropagationSegment | None]:
        """Execute a center-aligned PROGRADE_VNB finite burn straddling Earth perigee."""
        r_m = float(np.linalg.norm(r_p))
        v_m = float(np.linalg.norm(v_p))
        v_tgt = math.sqrt(max(0.01, GM_EARTH * max(1e-8, 2.0 / r_m - 1.0 / a_target_km)))
        dv_imp_kms = max(0.001, v_tgt - v_m)

        ve = isp_s * G0_KM_S2
        mdot = thrust_n / (isp_s * 9.80665)
        m_prop0 = mass_kg * (1.0 - math.exp(-dv_imp_kms / ve))
        t_burn0 = max(1.0, m_prop0 / mdot)

        def eval_burn(t_b: float, rtol: float = 1e-7, method: str = "RK45") -> tuple[PropagationSegment, float, np.ndarray, np.ndarray, float]:
            seg_back = self.propagate(
                jd_p, r_p, v_p, -0.5 * t_b, mass_kg=mass_kg, phase="back_ign_e", rtol=rtol, atol=rtol,
                dense_step_s=max(30.0, t_b / 4.0), method=method, save_dense=False,
            )
            jd_ign, r_ign, v_ign = seg_back.final_jd, seg_back.final_r, seg_back.final_v
            seg_burn = self.propagate_finite_burn(
                jd_ign, r_ign, v_ign, mass_kg, thrust_n, isp_s, t_b,
                attitude_law="PROGRADE_VNB", phase=phase, rtol=rtol, atol=rtol,
                dense_step_s=max(15.0, t_b / 30.0), method=method,
                dry_mass_kg=self.fm.sc.dry_mass_kg,
            )
            rf, vf = seg_burn.final_r, seg_burn.final_v
            inv_a_post = 2.0 / float(np.linalg.norm(rf)) - float(np.dot(vf, vf)) / GM_EARTH
            return seg_burn, jd_ign, r_ign, v_ign, inv_a_post

        target_inv_a = 1.0 / a_target_km
        max_burn_cap_s = min(6000.0, max(0.5, (mass_kg - self.fm.sc.dry_mass_kg - 1e-6) / mdot))
        t0_b = max(0.5, min(max_burn_cap_s, t_burn0))
        t1_b = max(0.5, min(max_burn_cap_s, t_burn0 * 1.02))
        if abs(t1_b - t0_b) < 1e-6:
            t1_b = max(0.5, t0_b * 0.98)
        f0 = eval_burn(t0_b, rtol=1e-7, method="RK45")[4] - target_inv_a
        f1 = eval_burn(t1_b, rtol=1e-7, method="RK45")[4] - target_inv_a
        t_burn_f = t1_b
        for _ in range(5):
            if abs(f1) < 1e-9 or abs(f1 - f0) < 1e-15:
                break
            t_next = max(0.5, min(max_burn_cap_s, t1_b - f1 * (t1_b - t0_b) / (f1 - f0)))
            f_next = eval_burn(t_next, rtol=1e-7, method="RK45")[4] - target_inv_a
            t0_b, f0 = t1_b, f1
            t1_b, f1 = t_next, f_next
            t_burn_f = t1_b

        seg_burn, jd_ign, r_ign, v_ign, _ = eval_burn(t_burn_f, rtol=1e-11, method="DOP853")
        m_after = seg_burn.final_mass
        dv_actual_ms = isp_s * 9.80665 * math.log(mass_kg / m_after)
        grav_loss_ms = dv_actual_ms - dv_imp_kms * 1000.0

        rec = ManeuverRecord(
            name=name,
            jd_tdb=jd_p,
            epoch_utc=jd_tdb_to_utc_iso(jd_p),
            frame="PROGRADE_VNB",
            dv_vec_kms=np.array([dv_actual_ms / 1000.0, 0.0, 0.0]),
            dv_mag_ms=dv_actual_ms,
            mass_before_kg=mass_kg,
            mass_after_kg=m_after,
            r_km=r_p.copy(),
            v_before_kms=v_ign.copy(),
            v_after_kms=seg_burn.final_v.copy(),
            engine_name=engine_name,
            thrust_n=thrust_n,
            isp_s=isp_s,
            attitude_law="PROGRADE_VNB",
            ignition_utc=jd_tdb_to_utc_iso(jd_ign),
            cutoff_utc=jd_tdb_to_utc_iso(seg_burn.final_jd),
            burn_duration_s=t_burn_f,
            propellant_used_kg=mass_kg - m_after,
            gravity_loss_ms=grav_loss_ms,
        )
        trimmed_prev = trim_segment_before_epoch(prev_segment, jd_ign, r_ign, v_ign, mass_kg) if prev_segment is not None else None
        return seg_burn, rec, trimmed_prev

    def execute_targeted_finite_burn(
        self,
        name: str,
        jd_center: float,
        r_center: np.ndarray,
        v_center: np.ndarray,
        mass_kg: float,
        dv_vec_kms: np.ndarray,
        frame: str,
        thrust_n: float,
        isp_s: float,
        engine_name: str,
        prev_segment: PropagationSegment | None = None,
        phase: str = "finite_burn_maneuver",
    ) -> tuple[PropagationSegment, ManeuverRecord, PropagationSegment | None]:
        """Convert an inertial/VNB delta-V vector into a centered constant-thrust INERTIAL_VEC finite burn."""
        dv_arr = np.asarray(dv_vec_kms, dtype=float)
        if frame.upper() == "VNB":
            dv_iner = vnb_frame(r_center, v_center) @ dv_arr
        else:
            dv_iner = dv_arr

        dv_mag_kms = float(np.linalg.norm(dv_iner))
        u_iner = dv_iner / dv_mag_kms if dv_mag_kms > 1e-12 else np.array([1.0, 0.0, 0.0])

        ve = isp_s * G0_KM_S2
        mdot = thrust_n / (isp_s * 9.80665)
        m_prop = mass_kg * (1.0 - math.exp(-dv_mag_kms / ve))
        t_burn = m_prop / mdot
        if t_burn <= 1e-3:
            seg_burn = PropagationSegment(
                phase=phase,
                jd_tdb=np.array([jd_center], dtype=float),
                r_km=np.asarray(r_center, dtype=float).reshape(1, 3),
                v_kms=np.asarray(v_center, dtype=float).reshape(1, 3),
                mass_kg=np.array([mass_kg], dtype=float),
            )
            rec = ManeuverRecord(
                name=name,
                jd_tdb=jd_center,
                epoch_utc=jd_tdb_to_utc_iso(jd_center),
                frame="INERTIAL_VEC",
                dv_vec_kms=dv_iner,
                dv_mag_ms=0.0,
                mass_before_kg=mass_kg,
                mass_after_kg=mass_kg,
                r_km=r_center.copy(),
                v_before_kms=v_center.copy(),
                v_after_kms=v_center.copy(),
                engine_name=engine_name,
                thrust_n=thrust_n,
                isp_s=isp_s,
                attitude_law="INERTIAL_VEC",
                ignition_utc=jd_tdb_to_utc_iso(jd_center),
                cutoff_utc=jd_tdb_to_utc_iso(jd_center),
                burn_duration_s=0.0,
                propellant_used_kg=0.0,
                gravity_loss_ms=0.0,
            )
            return seg_burn, rec, prev_segment

        seg_back = self.propagate(
            jd_center, r_center, v_center, -0.5 * t_burn, mass_kg=mass_kg, phase="back_ign_t", rtol=1e-10, atol=1e-10, dense_step_s=max(30.0, t_burn / 4.0)
        )
        jd_ign, r_ign, v_ign = seg_back.final_jd, seg_back.final_r, seg_back.final_v
        seg_burn = self.propagate_finite_burn(
            jd_ign, r_ign, v_ign, mass_kg, thrust_n, isp_s, t_burn,
            attitude_law="INERTIAL_VEC", dir_vec=u_iner, phase=phase,
            dry_mass_kg=self.fm.sc.dry_mass_kg,
            rtol=1e-11, atol=1e-11, dense_step_s=max(10.0, t_burn / 40.0),
        )
        # Open-loop constant-attitude finite burn: compare achieved inertial velocity delta
        # against ideal Tsiolkovsky propellant delta-v (gravity + steering loss estimate).
        m_after = seg_burn.final_mass
        dv_actual_ms = isp_s * 9.80665 * math.log(mass_kg / m_after)
        seg_coast = self.propagate(
            jd_ign, r_ign, v_ign, t_burn, mass_kg=mass_kg, phase="coast_ref", rtol=1e-9, atol=1e-9, dense_step_s=max(30.0, t_burn / 4.0)
        )
        dv_net_ms = float(np.linalg.norm(seg_burn.final_v - seg_coast.final_v)) * 1000.0
        grav_loss_ms = max(0.0, dv_actual_ms - dv_net_ms)

        rec = ManeuverRecord(
            name=name,
            jd_tdb=jd_center,
            epoch_utc=jd_tdb_to_utc_iso(jd_center),
            frame="INERTIAL_VEC",
            dv_vec_kms=dv_iner,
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
            gravity_loss_ms=grav_loss_ms,
        )
        trimmed_prev = trim_segment_before_epoch(prev_segment, jd_ign, r_ign, v_ign, mass_kg) if prev_segment is not None else None
        return seg_burn, rec, trimmed_prev

    def execute_centered_mars_brake(
        self,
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
        max_burn_s: float = 5000.0,
    ) -> tuple[PropagationSegment, ManeuverRecord, PropagationSegment | None]:
        """Execute a center-aligned RETROGRADE/PROGRADE_MCI finite burn straddling Mars periareion/apoareion."""
        r_m = float(np.linalg.norm(r_p))
        v_m = float(np.linalg.norm(v_p))
        v_tgt = math.sqrt(max(0.01, GM_MARS * max(1e-9, 2.0 / r_m - 1.0 / a_target_km)))
        is_prograde = v_tgt > v_m
        law = "PROGRADE_MCI" if is_prograde else "RETROGRADE_MCI"
        dv_imp_kms = max(0.001, abs(v_m - v_tgt))

        ve = isp_s * G0_KM_S2
        mdot = thrust_n / (isp_s * 9.80665)
        m_prop0 = mass_kg * (1.0 - math.exp(-dv_imp_kms / ve))
        t_burn0 = max(1.0, m_prop0 / mdot)

        def eval_burn(t_b: float, rtol: float = 1e-8, method: str = "RK45") -> tuple[PropagationSegment, float, np.ndarray, np.ndarray, float]:
            seg_back = self.propagate(
                jd_p, r_p, v_p, -0.5 * t_b, mass_kg=mass_kg, phase="back_ign_m", rtol=rtol, atol=rtol,
                dense_step_s=max(30.0, t_b / 4.0), method=method, save_dense=False,
            )
            jd_ign, r_ign, v_ign = seg_back.final_jd, seg_back.final_r, seg_back.final_v
            seg_burn = self.propagate_finite_burn(
                jd_ign, r_ign, v_ign, mass_kg, thrust_n, isp_s, t_b,
                attitude_law=law, phase=phase,
                dry_mass_kg=self.fm.sc.dry_mass_kg,
                rtol=rtol, atol=rtol,
                dense_step_s=max(10.0, t_b / 40.0), method=method,
            )
            re, ve_v = seg_burn.final_r, seg_burn.final_v
            inv_a_post = 2.0 / float(np.linalg.norm(re)) - float(np.dot(ve_v, ve_v)) / GM_MARS
            return seg_burn, jd_ign, r_ign, v_ign, inv_a_post

        target_inv_a = 1.0 / a_target_km
        max_burn_cap_s = min(max_burn_s, max(0.5, (mass_kg - self.fm.sc.dry_mass_kg - 1e-6) / mdot))
        t0_b = max(0.5, min(max_burn_cap_s, t_burn0))
        t1_b = max(0.5, min(max_burn_cap_s, t_burn0 * 1.02))
        if abs(t1_b - t0_b) < 1e-6:
            t1_b = max(0.5, t0_b * 0.98)
        f0 = eval_burn(t0_b, rtol=1e-8, method="RK45")[4] - target_inv_a
        f1 = eval_burn(t1_b, rtol=1e-8, method="RK45")[4] - target_inv_a
        t_burn_f = t1_b
        for _ in range(7):
            if abs(f1) < 1e-10 or abs(f1 - f0) < 1e-15:
                break
            t_next = max(0.5, min(max_burn_cap_s, t1_b - f1 * (t1_b - t0_b) / (f1 - f0)))
            f_next = eval_burn(t_next, rtol=1e-8, method="RK45")[4] - target_inv_a
            t0_b, f0 = t1_b, f1
            t1_b, f1 = t_next, f_next
            t_burn_f = t1_b

        seg_burn, jd_ign, r_ign, v_ign, _ = eval_burn(t_burn_f, rtol=1e-11, method="DOP853")
        m_after = seg_burn.final_mass
        dv_actual_ms = isp_s * 9.80665 * math.log(mass_kg / m_after)
        grav_loss_ms = dv_actual_ms - dv_imp_kms * 1000.0

        rec = ManeuverRecord(
            name=name,
            jd_tdb=jd_p,
            epoch_utc=jd_tdb_to_utc_iso(jd_p),
            frame=law,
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


def export_trajectory_csv(
    segments: list[PropagationSegment],
    fm: HPOPForceModel,
    out_path: str | pathlib.Path,
    max_points_per_phase: int | None = None,
) -> None:
    """Export multi-segment trajectory to CSV with EME2000, LCI, and Synodic states."""
    path = pathlib.Path(out_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    header = (
        "epoch_utc,jd_tdb,phase,mass_kg,"
        "x_eme2000_km,y_eme2000_km,z_eme2000_km,vx_eme2000_kms,vy_eme2000_kms,vz_eme2000_kms,"
        "x_lci_km,y_lci_km,z_lci_km,vx_lci_kms,vy_lci_kms,vz_lci_kms,"
        "x_synodic_km,y_synodic_km,z_synodic_km,r_earth_km,r_moon_km\n"
    )
    last_jd: float | None = None
    with open(path, "w", encoding="utf-8") as f:
        f.write(header)
        for seg_idx, seg in enumerate(segments):
            start_i = 0 if seg_idx == 0 else 1
            n_pts = len(seg.jd_tdb)
            if max_points_per_phase is not None and (n_pts - start_i) > max_points_per_phase and "burn" not in seg.phase.lower():
                idxs = np.unique(np.linspace(start_i, n_pts - 1, max_points_per_phase, dtype=int))
            else:
                idxs = range(start_i, n_pts)
            for i in idxs:
                jd = float(seg.jd_tdb[i])
                if last_jd is not None and jd <= last_jd + 1e-12:
                    continue
                last_jd = jd
                r = seg.r_km[i]
                v = seg.v_kms[i]
                m = float(seg.mass_kg[i])
                rm, vm = fm.ephem.moon_geocentric_state(jd)
                rlci = r - rm
                vlci = v - vm
                rsyn = eme2000_to_synodic(r, rm, vm, center="earth")
                utc = jd_tdb_to_utc_iso(jd)
                re_mag = float(np.linalg.norm(r))
                rm_mag = float(np.linalg.norm(rlci))
                f.write(
                    f"{utc},{jd:.9f},{seg.phase},{m:.3f},"
                    f"{r[0]:.6f},{r[1]:.6f},{r[2]:.6f},{v[0]:.9f},{v[1]:.9f},{v[2]:.9f},"
                    f"{rlci[0]:.6f},{rlci[1]:.6f},{rlci[2]:.6f},{vlci[0]:.9f},{vlci[1]:.9f},{vlci[2]:.9f},"
                    f"{rsyn[0]:.6f},{rsyn[1]:.6f},{rsyn[2]:.6f},{re_mag:.6f},{rm_mag:.6f}\n"
                )


def export_mars_trajectory_csv(
    segments: list[tuple[PropagationSegment, str]],
    fm: HPOPForceModel,
    out_path: str | pathlib.Path,
    max_points_per_phase: int | None = None,
) -> None:
    """Export multi-frame interplanetary/Mars trajectory to CSV.

    Each entry in `segments` is `(segment, native_frame)` where `native_frame` is
    one of `"earth"`, `"sun"`, or `"mars"`. Every exported row contains exact
    EME2000 (geocentric), Heliocentric ICRF, and Mars-centered ICRF (MCI) states.
    """
    path = pathlib.Path(out_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    header = (
        "epoch_utc,jd_tdb,phase,mass_kg,"
        "x_eme2000_km,y_eme2000_km,z_eme2000_km,vx_eme2000_kms,vy_eme2000_kms,vz_eme2000_kms,"
        "x_helio_km,y_helio_km,z_helio_km,vx_helio_kms,vy_helio_kms,vz_helio_kms,"
        "x_mci_km,y_mci_km,z_mci_km,vx_mci_kms,vy_mci_kms,vz_mci_kms,"
        "r_sun_km,r_earth_km,r_moon_km,r_mars_km\n"
    )
    ephem = fm.ephem
    with open(path, "w", encoding="utf-8") as f:
        f.write(header)
        last_jd = -1e18
        for seg_idx, (seg, native_frame) in enumerate(segments):
            nf = native_frame.lower()
            start_i = 0 if seg_idx == 0 else 1
            n_pts = len(seg.jd_tdb)
            if (
                max_points_per_phase is not None
                and (n_pts - start_i) > max_points_per_phase
                and "burn" not in seg.phase.lower()
            ):
                if nf == "mars":
                    # Angular-rate-aware thinning around Mars so periareion arcs never suffer chord clipping
                    keep_list = [start_i]
                    last_r = seg.r_km[start_i]
                    last_rn = max(1e-9, float(np.linalg.norm(last_r)))
                    # Compute total angular sweep to pick a smooth angular step budget
                    r_sub = seg.r_km[start_i:]
                    rn_sub = np.maximum(1e-9, np.linalg.norm(r_sub, axis=1))
                    dots = np.sum(r_sub[:-1] * r_sub[1:], axis=1) / (rn_sub[:-1] * rn_sub[1:])
                    dth_all = np.arccos(np.clip(dots, -1.0, 1.0))
                    total_ang = float(np.sum(dth_all))
                    target_ang = min(math.radians(12.0), max(math.radians(3.0), total_ang / max(1, max_points_per_phase - 2)))
                    acc_ang = 0.0
                    for idx_i in range(start_i + 1, n_pts - 1):
                        cur_r = seg.r_km[idx_i]
                        cur_rn = max(1e-9, float(np.linalg.norm(cur_r)))
                        c_val = float(np.dot(last_r, cur_r) / (last_rn * cur_rn))
                        acc_ang = math.acos(max(-1.0, min(1.0, c_val)))
                        if acc_ang >= target_ang:
                            keep_list.append(idx_i)
                            last_r, last_rn = cur_r, cur_rn
                    if keep_list[-1] != n_pts - 1:
                        keep_list.append(n_pts - 1)
                    idxs = keep_list
                else:
                    idxs = np.unique(np.linspace(start_i, n_pts - 1, max_points_per_phase, dtype=int))
            else:
                idxs = range(start_i, n_pts)
            for i in idxs:
                jd = float(seg.jd_tdb[i])
                if jd <= last_jd + 1e-11:
                    continue
                last_jd = jd
                r = seg.r_km[i]
                v = seg.v_kms[i]
                m = float(seg.mass_kg[i])

                re_h, ve_h = ephem.earth_heliocentric_state(jd)
                rm_h, vm_h = ephem.mars_heliocentric_state(jd)
                if nf == "sun":
                    r_helio, v_helio = r, v
                elif nf == "mars":
                    r_helio, v_helio = r + rm_h, v + vm_h
                elif nf == "earth":
                    r_helio, v_helio = r + re_h, v + ve_h
                else:
                    raise ValueError(f"Unsupported native_frame {native_frame!r} for Mars trajectory CSV")

                r_eme, v_eme = r_helio - re_h, v_helio - ve_h
                r_mci, v_mci = r_helio - rm_h, v_helio - vm_h
                r_moon_eme = ephem.moon_geocentric_pos(jd)

                utc = jd_tdb_to_utc_iso(jd)
                r_sun_mag = float(np.linalg.norm(r_helio))
                r_earth_mag = float(np.linalg.norm(r_eme))
                r_moon_mag = float(np.linalg.norm(r_eme - r_moon_eme))
                r_mars_mag = float(np.linalg.norm(r_mci))
                f.write(
                    f"{utc},{jd:.9f},{seg.phase},{m:.3f},"
                    f"{r_eme[0]:.6f},{r_eme[1]:.6f},{r_eme[2]:.6f},{v_eme[0]:.9f},{v_eme[1]:.9f},{v_eme[2]:.9f},"
                    f"{r_helio[0]:.6f},{r_helio[1]:.6f},{r_helio[2]:.6f},{v_helio[0]:.9f},{v_helio[1]:.9f},{v_helio[2]:.9f},"
                    f"{r_mci[0]:.6f},{r_mci[1]:.6f},{r_mci[2]:.6f},{v_mci[0]:.9f},{v_mci[1]:.9f},{v_mci[2]:.9f},"
                    f"{r_sun_mag:.6f},{r_earth_mag:.6f},{r_moon_mag:.6f},{r_mars_mag:.6f}\n"
                )


def export_outer_planet_trajectory_csv(
    segments: list[tuple[PropagationSegment, str]],
    fm: HPOPForceModel,
    out_path: str | pathlib.Path,
    max_points_per_phase: int | None = 2500,
) -> None:
    """Export outer-planet / interstellar trajectory CSV with EME2000, Heliocentric ICRF, and giant-planet ranges."""
    path = pathlib.Path(out_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    header = (
        "epoch_utc,jd_tdb,phase,mass_kg,"
        "x_eme2000_km,y_eme2000_km,z_eme2000_km,vx_eme2000_kms,vy_eme2000_kms,vz_eme2000_kms,"
        "x_helio_km,y_helio_km,z_helio_km,vx_helio_kms,vy_helio_kms,vz_helio_kms,"
        "r_sun_km,r_earth_km,r_moon_km,r_jupiter_km,r_saturn_km,r_uranus_km,r_neptune_km\n"
    )
    ephem = fm.ephem
    with open(path, "w", encoding="utf-8") as f:
        f.write(header)
        last_jd = -1e18
        for seg_idx, (seg, native_frame) in enumerate(segments):
            nf = native_frame.lower()
            start_i = 0 if seg_idx == 0 else 1
            n_pts = len(seg.jd_tdb)
            if (
                max_points_per_phase is not None
                and (n_pts - start_i) > max_points_per_phase
                and "burn" not in seg.phase.lower()
            ):
                idxs = np.unique(np.linspace(start_i, n_pts - 1, max_points_per_phase, dtype=int))
            else:
                idxs = range(start_i, n_pts)
            for i in idxs:
                jd = float(seg.jd_tdb[i])
                if jd <= last_jd + 1e-11:
                    continue
                last_jd = jd
                r = seg.r_km[i]
                v = seg.v_kms[i]
                m = float(seg.mass_kg[i])

                re_h, ve_h = ephem.earth_heliocentric_state(jd)
                if nf == "sun":
                    r_helio, v_helio = r, v
                elif nf == "earth":
                    r_helio, v_helio = r + re_h, v + ve_h
                else:
                    raise ValueError(f"Unsupported native_frame {native_frame!r} for outer-planet trajectory CSV")

                r_eme, v_eme = r_helio - re_h, v_helio - ve_h
                bodies = ephem.all_perturbing_positions_heliocentric(jd)
                r_moon_h = bodies["moon"]
                r_sun_mag = float(np.linalg.norm(r_helio))
                r_earth_mag = float(np.linalg.norm(r_eme))
                r_moon_mag = float(np.linalg.norm(r_helio - r_moon_h))
                r_jup_mag = float(np.linalg.norm(r_helio - bodies["jupiter"]))
                r_sat_mag = float(np.linalg.norm(r_helio - bodies["saturn"]))
                r_ura_mag = float(np.linalg.norm(r_helio - bodies["uranus"]))
                r_nep_mag = float(np.linalg.norm(r_helio - bodies["neptune"]))
                utc = jd_tdb_to_utc_iso(jd)
                f.write(
                    f"{utc},{jd:.9f},{seg.phase},{m:.3f},"
                    f"{r_eme[0]:.6f},{r_eme[1]:.6f},{r_eme[2]:.6f},{v_eme[0]:.9f},{v_eme[1]:.9f},{v_eme[2]:.9f},"
                    f"{r_helio[0]:.6f},{r_helio[1]:.6f},{r_helio[2]:.6f},{v_helio[0]:.9f},{v_helio[1]:.9f},{v_helio[2]:.9f},"
                    f"{r_sun_mag:.6f},{r_earth_mag:.6f},{r_moon_mag:.6f},"
                    f"{r_jup_mag:.6f},{r_sat_mag:.6f},{r_ura_mag:.6f},{r_nep_mag:.6f}\n"
                )


def export_inner_planet_trajectory_csv(
    segments: list[tuple[PropagationSegment, str]],
    fm: HPOPForceModel,
    out_path: str | pathlib.Path,
    target_body: str = "venus",
    max_points_per_phase: int | None = 2500,
) -> None:
    """Export inner-planet (Mercury/Venus) trajectory CSV with EME2000, Heliocentric ICRF, and target-centered state."""
    target = target_body.lower()
    if target not in ("mercury", "venus"):
        raise ValueError(f"Unsupported inner-planet target_body: {target_body}")
    path = pathlib.Path(out_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    header = (
        "epoch_utc,jd_tdb,phase,mass_kg,"
        "x_eme2000_km,y_eme2000_km,z_eme2000_km,vx_eme2000_kms,vy_eme2000_kms,vz_eme2000_kms,"
        "x_helio_km,y_helio_km,z_helio_km,vx_helio_kms,vy_helio_kms,vz_helio_kms,"
        "x_target_km,y_target_km,z_target_km,vx_target_kms,vy_target_kms,vz_target_kms,"
        "r_sun_km,r_earth_km,r_moon_km,r_mercury_km,r_venus_km,r_mars_km\n"
    )
    ephem = fm.ephem
    with open(path, "w", encoding="utf-8") as f:
        f.write(header)
        last_jd = -1e18
        for seg_idx, (seg, native_frame) in enumerate(segments):
            nf = native_frame.lower()
            start_i = 0 if seg_idx == 0 else 1
            n_pts = len(seg.jd_tdb)
            if (
                max_points_per_phase is not None
                and (n_pts - start_i) > max_points_per_phase
                and "burn" not in seg.phase.lower()
            ):
                idxs = np.unique(np.linspace(start_i, n_pts - 1, max_points_per_phase, dtype=int))
            else:
                idxs = range(start_i, n_pts)
            for i in idxs:
                jd = float(seg.jd_tdb[i])
                if jd <= last_jd + 1e-11:
                    continue
                last_jd = jd
                r = seg.r_km[i]
                v = seg.v_kms[i]
                m = float(seg.mass_kg[i])

                re_h, ve_h = ephem.earth_heliocentric_state(jd)
                rme_h, vme_h = ephem.mercury_heliocentric_state(jd)
                rve_h, vve_h = ephem.venus_heliocentric_state(jd)
                if nf == "sun":
                    r_helio, v_helio = r, v
                elif nf == "earth":
                    r_helio, v_helio = r + re_h, v + ve_h
                elif nf == "mercury":
                    r_helio, v_helio = r + rme_h, v + vme_h
                elif nf == "venus":
                    r_helio, v_helio = r + rve_h, v + vve_h
                else:
                    raise ValueError(f"Unsupported native_frame in inner-planet export: {native_frame}")

                r_eme, v_eme = r_helio - re_h, v_helio - ve_h
                if target == "mercury":
                    r_tgt, v_tgt = r_helio - rme_h, v_helio - vme_h
                else:
                    r_tgt, v_tgt = r_helio - rve_h, v_helio - vve_h

                bodies = ephem.all_perturbing_positions_heliocentric(jd)
                r_sun_mag = float(np.linalg.norm(r_helio))
                r_earth_mag = float(np.linalg.norm(r_eme))
                r_moon_mag = float(np.linalg.norm(r_helio - bodies["moon"]))
                r_merc_mag = float(np.linalg.norm(r_helio - rme_h))
                r_venus_mag = float(np.linalg.norm(r_helio - rve_h))
                r_mars_mag = float(np.linalg.norm(r_helio - bodies["mars"]))
                utc = jd_tdb_to_utc_iso(jd)
                f.write(
                    f"{utc},{jd:.9f},{seg.phase},{m:.3f},"
                    f"{r_eme[0]:.6f},{r_eme[1]:.6f},{r_eme[2]:.6f},{v_eme[0]:.9f},{v_eme[1]:.9f},{v_eme[2]:.9f},"
                    f"{r_helio[0]:.6f},{r_helio[1]:.6f},{r_helio[2]:.6f},{v_helio[0]:.9f},{v_helio[1]:.9f},{v_helio[2]:.9f},"
                    f"{r_tgt[0]:.6f},{r_tgt[1]:.6f},{r_tgt[2]:.6f},{v_tgt[0]:.9f},{v_tgt[1]:.9f},{v_tgt[2]:.9f},"
                    f"{r_sun_mag:.6f},{r_earth_mag:.6f},{r_moon_mag:.6f},"
                    f"{r_merc_mag:.6f},{r_venus_mag:.6f},{r_mars_mag:.6f}\n"
                )


def _body_helio_state(
    ephem: DE440Ephemeris, body: str, jd: float
) -> tuple[np.ndarray, np.ndarray]:
    b = body.lower()
    if b == "sun":
        z = np.zeros(3, dtype=float)
        return z, z
    if b == "earth":
        return ephem.earth_heliocentric_state(jd)
    if b == "mercury":
        return ephem.mercury_heliocentric_state(jd)
    if b == "venus":
        return ephem.venus_heliocentric_state(jd)
    if b == "mars":
        return ephem.mars_heliocentric_state(jd)
    if b == "jupiter":
        return ephem.jupiter_heliocentric_state(jd)
    if b == "saturn":
        return ephem.saturn_heliocentric_state(jd)
    if b == "uranus":
        return ephem.uranus_heliocentric_state(jd)
    if b == "neptune":
        return ephem.neptune_heliocentric_state(jd)
    if b == "pluto":
        return ephem.pluto_heliocentric_state(jd)
    raise ValueError(f"Unsupported frame center body for transform_segments_to_frame: {body!r}")


def transform_segments_to_frame(
    segments: list[tuple[PropagationSegment, str]],
    ephem: DE440Ephemeris,
    target_frame: str = "sun",
) -> list[PropagationSegment]:
    """Convert multi-frame ``(PropagationSegment, native_frame)`` list into a single target ICRF frame.

    Preserves every arc without silently dropping segments integrated in a different
    central-body frame (e.g. Earth departure, planetary capture, or heliocentric cruise).
    """
    tf = target_frame.lower()
    out: list[PropagationSegment] = []
    for seg, native_frame in segments:
        nf = native_frame.lower()
        if nf == tf:
            out.append(seg)
            continue
        n = len(seg.jd_tdb)
        r_new = np.empty_like(seg.r_km, dtype=float)
        v_new = np.empty_like(seg.v_kms, dtype=float)
        for i in range(n):
            jd = float(seg.jd_tdb[i])
            r_src, v_src = _body_helio_state(ephem, nf, jd)
            r_dst, v_dst = _body_helio_state(ephem, tf, jd)
            r_new[i] = seg.r_km[i] + r_src - r_dst
            v_new[i] = seg.v_kms[i] + v_src - v_dst
        out.append(
            PropagationSegment(
                phase=seg.phase,
                jd_tdb=seg.jd_tdb.copy(),
                r_km=r_new,
                v_kms=v_new,
                mass_kg=seg.mass_kg.copy(),
                t_events=list(seg.t_events),
                y_events=list(seg.y_events),
            )
        )
    return out


def export_ccsds_oem(
    segments: list[PropagationSegment],
    out_path: str | pathlib.Path,
    object_name: str,
    object_id: str,
    center_name: str = "EARTH",
) -> None:
    """Export trajectory in CCSDS OEM v2.0 format (ICRF/EME2000, UTC).

    Automatically splits into separate META_START..META_STOP ephemeris blocks across
    impulsive maneuvers, finite-thrust burns, or epoch gaps so Lagrange interpolation
    never bridges a dynamic discontinuity (CCSDS 502.0-B-2).
    """
    path = pathlib.Path(out_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    valid_segs = [s for s in segments if len(s.jd_tdb) > 0]
    if not valid_segs:
        raise ValueError("export_ccsds_oem requires at least one non-empty segment")

    def _is_powered(seg: PropagationSegment) -> bool:
        return bool(len(seg.mass_kg) >= 2 and (float(seg.mass_kg[0]) - float(seg.mass_kg[-1])) > 1e-6)

    # Group contiguous smooth segments into CCSDS OEM ephemeris blocks
    blocks: list[list[PropagationSegment]] = [[valid_segs[0]]]
    for seg in valid_segs[1:]:
        prev = blocks[-1][-1]
        dv_jump = float(np.linalg.norm(seg.v_kms[0] - prev.v_kms[-1]))
        dr_jump = float(np.linalg.norm(seg.r_km[0] - prev.r_km[-1]))
        dt_raw = float(seg.jd_tdb[0]) - float(prev.jd_tdb[-1])
        dt_gap = abs(dt_raw)
        if (
            dv_jump > 1e-4
            or dr_jump > 1e-3
            or dt_gap > 1e-6
            or dt_raw < -1e-12
            or _is_powered(seg)
            or _is_powered(prev)
        ):
            blocks.append([seg])
        else:
            blocks[-1].append(seg)

    creation = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%S.000Z")
    lines = [
        "CCSDS_OEM_VERS = 2.0",
        f"CREATION_DATE = {creation}",
        "ORIGINATOR = ASTRAEA-HPOP-PYTHON",
        "",
    ]

    for blk in blocks:
        pts: list[tuple[float, np.ndarray, np.ndarray]] = []
        for seg_idx, seg in enumerate(blk):
            start_i = 0 if seg_idx == 0 else 1
            for i in range(start_i, len(seg.jd_tdb)):
                pts.append((float(seg.jd_tdb[i]), seg.r_km[i], seg.v_kms[i]))
        if not pts:
            continue
        t_start = jd_tdb_to_utc_iso(pts[0][0])
        t_stop = jd_tdb_to_utc_iso(pts[-1][0])
        lines.extend([
            "META_START",
            f"OBJECT_NAME = {object_name}",
            f"OBJECT_ID = {object_id}",
            f"CENTER_NAME = {center_name}",
            "REF_FRAME = EME2000",
            "TIME_SYSTEM = UTC",
            f"START_TIME = {t_start}",
            f"STOP_TIME = {t_stop}",
        ])
        if len(pts) >= 2:
            deg = min(5, len(pts) - 1)
            lines.extend([
                "INTERPOLATION = LAGRANGE",
                f"INTERPOLATION_DEGREE = {deg}",
            ])
        lines.extend(["META_STOP", ""])
        for jd_val, r, v in pts:
            utc = jd_tdb_to_utc_iso(jd_val)
            lines.append(
                f"{utc} {r[0]:.6f} {r[1]:.6f} {r[2]:.6f} {v[0]:.9f} {v[1]:.9f} {v[2]:.9f}"
            )
        lines.append("")

    path.write_text("\n".join(lines).rstrip() + "\n", encoding="utf-8")
