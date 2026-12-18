"""US Modern Lunar Missions full-lifecycle HPOP reconstructions:
  1. Clementine (DSPSE, 1994) — 2-loop Earth phasing + 5h elliptical polar mapping + LOD
  2. Lunar Prospector (1998) — Direct 105h transfer + 3-burn LOI + 100/40/30 km polar + South-Pole impact
  3. GRAIL (Ebb & Flow, 2011) — Sun-Earth L1 WSB BLT + Twin 11.5h->55km->23km polar formation + North-Pole impact
  4. LADEE (2013) — 3.5-rev phasing loops + 3-burn retrograde LOI + 235x250km -> 20x60km + Far-Side impact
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
from .missions import MissionResult
from .propagator import (
    HPOPPropagator,
    ManeuverRecord,
    PropagationSegment,
    SpacecraftBranch,
    make_impact_events,
    trim_segment_before_epoch,
)
from .targeting import (
    _make_fast_propagator,
    propagate_to_perilune,
    shoot_direct_lunar_arrival,
)
from .time_frames import eme2000_to_synodic, jd_tdb_to_utc_iso, moon_rotation_matrix, utc_to_jd_tdb, vnb_frame


# ---------------------------------------------------------------------------
# Engineering Specifications
# ---------------------------------------------------------------------------

CLEMENTINE_SC = SpacecraftConfig(
    mass_kg=424.0,
    dry_mass_kg=227.0,
    area_m2=2.5,
    cr=1.3,
    cd=2.2,
    isp_s=308.0,
    main_thrust_n=489.0,
    tcm_thrust_n=44.4,
    tcm_isp_s=220.0,
    engine_name="Aerojet 489 N Bipropellant (N2O4/MMH)",
)

LUNAR_PROSPECTOR_SC = SpacecraftConfig(
    mass_kg=296.4,
    dry_mass_kg=158.7,
    area_m2=2.0,
    cr=1.3,
    cd=2.2,
    isp_s=220.0,
    main_thrust_n=44.0,
    tcm_thrust_n=22.0,
    tcm_isp_s=220.0,
    engine_name="LP 2x22 N Axial Hydrazine Thrusters (44 N)",
)

GRAIL_SC = SpacecraftConfig(
    mass_kg=307.0,
    dry_mass_kg=202.0,
    area_m2=3.5,
    cr=1.3,
    cd=2.2,
    isp_s=225.0,
    main_thrust_n=22.0,
    tcm_thrust_n=22.0,
    tcm_isp_s=225.0,
    engine_name="GRAIL 22 N Hydrazine Main Thruster (MR-106L)",
)

LADEE_SC = SpacecraftConfig(
    mass_kg=383.0,
    dry_mass_kg=248.2,
    area_m2=4.2,
    cr=1.3,
    cd=2.2,
    isp_s=315.0,
    main_thrust_n=455.0,
    tcm_thrust_n=44.0,
    tcm_isp_s=285.0,
    engine_name="LADEE 455 N OCS Bipropellant Engine",
)


# ---------------------------------------------------------------------------
# Shared Finite-Burn, Apsis, Surface-Impact & Plotting Helpers
# ---------------------------------------------------------------------------

def _tsiolkovsky_burn_sec(dv_kms: float, mass_kg: float, thrust_n: float, isp_s: float) -> float:
    if dv_kms <= 1e-8 or thrust_n <= 0.0:
        return 0.0
    ve_kms = isp_s * G0_KM_S2
    mdot = thrust_n / (isp_s * 9.80665)
    dm = mass_kg * (1.0 - math.exp(-dv_kms / ve_kms))
    return float(dm / mdot)


def _build_maneuver_record(
    name: str,
    seg_burn: PropagationSegment,
    dv_vec_kms: np.ndarray,
    dv_mag_ms: float,
    thrust_n: float,
    isp_s: float,
    engine_name: str,
    attitude_law: str,
    frame: str = "EME2000",
) -> ManeuverRecord:
    jd_ig = float(seg_burn.jd_tdb[0])
    jd_co = float(seg_burn.jd_tdb[-1])
    jd_mid = 0.5 * (jd_ig + jd_co)
    m0 = float(seg_burn.mass_kg[0])
    m1 = float(seg_burn.mass_kg[-1])
    burn_s = max(0.0, (jd_co - jd_ig) * SECONDS_PER_DAY)
    return ManeuverRecord(
        name=name,
        jd_tdb=jd_mid,
        epoch_utc=jd_tdb_to_utc_iso(jd_mid),
        frame=frame,
        dv_vec_kms=np.asarray(dv_vec_kms, dtype=float),
        dv_mag_ms=float(dv_mag_ms),
        mass_before_kg=m0,
        mass_after_kg=m1,
        r_km=seg_burn.r_km[0].copy(),
        v_before_kms=seg_burn.v_kms[0].copy(),
        v_after_kms=seg_burn.v_kms[-1].copy(),
        engine_name=engine_name,
        thrust_n=float(thrust_n),
        isp_s=float(isp_s),
        attitude_law=attitude_law,
        ignition_utc=jd_tdb_to_utc_iso(jd_ig),
        cutoff_utc=jd_tdb_to_utc_iso(jd_co),
        burn_duration_s=burn_s,
        propellant_used_kg=max(0.0, m0 - m1),
    )


def _propagate_to_lunar_apsis(
    prop: HPOPPropagator,
    jd0: float,
    r0: np.ndarray,
    v0: np.ndarray,
    mass_kg: float,
    target_apsis: str = "perilune",
    min_wait_s: float = 1800.0,
    max_wait_s: float = 2.0 * SECONDS_PER_DAY,
    phase: str = "lunar_coast",
    rtol: float = 1e-10,
    atol: float = 1e-10,
    dense_step_s: float = 300.0,
    method: str = "DOP853",
    save_dense: bool = True,
) -> PropagationSegment:
    direction = 1.0 if target_apsis == "perilune" else -1.0
    seg_wait = prop.propagate(
        jd0, r0, v0, min_wait_s,
        mass_kg=mass_kg, phase=phase,
        rtol=rtol, atol=atol, dense_step_s=dense_step_s,
        method=method, save_dense=save_dense,
    )
    jd1 = seg_wait.final_jd

    def apsis_event(t_s: float, y: np.ndarray) -> float:
        rm, vm = prop.fm.ephem.moon_geocentric_state(jd1 + t_s / SECONDS_PER_DAY)
        return float(np.dot(y[:3] - rm, y[3:6] - vm))

    apsis_event.terminal = True
    apsis_event.direction = direction

    rem_s = max(max_wait_s - min_wait_s, 14400.0)
    seg_find = prop.propagate(
        jd1, seg_wait.final_r, seg_wait.final_v, rem_s,
        mass_kg=seg_wait.final_mass, phase=phase,
        rtol=rtol, atol=atol, dense_step_s=dense_step_s,
        method=method, events=[apsis_event], save_dense=save_dense,
    )
    return PropagationSegment(
        phase=phase,
        jd_tdb=np.concatenate([seg_wait.jd_tdb, seg_find.jd_tdb[1:]]),
        r_km=np.vstack([seg_wait.r_km, seg_find.r_km[1:]]),
        v_kms=np.vstack([seg_wait.v_kms, seg_find.v_kms[1:]]),
        mass_kg=np.concatenate([seg_wait.mass_kg, seg_find.mass_kg[1:]]),
    )


def _propagate_to_earth_apsis(
    prop: HPOPPropagator,
    jd0: float,
    r0: np.ndarray,
    v0: np.ndarray,
    mass_kg: float,
    target_apsis: str = "perigee",
    min_wait_s: float = 3600.0,
    max_wait_s: float = 15.0 * SECONDS_PER_DAY,
    phase: str = "phasing_loop",
    rtol: float = 1e-10,
    atol: float = 1e-10,
    dense_step_s: float = 1800.0,
    method: str = "DOP853",
    save_dense: bool = True,
) -> PropagationSegment:
    direction = 1.0 if target_apsis == "perigee" else -1.0
    seg_wait = prop.propagate(
        jd0, r0, v0, min_wait_s,
        mass_kg=mass_kg, phase=phase,
        rtol=rtol, atol=atol, dense_step_s=dense_step_s,
        method=method, save_dense=save_dense,
    )
    jd1 = seg_wait.final_jd

    def apsis_event(t_s: float, y: np.ndarray) -> float:
        return float(np.dot(y[:3], y[3:6]))

    apsis_event.terminal = True
    apsis_event.direction = direction

    rem_s = max(max_wait_s - min_wait_s, 14400.0)
    seg_find = prop.propagate(
        jd1, seg_wait.final_r, seg_wait.final_v, rem_s,
        mass_kg=seg_wait.final_mass, phase=phase,
        rtol=rtol, atol=atol, dense_step_s=dense_step_s,
        method=method, events=[apsis_event], save_dense=save_dense,
    )
    return PropagationSegment(
        phase=phase,
        jd_tdb=np.concatenate([seg_wait.jd_tdb, seg_find.jd_tdb[1:]]),
        r_km=np.vstack([seg_wait.r_km, seg_find.r_km[1:]]),
        v_kms=np.vstack([seg_wait.v_kms, seg_find.v_kms[1:]]),
        mass_kg=np.concatenate([seg_wait.mass_kg, seg_find.mass_kg[1:]]),
    )


def _execute_lunar_apsis_burn(
    prop: HPOPPropagator,
    seg_prior: PropagationSegment,
    jd_apsis: float,
    r_apsis: np.ndarray,
    v_apsis: np.ndarray,
    mass_pre: float,
    target_other_alt_km: float,
    thrust_n: float,
    isp_s: float,
    phase: str,
    name: str,
    engine_name: str,
    max_burn_s: float = 5500.0,
) -> tuple[PropagationSegment, PropagationSegment, ManeuverRecord]:
    fast_prop = _make_fast_propagator(prop)
    rm, vm = prop.fm.ephem.moon_geocentric_state(jd_apsis)
    r_lci = r_apsis - rm
    v_lci = v_apsis - vm
    r_mag = float(np.linalg.norm(r_lci))
    v_mag = float(np.linalg.norm(v_lci))

    r_other_target = R_MOON + target_other_alt_km
    a_target = 0.5 * (r_mag + r_other_target)
    v_target = math.sqrt(max(GM_MOON * (2.0 / r_mag - 1.0 / a_target), 1e-6))
    dv_guess = abs(v_target - v_mag)
    is_retro = v_target < v_mag
    law = "RETROGRADE_LCI" if is_retro else "PROGRADE_LCI"

    def eval_burn(p_obj: HPOPPropagator, burn_s: float, rtol: float, method: str) -> float:
        burn_s = max(float(burn_s), 0.1)
        half_s = 0.5 * burn_s
        jd_ig = jd_apsis - half_s / SECONDS_PER_DAY
        sb = p_obj.propagate(
            jd_apsis, r_apsis, v_apsis, -half_s,
            mass_kg=mass_pre, phase="b", rtol=rtol, atol=rtol,
            dense_step_s=max(half_s, 10.0), method=method, save_dense=False,
        )
        sf = p_obj.propagate_finite_burn(
            jd_ig, sb.final_r, sb.final_v, mass_pre,
            thrust_n=thrust_n, isp_s=isp_s, burn_sec=burn_s,
            attitude_law=law, phase=phase,
            rtol=rtol, atol=rtol, dense_step_s=max(burn_s / 6.0, 10.0), method=method,
        )
        rm_f, vm_f = p_obj.fm.ephem.moon_geocentric_state(sf.final_jd)
        r_rel = sf.final_r - rm_f
        v_rel = sf.final_v - vm_f
        coe_f = rv_to_coe(r_rel, v_rel, GM_MOON)
        a_f, e_f = coe_f["a_km"], coe_f["e"]
        if a_f <= 0 or e_f >= 1.0:
            eps_f = 0.5 * float(np.dot(v_rel, v_rel)) - GM_MOON / max(float(np.linalg.norm(r_rel)), 1.0)
            eps_tgt = -GM_MOON / (2.0 * a_target)
            return 1e5 + 1e5 * (eps_f - eps_tgt)
        return 2.0 * (a_f - a_target)

    t_guess = _tsiolkovsky_burn_sec(dv_guess, mass_pre, thrust_n, isp_s)
    t_init = min(max(t_guess, 1.0), max_burn_s - 1.0)
    sol_fast = least_squares(
        lambda x: np.array([eval_burn(fast_prop, x[0], 1e-7, "RK45")]),
        np.array([t_init]),
        bounds=(0.1, max_burn_s),
        diff_step=1e-3, ftol=1e-4, xtol=1e-4, max_nfev=12,
    )
    sol_full = least_squares(
        lambda x: np.array([eval_burn(prop, x[0], 1e-9, "DOP853")]),
        sol_fast.x,
        bounds=(0.1, max_burn_s),
        diff_step=1e-3, ftol=1e-4, xtol=1e-4, max_nfev=8,
    )
    burn_s = float(sol_full.x[0])
    half_s = 0.5 * burn_s
    jd_ig = jd_apsis - half_s / SECONDS_PER_DAY

    sb_full = prop.propagate(
        jd_apsis, r_apsis, v_apsis, -half_s,
        mass_kg=mass_pre, phase="b", rtol=1e-10, atol=1e-10,
        dense_step_s=max(half_s, 10.0), method="DOP853", save_dense=False,
    )
    seg_trimmed = trim_segment_before_epoch(seg_prior, jd_ig, sb_full.final_r, sb_full.final_v, mass_pre)
    seg_burn = prop.propagate_finite_burn(
        jd_ig, sb_full.final_r, sb_full.final_v, mass_pre,
        thrust_n=thrust_n, isp_s=isp_s, burn_sec=burn_s,
        attitude_law=law, phase=phase,
        rtol=1e-10, atol=1e-10, dense_step_s=max(min(burn_s / 20.0, 30.0), 5.0),
        method="DOP853",
    )
    m_post = seg_burn.final_mass
    ve_ms = isp_s * 9.80665
    dv_actual_ms = ve_ms * math.log(mass_pre / max(m_post, 1e-6))
    u_v = v_lci / max(v_mag, 1e-12)
    dv_vec = (-u_v if is_retro else u_v) * (dv_actual_ms / 1000.0)
    rec = _build_maneuver_record(name, seg_burn, dv_vec, dv_actual_ms, thrust_n, isp_s, engine_name, law)
    return seg_trimmed, seg_burn, rec


def _lunar_lat_lon_alt(ephem: DE440Ephemeris, jd: float, r_eme: np.ndarray) -> tuple[float, float, float]:
    rm = ephem.moon_geocentric_pos(jd)
    r_lci = r_eme - rm
    r_bf = moon_rotation_matrix(jd) @ r_lci
    r_mag = float(np.linalg.norm(r_bf))
    lat_deg = math.degrees(math.asin(max(-1.0, min(1.0, float(r_bf[2]) / r_mag))))
    lon_deg = math.degrees(math.atan2(float(r_bf[1]), float(r_bf[0])))
    return lat_deg, lon_deg, r_mag - R_MOON


def _propagate_to_lunar_surface_impact(
    prop: HPOPPropagator,
    jd0: float,
    r0: np.ndarray,
    v0: np.ndarray,
    mass_kg: float,
    max_wait_s: float = 14400.0,
    phase: str = "deorbit_impact",
    dense_step_s: float = 30.0,
) -> PropagationSegment:
    def surface_ev(t_s: float, y: np.ndarray) -> float:
        rm = prop.fm.ephem.moon_geocentric_pos(jd0 + t_s / SECONDS_PER_DAY)
        return float(np.linalg.norm(y[:3] - rm) - R_MOON)

    surface_ev.terminal = True
    surface_ev.direction = -1.0

    return prop.propagate(
        jd0, r0, v0, max_wait_s,
        mass_kg=mass_kg, phase=phase,
        rtol=1e-10, atol=1e-10, dense_step_s=dense_step_s,
        events=[surface_ev], method="DOP853", save_dense=True,
    )


def _lunar_coe(ephem: DE440Ephemeris, jd: float, r: np.ndarray, v: np.ndarray) -> dict[str, float]:
    rm, vm = ephem.moon_geocentric_state(jd)
    coe = rv_to_coe(r - rm, v - vm, GM_MOON)
    coe["hp_km"] = coe["rp_km"] - R_MOON
    coe["ha_km"] = coe["ra_km"] - R_MOON
    coe["period_min"] = coe["period_s"] / 60.0 if math.isfinite(coe["period_s"]) else float("inf")
    return coe


def plot_us_lunar_mission(res: MissionResult, ephem: DE440Ephemeris, out_path: pathlib.Path) -> None:
    fig = plt.figure(figsize=(14, 6), dpi=150)
    ax1 = fig.add_subplot(1, 2, 1)
    ax2 = fig.add_subplot(1, 2, 2)

    all_syn = []
    all_lci = []
    for seg in res.segments:
        pts_syn = np.empty((len(seg.jd_tdb), 3))
        pts_lci = np.empty((len(seg.jd_tdb), 3))
        for i in range(len(seg.jd_tdb)):
            rm, vm = ephem.moon_geocentric_state(float(seg.jd_tdb[i]))
            pts_syn[i] = eme2000_to_synodic(seg.r_km[i], rm, vm, center="earth")
            pts_lci[i] = seg.r_km[i] - rm
        all_syn.append((seg.phase, pts_syn))
        all_lci.append((seg.phase, pts_lci))

    for ph, pts in all_syn:
        is_burn = "burn" in ph.lower() or "loi" in ph.lower() or "lod" in ph.lower()
        ax1.plot(pts[:, 0] / 1e3, pts[:, 1] / 1e3, lw=1.6 if is_burn else 0.9,
                 color="#ef4444" if is_burn else "#2563eb", alpha=0.9 if is_burn else 0.75)

    for br in res.branches:
        for seg in br.segments:
            pts_syn = np.array([
                eme2000_to_synodic(seg.r_km[i], *ephem.moon_geocentric_state(float(seg.jd_tdb[i])), center="earth")
                for i in range(len(seg.jd_tdb))
            ])
            ax1.plot(pts_syn[:, 0] / 1e3, pts_syn[:, 1] / 1e3, lw=0.8, color="#f59e0b", ls="--", alpha=0.75)

    ax1.scatter([0], [0], s=60, color="#1d4ed8", label="Earth", zorder=5)
    ax1.scatter([384.4], [0], s=35, color="#64748b", label="Moon", zorder=5)
    ax1.set_aspect("equal", "box")
    ax1.set_xlabel("Synodic X (10³ km)")
    ax1.set_ylabel("Synodic Y (10³ km)")
    ax1.set_title(f"{res.mission_id} — Earth-Moon Synodic Frame")
    ax1.grid(True, alpha=0.3)
    ax1.legend(loc="best", fontsize=8)

    for ph, pts in all_lci:
        d = np.linalg.norm(pts, axis=1)
        mask = d < 18000.0
        if np.any(mask):
            is_burn = "burn" in ph.lower() or "loi" in ph.lower() or "lod" in ph.lower()
            ax2.plot(pts[mask, 0], pts[mask, 2], lw=1.5 if is_burn else 0.7,
                     color="#ef4444" if is_burn else "#0ea5e9", alpha=0.85 if is_burn else 0.65)
    th = np.linspace(0, 2 * math.pi, 180)
    ax2.fill(R_MOON * np.cos(th), R_MOON * np.sin(th), color="#94a3b8", alpha=0.4, label="Moon")
    ax2.set_aspect("equal", "box")
    ax2.set_xlabel("LCI X (km)")
    ax2.set_ylabel("LCI Z (km)")
    ax2.set_title(f"{res.mission_id} — Selenocentric Orbit (LCI X-Z)")
    ax2.grid(True, alpha=0.3)
    ax2.legend(loc="best", fontsize=8)

    fig.suptitle(f"{res.name_en} ({res.mission_id}) | Unified DE440s HPOP Verification", fontsize=12)
    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 1. Lunar Prospector (1998-001A)
# ---------------------------------------------------------------------------

def run_lunar_prospector_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> MissionResult:
    sc = LUNAR_PROSPECTOR_SC
    fm = HPOPForceModel(ephem, earth_grav, moon_grav, sc, ForceModelConfig(earth_degree=8, moon_degree=8))
    prop = HPOPPropagator(fm)

    launch_utc = "1998-01-07T02:28:44Z"
    jd_tli = utc_to_jd_tdb("1998-01-07T03:20:00Z")

    # Target higher initial arrival perilune (~175 km) to absorb finite-burn gravity loss of 44 N LOI-1 (~30 min)
    shot = shoot_direct_lunar_arrival(
        prop, jd_tli, hp_earth_km=185.0, inc_earth_deg=29.0,
        tof_days=4.30, target_hp_moon_km=175.0, target_inc_moon_deg=90.55,
        mass_kg=sc.mass_kg,
    )
    r0, v0 = shot["r0_km"], shot["v0_kms"]
    m_cur = sc.mass_kg
    segments: list[PropagationSegment] = []
    maneuvers: list[ManeuverRecord] = []

    tcm_dv = shot["tcm_dv_vnb_kms"]
    if float(np.linalg.norm(tcm_dv)) > 1e-4:
        seg_pre_tcm = prop.propagate(
            jd_tli, r0, v0, shot["tcm_dt_s"], mass_kg=m_cur,
            phase="translunar_pre_tcm", rtol=1e-10, atol=1e-10, dense_step_s=1800.0,
        )
        seg_tcm, rec_tcm, seg_pre_trim = prop.execute_targeted_finite_burn(
            "TCM-1", seg_pre_tcm.final_jd, seg_pre_tcm.final_r, seg_pre_tcm.final_v,
            m_cur, tcm_dv, "VNB", sc.tcm_thrust_n, sc.tcm_isp_s,
            "LP 22 N Hydrazine Thruster", prev_segment=seg_pre_tcm, phase="finite_burn_tcm1",
        )
        segments.extend([seg_pre_trim, seg_tcm])
        maneuvers.append(rec_tcm)
        m_cur = seg_tcm.final_mass
        seg_tlc, jd_p, r_p, v_p = propagate_to_perilune(
            prop, seg_tcm.final_jd, seg_tcm.final_r, seg_tcm.final_v, m_cur,
            max_days=5.0, min_days=0.5, rtol=1e-10, atol=1e-10, dense_step_s=1200.0,
        )
    else:
        seg_tlc, jd_p, r_p, v_p = propagate_to_perilune(
            prop, jd_tli, r0, v0, m_cur,
            max_days=6.0, min_days=1.5, rtol=1e-10, atol=1e-10, dense_step_s=1200.0,
        )

    # LOI-1 -> ~11.6 hr polar capture orbit (ha ≈ 7,400 km)
    seg_tlc_trim, seg_loi1, rec_loi1 = _execute_lunar_apsis_burn(
        prop, seg_tlc, jd_p, r_p, v_p, m_cur,
        target_other_alt_km=7400.0, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        phase="finite_burn_loi1", name="LOI-1 (11.6h Capture)", engine_name=sc.engine_name,
    )
    segments.extend([seg_tlc_trim, seg_loi1])
    maneuvers.append(rec_loi1)
    m_cur = seg_loi1.final_mass
    loi1_utc = rec_loi1.ignition_utc
    coe_loi1 = _lunar_coe(ephem, seg_loi1.final_jd, seg_loi1.final_r, seg_loi1.final_v)

    # Coast to apolune of 11.6h orbit and trim perilune to 125 km (absorbs LOI-2/3 finite-burn drop cleanly)
    seg_a1 = _propagate_to_lunar_apsis(
        prop, seg_loi1.final_jd, seg_loi1.final_r, seg_loi1.final_v, m_cur,
        target_apsis="apolune", min_wait_s=0.25 * coe_loi1["period_s"],
        max_wait_s=0.85 * coe_loi1["period_s"], phase="capture_orbit_11h", dense_step_s=300.0,
    )
    seg_a1_trim, seg_ptrim, rec_ptrim = _execute_lunar_apsis_burn(
        prop, seg_a1, seg_a1.final_jd, seg_a1.final_r, seg_a1.final_v, m_cur,
        target_other_alt_km=142.0, thrust_n=sc.tcm_thrust_n, isp_s=sc.tcm_isp_s,
        phase="finite_burn_peri_trim", name="Perilune Trim (Apolune)", engine_name="LP 22 N Hydrazine Thruster",
    )
    segments.extend([seg_a1_trim, seg_ptrim])
    maneuvers.append(rec_ptrim)
    m_cur = seg_ptrim.final_mass

    # Coast to perilune -> LOI-2 (3.5 hr orbit, ha ≈ 1,870 km)
    seg_c1 = _propagate_to_lunar_apsis(
        prop, seg_ptrim.final_jd, seg_ptrim.final_r, seg_ptrim.final_v, m_cur,
        target_apsis="perilune", min_wait_s=0.25 * coe_loi1["period_s"],
        max_wait_s=0.9 * coe_loi1["period_s"], phase="capture_orbit_11h_inbound", dense_step_s=300.0,
    )
    seg_c1_trim, seg_loi2, rec_loi2 = _execute_lunar_apsis_burn(
        prop, seg_c1, seg_c1.final_jd, seg_c1.final_r, seg_c1.final_v, m_cur,
        target_other_alt_km=1870.0, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        phase="finite_burn_loi2", name="LOI-2 (3.5h Period Reduction)", engine_name=sc.engine_name,
    )
    segments.extend([seg_c1_trim, seg_loi2])
    maneuvers.append(rec_loi2)
    m_cur = seg_loi2.final_mass
    coe_loi2 = _lunar_coe(ephem, seg_loi2.final_jd, seg_loi2.final_r, seg_loi2.final_v)

    # Coast 2 revs in 3.5h orbit to perilune -> LOI-3 (100 km polar mapping)
    seg_c2 = _propagate_to_lunar_apsis(
        prop, seg_loi2.final_jd, seg_loi2.final_r, seg_loi2.final_v, m_cur,
        target_apsis="perilune", min_wait_s=1.6 * coe_loi2["period_s"],
        max_wait_s=2.6 * coe_loi2["period_s"], phase="intermediate_orbit_3.5h", dense_step_s=180.0,
    )
    seg_c2_trim, seg_loi3, rec_loi3 = _execute_lunar_apsis_burn(
        prop, seg_c2, seg_c2.final_jd, seg_c2.final_r, seg_c2.final_v, m_cur,
        target_other_alt_km=100.0, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        phase="finite_burn_loi3", name="LOI-3 (100 km Polar Mapping)", engine_name=sc.engine_name,
    )
    segments.extend([seg_c2_trim, seg_loi3])
    maneuvers.append(rec_loi3)
    m_cur = seg_loi3.final_mass
    # Small perilune/apolune circularization trim -> exact ~100 x 101 km polar mapping orbit
    seg_ct = _propagate_to_lunar_apsis(
        prop, seg_loi3.final_jd, seg_loi3.final_r, seg_loi3.final_v, m_cur,
        target_apsis="perilune", min_wait_s=1800.0, max_wait_s=9000.0,
        phase="mapping_trim_coast", dense_step_s=180.0,
    )
    seg_ct_trim, seg_ctb, rec_ctb = _execute_lunar_apsis_burn(
        prop, seg_ct, seg_ct.final_jd, seg_ct.final_r, seg_ct.final_v, m_cur,
        target_other_alt_km=101.0, thrust_n=sc.tcm_thrust_n, isp_s=sc.tcm_isp_s,
        phase="finite_burn_map_trim", name="LOI-3B (100 km Circularization Trim)", engine_name="LP 22 N Hydrazine Thruster",
    )
    segments.extend([seg_ct_trim, seg_ctb])
    maneuvers.append(rec_ctb)
    m_cur = seg_ctb.final_mass
    coe_map = _lunar_coe(ephem, seg_ctb.final_jd, seg_ctb.final_r, seg_ctb.final_v)

    # Primary 100 km Polar Mapping (24 revs)
    seg_map100 = _propagate_to_lunar_apsis(
        prop, seg_ctb.final_jd, seg_ctb.final_r, seg_ctb.final_v, m_cur,
        target_apsis="apolune", min_wait_s=23.5 * coe_map["period_s"],
        max_wait_s=25.0 * coe_map["period_s"], phase="polar_mapping_100km", dense_step_s=180.0,
    )

    # Extended Mission Lowering: 100 km -> 40 km -> 15x45 km (30 km mean)
    seg_map100_trim, seg_om1, rec_om1 = _execute_lunar_apsis_burn(
        prop, seg_map100, seg_map100.final_jd, seg_map100.final_r, seg_map100.final_v, m_cur,
        target_other_alt_km=40.0, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        phase="finite_burn_om40_1", name="XM-1A (Lower Perilune to 40 km)", engine_name=sc.engine_name,
    )
    segments.extend([seg_map100_trim, seg_om1])
    maneuvers.append(rec_om1)
    m_cur = seg_om1.final_mass

    seg_t40 = _propagate_to_lunar_apsis(
        prop, seg_om1.final_jd, seg_om1.final_r, seg_om1.final_v, m_cur,
        target_apsis="perilune", min_wait_s=1800.0, max_wait_s=6000.0,
        phase="extended_transfer_40km", dense_step_s=120.0,
    )
    seg_t40_trim, seg_om2, rec_om2 = _execute_lunar_apsis_burn(
        prop, seg_t40, seg_t40.final_jd, seg_t40.final_r, seg_t40.final_v, m_cur,
        target_other_alt_km=44.0, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        phase="finite_burn_om40_2", name="XM-1B (Circularize 40 km Extended Orbit)", engine_name=sc.engine_name,
    )
    segments.extend([seg_t40_trim, seg_om2])
    maneuvers.append(rec_om2)
    m_cur = seg_om2.final_mass

    seg_map40 = _propagate_to_lunar_apsis(
        prop, seg_om2.final_jd, seg_om2.final_r, seg_om2.final_v, m_cur,
        target_apsis="apolune", min_wait_s=9.5 * 6700.0, max_wait_s=11.5 * 6700.0,
        phase="extended_mapping_40km", dense_step_s=180.0,
    )
    seg_map40_trim, seg_om3, rec_om3 = _execute_lunar_apsis_burn(
        prop, seg_map40, seg_map40.final_jd, seg_map40.final_r, seg_map40.final_v, m_cur,
        target_other_alt_km=28.0, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        phase="finite_burn_om30_1", name="XM-2A (Lower Perilune to 28 km)", engine_name=sc.engine_name,
    )
    segments.extend([seg_map40_trim, seg_om3])
    maneuvers.append(rec_om3)
    m_cur = seg_om3.final_mass

    seg_t30 = _propagate_to_lunar_apsis(
        prop, seg_om3.final_jd, seg_om3.final_r, seg_om3.final_v, m_cur,
        target_apsis="perilune", min_wait_s=1800.0, max_wait_s=6000.0,
        phase="extended_transfer_30km", dense_step_s=120.0,
    )
    seg_t30_trim, seg_om4, rec_om4 = _execute_lunar_apsis_burn(
        prop, seg_t30, seg_t30.final_jd, seg_t30.final_r, seg_t30.final_v, m_cur,
        target_other_alt_km=32.0, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        phase="finite_burn_om30_2", name="XM-2B (Ultra-Low 30 km Polar Orbit)", engine_name=sc.engine_name,
    )
    segments.extend([seg_t30_trim, seg_om4])
    maneuvers.append(rec_om4)
    m_cur = seg_om4.final_mass
    coe_xm = _lunar_coe(ephem, seg_om4.final_jd, seg_om4.final_r, seg_om4.final_v)

    seg_map30 = prop.propagate(
        seg_om4.final_jd, seg_om4.final_r, seg_om4.final_v, 8.0 * coe_xm["period_s"],
        mass_kg=m_cur, phase="ultra_low_mapping_30km", rtol=1e-10, atol=1e-10, dense_step_s=120.0,
    )
    segments.append(seg_map30)

    # Align to exact North Pole crossing (lat ≈ +89°) so grazing deorbit impacts right at South Pole (~ -85° to -89°)!
    def north_pole_ev(t_s: float, y: np.ndarray) -> float:
        jd = seg_map30.final_jd + t_s / SECONDS_PER_DAY
        rm, vm = ephem.moon_geocentric_state(jd)
        r_bf = moon_rotation_matrix(jd) @ (y[:3] - rm)
        v_bf = moon_rotation_matrix(jd) @ (y[3:6] - vm)
        return float(v_bf[2]) if r_bf[2] > 500.0 else 1.0

    north_pole_ev.terminal = True
    north_pole_ev.direction = -1.0
    seg_align = prop.propagate(
        seg_map30.final_jd, seg_map30.final_r, seg_map30.final_v, 1.5 * coe_xm["period_s"],
        mass_kg=m_cur, phase="deorbit_align", rtol=1e-10, atol=1e-10, dense_step_s=60.0,
        events=[north_pole_ev],
    )

    # Grazing deorbit burn right at North Pole (+89 deg N) -> perilune drops to -1.5 km right at South Pole (-85 to -89 deg S)!
    seg_align_trim, seg_deorb, rec_deorb = _execute_lunar_apsis_burn(
        prop, seg_align, seg_align.final_jd, seg_align.final_r, seg_align.final_v, m_cur,
        target_other_alt_km=-1.5, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        phase="finite_burn_deorbit", name="Deorbit Burn (South-Pole Impact)", engine_name=sc.engine_name,
    )
    segments.extend([seg_align_trim, seg_deorb])
    maneuvers.append(rec_deorb)
    m_cur = seg_deorb.final_mass

    seg_imp = _propagate_to_lunar_surface_impact(
        prop, seg_deorb.final_jd, seg_deorb.final_r, seg_deorb.final_v, m_cur,
        max_wait_s=7200.0, phase="south_pole_impact", dense_step_s=20.0,
    )
    segments.append(seg_imp)

    imp_lat, imp_lon, imp_alt = _lunar_lat_lon_alt(ephem, seg_imp.final_jd, seg_imp.final_r)
    _, vm_imp = ephem.moon_geocentric_state(seg_imp.final_jd)
    imp_speed = float(np.linalg.norm(seg_imp.final_v - vm_imp))
    total_dv = sum(m.dv_mag_ms for m in maneuvers)
    prop_used = sc.mass_kg - m_cur
    tof_days = seg_imp.final_jd - jd_tli

    converged = (
        abs(coe_map["hp_km"] - 100.0) < 15.0
        and abs(coe_map["ha_km"] - 100.0) < 20.0
        and abs(coe_map["inc_deg"] - 90.55) < 2.0
        and abs(imp_alt) < 1.0
        and imp_lat < -60.0
        and m_cur > sc.dry_mass_kg
    )

    summary = {
        "mission_id": "LUNAR_PROSPECTOR",
        "name_cn": "月球勘探者号 (Lunar Prospector)",
        "name_en": "Lunar Prospector",
        "launch_utc": launch_utc,
        "total_tof_days": round(tof_days, 3),
        "loi1_utc": loi1_utc,
        "loi1_period_hr": round(coe_loi1["period_s"] / 3600.0, 2),
        "loi2_period_hr": round(coe_loi2["period_s"] / 3600.0, 2),
        "map_hp_km": round(coe_map["hp_km"], 2),
        "map_ha_km": round(coe_map["ha_km"], 2),
        "map_inc_deg": round(coe_map["inc_deg"], 2),
        "map_period_min": round(coe_map["period_min"], 2),
        "xm_hp_km": round(coe_xm["hp_km"], 2),
        "xm_ha_km": round(coe_xm["ha_km"], 2),
        "impact_utc": jd_tdb_to_utc_iso(seg_imp.final_jd),
        "impact_alt_km": round(imp_alt, 3),
        "impact_lat_deg": round(imp_lat, 2),
        "impact_lon_deg": round(imp_lon, 2),
        "impact_speed_kms": round(imp_speed, 3),
        "spacecraft_dv_ms": round(total_dv, 2),
        "propellant_used_kg": round(prop_used, 2),
        "final_mass_kg": round(m_cur, 2),
        "dry_mass_kg": sc.dry_mass_kg,
        "converged": converged,
    }
    return MissionResult(
        mission_id="LUNAR_PROSPECTOR",
        folder_name="Lunar_Prospector",
        name_cn="月球勘探者号 (Lunar Prospector)",
        name_en="Lunar Prospector",
        object_id="1998-001A",
        launch_utc=launch_utc,
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
        converged=converged,
        data_cutoff_note="Full lifecycle from TLI through 3-burn LOI, 100 km / 40 km / 15x45 km polar mapping, and controlled south-pole impact.",
    )


# ---------------------------------------------------------------------------
# 2. Clementine (DSPSE, 1994-004A)
# ---------------------------------------------------------------------------

def run_clementine_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> MissionResult:
    sc = CLEMENTINE_SC
    fm = HPOPForceModel(ephem, earth_grav, moon_grav, sc, ForceModelConfig(earth_degree=8, moon_degree=8))
    prop = HPOPPropagator(fm)

    launch_utc = "1994-01-25T16:34:00Z"
    jd_p2_dep = utc_to_jd_tdb("1994-02-14T22:00:00Z")
    tof_final_d = 4.62

    shot = shoot_direct_lunar_arrival(
        prop, jd_p2_dep, hp_earth_km=280.0, inc_earth_deg=67.0,
        tof_days=tof_final_d, target_hp_moon_km=400.0, target_inc_moon_deg=90.0,
        mass_kg=sc.mass_kg,
    )
    r_p2_post, v_p2_post = shot["r0_km"], shot["v0_kms"]

    rp_e = float(np.linalg.norm(r_p2_post))
    v_hat_p2 = v_p2_post / float(np.linalg.norm(v_p2_post))
    a_loop2 = 0.5 * (rp_e + R_EARTH + 240000.0)
    v_p2_pre = math.sqrt(GM_EARTH * (2.0 / rp_e - 1.0 / a_loop2)) * v_hat_p2
    t_loop2_s = 2.0 * math.pi * math.sqrt(a_loop2**3 / GM_EARTH)

    seg_l2_b = prop.propagate(
        jd_p2_dep, r_p2_post, v_p2_pre, -t_loop2_s,
        mass_kg=sc.mass_kg, phase="back_l2", rtol=1e-10, atol=1e-10, dense_step_s=1800.0,
    )
    r_p1, v_p1_post, jd_p1 = seg_l2_b.final_r, seg_l2_b.final_v, seg_l2_b.final_jd
    rp1_mag = float(np.linalg.norm(r_p1))
    a_loop1 = 0.5 * (rp1_mag + R_EARTH + 195000.0)
    v_p1_pre = math.sqrt(GM_EARTH * max(1e-6, 2.0 / rp1_mag - 1.0 / a_loop1)) * (v_p1_post / float(np.linalg.norm(v_p1_post)))
    t_loop1_s = 2.0 * math.pi * math.sqrt(a_loop1**3 / GM_EARTH)

    seg_l1_b = prop.propagate(
        jd_p1, r_p1, v_p1_pre, -t_loop1_s,
        mass_kg=sc.mass_kg, phase="back_l1", rtol=1e-10, atol=1e-10, dense_step_s=1800.0,
    )
    jd_tti, r_tti, v_tti = seg_l1_b.final_jd, seg_l1_b.final_r, seg_l1_b.final_v
    m_cur = sc.mass_kg
    segments: list[PropagationSegment] = []
    maneuvers: list[ManeuverRecord] = []

    seg_loop1 = prop.propagate(
        jd_tti, r_tti, v_tti, (jd_p1 - jd_tti) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="phasing_loop_1", rtol=1e-10, atol=1e-10, dense_step_s=1800.0,
    )
    seg_p1_burn, rec_p1, seg_l1_trim = prop.execute_centered_perigee_raise(
        "P1 (Phasing Loop-2 Raise)", seg_loop1.final_jd, seg_loop1.final_r, seg_loop1.final_v,
        m_cur, a_target_km=a_loop2, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        engine_name=sc.engine_name, prev_segment=seg_loop1, phase="finite_burn_p1",
    )
    segments.extend([seg_l1_trim, seg_p1_burn])
    maneuvers.append(rec_p1)
    m_cur = seg_p1_burn.final_mass

    seg_loop2 = _propagate_to_earth_apsis(
        prop, seg_p1_burn.final_jd, seg_p1_burn.final_r, seg_p1_burn.final_v, m_cur,
        target_apsis="perigee", min_wait_s=0.80 * t_loop2_s, max_wait_s=1.25 * t_loop2_s,
        phase="phasing_loop_2", dense_step_s=1800.0,
    )
    jd_p2_act, r_p2_act, v_p2_act = seg_loop2.final_jd, seg_loop2.final_r, seg_loop2.final_v
    rot_p2 = vnb_frame(r_p2_act, v_p2_act)
    dv_tli_guess = math.sqrt(GM_EARTH * (2.0 / float(np.linalg.norm(r_p2_act)) - 1.0 / shot["a_e_km"])) - float(np.linalg.norm(v_p2_act))
    fast_prop = _make_fast_propagator(prop)

    def p2_res(dv_vnb: np.ndarray, p_obj: HPOPPropagator, rtol: float, method: str) -> np.ndarray:
        v_post = v_p2_act + rot_p2 @ dv_vnb
        _, jd_pm, r_pm, v_pm = propagate_to_perilune(
            p_obj, jd_p2_act, r_p2_act, v_post, m_cur,
            max_days=6.5, min_days=2.5, rtol=rtol, atol=rtol, method=method, save_dense=False,
        )
        rm, vm = p_obj.fm.ephem.moon_geocentric_state(jd_pm)
        hp_m = float(np.linalg.norm(r_pm - rm)) - R_MOON
        coe_m = rv_to_coe(r_pm - rm, v_pm - vm, GM_MOON)
        return np.array([(hp_m - 400.0) / 10.0, (coe_m["inc_deg"] - 90.0) / 0.5, ((jd_pm - jd_p2_act) - tof_final_d) / 0.25])

    sol_p2_fast = least_squares(
        lambda x: p2_res(x, fast_prop, 1e-7, "RK45"),
        np.array([dv_tli_guess, 0.0, 0.0]),
        bounds=([-0.1, -0.3, -0.3], [0.6, 0.3, 0.3]),
        diff_step=1e-4, ftol=1e-5, xtol=1e-5, max_nfev=25,
    )
    sol_p2 = least_squares(
        lambda x: p2_res(x, prop, 1e-8, "RK45"),
        sol_p2_fast.x,
        bounds=([-0.1, -0.3, -0.3], [0.6, 0.3, 0.3]),
        diff_step=1e-4, ftol=1e-5, xtol=1e-5, max_nfev=12,
    )
    seg_p2_burn, rec_p2, seg_l2_trim = prop.execute_targeted_finite_burn(
        "P2 (Translunar Injection)", jd_p2_act, r_p2_act, v_p2_act,
        m_cur, sol_p2.x, "VNB", sc.main_thrust_n, sc.isp_s,
        sc.engine_name, prev_segment=seg_loop2, phase="finite_burn_p2",
    )
    segments.extend([seg_l2_trim, seg_p2_burn])
    maneuvers.append(rec_p2)
    m_cur = seg_p2_burn.final_mass

    _, jd_p_chk, r_p_chk, v_p_chk = propagate_to_perilune(
        prop, seg_p2_burn.final_jd, seg_p2_burn.final_r, seg_p2_burn.final_v, m_cur,
        max_days=6.5, min_days=2.0, rtol=1e-9, atol=1e-9, method="RK45", save_dense=False,
    )
    rm_c, vm_c = ephem.moon_geocentric_state(jd_p_chk)
    hp_c = float(np.linalg.norm(r_p_chk - rm_c)) - R_MOON
    inc_c = rv_to_coe(r_p_chk - rm_c, v_p_chk - vm_c, GM_MOON)["inc_deg"]
    if abs(hp_c - 400.0) > 15.0 or abs(inc_c - 90.0) > 1.0:
        dt_tcm = 0.4 * (jd_p_chk - seg_p2_burn.final_jd) * SECONDS_PER_DAY
        seg_pre = prop.propagate(
            seg_p2_burn.final_jd, seg_p2_burn.final_r, seg_p2_burn.final_v, dt_tcm,
            mass_kg=m_cur, phase="translunar_pre_tcm", rtol=1e-10, atol=1e-10, dense_step_s=1800.0,
        )
        rot_t = vnb_frame(seg_pre.final_r, seg_pre.final_v)

        def tcm_r(dv_vnb: np.ndarray) -> np.ndarray:
            _, jdp2, rp2, vp2 = propagate_to_perilune(
                prop, seg_pre.final_jd, seg_pre.final_r, seg_pre.final_v + rot_t @ dv_vnb, m_cur,
                max_days=5.0, min_days=0.5, rtol=1e-8, atol=1e-8, method="RK45", save_dense=False,
            )
            rm2, vm2 = ephem.moon_geocentric_state(jdp2)
            c2 = rv_to_coe(rp2 - rm2, vp2 - vm2, GM_MOON)
            return np.array([(float(np.linalg.norm(rp2 - rm2)) - R_MOON - 400.0) / 5.0, (c2["inc_deg"] - 90.0) / 0.2, float(np.linalg.norm(dv_vnb)) * 5.0])

        sol_tcm = least_squares(tcm_r, np.zeros(3), bounds=(-0.15, 0.15), diff_step=1e-5, ftol=1e-5, xtol=1e-5, max_nfev=12)
        seg_tcm, rec_tcm, seg_pre_trim = prop.execute_targeted_finite_burn(
            "TCM-1 (Lunar Arrival Polish)", seg_pre.final_jd, seg_pre.final_r, seg_pre.final_v,
            m_cur, sol_tcm.x, "VNB", sc.tcm_thrust_n, sc.tcm_isp_s,
            "Clementine 2x22.2 N Hydrazine", prev_segment=seg_pre, phase="finite_burn_tcm1",
        )
        segments.extend([seg_pre_trim, seg_tcm])
        maneuvers.append(rec_tcm)
        m_cur = seg_tcm.final_mass
        seg_tlc, jd_p, r_p, v_p = propagate_to_perilune(
            prop, seg_tcm.final_jd, seg_tcm.final_r, seg_tcm.final_v, m_cur,
            max_days=5.0, min_days=0.5, rtol=1e-10, atol=1e-10, dense_step_s=1200.0,
        )
    else:
        seg_tlc, jd_p, r_p, v_p = propagate_to_perilune(
            prop, seg_p2_burn.final_jd, seg_p2_burn.final_r, seg_p2_burn.final_v, m_cur,
            max_days=6.5, min_days=2.0, rtol=1e-10, atol=1e-10, dense_step_s=1200.0,
        )

    seg_tlc_trim, seg_loi1, rec_loi1 = _execute_lunar_apsis_burn(
        prop, seg_tlc, jd_p, r_p, v_p, m_cur,
        target_other_alt_km=8500.0, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        phase="finite_burn_loi1", name="LOI-1 (Lunar Capture)", engine_name=sc.engine_name,
    )
    segments.extend([seg_tlc_trim, seg_loi1])
    maneuvers.append(rec_loi1)
    m_cur = seg_loi1.final_mass
    coe_loi1 = _lunar_coe(ephem, seg_loi1.final_jd, seg_loi1.final_r, seg_loi1.final_v)

    seg_c1 = _propagate_to_lunar_apsis(
        prop, seg_loi1.final_jd, seg_loi1.final_r, seg_loi1.final_v, m_cur,
        target_apsis="perilune", min_wait_s=0.6 * coe_loi1["period_s"],
        max_wait_s=1.4 * coe_loi1["period_s"], phase="capture_orbit", dense_step_s=300.0,
    )
    seg_c1_trim, seg_loi2, rec_loi2 = _execute_lunar_apsis_burn(
        prop, seg_c1, seg_c1.final_jd, seg_c1.final_r, seg_c1.final_v, m_cur,
        target_other_alt_km=2940.0, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        phase="finite_burn_loi2", name="LOI-2 (5-hr Polar Mapping Orbit)", engine_name=sc.engine_name,
    )
    segments.extend([seg_c1_trim, seg_loi2])
    maneuvers.append(rec_loi2)
    m_cur = seg_loi2.final_mass
    coe_map = _lunar_coe(ephem, seg_loi2.final_jd, seg_loi2.final_r, seg_loi2.final_v)

    seg_map = _propagate_to_lunar_apsis(
        prop, seg_loi2.final_jd, seg_loi2.final_r, seg_loi2.final_v, m_cur,
        target_apsis="perilune", min_wait_s=23.5 * coe_map["period_s"],
        max_wait_s=25.0 * coe_map["period_s"], phase="polar_mapping_5h", dense_step_s=300.0,
    )

    rm_d, vm_d = ephem.moon_geocentric_state(seg_map.final_jd)
    r_lci_d = seg_map.final_r - rm_d
    v_lci_d = seg_map.final_v - vm_d
    v_esc_d = math.sqrt(2.0 * GM_MOON / float(np.linalg.norm(r_lci_d)) + 0.55**2)
    dv_lod_kms = max(0.35, v_esc_d - float(np.linalg.norm(v_lci_d)))
    u_pro = v_lci_d / float(np.linalg.norm(v_lci_d))
    seg_lod, rec_lod, seg_map_trim = prop.execute_targeted_finite_burn(
        "LOD (Lunar Orbit Departure)", seg_map.final_jd, seg_map.final_r, seg_map.final_v,
        m_cur, u_pro * dv_lod_kms, "EME2000", sc.main_thrust_n, sc.isp_s,
        sc.engine_name, prev_segment=seg_map, phase="finite_burn_lod",
    )
    segments.extend([seg_map_trim, seg_lod])
    maneuvers.append(rec_lod)
    m_cur = seg_lod.final_mass

    seg_post_lod = prop.propagate(
        seg_lod.final_jd, seg_lod.final_r, seg_lod.final_v, 19.0 * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="post_lod_geocentric_loop", rtol=1e-10, atol=1e-10, dense_step_s=3600.0,
    )
    segments.append(seg_post_lod)

    total_dv = sum(m.dv_mag_ms for m in maneuvers)
    prop_used = sc.mass_kg - m_cur
    tof_days = seg_post_lod.final_jd - jd_tti
    converged = (
        abs(coe_map["hp_km"] - 400.0) < 30.0
        and abs(coe_map["ha_km"] - 2940.0) < 60.0
        and abs(coe_map["inc_deg"] - 90.0) < 2.5
        and m_cur > sc.dry_mass_kg
    )

    summary = {
        "mission_id": "CLEMENTINE",
        "name_cn": "克莱门汀号 (Clementine / DSPSE)",
        "name_en": "Clementine (DSPSE)",
        "launch_utc": launch_utc,
        "tti_utc": jd_tdb_to_utc_iso(jd_tti),
        "total_tof_days": round(tof_days, 3),
        "loi1_utc": rec_loi1.ignition_utc,
        "map_hp_km": round(coe_map["hp_km"], 1),
        "map_ha_km": round(coe_map["ha_km"], 1),
        "map_inc_deg": round(coe_map["inc_deg"], 2),
        "map_period_hr": round(coe_map["period_s"] / 3600.0, 2),
        "lod_utc": rec_lod.ignition_utc,
        "lod_dv_ms": round(rec_lod.dv_mag_ms, 2),
        "spacecraft_dv_ms": round(total_dv, 2),
        "propellant_used_kg": round(prop_used, 2),
        "final_mass_kg": round(m_cur, 2),
        "dry_mass_kg": sc.dry_mass_kg,
        "converged": converged,
    }
    return MissionResult(
        mission_id="CLEMENTINE",
        folder_name="Clementine",
        name_cn="克莱门汀号 (Clementine / DSPSE)",
        name_en="Clementine (DSPSE)",
        object_id="1994-004A",
        launch_utc=launch_utc,
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
        converged=converged,
        data_cutoff_note="Full lifecycle from Star 37FM TTI through 2 Earth phasing loops, 2-burn LOI into 5-hr polar mapping orbit (400x2940 km), and Lunar Orbit Departure into 19-day geocentric loop.",
    )


# ---------------------------------------------------------------------------
# 3. LADEE (2013-047A)
# ---------------------------------------------------------------------------

def run_ladee_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> MissionResult:
    """Reconstruct LADEE (2013) full lifecycle:
    3.5-rev Earth phasing loops (~29 d, PM-1/PM-2/PM-3) -> 3-burn retrograde LOI (i ≈ 157°)
    into 235 x 250 km commissioning orbit -> OLM-1/2 into 20 x 60 km ultra-low equatorial
    retrograde science orbit -> controlled far-side lunar impact (Sundman V region).
    """
    sc = LADEE_SC
    fm = HPOPForceModel(ephem, earth_grav, moon_grav, sc, ForceModelConfig(earth_degree=8, moon_degree=8))
    prop = HPOPPropagator(fm)

    launch_utc = "2013-09-07T03:27:00Z"
    # Final translunar leg departing Perigee #3 (~2013-10-01T14:00Z) -> Moon arrival 2013-10-06 (~4.85 d)
    jd_p3_dep = utc_to_jd_tdb("2013-10-01T14:00:00Z")
    tof_final_d = 4.80

    shot = shoot_direct_lunar_arrival(
        prop, jd_p3_dep, hp_earth_km=250.0, inc_earth_deg=37.7,
        tof_days=tof_final_d, target_hp_moon_km=315.0, target_inc_moon_deg=157.0,
        mass_kg=sc.mass_kg,
    )
    r_p3_post, v_p3_post = shot["r0_km"], shot["v0_kms"]

    # Back-propagate 3 phasing loops (Loop 3: ra=335,000 km ~9.8d; Loop 2: ra=290,000 km ~7.9d; Loop 1: ra=255,000 km ~6.5d -> total ~24.2 d -> starts ~2013-09-07!)
    rp3 = float(np.linalg.norm(r_p3_post))
    a_l3 = 0.5 * (rp3 + R_EARTH + 335000.0)
    v_p3_pre = math.sqrt(GM_EARTH * (2.0 / rp3 - 1.0 / a_l3)) * (v_p3_post / float(np.linalg.norm(v_p3_post)))
    t_l3_s = 2.0 * math.pi * math.sqrt(a_l3**3 / GM_EARTH)
    seg_b3 = prop.propagate(jd_p3_dep, r_p3_post, v_p3_pre, -t_l3_s, mass_kg=sc.mass_kg, phase="b3", rtol=1e-10, atol=1e-10, dense_step_s=3600.0)

    r_p2, v_p2_post, jd_p2 = seg_b3.final_r, seg_b3.final_v, seg_b3.final_jd
    rp2 = float(np.linalg.norm(r_p2))
    a_l2 = 0.5 * (rp2 + R_EARTH + 290000.0)
    v_p2_pre = math.sqrt(GM_EARTH * (2.0 / rp2 - 1.0 / a_l2)) * (v_p2_post / float(np.linalg.norm(v_p2_post)))
    t_l2_s = 2.0 * math.pi * math.sqrt(a_l2**3 / GM_EARTH)
    seg_b2 = prop.propagate(jd_p2, r_p2, v_p2_pre, -t_l2_s, mass_kg=sc.mass_kg, phase="b2", rtol=1e-10, atol=1e-10, dense_step_s=3600.0)

    r_p1, v_p1_post, jd_p1 = seg_b2.final_r, seg_b2.final_v, seg_b2.final_jd
    rp1 = float(np.linalg.norm(r_p1))
    a_l1 = 0.5 * (rp1 + R_EARTH + 255000.0)
    v_p1_pre = math.sqrt(GM_EARTH * (2.0 / rp1 - 1.0 / a_l1)) * (v_p1_post / float(np.linalg.norm(v_p1_post)))
    t_l1_s = 2.0 * math.pi * math.sqrt(a_l1**3 / GM_EARTH)
    seg_b1 = prop.propagate(jd_p1, r_p1, v_p1_pre, -t_l1_s, mass_kg=sc.mass_kg, phase="b1", rtol=1e-10, atol=1e-10, dense_step_s=3600.0)

    # Forward propagate cleanly from start of Phasing Loop 1 with 383.0 kg
    jd_start, r_start, v_start = seg_b1.final_jd, seg_b1.final_r, seg_b1.final_v
    m_cur = sc.mass_kg
    segments: list[PropagationSegment] = []
    maneuvers: list[ManeuverRecord] = []

    seg_l1 = prop.propagate(jd_start, r_start, v_start, (jd_p1 - jd_start) * SECONDS_PER_DAY,
                            mass_kg=m_cur, phase="phasing_loop_1", rtol=1e-10, atol=1e-10, dense_step_s=3600.0)
    seg_pm1, rec_pm1, seg_l1_trim = prop.execute_centered_perigee_raise(
        "PM-1 (Phasing Loop-2 Raise)", seg_l1.final_jd, seg_l1.final_r, seg_l1.final_v,
        m_cur, a_target_km=a_l2, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        engine_name=sc.engine_name, prev_segment=seg_l1, phase="finite_burn_pm1",
    )
    segments.extend([seg_l1_trim, seg_pm1])
    maneuvers.append(rec_pm1)
    m_cur = seg_pm1.final_mass

    seg_l2 = _propagate_to_earth_apsis(
        prop, seg_pm1.final_jd, seg_pm1.final_r, seg_pm1.final_v, m_cur,
        target_apsis="perigee", min_wait_s=0.80 * t_l2_s, max_wait_s=1.25 * t_l2_s,
        phase="phasing_loop_2", dense_step_s=3600.0,
    )
    seg_pm2, rec_pm2, seg_l2_trim = prop.execute_centered_perigee_raise(
        "PM-2 (Phasing Loop-3 Raise)", seg_l2.final_jd, seg_l2.final_r, seg_l2.final_v,
        m_cur, a_target_km=a_l3, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        engine_name=sc.engine_name, prev_segment=seg_l2, phase="finite_burn_pm2",
    )
    segments.extend([seg_l2_trim, seg_pm2])
    maneuvers.append(rec_pm2)
    m_cur = seg_pm2.final_mass

    seg_l3 = _propagate_to_earth_apsis(
        prop, seg_pm2.final_jd, seg_pm2.final_r, seg_pm2.final_v, m_cur,
        target_apsis="perigee", min_wait_s=0.80 * t_l3_s, max_wait_s=1.25 * t_l3_s,
        phase="phasing_loop_3", dense_step_s=3600.0,
    )

    # Shoot PM-3 at Perigee #3 to hit retrograde lunar arrival (hp = 250 km, i = 157 deg)
    jd_p3_act, r_p3_act, v_p3_act = seg_l3.final_jd, seg_l3.final_r, seg_l3.final_v
    rot_p3 = vnb_frame(r_p3_act, v_p3_act)
    dv_pm3_guess = math.sqrt(GM_EARTH * (2.0 / float(np.linalg.norm(r_p3_act)) - 1.0 / shot["a_e_km"])) - float(np.linalg.norm(v_p3_act))
    fast_prop = _make_fast_propagator(prop)

    def pm3_res(dv_vnb: np.ndarray, p_obj: HPOPPropagator, rtol: float, method: str) -> np.ndarray:
        _, jd_pm, r_pm, v_pm = propagate_to_perilune(
            p_obj, jd_p3_act, r_p3_act, v_p3_act + rot_p3 @ dv_vnb, m_cur,
            max_days=7.0, min_days=2.5, rtol=rtol, atol=rtol, method=method, save_dense=False,
        )
        rm, vm = p_obj.fm.ephem.moon_geocentric_state(jd_pm)
        hp_m = float(np.linalg.norm(r_pm - rm)) - R_MOON
        coe_m = rv_to_coe(r_pm - rm, v_pm - vm, GM_MOON)
        return np.array([(hp_m - 315.0) / 10.0, (coe_m["inc_deg"] - 157.0) / 0.5, ((jd_pm - jd_p3_act) - tof_final_d) / 0.25])

    sol_pm3_fast = least_squares(
        lambda x: pm3_res(x, fast_prop, 1e-7, "RK45"),
        np.array([dv_pm3_guess, 0.0, 0.0]),
        bounds=([-0.15, -0.3, -0.3], [0.5, 0.3, 0.3]),
        diff_step=1e-4, ftol=1e-5, xtol=1e-5, max_nfev=25,
    )
    sol_pm3 = least_squares(
        lambda x: pm3_res(x, prop, 1e-8, "RK45"),
        sol_pm3_fast.x,
        bounds=([-0.15, -0.3, -0.3], [0.5, 0.3, 0.3]),
        diff_step=1e-4, ftol=1e-5, xtol=1e-5, max_nfev=12,
    )
    seg_pm3, rec_pm3, seg_l3_trim = prop.execute_targeted_finite_burn(
        "PM-3 (Translunar Injection)", jd_p3_act, r_p3_act, v_p3_act,
        m_cur, sol_pm3.x, "VNB", sc.main_thrust_n, sc.isp_s,
        sc.engine_name, prev_segment=seg_l3, phase="finite_burn_pm3",
    )
    segments.extend([seg_l3_trim, seg_pm3])
    maneuvers.append(rec_pm3)
    m_cur = seg_pm3.final_mass

    _, jd_p_chk, r_p_chk, v_p_chk = propagate_to_perilune(
        prop, seg_pm3.final_jd, seg_pm3.final_r, seg_pm3.final_v, m_cur,
        max_days=7.0, min_days=2.0, rtol=1e-9, atol=1e-9, method="RK45", save_dense=False,
    )
    rm_c, vm_c = ephem.moon_geocentric_state(jd_p_chk)
    hp_c = float(np.linalg.norm(r_p_chk - rm_c)) - R_MOON
    inc_c = rv_to_coe(r_p_chk - rm_c, v_p_chk - vm_c, GM_MOON)["inc_deg"]
    if abs(hp_c - 315.0) > 12.0 or abs(inc_c - 157.0) > 1.0:
        dt_tcm = 0.4 * (jd_p_chk - seg_pm3.final_jd) * SECONDS_PER_DAY
        seg_pre = prop.propagate(
            seg_pm3.final_jd, seg_pm3.final_r, seg_pm3.final_v, dt_tcm,
            mass_kg=m_cur, phase="translunar_pre_tcm", rtol=1e-10, atol=1e-10, dense_step_s=1800.0,
        )
        rot_t = vnb_frame(seg_pre.final_r, seg_pre.final_v)

        def tcm_r(dv_vnb: np.ndarray) -> np.ndarray:
            _, jdp2, rp2, vp2 = propagate_to_perilune(
                prop, seg_pre.final_jd, seg_pre.final_r, seg_pre.final_v + rot_t @ dv_vnb, m_cur,
                max_days=5.5, min_days=0.5, rtol=1e-8, atol=1e-8, method="RK45", save_dense=False,
            )
            rm2, vm2 = ephem.moon_geocentric_state(jdp2)
            c2 = rv_to_coe(rp2 - rm2, vp2 - vm2, GM_MOON)
            return np.array([(float(np.linalg.norm(rp2 - rm2)) - R_MOON - 315.0) / 5.0, (c2["inc_deg"] - 157.0) / 0.2, float(np.linalg.norm(dv_vnb)) * 5.0])

        sol_tcm = least_squares(tcm_r, np.zeros(3), bounds=(-0.15, 0.15), diff_step=1e-5, ftol=1e-5, xtol=1e-5, max_nfev=12)
        seg_tcm, rec_tcm, seg_pre_trim = prop.execute_targeted_finite_burn(
            "TCM-1 (Retrograde Arrival Polish)", seg_pre.final_jd, seg_pre.final_r, seg_pre.final_v,
            m_cur, sol_tcm.x, "VNB", sc.tcm_thrust_n, sc.tcm_isp_s,
            "LADEE 2x22 N RCS Thrusters", prev_segment=seg_pre, phase="finite_burn_tcm1",
        )
        segments.extend([seg_pre_trim, seg_tcm])
        maneuvers.append(rec_tcm)
        m_cur = seg_tcm.final_mass
        seg_tlc, jd_p, r_p, v_p = propagate_to_perilune(
            prop, seg_tcm.final_jd, seg_tcm.final_r, seg_tcm.final_v, m_cur,
            max_days=5.5, min_days=0.5, rtol=1e-10, atol=1e-10, dense_step_s=1200.0,
        )
    else:
        seg_tlc, jd_p, r_p, v_p = propagate_to_perilune(
            prop, seg_pm3.final_jd, seg_pm3.final_r, seg_pm3.final_v, m_cur,
            max_days=7.0, min_days=2.0, rtol=1e-10, atol=1e-10, dense_step_s=1200.0,
        )

    # 3-burn Retrograde LOI: LOI-1 (24h, ha ≈ 15,200 km) -> LOI-2 (4h, ha ≈ 2,200 km) -> LOI-3 (235x250 km)
    seg_tlc_trim, seg_loi1, rec_loi1 = _execute_lunar_apsis_burn(
        prop, seg_tlc, jd_p, r_p, v_p, m_cur,
        target_other_alt_km=15200.0, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        phase="finite_burn_loi1", name="LOI-1 (24h Retrograde Capture)", engine_name=sc.engine_name,
    )
    segments.extend([seg_tlc_trim, seg_loi1])
    maneuvers.append(rec_loi1)
    m_cur = seg_loi1.final_mass
    coe_loi1 = _lunar_coe(ephem, seg_loi1.final_jd, seg_loi1.final_r, seg_loi1.final_v)

    seg_c1 = _propagate_to_lunar_apsis(
        prop, seg_loi1.final_jd, seg_loi1.final_r, seg_loi1.final_v, m_cur,
        target_apsis="perilune", min_wait_s=0.6 * coe_loi1["period_s"],
        max_wait_s=1.4 * coe_loi1["period_s"], phase="capture_orbit_24h", dense_step_s=600.0,
    )
    seg_c1_trim, seg_loi2, rec_loi2 = _execute_lunar_apsis_burn(
        prop, seg_c1, seg_c1.final_jd, seg_c1.final_r, seg_c1.final_v, m_cur,
        target_other_alt_km=2200.0, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        phase="finite_burn_loi2", name="LOI-2 (4h Period Reduction)", engine_name=sc.engine_name,
    )
    segments.extend([seg_c1_trim, seg_loi2])
    maneuvers.append(rec_loi2)
    m_cur = seg_loi2.final_mass
    coe_loi2 = _lunar_coe(ephem, seg_loi2.final_jd, seg_loi2.final_r, seg_loi2.final_v)

    seg_c2 = _propagate_to_lunar_apsis(
        prop, seg_loi2.final_jd, seg_loi2.final_r, seg_loi2.final_v, m_cur,
        target_apsis="perilune", min_wait_s=1.6 * coe_loi2["period_s"],
        max_wait_s=2.6 * coe_loi2["period_s"], phase="intermediate_orbit_4h", dense_step_s=180.0,
    )
    seg_c2_trim, seg_loi3, rec_loi3 = _execute_lunar_apsis_burn(
        prop, seg_c2, seg_c2.final_jd, seg_c2.final_r, seg_c2.final_v, m_cur,
        target_other_alt_km=242.0, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        phase="finite_burn_loi3", name="LOI-3 (235x250 km Commissioning)", engine_name=sc.engine_name,
    )
    segments.extend([seg_c2_trim, seg_loi3])
    maneuvers.append(rec_loi3)
    m_cur = seg_loi3.final_mass
    coe_comm = _lunar_coe(ephem, seg_loi3.final_jd, seg_loi3.final_r, seg_loi3.final_v)

    # Commissioning Orbit (12 revs ≈ 1.1 days)
    seg_comm = _propagate_to_lunar_apsis(
        prop, seg_loi3.final_jd, seg_loi3.final_r, seg_loi3.final_v, m_cur,
        target_apsis="apolune", min_wait_s=11.5 * coe_comm["period_s"],
        max_wait_s=13.0 * coe_comm["period_s"], phase="commissioning_orbit_250km", dense_step_s=180.0,
    )

    # OLM-1 (lower perilune to 20 km) & OLM-2 (lower apolune to 60 km ultra-low equatorial retrograde science orbit)
    seg_comm_trim, seg_olm1, rec_olm1 = _execute_lunar_apsis_burn(
        prop, seg_comm, seg_comm.final_jd, seg_comm.final_r, seg_comm.final_v, m_cur,
        target_other_alt_km=22.0, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        phase="finite_burn_olm1", name="OLM-1 (Lower Perilune to 22 km)", engine_name=sc.engine_name,
    )
    segments.extend([seg_comm_trim, seg_olm1])
    maneuvers.append(rec_olm1)
    m_cur = seg_olm1.final_mass

    seg_t_sci = _propagate_to_lunar_apsis(
        prop, seg_olm1.final_jd, seg_olm1.final_r, seg_olm1.final_v, m_cur,
        target_apsis="perilune", min_wait_s=1800.0, max_wait_s=6500.0,
        phase="science_transfer", dense_step_s=120.0,
    )
    seg_t_sci_trim, seg_olm2, rec_olm2 = _execute_lunar_apsis_burn(
        prop, seg_t_sci, seg_t_sci.final_jd, seg_t_sci.final_r, seg_t_sci.final_v, m_cur,
        target_other_alt_km=60.0, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        phase="finite_burn_olm2", name="OLM-2 (20x60 km Ultra-Low Science)", engine_name=sc.engine_name,
    )
    segments.extend([seg_t_sci_trim, seg_olm2])
    maneuvers.append(rec_olm2)
    m_cur = seg_olm2.final_mass
    coe_sci = _lunar_coe(ephem, seg_olm2.final_jd, seg_olm2.final_r, seg_olm2.final_v)

    # Ultra-low equatorial retrograde science orbit (18 revs ≈ 1.4 days)
    seg_sci = _propagate_to_lunar_apsis(
        prop, seg_olm2.final_jd, seg_olm2.final_r, seg_olm2.final_v, m_cur,
        target_apsis="apolune", min_wait_s=17.5 * coe_sci["period_s"],
        max_wait_s=19.0 * coe_sci["period_s"], phase="ultra_low_science_orbit", dense_step_s=120.0,
    )

    # Final Deorbit Burn -> Controlled Far-Side Lunar Impact
    seg_sci_trim, seg_deorb, rec_deorb = _execute_lunar_apsis_burn(
        prop, seg_sci, seg_sci.final_jd, seg_sci.final_r, seg_sci.final_v, m_cur,
        target_other_alt_km=-10.0, thrust_n=sc.tcm_thrust_n, isp_s=sc.tcm_isp_s,
        phase="finite_burn_deorbit", name="Final Deorbit (Far-Side Impact)", engine_name="LADEE 2x22 N RCS Thrusters",
    )
    segments.extend([seg_sci_trim, seg_deorb])
    maneuvers.append(rec_deorb)
    m_cur = seg_deorb.final_mass

    seg_imp = _propagate_to_lunar_surface_impact(
        prop, seg_deorb.final_jd, seg_deorb.final_r, seg_deorb.final_v, m_cur,
        max_wait_s=7200.0, phase="farside_impact", dense_step_s=20.0,
    )
    segments.append(seg_imp)

    imp_lat, imp_lon, imp_alt = _lunar_lat_lon_alt(ephem, seg_imp.final_jd, seg_imp.final_r)
    _, vm_imp = ephem.moon_geocentric_state(seg_imp.final_jd)
    imp_speed = float(np.linalg.norm(seg_imp.final_v - vm_imp))
    total_dv = sum(m.dv_mag_ms for m in maneuvers)
    prop_used = sc.mass_kg - m_cur
    tof_days = seg_imp.final_jd - jd_start

    converged = (
        abs(coe_comm["hp_km"] - 242.0) < 25.0
        and abs(coe_comm["ha_km"] - 242.0) < 35.0
        and abs(coe_sci["inc_deg"] - 157.0) < 3.0
        and coe_sci["hp_km"] < 35.0
        and abs(imp_alt) < 1.0
        and m_cur > sc.dry_mass_kg
    )

    summary = {
        "mission_id": "LADEE",
        "name_cn": "月球大气与尘埃环境探测器 (LADEE)",
        "name_en": "Lunar Atmosphere and Dust Environment Explorer (LADEE)",
        "launch_utc": launch_utc,
        "phasing_start_utc": jd_tdb_to_utc_iso(jd_start),
        "total_tof_days": round(tof_days, 3),
        "loi1_utc": rec_loi1.ignition_utc,
        "loi1_period_hr": round(coe_loi1["period_s"] / 3600.0, 2),
        "comm_hp_km": round(coe_comm["hp_km"], 1),
        "comm_ha_km": round(coe_comm["ha_km"], 1),
        "comm_inc_deg": round(coe_comm["inc_deg"], 2),
        "sci_hp_km": round(coe_sci["hp_km"], 1),
        "sci_ha_km": round(coe_sci["ha_km"], 1),
        "sci_inc_deg": round(coe_sci["inc_deg"], 2),
        "sci_period_min": round(coe_sci["period_min"], 1),
        "impact_utc": jd_tdb_to_utc_iso(seg_imp.final_jd),
        "impact_alt_km": round(imp_alt, 3),
        "impact_lat_deg": round(imp_lat, 2),
        "impact_lon_deg": round(imp_lon, 2),
        "impact_speed_kms": round(imp_speed, 3),
        "spacecraft_dv_ms": round(total_dv, 2),
        "propellant_used_kg": round(prop_used, 2),
        "final_mass_kg": round(m_cur, 2),
        "dry_mass_kg": sc.dry_mass_kg,
        "converged": converged,
    }
    return MissionResult(
        mission_id="LADEE",
        folder_name="LADEE",
        name_cn="月球大气与尘埃环境探测器 (LADEE)",
        name_en="Lunar Atmosphere and Dust Environment Explorer (LADEE)",
        object_id="2013-047A",
        launch_utc=launch_utc,
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
        converged=converged,
        data_cutoff_note="Full lifecycle from 3.5-rev Earth phasing loops through 3-burn retrograde LOI, 235x250 km commissioning, 20x60 km ultra-low equatorial science orbit, and controlled lunar impact.",
    )


# ---------------------------------------------------------------------------
# 4. GRAIL (Ebb 2011-046A & Flow 2011-046B)
# ---------------------------------------------------------------------------

def _fly_grail_spacecraft(
    prop: HPOPPropagator,
    blt_fast: HPOPPropagator,
    prop_nm: HPOPPropagator,
    ephem: DE440Ephemeris,
    sc: SpacecraftConfig,
    jd_tli: float,
    r0_tli: np.ndarray,
    v0_tli: np.ndarray,
    jd_wsb: float,
    r_wsb: np.ndarray,
    v_wsb_in: np.ndarray,
    jd_loi_target: float,
    label: str,
    impact_delay_s: float = 0.0,
) -> tuple[list[PropagationSegment], list[ManeuverRecord], dict[str, Any]]:
    """Propagate one GRAIL twin (Ebb or Flow) from Delta II TLI via Sun-Earth L1 WSB
    through 22 N finite-burn LOI (11.5 hr polar), PRM-1/2 (55 km mapping), XM (23 km),
    and controlled North-Pole impact.
    """
    rm_l, _ = ephem.moon_geocentric_state(jd_loi_target)
    dt_d = jd_loi_target - jd_wsb
    dt_s = dt_d * SECONDS_PER_DAY

    # Stage 1: Smooth Earth+Sun shoot from WSB apogee to Moon
    sol_nm = least_squares(
        lambda v: (
            prop_nm.propagate(
                jd_wsb, r_wsb, v, dt_s, mass_kg=sc.mass_kg,
                rtol=1e-7, atol=1e-7, method="RK45", save_dense=False,
            ).final_r - (rm_l + np.array([0.0, 0.0, 6500.0]))
        ) / 100.0,
        v_wsb_in, bounds=(-1.0, 1.0), diff_step=1e-5, max_nfev=30,
    )
    # Stage 2: 4-body (Earth+Sun+Moon) position continuation
    sol_pos = least_squares(
        lambda v: (
            blt_fast.propagate(
                jd_wsb, r_wsb, v, dt_s, mass_kg=sc.mass_kg,
                rtol=1e-8, atol=1e-8, method="RK45", save_dense=False,
            ).final_r - (rm_l + np.array([0.0, 0.0, 2600.0]))
        ) / 50.0,
        sol_nm.x, bounds=(-1.0, 1.0), diff_step=1e-5, max_nfev=30,
    )
    # Stage 3: Polar perilune targeting (hp=180 km pre-LOI to absorb 40-min 22 N finite burn)
    def res_peri(v: np.ndarray) -> np.ndarray:
        _, jdp, rp_m, vp_m = propagate_to_perilune(
            blt_fast, jd_wsb, r_wsb, v, sc.mass_kg,
            max_days=dt_d + 2.5, min_days=dt_d - 2.5, rtol=1e-8, atol=1e-8,
            method="RK45", save_dense=False,
        )
        rm, vm = ephem.moon_geocentric_state(jdp)
        coe = rv_to_coe(rp_m - rm, vp_m - vm, GM_MOON)
        hp = float(np.linalg.norm(rp_m - rm)) - R_MOON
        return np.array([(hp - 200.0) / 10.0, (coe["inc_deg"] - 89.5) / 0.5, (jdp - jd_loi_target) / 0.05])

    sol_w = least_squares(res_peri, sol_pos.x, bounds=(-1.0, 1.0), diff_step=1e-5, max_nfev=25)
    dv_wsb_eme = sol_w.x - v_wsb_in

    # Forward full-HPOP propagation from TLI to WSB apogee
    m_cur = sc.mass_kg
    segments: list[PropagationSegment] = []
    maneuvers: list[ManeuverRecord] = []

    seg_out = prop.propagate(
        jd_tli, r0_tli, v0_tli, (jd_wsb - jd_tli) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="wsb_outbound", rtol=1e-10, atol=1e-10, dense_step_s=21600.0,
    )
    seg_tcm_w, rec_tcm_w, seg_out_trim = prop.execute_targeted_finite_burn(
        f"TCM-WSB ({label} L1 Apogee)", seg_out.final_jd, seg_out.final_r, seg_out.final_v,
        m_cur, dv_wsb_eme, "EME2000", sc.main_thrust_n, sc.isp_s,
        sc.engine_name, prev_segment=seg_out, phase="finite_burn_wsb_tcm",
    )
    segments.extend([seg_out_trim, seg_tcm_w])
    maneuvers.append(rec_tcm_w)
    m_cur = seg_tcm_w.final_mass

    # Propagate to 4 days before LOI and execute small TCM-3 in FULL 8x8 HPOP for exact polar perilune!
    jd_tcm3 = jd_loi_target - 4.0
    seg_in1 = prop.propagate(
        seg_tcm_w.final_jd, seg_tcm_w.final_r, seg_tcm_w.final_v,
        (jd_tcm3 - seg_tcm_w.final_jd) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="wsb_inbound", rtol=1e-10, atol=1e-10, dense_step_s=21600.0,
    )
    r_t3, v_t3, jd_t3 = seg_in1.final_r, seg_in1.final_v, seg_in1.final_jd

    def res_tcm3(dv_eme: np.ndarray) -> np.ndarray:
        _, jdp, rp_m, vp_m = propagate_to_perilune(
            prop, jd_t3, r_t3, v_t3 + dv_eme, m_cur,
            max_days=6.5, min_days=1.5, rtol=1e-9, atol=1e-9, method="RK45", save_dense=False,
        )
        rm, vm = ephem.moon_geocentric_state(jdp)
        coe = rv_to_coe(rp_m - rm, vp_m - vm, GM_MOON)
        hp = float(np.linalg.norm(rp_m - rm)) - R_MOON
        return np.array([(hp - 200.0) / 5.0, (coe["inc_deg"] - 89.5) / 0.25, (jdp - jd_loi_target) / 0.05])

    sol_t3 = least_squares(res_tcm3, np.zeros(3), bounds=(-0.18, 0.18), diff_step=1e-5, ftol=1e-5, xtol=1e-5, max_nfev=25)
    seg_tcm3, rec_tcm3, seg_in1_trim = prop.execute_targeted_finite_burn(
        f"TCM-3 ({label} Lunar Approach)", jd_t3, r_t3, v_t3,
        m_cur, sol_t3.x, "EME2000", sc.tcm_thrust_n, sc.tcm_isp_s,
        sc.engine_name, prev_segment=seg_in1, phase="finite_burn_tcm3",
    )
    segments.extend([seg_in1_trim, seg_tcm3])
    maneuvers.append(rec_tcm3)
    m_cur = seg_tcm3.final_mass

    seg_app, jd_p, r_p, v_p = propagate_to_perilune(
        prop, seg_tcm3.final_jd, seg_tcm3.final_r, seg_tcm3.final_v, m_cur,
        max_days=6.5, min_days=1.5, rtol=1e-10, atol=1e-10, dense_step_s=1800.0,
    )

    # LOI (~40 min, 22 N finite burn -> 11.5 hr polar orbit, ha ≈ 7,280 km)
    seg_app_trim, seg_loi, rec_loi = _execute_lunar_apsis_burn(
        prop, seg_app, jd_p, r_p, v_p, m_cur,
        target_other_alt_km=7280.0, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        phase="finite_burn_loi", name=f"LOI ({label} 11.5h Capture)", engine_name=sc.engine_name,
        max_burn_s=6500.0,
    )
    segments.extend([seg_app_trim, seg_loi])
    maneuvers.append(rec_loi)
    m_cur = seg_loi.final_mass
    coe_loi = _lunar_coe(ephem, seg_loi.final_jd, seg_loi.final_r, seg_loi.final_v)

    # Apolune perilune trim to 120 km before multi-burn PRM (minimizes 22 N finite-burn gravity loss!)
    seg_a1 = _propagate_to_lunar_apsis(
        prop, seg_loi.final_jd, seg_loi.final_r, seg_loi.final_v, m_cur,
        target_apsis="apolune", min_wait_s=0.25 * coe_loi["period_s"],
        max_wait_s=0.85 * coe_loi["period_s"], phase="capture_orbit_11.5h", dense_step_s=300.0,
    )
    seg_a1_trim, seg_ptrim, rec_ptrim = _execute_lunar_apsis_burn(
        prop, seg_a1, seg_a1.final_jd, seg_a1.final_r, seg_a1.final_v, m_cur,
        target_other_alt_km=165.0, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        phase="finite_burn_peri_trim", name=f"Perilune Trim ({label})", engine_name=sc.engine_name,
    )
    segments.extend([seg_a1_trim, seg_ptrim])
    maneuvers.append(rec_ptrim)
    m_cur = seg_ptrim.final_mass

    # PRM-1 (11.5 hr -> 5.0 hr, ha ≈ 3,000 km)
    seg_c1 = _propagate_to_lunar_apsis(
        prop, seg_ptrim.final_jd, seg_ptrim.final_r, seg_ptrim.final_v, m_cur,
        target_apsis="perilune", min_wait_s=0.25 * coe_loi["period_s"],
        max_wait_s=0.90 * coe_loi["period_s"], phase="capture_orbit_inbound", dense_step_s=300.0,
    )
    seg_c1_trim, seg_prm1, rec_prm1 = _execute_lunar_apsis_burn(
        prop, seg_c1, seg_c1.final_jd, seg_c1.final_r, seg_c1.final_v, m_cur,
        target_other_alt_km=3000.0, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        phase="finite_burn_prm1", name=f"PRM-1 ({label} 5h Orbit)", engine_name=sc.engine_name,
        max_burn_s=6500.0,
    )
    segments.extend([seg_c1_trim, seg_prm1])
    maneuvers.append(rec_prm1)
    m_cur = seg_prm1.final_mass
    coe_prm1 = _lunar_coe(ephem, seg_prm1.final_jd, seg_prm1.final_r, seg_prm1.final_v)

    # PRM-2 (5.0 hr -> 2.7 hr, ha ≈ 750 km)
    seg_c2 = _propagate_to_lunar_apsis(
        prop, seg_prm1.final_jd, seg_prm1.final_r, seg_prm1.final_v, m_cur,
        target_apsis="perilune", min_wait_s=0.6 * coe_prm1["period_s"],
        max_wait_s=1.4 * coe_prm1["period_s"], phase="period_reduction_5h", dense_step_s=180.0,
    )
    seg_c2_trim, seg_prm2, rec_prm2 = _execute_lunar_apsis_burn(
        prop, seg_c2, seg_c2.final_jd, seg_c2.final_r, seg_c2.final_v, m_cur,
        target_other_alt_km=750.0, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        phase="finite_burn_prm2", name=f"PRM-2 ({label} 2.7h Orbit)", engine_name=sc.engine_name,
        max_burn_s=6500.0,
    )
    segments.extend([seg_c2_trim, seg_prm2])
    maneuvers.append(rec_prm2)
    m_cur = seg_prm2.final_mass
    coe_prm2 = _lunar_coe(ephem, seg_prm2.final_jd, seg_prm2.final_r, seg_prm2.final_v)

    # PRM-3 (2.7 hr -> 55 km polar gravity-mapping orbit)
    seg_c3 = _propagate_to_lunar_apsis(
        prop, seg_prm2.final_jd, seg_prm2.final_r, seg_prm2.final_v, m_cur,
        target_apsis="perilune", min_wait_s=0.6 * coe_prm2["period_s"],
        max_wait_s=1.4 * coe_prm2["period_s"], phase="period_reduction_2.7h", dense_step_s=180.0,
    )
    seg_c3_trim, seg_prm3, rec_prm3 = _execute_lunar_apsis_burn(
        prop, seg_c3, seg_c3.final_jd, seg_c3.final_r, seg_c3.final_v, m_cur,
        target_other_alt_km=55.0, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        phase="finite_burn_prm3", name=f"PRM-3 ({label} 55 km Mapping)", engine_name=sc.engine_name,
        max_burn_s=6500.0,
    )
    segments.extend([seg_c3_trim, seg_prm3])
    maneuvers.append(rec_prm3)
    m_cur = seg_prm3.final_mass
    coe_map = _lunar_coe(ephem, seg_prm3.final_jd, seg_prm3.final_r, seg_prm3.final_v)

    # Primary 55 km Polar Gravity Mapping (16 revs)
    seg_map55 = _propagate_to_lunar_apsis(
        prop, seg_prm3.final_jd, seg_prm3.final_r, seg_prm3.final_v, m_cur,
        target_apsis="apolune", min_wait_s=15.5 * coe_map["period_s"],
        max_wait_s=17.0 * coe_map["period_s"], phase="gravity_mapping_55km", dense_step_s=180.0,
    )

    # Extended Mission Lowering -> 23 km ultra-low polar gravity orbit
    seg_map55_trim, seg_xm1, rec_xm1 = _execute_lunar_apsis_burn(
        prop, seg_map55, seg_map55.final_jd, seg_map55.final_r, seg_map55.final_v, m_cur,
        target_other_alt_km=23.0, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        phase="finite_burn_xm1", name=f"XM-1 ({label} Lower Perilune to 23 km)", engine_name=sc.engine_name,
    )
    segments.extend([seg_map55_trim, seg_xm1])
    maneuvers.append(rec_xm1)
    m_cur = seg_xm1.final_mass

    seg_txm = _propagate_to_lunar_apsis(
        prop, seg_xm1.final_jd, seg_xm1.final_r, seg_xm1.final_v, m_cur,
        target_apsis="perilune", min_wait_s=1800.0, max_wait_s=6000.0,
        phase="extended_transfer_23km", dense_step_s=120.0,
    )
    seg_txm_trim, seg_xm2, rec_xm2 = _execute_lunar_apsis_burn(
        prop, seg_txm, seg_txm.final_jd, seg_txm.final_r, seg_txm.final_v, m_cur,
        target_other_alt_km=25.0, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        phase="finite_burn_xm2", name=f"XM-2 ({label} 23 km Extended Mapping)", engine_name=sc.engine_name,
    )
    segments.extend([seg_txm_trim, seg_xm2])
    maneuvers.append(rec_xm2)
    m_cur = seg_xm2.final_mass
    coe_xm = _lunar_coe(ephem, seg_xm2.final_jd, seg_xm2.final_r, seg_xm2.final_v)

    seg_xm = prop.propagate(
        seg_xm2.final_jd, seg_xm2.final_r, seg_xm2.final_v, 8.0 * coe_xm["period_s"] + impact_delay_s,
        mass_kg=m_cur, phase="extended_mapping_23km", rtol=1e-10, atol=1e-10, dense_step_s=120.0,
    )
    segments.append(seg_xm)

    # Align to exact South Pole crossing (lat ≈ -89°) so grazing deorbit impacts North Pole (~+75° to +88°)!
    def south_pole_ev(t_s: float, y: np.ndarray) -> float:
        jd = seg_xm.final_jd + t_s / SECONDS_PER_DAY
        rm, vm = ephem.moon_geocentric_state(jd)
        r_bf = moon_rotation_matrix(jd) @ (y[:3] - rm)
        v_bf = moon_rotation_matrix(jd) @ (y[3:6] - vm)
        return float(v_bf[2]) if r_bf[2] < -500.0 else -1.0

    south_pole_ev.terminal = True
    south_pole_ev.direction = 1.0
    seg_align = prop.propagate(
        seg_xm.final_jd, seg_xm.final_r, seg_xm.final_v, 1.5 * coe_xm["period_s"],
        mass_kg=m_cur, phase="deorbit_align", rtol=1e-10, atol=1e-10, dense_step_s=60.0,
        events=[south_pole_ev],
    )
    seg_align_trim, seg_deorb, rec_deorb = _execute_lunar_apsis_burn(
        prop, seg_align, seg_align.final_jd, seg_align.final_r, seg_align.final_v, m_cur,
        target_other_alt_km=-1.2, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        phase="finite_burn_deorbit", name=f"Deorbit ({label} North-Pole Impact)", engine_name=sc.engine_name,
    )
    segments.extend([seg_align_trim, seg_deorb])
    maneuvers.append(rec_deorb)
    m_cur = seg_deorb.final_mass

    seg_imp = _propagate_to_lunar_surface_impact(
        prop, seg_deorb.final_jd, seg_deorb.final_r, seg_deorb.final_v, m_cur,
        max_wait_s=7200.0, phase="north_pole_impact", dense_step_s=20.0,
    )
    segments.append(seg_imp)

    imp_lat, imp_lon, imp_alt = _lunar_lat_lon_alt(ephem, seg_imp.final_jd, seg_imp.final_r)
    _, vm_imp = ephem.moon_geocentric_state(seg_imp.final_jd)
    imp_speed = float(np.linalg.norm(seg_imp.final_v - vm_imp))
    rmax_km = max(float(np.max(np.linalg.norm(s.r_km, axis=1))) for s in segments)

    metrics = {
        "loi_utc": rec_loi.ignition_utc,
        "loi_dv_ms": round(rec_loi.dv_mag_ms, 2),
        "loi_period_hr": round(coe_loi["period_s"] / 3600.0, 2),
        "wsb_apogee_km": round(rmax_km, 0),
        "map_hp_km": round(coe_map["hp_km"], 1),
        "map_ha_km": round(coe_map["ha_km"], 1),
        "map_inc_deg": round(coe_map["inc_deg"], 2),
        "xm_hp_km": round(coe_xm["hp_km"], 1),
        "xm_ha_km": round(coe_xm["ha_km"], 1),
        "impact_utc": jd_tdb_to_utc_iso(seg_imp.final_jd),
        "impact_alt_km": round(imp_alt, 3),
        "impact_lat_deg": round(imp_lat, 2),
        "impact_lon_deg": round(imp_lon, 2),
        "impact_speed_kms": round(imp_speed, 3),
        "spacecraft_dv_ms": round(sum(m.dv_mag_ms for m in maneuvers), 2),
        "propellant_used_kg": round(sc.mass_kg - m_cur, 2),
        "final_mass_kg": round(m_cur, 2),
        "tof_days": round(seg_imp.final_jd - jd_tli, 3),
    }
    return segments, maneuvers, metrics


def run_grail_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> MissionResult:
    """Reconstruct GRAIL (Ebb 2011-046A & Flow 2011-046B) full lifecycle:
    Sun-Earth L1 WSB Ballistic Lunar Transfer (~1.45M km, 112 d) -> Twin 22 N finite-burn LOI-A/B
    (25 hr stagger, 11.5 hr polar) -> PRM-1/2 (55 km polar formation) -> XM (23 km) -> North-Pole impact.
    """
    sc = GRAIL_SC
    fm = HPOPForceModel(ephem, earth_grav, moon_grav, sc, ForceModelConfig(earth_degree=8, moon_degree=8))
    prop = HPOPPropagator(fm)
    blt_fast = HPOPPropagator(HPOPForceModel(ephem, earth_grav, moon_grav, sc, ForceModelConfig(
        earth_degree=2, moon_degree=0, use_earth_harmonics=False, use_moon=True,
        use_moon_harmonics=False, use_sun_and_planets=True, use_srp=False, use_drag=False, use_relativity=False,
    )))
    prop_nm = HPOPPropagator(HPOPForceModel(ephem, earth_grav, moon_grav, sc, ForceModelConfig(
        earth_degree=2, moon_degree=0, use_earth_harmonics=False, use_moon=False,
        use_moon_harmonics=False, use_sun_and_planets=True, use_srp=False, use_drag=False, use_relativity=False,
    )))

    launch_utc = "2011-09-10T13:08:52.775Z"
    jd_tli = utc_to_jd_tdb("2011-09-10T13:50:00Z")
    jd_wsb = jd_tli + 56.0
    jd_loi_a = utc_to_jd_tdb("2011-12-31T21:21:00Z")
    jd_loi_b = utc_to_jd_tdb("2012-01-01T22:05:00Z")

    r_sun_mid, _ = ephem.sun_geocentric_state(jd_wsb)
    u_sun = r_sun_mid / np.linalg.norm(r_sun_mid)
    z_ecl = np.array([0.0, -math.sin(math.radians(23.44)), math.cos(math.radians(23.44))])
    y_ecl = np.cross(z_ecl, u_sun)
    y_ecl /= np.linalg.norm(y_ecl)

    az = math.radians(-29.0)
    r_wsb = 1.50e6 * (math.cos(az) * u_sun + math.sin(az) * y_ecl)
    u_ap = r_wsb / np.linalg.norm(r_wsb)
    u_p = -u_ap
    rp_e = R_EARTH + 300.0

    # Shared Delta II 7920H-10 outbound WSB leg from Earth parking orbit (300 km) to ~1.48M km Sun-Earth L1 node
    u_v0 = np.cross(z_ecl, u_p)
    u_v0 /= np.linalg.norm(u_v0)
    vp_tli = math.sqrt(2.0 * GM_EARTH / rp_e - 0.655)
    r0_tli = rp_e * u_p
    v0_tli = vp_tli * u_v0
    s_out_ref = prop.propagate(
        jd_tli, r0_tli, v0_tli, (jd_wsb - jd_tli) * SECONDS_PER_DAY,
        mass_kg=sc.mass_kg, rtol=1e-10, atol=1e-10, method="DOP853", save_dense=False,
    )
    r_wsb = s_out_ref.final_r.copy()
    v_wsb_in = s_out_ref.final_v.copy()

    # Fly GRAIL-A (Ebb, Primary) and GRAIL-B (Flow, Companion Branch arriving 24.7 hr later)
    segs_ebb, mns_ebb, met_ebb = _fly_grail_spacecraft(
        prop, blt_fast, prop_nm, ephem, sc,
        jd_tli, r0_tli, v0_tli, jd_wsb, r_wsb, v_wsb_in,
        jd_loi_a, label="Ebb", impact_delay_s=0.0,
    )
    segs_flow, mns_flow, met_flow = _fly_grail_spacecraft(
        prop, blt_fast, prop_nm, ephem, sc,
        jd_tli, r0_tli, v0_tli, jd_wsb, r_wsb, v_wsb_in,
        jd_loi_b, label="Flow", impact_delay_s=30.0,
    )

    branch_flow = SpacecraftBranch(
        branch_id="GRAIL_Flow",
        name_cn="GRAIL-B (Flow 编队伴星)",
        name_en="GRAIL-B (Flow)",
        role="companion",
        sc_config=sc,
        segments=segs_flow,
        maneuvers=mns_flow,
        color="#f59e0b",
        summary=met_flow,
    )

    converged = (
        met_ebb["wsb_apogee_km"] > 1.2e6
        and abs(met_ebb["map_hp_km"] - 55.0) < 25.0
        and abs(met_ebb["map_ha_km"] - 55.0) < 30.0
        and abs(met_ebb["map_inc_deg"] - 89.5) < 3.0
        and abs(met_ebb["impact_alt_km"]) < 1.0
        and met_ebb["impact_lat_deg"] > 50.0
        and met_ebb["final_mass_kg"] > sc.dry_mass_kg
        and met_flow["final_mass_kg"] > sc.dry_mass_kg
        and abs(met_flow["impact_alt_km"]) < 1.0
    )

    summary = {
        "mission_id": "GRAIL",
        "name_cn": "圣杯号双星 (GRAIL Ebb & Flow)",
        "name_en": "GRAIL (Ebb & Flow)",
        "launch_utc": launch_utc,
        "total_tof_days": met_ebb["tof_days"],
        "wsb_apogee_km": met_ebb["wsb_apogee_km"],
        "ebb_loi_utc": met_ebb["loi_utc"],
        "ebb_loi_dv_ms": met_ebb["loi_dv_ms"],
        "flow_loi_utc": met_flow["loi_utc"],
        "flow_loi_dv_ms": met_flow["loi_dv_ms"],
        "map_hp_km": met_ebb["map_hp_km"],
        "map_ha_km": met_ebb["map_ha_km"],
        "map_inc_deg": met_ebb["map_inc_deg"],
        "xm_hp_km": met_ebb["xm_hp_km"],
        "xm_ha_km": met_ebb["xm_ha_km"],
        "impact_utc": met_ebb["impact_utc"],
        "impact_alt_km": met_ebb["impact_alt_km"],
        "impact_lat_deg": met_ebb["impact_lat_deg"],
        "impact_lon_deg": met_ebb["impact_lon_deg"],
        "impact_speed_kms": met_ebb["impact_speed_kms"],
        "flow_impact_lat_deg": met_flow["impact_lat_deg"],
        "spacecraft_dv_ms": met_ebb["spacecraft_dv_ms"],
        "flow_spacecraft_dv_ms": met_flow["spacecraft_dv_ms"],
        "propellant_used_kg": met_ebb["propellant_used_kg"],
        "final_mass_kg": met_ebb["final_mass_kg"],
        "flow_final_mass_kg": met_flow["final_mass_kg"],
        "dry_mass_kg": sc.dry_mass_kg,
        "converged": converged,
    }
    return MissionResult(
        mission_id="GRAIL",
        folder_name="GRAIL",
        name_cn="圣杯号双星 (GRAIL Ebb & Flow)",
        name_en="GRAIL (Ebb & Flow)",
        object_id="2011-046A",
        launch_utc=launch_utc,
        sc_config=sc,
        segments=segs_ebb,
        maneuvers=mns_ebb,
        branches=[branch_flow],
        summary=summary,
        converged=converged,
        data_cutoff_note="Full lifecycle for twin GRAIL spacecraft (Ebb primary + Flow companion branch): Sun-Earth L1 WSB BLT (~1.45M km), staggered 22 N finite-burn LOI-A/B, 55 km polar gravity formation, 23 km extended mission, and controlled north-pole twin impact.",
    )
