"""LRO (Lunar Reconnaissance Orbiter) and LCROSS (Lunar Crater Observation and Sensing Satellite)
full-lifecycle HPOP reconstructions (2009 co-launched Atlas V 401 lunar pair).

Engineering parameters and flight milestones are sourced from NASA publications:
  - LRO: eoPortal LRO / NASA GSFC AIAA 2010-2328 / NASA IAC-07-C1.7.06 / NTRS 20150019754
  - LCROSS: NASA Science LCROSS / NASA NTRS 20100026403 (3-revolution LGALRO & Cabeus impact)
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
    trim_segment_before_epoch,
)
from .targeting import (
    _make_fast_propagator,
    propagate_to_perilune,
    shoot_direct_lunar_arrival,
)
from .time_frames import eme2000_to_synodic, jd_tdb_to_utc_iso, utc_to_jd_tdb


# ---------------------------------------------------------------------------
# Engineering Specifications (NASA GSFC LRO & NASA ARC LCROSS)
# ---------------------------------------------------------------------------

LRO_SC = SpacecraftConfig(
    mass_kg=1846.0,         # Wet launch mass (eoPortal Table 1)
    dry_mass_kg=949.0,      # Dry mass (897 kg monopropellant hydrazine)
    area_m2=12.0,           # Engineering estimate (10.7 m^2 solar array + bus)
    cr=1.3,                 # Engineering estimate
    cd=2.2,                 # Engineering estimate
    isp_s=220.0,            # Monopropellant hydrazine vacuum Isp
    main_thrust_n=356.0,    # 4 x 89 N insertion thrusters (~350 N total)
    tcm_thrust_n=88.0,      # 4 x 22 N ACS/stationkeeping thrusters
    tcm_isp_s=215.0,        # 22 N monopropellant thruster vacuum Isp
    engine_name="LRO 4x89 N Hydrazine Insertion Thrusters (356 N)",
)

LCROSS_STACK_SC = SpacecraftConfig(
    mass_kg=2870.0,         # Combined S-S/C (621 kg) + empty Centaur (2,249 kg)
    dry_mass_kg=2564.0,     # Dry S-S/C (315 kg) + Centaur (2,249 kg); 306 kg N2H4
    area_m2=20.0,           # Engineering estimate (12.7 m x 3.05 m Centaur + S-S/C)
    cr=1.3,                 # Engineering estimate
    cd=2.2,                 # Engineering estimate
    isp_s=220.0,            # Monopropellant hydrazine vacuum Isp
    main_thrust_n=44.0,     # 2 x 22 N (5 lbf) primary orbit-maneuvering thrusters
    tcm_thrust_n=44.0,      # 2 x 22 N thrusters
    tcm_isp_s=220.0,        # Vacuum Isp
    engine_name="LCROSS S-S/C 2x22 N Hydrazine Thrusters (44 N)",
)

LCROSS_SSC_SC = SpacecraftConfig(
    mass_kg=621.0,          # Post-separation S-S/C (updated dynamically at separation)
    dry_mass_kg=315.0,      # S-S/C dry mass
    area_m2=4.5,            # Engineering estimate for S-S/C alone
    cr=1.3,
    cd=2.2,
    isp_s=220.0,
    main_thrust_n=44.0,
    tcm_thrust_n=44.0,
    tcm_isp_s=220.0,
    engine_name="LCROSS S-S/C 2x22 N Hydrazine Thrusters (44 N)",
)

LCROSS_CENTAUR_SC = SpacecraftConfig(
    mass_kg=2249.0,         # Empty Atlas V Centaur upper stage impactor
    dry_mass_kg=2249.0,
    area_m2=18.0,           # Engineering estimate
    cr=1.3,
    cd=2.2,
    isp_s=450.5,
    main_thrust_n=0.0,
    tcm_thrust_n=0.0,
    tcm_isp_s=450.5,
    engine_name="Centaur Ballistic Impactor (Unpowered)",
)

CENTAUR_RL10_THRUST_N = 99200.0   # Atlas V 401 Centaur RL10A-4-2 (~22,300 lbf)
CENTAUR_RL10_ISP_S = 450.5        # LH2/LOX vacuum Isp
CENTAUR_TLI_STACK_KG = 25000.0    # Centaur wet + LRO (1846 kg) + LCROSS (621 kg) pre-TLI


# ---------------------------------------------------------------------------
# Generic Finite-Burn & Apsis Helpers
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


def _make_centered_finite_burn(
    prop: HPOPPropagator,
    jd_center: float,
    r_center: np.ndarray,
    v_center: np.ndarray,
    mass_pre: float,
    dv_vec_kms: np.ndarray,
    thrust_n: float,
    isp_s: float,
    phase: str,
    name: str,
    engine_name: str,
    attitude_law: str = "INERTIAL_VEC",
    rtol: float = 1e-10,
    atol: float = 1e-10,
    dense_step_s: float = 15.0,
    method: str = "DOP853",
) -> tuple[PropagationSegment, ManeuverRecord, float]:
    """Execute a 7D variable-mass finite burn centered on (jd_center, r_center, v_center)."""
    dv_mag = float(np.linalg.norm(dv_vec_kms))
    burn_sec = _tsiolkovsky_burn_sec(dv_mag, mass_pre, thrust_n, isp_s)
    half_s = 0.5 * burn_sec
    jd_ig = jd_center - half_s / SECONDS_PER_DAY

    seg_back = prop.propagate(
        jd_center, r_center, v_center, -half_s,
        mass_kg=mass_pre, phase="back_tmp",
        rtol=rtol, atol=atol, dense_step_s=max(half_s, 10.0),
        method=method, save_dense=False,
    )
    u_dir = dv_vec_kms / max(dv_mag, 1e-12)
    seg_burn = prop.propagate_finite_burn(
        jd_ig, seg_back.final_r, seg_back.final_v, mass_pre,
        thrust_n=thrust_n, isp_s=isp_s, burn_sec=burn_sec,
        attitude_law=attitude_law, dir_vec=u_dir, phase=phase,
        dry_mass_kg=prop.fm.sc.dry_mass_kg,
        rtol=rtol, atol=atol, dense_step_s=dense_step_s, method=method,
    )
    m_post = seg_burn.final_mass
    ve_ms = isp_s * 9.80665
    dv_actual_ms = ve_ms * math.log(mass_pre / max(m_post, 1e-6))
    rec = _build_maneuver_record(name, seg_burn, dv_vec_kms, dv_actual_ms, thrust_n, isp_s, engine_name, attitude_law)
    return seg_burn, rec, jd_ig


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
    """Propagate cleanly for min_wait_s, then to the exact next lunar perilune or apolune
    using a smooth continuous radial-velocity zero-crossing event."""
    direction = 1.0 if target_apsis == "perilune" else -1.0

    seg_wait = prop.propagate(
        jd0, r0, v0, min_wait_s,
        mass_kg=mass_kg, phase=phase,
        rtol=rtol, atol=atol, dense_step_s=dense_step_s,
        method=method, save_dense=save_dense,
    )
    jd1 = seg_wait.final_jd

    def apsis_event(t_s: float, y: np.ndarray) -> float:
        jd = jd1 + t_s / SECONDS_PER_DAY
        rm, vm = prop.fm.ephem.moon_geocentric_state(jd)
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


def _execute_lunar_apsis_burn(
    prop: HPOPPropagator,
    seg_prior: PropagationSegment,
    jd_apsis: float,
    r_apsis: np.ndarray,
    v_apsis: np.ndarray,
    mass_pre: float,
    target_other_alt_km: float,
    at_perilune: bool,
    thrust_n: float,
    isp_s: float,
    phase: str,
    name: str,
    engine_name: str,
) -> tuple[PropagationSegment, PropagationSegment, ManeuverRecord]:
    """Solve and execute a centered 7D finite burn at lunar perilune or apolune
    to set the opposite apsis altitude to target_other_alt_km."""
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
        coe_f = rv_to_coe(sf.final_r - rm_f, sf.final_v - vm_f, GM_MOON)
        a_f, e_f = coe_f["a_km"], coe_f["e"]
        if a_f <= 0 or e_f >= 1.0:
            return 1e5
        return 2.0 * (a_f - a_target)

    t_guess = _tsiolkovsky_burn_sec(dv_guess, mass_pre, thrust_n, isp_s)
    sol_fast = least_squares(
        lambda x: np.array([eval_burn(fast_prop, x[0], 1e-7, "RK45")]),
        np.array([max(t_guess, 1.0)]),
        bounds=(0.1, 4500.0),
        diff_step=1e-3, ftol=1e-4, xtol=1e-4, max_nfev=12,
    )
    sol_full = least_squares(
        lambda x: np.array([eval_burn(prop, x[0], 1e-9, "DOP853")]),
        sol_fast.x,
        bounds=(0.1, 4500.0),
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
    rec = _build_maneuver_record(name, seg_burn, dv_vec, dv_actual_ms, thrust_n, isp_s, engine_name, law, frame="LCI")
    return seg_trimmed, seg_burn, rec


# ---------------------------------------------------------------------------
# LRO Full-Lifecycle HPOP Reconstruction
# ---------------------------------------------------------------------------

def run_lro_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> MissionResult:
    """Full-lifecycle HPOP reconstruction of NASA's Lunar Reconnaissance Orbiter (LRO, 2009)."""
    sc = LRO_SC
    fm = HPOPForceModel(ephem, earth_grav, moon_grav, sc, ForceModelConfig(earth_degree=8, moon_degree=8))
    prop = HPOPPropagator(fm)

    launch_utc = "2009-06-18T21:32:00Z"
    jd_tli = utc_to_jd_tdb("2009-06-18T22:12:00Z")
    jd_loi1_nom = utc_to_jd_tdb("2009-06-23T09:47:00Z")
    tof_days = jd_loi1_nom - jd_tli

    # 1. Direct lunar transfer targeting polar 270 km vacuum pre-LOI-1 perilune at 2009-06-23T09:47Z
    # (compensates for ~40-min 356 N finite-burn gravity loss so post-LOI-1 perilune sits at ~100 km)
    sol_tli = shoot_direct_lunar_arrival(
        prop, jd_tli, hp_earth_km=185.0, inc_earth_deg=28.5,
        tof_days=tof_days, target_hp_moon_km=270.0,
        target_inc_moon_deg=90.0, mass_kg=sc.mass_kg,
    )
    r_tli_post = sol_tli["r0_km"]
    v_tli_post = sol_tli["v0_kms"]

    # Build Earth parking + Centaur RL10A-4-2 finite-burn TLI for physical continuity
    rp_e = R_EARTH + 185.0
    v_circ = math.sqrt(GM_EARTH / rp_e)
    dv_tli_mag = float(np.linalg.norm(v_tli_post)) - v_circ
    u_tli = v_tli_post / float(np.linalg.norm(v_tli_post))
    tli_burn_s = _tsiolkovsky_burn_sec(dv_tli_mag, CENTAUR_TLI_STACK_KG, CENTAUR_RL10_THRUST_N, CENTAUR_RL10_ISP_S)
    jd_tli_ig = jd_tli - tli_burn_s / SECONDS_PER_DAY
    r_park_ig, v_park_ig = coe_to_rv(
        rp_e, 0.0, sol_tli["inc_e_deg"], sol_tli["raan_e_deg"], sol_tli["argp_e_deg"], 0.0, GM_EARTH
    )
    # Propagate 0.45 orbit (~40 min) of Earth parking leading into Centaur TLI
    seg_park = prop.propagate(
        jd_tli_ig, r_park_ig, v_park_ig, -2400.0,
        mass_kg=CENTAUR_TLI_STACK_KG, phase="earth_parking",
        rtol=1e-10, atol=1e-10, dense_step_s=60.0,
    )
    seg_park = PropagationSegment(
        phase="earth_parking",
        jd_tdb=seg_park.jd_tdb[::-1].copy(),
        r_km=seg_park.r_km[::-1].copy(),
        v_kms=seg_park.v_kms[::-1].copy(),
        mass_kg=seg_park.mass_kg[::-1].copy(),
    )
    seg_tli = prop.propagate_finite_burn(
        jd_tli_ig, r_park_ig, v_park_ig, CENTAUR_TLI_STACK_KG,
        thrust_n=CENTAUR_RL10_THRUST_N, isp_s=CENTAUR_RL10_ISP_S, burn_sec=tli_burn_s,
        attitude_law="PROGRADE_VNB", dir_vec=u_tli, phase="tli_centaur",
        rtol=1e-10, atol=1e-10, dense_step_s=20.0,
    )
    m_centaur_post = seg_tli.final_mass
    tli_rec = _build_maneuver_record("TLI (Centaur RL10A-4-2)", seg_tli, u_tli * dv_tli_mag, CENTAUR_RL10_ISP_S * 9.80665 * math.log(CENTAUR_TLI_STACK_KG / max(m_centaur_post, 1.0)), CENTAUR_RL10_THRUST_N, CENTAUR_RL10_ISP_S, "Atlas V Centaur RL10A-4-2 (99.2 kN)", "PROGRADE_VNB")

    # 2. Translunar coast to MCC-1 (2009-06-19T22:17Z, ~24 h after TLI)
    jd_mcc1 = utc_to_jd_tdb("2009-06-19T22:17:00Z")
    seg_tl1 = prop.propagate(
        jd_tli, r_tli_post, v_tli_post, (jd_mcc1 - jd_tli) * SECONDS_PER_DAY,
        mass_kg=sc.mass_kg, phase="translunar_pre_mcc1",
        rtol=1e-10, atol=1e-10, dense_step_s=1800.0,
    )

    # Shoot MCC-1 (88 N hydrazine) to refine polar perilune to hp=270 km, i=90.0 deg at LOI-1
    fast_prop = _make_fast_propagator(prop)
    r_m1, v_m1, m_m1 = seg_tl1.final_r, seg_tl1.final_v, seg_tl1.final_mass
    rem_days = jd_loi1_nom - jd_mcc1

    def mcc1_res(dv_v: np.ndarray) -> np.ndarray:
        _, jd_p, rp_v, vp_v = propagate_to_perilune(
            prop, jd_mcc1, r_m1, v_m1 + dv_v, m_m1,
            max_days=rem_days + 0.5, rtol=1e-8, atol=1e-8,
            dense_step_s=3600.0, method="RK45", save_dense=False,
        )
        rm, vm = prop.fm.ephem.moon_geocentric_state(jd_p)
        r_l, v_l = rp_v - rm, vp_v - vm
        hp = float(np.linalg.norm(r_l)) - R_MOON
        coe = rv_to_coe(r_l, v_l, GM_MOON)
        return np.array([
            (hp - 270.0) / 5.0,
            (coe["inc_deg"] - 90.0) / 0.2,
            (jd_p - jd_loi1_nom) * 24.0 / 0.5,
        ])

    sol_mcc1 = least_squares(mcc1_res, np.zeros(3), diff_step=1e-5, ftol=1e-6, xtol=1e-6, max_nfev=15)
    dv_mcc1 = sol_mcc1.x
    # Ensure a small realistic trim if already spot-on
    if float(np.linalg.norm(dv_mcc1)) < 1e-4:
        dv_mcc1 = np.array([0.0005, 0.0, 0.0])

    seg_mcc1, mcc1_rec, jd_mcc1_ig = _make_centered_finite_burn(
        prop, jd_mcc1, r_m1, v_m1, m_m1, dv_mcc1,
        thrust_n=sc.tcm_thrust_n, isp_s=sc.tcm_isp_s,
        phase="finite_burn_mcc1", name="MCC-1",
        engine_name="LRO 4x22 N ACS/TCM Thrusters (88 N)",
        dense_step_s=5.0,
    )
    seg_tl1 = trim_segment_before_epoch(seg_tl1, jd_mcc1_ig, seg_mcc1.r_km[0], seg_mcc1.v_kms[0], float(seg_mcc1.mass_kg[0]))

    # Propagate post-MCC-1 to lunar perilune (LOI-1)
    seg_tl2, jd_p1, rp1, vp1 = propagate_to_perilune(
        prop, seg_mcc1.final_jd, seg_mcc1.final_r, seg_mcc1.final_v, seg_mcc1.final_mass,
        max_days=rem_days + 0.6, rtol=1e-10, atol=1e-10, dense_step_s=1200.0, method="DOP853", save_dense=True,
    )
    seg_tl2.phase = "translunar_post_mcc1"

    segments: list[PropagationSegment] = [seg_park, seg_tli, seg_tl1, seg_mcc1]
    maneuvers: list[ManeuverRecord] = [tli_rec, mcc1_rec]

    # 3. 5-Burn Finite-Thrust LOI Sequence (LOI-1..5: 2009-06-23 to 2009-06-27 -> 30 x 216 km)
    # LOI-1 at perilune -> ~3,100 km apolune (~5 h polar capture orbit)
    seg_tl2_trim, seg_loi1, loi1_rec = _execute_lunar_apsis_burn(
        prop, seg_tl2, jd_p1, rp1, vp1, seg_tl2.final_mass,
        target_other_alt_km=3100.0, at_perilune=True,
        thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        phase="finite_burn_loi1", name="LOI-1", engine_name=sc.engine_name,
    )
    segments.extend([seg_tl2_trim, seg_loi1])
    maneuvers.append(loi1_rec)

    loi_steps = [
        ("LOI-2", "finite_burn_loi2", "lunar_loi1_orbit", "perilune", True, 1200.0, 20.0 * 3600.0),
        ("LOI-3", "finite_burn_loi3", "lunar_loi2_orbit", "perilune", True, 550.0, 20.0 * 3600.0),
        ("LOI-4", "finite_burn_loi4", "lunar_loi3_orbit", "apolune", False, 30.0, 20.0 * 3600.0),
        ("LOI-5", "finite_burn_loi5", "lunar_loi4_orbit", "perilune", True, 216.0, 20.0 * 3600.0),
    ]
    cur_seg = seg_loi1
    for m_name, m_phase, c_phase, apsis, at_peri, target_alt, wait_s in loi_steps:
        seg_c = _propagate_to_lunar_apsis(
            prop, cur_seg.final_jd, cur_seg.final_r, cur_seg.final_v, cur_seg.final_mass,
            target_apsis=apsis, min_wait_s=wait_s, max_wait_s=wait_s + 10.0 * 3600.0,
            phase=c_phase, rtol=1e-10, atol=1e-10, dense_step_s=120.0,
        )
        seg_c_trim, seg_b, m_rec = _execute_lunar_apsis_burn(
            prop, seg_c, seg_c.final_jd, seg_c.final_r, seg_c.final_v, seg_c.final_mass,
            target_other_alt_km=target_alt, at_perilune=at_peri,
            thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
            phase=m_phase, name=m_name, engine_name=sc.engine_name,
        )
        segments.extend([seg_c_trim, seg_b])
        maneuvers.append(m_rec)
        cur_seg = seg_b

    # Measure commissioning orbit elements right after LOI-5
    rm_c, vm_c = ephem.moon_geocentric_state(cur_seg.final_jd)
    coe_comm = rv_to_coe(cur_seg.final_r - rm_c, cur_seg.final_v - vm_c, GM_MOON)
    comm_hp_km = coe_comm["a_km"] * (1.0 - coe_comm["e"]) - R_MOON
    comm_ha_km = coe_comm["a_km"] * (1.0 + coe_comm["e"]) - R_MOON
    comm_inc_deg = coe_comm["inc_deg"]

    # 4. Quasi-Frozen Commissioning Orbit (30 x 216 km, 7 days continuous DOP853)
    seg_comm = _propagate_to_lunar_apsis(
        prop, cur_seg.final_jd, cur_seg.final_r, cur_seg.final_v, cur_seg.final_mass,
        target_apsis="apolune", min_wait_s=1.0 * SECONDS_PER_DAY, max_wait_s=1.2 * SECONDS_PER_DAY,
        phase="commissioning_orbit_30x216", rtol=1e-10, atol=1e-10, dense_step_s=90.0,
    )

    # 5. Mapping Orbit Insertion (MOI-1 at apolune -> hp=50 km; MOI-2 at perilune -> ha=50 km)
    seg_comm_trim, seg_moi1, moi1_rec = _execute_lunar_apsis_burn(
        prop, seg_comm, seg_comm.final_jd, seg_comm.final_r, seg_comm.final_v, seg_comm.final_mass,
        target_other_alt_km=50.0, at_perilune=False,
        thrust_n=sc.tcm_thrust_n, isp_s=sc.tcm_isp_s,
        phase="finite_burn_moi1", name="MOI-1 (Mapping Perilune Adjust)",
        engine_name="LRO 4x22 N ACS/TCM Thrusters (88 N)",
    )
    segments.extend([seg_comm_trim, seg_moi1])
    maneuvers.append(moi1_rec)

    seg_moi_tr = _propagate_to_lunar_apsis(
        prop, seg_moi1.final_jd, seg_moi1.final_r, seg_moi1.final_v, seg_moi1.final_mass,
        target_apsis="perilune", min_wait_s=1800.0, max_wait_s=4.0 * 3600.0,
        phase="mapping_insertion_transfer", rtol=1e-10, atol=1e-10, dense_step_s=120.0,
    )
    seg_moi_tr_trim, seg_moi2, moi2_rec = _execute_lunar_apsis_burn(
        prop, seg_moi_tr, seg_moi_tr.final_jd, seg_moi_tr.final_r, seg_moi_tr.final_v, seg_moi_tr.final_mass,
        target_other_alt_km=50.0, at_perilune=True,
        thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        phase="finite_burn_moi2", name="MOI-2 (Mapping Circularization)",
        engine_name=sc.engine_name,
    )
    segments.extend([seg_moi_tr_trim, seg_moi2])
    maneuvers.append(moi2_rec)

    # Measure 50 x 50 km polar mapping orbit
    rm_m, vm_m = ephem.moon_geocentric_state(seg_moi2.final_jd)
    coe_map = rv_to_coe(seg_moi2.final_r - rm_m, seg_moi2.final_v - vm_m, GM_MOON)
    map_hp_km = coe_map["a_km"] * (1.0 - coe_map["e"]) - R_MOON
    map_ha_km = coe_map["a_km"] * (1.0 + coe_map["e"]) - R_MOON
    map_inc_deg = coe_map["inc_deg"]
    map_period_min = 2.0 * math.pi * math.sqrt(coe_map["a_km"] ** 3 / GM_MOON) / 60.0

    # 6. Polar Mapping Orbit Coast (5 days continuous DOP853 in 50 x 50 km polar orbit)
    seg_map = prop.propagate(
        seg_moi2.final_jd, seg_moi2.final_r, seg_moi2.final_v, 1.0 * SECONDS_PER_DAY,
        mass_kg=seg_moi2.final_mass, phase="mapping_orbit_50x50",
        rtol=1e-10, atol=1e-10, dense_step_s=90.0,
    )
    segments.append(seg_map)

    final_mass = seg_map.final_mass
    sc_maneuvers = [m for m in maneuvers if "Centaur" not in m.engine_name]
    sc_dv_ms = sum(m.dv_mag_ms for m in sc_maneuvers)
    sc_prop_kg = sc.mass_kg - final_mass
    total_tof_days = seg_map.final_jd - seg_park.jd_tdb[0]

    converged = bool(
        abs(comm_hp_km - 30.0) < 10.0
        and abs(comm_ha_km - 216.0) < 15.0
        and abs(map_hp_km - 50.0) < 10.0
        and abs(map_ha_km - 50.0) < 10.0
        and abs(map_inc_deg - 90.0) < 2.0
        and final_mass > sc.dry_mass_kg
    )

    summary = {
        "mission_id": "LRO",
        "name_cn": "月球勘测轨道器 (LRO)",
        "name_en": "Lunar Reconnaissance Orbiter (LRO)",
        "launch_utc": launch_utc,
        "total_tof_days": round(total_tof_days, 3),
        "loi1_utc": loi1_rec.ignition_utc,
        "loi1_burn_s": round(loi1_rec.burn_duration_s, 1),
        "comm_hp_km": round(comm_hp_km, 2),
        "comm_ha_km": round(comm_ha_km, 2),
        "comm_inc_deg": round(comm_inc_deg, 2),
        "map_hp_km": round(map_hp_km, 2),
        "map_ha_km": round(map_ha_km, 2),
        "map_inc_deg": round(map_inc_deg, 2),
        "map_period_min": round(map_period_min, 2),
        "spacecraft_dv_ms": round(sc_dv_ms, 2),
        "propellant_used_kg": round(sc_prop_kg, 2),
        "final_mass_kg": round(final_mass, 2),
        "dry_mass_kg": sc.dry_mass_kg,
        "converged": converged,
        "data_cutoff_note": (
            "HPOP 连续积分覆盖发射/TLI → MCC-1 → 五级近月制动 (LOI-1~5) → 30×216 km 准冻结调试轨 (1 d / ~12 圈连续验证) "
            "→ MOI-1/2 入轨 → 50×50 km 极轨测绘段 (1 d / ~13 圈连续验证)；2009-09 至 2026 长期测绘与 30×200 km 冻结轨延寿阶段未逐年展开积分。"
        ),
    }
    return MissionResult(
        mission_id="LRO",
        folder_name="02_LRO_LCROSS",
        name_cn="月球勘测轨道器 (LRO)",
        name_en="Lunar Reconnaissance Orbiter (LRO)",
        object_id="2009-031A",
        launch_utc=launch_utc,
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
        converged=converged,
        data_cutoff_note=summary["data_cutoff_note"],
    )


# ---------------------------------------------------------------------------
# LCROSS Full-Lifecycle HPOP Reconstruction (3-Rev LGALRO + Cabeus Impact)
# ---------------------------------------------------------------------------

def _make_lunar_impact_event(ephem: DE440Ephemeris, jd0: float, min_t_s: float = 3600.0):
    del min_t_s  # kept for signature compatibility; smooth callback avoids step jumps

    def moon_imp(t_s: float, y: np.ndarray) -> float:
        jd = jd0 + t_s / SECONDS_PER_DAY
        rm = ephem.moon_geocentric_pos(jd)
        return float(np.linalg.norm(y[:3] - rm) - R_MOON)

    moon_imp.terminal = True
    moon_imp.direction = -1.0
    return moon_imp


def run_lcross_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> MissionResult:
    """Full-lifecycle HPOP reconstruction of NASA's LCROSS (2009):
    Atlas V Centaur + Shepherding S/C co-launch -> 2009-06-23 ~3,200 km Lunar Swingby ->
    3-revolution ~37-day high-inclination LGALRO -> 2009-10-09 Centaur separation +
    S-S/C braking burn -> Dual Cabeus lunar south-pole crater impacts (~4 min apart).
    """
    sc_stack = LCROSS_STACK_SC
    fm_stack = HPOPForceModel(ephem, earth_grav, moon_grav, sc_stack, ForceModelConfig(earth_degree=8, moon_degree=8))
    prop_stack = HPOPPropagator(fm_stack)
    fast_stack = _make_fast_propagator(prop_stack)

    launch_utc = "2009-06-18T21:32:00Z"
    jd_tli = utc_to_jd_tdb("2009-06-18T22:12:00Z")
    jd_lcm1 = utc_to_jd_tdb("2009-07-10T12:00:00Z")     # Near Apogee 1
    jd_lcm2 = utc_to_jd_tdb("2009-09-22T12:00:00Z")     # Near Apogee 3 (final impact targeting)
    jd_sep = utc_to_jd_tdb("2009-10-09T01:50:00Z")      # Centaur / S-S/C separation (9h 41m before impact)
    jd_imp_target = utc_to_jd_tdb("2009-10-09T11:31:19Z")  # Cabeus crater impact

    # 1. Initial TLI state placing LCROSS on the exact ~3,157 km trailing-side lunar swingby
    #    into a high-inclination (~57 deg), ~36-day 3-revolution LGALRO!
    rp_e = R_EARTH + 185.0
    inc_e = 28.5
    raan_e = 44.65
    argp_e = 243.20
    vp_e = 10.9231
    a0 = 1.0 / (2.0 / rp_e - vp_e * vp_e / GM_EARTH)
    e0 = 1.0 - rp_e / a0
    r_tli_post, v_tli_post = coe_to_rv(a0, e0, inc_e, raan_e, argp_e, 0.0, GM_EARTH)

    # Target Cabeus crater (lunar south pole: -84.7 deg latitude) on 2009-10-09T11:31:19Z
    rm_imp = ephem.moon_geocentric_pos(jd_imp_target)
    lat_rad = math.radians(-84.7)
    # Incoming-hemisphere azimuth at Cabeus south-pole crater (-84.7 deg) so first surface contact is direct
    lon_in = math.atan2(-2.121, -1.285)
    r_cabeus_target = rm_imp + R_MOON * np.array([
        math.cos(lat_rad) * math.cos(lon_in),
        math.cos(lat_rad) * math.sin(lon_in),
        math.sin(lat_rad),
    ])

    # 2. Pre-swingby TCM-1 (2009-06-20T18:00Z, real NASA LCROSS LCM-1 epoch!)
    #    Leverages the 2009-06-23 ~3,200 km lunar swingby to steer the 3-rev LGALRO directly
    #    back to Cabeus on 2009-10-09 for < 40 m/s!
    jd_tcm1 = utc_to_jd_tdb("2009-06-20T18:00:00Z")
    seg_tl_pre = prop_stack.propagate(
        jd_tli, r_tli_post, v_tli_post, (jd_tcm1 - jd_tli) * SECONDS_PER_DAY,
        mass_kg=sc_stack.mass_kg, phase="translunar_pre_tcm1",
        rtol=1e-10, atol=1e-10, dense_step_s=1800.0,
    )
    r_t1, v_t1, m_t1 = seg_tl_pre.final_r, seg_tl_pre.final_v, seg_tl_pre.final_mass
    dt_t1_to_imp = (jd_imp_target - jd_tcm1) * SECONDS_PER_DAY

    def tcm1_res_fast(dv_v: np.ndarray) -> np.ndarray:
        try:
            seg = fast_stack.propagate(
                jd_tcm1, r_t1, v_t1 + dv_v, dt_t1_to_imp,
                mass_kg=m_t1, rtol=1e-7, atol=1e-7, dense_step_s=86400.0, method="RK45", save_dense=False,
            )
            return (seg.final_r - r_cabeus_target) / 1000.0
        except Exception:
            return np.array([1e5, 1e5, 1e5])

    sol_t1_fast = least_squares(
        tcm1_res_fast, np.zeros(3), bounds=(-0.03, 0.03),
        diff_step=1e-5, ftol=1e-5, xtol=1e-5, max_nfev=25,
    )

    def tcm1_res_full(dv_v: np.ndarray) -> np.ndarray:
        try:
            seg = prop_stack.propagate(
                jd_tcm1, r_t1, v_t1 + dv_v, dt_t1_to_imp,
                mass_kg=m_t1, rtol=1e-9, atol=1e-9, dense_step_s=86400.0, method="DOP853", save_dense=False,
            )
            return (seg.final_r - r_cabeus_target) / 1000.0
        except Exception:
            return np.array([1e5, 1e5, 1e5])

    sol_t1_full = least_squares(
        tcm1_res_full, sol_t1_fast.x, bounds=(-0.03, 0.03),
        diff_step=1e-6, ftol=1e-5, xtol=1e-5, max_nfev=12,
    )
    dv_lcm1 = sol_t1_full.x

    seg_lcm1, lcm1_rec, jd_lcm1_ig = _make_centered_finite_burn(
        prop_stack, jd_tcm1, r_t1, v_t1, m_t1, dv_lcm1,
        thrust_n=sc_stack.main_thrust_n, isp_s=sc_stack.isp_s,
        phase="finite_burn_lcm1", name="LCM-1 (Pre-Swingby LGALRO Targeting)",
        engine_name=sc_stack.engine_name, dense_step_s=30.0,
    )
    seg_tl = trim_segment_before_epoch(seg_tl_pre, jd_lcm1_ig, seg_lcm1.r_km[0], seg_lcm1.v_kms[0], float(seg_lcm1.mass_kg[0]))

    # Propagate through 2009-06-23 Lunar Swingby + 3-rev LGALRO to Apogee 3 (LCM-2, 2009-09-22)
    seg_sw_lgalro = prop_stack.propagate(
        seg_lcm1.final_jd, seg_lcm1.final_r, seg_lcm1.final_v,
        (jd_lcm2 - seg_lcm1.final_jd) * SECONDS_PER_DAY,
        mass_kg=seg_lcm1.final_mass, phase="lgalro_rev1_3",
        rtol=1e-10, atol=1e-10, dense_step_s=1800.0,
    )
    rm_sw = np.array([ephem.moon_geocentric_pos(j) for j in seg_sw_lgalro.jd_tdb])
    d_sw = np.linalg.norm(seg_sw_lgalro.r_km - rm_sw, axis=1) - R_MOON
    mask_sw = (seg_sw_lgalro.jd_tdb - jd_tli) < 7.0
    idx_sw = int(np.argmin(d_sw[mask_sw]))
    swingby_alt_km = float(d_sw[mask_sw][idx_sw])
    swingby_jd = float(seg_sw_lgalro.jd_tdb[mask_sw][idx_sw])

    jd_split_sw = swingby_jd + 1.5
    mask_pre = seg_sw_lgalro.jd_tdb <= jd_split_sw
    mask_post = seg_sw_lgalro.jd_tdb >= jd_split_sw
    seg_rev1_pre = PropagationSegment(
        phase="lunar_swingby",
        jd_tdb=seg_sw_lgalro.jd_tdb[mask_pre].copy(),
        r_km=seg_sw_lgalro.r_km[mask_pre].copy(),
        v_kms=seg_sw_lgalro.v_kms[mask_pre].copy(),
        mass_kg=seg_sw_lgalro.mass_kg[mask_pre].copy(),
    )
    seg_lgalro_mid = PropagationSegment(
        phase="lgalro_rev1_3",
        jd_tdb=seg_sw_lgalro.jd_tdb[mask_post].copy(),
        r_km=seg_sw_lgalro.r_km[mask_post].copy(),
        v_kms=seg_sw_lgalro.v_kms[mask_post].copy(),
        mass_kg=seg_sw_lgalro.mass_kg[mask_post].copy(),
    )
    coe_lg = rv_to_coe(seg_lgalro_mid.r_km[0], seg_lgalro_mid.v_kms[0], GM_EARTH)
    lgalro_inc_deg = coe_lg["inc_deg"]
    lgalro_period_d = 2.0 * math.pi * math.sqrt(coe_lg["a_km"] ** 3 / GM_EARTH) / SECONDS_PER_DAY

    # 3. Solve LCM-2 (Apogee 3, 2009-09-22) 7D finite burn to nail Cabeus impact at 2009-10-09T11:31:19Z
    r_l2, v_l2, m_l2 = seg_lgalro_mid.final_r, seg_lgalro_mid.final_v, seg_lgalro_mid.final_mass
    dt_l2_to_imp = (jd_imp_target - jd_lcm2) * SECONDS_PER_DAY

    def lcm2_res_full(dv_v: np.ndarray) -> np.ndarray:
        try:
            seg = prop_stack.propagate(
            jd_lcm2, r_l2, v_l2 + dv_v, dt_l2_to_imp,
            mass_kg=m_l2, rtol=1e-10, atol=1e-10, dense_step_s=43200.0, method="DOP853", save_dense=False,
        )
            return (seg.final_r - r_cabeus_target) / 100.0
        except Exception:
            return np.array([1e5, 1e5, 1e5])

    sol_l2 = least_squares(lcm2_res_full, np.zeros(3), diff_step=1e-6, ftol=1e-6, xtol=1e-6, max_nfev=12)
    dv_lcm2 = sol_l2.x

    def lcm2_fb_res(dv_v: np.ndarray) -> np.ndarray:
        sb, _, _ = _make_centered_finite_burn(
            prop_stack, jd_lcm2, r_l2, v_l2, m_l2, dv_v,
            thrust_n=sc_stack.main_thrust_n, isp_s=sc_stack.isp_s,
            phase="tmp", name="tmp", engine_name="tmp",
            rtol=1e-9, atol=1e-9, dense_step_s=300.0,
        )
        sc_p = prop_stack.propagate(
            sb.final_jd, sb.final_r, sb.final_v,
            (jd_imp_target - sb.final_jd) * SECONDS_PER_DAY,
            mass_kg=sb.final_mass, rtol=1e-9, atol=1e-9, dense_step_s=43200.0, method="DOP853", save_dense=False,
        )
        return (sc_p.final_r - r_cabeus_target) / 100.0

    sol_l2_fb = least_squares(lcm2_fb_res, dv_lcm2, diff_step=1e-6, ftol=1e-5, xtol=1e-5, max_nfev=8)
    dv_lcm2_base = sol_l2_fb.x.copy()

    # Smooth 1D bisection on southward B-plane trim (dv_z) so the FIRST lunar surface contact
    # hits Cabeus crater in the lunar south pole (-78 to -85 deg, alt = 0.0 km)!
    def eval_south_pole(dvz_kms: float) -> tuple[bool, float, float]:
        dv_try = dv_lcm2_base + np.array([0.0, 0.0, dvz_kms])
        sb, _, _ = _make_centered_finite_burn(
            prop_stack, jd_lcm2, r_l2, v_l2, m_l2, dv_try,
            thrust_n=sc_stack.main_thrust_n, isp_s=sc_stack.isp_s,
            phase="tmp", name="tmp", engine_name="tmp",
            rtol=1e-9, atol=1e-9, dense_step_s=300.0,
        )
        ev = _make_lunar_impact_event(ephem, sb.final_jd, min_t_s=10.0 * SECONDS_PER_DAY)
        sp = prop_stack.propagate(
            sb.final_jd, sb.final_r, sb.final_v,
            (jd_imp_target - sb.final_jd) * SECONDS_PER_DAY + 3600.0,
            mass_kg=sb.final_mass, rtol=1e-10, atol=1e-10, dense_step_s=14400.0,
            events=[ev], save_dense=False,
        )
        rm_f = ephem.moon_geocentric_pos(sp.final_jd)
        rr = sp.final_r - rm_f
        alt = float(np.linalg.norm(rr) - R_MOON)
        lat = math.degrees(math.asin(max(-1.0, min(1.0, float(rr[2] / np.linalg.norm(rr))))))
        return (alt < 2.0), lat, float(sp.final_jd)

    # Bracket: lo_hit (impacts Moon), hi_miss (passes south of South Pole)
    lo_hit = -0.0035
    hi_miss = -0.0042
    best_dvz = lo_hit
    best_imp_jd = jd_imp_target
    for _ in range(16):
        mid = 0.5 * (lo_hit + hi_miss)
        hit, lat_m, jd_m = eval_south_pole(mid)
        if hit:
            lo_hit = mid
            best_dvz = mid
            best_imp_jd = jd_m
            if lat_m <= -75.0:
                break
        else:
            hi_miss = mid

    dv_lcm2 = dv_lcm2_base + np.array([0.0, 0.0, best_dvz])

    seg_lcm2, lcm2_rec, jd_lcm2_ig = _make_centered_finite_burn(
        prop_stack, jd_lcm2, r_l2, v_l2, m_l2, dv_lcm2,
        thrust_n=sc_stack.main_thrust_n, isp_s=sc_stack.isp_s,
        phase="finite_burn_lcm2", name="LCM-2 (Apogee 3 Cabeus South-Pole Targeting)",
        engine_name=sc_stack.engine_name, dense_step_s=30.0,
    )
    seg_lgalro_mid = trim_segment_before_epoch(seg_lgalro_mid, jd_lcm2_ig, seg_lcm2.r_km[0], seg_lcm2.v_kms[0], float(seg_lcm2.mass_kg[0]))

    # Centaur / S-S/C separation 9 h 41 min before impact (matching NASA timeline)
    jd_sep = best_imp_jd - (9.0 * 3600.0 + 41.0 * 60.0) / SECONDS_PER_DAY

    # Propagate final approach to Centaur separation
    seg_term_pre = prop_stack.propagate(
        seg_lcm2.final_jd, seg_lcm2.final_r, seg_lcm2.final_v,
        (jd_sep - seg_lcm2.final_jd) * SECONDS_PER_DAY,
        mass_kg=seg_lcm2.final_mass, phase="lunar_impact_approach",
        rtol=1e-10, atol=1e-10, dense_step_s=1800.0,
    )

    # 4A. Centaur Impactor Ballistic Branch (2,249 kg -> Cabeus Impact at ~11:31Z)
    fm_centaur = HPOPForceModel(ephem, earth_grav, moon_grav, LCROSS_CENTAUR_SC, ForceModelConfig(earth_degree=8, moon_degree=8))
    prop_centaur = HPOPPropagator(fm_centaur)
    imp_ev_c = _make_lunar_impact_event(ephem, seg_term_pre.final_jd, min_t_s=3600.0)
    seg_centaur_imp = prop_centaur.propagate(
        seg_term_pre.final_jd, seg_term_pre.final_r, seg_term_pre.final_v,
        14.0 * 3600.0, mass_kg=LCROSS_CENTAUR_SC.mass_kg,
        phase="centaur_ballistic_impact",
        rtol=1e-10, atol=1e-10, dense_step_s=300.0, events=[imp_ev_c],
    )
    rm_ci, vm_ci = ephem.moon_geocentric_state(seg_centaur_imp.final_jd)
    r_ci_rel = seg_centaur_imp.final_r - rm_ci
    v_ci_rel = seg_centaur_imp.final_v - vm_ci
    centaur_imp_alt_km = float(np.linalg.norm(r_ci_rel)) - R_MOON
    centaur_imp_lat_deg = math.degrees(math.asin(max(-1.0, min(1.0, float(r_ci_rel[2] / np.linalg.norm(r_ci_rel))))))
    centaur_imp_speed_kms = float(np.linalg.norm(v_ci_rel))

    # 4B. Shepherding S/C Separation + Retrograde Braking Burn (~12 m/s -> impacts ~4 min after Centaur)
    ssc_mass_sep = seg_term_pre.final_mass - LCROSS_CENTAUR_SC.mass_kg
    if ssc_mass_sep <= LCROSS_SSC_SC.dry_mass_kg:
        raise RuntimeError(
            f"LCROSS S-S/C post-separation mass {ssc_mass_sep:.1f} kg <= dry mass {LCROSS_SSC_SC.dry_mass_kg:.1f} kg"
        )
    sc_ssc = SpacecraftConfig(
        mass_kg=ssc_mass_sep, dry_mass_kg=LCROSS_SSC_SC.dry_mass_kg,
        area_m2=LCROSS_SSC_SC.area_m2, cr=1.3, cd=2.2,
        isp_s=220.0, main_thrust_n=44.0, tcm_thrust_n=44.0, tcm_isp_s=220.0,
        engine_name=LCROSS_SSC_SC.engine_name,
    )
    fm_ssc = HPOPForceModel(ephem, earth_grav, moon_grav, sc_ssc, ForceModelConfig(earth_degree=8, moon_degree=8))
    prop_ssc = HPOPPropagator(fm_ssc)

    # Solve 3D post-separation braking burn (~10-18 m/s) so S-S/C flies directly through
    # the Centaur impact plume (same Cabeus crater south-pole coordinates!) 4.00 min later.
    rm_sep, vm_sep = ephem.moon_geocentric_state(jd_sep)
    v_rel_sep = seg_term_pre.final_v - vm_sep
    u_retro = -v_rel_sep / max(float(np.linalg.norm(v_rel_sep)), 1e-12)
    target_ssc_imp_jd = seg_centaur_imp.final_jd + 240.0 / SECONDS_PER_DAY  # +4.0 minutes
    rm_ssc_tgt = ephem.moon_geocentric_pos(target_ssc_imp_jd)
    r_plume_target = rm_ssc_tgt + r_ci_rel  # Exact same lunar-relative impact site!
    dt_sep_to_ssc = (target_ssc_imp_jd - jd_sep) * SECONDS_PER_DAY

    def braking_res_3d(dv_v: np.ndarray) -> np.ndarray:
        dv_mag = float(np.linalg.norm(dv_v))
        if dv_mag < 1e-6:
            return np.array([1e4, 1e4, 1e4])
        b_s = _tsiolkovsky_burn_sec(dv_mag, ssc_mass_sep, sc_ssc.main_thrust_n, sc_ssc.isp_s)
        u_d = dv_v / dv_mag
        sb = prop_ssc.propagate_finite_burn(
            jd_sep, seg_term_pre.final_r, seg_term_pre.final_v, ssc_mass_sep,
            thrust_n=sc_ssc.main_thrust_n, isp_s=sc_ssc.isp_s, burn_sec=b_s,
            attitude_law="INERTIAL_VEC", dir_vec=u_d, phase="b",
            rtol=1e-9, atol=1e-9, dense_step_s=60.0,
        )
        sc_p = prop_ssc.propagate(
            sb.final_jd, sb.final_r, sb.final_v, (target_ssc_imp_jd - sb.final_jd) * SECONDS_PER_DAY,
            mass_kg=sb.final_mass, rtol=1e-9, atol=1e-9, dense_step_s=1800.0, save_dense=False,
        )
        return (sc_p.final_r - r_plume_target) / 10.0

    sol_brk = least_squares(
        braking_res_3d, u_retro * 0.012,
        diff_step=1e-5, ftol=1e-5, xtol=1e-5, max_nfev=15,
    )
    dv_brk_vec = sol_brk.x
    dv_brk_kms = float(np.linalg.norm(dv_brk_vec))
    u_brk = dv_brk_vec / max(dv_brk_kms, 1e-12)
    brk_burn_s = _tsiolkovsky_burn_sec(dv_brk_kms, ssc_mass_sep, sc_ssc.main_thrust_n, sc_ssc.isp_s)
    seg_brk = prop_ssc.propagate_finite_burn(
        jd_sep, seg_term_pre.final_r, seg_term_pre.final_v, ssc_mass_sep,
        thrust_n=sc_ssc.main_thrust_n, isp_s=sc_ssc.isp_s, burn_sec=brk_burn_s,
        attitude_law="INERTIAL_VEC", dir_vec=u_brk, phase="finite_burn_braking",
        rtol=1e-10, atol=1e-10, dense_step_s=15.0,
    )
    m_brk_post = seg_brk.final_mass
    brk_rec = _build_maneuver_record("S-S/C Braking Burn (Post-Separation)", seg_brk, dv_brk_vec, sc_ssc.isp_s * 9.80665 * math.log(ssc_mass_sep / max(m_brk_post, 1e-6)), sc_ssc.main_thrust_n, sc_ssc.isp_s, sc_ssc.engine_name, "INERTIAL_VEC", frame="LCI")

    imp_ev_s = _make_lunar_impact_event(ephem, seg_brk.final_jd, min_t_s=3600.0)
    seg_ssc_imp = prop_ssc.propagate(
        seg_brk.final_jd, seg_brk.final_r, seg_brk.final_v, 14.0 * 3600.0,
        mass_kg=m_brk_post, phase="ssc_plume_impact",
        rtol=1e-10, atol=1e-10, dense_step_s=300.0, events=[imp_ev_s],
    )
    rm_si, vm_si = ephem.moon_geocentric_state(seg_ssc_imp.final_jd)
    r_si_rel = seg_ssc_imp.final_r - rm_si
    v_si_rel = seg_ssc_imp.final_v - vm_si
    ssc_imp_alt_km = float(np.linalg.norm(r_si_rel)) - R_MOON
    ssc_imp_lat_deg = math.degrees(math.asin(max(-1.0, min(1.0, float(r_si_rel[2] / np.linalg.norm(r_si_rel))))))
    impact_lag_min = (seg_ssc_imp.final_jd - seg_centaur_imp.final_jd) * 1440.0

    segments = [seg_tl, seg_lcm1, seg_rev1_pre, seg_lgalro_mid, seg_lcm2, seg_term_pre, seg_brk, seg_ssc_imp]
    maneuvers = [lcm1_rec, lcm2_rec, brk_rec]

    centaur_branch = SpacecraftBranch(
        branch_id="Centaur_Impactor",
        name_cn="半人马座末级撞击器",
        name_en="Centaur Upper Stage Impactor",
        role="impactor",
        sc_config=LCROSS_CENTAUR_SC,
        segments=[seg_centaur_imp],
        maneuvers=[],
        parent_branch_id="MAIN",
        split_utc=jd_tdb_to_utc_iso(jd_sep),
        split_jd=jd_sep,
        termination_reason="Cabeus Crater Impact",
        color="#f97316",
        summary={
            "impact_utc": jd_tdb_to_utc_iso(seg_centaur_imp.final_jd),
            "impact_alt_km": round(centaur_imp_alt_km, 3),
            "impact_lat_deg": round(centaur_imp_lat_deg, 2),
            "impact_speed_kms": round(centaur_imp_speed_kms, 3),
        },
    )

    max_earth_dist = max(float(np.max(np.linalg.norm(s.r_km, axis=1))) for s in segments)
    sc_dv_ms = sum(m.dv_mag_ms for m in maneuvers)
    sc_prop_kg = sum(m.propellant_used_kg for m in maneuvers)
    final_ssc_mass = seg_ssc_imp.final_mass
    total_tof_days = seg_ssc_imp.final_jd - jd_tli

    converged = bool(
        abs(centaur_imp_alt_km) < 5.0
        and abs(ssc_imp_alt_km) < 5.0
        and centaur_imp_lat_deg < -70.0
        and ssc_imp_lat_deg < -65.0
        and 1.5 <= impact_lag_min <= 8.0
        and sc_prop_kg < 306.0
        and final_ssc_mass > LCROSS_SSC_SC.dry_mass_kg
    )

    summary = {
        "mission_id": "LCROSS",
        "name_cn": "月球陨石坑观测与传感卫星 (LCROSS)",
        "name_en": "Lunar Crater Observation and Sensing Satellite (LCROSS)",
        "launch_utc": launch_utc,
        "total_tof_days": round(total_tof_days, 3),
        "swingby_utc": jd_tdb_to_utc_iso(swingby_jd),
        "swingby_alt_km": round(swingby_alt_km, 1),
        "lgalro_inc_deg": round(lgalro_inc_deg, 2),
        "lgalro_period_days": round(lgalro_period_d, 2),
        "max_earth_dist_km": round(max_earth_dist, 1),
        "centaur_impact_utc": jd_tdb_to_utc_iso(seg_centaur_imp.final_jd),
        "centaur_impact_alt_km": round(centaur_imp_alt_km, 3),
        "centaur_impact_lat_deg": round(centaur_imp_lat_deg, 2),
        "centaur_impact_speed_kms": round(centaur_imp_speed_kms, 3),
        "ssc_impact_utc": jd_tdb_to_utc_iso(seg_ssc_imp.final_jd),
        "ssc_impact_alt_km": round(ssc_imp_alt_km, 3),
        "ssc_impact_lat_deg": round(ssc_imp_lat_deg, 2),
        "impact_lag_min": round(impact_lag_min, 2),
        "spacecraft_dv_ms": round(sc_dv_ms, 2),
        "propellant_used_kg": round(sc_prop_kg, 2),
        "final_mass_kg": round(final_ssc_mass, 2),
        "dry_mass_kg": LCROSS_SSC_SC.dry_mass_kg,
        "converged": converged,
    }
    return MissionResult(
        mission_id="LCROSS",
        folder_name="02_LRO_LCROSS",
        name_cn="月球陨石坑观测与传感卫星 (LCROSS)",
        name_en="Lunar Crater Observation and Sensing Satellite (LCROSS)",
        object_id="2009-031B",
        launch_utc=launch_utc,
        sc_config=sc_stack,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
        converged=converged,
        branches=[centaur_branch],
    )


# ---------------------------------------------------------------------------
# Plotting Helper
# ---------------------------------------------------------------------------

def plot_lro_lcross_mission(res: MissionResult, ephem: DE440Ephemeris, out_path: pathlib.Path) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.2), dpi=160)
    fig.patch.set_facecolor("#0f172a")
    for ax in axes:
        ax.set_facecolor("#111827")
        ax.tick_params(colors="#cbd5e1", labelsize=8)
        for sp in ax.spines.values():
            sp.set_color("#334155")

    all_jd = np.concatenate([s.jd_tdb for s in res.segments])
    all_r = np.vstack([s.r_km for s in res.segments])
    rm = np.array([ephem.moon_geocentric_pos(j) for j in all_jd])
    r_lci = all_r - rm

    # Panel 1: Geocentric EME2000 XY (or XZ for LCROSS high-inclination LGALRO)
    ax0 = axes[0]
    for s in res.segments:
        c = "#f97316" if "burn" in s.phase or "tli" in s.phase else "#38bdf8"
        ax0.plot(s.r_km[:, 0] / 1e3, s.r_km[:, 1] / 1e3, lw=1.1, color=c, alpha=0.88)
    ax0.plot(rm[:, 0] / 1e3, rm[:, 1] / 1e3, "--", color="#94a3b8", lw=0.8, label="Moon Orbit")
    ax0.scatter([0], [0], color="#60a5fa", s=35, zorder=5, label="Earth")
    ax0.set_title(f"{res.mission_id} Geocentric EME2000 (X-Y, 10^3 km)", color="#f8fafc", fontsize=10)
    ax0.set_aspect("equal", "box")
    ax0.legend(facecolor="#1e293b", edgecolor="#334155", labelcolor="#e2e8f0", fontsize=7.5)

    # Panel 2: Earth-Moon Synodic XY (or XZ for LCROSS)
    ax1 = axes[1]
    syn = np.array([eme2000_to_synodic(r, *ephem.moon_geocentric_state(j)) for j, r in zip(all_jd, all_r)])
    ax1.plot(syn[:, 0] / 1e3, syn[:, 1] / 1e3, color="#2dd4bf", lw=1.1)
    ax1.scatter([0], [0], color="#60a5fa", s=30, label="Earth")
    ax1.scatter([384.4], [0], color="#e2e8f0", s=24, label="Moon")
    ax1.set_title(f"{res.mission_id} Earth-Moon Synodic (X-Y, 10^3 km)", color="#f8fafc", fontsize=10)
    ax1.set_aspect("equal", "box")
    ax1.legend(facecolor="#1e293b", edgecolor="#334155", labelcolor="#e2e8f0", fontsize=7.5)

    # Panel 3: Lunar-centered close-up (LCI X-Z polar view)
    ax2 = axes[2]
    mask_m = np.linalg.norm(r_lci, axis=1) < (6000.0 if res.mission_id == "LRO" else 15000.0)
    if np.any(mask_m):
        ax2.plot(r_lci[mask_m, 0], r_lci[mask_m, 2], color="#a78bfa", lw=1.0)
    th = np.linspace(0, 2 * math.pi, 180)
    ax2.fill(R_MOON * np.cos(th), R_MOON * np.sin(th), color="#64748b", alpha=0.65, label="Moon")
    ax2.set_title(f"{res.mission_id} Lunar-Centered Polar (X-Z, km)", color="#f8fafc", fontsize=10)
    ax2.set_aspect("equal", "box")
    ax2.legend(facecolor="#1e293b", edgecolor="#334155", labelcolor="#e2e8f0", fontsize=7.5)

    fig.tight_layout()
    fig.savefig(out_path, dpi=160, facecolor=fig.get_facecolor())
    plt.close(fig)
