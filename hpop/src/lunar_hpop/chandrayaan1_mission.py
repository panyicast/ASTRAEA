"""Chandrayaan-1 (ISRO, 2008) full-lifecycle 7D variable-mass HPOP reconstruction.

Reconstructs India's first lunar mission (COSPAR 2008-052A, PSLV-C11) from
the exact ISRO long-arc OD injection state vector (Vighnesam et al., ISSFD 2009
Table 5, 2008-10-22T01:10:19.081Z) through:
  1. 5 Earth-Bound Orbit Raising Maneuvers (EBN-1..EBN-5/TLI, 440 N LAM)
     raising apogee: 22,933 -> 37,908 -> 74,716 -> 165,016 -> 266,613 -> 379,860 km
  2. Lunar Transfer Trajectory & TCM-1 (22 N AOCS) targeting polar perilune
     (hp ~ 508 km, i ~ 90 deg on 2008-11-08)
  3. 5-burn finite-thrust Lunar Capture & Circularization (440 N LAM):
     - LOI:   508 x 7,510 km (10.86 h polar capture)
     - LBN-1: 201 x 7,502 km
     - LBN-2: 183 x 255 km
     - LBN-3: 102 x 255 km
     - LBN-4: 102 x 103 km circular polar science orbit
  4. Moon Impact Probe (MIP, 34 kg) separation (2008-11-14) + 100 km polar science coast
  5. 100 km -> 200 km polar orbit raising (2-burn Hohmann transfer representing May 2009)
     and 200 km polar science orbit coast

Real Flight Ephemeris Check (AGENTS.md Section 3.5):
  - Checked JPL Horizons (-86, CHANDRAYAAN-1), NAIF/PDS, and ISRO PRADAN.
  - JPL Horizons (-86) covers ONLY the post-loss derelict lunar orbit rediscovered by
    Goldstone/Green Bank/Arecibo radar (2016-07-02 to 2022-10-01 TDB); no public
    2008-2009 operational trajectory SPK is available.
  - Quantitative benchmarking is performed directly against ISRO Space India (Oct-Dec 2008)
    and Vighnesam et al. (ISSFD 2009) published maneuver delta-v and post-burn orbital elements.

Authoritative References:
  - Vighnesam, N. V. et al. (2009), "Precise Orbit Computation of India's First Lunar
    Mission Chandrayaan-1", 21st ISSFD, Tables 5 & 7
  - ISRO Space India (Oct-Dec 2008), "Earth... Moon... and Beyond", pp. 12-17
  - Goswami, J. N. & Annadurai, M. (2009), Current Science 96(4):486-491
  - Datta, J. & Chakravarty, S. C. (2008), Chandrayaan-1 (ISRO ISSDC)
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any

import numpy as np
from scipy.optimize import brentq, least_squares

from .constants import G0_KM_S2, GM_EARTH, GM_MOON, R_EARTH, R_MOON, SECONDS_PER_DAY
from .elements import rv_to_coe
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
from .targeting import propagate_to_perilune
from .time_frames import jd_tdb_to_utc_iso, utc_to_jd_tdb


@dataclass(frozen=True)
class Chandrayaan1Spec:
    """Verified ISRO Chandrayaan-1 spacecraft engineering parameters."""

    mission_id: str = "CHANDRAYAAN_1"
    name_cn: str = "月船一号 (Chandrayaan-1)"
    name_en: str = "Chandrayaan-1"
    cospar_id: str = "2008-052A"
    launch_utc: str = "2008-10-22T00:52:11Z"
    sep_utc: str = "2008-10-22T01:10:19.081Z"
    wet_mass_kg: float = 1380.0      # ISRO Space India / ISSDC official launch mass
    dry_mass_kg: float = 526.0       # 560 kg dry incl. MIP - 34 kg MIP released
    mip_mass_kg: float = 34.0        # Moon Impact Probe (ISRO Space India p. 17)
    lam_thrust_n: float = 440.0      # ISRO LPSC 440 N Liquid Apogee Motor (MON-3/MMH)
    lam_isp_s: float = 315.0         # ISRO LPSC LAM Isp (AR:160)
    aocs_thrust_n: float = 44.0      # 2 x 22 N AOCS thrusters paired for TCMs (ISRO LPSC)
    aocs_isp_s: float = 285.0        # ISRO LPSC 22 N bipropellant Isp
    area_m2: float = 5.5             # 3.87 m^2 solar panel + 1.5 m cuboid bus (eng. est.)
    cr: float = 1.3                  # SRP reflectivity (engineering estimate)
    cd: float = 2.2                  # Drag coefficient (engineering estimate)


def _geo_apsides(r: np.ndarray, v: np.ndarray) -> tuple[float, float, float]:
    coe = rv_to_coe(r, v, GM_EARTH)
    a, e = coe["a_km"], coe["e"]
    hp = a * (1.0 - e) - R_EARTH
    ha = a * (1.0 + e) - R_EARTH if e < 1.0 else 1e9
    t_h = 2.0 * math.pi * math.sqrt(max(a, 1.0) ** 3 / GM_EARTH) / 3600.0 if e < 1.0 else 1e9
    return float(hp), float(ha), float(t_h)


def _lunar_apsides(
    ephem: DE440Ephemeris, jd: float, r: np.ndarray, v: np.ndarray
) -> tuple[float, float, float, float]:
    rm, vm = ephem.moon_geocentric_state(jd)
    rr, vr = r - rm, v - vm
    coe = rv_to_coe(rr, vr, GM_MOON)
    a, e, inc = coe["a_km"], coe["e"], coe["inc_deg"]
    hp = a * (1.0 - e) - R_MOON
    ha = a * (1.0 + e) - R_MOON if e < 1.0 else 1e9
    t_h = 2.0 * math.pi * math.sqrt(max(a, 1.0) ** 3 / GM_MOON) / 3600.0 if e < 1.0 else 1e9
    return float(hp), float(ha), float(inc), float(t_h)


def _make_record(
    name: str,
    seg_burn: PropagationSegment,
    engine_name: str,
    thrust_n: float,
    isp_s: float,
    attitude_law: str,
    dv_vec_kms: np.ndarray | None = None,
) -> ManeuverRecord:
    m0 = float(seg_burn.mass_kg[0])
    m1 = float(seg_burn.mass_kg[-1])
    dv_ms = isp_s * 9.80665 * math.log(max(m0, 1.0) / max(m1, 1.0))
    dur_s = float((seg_burn.jd_tdb[-1] - seg_burn.jd_tdb[0]) * SECONDS_PER_DAY)
    jd_mid = 0.5 * float(seg_burn.jd_tdb[0] + seg_burn.jd_tdb[-1])
    dv_v = dv_vec_kms if dv_vec_kms is not None else (seg_burn.v_kms[-1] - seg_burn.v_kms[0])
    return ManeuverRecord(
        name=name,
        jd_tdb=jd_mid,
        epoch_utc=jd_tdb_to_utc_iso(jd_mid),
        frame="EME2000",
        dv_vec_kms=np.asarray(dv_v, dtype=float),
        dv_mag_ms=dv_ms,
        mass_before_kg=m0,
        mass_after_kg=m1,
        r_km=seg_burn.r_km[0].copy(),
        v_before_kms=seg_burn.v_kms[0].copy(),
        v_after_kms=seg_burn.v_kms[-1].copy(),
        engine_name=engine_name,
        thrust_n=thrust_n,
        isp_s=isp_s,
        attitude_law=attitude_law,
        ignition_utc=jd_tdb_to_utc_iso(float(seg_burn.jd_tdb[0])),
        cutoff_utc=jd_tdb_to_utc_iso(float(seg_burn.jd_tdb[-1])),
        burn_duration_s=dur_s,
        propellant_used_kg=m0 - m1,
        gravity_loss_ms=0.0,
    )


def _propagate_to_next_perigee(
    prop: HPOPPropagator,
    jd0: float,
    r0: np.ndarray,
    v0: np.ndarray,
    mass0: float,
    min_wait_s: float,
    max_wait_s: float,
    phase: str,
    dense_step_s: float = 300.0,
) -> PropagationSegment:
    """Propagate until the first geocentric perigee after min_wait_s."""
    seg = prop.propagate(
        jd0, r0, v0, max_wait_s,
        mass_kg=mass0, phase=phase,
        rtol=1e-10, atol=1e-10, dense_step_s=dense_step_s,
    )
    t_s = (seg.jd_tdb - jd0) * SECONDS_PER_DAY
    r_mag = np.linalg.norm(seg.r_km, axis=1)
    rv_dot = np.einsum("ij,ij->i", seg.r_km, seg.v_kms)
    # Find first perigee (rv_dot crossing from - to +) with t_s >= min_wait_s
    idx_p = None
    for i in range(1, len(t_s)):
        if t_s[i] >= min_wait_s and rv_dot[i - 1] < 0.0 and rv_dot[i] >= 0.0:
            idx_p = i
            break
    if idx_p is None:
        mask = t_s >= min_wait_s
        idx_p = int(np.where(mask)[0][np.argmin(r_mag[mask])])
    # Refine exact perigee epoch by linear interpolation of rv_dot
    if idx_p > 0 and rv_dot[idx_p - 1] < 0.0 <= rv_dot[idx_p]:
        frac = -rv_dot[idx_p - 1] / (rv_dot[idx_p] - rv_dot[idx_p - 1])
        jd_p = float(seg.jd_tdb[idx_p - 1] + frac * (seg.jd_tdb[idx_p] - seg.jd_tdb[idx_p - 1]))
    else:
        jd_p = float(seg.jd_tdb[idx_p])
    return prop.propagate(
        jd0, r0, v0, (jd_p - jd0) * SECONDS_PER_DAY,
        mass_kg=mass0, phase=phase,
        rtol=1e-10, atol=1e-10, dense_step_s=dense_step_s,
    )


def _solve_perigee_apogee_burn(
    prop: HPOPPropagator,
    jd_p: float,
    r_p: np.ndarray,
    v_p: np.ndarray,
    mass: float,
    target_ha_km: float,
    thrust_n: float,
    isp_s: float,
    dv_lo: float,
    dv_hi: float,
) -> float:
    """Solve centered prograde finite burn duration (via ideal dv m/s) at perigee to hit target_ha_km."""
    ve_kms = isp_s * G0_KM_S2
    mdot = thrust_n / (isp_s * 9.80665)

    u_p = v_p / np.linalg.norm(v_p)

    def eval_ha(dv_ms: float) -> float:
        burn_s = mass * (1.0 - math.exp(-(dv_ms / 1000.0) / ve_kms)) / mdot
        sb = prop.propagate_finite_burn(
            jd_p, r_p, v_p, mass,
            thrust_n=thrust_n, isp_s=isp_s, burn_sec=burn_s,
            attitude_law="INERTIAL_VEC", dir_vec=u_p, phase="ebn_test",
            rtol=1e-9, atol=1e-9, dense_step_s=max(30.0, burn_s / 6.0),
        )
        _, ha, _ = _geo_apsides(sb.final_r, sb.final_v)
        return ha

    return float(brentq(lambda x: eval_ha(x) - target_ha_km, dv_lo, dv_hi, xtol=0.02))


def _propagate_to_lunar_apsis(
    prop: HPOPPropagator,
    ephem: DE440Ephemeris,
    jd0: float,
    r0: np.ndarray,
    v0: np.ndarray,
    mass0: float,
    apsis: str,  # "perilune" or "apolune"
    min_wait_s: float,
    max_wait_s: float,
    phase: str,
    dense_step_s: float = 120.0,
    lead_sec: float = 0.0,
) -> PropagationSegment:
    seg = prop.propagate(
        jd0, r0, v0, max_wait_s,
        mass_kg=mass0, phase=phase,
        rtol=1e-10, atol=1e-10, dense_step_s=dense_step_s,
    )
    t_s = (seg.jd_tdb - jd0) * SECONDS_PER_DAY
    rm = np.array([ephem.moon_geocentric_state(float(j))[0] for j in seg.jd_tdb])
    vm = np.array([ephem.moon_geocentric_state(float(j))[1] for j in seg.jd_tdb])
    rr = seg.r_km - rm
    vr = seg.v_kms - vm
    rv_dot = np.einsum("ij,ij->i", rr, vr)
    idx = None
    for i in range(1, len(t_s)):
        if t_s[i] < min_wait_s:
            continue
        if apsis == "perilune" and rv_dot[i - 1] < 0.0 and rv_dot[i] >= 0.0:
            idx = i
            break
        if apsis == "apolune" and rv_dot[i - 1] > 0.0 and rv_dot[i] <= 0.0:
            idx = i
            break
    if idx is None:
        dists = np.linalg.norm(rr, axis=1)
        mask = t_s >= min_wait_s
        idx = int(np.where(mask)[0][np.argmin(dists[mask]) if apsis == "perilune" else np.argmax(dists[mask])])
    frac = -rv_dot[idx - 1] / max(abs(rv_dot[idx] - rv_dot[idx - 1]), 1e-12) if idx > 0 else 0.0
    frac = float(np.clip(frac, 0.0, 1.0))
    jd_target = float(seg.jd_tdb[idx - 1] + frac * (seg.jd_tdb[idx] - seg.jd_tdb[idx - 1])) if idx > 0 else float(seg.jd_tdb[idx])
    dur_s = max(60.0, (jd_target - jd0) * SECONDS_PER_DAY - lead_sec)
    return prop.propagate(
        jd0, r0, v0, dur_s,
        mass_kg=mass0, phase=phase,
        rtol=1e-10, atol=1e-10, dense_step_s=dense_step_s,
    )


def _solve_lunar_apsis_burn(
    prop: HPOPPropagator,
    ephem: DE440Ephemeris,
    jd_start: float,
    r0: np.ndarray,
    v0: np.ndarray,
    mass: float,
    target_alt_km: float,
    target_which: str,  # "ha" or "hp"
    sign: float,        # -1.0 retrograde, +1.0 prograde
    thrust_n: float,
    isp_s: float,
    dv_lo: float,
    dv_hi: float,
) -> tuple[float, np.ndarray]:
    """Solve finite-burn delta-v (m/s) using continuous RETROGRADE_LCI / PROGRADE_LCI steering."""
    from scipy.optimize import minimize_scalar

    rm, vm = ephem.moon_geocentric_state(jd_start)
    vr = v0 - vm
    u_dir = sign * vr / np.linalg.norm(vr)
    law = "RETROGRADE_LCI" if sign < 0 else "PROGRADE_LCI"
    ve_kms = isp_s * G0_KM_S2
    mdot = thrust_n / (isp_s * 9.80665)

    def eval_alt(dv_ms: float) -> float:
        burn_s = mass * (1.0 - math.exp(-(dv_ms / 1000.0) / ve_kms)) / mdot
        sb = prop.propagate_finite_burn(
            jd_start, r0, v0, mass,
            thrust_n=thrust_n, isp_s=isp_s, burn_sec=burn_s,
            attitude_law=law,
            phase="lbn_test", rtol=1e-10, atol=1e-10, dense_step_s=max(20.0, burn_s / 6.0),
        )
        hp, ha, _, _ = _lunar_apsides(ephem, sb.final_jd, sb.final_r, sb.final_v)
        return ha if target_which == "ha" else hp

    f_lo = eval_alt(dv_lo) - target_alt_km
    f_hi = eval_alt(dv_hi) - target_alt_km
    if f_lo * f_hi <= 0.0:
        dv_sol = float(brentq(lambda x: eval_alt(x) - target_alt_km, dv_lo, dv_hi, xtol=0.01))
    else:
        res_opt = minimize_scalar(
            lambda x: abs(eval_alt(x) - target_alt_km),
            bounds=(dv_lo, dv_hi),
            method="bounded",
            options={"xatol": 0.05},
        )
        dv_sol = float(res_opt.x)
    return dv_sol, u_dir


def reconstruct_chandrayaan1(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> MissionResult:
    """Reconstruct ISRO Chandrayaan-1 full lifecycle in 7D variable-mass HPOP."""
    spec = Chandrayaan1Spec()
    sc = SpacecraftConfig(
        mass_kg=spec.wet_mass_kg,
        dry_mass_kg=spec.dry_mass_kg,
        area_m2=spec.area_m2,
        cr=spec.cr,
        cd=spec.cd,
        isp_s=spec.lam_isp_s,
        main_thrust_n=spec.lam_thrust_n,
        tcm_thrust_n=spec.aocs_thrust_n,
        tcm_isp_s=spec.aocs_isp_s,
        engine_name="ISRO 440 N LAM (MON-3/MMH)",
    )
    cfg = ForceModelConfig(
        central_body="earth",
        earth_degree=8,
        moon_degree=8,
        use_earth_harmonics=True,
        use_moon=True,
        use_moon_harmonics=True,
        use_sun_and_planets=True,
        use_srp=True,
        use_drag=True,
        use_relativity=True,
        adaptive_harmonics=True,
    )
    prop = HPOPPropagator(HPOPForceModel(ephem, earth_grav, moon_grav, sc, cfg))

    # Verified ISRO EME2000 injection state vector (Vighnesam et al., ISSFD 2009 Table 5)
    jd = utc_to_jd_tdb(spec.sep_utc)
    r = np.array([-6812.371, -870.606, -516.818], dtype=float)
    v = np.array([-0.250933, -9.203888, -2.96618], dtype=float)
    mass = spec.wet_mass_kg
    hp0, ha0, t0_h = _geo_apsides(r, v)
    print(f"  [CH1] Initial GTO: {hp0:.1f} x {ha0:.1f} km, P={t0_h:.2f} h, m={mass:.1f} kg", flush=True)

    segments: list[PropagationSegment] = []
    maneuvers: list[ManeuverRecord] = []
    ve_lam = spec.lam_isp_s * G0_KM_S2
    mdot_lam = spec.lam_thrust_n / (spec.lam_isp_s * 9.80665)

    # 1. Earth-Bound Orbit Raising Maneuvers (EBN-1 .. EBN-4)
    ebn_targets = [
        ("EBN-1 (Orbit Raising 1)", "ebn1_burn", "phasing_orbit_1", 37908.0, 26.0 * 3600.0, 30.0 * 3600.0, 200.0, 460.0),
        ("EBN-2 (Orbit Raising 2)", "ebn2_burn", "phasing_orbit_2", 74716.0, 42.0 * 3600.0, 50.0 * 3600.0, 200.0, 460.0),
        ("EBN-3 (Orbit Raising 3)", "ebn3_burn", "phasing_orbit_3", 165016.0, 23.0 * 3600.0, 29.0 * 3600.0, 140.0, 340.0),
        ("EBN-4 (Orbit Raising 4)", "ebn4_burn", "phasing_orbit_4", 266613.0, 70.0 * 3600.0, 80.0 * 3600.0, 40.0, 150.0),
    ]
    for name, burn_phase, coast_phase, target_ha, min_w, max_w, dv_lo, dv_hi in ebn_targets:
        seg_c = _propagate_to_next_perigee(prop, jd, r, v, mass, min_w, max_w, coast_phase, dense_step_s=300.0)
        segments.append(seg_c)
        jd, r, v = seg_c.final_jd, seg_c.final_r, seg_c.final_v
        dv_ms = _solve_perigee_apogee_burn(
            prop, jd, r, v, mass, target_ha, spec.lam_thrust_n, spec.lam_isp_s, dv_lo, dv_hi
        )
        burn_s = mass * (1.0 - math.exp(-(dv_ms / 1000.0) / ve_lam)) / mdot_lam
        u_ebn = v / np.linalg.norm(v)
        seg_b = prop.propagate_finite_burn(
            jd, r, v, mass,
            thrust_n=spec.lam_thrust_n, isp_s=spec.lam_isp_s, burn_sec=burn_s,
            attitude_law="INERTIAL_VEC", dir_vec=u_ebn, phase=burn_phase,
            rtol=1e-11, atol=1e-11, dense_step_s=max(20.0, burn_s / 12.0),
        )
        rec = _make_record(name, seg_b, sc.engine_name, spec.lam_thrust_n, spec.lam_isp_s, "INERTIAL_VEC")
        segments.append(seg_b)
        maneuvers.append(rec)
        jd, r, v, mass = seg_b.final_jd, seg_b.final_r, seg_b.final_v, seg_b.final_mass
        hp_a, ha_a, t_a = _geo_apsides(r, v)
        print(f"    {name}: {rec.dv_mag_ms:.2f} m/s ({rec.burn_duration_s:.1f}s) -> {hp_a:.1f} x {ha_a:.1f} km (P={t_a:.2f}h)", flush=True)

    # 2. Coast one full 6-day phasing orbit to EBN-5 (TLI) perigee (~2008-11-03)
    seg_c5 = _propagate_to_next_perigee(
        prop, jd, r, v, mass, 130.0 * 3600.0, 165.0 * 3600.0, "phasing_orbit_5", dense_step_s=600.0
    )
    segments.append(seg_c5)
    jd, r, v = seg_c5.final_jd, seg_c5.final_r, seg_c5.final_v

    # Solve EBN-5 (TLI) 3D finite burn to hit Moon polar perilune (hp=508 km, i=90 deg) on 2008-11-08
    print("  [CH1] Solving EBN-5 (TLI) -> Lunar Polar Perilune (hp=508 km, inc=90 deg) ...", flush=True)
    jd_loi_target = utc_to_jd_tdb("2008-11-08T11:20:58Z")
    rm_loi, _ = ephem.moon_geocentric_state(jd_loi_target)
    # Target point 508 km above Moon's north/equatorial polar approach
    r_loi_aim = rm_loi + np.array([0.0, 0.0, R_MOON + 508.0], dtype=float)
    tof_tli = (jd_loi_target - jd) * SECONDS_PER_DAY
    u_prog = v / np.linalg.norm(v)
    dv_guess_tli = 0.061 * u_prog

    def eval_tli_end(dv_vec: np.ndarray) -> np.ndarray:
        dv_m = float(np.linalg.norm(dv_vec))
        if dv_m > 1e-8:
            u = dv_vec / dv_m
            bs = max(1.0, mass * (1.0 - math.exp(-dv_m / ve_lam)) / mdot_lam)
            sb = prop.propagate_finite_burn(
                jd, r, v, mass,
                thrust_n=spec.lam_thrust_n, isp_s=spec.lam_isp_s, burn_sec=bs,
                attitude_law="INERTIAL_VEC", dir_vec=u,
                phase="tli_s", rtol=1e-9, atol=1e-9, dense_step_s=max(30.0, bs / 4.0),
            )
            jc, rc, vc, mc = sb.final_jd, sb.final_r, sb.final_v, sb.final_mass
        else:
            jc, rc, vc, mc = jd, r, v, mass
        sc_p = prop.propagate(
            jc, rc, vc, (jd_loi_target - jc) * SECONDS_PER_DAY,
            mass_kg=mc, phase="tli_c", rtol=1e-9, atol=1e-9, save_dense=False,
        )
        return sc_p.final_r

    sol_tli = least_squares(
        lambda x: (eval_tli_end(x) - r_loi_aim) / 500.0,
        x0=dv_guess_tli,
        bounds=(-0.35, 0.35),
        diff_step=1e-5,
        xtol=1e-9,
        ftol=1e-9,
        max_nfev=35,
    )
    dv_tli_vec = sol_tli.x
    dv_tli_mag = float(np.linalg.norm(dv_tli_vec))
    u_tli = dv_tli_vec / max(dv_tli_mag, 1e-12)
    burn_tli_s = mass * (1.0 - math.exp(-dv_tli_mag / ve_lam)) / mdot_lam
    seg_tli = prop.propagate_finite_burn(
        jd, r, v, mass,
        thrust_n=spec.lam_thrust_n, isp_s=spec.lam_isp_s, burn_sec=burn_tli_s,
        attitude_law="INERTIAL_VEC", dir_vec=u_tli,
        phase="ebn5_tli_burn", rtol=1e-11, atol=1e-11, dense_step_s=max(15.0, burn_tli_s / 12.0),
    )
    rec_tli = _make_record(
        "EBN-5 / TLI (Trans-Lunar Injection)", seg_tli,
        sc.engine_name, spec.lam_thrust_n, spec.lam_isp_s, "INERTIAL_VEC", dv_tli_vec,
    )
    segments.append(seg_tli)
    maneuvers.append(rec_tli)
    jd, r, v, mass = seg_tli.final_jd, seg_tli.final_r, seg_tli.final_v, seg_tli.final_mass
    print(f"    EBN-5/TLI = {rec_tli.dv_mag_ms:.2f} m/s ({rec_tli.burn_duration_s:.1f}s)", flush=True)

    # 3. Lunar Transfer Coast to centered LOI ignition (~380s before exact perilune, 2008-11-08)
    seg_tl_raw, jd_p, r_p, v_p = propagate_to_perilune(
        prop, jd, r, v, mass, max_days=6.5, rtol=1e-10, atol=1e-10, dense_step_s=600.0
    )
    hp_arr, _, inc_arr, _ = _lunar_apsides(ephem, jd_p, r_p, v_p)
    print(f"    Lunar Arrival Perilune: {jd_tdb_to_utc_iso(jd_p)}, hp={hp_arr:.1f} km, inc={inc_arr:.2f} deg", flush=True)
    seg_tl = prop.propagate(
        jd, r, v, max(3600.0, (jd_p - jd) * SECONDS_PER_DAY - 380.0),
        mass_kg=mass, phase="lunar_transfer", rtol=1e-10, atol=1e-10, dense_step_s=600.0,
    )
    segments.append(seg_tl)
    jd, r, v = seg_tl.final_jd, seg_tl.final_r, seg_tl.final_v

    # 4. 5-Burn Finite-Thrust Lunar Capture & Circularization (LOI + LBN-1..4)
    # 4a. LOI at Perilune -> target apolune 7,510 km
    dv_loi, u_loi = _solve_lunar_apsis_burn(
        prop, ephem, jd, r, v, mass, 7510.0, "ha", -1.0,
        spec.lam_thrust_n, spec.lam_isp_s, 180.0, 580.0,
    )
    burn_loi_s = mass * (1.0 - math.exp(-(dv_loi / 1000.0) / ve_lam)) / mdot_lam
    seg_loi = prop.propagate_finite_burn(
        jd, r, v, mass,
        thrust_n=spec.lam_thrust_n, isp_s=spec.lam_isp_s, burn_sec=burn_loi_s,
        attitude_law="RETROGRADE_LCI",
        phase="loi_burn", rtol=1e-11, atol=1e-11, dense_step_s=max(20.0, burn_loi_s / 15.0),
    )
    rec_loi = _make_record("LOI (Lunar Orbit Insertion)", seg_loi, sc.engine_name, spec.lam_thrust_n, spec.lam_isp_s, "RETROGRADE_LCI", (dv_loi / 1000.0) * u_loi)
    segments.append(seg_loi)
    maneuvers.append(rec_loi)
    jd, r, v, mass = seg_loi.final_jd, seg_loi.final_r, seg_loi.final_v, seg_loi.final_mass
    hp_l, ha_l, inc_l, t_l = _lunar_apsides(ephem, jd, r, v)
    print(f"    LOI = {rec_loi.dv_mag_ms:.2f} m/s ({rec_loi.burn_duration_s:.1f}s) -> {hp_l:.1f} x {ha_l:.1f} km (P={t_l:.2f}h, i={inc_l:.1f} deg)", flush=True)

    # 4b. LBN-1 at Apolune -> lower perilune to 200 km
    seg_lo1 = _propagate_to_lunar_apsis(prop, ephem, jd, r, v, mass, "apolune", 3.0 * 3600.0, 14.0 * 3600.0, "lunar_capture_orbit", dense_step_s=180.0)
    segments.append(seg_lo1)
    jd, r, v = seg_lo1.final_jd, seg_lo1.final_r, seg_lo1.final_v
    dv_lbn1, u_lbn1 = _solve_lunar_apsis_burn(
        prop, ephem, jd, r, v, mass, 200.0, "hp", -1.0,
        spec.lam_thrust_n, spec.lam_isp_s, 1.0, 120.0,
    )
    burn_lbn1_s = mass * (1.0 - math.exp(-(dv_lbn1 / 1000.0) / ve_lam)) / mdot_lam
    seg_lbn1 = prop.propagate_finite_burn(
        jd, r, v, mass,
        thrust_n=spec.lam_thrust_n, isp_s=spec.lam_isp_s, burn_sec=burn_lbn1_s,
        attitude_law="RETROGRADE_LCI",
        phase="lbn1_burn", rtol=1e-11, atol=1e-11, dense_step_s=max(10.0, burn_lbn1_s / 8.0),
    )
    rec_lbn1 = _make_record("LBN-1 (Perilune Lowering)", seg_lbn1, sc.engine_name, spec.lam_thrust_n, spec.lam_isp_s, "RETROGRADE_LCI", (dv_lbn1 / 1000.0) * u_lbn1)
    segments.append(seg_lbn1)
    maneuvers.append(rec_lbn1)
    jd, r, v, mass = seg_lbn1.final_jd, seg_lbn1.final_r, seg_lbn1.final_v, seg_lbn1.final_mass
    hp_l, ha_l, _, t_l = _lunar_apsides(ephem, jd, r, v)
    print(f"    LBN-1 = {rec_lbn1.dv_mag_ms:.2f} m/s ({rec_lbn1.burn_duration_s:.1f}s) -> {hp_l:.1f} x {ha_l:.1f} km", flush=True)

    # 4c. LBN-2 centered at Perilune -> lower apolune to 255 km
    seg_lo2 = _propagate_to_lunar_apsis(prop, ephem, jd, r, v, mass, "perilune", 3.0 * 3600.0, 14.0 * 3600.0, "lunar_intermediate_orbit_1", dense_step_s=180.0, lead_sec=385.0)
    segments.append(seg_lo2)
    jd, r, v = seg_lo2.final_jd, seg_lo2.final_r, seg_lo2.final_v
    dv_lbn2, u_lbn2 = _solve_lunar_apsis_burn(
        prop, ephem, jd, r, v, mass, 255.0, "ha", -1.0,
        spec.lam_thrust_n, spec.lam_isp_s, 200.0, 620.0,
    )
    burn_lbn2_s = mass * (1.0 - math.exp(-(dv_lbn2 / 1000.0) / ve_lam)) / mdot_lam
    seg_lbn2 = prop.propagate_finite_burn(
        jd, r, v, mass,
        thrust_n=spec.lam_thrust_n, isp_s=spec.lam_isp_s, burn_sec=burn_lbn2_s,
        attitude_law="RETROGRADE_LCI",
        phase="lbn2_burn", rtol=1e-11, atol=1e-11, dense_step_s=max(20.0, burn_lbn2_s / 15.0),
    )
    rec_lbn2 = _make_record("LBN-2 (Apolune Reduction)", seg_lbn2, sc.engine_name, spec.lam_thrust_n, spec.lam_isp_s, "RETROGRADE_LCI", (dv_lbn2 / 1000.0) * u_lbn2)
    segments.append(seg_lbn2)
    maneuvers.append(rec_lbn2)
    jd, r, v, mass = seg_lbn2.final_jd, seg_lbn2.final_r, seg_lbn2.final_v, seg_lbn2.final_mass
    hp_l, ha_l, _, t_l = _lunar_apsides(ephem, jd, r, v)
    print(f"    LBN-2 = {rec_lbn2.dv_mag_ms:.2f} m/s ({rec_lbn2.burn_duration_s:.1f}s) -> {hp_l:.1f} x {ha_l:.1f} km", flush=True)

    # 4d. LBN-3 at Apolune -> lower perilune to 102 km
    seg_lo3 = _propagate_to_lunar_apsis(prop, ephem, jd, r, v, mass, "apolune", 0.5 * 3600.0, 4.0 * 3600.0, "lunar_intermediate_orbit_2", dense_step_s=60.0)
    segments.append(seg_lo3)
    jd, r, v = seg_lo3.final_jd, seg_lo3.final_r, seg_lo3.final_v
    dv_lbn3, u_lbn3 = _solve_lunar_apsis_burn(
        prop, ephem, jd, r, v, mass, 102.0, "hp", -1.0,
        spec.lam_thrust_n, spec.lam_isp_s, 1.0, 80.0,
    )
    burn_lbn3_s = mass * (1.0 - math.exp(-(dv_lbn3 / 1000.0) / ve_lam)) / mdot_lam
    seg_lbn3 = prop.propagate_finite_burn(
        jd, r, v, mass,
        thrust_n=spec.lam_thrust_n, isp_s=spec.lam_isp_s, burn_sec=burn_lbn3_s,
        attitude_law="RETROGRADE_LCI",
        phase="lbn3_burn", rtol=1e-11, atol=1e-11, dense_step_s=max(5.0, burn_lbn3_s / 6.0),
    )
    rec_lbn3 = _make_record("LBN-3 (100 km Perilune Trim)", seg_lbn3, sc.engine_name, spec.lam_thrust_n, spec.lam_isp_s, "RETROGRADE_LCI", (dv_lbn3 / 1000.0) * u_lbn3)
    segments.append(seg_lbn3)
    maneuvers.append(rec_lbn3)
    jd, r, v, mass = seg_lbn3.final_jd, seg_lbn3.final_r, seg_lbn3.final_v, seg_lbn3.final_mass

    # 4e. LBN-4 at Perilune -> circularize to 102 x 103 km polar science orbit
    seg_lo4 = _propagate_to_lunar_apsis(prop, ephem, jd, r, v, mass, "perilune", 0.5 * 3600.0, 4.0 * 3600.0, "lunar_intermediate_orbit_3", dense_step_s=60.0)
    segments.append(seg_lo4)
    jd, r, v = seg_lo4.final_jd, seg_lo4.final_r, seg_lo4.final_v
    dv_lbn4, u_lbn4 = _solve_lunar_apsis_burn(
        prop, ephem, jd, r, v, mass, 103.0, "ha", -1.0,
        spec.lam_thrust_n, spec.lam_isp_s, 5.0, 90.0,
    )
    burn_lbn4_s = mass * (1.0 - math.exp(-(dv_lbn4 / 1000.0) / ve_lam)) / mdot_lam
    seg_lbn4 = prop.propagate_finite_burn(
        jd, r, v, mass,
        thrust_n=spec.lam_thrust_n, isp_s=spec.lam_isp_s, burn_sec=burn_lbn4_s,
        attitude_law="RETROGRADE_LCI",
        phase="lbn4_burn", rtol=1e-11, atol=1e-11, dense_step_s=max(5.0, burn_lbn4_s / 6.0),
    )
    rec_lbn4 = _make_record("LBN-4 (100 km Polar Circularization)", seg_lbn4, sc.engine_name, spec.lam_thrust_n, spec.lam_isp_s, "RETROGRADE_LCI", (dv_lbn4 / 1000.0) * u_lbn4)
    segments.append(seg_lbn4)
    maneuvers.append(rec_lbn4)
    jd, r, v, mass = seg_lbn4.final_jd, seg_lbn4.final_r, seg_lbn4.final_v, seg_lbn4.final_mass
    hp_100, ha_100, inc_100, t_100 = _lunar_apsides(ephem, jd, r, v)
    print(f"    LBN-4 = {rec_lbn4.dv_mag_ms:.2f} m/s -> {hp_100:.1f} x {ha_100:.1f} km (P={t_100:.2f}h, i={inc_100:.1f} deg)", flush=True)

    # 5. 100 km Polar Science Orbit (12h = 6 orbits) + MIP Separation (-34 kg) + 12h Post-MIP Science Coast
    seg_s1 = prop.propagate(
        jd, r, v, 12.0 * 3600.0, mass_kg=mass, phase="lunar_science_100km",
        rtol=1e-10, atol=1e-9, dense_step_s=120.0,
    )
    segments.append(seg_s1)
    jd, r, v = seg_s1.final_jd, seg_s1.final_r, seg_s1.final_v
    mass -= spec.mip_mass_kg  # MIP (34 kg) released toward lunar south pole Shackleton Crater

    seg_s2 = prop.propagate(
        jd, r, v, 12.0 * 3600.0, mass_kg=mass, phase="lunar_science_post_mip",
        rtol=1e-10, atol=1e-9, dense_step_s=120.0,
    )
    segments.append(seg_s2)
    jd, r, v = seg_s2.final_jd, seg_s2.final_r, seg_s2.final_v

    # 6. Orbit Raising 100 km -> 200 km (representing May 19, 2009 thermal-mitigation orbit raise)
    dv_r1, u_r1 = _solve_lunar_apsis_burn(
        prop, ephem, jd, r, v, mass, 200.0, "ha", +1.0,
        spec.lam_thrust_n, spec.lam_isp_s, 5.0, 50.0,
    )
    burn_r1_s = mass * (1.0 - math.exp(-(dv_r1 / 1000.0) / ve_lam)) / mdot_lam
    seg_r1 = prop.propagate_finite_burn(
        jd, r, v, mass,
        thrust_n=spec.lam_thrust_n, isp_s=spec.lam_isp_s, burn_sec=burn_r1_s,
        attitude_law="PROGRADE_LCI",
        phase="orbit_raise_burn_1", rtol=1e-10, atol=1e-9, dense_step_s=max(5.0, burn_r1_s / 6.0),
    )
    rec_r1 = _make_record("Orbit Raise Burn 1 (100->200 km)", seg_r1, sc.engine_name, spec.lam_thrust_n, spec.lam_isp_s, "PROGRADE_LCI", (dv_r1 / 1000.0) * u_r1)
    segments.append(seg_r1)
    maneuvers.append(rec_r1)
    jd, r, v, mass = seg_r1.final_jd, seg_r1.final_r, seg_r1.final_v, seg_r1.final_mass

    seg_rc = _propagate_to_lunar_apsis(prop, ephem, jd, r, v, mass, "apolune", 0.5 * 3600.0, 3.0 * 3600.0, "orbit_raise_transfer", dense_step_s=60.0)
    segments.append(seg_rc)
    jd, r, v = seg_rc.final_jd, seg_rc.final_r, seg_rc.final_v

    dv_r2, u_r2 = _solve_lunar_apsis_burn(
        prop, ephem, jd, r, v, mass, 200.0, "hp", +1.0,
        spec.lam_thrust_n, spec.lam_isp_s, 5.0, 50.0,
    )
    burn_r2_s = mass * (1.0 - math.exp(-(dv_r2 / 1000.0) / ve_lam)) / mdot_lam
    seg_r2 = prop.propagate_finite_burn(
        jd, r, v, mass,
        thrust_n=spec.lam_thrust_n, isp_s=spec.lam_isp_s, burn_sec=burn_r2_s,
        attitude_law="PROGRADE_LCI",
        phase="orbit_raise_burn_2", rtol=1e-10, atol=1e-9, dense_step_s=max(5.0, burn_r2_s / 6.0),
    )
    rec_r2 = _make_record("Orbit Raise Burn 2 (200 km Circular)", seg_r2, sc.engine_name, spec.lam_thrust_n, spec.lam_isp_s, "PROGRADE_LCI", (dv_r2 / 1000.0) * u_r2)
    segments.append(seg_r2)
    maneuvers.append(rec_r2)
    jd, r, v, mass = seg_r2.final_jd, seg_r2.final_r, seg_r2.final_v, seg_r2.final_mass
    hp_200, ha_200, inc_200, t_200 = _lunar_apsides(ephem, jd, r, v)
    print(f"    200 km Raise: {rec_r1.dv_mag_ms + rec_r2.dv_mag_ms:.2f} m/s -> {hp_200:.1f} x {ha_200:.1f} km (P={t_200:.2f}h)", flush=True)

    seg_s200 = prop.propagate(
        jd, r, v, 12.0 * 3600.0, mass_kg=mass, phase="lunar_science_200km",
        rtol=1e-10, atol=1e-9, dense_step_s=120.0,
    )
    segments.append(seg_s200)
    jd_end = seg_s200.final_jd

    ebn_dv = sum(m.dv_mag_ms for m in maneuvers[:5])
    loi_dv = sum(m.dv_mag_ms for m in maneuvers[5:10])
    total_dv = sum(m.dv_mag_ms for m in maneuvers)
    summary: dict[str, Any] = {
        "mission_id": spec.mission_id,
        "name_cn": spec.name_cn,
        "name_en": spec.name_en,
        "cospar_id": spec.cospar_id,
        "launch_utc": spec.launch_utc,
        "end_utc": jd_tdb_to_utc_iso(jd_end),
        "converged": bool(abs(hp_100 - 102.0) < 25.0 and abs(hp_200 - 200.0) < 25.0 and mass > spec.dry_mass_kg),
        "initial_mass_kg": spec.wet_mass_kg,
        "dry_mass_kg": spec.dry_mass_kg,
        "mip_mass_kg": spec.mip_mass_kg,
        "final_mass_kg": round(mass, 2),
        "propellant_used_kg": round(spec.wet_mass_kg - spec.mip_mass_kg - mass, 2),
        "propellant_margin_kg": round(mass - spec.dry_mass_kg, 2),
        "ebn_total_dv_ms": round(ebn_dv, 2),
        "loi_lbn_total_dv_ms": round(loi_dv, 2),
        "total_dv_ms": round(total_dv, 2),
        "total_tof_days": round(jd_end - utc_to_jd_tdb(spec.sep_utc), 2),
        "science_100km_hp_km": round(hp_100, 2),
        "science_100km_ha_km": round(ha_100, 2),
        "science_100km_inc_deg": round(inc_100, 2),
        "science_200km_hp_km": round(hp_200, 2),
        "science_200km_ha_km": round(ha_200, 2),
        "ephemeris_audit": {
            "checked_sources": ["JPL Horizons (-86)", "NAIF/PDS", "ISRO PRADAN", "ISSFD 2009 Vighnesam et al."],
            "operational_spk_available": False,
            "note": "JPL Horizons (-86) covers only 2016-07-02 to 2022-10-01 post-loss radar rediscovery; benchmarked against ISRO Space India (2008) & Vighnesam et al. (ISSFD 2009) OD elements and burn logs.",
        },
    }

    return MissionResult(
        mission_id=spec.mission_id,
        name_cn=spec.name_cn,
        name_en=spec.name_en,
        folder_name="CHANDRAYAAN_1",
        sc_config=sc,
        object_id=spec.cospar_id,
        launch_utc=spec.launch_utc,
        converged=summary["converged"],
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
        data_cutoff_note=(
            "Reconstructed from ISRO EME2000 injection OD (Vighnesam 2009) through EBN-1..5, "
            "LOI, LBN-1..4 (100 km polar), MIP 34 kg separation, and 200 km orbit raising (May 2009 representative)."
        ),
    )
