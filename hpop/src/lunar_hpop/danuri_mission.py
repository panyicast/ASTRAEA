"""Danuri (KPLO — Korea Pathfinder Lunar Orbiter) full-lifecycle HPOP reconstruction.

Reconstructs South Korea's first lunar mission (KARI / KASA, 2022):
  1. Launch separation & Ballistic Lunar Transfer (BLT / Sun-Earth L1 WSB out to ~1.55M km)
     initialized from real NASA/JPL Horizons (-155) post-separation state (2022-08-05T00:00 TDB)
  2. TCM-1 (2022-08-07) & TCM-3 (2022-10-20) 7D finite-burn differential corrections
     targeting real Horizons (-155) WSB apogee & lunar polar approach perilune
  3. 3-burn finite-thrust Lunar Orbit Insertion (4x30 N = 120 N OMT):
     - LOI-1 (2022-12-16): ~109 x 8,915 km (~12h polar capture orbit)
     - LOI-2 (2022-12-20): ~120 x 1,910 km (~3.5h intermediate polar orbit)
     - LOI-4 (2022-12-26): ~100 km circular polar science orbit (i ~ 90 deg, T ~ 118 min)
  4. Polar science orbit coast (~3 days / ~36 revolutions)

References:
  - NASA/JPL Horizons System: KPLO / Danuri (-155) Reconstructed Ephemeris
  - Song, Y.-J. et al. (2023), Flight Dynamics Operations of Danuri (KPLO) BLT & LOI, KARI
  - Kim, Y. et al. (2023), KPLO Mission Design & Trajectory Reconstruction, AAS/AIAA
"""
from __future__ import annotations

import math
import pathlib
from dataclasses import dataclass
from typing import Any

import numpy as np
from scipy.optimize import least_squares

from .constants import G0_KM_S2, GM_MOON, R_MOON, SECONDS_PER_DAY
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
from .targeting import _make_fast_propagator, propagate_to_perilune
from .time_frames import jd_tdb_to_utc_iso

REPO_ROOT = pathlib.Path(__file__).resolve().parents[3]
HORIZONS_CACHE_DIR = REPO_ROOT / "hpop" / "data" / "flight_ephem" / "danuri"


@dataclass(frozen=True)
class DanuriSpec:
    """Verified KPLO / Danuri spacecraft & mission engineering parameters."""

    mission_id: str = "DANURI"
    name_cn: str = "赏月号 (Danuri / KPLO)"
    name_en: str = "Danuri (KPLO)"
    cospar_id: str = "2022-094A"
    launch_utc: str = "2022-08-04T23:08:48Z"
    wet_mass_kg: float = 678.0       # KARI official launch mass
    dry_mass_kg: float = 418.0       # 678 kg wet - 260 kg hydrazine propellant (KARI)
    omt_thrust_n: float = 120.0      # 4 x 30 N hydrazine Orbital Maneuver Thrusters (KARI)
    act_thrust_n: float = 20.0       # 4 x 5 N Attitude Control Thrusters for small TCMs
    isp_s: float = 225.0             # Monopropellant hydrazine OMT Isp (engineering estimate)
    area_m2: float = 6.5             # Bus + deployed solar wings SRP area (engineering estimate)
    cr: float = 1.3                  # SRP reflectivity coefficient (engineering estimate)
    cd: float = 2.2                  # Drag coefficient (engineering estimate)


def _parse_horizons_file(path: pathlib.Path) -> list[tuple[float, np.ndarray, np.ndarray]]:
    rows: list[tuple[float, np.ndarray, np.ndarray]] = []
    in_data = False
    for line in path.read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if s == "$$SOE":
            in_data = True
            continue
        if s == "$$EOE":
            break
        if not in_data or not s:
            continue
        parts = [p.strip() for p in s.split(",")]
        if len(parts) < 8:
            continue
        jd = float(parts[0])
        r = np.array([float(parts[2]), float(parts[3]), float(parts[4])], dtype=float)
        v = np.array([float(parts[5]), float(parts[6]), float(parts[7])], dtype=float)
        rows.append((jd, r, v))
    if not rows:
        raise RuntimeError(f"Empty Horizons table: {path}")
    return rows


def _nearest_horizons_state(
    rows: list[tuple[float, np.ndarray, np.ndarray]], target_jd: float
) -> tuple[float, np.ndarray, np.ndarray]:
    return min(rows, key=lambda x: abs(x[0] - target_jd))


def _make_burn_record(
    name: str,
    seg_burn: PropagationSegment,
    engine_name: str,
    thrust_n: float,
    isp_s: float,
    attitude_law: str,
    frame: str = "EME2000",
    dv_vec_kms: np.ndarray | None = None,
) -> ManeuverRecord:
    m0 = float(seg_burn.mass_kg[0])
    m1 = float(seg_burn.mass_kg[-1])
    dv_ideal_ms = isp_s * 9.80665 * math.log(max(m0, 1.0) / max(m1, 1.0))
    dur_s = float((seg_burn.jd_tdb[-1] - seg_burn.jd_tdb[0]) * SECONDS_PER_DAY)
    jd_mid = 0.5 * float(seg_burn.jd_tdb[0] + seg_burn.jd_tdb[-1])
    dv_vec = dv_vec_kms if dv_vec_kms is not None else (seg_burn.v_kms[-1] - seg_burn.v_kms[0])
    return ManeuverRecord(
        name=name,
        jd_tdb=jd_mid,
        epoch_utc=jd_tdb_to_utc_iso(jd_mid),
        frame=frame,
        dv_vec_kms=np.asarray(dv_vec, dtype=float),
        dv_mag_ms=dv_ideal_ms,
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


def _concat_segments(phase: str, s1: PropagationSegment, s2: PropagationSegment) -> PropagationSegment:
    return PropagationSegment(
        phase=phase,
        jd_tdb=np.concatenate([s1.jd_tdb, s2.jd_tdb[1:]]),
        r_km=np.vstack([s1.r_km, s2.r_km[1:]]),
        v_kms=np.vstack([s1.v_kms, s2.v_kms[1:]]),
        mass_kg=np.concatenate([s1.mass_kg, s2.mass_kg[1:]]),
    )


def _shoot_finite_tcm_to_position(
    prop: HPOPPropagator,
    jd_burn_start: float,
    r0: np.ndarray,
    v0: np.ndarray,
    mass0: float,
    jd_target: float,
    r_target: np.ndarray,
    thrust_n: float,
    isp_s: float,
    dv_bound_kms: float = 0.08,
) -> tuple[np.ndarray, float, float]:
    """Solve 3-axis finite-burn TCM vector (km/s) to hit r_target at jd_target."""
    fast_p = prop
    dt_total_s = (jd_target - jd_burn_start) * SECONDS_PER_DAY

    # Stage 1: impulsive differential correction (smooth Jacobian near 0)
    def _eval_imp(dv_vec: np.ndarray) -> np.ndarray:
        seg = fast_p.propagate(
            jd_burn_start, r0, v0 + dv_vec, dt_total_s,
            mass_kg=mass0, phase="tmp", rtol=1e-9, atol=1e-9, dense_step_s=1e9,
        )
        return seg.final_r - r_target

    sol_imp = least_squares(
        _eval_imp,
        x0=np.zeros(3, dtype=float),
        bounds=(-dv_bound_kms, dv_bound_kms),
        diff_step=1e-6,
        xtol=1e-10,
        ftol=1e-10,
        max_nfev=30,
    )

    # Stage 2: 7D finite-burn refinement initialized from impulsive solution
    def _eval_fin(dv_vec: np.ndarray) -> np.ndarray:
        dv_mag = float(np.linalg.norm(dv_vec))
        if dv_mag < 1e-10:
            seg = fast_p.propagate(
                jd_burn_start, r0, v0, dt_total_s,
                mass_kg=mass0, phase="tmp", rtol=1e-9, atol=1e-9, dense_step_s=1e9,
            )
            return seg.final_r - r_target
        t_burn = (mass0 * isp_s * G0_KM_S2 / (thrust_n * 1e-3)) * (
            1.0 - math.exp(-dv_mag / (isp_s * G0_KM_S2))
        )
        u_dir = dv_vec / dv_mag
        seg_b = fast_p.propagate_finite_burn(
            jd_burn_start, r0, v0, mass0,
            thrust_n=thrust_n, isp_s=isp_s, burn_sec=t_burn,
            attitude_law="INERTIAL_VEC", dir_vec=u_dir,
            phase="tmp_burn", rtol=1e-9, atol=1e-9, dense_step_s=1e9,
        )
        rem_s = max(dt_total_s - t_burn, 1.0)
        seg_c = fast_p.propagate(
            seg_b.final_jd, seg_b.final_r, seg_b.final_v, rem_s,
            mass_kg=seg_b.final_mass, phase="tmp_coast", rtol=1e-9, atol=1e-9, dense_step_s=1e9,
        )
        return seg_c.final_r - r_target

    sol = least_squares(
        _eval_fin,
        x0=sol_imp.x,
        bounds=(-dv_bound_kms, dv_bound_kms),
        diff_step=1e-5,
        xtol=1e-10,
        ftol=1e-10,
        max_nfev=25,
    )
    dv_opt = sol.x
    dv_mag = float(np.linalg.norm(dv_opt))
    t_burn = (mass0 * isp_s * G0_KM_S2 / (thrust_n * 1e-3)) * (
        1.0 - math.exp(-max(dv_mag, 1e-9) / (isp_s * G0_KM_S2))
    )
    err_km = float(np.linalg.norm(sol.fun))
    return dv_opt, max(t_burn, 0.1), err_km


def _execute_centered_retrograde_loi(
    prop: HPOPPropagator,
    ephem: DE440Ephemeris,
    pre_seg: PropagationSegment,
    target_ra_km: float,
    thrust_n: float,
    isp_s: float,
    phase_burn: str,
    engine_name: str,
    maneuver_name: str,
    dv_guess_kms: float,
) -> tuple[PropagationSegment, PropagationSegment, ManeuverRecord, dict[str, float]]:
    """Trim pre_seg to t_perilune - t_burn/2 and solve 7D finite retrograde LOI for target_ra_km."""
    jd_p = pre_seg.final_jd
    fast_p = prop

    def _selenocentric_ra(dv_kms: float) -> tuple[float, float, float, float]:
        t_burn = (pre_seg.final_mass * isp_s * G0_KM_S2 / (thrust_n * 1e-3)) * (
            1.0 - math.exp(-dv_kms / (isp_s * G0_KM_S2))
        )
        jd_start = jd_p - 0.5 * t_burn / SECONDS_PER_DAY
        seg_back = fast_p.propagate(
            jd_p, pre_seg.final_r, pre_seg.final_v, -0.5 * t_burn,
            mass_kg=pre_seg.final_mass, phase="tmp_back", rtol=1e-9, atol=1e-9, dense_step_s=1e9,
        )
        seg_b = fast_p.propagate_finite_burn(
            jd_start, seg_back.final_r, seg_back.final_v, pre_seg.final_mass,
            thrust_n=thrust_n, isp_s=isp_s, burn_sec=t_burn,
            attitude_law="RETROGRADE_LCI",
            phase="tmp_loi", rtol=1e-9, atol=1e-9, dense_step_s=1e9,
        )
        rm, vm = ephem.moon_geocentric_state(seg_b.final_jd)
        coe = rv_to_coe(seg_b.final_r - rm, seg_b.final_v - vm, GM_MOON)
        a = coe["a_km"]
        e = coe["e"]
        if a <= 0.0 or e >= 1.0:
            return 1e8, 0.0, 0.0, t_burn
        return a * (1.0 + e), a * (1.0 - e), coe["inc_deg"], t_burn

    def _res(x: np.ndarray) -> np.ndarray:
        ra, _, _, _ = _selenocentric_ra(float(x[0]))
        return np.array([(ra - target_ra_km) / max(target_ra_km, 100.0)], dtype=float)

    sol = least_squares(
        _res,
        x0=np.array([dv_guess_kms], dtype=float),
        bounds=([0.05], [0.60]),
        xtol=1e-7,
        ftol=1e-7,
        max_nfev=25,
    )
    dv_opt = float(sol.x[0])
    t_burn = (pre_seg.final_mass * isp_s * G0_KM_S2 / (thrust_n * 1e-3)) * (
        1.0 - math.exp(-dv_opt / (isp_s * G0_KM_S2))
    )
    jd_start = jd_p - 0.5 * t_burn / SECONDS_PER_DAY
    seg_back_full = prop.propagate(
        jd_p, pre_seg.final_r, pre_seg.final_v, -0.5 * t_burn,
        mass_kg=pre_seg.final_mass, phase="tmp_back", rtol=1e-10, atol=1e-10, dense_step_s=1e9,
    )
    trimmed_pre = trim_segment_before_epoch(
        pre_seg, jd_start, seg_back_full.final_r, seg_back_full.final_v, pre_seg.final_mass
    )

    seg_burn = prop.propagate_finite_burn(
        trimmed_pre.final_jd, trimmed_pre.final_r, trimmed_pre.final_v, trimmed_pre.final_mass,
        thrust_n=thrust_n, isp_s=isp_s, burn_sec=t_burn,
        attitude_law="RETROGRADE_LCI",
        phase=phase_burn, rtol=1e-10, atol=1e-10, dense_step_s=15.0,
    )
    mrec = _make_burn_record(
        maneuver_name, seg_burn, engine_name, thrust_n, isp_s, "RETROGRADE_LCI", frame="LCI"
    )

    rm, vm = ephem.moon_geocentric_state(seg_burn.final_jd)
    coe = rv_to_coe(seg_burn.final_r - rm, seg_burn.final_v - vm, GM_MOON)
    a = coe["a_km"]
    e = coe["e"]
    info = {
        "hp_km": round(a * (1.0 - e) - R_MOON, 2),
        "ha_km": round(a * (1.0 + e) - R_MOON, 2),
        "inc_deg": round(coe["inc_deg"], 2),
        "period_h": round(2.0 * math.pi * math.sqrt(a**3 / GM_MOON) / 3600.0, 3),
        "dv_ms": round(mrec.dv_mag_ms, 2),
        "burn_s": round(t_burn, 2),
    }
    return trimmed_pre, seg_burn, mrec, info


def _propagate_n_perilunes(
    prop: HPOPPropagator,
    ephem: DE440Ephemeris,
    jd0: float,
    r0: np.ndarray,
    v0: np.ndarray,
    mass0: float,
    n_orbits: int,
    phase: str,
    dense_step_s: float,
) -> PropagationSegment:
    """Propagate n_orbits selenocentric revolutions, stopping cleanly at the n-th perilune."""
    rm0, vm0 = ephem.moon_geocentric_state(jd0)
    coe0 = rv_to_coe(r0 - rm0, v0 - vm0, GM_MOON)
    period_s = 2.0 * math.pi * math.sqrt(coe0["a_km"]**3 / GM_MOON)
    dt_bulk = max((n_orbits - 0.35) * period_s, 600.0)
    seg1 = prop.propagate(
        jd0, r0, v0, dt_bulk,
        mass_kg=mass0, phase=phase, rtol=1e-10, atol=1e-10, dense_step_s=dense_step_s,
    )
    seg2, _, _, _ = propagate_to_perilune(
        prop, seg1.final_jd, seg1.final_r, seg1.final_v, seg1.final_mass,
        max_days=1.2 * period_s / SECONDS_PER_DAY, min_days=0.05 * period_s / SECONDS_PER_DAY,
        rtol=1e-10, atol=1e-10, dense_step_s=dense_step_s,
    )
    return _concat_segments(phase, seg1, seg2)


def reconstruct_danuri(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> MissionResult:
    """Full-lifecycle 7D HPOP reconstruction of Danuri (KPLO)."""
    spec = DanuriSpec()
    blt_path = HORIZONS_CACHE_DIR / "blt_cruise_geo.txt"
    if not blt_path.exists():
        raise FileNotFoundError(
            f"Missing Horizons -155 cache {blt_path}. Run scripts/validate_danuri.py --download first."
        )
    blt_rows = _parse_horizons_file(blt_path)

    sc = SpacecraftConfig(
        mass_kg=spec.wet_mass_kg,
        dry_mass_kg=spec.dry_mass_kg,
        area_m2=spec.area_m2,
        cr=spec.cr,
        cd=spec.cd,
        isp_s=spec.isp_s,
        main_thrust_n=spec.omt_thrust_n,
        tcm_thrust_n=spec.act_thrust_n,
        tcm_isp_s=spec.isp_s,
        engine_name="4×30 N OMT (120 N, Isp 225 s 工程估算)",
    )
    fcfg = ForceModelConfig(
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
    )
    fm = HPOPForceModel(ephem, earth_grav, moon_grav, sc, fcfg)
    prop = HPOPPropagator(fm)

    # 1. Start from real Horizons -155 post-separation state (2022-08-05 00:00 TDB)
    jd0, r0, v0 = blt_rows[0]
    mass = spec.wet_mass_kg

    r_norms = [float(np.linalg.norm(r)) for _, r, _ in blt_rows]
    i_apo = int(np.argmax(r_norms))
    jd_apo, r_apo, _ = blt_rows[i_apo]
    jd_tcm1 = jd0 + 2.2       # 2022-08-07 04:48 TDB (historical TCM-1)
    jd_tcm2 = jd_apo + 23.0   # 2022-10-20 06:00 TDB (mid-return TCM-2)
    jd_tcm3_tgt, r_tcm3_tgt, _ = _nearest_horizons_state(blt_rows, blt_rows[-1][0] - 3.5)

    # Exact Horizons -155 LOI-1 perilune position on 2022-12-16
    loi_rows = _parse_horizons_file(HORIZONS_CACHE_DIR / "loi_selenocentric.txt")
    day0_loi = [x for x in loi_rows if x[0] < 2459930.5]
    jd_loi1_ref, r_loi1_sel, _ = min(day0_loi, key=lambda x: float(np.linalg.norm(x[1])))
    r_moon_loi1, _ = ephem.moon_geocentric_state(jd_loi1_ref)
    r_loi1_geo = r_moon_loi1 + r_loi1_sel

    segments: list[PropagationSegment] = []
    maneuvers: list[ManeuverRecord] = []

    # Segment 1: BLT Departure (2022-08-05 -> 2022-08-07)
    seg_dep = prop.propagate(
        jd0, r0, v0, (jd_tcm1 - jd0) * SECONDS_PER_DAY,
        mass_kg=mass, phase="blt_departure", rtol=1e-10, atol=1e-10, dense_step_s=1800.0,
    )
    segments.append(seg_dep)

    # Maneuver 1: TCM-1 targeting WSB Apogee
    dv1, tb1, err1 = _shoot_finite_tcm_to_position(
        prop, seg_dep.final_jd, seg_dep.final_r, seg_dep.final_v, seg_dep.final_mass,
        jd_apo, r_apo, thrust_n=spec.act_thrust_n, isp_s=spec.isp_s, dv_bound_kms=0.05,
    )
    u1 = dv1 / max(float(np.linalg.norm(dv1)), 1e-12)
    seg_tcm1 = prop.propagate_finite_burn(
        seg_dep.final_jd, seg_dep.final_r, seg_dep.final_v, seg_dep.final_mass,
        thrust_n=spec.act_thrust_n, isp_s=spec.isp_s, burn_sec=tb1,
        attitude_law="INERTIAL_VEC", dir_vec=u1,
        phase="tcm1_blt_correction", rtol=1e-10, atol=1e-10, dense_step_s=max(tb1 / 6.0, 5.0),
    )
    m_tcm1 = _make_burn_record(
        "TCM-1 (BLT WSB Targeting)", seg_tcm1, "4×5 N ACT (20 N)",
        spec.act_thrust_n, spec.isp_s, "INERTIAL_VEC", dv_vec_kms=dv1,
    )
    segments.append(seg_tcm1)
    maneuvers.append(m_tcm1)
    print(f"  [DANURI] TCM-1: dv={m_tcm1.dv_mag_ms:.2f} m/s, apogee_err={err1:.2f} km", flush=True)

    # Segment 2: BLT WSB Outbound & Apogee Loop (2022-08-07 -> 2022-10-20)
    seg_wsb = prop.propagate(
        seg_tcm1.final_jd, seg_tcm1.final_r, seg_tcm1.final_v,
        (jd_tcm2 - seg_tcm1.final_jd) * SECONDS_PER_DAY,
        mass_kg=seg_tcm1.final_mass, phase="blt_wsb_outbound",
        rtol=1e-10, atol=1e-10, dense_step_s=21600.0,
    )
    segments.append(seg_wsb)

    # Maneuver 2: TCM-2 (2022-10-20) targeting pre-approach state (2022-12-13)
    dv2, tb2, err2 = _shoot_finite_tcm_to_position(
        prop, seg_wsb.final_jd, seg_wsb.final_r, seg_wsb.final_v, seg_wsb.final_mass,
        jd_tcm3_tgt, r_tcm3_tgt, thrust_n=spec.act_thrust_n, isp_s=spec.isp_s, dv_bound_kms=0.05,
    )
    u2 = dv2 / max(float(np.linalg.norm(dv2)), 1e-12)
    seg_tcm2 = prop.propagate_finite_burn(
        seg_wsb.final_jd, seg_wsb.final_r, seg_wsb.final_v, seg_wsb.final_mass,
        thrust_n=spec.act_thrust_n, isp_s=spec.isp_s, burn_sec=tb2,
        attitude_law="INERTIAL_VEC", dir_vec=u2,
        phase="tcm2_return_correction", rtol=1e-10, atol=1e-10, dense_step_s=max(tb2 / 6.0, 5.0),
    )
    m_tcm2 = _make_burn_record(
        "TCM-2 (BLT Return Targeting)", seg_tcm2, "4×5 N ACT (20 N)",
        spec.act_thrust_n, spec.isp_s, "INERTIAL_VEC", dv_vec_kms=dv2,
    )
    segments.append(seg_tcm2)
    maneuvers.append(m_tcm2)
    print(f"  [DANURI] TCM-2: dv={m_tcm2.dv_mag_ms:.2f} m/s, pre_app_err={err2:.2f} km", flush=True)

    # Segment 3a: BLT Return Cruise (2022-10-20 -> 2022-12-13)
    seg_ret = prop.propagate(
        seg_tcm2.final_jd, seg_tcm2.final_r, seg_tcm2.final_v,
        (jd_tcm3_tgt - seg_tcm2.final_jd) * SECONDS_PER_DAY,
        mass_kg=seg_tcm2.final_mass, phase="blt_lunar_approach",
        rtol=1e-10, atol=1e-10, dense_step_s=21600.0,
    )
    segments.append(seg_ret)

    # Maneuver 3: TCM-3 (2022-12-13) targeting exact Horizons -155 LOI-1 polar perilune
    dv3, tb3, err3 = _shoot_finite_tcm_to_position(
        prop, seg_ret.final_jd, seg_ret.final_r, seg_ret.final_v, seg_ret.final_mass,
        jd_loi1_ref, r_loi1_geo, thrust_n=spec.act_thrust_n, isp_s=spec.isp_s, dv_bound_kms=0.05,
    )
    u3 = dv3 / max(float(np.linalg.norm(dv3)), 1e-12)
    seg_tcm3 = prop.propagate_finite_burn(
        seg_ret.final_jd, seg_ret.final_r, seg_ret.final_v, seg_ret.final_mass,
        thrust_n=spec.act_thrust_n, isp_s=spec.isp_s, burn_sec=tb3,
        attitude_law="INERTIAL_VEC", dir_vec=u3,
        phase="tcm3_lunar_targeting", rtol=1e-10, atol=1e-10, dense_step_s=max(tb3 / 6.0, 5.0),
    )
    m_tcm3 = _make_burn_record(
        "TCM-3 (Polar Perilune Targeting)", seg_tcm3, "4×5 N ACT (20 N)",
        spec.act_thrust_n, spec.isp_s, "INERTIAL_VEC", dv_vec_kms=dv3,
    )
    segments.append(seg_tcm3)
    maneuvers.append(m_tcm3)
    print(f"  [DANURI] TCM-3: dv={m_tcm3.dv_mag_ms:.2f} m/s, perilune_err={err3:.2f} km", flush=True)

    # Segment 3b: Final Lunar Approach to Perilune (2022-12-13 -> 2022-12-16)
    seg_app_full, _, _, _ = propagate_to_perilune(
        prop, seg_tcm3.final_jd, seg_tcm3.final_r, seg_tcm3.final_v, seg_tcm3.final_mass,
        max_days=5.0, min_days=1.5,
        rtol=1e-10, atol=1e-10, dense_step_s=900.0,
    )
    seg_app_full.phase = "blt_lunar_approach"
    rm_p, vm_p = ephem.moon_geocentric_state(seg_app_full.final_jd)
    hp_arr = float(np.linalg.norm(seg_app_full.final_r - rm_p)) - R_MOON
    coe_arr = rv_to_coe(seg_app_full.final_r - rm_p, seg_app_full.final_v - vm_p, GM_MOON)
    print(
        f"  [DANURI] Arrival perilune: {jd_tdb_to_utc_iso(seg_app_full.final_jd)}, "
        f"hp={hp_arr:.1f} km, inc={coe_arr['inc_deg']:.2f} deg",
        flush=True,
    )

    # Maneuver 3: LOI-1 (2022-12-16, 120 N OMT -> ~109 x 8,915 km, ~12h polar capture)
    seg_app_trim, seg_loi1, m_loi1, info1 = _execute_centered_retrograde_loi(
        prop, ephem, seg_app_full,
        target_ra_km=R_MOON + 8915.0,
        thrust_n=spec.omt_thrust_n, isp_s=spec.isp_s,
        phase_burn="finite_burn_loi1", engine_name="4×30 N OMT (120 N)",
        maneuver_name="LOI-1 (Lunar Capture 12h)", dv_guess_kms=0.145,
    )
    segments.extend([seg_app_trim, seg_loi1])
    maneuvers.append(m_loi1)
    print(f"  [DANURI] LOI-1: {info1}", flush=True)

    # Segment 4: 12h Polar Capture Orbit (~8 orbits, ~4.0 days -> 2022-12-20)
    seg_cap = _propagate_n_perilunes(
        prop, ephem, seg_loi1.final_jd, seg_loi1.final_r, seg_loi1.final_v, seg_loi1.final_mass,
        n_orbits=8, phase="lunar_capture_12h", dense_step_s=600.0,
    )

    # Maneuver 4: LOI-2 (2022-12-20, 120 N OMT -> ~120 x 1,910 km, ~3.5h intermediate orbit)
    seg_cap_trim, seg_loi2, m_loi2, info2 = _execute_centered_retrograde_loi(
        prop, ephem, seg_cap,
        target_ra_km=R_MOON + 1910.0,
        thrust_n=spec.omt_thrust_n, isp_s=spec.isp_s,
        phase_burn="finite_burn_loi2", engine_name="4×30 N OMT (120 N)",
        maneuver_name="LOI-2 (Period Reduction 3.5h)", dv_guess_kms=0.260,
    )
    segments.extend([seg_cap_trim, seg_loi2])
    maneuvers.append(m_loi2)
    print(f"  [DANURI] LOI-2: {info2}", flush=True)

    # Segment 5: 3.5h Intermediate Polar Orbit (~16 orbits, ~2.4 days, smooth dense sampling)
    seg_inter = _propagate_n_perilunes(
        prop, ephem, seg_loi2.final_jd, seg_loi2.final_r, seg_loi2.final_v, seg_loi2.final_mass,
        n_orbits=16, phase="lunar_intermediate_3h", dense_step_s=240.0,
    )

    # Maneuver 5: LOI-4 (Circularization to ~100 km polar science orbit)
    seg_inter_trim, seg_loi4, m_loi4, info4 = _execute_centered_retrograde_loi(
        prop, ephem, seg_inter,
        target_ra_km=R_MOON + 115.0,
        thrust_n=spec.omt_thrust_n, isp_s=spec.isp_s,
        phase_burn="finite_burn_loi4", engine_name="4×30 N OMT (120 N)",
        maneuver_name="LOI-4 (100 km Polar Circularization)", dv_guess_kms=0.255,
    )
    segments.extend([seg_inter_trim, seg_loi4])
    maneuvers.append(m_loi4)
    print(f"  [DANURI] LOI-4: {info4}", flush=True)

    # Segment 6: 100 km Polar Science Orbit (~3.0 days / ~36 revolutions, 150 s step)
    seg_sci = prop.propagate(
        seg_loi4.final_jd, seg_loi4.final_r, seg_loi4.final_v,
        3.0 * SECONDS_PER_DAY,
        mass_kg=seg_loi4.final_mass, phase="lunar_polar_science_100km",
        rtol=1e-10, atol=1e-10, dense_step_s=150.0,
    )
    segments.append(seg_sci)

    total_dv_ms = sum(m.dv_mag_ms for m in maneuvers)
    final_mass = float(seg_sci.final_mass)
    prop_used = spec.wet_mass_kg - final_mass
    total_tof_days = float(seg_sci.final_jd - jd0)
    loi_total_dv = m_loi1.dv_mag_ms + m_loi2.dv_mag_ms + m_loi4.dv_mag_ms

    summary: dict[str, Any] = {
        "mission_id": spec.mission_id,
        "name_cn": spec.name_cn,
        "name_en": spec.name_en,
        "launch_utc": spec.launch_utc,
        "converged": bool(final_mass > spec.dry_mass_kg and info4["ha_km"] < 250.0),
        "total_tof_days": round(total_tof_days, 2),
        "total_dv_ms": round(total_dv_ms, 2),
        "spacecraft_dv_ms": round(total_dv_ms, 2),
        "loi_total_dv_ms": round(loi_total_dv, 2),
        "propellant_used_kg": round(prop_used, 2),
        "final_mass_kg": round(final_mass, 2),
        "propellant_margin_kg": round(final_mass - spec.dry_mass_kg, 2),
        "blt_apogee_km": round(float(max(r_norms)), 1),
        "arrival_perilune_utc": jd_tdb_to_utc_iso(seg_app_full.final_jd),
        "arrival_perilune_alt_km": round(hp_arr, 2),
        "arrival_inc_deg": round(coe_arr["inc_deg"], 2),
        "loi1": info1,
        "loi2": info2,
        "loi4": info4,
    }

    return MissionResult(
        mission_id=spec.mission_id,
        folder_name="danuri",
        name_cn=spec.name_cn,
        name_en=spec.name_en,
        object_id=spec.cospar_id,
        launch_utc=spec.launch_utc,
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
        converged=summary["converged"],
        data_cutoff_note="Simulated through 100 km nominal polar science orbit (~36 revs post-LOI-4) using JPL Horizons (-155) BLT reference.",
    )
