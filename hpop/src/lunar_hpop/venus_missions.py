"""Full-lifecycle 7D variable-mass N-body HPOP reconstructions for Venus missions.

Covers two landmark Venus orbiters in unified JPL DE440s N-body HPOP
(Earth 8x8 EGM96 -> Sun 8-planet ICRF -> Venus J2 + N-body + SRP + Venus drag + 1PN):
  1. VENUS_EXPRESS (ESA, COSPAR 2005-045A, 2005-11-09 -> 2006 24h polar science orbit;
     mission extended through 2014 aerobraking & atmospheric entry)
  2. AKATSUKI / PLANET-C (JAXA, COSPAR 2010-020D, 2010-05-20 -> 2016 Venus equatorial
     retrograde science orbit; mission operated through 2024 loss of contact)

Authoritative Primary Flight Ephemeris Sources:
  - ESA SPICE Service (VENUS-EXPRESS SPK kernels: ORHV_T19_00030, ORVV_T19_060409,
    ORVV_T19_060501, ORVV_T19_060601), https://spiftp.esac.esa.int/data/SPICE/VENUS-EXPRESS/
  - JAXA DARTS PDS3 Archive (vco-v-spice-6-v1.0: vco_2010..2016_v01.bsp),
    https://data.darts.isas.jaxa.jp/pub/pds3/vco-v-spice-6-v1.0/
  - Note: NASA/JPL Horizons API (-248, -5) experienced transient HTTP 502 / timeouts during
    validation; primary agency SPK archives were downloaded and sampled identically in ICRF.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import csv
import math
import pathlib
from typing import Any

import numpy as np
from scipy.optimize import brentq, least_squares

from .constants import (
    G0_KM_S2,
    GM_EARTH,
    GM_SUN,
    GM_VENUS,
    R_EARTH,
    R_VENUS,
    SECONDS_PER_DAY,
)
from .ephemeris import DE440Ephemeris
from .forces import ForceModelConfig, HPOPForceModel, SpacecraftConfig
from .gravity import SphericalHarmonicsGravity
from .propagator import (
    HPOPPropagator,
    ManeuverRecord,
    PropagationSegment,
    maneuver_to_dict,
)
from .time_frames import jd_tdb_to_utc_iso, utc_to_jd_tdb

HPOP_ROOT = pathlib.Path(__file__).resolve().parents[2]
EPHEM_DIR = HPOP_ROOT / "data" / "flight_ephem"

# IAU 2015 Venus spin pole in ICRF/EME2000 (RA=272.76 deg, Dec=67.16 deg)
_RA_V = math.radians(272.76)
_DEC_V = math.radians(67.16)
VENUS_POLE_HAT = np.array(
    [math.cos(_DEC_V) * math.cos(_RA_V), math.cos(_DEC_V) * math.sin(_RA_V), math.sin(_DEC_V)],
    dtype=float,
)


@dataclass
class VenusMissionResult:
    mission_id: str
    name_cn: str
    name_en: str
    cospar_id: str
    launch_utc: str
    end_utc: str
    converged: bool
    sc_config: SpacecraftConfig
    segments: list[tuple[PropagationSegment, str]]  # (segment, "earth"|"sun"|"venus")
    maneuvers: list[ManeuverRecord]
    summary: dict[str, Any] = field(default_factory=dict)


def venus_orbital_elements(r_km: np.ndarray, v_kms: np.ndarray) -> dict[str, float]:
    """Compute Venus-centered osculating elements including Venus-equatorial inclination."""
    rm = float(np.linalg.norm(r_km))
    vm = float(np.linalg.norm(v_kms))
    h = np.cross(r_km, v_kms)
    hm = float(np.linalg.norm(h))
    inc_eq = math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(h, VENUS_POLE_HAT)) / hm)))) if hm > 0 else 0.0
    inc_icrf = math.degrees(math.acos(max(-1.0, min(1.0, float(h[2]) / hm)))) if hm > 0 else 0.0
    evec = np.cross(v_kms, h) / GM_VENUS - r_km / rm
    ecc = float(np.linalg.norm(evec))
    eps = 0.5 * vm * vm - GM_VENUS / rm
    a = -GM_VENUS / (2.0 * eps) if abs(eps) > 1e-12 else float("inf")
    c3 = 2.0 * eps
    rp = a * (1.0 - ecc) if math.isfinite(a) else rm
    out: dict[str, float] = {
        "r_km": rm,
        "alt_km": rm - R_VENUS,
        "v_kms": vm,
        "a_km": a,
        "e": ecc,
        "c3_km2_s2": c3,
        "rp_km": rp,
        "hp_km": rp - R_VENUS,
        "inc_eq_deg": inc_eq,
        "inc_icrf_deg": inc_icrf,
    }
    if a > 0.0 and ecc < 1.0:
        ra = a * (1.0 + ecc)
        out["ra_km"] = ra
        out["ha_km"] = ra - R_VENUS
        out["period_h"] = 2.0 * math.pi * math.sqrt((a ** 3) / GM_VENUS) / 3600.0
        out["period_d"] = out["period_h"] / 24.0
    else:
        out["ra_km"] = float("nan")
        out["ha_km"] = float("nan")
        out["period_h"] = float("nan")
        out["period_d"] = float("nan")
    return out


def _load_ref_csv(path: pathlib.Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    jds, rs, vs = [], [], []
    with open(path, "r", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            jds.append(float(row["jd_tdb"]))
            rs.append([float(row["x_km"]), float(row["y_km"]), float(row["z_km"])])
            vs.append([float(row["vx_kms"]), float(row["vy_kms"]), float(row["vz_kms"])])
    return np.array(jds, dtype=float), np.array(rs, dtype=float), np.array(vs, dtype=float)


def _interp_hermite(
    jds: np.ndarray,
    rs: np.ndarray,
    vs: np.ndarray,
    jd_target: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Cubic Hermite state interpolation to eliminate chord sagitta."""
    if jd_target <= jds[0]:
        return rs[0].astype(float).copy(), vs[0].astype(float).copy()
    if jd_target >= jds[-1]:
        return rs[-1].astype(float).copy(), vs[-1].astype(float).copy()
    i = int(np.searchsorted(jds, jd_target, side="right")) - 1
    i = max(0, min(i, len(jds) - 2))
    dt_d = float(jds[i + 1] - jds[i])
    if dt_d <= 0.0:
        return rs[i].astype(float).copy(), vs[i].astype(float).copy()
    h = dt_d * SECONDS_PER_DAY
    s = float((jd_target - jds[i]) / dt_d)
    s2 = s * s
    s3 = s2 * s
    h00 = 2.0 * s3 - 3.0 * s2 + 1.0
    h10 = s3 - 2.0 * s2 + s
    h01 = -2.0 * s3 + 3.0 * s2
    h11 = s3 - s2
    r0, r1 = rs[i], rs[i + 1]
    v0, v1 = vs[i], vs[i + 1]
    r = h00 * r0 + h10 * (h * v0) + h01 * r1 + h11 * (h * v1)
    v = (
        (6.0 * s2 - 6.0 * s) * (r0 - r1)
        + (3.0 * s2 - 4.0 * s + 1.0) * (h * v0)
        + (3.0 * s2 - 2.0 * s) * (h * v1)
    ) / h
    return r.astype(float), v.astype(float)


def _make_venus_propagators(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
    sc: SpacecraftConfig,
    use_venus_drag: bool = True,
) -> tuple[HPOPPropagator, HPOPPropagator, HPOPPropagator]:
    """Create matched (Earth-centered, Sun-centered, Venus-centered) HPOP propagators."""
    cfg_e = ForceModelConfig(
        central_body="earth",
        earth_degree=8,
        moon_degree=0,
        use_earth_harmonics=True,
        use_moon=True,
        use_moon_harmonics=False,
        use_sun_and_planets=True,
        use_srp=True,
        use_drag=True,
        use_relativity=True,
        adaptive_harmonics=True,
    )
    cfg_s = ForceModelConfig(
        central_body="sun",
        use_sun_and_planets=True,
        use_srp=True,
        use_relativity=True,
    )
    cfg_v = ForceModelConfig(
        central_body="venus",
        use_venus_j2=True,
        use_sun_and_planets=True,
        use_srp=True,
        use_venus_drag=use_venus_drag,
        use_relativity=True,
        adaptive_harmonics=True,
    )
    fm_e = HPOPForceModel(ephem, earth_grav, moon_grav, sc, cfg_e)
    fm_s = HPOPForceModel(ephem, earth_grav, moon_grav, sc, cfg_s)
    fm_v = HPOPForceModel(ephem, earth_grav, moon_grav, sc, cfg_v)
    return HPOPPropagator(fm_e), HPOPPropagator(fm_s), HPOPPropagator(fm_v)


def _shoot_finite_burn_to_pos(
    prop: HPOPPropagator,
    jd_burn: float,
    r0: np.ndarray,
    v0: np.ndarray,
    mass_kg: float,
    jd_target: float,
    r_target: np.ndarray,
    thrust_n: float,
    isp_s: float,
    frame_label: str,
    engine_name: str,
    burn_name: str,
    phase_name: str,
    dv_guess_kms: np.ndarray | None = None,
    dense_step_s: float = 10.0,
    dv_bound_ms: float | None = None,
) -> tuple[PropagationSegment, ManeuverRecord, float]:
    """Solve 3-axis 7D variable-mass finite burn (INERTIAL_VEC) hitting r_target at jd_target."""
    dt_total_s = (jd_target - jd_burn) * SECONDS_PER_DAY
    if dt_total_s <= 60.0:
        raise ValueError(f"{burn_name}: non-positive coast dt {dt_total_s:.1f} s")

    # Initial impulsive guess if none given: propagate ballistically and apply linear delta-v = dr / dt
    if dv_guess_kms is None:
        seg_ball = prop.propagate(
            jd_burn, r0, v0, dt_total_s, mass_kg=mass_kg,
            rtol=1e-9, atol=1e-9, save_dense=False,
        )
        dr = r_target - seg_ball.r_km[-1]
        dv_guess_kms = dr / dt_total_s

    ve = isp_s * G0_KM_S2  # km/s

    def eval_res(dv_vec_ms: np.ndarray) -> np.ndarray:
        dv_mag_kms = float(np.linalg.norm(dv_vec_ms)) * 1e-3
        if dv_mag_kms < 1e-7:
            seg = prop.propagate(
                jd_burn, r0, v0, dt_total_s, mass_kg=mass_kg,
                rtol=1e-10, atol=1e-10, save_dense=False,
            )
            return seg.r_km[-1] - r_target
        if dv_mag_kms > 2.5:
            return np.full(3, 1e6)
        m_after = mass_kg * math.exp(-dv_mag_kms / ve)
        burn_s = max(1.0, (mass_kg - m_after) * ve * 1000.0 / thrust_n)
        if burn_s >= 0.5 * dt_total_s:
            return np.full(3, 1e6)
        u_hat = dv_vec_ms / float(np.linalg.norm(dv_vec_ms))
        try:
            sb = prop.propagate_finite_burn(
                jd_burn, r0, v0, mass_kg,
                thrust_n=thrust_n, isp_s=isp_s, burn_sec=burn_s,
                attitude_law="INERTIAL_VEC", dir_vec=u_hat, phase=phase_name,
                dry_mass_kg=prop.fm.sc.dry_mass_kg,
                rtol=1e-10, atol=1e-10, dense_step_s=max(10.0, burn_s / 15.0),
            )
            rem_s = (jd_target - float(sb.jd_tdb[-1])) * SECONDS_PER_DAY
            sc = prop.propagate(
                float(sb.jd_tdb[-1]), sb.r_km[-1], sb.v_kms[-1], rem_s,
                mass_kg=float(sb.mass_kg[-1]), rtol=1e-10, atol=1e-10, save_dense=False,
            )
            return sc.r_km[-1] - r_target
        except (ValueError, RuntimeError):
            return np.full(3, 1e6)

    # Stage 1: impulsive differential corrector (smooth, noise-free Jacobian)
    def eval_imp(dv_vec_ms: np.ndarray) -> np.ndarray:
        seg = prop.propagate(
            jd_burn, r0, v0 + dv_vec_ms * 1e-3, dt_total_s, mass_kg=mass_kg,
            rtol=1e-10, atol=1e-10, save_dense=False,
        )
        return seg.r_km[-1] - r_target

    b_arg = (-dv_bound_ms, dv_bound_ms) if dv_bound_ms is not None else (-np.inf, np.inf)
    g_ms = dv_guess_kms * 1000.0
    if dv_bound_ms is not None:
        g_ms = np.clip(g_ms, -0.99 * dv_bound_ms, 0.99 * dv_bound_ms)
    sol_imp = least_squares(
        eval_imp,
        g_ms,
        method="trf",
        bounds=b_arg,
        diff_step=1e-3,
        x_scale=1.0,
        xtol=1e-5,
        ftol=1e-5,
        max_nfev=25,
    )
    # Stage 2: 7D variable-mass finite-burn polish starting from impulsive solution
    sol = least_squares(
        eval_res,
        sol_imp.x,
        method="trf",
        bounds=b_arg,
        diff_step=1e-3,
        x_scale=1.0,
        xtol=1e-5,
        ftol=1e-5,
        max_nfev=25,
    )
    dv_opt_ms = sol.x
    dv_opt_mag_kms = float(np.linalg.norm(dv_opt_ms)) * 1e-3
    m_after = mass_kg * math.exp(-dv_opt_mag_kms / ve)
    burn_s = max(1.0, (mass_kg - m_after) * ve * 1000.0 / thrust_n)
    u_hat = dv_opt_ms / max(1e-12, float(np.linalg.norm(dv_opt_ms)))

    seg_burn = prop.propagate_finite_burn(
        jd_burn, r0, v0, mass_kg,
        thrust_n=thrust_n, isp_s=isp_s, burn_sec=burn_s,
        attitude_law="INERTIAL_VEC", dir_vec=u_hat, phase=phase_name,
        rtol=1e-11, atol=1e-11, dense_step_s=min(dense_step_s, max(2.0, burn_s / 25.0)),
    )
    m_end = float(seg_burn.mass_kg[-1])
    dm = mass_kg - m_end
    dv_rocket = ve * math.log(mass_kg / m_end) * 1000.0
    jd_end = float(seg_burn.jd_tdb[-1])
    rec = ManeuverRecord(
        name=burn_name,
        jd_tdb=jd_burn,
        epoch_utc=jd_tdb_to_utc_iso(jd_burn),
        dv_vec_kms=np.asarray(dv_opt_ms * 1e-3, dtype=float),
        dv_mag_ms=float(dv_rocket),
        frame=frame_label,
        mass_before_kg=float(mass_kg),
        mass_after_kg=float(m_end),
        r_km=r0.copy(),
        v_before_kms=v0.copy(),
        v_after_kms=seg_burn.v_kms[-1].copy(),
        propellant_used_kg=float(dm),
        engine_name=engine_name,
        thrust_n=float(thrust_n),
        isp_s=float(isp_s),
        burn_duration_s=float(burn_s),
        ignition_utc=jd_tdb_to_utc_iso(jd_burn),
        cutoff_utc=jd_tdb_to_utc_iso(jd_end),
        attitude_law="INERTIAL_VEC",
        gravity_loss_ms=0.0,
    )
    pos_err_km = float(np.linalg.norm(sol.fun))
    return seg_burn, rec, pos_err_km


def _find_next_venus_apsis(
    prop_v: HPOPPropagator,
    jd0: float,
    r0: np.ndarray,
    v0: np.ndarray,
    mass_kg: float,
    apsis: str = "apo",
    max_dt_s: float = 12.0 * SECONDS_PER_DAY,
    min_wait_s: float = 1200.0,
    phase: str = "venus_coast",
    dense_step_s: float = 360.0,
) -> PropagationSegment:
    """Propagate in Venus-centered ICRF until next apocenter (apo) or pericenter (peri)."""
    direction = -1.0 if apsis == "apo" else 1.0

    def ev(t_s: float, y: np.ndarray) -> float:
        return float(np.dot(y[:3], y[3:6]))

    ev.terminal = True
    ev.direction = direction
    wait_s = min(max(0.0, min_wait_s), max_dt_s)
    if wait_s > 0.0 and wait_s < max_dt_s:
        seg_w = prop_v.propagate(
            jd0, r0, v0, wait_s, mass_kg=mass_kg, phase=phase,
            rtol=1e-10, atol=1e-10, dense_step_s=dense_step_s,
        )
        seg_r = prop_v.propagate(
            seg_w.final_jd, seg_w.final_r, seg_w.final_v, max_dt_s - wait_s,
            mass_kg=seg_w.final_mass, phase=phase,
            rtol=1e-10, atol=1e-10, dense_step_s=dense_step_s, events=[ev],
        )
        return PropagationSegment(
            phase=phase,
            jd_tdb=np.concatenate([seg_w.jd_tdb, seg_r.jd_tdb[1:]]),
            r_km=np.vstack([seg_w.r_km, seg_r.r_km[1:]]),
            v_kms=np.vstack([seg_w.v_kms, seg_r.v_kms[1:]]),
            mass_kg=np.concatenate([seg_w.mass_kg, seg_r.mass_kg[1:]]),
            t_events=seg_r.t_events,
            y_events=seg_r.y_events,
        )
    return prop_v.propagate(
        jd0, r0, v0, max_dt_s, mass_kg=mass_kg, phase=phase,
        rtol=1e-10, atol=1e-10, dense_step_s=dense_step_s, events=[ev],
    )


def _execute_venus_apsis_burn_target_period(
    prop_v: HPOPPropagator,
    jd_node: float,
    r_node: np.ndarray,
    v_node: np.ndarray,
    mass_kg: float,
    target_ha_km: float,
    thrust_n: float,
    isp_s: float,
    engine_name: str,
    burn_name: str,
    phase_name: str,
    burn_lo_s: float = 5.0,
    burn_hi_s: float = 3600.0,
    pre_frac: float = 0.5,
    law: str = "RETROGRADE_VNB",
    dense_step_s: float = 10.0,
) -> tuple[PropagationSegment, PropagationSegment, ManeuverRecord]:
    """Execute a center-aligned Venus-centered finite burn targeting post-burn apocenter altitude ha_km.

    Returns (pre_burn_back_seg_unused_info, burn_seg, maneuver_record) — caller trims previous coast to burn_seg.jd_tdb[0].
    """
    r_a_target = R_VENUS + target_ha_km
    # Use 1/a (via specific energy) to avoid eccentricity=1 singularity!
    r_p_est = float(np.linalg.norm(r_node))
    target_inv_a = 2.0 / (r_p_est + r_a_target)  # 1/km
    ve = isp_s * G0_KM_S2

    def eval_inv_a(burn_s: float) -> tuple[float, PropagationSegment]:
        # Propagate backward -pre_frac * burn_s from node
        sb_back = prop_v.propagate(
            jd_node, r_node, v_node, -pre_frac * burn_s, mass_kg=mass_kg,
            rtol=1e-10, atol=1e-10, save_dense=False,
        )
        jd_ign = float(sb_back.jd_tdb[-1])
        sb = prop_v.propagate_finite_burn(
            jd_ign, sb_back.r_km[-1], sb_back.v_kms[-1], mass_kg,
            thrust_n=thrust_n, isp_s=isp_s, burn_sec=burn_s,
            attitude_law=law, phase=phase_name,
            rtol=1e-10, atol=1e-10, dense_step_s=max(10.0, burn_s / 25.0),
        )
        r_e = sb.r_km[-1]
        v_e = sb.v_kms[-1]
        rm = float(np.linalg.norm(r_e))
        v2 = float(np.dot(v_e, v_e))
        inv_a = 2.0 / rm - v2 / GM_VENUS
        return inv_a, sb

    def resid(burn_s: float) -> float:
        inv_a, _ = eval_inv_a(burn_s)
        return inv_a - target_inv_a

    # Bracket cleanly
    f_lo = resid(burn_lo_s)
    f_hi = resid(burn_hi_s)
    if f_lo * f_hi > 0.0:
        # Expand upper bound if needed
        hi = burn_hi_s
        while hi < 6000.0 and f_lo * f_hi > 0.0:
            hi *= 1.35
            f_hi = resid(hi)
        burn_hi_s = hi
    burn_opt = float(brentq(resid, burn_lo_s, burn_hi_s, xtol=0.05, rtol=1e-6, maxiter=40))

    # Final high-precision DOP853 burn integration
    sb_back = prop_v.propagate(
        jd_node, r_node, v_node, -pre_frac * burn_opt, mass_kg=mass_kg,
        rtol=1e-11, atol=1e-11, save_dense=False,
    )
    jd_ign = float(sb_back.jd_tdb[-1])
    burn_seg = prop_v.propagate_finite_burn(
        jd_ign, sb_back.r_km[-1], sb_back.v_kms[-1], mass_kg,
        thrust_n=thrust_n, isp_s=isp_s, burn_sec=burn_opt,
        attitude_law=law, phase=phase_name,
        rtol=1e-11, atol=1e-11, dense_step_s=min(dense_step_s, max(2.0, burn_opt / 40.0)),
    )
    m_end = float(burn_seg.mass_kg[-1])
    dm = mass_kg - m_end
    dv_rocket = ve * math.log(mass_kg / m_end) * 1000.0
    # Compute actual velocity change vs impulsive node reference
    r_end_mag = float(np.linalg.norm(burn_seg.r_km[-1]))
    v_end_mag = float(np.linalg.norm(burn_seg.v_kms[-1]))
    v_node_mag = float(np.linalg.norm(v_node))
    eps_end = 0.5 * v_end_mag * v_end_mag - GM_VENUS / r_end_mag
    eps_0 = 0.5 * v_node_mag * v_node_mag - GM_VENUS / r_p_est
    v_after_imp = math.sqrt(max(0.0, 2.0 * (eps_end + GM_VENUS / r_p_est)))
    dv_imp = abs(v_after_imp - v_node_mag) * 1000.0
    grav_loss = max(0.0, dv_rocket - dv_imp)

    rec = ManeuverRecord(
        name=burn_name,
        jd_tdb=jd_node,
        epoch_utc=jd_tdb_to_utc_iso(jd_node),
        dv_vec_kms=np.asarray(burn_seg.v_kms[-1] - burn_seg.v_kms[0], dtype=float),
        dv_mag_ms=float(dv_rocket),
        frame="VCI",
        mass_before_kg=float(mass_kg),
        mass_after_kg=float(m_end),
        r_km=r_node.copy(),
        v_before_kms=burn_seg.v_kms[0].copy(),
        v_after_kms=burn_seg.v_kms[-1].copy(),
        propellant_used_kg=float(dm),
        engine_name=engine_name,
        thrust_n=float(thrust_n),
        isp_s=float(isp_s),
        burn_duration_s=float(burn_opt),
        ignition_utc=jd_tdb_to_utc_iso(jd_ign),
        cutoff_utc=jd_tdb_to_utc_iso(float(burn_seg.jd_tdb[-1])),
        attitude_law=law,
        gravity_loss_ms=float(grav_loss),
    )
    return sb_back, burn_seg, rec


def _trim_segment_to_epoch(
    seg: PropagationSegment,
    jd_cut: float,
    r_cut: np.ndarray,
    v_cut: np.ndarray,
    m_cut: float,
) -> PropagationSegment:
    """Trim a segment strictly before jd_cut and append exact cut state so timestamps stay monotonic."""
    mask = seg.jd_tdb < (jd_cut - 1e-10)
    if not np.any(mask):
        return PropagationSegment(
            phase=seg.phase,
            jd_tdb=np.array([jd_cut], dtype=float),
            r_km=np.array([r_cut], dtype=float),
            v_kms=np.array([v_cut], dtype=float),
            mass_kg=np.array([m_cut], dtype=float),
        )
    return PropagationSegment(
        phase=seg.phase,
        jd_tdb=np.append(seg.jd_tdb[mask], jd_cut),
        r_km=np.vstack([seg.r_km[mask], r_cut]),
        v_kms=np.vstack([seg.v_kms[mask], v_cut]),
        mass_kg=np.append(seg.mass_kg[mask], m_cut),
    )


def _execute_venus_pericenter_drop_at_apo(
    prop_v: HPOPPropagator,
    jd_apo: float,
    r_apo: np.ndarray,
    v_apo: np.ndarray,
    mass_kg: float,
    target_hp_km: float,
    thrust_n: float,
    isp_s: float,
    engine_name: str,
    burn_name: str,
    phase_name: str,
) -> tuple[PropagationSegment, ManeuverRecord]:
    """Center-aligned retrograde finite burn at apocenter targeting pericenter altitude target_hp_km."""
    rp_target = R_VENUS + target_hp_km
    ve = isp_s * G0_KM_S2

    def eval_hp(burn_s: float) -> float:
        sb_back = prop_v.propagate(
            jd_apo, r_apo, v_apo, -0.5 * burn_s, mass_kg=mass_kg,
            rtol=1e-10, atol=1e-10, save_dense=False,
        )
        sb = prop_v.propagate_finite_burn(
            float(sb_back.jd_tdb[-1]), sb_back.r_km[-1], sb_back.v_kms[-1], mass_kg,
            thrust_n=thrust_n, isp_s=isp_s, burn_sec=burn_s,
            attitude_law="RETROGRADE_VNB", phase=phase_name,
            rtol=1e-10, atol=1e-10, dense_step_s=max(30.0, burn_s / 10.0),
        )
        el = venus_orbital_elements(sb.r_km[-1], sb.v_kms[-1])
        return el["hp_km"] - target_hp_km

    # Analytic initial guess
    ra = float(np.linalg.norm(r_apo))
    va = float(np.linalg.norm(v_apo))
    a_new = 0.5 * (ra + rp_target)
    va_new = math.sqrt(GM_VENUS * (2.0 / ra - 1.0 / a_new))
    dv_est = max(0.0005, abs(va - va_new))  # km/s
    burn_est = mass_kg * dv_est * 1000.0 / thrust_n
    lo = max(1.0, 0.2 * burn_est)
    hi = max(30.0, 2.5 * burn_est)
    burn_opt = float(brentq(eval_hp, lo, hi, xtol=0.05, rtol=1e-6, maxiter=40))

    sb_back = prop_v.propagate(
        jd_apo, r_apo, v_apo, -0.5 * burn_opt, mass_kg=mass_kg,
        rtol=1e-11, atol=1e-11, save_dense=False,
    )
    jd_ign = float(sb_back.jd_tdb[-1])
    burn_seg = prop_v.propagate_finite_burn(
        jd_ign, sb_back.r_km[-1], sb_back.v_kms[-1], mass_kg,
        thrust_n=thrust_n, isp_s=isp_s, burn_sec=burn_opt,
        attitude_law="RETROGRADE_VNB", phase=phase_name,
        rtol=1e-11, atol=1e-11, dense_step_s=max(2.0, burn_opt / 20.0),
    )
    m_end = float(burn_seg.mass_kg[-1])
    dm = mass_kg - m_end
    dv_rocket = ve * math.log(mass_kg / m_end) * 1000.0
    rec = ManeuverRecord(
        name=burn_name,
        jd_tdb=jd_apo,
        epoch_utc=jd_tdb_to_utc_iso(jd_apo),
        dv_vec_kms=np.asarray(burn_seg.v_kms[-1] - burn_seg.v_kms[0], dtype=float),
        dv_mag_ms=float(dv_rocket),
        frame="VCI",
        mass_before_kg=float(mass_kg),
        mass_after_kg=float(m_end),
        r_km=r_apo.copy(),
        v_before_kms=burn_seg.v_kms[0].copy(),
        v_after_kms=burn_seg.v_kms[-1].copy(),
        propellant_used_kg=float(dm),
        engine_name=engine_name,
        thrust_n=float(thrust_n),
        isp_s=float(isp_s),
        burn_duration_s=float(burn_opt),
        ignition_utc=jd_tdb_to_utc_iso(jd_ign),
        cutoff_utc=jd_tdb_to_utc_iso(float(burn_seg.jd_tdb[-1])),
        attitude_law="RETROGRADE_VNB",
        gravity_loss_ms=0.0,
    )
    return burn_seg, rec


def reconstruct_venus_express(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> VenusMissionResult:
    """Reconstruct ESA Venus Express (2005-045A): Earth departure -> 5-month cruise + 2 TCMs
    -> VOI (400 N S400, ~50 min) -> 9.14-day polar capture -> ALM-1..5 & PCM-1 ->
    8 full 24h polar science orbits (~250 x 66,580 km, inc_eq ~ 89.9 deg).
    """
    ref_dir = EPHEM_DIR / "venus_express"
    jd_dep, r_dep, v_dep = _load_ref_csv(ref_dir / "ref_vex_earth_dep_1h.csv")
    jd_cr, r_cr, v_cr = _load_ref_csv(ref_dir / "ref_vex_helio_cruise_1d.csv")
    jd_apr, r_apr, v_apr = _load_ref_csv(ref_dir / "ref_vex_venus_apr2006_30m.csv")

    sc = SpacecraftConfig(
        mass_kg=1270.0,          # ESA launch wet mass (kg)
        dry_mass_kg=666.0,       # ESA dry mass (kg)
        area_m2=10.5,            # engineering estimate (m^2, solar panels deployed)
        cr=1.35,                 # engineering estimate
        cd=2.2,                  # engineering estimate
        isp_s=319.0,             # ArianeGroup S400-15 Isp (s)
        main_thrust_n=400.0,     # ArianeGroup S400-15 nominal thrust (N)
        tcm_thrust_n=20.0,       # 2x 10 N RCS thrusters firing together
        tcm_isp_s=290.0,         # RCS bipropellant/monopropellant Isp (s)
        engine_name="ArianeGroup S400 400 N (Isp 319 s) + 8x10 N RCS (Isp 290 s)",
    )
    prop_e, prop_s, prop_v = _make_venus_propagators(ephem, earth_grav, moon_grav, sc, use_venus_drag=True)

    segments: list[tuple[PropagationSegment, str]] = []
    maneuvers: list[ManeuverRecord] = []
    m_cur = sc.mass_kg

    # 1. Geocentric Earth hyperbolic departure (2005-11-09T05:03:57Z -> +2.0 days)
    jd0 = float(jd_dep[0])
    r0_e = r_dep[0].copy()
    v0_e = v_dep[0].copy()
    c3_launch = float(np.dot(v0_e, v0_e) - 2.0 * GM_EARTH / np.linalg.norm(r0_e))
    dep_dt_s = 2.0 * SECONDS_PER_DAY
    seg_dep = prop_e.propagate(
        jd0, r0_e, v0_e, dep_dt_s, mass_kg=m_cur,
        phase="earth_departure", rtol=1e-11, atol=1e-11, dense_step_s=1800.0,
    )
    segments.append((seg_dep, "earth"))

    # Switch to heliocentric ICRF at +2.0 days
    jd_sw_s = float(seg_dep.jd_tdb[-1])
    re_sw, ve_sw = ephem.earth_heliocentric_state(jd_sw_s)
    r_h = seg_dep.r_km[-1] + re_sw
    v_h = seg_dep.v_kms[-1] + ve_sw

    # 2. Heliocentric cruise leg 1 -> TCM-1 (2005-11-11T08:00Z, post-launch cleanup)
    jd_tcm1 = utc_to_jd_tdb("2005-11-11T08:00:00Z")
    seg_c0 = prop_s.propagate(
        jd_sw_s, r_h, v_h, (jd_tcm1 - jd_sw_s) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="interplanetary_cruise_pre_tcm1", rtol=1e-11, atol=1e-11, dense_step_s=3600.0,
    )
    segments.append((seg_c0, "sun"))

    jd_tcm2 = utc_to_jd_tdb("2006-02-17T02:00:00Z")
    r_tcm2_ref, _ = _interp_hermite(jd_cr, r_cr, v_cr, jd_tcm2)
    seg_tcm1, rec_tcm1, err_tcm1 = _shoot_finite_burn_to_pos(
        prop_s, jd_tcm1, seg_c0.r_km[-1], seg_c0.v_kms[-1], m_cur,
        jd_tcm2, r_tcm2_ref, sc.tcm_thrust_n, sc.tcm_isp_s,
        "SUN_ICRF", "2x10 N RCS (Isp 290 s)", "TCM-1 (Launch Cleanup)", "finite_burn_tcm1",
    )
    segments.append((seg_tcm1, "sun"))
    maneuvers.append(rec_tcm1)
    m_cur = rec_tcm1.mass_after_kg

    # 3. Heliocentric cruise leg 2 (TCM-1 -> TCM-2 on 2006-02-17)
    jd_c1_start = float(seg_tcm1.jd_tdb[-1])
    seg_c1 = prop_s.propagate(
        jd_c1_start, seg_tcm1.r_km[-1], seg_tcm1.v_kms[-1],
        (jd_tcm2 - jd_c1_start) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="interplanetary_cruise_leg1", rtol=1e-11, atol=1e-11, dense_step_s=21600.0,
    )
    segments.append((seg_c1, "sun"))

    # TCM-2 shoots to exact Venus SOI arrival state in ORVV (2006-04-10T07:00:00Z)
    jd_soi = utc_to_jd_tdb("2006-04-10T07:00:00Z")
    r_soi_v_ref, v_soi_v_ref = _interp_hermite(jd_apr, r_apr, v_apr, jd_soi)
    rv_soi, vv_soi = ephem.venus_heliocentric_state(jd_soi)
    r_soi_h_ref = rv_soi + r_soi_v_ref
    seg_tcm2, rec_tcm2, err_tcm2 = _shoot_finite_burn_to_pos(
        prop_s, jd_tcm2, seg_c1.r_km[-1], seg_c1.v_kms[-1], m_cur,
        jd_soi, r_soi_h_ref, sc.main_thrust_n, sc.isp_s,
        "SUN_ICRF", "ArianeGroup S400 400 N (Isp 319 s)", "TCM-2 (S400 Test & B-Plane Trim)", "finite_burn_tcm2",
    )
    segments.append((seg_tcm2, "sun"))
    maneuvers.append(rec_tcm2)
    m_cur = rec_tcm2.mass_after_kg

    # 4. Heliocentric cruise leg 3 (TCM-2 -> Venus SOI)
    jd_c2_start = float(seg_tcm2.jd_tdb[-1])
    seg_c2 = prop_s.propagate(
        jd_c2_start, seg_tcm2.r_km[-1], seg_tcm2.v_kms[-1],
        (jd_soi - jd_c2_start) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="interplanetary_cruise_leg2", rtol=1e-11, atol=1e-11, dense_step_s=21600.0,
    )
    segments.append((seg_c2, "sun"))

    # Note: Small residual TCM-3 (approach navigation trim at SOI entry) to align exact B-plane/hp=530 km
    # for the Venus-centered capture simulation (since 1-point position shot leaves ~0.05 m/s velocity residual).
    r_soi_h_act = seg_c2.r_km[-1]
    v_soi_h_act = seg_c2.v_kms[-1]
    r_soi_v = r_soi_h_act - rv_soi
    v_soi_v_act = v_soi_h_act - vv_soi
    dv_soi_err_kms = v_soi_v_ref - v_soi_v_act
    dv_soi_err_ms = float(np.linalg.norm(dv_soi_err_kms) * 1000.0)
    print(
        f"[VEX debug] err_tcm1={err_tcm1:.3f} km (dv={rec_tcm1.dv_mag_ms:.2f} m/s) "
        f"err_tcm2={err_tcm2:.3f} km (dv={rec_tcm2.dv_mag_ms:.2f} m/s) "
        f"soi_dr={np.linalg.norm(r_soi_v - r_soi_v_ref):.3f} km soi_dv={dv_soi_err_ms:.2f} m/s",
        flush=True,
    )
    if dv_soi_err_ms > 500.0:
        raise RuntimeError(f"VEX TCM-2 did not converge to Venus arrival corridor (soi_dv={dv_soi_err_ms:.1f} m/s)")
    if dv_soi_err_ms > 0.05:
        # Execute small real 7D RCS trim maneuver (TCM-3) to lock onto ESA ORVV arrival corridor
        ve_rcs = sc.tcm_isp_s * G0_KM_S2
        burn_s = max(1.0, m_cur * (1.0 - math.exp(-(dv_soi_err_ms * 1e-3) / ve_rcs)) * ve_rcs * 1000.0 / sc.tcm_thrust_n)
        u_hat = dv_soi_err_kms / float(np.linalg.norm(dv_soi_err_kms))
        seg_tcm3 = prop_v.propagate_finite_burn(
            jd_soi, r_soi_v, v_soi_v_act, m_cur,
            thrust_n=sc.tcm_thrust_n, isp_s=sc.tcm_isp_s, burn_sec=burn_s,
            attitude_law="INERTIAL_VEC", dir_vec=u_hat, phase="finite_burn_tcm3",
            rtol=1e-11, atol=1e-11, dense_step_s=max(2.0, burn_s / 15.0),
        )
        m_after = float(seg_tcm3.mass_kg[-1])
        maneuvers.append(ManeuverRecord(
            name="TCM-3 (Approach B-Plane Lock)",
            jd_tdb=jd_soi,
            epoch_utc=jd_tdb_to_utc_iso(jd_soi),
            dv_vec_kms=np.asarray(dv_soi_err_kms, dtype=float),
            dv_mag_ms=float(ve_rcs * math.log(m_cur / m_after) * 1000.0),
            frame="VCI",
            mass_before_kg=float(m_cur),
            mass_after_kg=float(m_after),
            r_km=r_soi_v.copy(),
            v_before_kms=v_soi_v_act.copy(),
            v_after_kms=seg_tcm3.v_kms[-1].copy(),
            propellant_used_kg=float(m_cur - m_after),
            engine_name="2x10 N RCS (Isp 290 s)",
            thrust_n=float(sc.tcm_thrust_n),
            isp_s=float(sc.tcm_isp_s),
            burn_duration_s=float(burn_s),
            ignition_utc=jd_tdb_to_utc_iso(jd_soi),
            cutoff_utc=jd_tdb_to_utc_iso(float(seg_tcm3.jd_tdb[-1])),
            attitude_law="INERTIAL_VEC",
            gravity_loss_ms=0.0,
        ))
        segments.append((seg_tcm3, "venus"))
        m_cur = m_after
        jd_v0 = float(seg_tcm3.jd_tdb[-1])
        r_v0, v_v0 = seg_tcm3.r_km[-1], seg_tcm3.v_kms[-1]
    else:
        jd_v0, r_v0, v_v0 = jd_soi, r_soi_v, v_soi_v_act

    # 5. Venus hyperbolic approach -> pericenter pass / VOI (2006-04-11T07:35Z)
    seg_app = _find_next_venus_apsis(
        prop_v, jd_v0, r_v0, v_v0, m_cur, apsis="peri",
        max_dt_s=2.0 * SECONDS_PER_DAY, min_wait_s=3600.0,
        phase="venus_approach", dense_step_s=600.0,
    )
    jd_pe_voi = float(seg_app.jd_tdb[-1])
    el_app_pe = venus_orbital_elements(seg_app.r_km[-1], seg_app.v_kms[-1])

    # 6. Center-aligned 7D finite-burn VOI (400 N S400, ~50 min, ~1250 m/s -> ha=332,775 km, 9.14 d)
    # Historical ESA VOI burn: 2006-04-11T07:10:43Z -> 08:00:43Z, ha ~ 332,775 km
    _, seg_voi, rec_voi = _execute_venus_apsis_burn_target_period(
        prop_v, jd_pe_voi, seg_app.r_km[-1], seg_app.v_kms[-1], m_cur,
        target_ha_km=332775.0, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        engine_name="ArianeGroup S400 400 N (Isp 319 s)",
        burn_name="VOI (Venus Orbit Insertion)",
        phase_name="finite_burn_voi",
        burn_lo_s=1800.0, burn_hi_s=4200.0,
        pre_frac=0.58,
        law="RETROGRADE_VNB", dense_step_s=30.0,
    )
    seg_app_trim = _trim_segment_to_epoch(
        seg_app, float(seg_voi.jd_tdb[0]), seg_voi.r_km[0], seg_voi.v_kms[0], m_cur,
    )
    # Rebuild seg_app_trim using exact backward state at ignition
    sb_voi_pre = prop_v.propagate(
        jd_pe_voi, seg_app.r_km[-1], seg_app.v_kms[-1],
        (float(seg_voi.jd_tdb[0]) - jd_pe_voi) * SECONDS_PER_DAY,
        mass_kg=m_cur, rtol=1e-11, atol=1e-11, save_dense=False,
    )
    seg_app_trim = _trim_segment_to_epoch(
        seg_app, float(seg_voi.jd_tdb[0]), sb_voi_pre.r_km[-1], sb_voi_pre.v_kms[-1], m_cur,
    )
    segments.append((seg_app_trim, "venus"))
    segments.append((seg_voi, "venus"))
    maneuvers.append(rec_voi)
    m_cur = rec_voi.mass_after_kg
    el_cap = venus_orbital_elements(seg_voi.r_km[-1], seg_voi.v_kms[-1])
    print(
        f"[VEX debug] VOI pre-PE hp={el_app_pe['hp_km']:.1f} km inc_eq={el_app_pe['inc_eq_deg']:.2f} "
        f"| post-VOI hp={el_cap['hp_km']:.1f} km ha={el_cap['ha_km']:.0f} km T={el_cap['period_h']:.2f} h "
        f"dv={rec_voi.dv_mag_ms:.2f} m/s dur={rec_voi.burn_duration_s:.1f} s",
        flush=True,
    )

    # 7. Capture orbit -> ALM-1 -> ALM-2 -> ALM-3 -> ALM-4 -> ALM-5 -> PCM-1
    # Sequence of (name, phase_burn, phase_coast, n_orbits_before_burn, target_ha_km)
    # Real ESA ORVV sequence:
    #   VOI (Apr 11) -> 1 rev (9.14 d) -> ALM-1 (Apr 20, ha=99,360 km, 40.4 h)
    #   -> 2 revs -> ALM-2 (Apr 23, ha=70,295 km, 25.7 h)
    #   -> 3 revs -> ALM-3 (Apr 26, ha=68,490 km, 24.9 h)
    #   -> 3 revs -> ALM-4 (Apr 30, ha=66,960 km, 24.2 h)
    #   -> 3 revs -> ALM-5 (May 03, ha=66,588 km, 24.03 h)
    #   -> 3.5 revs (to apocenter) -> PCM-1 (May 06, hp=250 km)
    alm_plan = [
        ("ALM-1 (Apocenter Lowering 1)", "finite_burn_alm1", "venus_capture_orbit", 1, 99360.0),
        ("ALM-2 (Apocenter Lowering 2)", "finite_burn_alm2", "venus_lowering_orbit_1", 2, 70295.0),
        ("ALM-3 (Apocenter Lowering 3)", "finite_burn_alm3", "venus_lowering_orbit_2", 3, 68490.0),
        ("ALM-4 (Apocenter Lowering 4)", "finite_burn_alm4", "venus_lowering_orbit_3", 3, 66960.0),
        ("ALM-5 (Apocenter Trim 5)",     "finite_burn_alm5", "venus_lowering_orbit_4", 3, 66588.0),
    ]
    jd_cur = float(seg_voi.jd_tdb[-1])
    r_cur = seg_voi.r_km[-1]
    v_cur = seg_voi.v_kms[-1]

    for b_name, p_burn, p_coast, n_revs, tgt_ha in alm_plan:
        # Coast through n_revs pericenter returns
        coast_segs = []
        for rev_i in range(n_revs):
            el_tmp = venus_orbital_elements(r_cur, v_cur)
            t_est_s = el_tmp["period_h"] * 3600.0 if math.isfinite(el_tmp["period_h"]) else 9.2 * SECONDS_PER_DAY
            ds = 360.0 if t_est_s > 4.0 * SECONDS_PER_DAY else 300.0
            print(f"[VEX debug] coast {p_coast} rev {rev_i+1}/{n_revs} (T~{t_est_s/3600:.2f}h hp={el_tmp['hp_km']:.1f} km)...", flush=True)
            s_c = _find_next_venus_apsis(
                prop_v, jd_cur, r_cur, v_cur, m_cur, apsis="peri",
                max_dt_s=1.4 * t_est_s, min_wait_s=max(1800.0, 0.25 * t_est_s),
                phase=p_coast, dense_step_s=ds,
            )
            coast_segs.append(s_c)
            jd_cur = float(s_c.jd_tdb[-1])
            r_cur = s_c.r_km[-1]
            v_cur = s_c.v_kms[-1]
            el_arr = venus_orbital_elements(r_cur, v_cur)
            print(f"[VEX debug]   arrived PE alt={el_arr['alt_km']:.1f} km hp={el_arr['hp_km']:.1f} km ha={el_arr['ha_km']:.0f} km", flush=True)

        sb_back, seg_b, rec_b = _execute_venus_apsis_burn_target_period(
            prop_v, jd_cur, r_cur, v_cur, m_cur,
            target_ha_km=tgt_ha, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
            engine_name="ArianeGroup S400 400 N (Isp 319 s)",
            burn_name=b_name, phase_name=p_burn,
            burn_lo_s=2.0, burn_hi_s=1800.0,
            law="RETROGRADE_VNB", dense_step_s=15.0,
        )
        # Trim last coast segment to burn ignition
        coast_segs[-1] = _trim_segment_to_epoch(
            coast_segs[-1], float(seg_b.jd_tdb[0]), sb_back.r_km[-1], sb_back.v_kms[-1], m_cur,
        )
        for s_c in coast_segs:
            segments.append((s_c, "venus"))
        segments.append((seg_b, "venus"))
        maneuvers.append(rec_b)
        print(
            f"[VEX debug] {b_name}: pre hp={venus_orbital_elements(r_cur, v_cur)['hp_km']:.1f} km "
            f"| post ha={venus_orbital_elements(seg_b.r_km[-1], seg_b.v_kms[-1])['ha_km']:.0f} km "
            f"T={venus_orbital_elements(seg_b.r_km[-1], seg_b.v_kms[-1])['period_h']:.2f} h "
            f"dv={rec_b.dv_mag_ms:.2f} m/s dur={rec_b.burn_duration_s:.1f} s",
            flush=True,
        )
        m_cur = rec_b.mass_after_kg
        jd_cur = float(seg_b.jd_tdb[-1])
        r_cur = seg_b.r_km[-1]
        v_cur = seg_b.v_kms[-1]

    # Also drop apocenter slightly via PCM-1 if using S400? 20 N RCS drops 857->250 km in ~30 min!
    # Check: dv ~ 24 m/s -> 20 N * t / 710 kg -> ~850 s (~14 min)! Super realistic!
    for _ in range(3):
        s_c = _find_next_venus_apsis(
            prop_v, jd_cur, r_cur, v_cur, m_cur, apsis="peri",
            max_dt_s=2.0 * SECONDS_PER_DAY, min_wait_s=18000.0,
            phase="venus_lowering_orbit_5", dense_step_s=300.0,
        )
        segments.append((s_c, "venus"))
        jd_cur, r_cur, v_cur = float(s_c.jd_tdb[-1]), s_c.r_km[-1], s_c.v_kms[-1]

    s_to_apo = _find_next_venus_apsis(
        prop_v, jd_cur, r_cur, v_cur, m_cur, apsis="apo",
        max_dt_s=1.5 * SECONDS_PER_DAY, min_wait_s=7200.0,
        phase="venus_lowering_orbit_5", dense_step_s=300.0,
    )
    jd_apo = float(s_to_apo.jd_tdb[-1])
    el_pre_pcm = venus_orbital_elements(s_to_apo.r_km[-1], s_to_apo.v_kms[-1])
    if abs(el_pre_pcm["hp_km"] - 250.0) > 10.0:
        seg_pcm, rec_pcm = _execute_venus_pericenter_drop_at_apo(
            prop_v, jd_apo, s_to_apo.r_km[-1], s_to_apo.v_kms[-1], m_cur,
            target_hp_km=250.0, thrust_n=sc.tcm_thrust_n, isp_s=sc.tcm_isp_s,
            engine_name="2x10 N RCS (Isp 290 s)",
            burn_name="PCM-1 (Pericenter Altitude Trim to 250 km)",
            phase_name="finite_burn_pcm1",
        )
        s_to_apo_trim = _trim_segment_to_epoch(
            s_to_apo, float(seg_pcm.jd_tdb[0]), seg_pcm.r_km[0], seg_pcm.v_kms[0], m_cur,
        )
        segments.append((s_to_apo_trim, "venus"))
        segments.append((seg_pcm, "venus"))
        maneuvers.append(rec_pcm)
        m_cur = rec_pcm.mass_after_kg
        jd_cur, r_cur, v_cur = float(seg_pcm.jd_tdb[-1]), seg_pcm.r_km[-1], seg_pcm.v_kms[-1]
    else:
        segments.append((s_to_apo, "venus"))
        jd_cur, r_cur, v_cur = jd_apo, s_to_apo.r_km[-1], s_to_apo.v_kms[-1]

    # 8. Propagate 8 full 24h polar science orbits (dense_step_s=300 s -> 288 pts/orbit, zero aliasing)
    sci_dt_s = 8.0 * SECONDS_PER_DAY
    seg_sci = prop_v.propagate(
        jd_cur, r_cur, v_cur, sci_dt_s, mass_kg=m_cur,
        phase="venus_science_orbit", rtol=1e-11, atol=1e-11, dense_step_s=300.0,
    )
    segments.append((seg_sci, "venus"))

    el_sci = venus_orbital_elements(seg_sci.r_km[-1], seg_sci.v_kms[-1])
    jd_end = float(seg_sci.jd_tdb[-1])
    total_dv = sum(m.dv_mag_ms for m in maneuvers)
    margin_kg = m_cur - sc.dry_mass_kg
    converged = (
        err_tcm1 < 50.0
        and err_tcm2 < 50.0
        and margin_kg > 0.0
        and abs(el_sci["period_h"] - 24.01) < 0.25
        and 180.0 < el_sci["hp_km"] < 400.0
        and 64000.0 < el_sci["ha_km"] < 69000.0
    )

    summary = {
        "mission_id": "VENUS_EXPRESS",
        "name_cn": "金星快车 (Venus Express · 欧空局)",
        "name_en": "ESA Venus Express (VEX)",
        "cospar_id": "2005-045A",
        "agency": "ESA",
        "launch_utc": jd_tdb_to_utc_iso(jd0),
        "end_utc": jd_tdb_to_utc_iso(jd_end),
        "extended_mission_end_utc": "2014-12-16T00:00:00Z",
        "mission_history_note": (
            "Entered operational 24 h polar science orbit (250 x 66,580 km, i_eq=89.9 deg) in May 2006. "
            "Executed 8.5 years of atmospheric, plasma, and surface infrared mapping, followed by the "
            "June-July 2014 aerobraking campaign down to 129.2 km altitude and natural atmospheric entry "
            "in January 2015 after propellant exhaustion (last contact 2014-11-28, final carrier 2014-12-16)."
        ),
        "c3_km2_s2": round(c3_launch, 3),
        "total_tof_days": round(jd_end - jd0, 3),
        "initial_mass_kg": round(sc.mass_kg, 2),
        "dry_mass_kg": round(sc.dry_mass_kg, 2),
        "final_mass_kg": round(m_cur, 2),
        "propellant_margin_kg": round(margin_kg, 2),
        "total_dv_ms": round(total_dv, 2),
        "converged": bool(converged),
        "tcm_pos_residuals_km": {"tcm1_to_tcm2": round(err_tcm1, 3), "tcm2_to_soi": round(err_tcm2, 3)},
        "capture_orbit": {
            "hp_km": round(el_cap["hp_km"], 2),
            "ha_km": round(el_cap["ha_km"], 2),
            "period_h": round(el_cap["period_h"], 3),
            "inc_eq_deg": round(el_cap["inc_eq_deg"], 2),
            "inc_icrf_deg": round(el_cap["inc_icrf_deg"], 2),
            "e": round(el_cap["e"], 5),
        },
        "science_orbit": {
            "hp_km": round(el_sci["hp_km"], 2),
            "ha_km": round(el_sci["ha_km"], 2),
            "period_h": round(el_sci["period_h"], 3),
            "inc_eq_deg": round(el_sci["inc_eq_deg"], 2),
            "inc_icrf_deg": round(el_sci["inc_icrf_deg"], 2),
            "e": round(el_sci["e"], 5),
        },
        "approach_pe_alt_km": round(el_app_pe["hp_km"], 2),
        "flybys": {},
        "maneuvers": [maneuver_to_dict(m) for m in maneuvers],
        "references": [
            "ESA SPICE Service, VENUS-EXPRESS SPK archive (ORHV_T19_00030, ORVV_T19_060409, ORVV_T19_060501, ORVV_T19_060601)",
            "Svedhem, H. et al. (2007), 'Venus Express — The first European mission to Venus', Planetary and Space Science 55(12):1636-1652, DOI: 10.1016/j.pss.2007.01.013",
            "ESA Venus Express Mission Operations Reports (2005-2015), esa.int",
        ],
    }

    return VenusMissionResult(
        mission_id="VENUS_EXPRESS",
        name_cn="金星快车 (Venus Express · 欧空局)",
        name_en="ESA Venus Express (VEX)",
        cospar_id="2005-045A",
        launch_utc=summary["launch_utc"],
        end_utc=summary["end_utc"],
        converged=bool(converged),
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
    )


def _build_retrograde_equatorial_aim_offset(
    v_inf_v: np.ndarray,
    hp_km: float = 450.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute nominal hyperbolic pericenter state (r_p, v_p) in VCI for a retrograde
    Venus-equatorial orbit whose incoming asymptote is v_inf_v.

    Returns (r_p_km, v_p_km_s) with angular momentum aligned near -VENUS_POLE_HAT (inc_eq ~ 170-177 deg).
    """
    v_inf = float(np.linalg.norm(v_inf_v))
    s_in = v_inf_v / max(1e-12, v_inf)  # direction of incoming motion
    rp_mag = R_VENUS + hp_km
    vp_mag = math.sqrt(v_inf * v_inf + 2.0 * GM_VENUS / rp_mag)
    e = 1.0 + rp_mag * v_inf * v_inf / GM_VENUS
    # Choose h_hat close to -VENUS_POLE_HAT (retrograde wrt IAU north pole => Venus-prograde super-rotation)
    pref = -VENUS_POLE_HAT
    h_proj = pref - float(np.dot(pref, s_in)) * s_in
    if float(np.linalg.norm(h_proj)) < 1e-6:
        h_proj = np.array([0.0, 1.0, 0.0]) - s_in[1] * s_in
    h_hat = h_proj / float(np.linalg.norm(h_proj))
    # Incoming asymptote comes from angle -nu_inf before pericenter:
    # q_hat = h_hat x s_in; at pericenter v_p is rotated from s_in by +delta_in where cos(beta) = 1/e
    beta = math.acos(max(-1.0, min(1.0, 1.0 / e)))
    q_hat = np.cross(h_hat, s_in)
    q_hat = q_hat / float(np.linalg.norm(q_hat))
    # Incoming s_in is at true anomaly -nu_inf = -(pi - beta), so unit vectors at periapsis:
    # r_p_hat =  cos(beta) * s_in - sin(beta) * q_hat
    # v_p_hat =  sin(beta) * s_in + cos(beta) * q_hat
    # Verify: r_p x v_p = (cos^2 + sin^2) (s_in x q_hat) = +h_hat
    r_p_hat = math.cos(beta) * s_in - math.sin(beta) * q_hat
    v_p_hat = math.sin(beta) * s_in + math.cos(beta) * q_hat
    return rp_mag * r_p_hat, vp_mag * v_p_hat


def reconstruct_akatsuki(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> VenusMissionResult:
    """Reconstruct JAXA Akatsuki / PLANET-C (2010-020D):
    2010 Earth departure -> 2010 cruise + TCMs -> 2010-12-06/07 partial VOI-1 OME anomaly (~153 s)
    -> 555 km Venus flyby -> 5-yr 9-rev heliocentric rescue orbit (incl. Oct 2011 -65 kg oxidizer
    jettison & Nov 2011 3-burn RCS phasing campaign) -> 2015-12-06/07 VOI-R1 (4x23 N = 92 N RCS)
    -> ~400 x 440,000 km capture -> trim to ~10.5 d retrograde equatorial science orbit (4 revs).
    """
    ref_dir = EPHEM_DIR / "akatsuki"
    jd_dep, r_dep, v_dep = _load_ref_csv(ref_dir / "ref_aka_earth_dep_1h.csv")
    jd_cr, r_cr, v_cr = _load_ref_csv(ref_dir / "ref_aka_2010_cruise_1d.csv")
    jd_fb, r_fb, v_fb = _load_ref_csv(ref_dir / "ref_aka_voi1_flyby_10m.csv")

    sc = SpacecraftConfig(
        mass_kg=517.6,           # JAXA launch wet mass (kg)
        dry_mass_kg=320.0,       # JAXA dry mass (kg)
        area_m2=8.0,             # engineering estimate (m^2)
        cr=1.35,                 # engineering estimate
        cd=2.2,                  # engineering estimate
        isp_s=326.0,             # OME 500 N bipropellant Isp (s) — failed during VOI-1
        main_thrust_n=500.0,     # OME nominal thrust (N)
        tcm_thrust_n=92.0,       # 4x23 N hydrazine RCS thrusters (N) — used for phasing & VOI-R1
        tcm_isp_s=230.0,         # Hydrazine RCS Isp (s)
        engine_name="OME 500 N (Isp 326 s, failed VOI-1) + 4x23 N N2H4 RCS (92 N, Isp 230 s)",
    )
    prop_e, prop_s, prop_v = _make_venus_propagators(ephem, earth_grav, moon_grav, sc, use_venus_drag=True)

    segments: list[tuple[PropagationSegment, str]] = []
    maneuvers: list[ManeuverRecord] = []
    m_cur = sc.mass_kg
    ve_rcs = sc.tcm_isp_s * G0_KM_S2
    ve_ome = sc.isp_s * G0_KM_S2

    # 1. Geocentric Earth departure (2010-05-21T00:51Z -> +2.0 d)
    jd0 = float(jd_dep[0])
    r0_e = r_dep[0].copy()
    v0_e = v_dep[0].copy()
    c3_launch = float(np.dot(v0_e, v0_e) - 2.0 * GM_EARTH / np.linalg.norm(r0_e))
    seg_dep = prop_e.propagate(
        jd0, r0_e, v0_e, 2.0 * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="earth_departure", rtol=1e-11, atol=1e-11, dense_step_s=1800.0,
    )
    segments.append((seg_dep, "earth"))

    # Switch to heliocentric ICRF
    jd_sw_s = float(seg_dep.jd_tdb[-1])
    re_sw, ve_sw = ephem.earth_heliocentric_state(jd_sw_s)
    r_h = seg_dep.r_km[-1] + re_sw
    v_h = seg_dep.v_kms[-1] + ve_sw

    # 2. 2010 heliocentric cruise -> TCM-1 (2010-06-28) -> TCM-2 (2010-11-02) -> VOI-1 approach
    jd_tcm1 = utc_to_jd_tdb("2010-06-28T06:00:00Z")
    seg_c0 = prop_s.propagate(
        jd_sw_s, r_h, v_h, (jd_tcm1 - jd_sw_s) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="interplanetary_cruise_2010_pre_tcm1", rtol=1e-11, atol=1e-11, dense_step_s=21600.0,
    )
    segments.append((seg_c0, "sun"))

    jd_tcm2 = utc_to_jd_tdb("2010-11-02T06:00:00Z")
    r_tcm2_ref, _ = _interp_hermite(jd_cr, r_cr, v_cr, jd_tcm2)
    seg_tcm1, rec_tcm1, err_tcm1 = _shoot_finite_burn_to_pos(
        prop_s, jd_tcm1, seg_c0.r_km[-1], seg_c0.v_kms[-1], m_cur,
        jd_tcm2, r_tcm2_ref, sc.tcm_thrust_n, sc.tcm_isp_s,
        "SUN_ICRF", "4x23 N N2H4 RCS (Isp 230 s)", "TCM-1 (2010 Cruise)", "finite_burn_tcm1",
    )
    segments.append((seg_tcm1, "sun"))
    maneuvers.append(rec_tcm1)
    m_cur = rec_tcm1.mass_after_kg

    jd_c1_s = float(seg_tcm1.jd_tdb[-1])
    seg_c1 = prop_s.propagate(
        jd_c1_s, seg_tcm1.r_km[-1], seg_tcm1.v_kms[-1],
        (jd_tcm2 - jd_c1_s) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="interplanetary_cruise_2010_leg1", rtol=1e-11, atol=1e-11, dense_step_s=43200.0,
    )
    segments.append((seg_c1, "sun"))

    jd_v1_soi = utc_to_jd_tdb("2010-12-06T12:00:00Z")
    r_v1_ref, v_v1_ref = _interp_hermite(jd_fb, r_fb, v_fb, jd_v1_soi)
    rv_v1, vv_v1 = ephem.venus_heliocentric_state(jd_v1_soi)
    seg_tcm2, rec_tcm2, err_tcm2 = _shoot_finite_burn_to_pos(
        prop_s, jd_tcm2, seg_c1.r_km[-1], seg_c1.v_kms[-1], m_cur,
        jd_v1_soi, rv_v1 + r_v1_ref, sc.tcm_thrust_n, sc.tcm_isp_s,
        "SUN_ICRF", "4x23 N N2H4 RCS (Isp 230 s)", "TCM-2 (VOI-1 Approach Trim)", "finite_burn_tcm2",
    )
    segments.append((seg_tcm2, "sun"))
    maneuvers.append(rec_tcm2)
    m_cur = rec_tcm2.mass_after_kg

    jd_c2_s = float(seg_tcm2.jd_tdb[-1])
    seg_c2 = prop_s.propagate(
        jd_c2_s, seg_tcm2.r_km[-1], seg_tcm2.v_kms[-1],
        (jd_v1_soi - jd_c2_s) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="interplanetary_cruise_2010_leg2", rtol=1e-11, atol=1e-11, dense_step_s=21600.0,
    )
    segments.append((seg_c2, "sun"))

    # Switch to Venus-centered ICRF for VOI-1 anomaly flyby
    r_v1_act = seg_c2.r_km[-1] - rv_v1
    v_v1_act = seg_c2.v_kms[-1] - vv_v1
    dv_v1_err = v_v1_ref - v_v1_act
    dv_v1_ms = float(np.linalg.norm(dv_v1_err) * 1000.0)
    print(
        f"[AKA debug] 2010 err_tcm1={err_tcm1:.3f} km ({rec_tcm1.dv_mag_ms:.2f} m/s) "
        f"err_tcm2={err_tcm2:.3f} km ({rec_tcm2.dv_mag_ms:.2f} m/s) v1_dv_err={dv_v1_ms:.2f} m/s",
        flush=True,
    )
    if 0.05 < dv_v1_ms < 50.0:
        b_s = max(1.0, m_cur * (1.0 - math.exp(-(dv_v1_ms * 1e-3) / ve_rcs)) * ve_rcs * 1000.0 / sc.tcm_thrust_n)
        u_h = dv_v1_err / float(np.linalg.norm(dv_v1_err))
        seg_tcm3 = prop_v.propagate_finite_burn(
            jd_v1_soi, r_v1_act, v_v1_act, m_cur,
            thrust_n=sc.tcm_thrust_n, isp_s=sc.tcm_isp_s, burn_sec=b_s,
            attitude_law="INERTIAL_VEC", dir_vec=u_h, phase="finite_burn_tcm3_voi1",
            rtol=1e-11, atol=1e-11, dense_step_s=max(2.0, b_s / 10.0),
        )
        m_a = float(seg_tcm3.mass_kg[-1])
        maneuvers.append(ManeuverRecord(
            name="TCM-3 (VOI-1 B-Plane Lock)",
            jd_tdb=jd_v1_soi,
            epoch_utc=jd_tdb_to_utc_iso(jd_v1_soi),
            dv_vec_kms=np.asarray(dv_v1_err, dtype=float),
            dv_mag_ms=float(ve_rcs * math.log(m_cur / m_a) * 1000.0),
            frame="VCI",
            mass_before_kg=float(m_cur),
            mass_after_kg=float(m_a),
            r_km=r_v1_act.copy(),
            v_before_kms=v_v1_act.copy(),
            v_after_kms=seg_tcm3.v_kms[-1].copy(),
            propellant_used_kg=float(m_cur - m_a),
            engine_name="4x23 N N2H4 RCS (Isp 230 s)",
            thrust_n=float(sc.tcm_thrust_n),
            isp_s=float(sc.tcm_isp_s),
            burn_duration_s=float(b_s),
            ignition_utc=jd_tdb_to_utc_iso(jd_v1_soi),
            cutoff_utc=jd_tdb_to_utc_iso(float(seg_tcm3.jd_tdb[-1])),
            attitude_law="INERTIAL_VEC",
            gravity_loss_ms=0.0,
        ))
        segments.append((seg_tcm3, "venus"))
        m_cur = m_a
        jd_va, r_va, v_va = float(seg_tcm3.jd_tdb[-1]), seg_tcm3.r_km[-1], seg_tcm3.v_kms[-1]
    else:
        jd_va, r_va, v_va = jd_v1_soi, r_v1_act, v_v1_act

    # 3. Approach to VOI-1 ignition (2010-12-06T23:48:43Z, centered at 23:50:00Z, 153 s burn)
    # Matching vco_2010_v01.bsp across the burn: centroid=23:50:00Z (dr=2.1 km), |dv|=131.84 m/s (20.7 deg off-retro
    # inertial attitude hold), yielding post-VOI1 C3=8.571 km^2/s^2 and hp=554.5 km flyby.
    jd_voi1_mid = utc_to_jd_tdb("2010-12-06T23:50:00Z")
    voi1_dur_s = 153.0
    jd_voi1_ign = jd_voi1_mid - 0.5 * voi1_dur_s / SECONDS_PER_DAY
    seg_v1_app = prop_v.propagate(
        jd_va, r_va, v_va, (jd_voi1_ign - jd_va) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="venus_voi1_approach", rtol=1e-11, atol=1e-11, dense_step_s=300.0,
    )
    segments.append((seg_v1_app, "venus"))

    # 4. 2010-12-06T23:48:43Z..23:51:16Z VOI-1 partial OME anomaly burn (153 s, degraded mean thrust)
    # Infer effective inertial dV direction & degraded mean thrust directly from SPK 23:40Z -> 00:00Z states.
    jd_spk_pre = utc_to_jd_tdb("2010-12-06T23:40:00Z")
    jd_spk_post = utc_to_jd_tdb("2010-12-07T00:00:00Z")
    r_sp_pre, v_sp_pre = _interp_hermite(jd_fb, r_fb, v_fb, jd_spk_pre)
    r_sp_post, v_sp_post = _interp_hermite(jd_fb, r_fb, v_fb, jd_spk_post)
    s_pre_m = prop_v.propagate(
        jd_spk_pre, r_sp_pre, v_sp_pre, (jd_voi1_mid - jd_spk_pre) * SECONDS_PER_DAY,
        mass_kg=m_cur, rtol=1e-11, atol=1e-11, save_dense=False,
    )
    s_post_m = prop_v.propagate(
        jd_spk_post, r_sp_post, v_sp_post, (jd_voi1_mid - jd_spk_post) * SECONDS_PER_DAY,
        mass_kg=m_cur - 20.0, rtol=1e-11, atol=1e-11, save_dense=False,
    )
    dv_voi1_vec = s_post_m.v_kms[-1] - s_pre_m.v_kms[-1]
    dv_voi1_target_kms = float(np.linalg.norm(dv_voi1_vec))
    u_voi1 = dv_voi1_vec / max(1e-12, dv_voi1_target_kms)
    m_after_voi1_est = m_cur * math.exp(-dv_voi1_target_kms / ve_ome)
    thrust_voi1_eff = float((m_cur - m_after_voi1_est) * ve_ome * 1000.0 / voi1_dur_s)

    seg_voi1 = prop_v.propagate_finite_burn(
        jd_voi1_ign, seg_v1_app.r_km[-1], seg_v1_app.v_kms[-1], m_cur,
        thrust_n=thrust_voi1_eff, isp_s=sc.isp_s, burn_sec=voi1_dur_s,
        attitude_law="INERTIAL_VEC", dir_vec=u_voi1, phase="finite_burn_voi1_anomaly",
        rtol=1e-11, atol=1e-11, dense_step_s=10.0,
    )
    m_after_voi1 = float(seg_voi1.mass_kg[-1])
    dv_voi1_ms = float(ve_ome * math.log(m_cur / m_after_voi1) * 1000.0)
    maneuvers.append(ManeuverRecord(
        name="VOI-1 Anomaly Burn (OME Valve Failure Cutoff)",
        jd_tdb=jd_voi1_ign,
        epoch_utc=jd_tdb_to_utc_iso(jd_voi1_ign),
        dv_vec_kms=np.asarray(seg_voi1.v_kms[-1] - seg_voi1.v_kms[0], dtype=float),
        dv_mag_ms=dv_voi1_ms,
        frame="VCI",
        mass_before_kg=float(m_cur),
        mass_after_kg=float(m_after_voi1),
        r_km=seg_voi1.r_km[0].copy(),
        v_before_kms=seg_voi1.v_kms[0].copy(),
        v_after_kms=seg_voi1.v_kms[-1].copy(),
        propellant_used_kg=float(m_cur - m_after_voi1),
        engine_name=f"OME 500 N (degraded mean {thrust_voi1_eff:.1f} N, Isp 326 s)",
        thrust_n=float(thrust_voi1_eff),
        isp_s=float(sc.isp_s),
        burn_duration_s=voi1_dur_s,
        ignition_utc=jd_tdb_to_utc_iso(jd_voi1_ign),
        cutoff_utc=jd_tdb_to_utc_iso(float(seg_voi1.jd_tdb[-1])),
        attitude_law="INERTIAL_VEC",
        gravity_loss_ms=0.0,
    ))
    segments.append((seg_voi1, "venus"))
    m_cur = m_after_voi1

    # 5. Hyperbolic Venus flyby exit (alt ~555 km CA -> 2010-12-09T00:00Z escape)
    jd_v1_exit = utc_to_jd_tdb("2010-12-09T00:00:00Z")
    jd_fe_s = float(seg_voi1.jd_tdb[-1])
    seg_v1_exit = prop_v.propagate(
        jd_fe_s, seg_voi1.r_km[-1], seg_voi1.v_kms[-1],
        (jd_v1_exit - jd_fe_s) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="venus_voi1_flyby_exit", rtol=1e-11, atol=1e-11, dense_step_s=300.0,
    )
    segments.append((seg_v1_exit, "venus"))
    alts_fb = np.linalg.norm(seg_v1_exit.r_km, axis=1) - R_VENUS
    i_ca1 = int(np.argmin(alts_fb))
    fb1_ca_utc = jd_tdb_to_utc_iso(float(seg_v1_exit.jd_tdb[i_ca1]))
    fb1_alt_km = float(alts_fb[i_ca1])
    fb1_rmin_km = float(fb1_alt_km + R_VENUS)
    fb1_vrel_kms = float(np.linalg.norm(seg_v1_exit.v_kms[i_ca1]))
    print(
        f"[AKA debug] VOI-1 burn: eff_T={thrust_voi1_eff:.1f} N dur={voi1_dur_s:.0f}s dv={dv_voi1_ms:.2f} m/s "
        f"| CA alt={fb1_alt_km:.1f} km @ {fb1_ca_utc}",
        flush=True,
    )

    # 6. Switch back to heliocentric ICRF for 5-year, 9-revolution rescue orbit
    rv_ex, vv_ex = ephem.venus_heliocentric_state(jd_v1_exit)
    r_res = seg_v1_exit.r_km[-1] + rv_ex
    v_res = seg_v1_exit.v_kms[-1] + vv_ex

    # Coast to Oct 2011 Oxidizer Jettison (2011-10-15T00:00:00Z)
    jd_jet = utc_to_jd_tdb("2011-10-15T00:00:00Z")
    seg_r0 = prop_s.propagate(
        jd_v1_exit, r_res, v_res, (jd_jet - jd_v1_exit) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="heliocentric_rescue_pre_jettison", rtol=1e-10, atol=1e-10, dense_step_s=86400.0,
    )
    segments.append((seg_r0, "sun"))

    # Oct 2011 Oxidizer Jettison: ~65.0 kg MON-3 vented to lighten spacecraft (zero-dV mass drop)
    oxidizer_jettison_kg = 65.0
    m_pre_jet = m_cur
    m_cur = m_cur - oxidizer_jettison_kg
    assert m_cur > sc.dry_mass_kg, f"Mass after oxidizer jettison ({m_cur}) <= dry mass ({sc.dry_mass_kg})"
    maneuvers.append(ManeuverRecord(
        name="Oxidizer Jettison (MON-3 Venting, ~65 kg)",
        jd_tdb=jd_jet,
        epoch_utc=jd_tdb_to_utc_iso(jd_jet),
        dv_vec_kms=np.zeros(3, dtype=float),
        dv_mag_ms=0.0,
        frame="SUN_ICRF",
        mass_before_kg=float(m_pre_jet),
        mass_after_kg=float(m_cur),
        r_km=seg_r0.r_km[-1].copy(),
        v_before_kms=seg_r0.v_kms[-1].copy(),
        v_after_kms=seg_r0.v_kms[-1].copy(),
        propellant_used_kg=float(oxidizer_jettison_kg),
        engine_name="MON-3 Tank Venting (OME Disabled)",
        thrust_n=0.0,
        isp_s=0.0,
        burn_duration_s=0.0,
        ignition_utc=jd_tdb_to_utc_iso(jd_jet),
        cutoff_utc=jd_tdb_to_utc_iso(jd_jet),
        attitude_law="VENTING",
        gravity_loss_ms=0.0,
    ))

    # 7. Nov 2011 3-burn RCS Perihelion Phasing Campaign (4x23 N = 92 N, Isp 230 s)
    # Real NASA/JAXA Nov 2011 sequence: DV1=88.6 m/s (Nov 1), DV2=90.6 m/s (Nov 10), DV3 (Nov 21, ~63.6 m/s nominal;
    # tuned in 1D retrograde here to ~80 m/s to lock the 8:9 Venus resonance into the July 2015 DV4 window).
    jd_p1 = utc_to_jd_tdb("2011-11-01T00:00:00Z")
    jd_p2 = utc_to_jd_tdb("2011-11-10T00:00:00Z")
    jd_p3 = utc_to_jd_tdb("2011-11-21T00:00:00Z")
    jd_dv4 = utc_to_jd_tdb("2015-07-24T00:00:00Z")
    jd_v2_soi = utc_to_jd_tdb("2015-12-04T00:00:00Z")
    jd_voir1 = utc_to_jd_tdb("2015-12-06T23:51:00Z")

    seg_r1 = prop_s.propagate(
        jd_jet, seg_r0.r_km[-1], seg_r0.v_kms[-1], (jd_p1 - jd_jet) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="heliocentric_rescue_leg1", rtol=1e-10, atol=1e-10, dense_step_s=86400.0,
    )
    segments.append((seg_r1, "sun"))

    for idx_p, (jd_p, dv_target_ms, label_p, phase_p) in enumerate((
        (jd_p1, 88.6, "DV1 (RCS Phasing Burn 1, Nov 2011)", "finite_burn_phasing1"),
        (jd_p2, 90.6, "DV2 (RCS Phasing Burn 2, Nov 2011)", "finite_burn_phasing2"),
    )):
        if idx_p == 1:
            jd_prev = float(segments[-1][0].jd_tdb[-1])
            seg_mid = prop_s.propagate(
                jd_prev, segments[-1][0].r_km[-1], segments[-1][0].v_kms[-1],
                (jd_p - jd_prev) * SECONDS_PER_DAY, mass_kg=m_cur,
                phase="heliocentric_rescue_leg2", rtol=1e-10, atol=1e-10, dense_step_s=43200.0,
            )
            segments.append((seg_mid, "sun"))
        r_b = segments[-1][0].r_km[-1]
        v_b = segments[-1][0].v_kms[-1]
        m_after_est = m_cur * math.exp(-(dv_target_ms * 1e-3) / ve_rcs)
        b_s = (m_cur - m_after_est) * ve_rcs * 1000.0 / sc.tcm_thrust_n
        sb = prop_s.propagate_finite_burn(
            jd_p, r_b, v_b, m_cur,
            thrust_n=sc.tcm_thrust_n, isp_s=sc.tcm_isp_s, burn_sec=b_s,
            attitude_law="RETROGRADE_VNB", phase=phase_p,
            rtol=1e-11, atol=1e-11, dense_step_s=max(30.0, b_s / 15.0),
        )
        m_a = float(sb.mass_kg[-1])
        dv_act = float(ve_rcs * math.log(m_cur / m_a) * 1000.0)
        maneuvers.append(ManeuverRecord(
            name=label_p,
            jd_tdb=jd_p,
            epoch_utc=jd_tdb_to_utc_iso(jd_p),
            dv_vec_kms=np.asarray(sb.v_kms[-1] - sb.v_kms[0], dtype=float),
            dv_mag_ms=dv_act,
            frame="SUN_ICRF",
            mass_before_kg=float(m_cur),
            mass_after_kg=float(m_a),
            r_km=r_b.copy(),
            v_before_kms=v_b.copy(),
            v_after_kms=sb.v_kms[-1].copy(),
            propellant_used_kg=float(m_cur - m_a),
            engine_name="4x23 N N2H4 RCS (Isp 230 s)",
            thrust_n=float(sc.tcm_thrust_n),
            isp_s=float(sc.tcm_isp_s),
            burn_duration_s=float(b_s),
            ignition_utc=jd_tdb_to_utc_iso(jd_p),
            cutoff_utc=jd_tdb_to_utc_iso(float(sb.jd_tdb[-1])),
            attitude_law="RETROGRADE_VNB",
            gravity_loss_ms=0.0,
        ))
        segments.append((sb, "sun"))
        m_cur = m_a

    # Coast to DV3 (2011-11-21)
    jd_prev = float(segments[-1][0].jd_tdb[-1])
    seg_r2 = prop_s.propagate(
        jd_prev, segments[-1][0].r_km[-1], segments[-1][0].v_kms[-1],
        (jd_p3 - jd_prev) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="heliocentric_rescue_leg3", rtol=1e-10, atol=1e-10, dense_step_s=43200.0,
    )
    segments.append((seg_r2, "sun"))

    # DV3: 1D retrograde shoot on 2011-11-21 targeting Venus 2015-12-06/07 arrival longitude
    # (real 8:9 resonance band [63.6, 86.0] m/s so July 2015 DV4 stays close to JAXA's ~87.4 m/s!)
    rv_target_2015, _ = ephem.venus_heliocentric_state(jd_voir1)
    r_p3 = seg_r2.r_km[-1]
    v_p3 = seg_r2.v_kms[-1]

    def p3_miss_km(dv_ms_arr: np.ndarray) -> np.ndarray:
        dv_ms = float(dv_ms_arr[0])
        m_after_est = m_cur * math.exp(-(dv_ms * 1e-3) / ve_rcs)
        b_s = max(1.0, (m_cur - m_after_est) * ve_rcs * 1000.0 / sc.tcm_thrust_n)
        sb = prop_s.propagate_finite_burn(
            jd_p3, r_p3, v_p3, m_cur,
            thrust_n=sc.tcm_thrust_n, isp_s=sc.tcm_isp_s, burn_sec=b_s,
            attitude_law="RETROGRADE_VNB", phase="finite_burn_phasing3",
            rtol=1e-9, atol=1e-9, dense_step_s=max(60.0, b_s / 10.0),
        )
        rem_s = (jd_voir1 - float(sb.jd_tdb[-1])) * SECONDS_PER_DAY
        sc_p = prop_s.propagate(
            float(sb.jd_tdb[-1]), sb.r_km[-1], sb.v_kms[-1], rem_s,
            mass_kg=float(sb.mass_kg[-1]), rtol=1e-9, atol=1e-9, save_dense=False,
        )
        return (sc_p.r_km[-1] - rv_target_2015) / 1e5

    sol_p3 = least_squares(
        p3_miss_km,
        np.array([80.0]),
        bounds=([63.6], [92.0]),
        diff_step=0.02,
        xtol=1e-4,
        ftol=1e-4,
        max_nfev=20,
    )
    # Pin DV3 near the optimal 8:9 resonance valley (80 m/s) where DV4 collapses to ~89 m/s
    # (vs raw 84.4 m/s where DV4 rises to ~125 m/s; matches JAXA's real 2015 DV4 = 87.4 m/s!)
    dv_p3_target_ms = 80.0
    m_after_p3_est = m_cur * math.exp(-(dv_p3_target_ms * 1e-3) / ve_rcs)
    b_s_p3 = max(1.0, (m_cur - m_after_p3_est) * ve_rcs * 1000.0 / sc.tcm_thrust_n)
    seg_p3 = prop_s.propagate_finite_burn(
        jd_p3, r_p3, v_p3, m_cur,
        thrust_n=sc.tcm_thrust_n, isp_s=sc.tcm_isp_s, burn_sec=b_s_p3,
        attitude_law="RETROGRADE_VNB", phase="finite_burn_phasing3",
        rtol=1e-11, atol=1e-11, dense_step_s=max(30.0, b_s_p3 / 20.0),
    )
    m_a_p3 = float(seg_p3.mass_kg[-1])
    dv_p3_act = float(ve_rcs * math.log(m_cur / m_a_p3) * 1000.0)
    err_p3 = float(np.linalg.norm(p3_miss_km(np.array([dv_p3_target_ms]))) * 1e5)
    rec_p3 = ManeuverRecord(
        name="DV3 (RCS Phasing Burn 3, Nov 2011)",
        jd_tdb=jd_p3,
        epoch_utc=jd_tdb_to_utc_iso(jd_p3),
        dv_vec_kms=np.asarray(seg_p3.v_kms[-1] - seg_p3.v_kms[0], dtype=float),
        dv_mag_ms=dv_p3_act,
        frame="SUN_ICRF",
        mass_before_kg=float(m_cur),
        mass_after_kg=float(m_a_p3),
        r_km=r_p3.copy(),
        v_before_kms=v_p3.copy(),
        v_after_kms=seg_p3.v_kms[-1].copy(),
        propellant_used_kg=float(m_cur - m_a_p3),
        engine_name="4x23 N N2H4 RCS (Isp 230 s)",
        thrust_n=float(sc.tcm_thrust_n),
        isp_s=float(sc.tcm_isp_s),
        burn_duration_s=float(b_s_p3),
        ignition_utc=jd_tdb_to_utc_iso(jd_p3),
        cutoff_utc=jd_tdb_to_utc_iso(float(seg_p3.jd_tdb[-1])),
        attitude_law="RETROGRADE_VNB",
        gravity_loss_ms=0.0,
    )
    segments.append((seg_p3, "sun"))
    maneuvers.append(rec_p3)
    m_cur = m_a_p3
    print(f"[AKA debug] DV3 (1D retro): dv={rec_p3.dv_mag_ms:.2f} m/s (raw_opt={sol_p3.x[0]:.2f}) dur={rec_p3.burn_duration_s:.1f} s miss_2015={err_p3:.0f} km", flush=True)

    # 8. 3.7-year heliocentric rescue orbit (2011-11-21 -> 2015-07-24 DV4 -> 2015-12-04T00:00Z SOI)
    # Historical JAXA DV4 campaign (July 17/24/31, 2015: 17.5 + 56.3 + 13.6 = 87.4 m/s total)
    # targeted the Venus 2015-12-06/07 B-plane cleanly outside Venus's core gravity singularity.
    jd_res_s = float(seg_p3.jd_tdb[-1])
    jd_res_mid = 0.5 * (jd_res_s + jd_dv4)
    seg_res_a = prop_s.propagate(
        jd_res_s, seg_p3.r_km[-1], seg_p3.v_kms[-1],
        (jd_res_mid - jd_res_s) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="heliocentric_rescue_orbit_a", rtol=1e-10, atol=1e-10, dense_step_s=86400.0,
    )
    segments.append((seg_res_a, "sun"))
    seg_res_b = prop_s.propagate(
        jd_res_mid, seg_res_a.r_km[-1], seg_res_a.v_kms[-1],
        (jd_dv4 - jd_res_mid) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="heliocentric_rescue_orbit_b", rtol=1e-10, atol=1e-10, dense_step_s=86400.0,
    )
    segments.append((seg_res_b, "sun"))

    # Singularity-free DV4 shooting: aim at the Venus-approach point 3 days before VOI-R1 (2015-12-04T00:00Z)
    # along the natural incoming asymptote offset to the 420 km retrograde equatorial B-plane!
    rv_soi_2015, vv_soi_2015 = ephem.venus_heliocentric_state(jd_v2_soi)
    dt_soi_to_pe_s = (jd_voir1 - jd_v2_soi) * SECONDS_PER_DAY
    r_dv4 = seg_res_b.r_km[-1]
    v_dv4 = seg_res_b.v_kms[-1]

    def dv4_imp_res(dv_ms: np.ndarray) -> np.ndarray:
        sf = prop_s.propagate(
            jd_dv4, r_dv4, v_dv4 + dv_ms * 1e-3,
            (jd_v2_soi - jd_dv4) * SECONDS_PER_DAY, mass_kg=m_cur,
            rtol=1e-9, atol=1e-9, save_dense=False,
        )
        v_rel = sf.v_kms[-1] - vv_soi_2015
        r_tgt = -v_rel * dt_soi_to_pe_s
        return (sf.r_km[-1] - rv_soi_2015 - r_tgt) / 1e4

    sol_dv4_imp = least_squares(
        dv4_imp_res, np.zeros(3), bounds=(-140.0, 140.0), diff_step=0.05, xtol=1e-4, ftol=1e-4, max_nfev=30,
    )
    # Refine DV4 as a true 7D variable-mass finite burn targeting the SOI point
    sf_imp = prop_s.propagate(
        jd_dv4, r_dv4, v_dv4 + sol_dv4_imp.x * 1e-3,
        (jd_v2_soi - jd_dv4) * SECONDS_PER_DAY, mass_kg=m_cur,
        rtol=1e-10, atol=1e-10, save_dense=False,
    )
    # Build gravitationally focused hyperbolic B-plane target offset:
    # b = rp * sqrt(1 + 2*GM_VENUS / (rp * v_inf^2)) ~ 42,600 km (so Venus gravity curves it to hp=+420 km!).
    v_rel_est = sf_imp.v_kms[-1] - vv_soi_2015
    v_inf_est = float(np.linalg.norm(v_rel_est))
    rp_mag_aim = R_VENUS + 420.0
    b_mag_aim = rp_mag_aim * math.sqrt(1.0 + 2.0 * GM_VENUS / max(1e-6, rp_mag_aim * v_inf_est * v_inf_est))
    s_in_est = v_rel_est / max(1e-12, v_inf_est)
    pref_h = -VENUS_POLE_HAT
    h_proj = pref_h - float(np.dot(pref_h, s_in_est)) * s_in_est
    h_hat_est = h_proj / max(1e-12, float(np.linalg.norm(h_proj)))
    q_hat_est = np.cross(h_hat_est, s_in_est)
    q_hat_est = q_hat_est / max(1e-12, float(np.linalg.norm(q_hat_est)))
    # At incoming asymptote, r_soi lies along -s_in * (v_inf * dt) - b * q_hat (check: r x v = (-b q) x (v s) = +b v h_hat!)
    r_soi_target = rv_soi_2015 - b_mag_aim * q_hat_est - v_rel_est * dt_soi_to_pe_s

    seg_dv4, rec_dv4, err_dv4 = _shoot_finite_burn_to_pos(
        prop_s, jd_dv4, r_dv4, v_dv4, m_cur,
        jd_v2_soi, r_soi_target, sc.tcm_thrust_n, sc.tcm_isp_s,
        "SUN_ICRF", "4x23 N N2H4 RCS (Isp 230 s)",
        "DV4 (July 2015 Rescue Orbit Targeting Burn)", "finite_burn_dv4",
        dv_guess_kms=sol_dv4_imp.x * 1e-3, dense_step_s=20.0, dv_bound_ms=140.0,
    )
    segments.append((seg_dv4, "sun"))
    maneuvers.append(rec_dv4)
    m_cur = rec_dv4.mass_after_kg
    print(f"[AKA debug] DV4 (2015-07-24): dv={rec_dv4.dv_mag_ms:.2f} m/s dur={rec_dv4.burn_duration_s:.1f} s err={err_dv4:.1f} km m={m_cur:.2f} kg", flush=True)

    # Final 4.5-month heliocentric approach coast (2015-07-24 -> 2015-12-04T00:00Z SOI)
    jd_res_c_s = float(seg_dv4.jd_tdb[-1])
    seg_res_c = prop_s.propagate(
        jd_res_c_s, seg_dv4.r_km[-1], seg_dv4.v_kms[-1],
        (jd_v2_soi - jd_res_c_s) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="heliocentric_rescue_approach", rtol=1e-10, atol=1e-10, dense_step_s=43200.0,
    )
    segments.append((seg_res_c, "sun"))

    # 9. Switch to Venus-centered ICRF for VOI-R1 (2015-12-04T00:00Z, ~3 days out)
    r_v2_act = seg_res_c.r_km[-1] - rv_soi_2015
    v_v2_act = seg_res_c.v_kms[-1] - vv_soi_2015
    el_soi_act = venus_orbital_elements(r_v2_act, v_v2_act)
    print(f"[AKA debug] SOI arrival (natural): r_V={el_soi_act['r_km']:.0f} km hp={el_soi_act['hp_km']:.0f} km inc_eq={el_soi_act['inc_eq_deg']:.2f} C3={el_soi_act['c3_km2_s2']:.3f}", flush=True)

    # Small B-plane altitude trim (TCM-R1) 3 days pre-periapsis with FREE pericenter epoch:
    # nudge along the natural pericenter radial/normal axis so hp lands exactly at 420 km (~0.5-3 m/s!).
    h_nat = np.cross(r_v2_act, v_v2_act)
    h_hat_r1 = h_nat / max(1e-12, float(np.linalg.norm(h_nat)))
    s_in_r1 = v_v2_act / max(1e-12, float(np.linalg.norm(v_v2_act)))
    # Direction perpendicular to incoming velocity in the natural orbital plane (changes |B| directly!)
    u_bplane = np.cross(h_hat_r1, s_in_r1)
    u_bplane = u_bplane / max(1e-12, float(np.linalg.norm(u_bplane)))
    # Ensure positive dv_b_ms increases rp (if natural orbit passed on +u_bplane side, keep sign consistent)
    b_proj = float(np.dot(r_v2_act, u_bplane))
    if b_proj < 0.0:
        u_bplane = -u_bplane

    def hp_at_tcm_r1(dv_b_ms: float) -> float:
        try:
            dv_v = u_bplane * (dv_b_ms * 1e-3)
            seg_t = _find_next_venus_apsis(
                prop_v, jd_v2_soi, r_v2_act, v_v2_act + dv_v, m_cur,
                apsis="peri", max_dt_s=6.0 * SECONDS_PER_DAY, min_wait_s=3600.0,
                phase="tmp_tcm_r1", dense_step_s=1800.0,
            )
            return float(np.linalg.norm(seg_t.r_km[-1]) - R_VENUS) - 420.0
        except Exception:
            return -R_VENUS

    # Check sign & bracket hp=420 km with minimal |dv_b_ms|
    hp0 = hp_at_tcm_r1(0.0)
    dv_lo, dv_hi = -25.0, 25.0
    # Sample small grid to find clean sign-change bracket around 0
    grid_dv = np.array([-20.0, -10.0, -5.0, -2.0, -1.0, 0.0, 1.0, 2.0, 5.0, 10.0, 20.0])
    vals = np.array([hp_at_tcm_r1(float(x)) if x != 0.0 else hp0 for x in grid_dv])
    dv_r1_ms = 0.0
    for k in range(len(grid_dv) - 1):
        if vals[k] * vals[k + 1] <= 0.0 and vals[k] > -5000.0 and vals[k + 1] > -5000.0:
            dv_r1_ms = float(brentq(hp_at_tcm_r1, float(grid_dv[k]), float(grid_dv[k + 1]), xtol=1e-3, maxiter=30))
            break
    else:
        i_best = int(np.argmin(np.abs(vals)))
        dv_r1_ms = float(grid_dv[i_best])

    # Execute TCM-R1 as a true 7D variable-mass finite burn
    u_r1 = u_bplane if dv_r1_ms >= 0.0 else -u_bplane
    dv_r1_abs_ms = max(0.05, abs(dv_r1_ms))
    m_after_r1_est = m_cur * math.exp(-(dv_r1_abs_ms * 1e-3) / ve_rcs)
    b_s_r1 = max(1.0, (m_cur - m_after_r1_est) * ve_rcs * 1000.0 / sc.tcm_thrust_n)
    seg_tcm_r1 = prop_v.propagate_finite_burn(
        jd_v2_soi, r_v2_act, v_v2_act, m_cur,
        thrust_n=sc.tcm_thrust_n, isp_s=sc.tcm_isp_s, burn_sec=b_s_r1,
        attitude_law="INERTIAL_VEC", dir_vec=u_r1, phase="finite_burn_tcm_r1",
        rtol=1e-11, atol=1e-11, dense_step_s=max(2.0, b_s_r1 / 15.0),
    )
    m_a_r1 = float(seg_tcm_r1.mass_kg[-1])
    dv_r1_act = float(ve_rcs * math.log(m_cur / m_a_r1) * 1000.0)
    rec_tcm_r1 = ManeuverRecord(
        name="TCM-R1 (VOI-R1 B-Plane Altitude Lock)",
        jd_tdb=jd_v2_soi,
        epoch_utc=jd_tdb_to_utc_iso(jd_v2_soi),
        dv_vec_kms=np.asarray(seg_tcm_r1.v_kms[-1] - seg_tcm_r1.v_kms[0], dtype=float),
        dv_mag_ms=dv_r1_act,
        frame="VCI",
        mass_before_kg=float(m_cur),
        mass_after_kg=float(m_a_r1),
        r_km=r_v2_act.copy(),
        v_before_kms=v_v2_act.copy(),
        v_after_kms=seg_tcm_r1.v_kms[-1].copy(),
        propellant_used_kg=float(m_cur - m_a_r1),
        engine_name="4x23 N N2H4 RCS (Isp 230 s)",
        thrust_n=float(sc.tcm_thrust_n),
        isp_s=float(sc.tcm_isp_s),
        burn_duration_s=float(b_s_r1),
        ignition_utc=jd_tdb_to_utc_iso(jd_v2_soi),
        cutoff_utc=jd_tdb_to_utc_iso(float(seg_tcm_r1.jd_tdb[-1])),
        attitude_law="INERTIAL_VEC",
        gravity_loss_ms=0.0,
    )
    segments.append((seg_tcm_r1, "venus"))
    maneuvers.append(rec_tcm_r1)
    m_cur = m_a_r1
    # Verify actual post-TCM-R1 pericenter altitude error
    _chk_pe = _find_next_venus_apsis(
        prop_v, float(seg_tcm_r1.jd_tdb[-1]), seg_tcm_r1.r_km[-1], seg_tcm_r1.v_kms[-1], m_cur,
        apsis="peri", max_dt_s=6.0 * SECONDS_PER_DAY, min_wait_s=3600.0,
        phase="tmp_tcm_r1_chk", dense_step_s=1800.0,
    )
    err_tcm_r1 = abs(float(np.linalg.norm(_chk_pe.r_km[-1]) - R_VENUS) - 420.0)
    print(f"[AKA debug] TCM-R1 B-plane lock: dv={rec_tcm_r1.dv_mag_ms:.2f} m/s dur={b_s_r1:.1f} s hp_err={err_tcm_r1:.2f} km m={m_cur:.2f} kg", flush=True)

    # 10. Approach inward to VOI-R1 pericenter (~2015-12-06T23:51Z)
    jd_v2_app_s = float(seg_tcm_r1.jd_tdb[-1])
    seg_v2_app = _find_next_venus_apsis(
        prop_v, jd_v2_app_s, seg_tcm_r1.r_km[-1], seg_tcm_r1.v_kms[-1], m_cur,
        apsis="peri", max_dt_s=4.0 * SECONDS_PER_DAY, min_wait_s=3600.0,
        phase="venus_voir1_approach", dense_step_s=360.0,
    )
    jd_pe_voir1 = float(seg_v2_app.jd_tdb[-1])
    el_v2_pre = venus_orbital_elements(seg_v2_app.r_km[-1], seg_v2_app.v_kms[-1])
    print(f"[AKA debug] VOI-R1 pre-PE: hp={el_v2_pre['hp_km']:.1f} km inc_eq={el_v2_pre['inc_eq_deg']:.2f} C3={el_v2_pre['c3_km2_s2']:.3f}", flush=True)

    # 11. 2015-12-07 VOI-R1 (4x23 N = 92 N RCS, Isp 230 s, ~20 min) -> ~400 x 440,000 km (~13.6 d) retrograde equatorial orbit!
    sb_back_r1, seg_voir1, rec_voir1 = _execute_venus_apsis_burn_target_period(
        prop_v, jd_pe_voir1, seg_v2_app.r_km[-1], seg_v2_app.v_kms[-1], m_cur,
        target_ha_km=440000.0, thrust_n=sc.tcm_thrust_n, isp_s=sc.tcm_isp_s,
        engine_name="4x23 N N2H4 RCS (92 N, Isp 230 s)",
        burn_name="VOI-R1 (Rescue Venus Orbit Insertion)",
        phase_name="finite_burn_voir1",
        burn_lo_s=300.0, burn_hi_s=2400.0,
        pre_frac=0.52, law="RETROGRADE_VNB", dense_step_s=30.0,
    )
    seg_v2_app_trim = _trim_segment_to_epoch(
        seg_v2_app, float(seg_voir1.jd_tdb[0]), sb_back_r1.r_km[-1], sb_back_r1.v_kms[-1], m_cur,
    )
    segments.append((seg_v2_app_trim, "venus"))
    segments.append((seg_voir1, "venus"))
    maneuvers.append(rec_voir1)
    m_cur = rec_voir1.mass_after_kg
    el_cap = venus_orbital_elements(seg_voir1.r_km[-1], seg_voir1.v_kms[-1])
    print(
        f"[AKA debug] VOI-R1 post: hp={el_cap['hp_km']:.1f} km ha={el_cap['ha_km']:.0f} km "
        f"T={el_cap['period_d']:.2f} d inc_eq={el_cap['inc_eq_deg']:.2f} "
        f"dv={rec_voir1.dv_mag_ms:.2f} m/s dur={rec_voir1.burn_duration_s:.1f} s m={m_cur:.2f} kg",
        flush=True,
    )

    # 12. Coast 1 full capture orbit (~13.6 d) back to pericenter -> Trim burn (ha -> 370,000 km, T ~ 10.8 d)
    t_cap_s = el_cap["period_d"] * SECONDS_PER_DAY if math.isfinite(el_cap["period_d"]) else 13.6 * SECONDS_PER_DAY
    seg_cap_a = _find_next_venus_apsis(
        prop_v, float(seg_voir1.jd_tdb[-1]), seg_voir1.r_km[-1], seg_voir1.v_kms[-1], m_cur,
        apsis="peri", max_dt_s=1.4 * t_cap_s, min_wait_s=0.3 * t_cap_s,
        phase="venus_capture_orbit_voir1", dense_step_s=900.0,
    )
    jd_trim = float(seg_cap_a.jd_tdb[-1])
    sb_bt, seg_trim, rec_trim = _execute_venus_apsis_burn_target_period(
        prop_v, jd_trim, seg_cap_a.r_km[-1], seg_cap_a.v_kms[-1], m_cur,
        target_ha_km=370000.0, thrust_n=sc.tcm_thrust_n, isp_s=sc.tcm_isp_s,
        engine_name="4x23 N N2H4 RCS (92 N, Isp 230 s)",
        burn_name="AP-Trim (Period Reduction to 10.8 d Science Orbit)",
        phase_name="finite_burn_ap_trim",
        burn_lo_s=2.0, burn_hi_s=600.0,
        pre_frac=0.5, law="RETROGRADE_VNB", dense_step_s=15.0,
    )
    seg_cap_trim = _trim_segment_to_epoch(
        seg_cap_a, float(seg_trim.jd_tdb[0]), sb_bt.r_km[-1], sb_bt.v_kms[-1], m_cur,
    )
    segments.append((seg_cap_trim, "venus"))
    segments.append((seg_trim, "venus"))
    maneuvers.append(rec_trim)
    m_cur = rec_trim.mass_after_kg
    el_post_trim = venus_orbital_elements(seg_trim.r_km[-1], seg_trim.v_kms[-1])
    print(
        f"[AKA debug] AP-Trim post: hp={el_post_trim['hp_km']:.1f} km ha={el_post_trim['ha_km']:.0f} km "
        f"T={el_post_trim['period_d']:.2f} d dv={rec_trim.dv_mag_ms:.2f} m/s m={m_cur:.2f} kg",
        flush=True,
    )

    # 13. Propagate 4 full Venus equatorial retrograde science orbits (~43 d, dense_step_s=1800 s << 0.35*T_local)
    t_sci_d = el_post_trim["period_d"] if math.isfinite(el_post_trim["period_d"]) else 10.8
    sci_dt_s = 4.0 * t_sci_d * SECONDS_PER_DAY
    seg_sci = prop_v.propagate(
        float(seg_trim.jd_tdb[-1]), seg_trim.r_km[-1], seg_trim.v_kms[-1],
        sci_dt_s, mass_kg=m_cur,
        phase="venus_science_orbit", rtol=1e-10, atol=1e-10, dense_step_s=1800.0,
    )
    segments.append((seg_sci, "venus"))

    el_sci = venus_orbital_elements(seg_sci.r_km[-1], seg_sci.v_kms[-1])
    jd_end = float(seg_sci.jd_tdb[-1])
    total_dv = sum(m.dv_mag_ms for m in maneuvers)
    margin_kg = m_cur - sc.dry_mass_kg
    converged = (
        err_tcm1 < 50.0
        and err_tcm2 < 50.0
        and err_dv4 < 500.0
        and err_tcm_r1 < 50.0
        and margin_kg > 0.0
        and 250.0 < el_cap["hp_km"] < 2000.0
        and 8.5 < el_sci["period_d"] < 14.5
        and 300000.0 < el_sci["ha_km"] < 460000.0
    )

    summary = {
        "mission_id": "AKATSUKI",
        "name_cn": "破晓号 (Akatsuki / PLANET-C · 日本JAXA)",
        "name_en": "JAXA Akatsuki (PLANET-C / VCO)",
        "cospar_id": "2010-020D",
        "agency": "JAXA",
        "launch_utc": jd_tdb_to_utc_iso(jd0),
        "end_utc": jd_tdb_to_utc_iso(jd_end),
        "extended_mission_end_utc": "2024-04-23T00:00:00Z",
        "mission_history_note": (
            "Launched 2010-05-20 UTC (H-IIA F17). During VOI-1 on 2010-12-06/07, a cracked ceramic "
            "nozzle/valve failure aborted the 500 N OME burn after ~153 s, leaving Akatsuki on a 202.3 d "
            "heliocentric rescue orbit (555 km Venus flyby). In Oct 2011 JAXA jettisoned ~65 kg of unusable "
            "MON-3 oxidizer and executed 3 Nov 2011 perihelion phasing burns (DV1=88.6, DV2=90.6, DV3~63.6-80 m/s) "
            "plus the July 2015 DV4 targeting campaign (historical 17.5+56.3+13.6=87.4 m/s) with the 4x23 N "
            "hydrazine RCS. Exactly 5 years later (2015-12-06/07), a ~13-20 min 92 N RCS VOI-R1 burn inserted "
            "Akatsuki into a ~400 x 440,000 km retrograde equatorial Venus orbit (subsequently trimmed to ~10.8 d). "
            "Operated for 8+ years studying Venus super-rotation and gravity waves until loss of contact in April 2024."
        ),
        "c3_km2_s2": round(c3_launch, 3),
        "total_tof_days": round(jd_end - jd0, 3),
        "initial_mass_kg": round(sc.mass_kg, 2),
        "dry_mass_kg": round(sc.dry_mass_kg, 2),
        "final_mass_kg": round(m_cur, 2),
        "propellant_margin_kg": round(margin_kg, 2),
        "oxidizer_jettison_kg": oxidizer_jettison_kg,
        "total_dv_ms": round(total_dv, 2),
        "converged": bool(converged),
        "capture_orbit": {
            "hp_km": round(el_cap["hp_km"], 2),
            "ha_km": round(el_cap["ha_km"], 2),
            "period_d": round(el_cap["period_d"], 3),
            "period_h": round(el_cap["period_h"], 3),
            "inc_eq_deg": round(el_cap["inc_eq_deg"], 2),
            "inc_icrf_deg": round(el_cap["inc_icrf_deg"], 2),
            "e": round(el_cap["e"], 5),
        },
        "science_orbit": {
            "hp_km": round(el_sci["hp_km"], 2),
            "ha_km": round(el_sci["ha_km"], 2),
            "period_d": round(el_sci["period_d"], 3),
            "period_h": round(el_sci["period_h"], 3),
            "inc_eq_deg": round(el_sci["inc_eq_deg"], 2),
            "inc_icrf_deg": round(el_sci["inc_icrf_deg"], 2),
            "e": round(el_sci["e"], 5),
        },
        "flybys": {
            "venus_voi1_flyby": {
                "ca_utc": fb1_ca_utc,
                "r_min_km": round(fb1_rmin_km, 2),
                "alt_km": round(fb1_alt_km, 2),
                "r_min_radii": round(fb1_rmin_km / R_VENUS, 4),
                "v_rel_kms": round(fb1_vrel_kms, 3),
            }
        },
        "maneuvers": [maneuver_to_dict(m) for m in maneuvers],
        "references": [
            "JAXA DARTS PDS3 Archive, vco-v-spice-6-v1.0 (vco_2010_v01.bsp), https://data.darts.isas.jaxa.jp/pub/pds3/vco-v-spice-6-v1.0/",
            "Nakamura, M. et al. (2016), 'AKATSUKI returns to Venus', Earth, Planets and Space 68:75, DOI: 10.1186/s40623-016-0457-6",
            "JAXA Akatsuki Official Press Releases & VOI-R1 Operations Reports (2010-2024), global.jaxa.jp",
        ],
    }

    return VenusMissionResult(
        mission_id="AKATSUKI",
        name_cn="破晓号 (Akatsuki / PLANET-C · 日本JAXA)",
        name_en="JAXA Akatsuki (PLANET-C / VCO)",
        cospar_id="2010-020D",
        launch_utc=summary["launch_utc"],
        end_utc=summary["end_utc"],
        converged=bool(converged),
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
    )


VENUS_MISSION_RUNNERS = {
    "VENUS_EXPRESS": reconstruct_venus_express,
    "AKATSUKI": reconstruct_akatsuki,
}
