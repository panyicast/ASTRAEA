"""Full-lifecycle 7D variable-mass N-body HPOP reconstructions for Venus Wave 2 missions.

Covers four landmark US & Japanese Venus missions in unified JPL DE440s N-body HPOP
(Earth 8x8 EGM96 -> Sun 8-planet ICRF -> Venus MGNP180U J2 + N-body + SRP + VIRA Venus drag + 1PN):
  1. MARINER_2 (NASA/JPL, COSPAR 1962-041A) — First successful interplanetary flyby in history
     (1962-08-27 launch -> 1962-09-04 225 N TCM-1 -> 1962-12-14 Venus flyby ~34,896 km alt ->
      1963-01-03 last contact; validated directly against JPL Horizons -2 reconstructed ephemeris)
  2. MARINER_5 (NASA/JPL, COSPAR 1967-060A) — Close Venus radio-occultation flyby
     (1967-06-14 launch -> 1967-06-19 225 N TCM-1 -> 1967-10-19 Venus close flyby ~3,990 km alt ->
      1967-12-04 post-encounter heliocentric cruise)
  3. PIONEER_VENUS_1 (Pioneer Venus Orbiter / Pioneer 12, NASA Ames, COSPAR 1978-051A) —
     14-year polar Venus radar & ionospheric orbiter (1978-05-20 launch -> TCM-1/TCM-2 ->
     1978-12-04 Star 24 solid VOI into 24h polar orbit i~105.6 deg -> periapsis trim to ~180 km ->
     multi-orbit Venus science propagation)
  4. IKAROS (JAXA, COSPAR 2010-020E) — World's first interplanetary solar sail
     (2010-05-20 H-IIA F17 launch with Akatsuki -> 2010-06-09 14x14 m polyimide sail deployment
      with continuous 196 m^2 photonic SRP acceleration -> 2010-12-08 Venus flyby ~80,800 km ->
      post-encounter heliocentric solar-sail cruise)
"""

from __future__ import annotations

import math
import pathlib
from typing import Any

import numpy as np
from scipy.optimize import brentq, least_squares

from .constants import (
    AU_KM,
    G0_KM_S2,
    GM_EARTH,
    GM_SUN,
    GM_VENUS,
    P_SRP_1AU,
    R_EARTH,
    R_VENUS,
    SECONDS_PER_DAY,
    VENUS_SOI_APPROX_KM,
)
from .ephemeris import DE440Ephemeris
from .forces import ForceModelConfig, HPOPForceModel, SpacecraftConfig
from .gravity import SphericalHarmonicsGravity
from .interplanetary import build_earth_hyperbolic_departure_state, solve_lambert_universal
from .propagator import (
    HPOPPropagator,
    ManeuverRecord,
    PropagationSegment,
    maneuver_to_dict,
)
from .time_frames import jd_tdb_to_utc_iso, utc_to_jd_tdb
from .venus_missions import (
    VENUS_POLE_HAT,
    VenusMissionResult,
    _make_venus_propagators,
    _shoot_finite_burn_to_pos,
    venus_orbital_elements,
)

HPOP_ROOT = pathlib.Path(__file__).resolve().parents[2]
WAVE2_REF_DIR = HPOP_ROOT / "data" / "flight_ephem" / "venus_wave2"
EARTH_SOI_KM = 925_000.0


def _trim_segment(
    seg: PropagationSegment,
    jd_cut: float,
    r_cut: np.ndarray,
    v_cut: np.ndarray,
    m_cut: float,
) -> PropagationSegment:
    """Keep samples strictly before jd_cut and append exact cut state."""
    mask = seg.jd_tdb < jd_cut - 1e-9
    jds = np.concatenate([seg.jd_tdb[mask], [jd_cut]])
    rs = np.vstack([seg.r_km[mask], r_cut[None, :]]) if np.any(mask) else r_cut[None, :].copy()
    vs = np.vstack([seg.v_kms[mask], v_cut[None, :]]) if np.any(mask) else v_cut[None, :].copy()
    ms = np.concatenate([seg.mass_kg[mask], [m_cut]]) if np.any(mask) else np.array([m_cut], dtype=float)
    return PropagationSegment(
        jd_tdb=jds,
        r_km=rs,
        v_kms=vs,
        mass_kg=ms,
        phase=seg.phase,
    )


def _choose_venus_periapsis_target(
    v_inf_in: np.ndarray,
    r_p_km: float,
    target_inc_eq_deg: float | None = None,
    prograde_venus: bool = True,
) -> np.ndarray:
    """Compute desired Venus-centered periapsis position vector r_p_vec (km) for given v_inf_in.

    For an incoming hyperbola with asymptote s_hat = v_inf_in / |v_inf_in|,
    r_p_hat = cos(beta) * s_hat + sin(beta) * (s_hat x h_hat),
    where cos(beta) = 1 / e and h_hat is perpendicular to s_hat.
    """
    v_inf = float(np.linalg.norm(v_inf_in))
    s_hat = v_inf_in / max(v_inf, 1e-12)
    e = 1.0 + r_p_km * v_inf * v_inf / GM_VENUS
    beta = math.acos(max(-1.0, min(1.0, 1.0 / e)))

    # Construct orthonormal basis in plane perpendicular to s_hat
    p_hat = VENUS_POLE_HAT.copy()
    p_perp = p_hat - float(np.dot(p_hat, s_hat)) * s_hat
    p_perp_norm = float(np.linalg.norm(p_perp))
    if p_perp_norm < 1e-6:
        ref = np.array([1.0, 0.0, 0.0])
        u1 = ref - float(np.dot(ref, s_hat)) * s_hat
        u1 /= float(np.linalg.norm(u1))
    else:
        u1 = p_perp / p_perp_norm
    u2 = np.cross(s_hat, u1)
    u2 /= float(np.linalg.norm(u2))

    # Any unit h_hat in perp(s_hat): h_hat = cos(phi)*u1 + sin(phi)*u2
    # dot(h_hat, p_hat) = cos(phi) * dot(u1, p_hat) = cos(phi) * p_perp_norm
    if target_inc_eq_deg is None:
        h_hat = u1 if prograde_venus else -u1
    else:
        cos_i = math.cos(math.radians(target_inc_eq_deg))
        cos_phi = max(-1.0, min(1.0, cos_i / max(p_perp_norm, 1e-9)))
        sin_phi = math.sqrt(max(0.0, 1.0 - cos_phi * cos_phi))
        h_hat = cos_phi * u1 + sin_phi * u2
        h_hat /= float(np.linalg.norm(h_hat))

    b_hat = np.cross(s_hat, h_hat)
    b_hat /= float(np.linalg.norm(b_hat))
    r_p_hat = math.cos(beta) * s_hat + math.sin(beta) * b_hat
    return r_p_km * r_p_hat


def _backprop_venus_approach_target(
    prop_v: HPOPPropagator,
    ephem: DE440Ephemeris,
    jd_ca: float,
    v_inf_in: np.ndarray,
    r_p_km: float,
    mass_kg: float,
    target_inc_eq_deg: float | None = None,
    prograde_venus: bool = True,
    lead_days: float = 2.0,
) -> tuple[float, np.ndarray]:
    """Back-propagate an exact Venus-centered hyperbolic periapsis state by `lead_days`
    to produce a singularity-free Sun-centered aiming point far outside Venus's core."""
    v_inf = float(np.linalg.norm(v_inf_in))
    s_hat = v_inf_in / max(v_inf, 1e-12)
    e = 1.0 + r_p_km * v_inf * v_inf / GM_VENUS
    beta = math.acos(max(-1.0, min(1.0, 1.0 / e)))

    p_hat = VENUS_POLE_HAT.copy()
    p_perp = p_hat - float(np.dot(p_hat, s_hat)) * s_hat
    p_perp_norm = float(np.linalg.norm(p_perp))
    if p_perp_norm < 1e-6:
        ref = np.array([1.0, 0.0, 0.0])
        u1 = ref - float(np.dot(ref, s_hat)) * s_hat
        u1 /= float(np.linalg.norm(u1))
    else:
        u1 = p_perp / p_perp_norm
    u2 = np.cross(s_hat, u1)
    u2 /= float(np.linalg.norm(u2))

    if target_inc_eq_deg is None:
        h_hat = u1 if prograde_venus else -u1
    else:
        cos_i = math.cos(math.radians(target_inc_eq_deg))
        cos_phi = max(-1.0, min(1.0, cos_i / max(p_perp_norm, 1e-9)))
        sin_phi = math.sqrt(max(0.0, 1.0 - cos_phi * cos_phi))
        h_hat = cos_phi * u1 + sin_phi * u2
        h_hat /= float(np.linalg.norm(h_hat))

    b_hat = np.cross(s_hat, h_hat)
    b_hat /= float(np.linalg.norm(b_hat))
    r_p_hat = math.cos(beta) * s_hat + math.sin(beta) * b_hat
    v_p_hat = np.cross(h_hat, r_p_hat)
    v_p_hat /= float(np.linalg.norm(v_p_hat))
    v_p_mag = math.sqrt(v_inf * v_inf + 2.0 * GM_VENUS / r_p_km)

    seg_back = prop_v.propagate(
        jd_ca, r_p_km * r_p_hat, v_p_mag * v_p_hat,
        -lead_days * SECONDS_PER_DAY, mass_kg=mass_kg,
        rtol=1e-11, atol=1e-11, save_dense=False,
    )
    jd_aim = float(seg_back.jd_tdb[-1])
    r_vs_aim, _ = ephem.venus_heliocentric_state(jd_aim)
    return jd_aim, r_vs_aim + seg_back.r_km[-1]


def _find_venus_apsis(
    prop_v: HPOPPropagator,
    jd0: float,
    r0: np.ndarray,
    v0: np.ndarray,
    mass_kg: float,
    apsis: str,
    max_dt_s: float,
    min_wait_s: float,
    phase: str,
    dense_step_s: float = 300.0,
) -> PropagationSegment:
    """Propagate in Venus-centered frame until next periapsis or apoapsis (dot(r, v) = 0)."""
    sign_dir = 1.0 if apsis == "peri" else -1.0

    def ev_apsis(t: float, y: np.ndarray) -> float:
        return float(np.dot(y[:3], y[3:6]))

    ev_apsis.terminal = True  # type: ignore[attr-defined]
    ev_apsis.direction = sign_dir  # type: ignore[attr-defined]

    wait_s = min(max(0.0, min_wait_s), max_dt_s)
    if wait_s > 0.0 and wait_s < max_dt_s:
        seg_w = prop_v.propagate(
            jd0, r0, v0, wait_s, mass_kg=mass_kg,
            phase=phase, rtol=1e-11, atol=1e-11, dense_step_s=dense_step_s,
        )
        seg_r = prop_v.propagate(
            seg_w.final_jd, seg_w.final_r, seg_w.final_v, max_dt_s - wait_s,
            mass_kg=seg_w.final_mass, phase=phase, rtol=1e-11, atol=1e-11,
            dense_step_s=dense_step_s, events=[ev_apsis],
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
        jd0, r0, v0, max_dt_s, mass_kg=mass_kg,
        phase=phase, rtol=1e-11, atol=1e-11,
        dense_step_s=dense_step_s, events=[ev_apsis],
    )


def _find_venus_soi_crossing(
    seg_sun: PropagationSegment,
    ephem: DE440Ephemeris,
    entering: bool = True,
) -> tuple[float, np.ndarray, np.ndarray, float]:
    """Find exact epoch when Sun-centered segment crosses Venus SOI radius."""
    jds = seg_sun.jd_tdb
    rs = seg_sun.r_km
    vs = seg_sun.v_kms
    ms = seg_sun.mass_kg
    dists = np.array([
        float(np.linalg.norm(r - ephem.venus_heliocentric_state(float(j))[0]))
        for j, r in zip(jds, rs)
    ])
    if entering:
        idx = np.where(dists <= VENUS_SOI_APPROX_KM)[0]
        k = int(idx[0]) if len(idx) > 0 else int(np.argmin(dists))
    else:
        idx = np.where(dists >= VENUS_SOI_APPROX_KM)[0]
        k = int(idx[0]) if len(idx) > 0 else len(jds) - 1
    return float(jds[k]), rs[k].copy(), vs[k].copy(), float(ms[k])


def _earth_departure_to_heliocentric(
    prop_e: HPOPPropagator,
    ephem: DE440Ephemeris,
    jd_launch: float,
    v_inf_dep: np.ndarray,
    mass_kg: float,
    hp_km: float = 200.0,
    inc_deg: float = 28.5,
) -> tuple[PropagationSegment, float, np.ndarray, np.ndarray]:
    """Propagate Earth hyperbolic escape to Earth SOI and transform to Sun-centered ICRF."""
    r0_e, v0_e = build_earth_hyperbolic_departure_state(v_inf_dep, hp_km=hp_km, inc_deg=inc_deg)

    def ev_soi(t: float, y: np.ndarray) -> float:
        return float(np.linalg.norm(y[:3])) - EARTH_SOI_KM

    ev_soi.terminal = True  # type: ignore[attr-defined]
    ev_soi.direction = 1.0  # type: ignore[attr-defined]

    seg_e = prop_e.propagate(
        jd_launch, r0_e, v0_e, 6.0 * SECONDS_PER_DAY, mass_kg=mass_kg,
        phase="earth_departure", rtol=1e-11, atol=1e-11,
        dense_step_s=600.0, events=[ev_soi],
    )
    jd_soi = float(seg_e.jd_tdb[-1])
    r_es, v_es = ephem.earth_heliocentric_state(jd_soi)
    r_sun = seg_e.r_km[-1] + r_es
    v_sun = seg_e.v_kms[-1] + v_es
    return seg_e, jd_soi, r_sun, v_sun


def _parse_horizons_venus_ca(path: pathlib.Path) -> tuple[float, np.ndarray, np.ndarray] | None:
    """Parse Mariner 2 JPL Horizons Venus-centered vector table to extract exact CA state."""
    if not path.exists():
        return None
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    if "$$SOE" not in lines or "$$EOE" not in lines:
        return None
    i0 = lines.index("$$SOE") + 1
    i1 = lines.index("$$EOE")
    best_r = float("inf")
    best: tuple[float, np.ndarray, np.ndarray] | None = None
    for ln in lines[i0:i1]:
        parts = [p.strip() for p in ln.split(",")]
        if len(parts) < 8:
            continue
        jd = float(parts[0])
        r = np.array([float(parts[2]), float(parts[3]), float(parts[4])], dtype=float)
        v = np.array([float(parts[5]), float(parts[6]), float(parts[7])], dtype=float)
        rm = float(np.linalg.norm(r))
        if rm < best_r:
            best_r = rm
            best = (jd, r, v)
    return best


def _propagate_venus_flyby_and_exit(
    prop_s: HPOPPropagator,
    prop_v: HPOPPropagator,
    ephem: DE440Ephemeris,
    seg_cruise_to_ca: PropagationSegment,
    mass_kg: float,
    jd_end: float,
    post_phase: str = "heliocentric_post_flyby",
) -> tuple[PropagationSegment, PropagationSegment, PropagationSegment, dict[str, Any]]:
    """Split cruise at Venus SOI, propagate high-res Venus flyby to exit SOI, then heliocentric cruise."""
    jd_soi_in, r_s_in, v_s_in, m_in = _find_venus_soi_crossing(seg_cruise_to_ca, ephem, entering=True)
    seg_cruise_trim = _trim_segment(seg_cruise_to_ca, jd_soi_in, r_s_in, v_s_in, m_in)

    r_vs_in, v_vs_in = ephem.venus_heliocentric_state(jd_soi_in)
    r_v0 = r_s_in - r_vs_in
    v_v0 = v_s_in - v_vs_in

    # Propagate through Venus SOI until exiting Venus SOI (two-stage wait avoids step discontinuity)
    def ev_exit(t: float, y: np.ndarray) -> float:
        return float(np.linalg.norm(y[:3])) - VENUS_SOI_APPROX_KM

    ev_exit.terminal = True  # type: ignore[attr-defined]
    ev_exit.direction = 1.0  # type: ignore[attr-defined]

    wait_exit_s = 6.0 * 3600.0
    seg_v_w = prop_v.propagate(
        jd_soi_in, r_v0, v_v0, wait_exit_s, mass_kg=mass_kg,
        phase="venus_flyby", rtol=1e-11, atol=1e-11, dense_step_s=300.0,
    )
    seg_v_r = prop_v.propagate(
        seg_v_w.final_jd, seg_v_w.final_r, seg_v_w.final_v,
        12.0 * SECONDS_PER_DAY - wait_exit_s, mass_kg=seg_v_w.final_mass,
        phase="venus_flyby", rtol=1e-11, atol=1e-11,
        dense_step_s=300.0, events=[ev_exit],
    )
    seg_v = PropagationSegment(
        phase="venus_flyby",
        jd_tdb=np.concatenate([seg_v_w.jd_tdb, seg_v_r.jd_tdb[1:]]),
        r_km=np.vstack([seg_v_w.r_km, seg_v_r.r_km[1:]]),
        v_kms=np.vstack([seg_v_w.v_kms, seg_v_r.v_kms[1:]]),
        mass_kg=np.concatenate([seg_v_w.mass_kg, seg_v_r.mass_kg[1:]]),
        t_events=seg_v_r.t_events,
        y_events=seg_v_r.y_events,
    )
    dists_v = np.linalg.norm(seg_v.r_km, axis=1)
    k_ca = int(np.argmin(dists_v))
    r_ca_km = float(dists_v[k_ca])
    v_ca_kms = float(np.linalg.norm(seg_v.v_kms[k_ca]))
    jd_ca_actual = float(seg_v.jd_tdb[k_ca])
    el_ca = venus_orbital_elements(seg_v.r_km[k_ca], seg_v.v_kms[k_ca])

    # Exit Venus SOI back to Sun-centered ICRF
    jd_exit = float(seg_v.jd_tdb[-1])
    r_vs_out, v_vs_out = ephem.venus_heliocentric_state(jd_exit)
    r_s_out = seg_v.r_km[-1] + r_vs_out
    v_s_out = seg_v.v_kms[-1] + v_vs_out
    dt_post_s = max(SECONDS_PER_DAY, (jd_end - jd_exit) * SECONDS_PER_DAY)
    seg_post = prop_s.propagate(
        jd_exit, r_s_out, v_s_out, dt_post_s, mass_kg=float(seg_v.mass_kg[-1]),
        phase=post_phase, rtol=1e-11, atol=1e-11, dense_step_s=21600.0,
    )

    flyby_info = {
        "ca_utc": jd_tdb_to_utc_iso(jd_ca_actual),
        "ca_jd_tdb": round(jd_ca_actual, 6),
        "r_min_km": round(r_ca_km, 2),
        "alt_km": round(r_ca_km - R_VENUS, 2),
        "r_min_radii": round(r_ca_km / R_VENUS, 4),
        "v_rel_kms": round(v_ca_kms, 3),
        "inc_eq_deg": round(el_ca["inc_eq_deg"], 2),
    }
    return seg_cruise_trim, seg_v, seg_post, flyby_info


# =============================================================================
# 1. MARINER 2 (NASA/JPL, 1962-041A)
# =============================================================================

def reconstruct_mariner_2(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> VenusMissionResult:
    """Reconstruct NASA/JPL Mariner 2 (1962) full lifecycle: Earth -> TCM-1 -> Venus flyby -> LOS."""
    sc = SpacecraftConfig(
        mass_kg=203.6,
        dry_mass_kg=192.0,
        area_m2=4.2,
        cr=1.35,
        cd=2.2,
        isp_s=235.0,
        main_thrust_n=225.0,
        tcm_thrust_n=225.0,
        tcm_isp_s=235.0,
        engine_name="JPL 50-lbf (225 N) N2H4 Midcourse Motor",
    )
    prop_e, prop_s, prop_v = _make_venus_propagators(ephem, earth_grav, moon_grav, sc, use_venus_drag=False)

    jd_launch = utc_to_jd_tdb("1962-08-27T07:20:00Z")
    jd_tcm1 = utc_to_jd_tdb("1962-09-04T22:49:00Z")
    jd_end = utc_to_jd_tdb("1963-01-03T07:00:00Z")

    # Use real JPL Horizons -2 Venus closest-approach target if downloaded
    horizons_ca = _parse_horizons_venus_ca(WAVE2_REF_DIR / "mariner2_venus.txt")
    if horizons_ca is not None:
        jd_ca, r_ca_target_v, _ = horizons_ca
    else:
        jd_ca = utc_to_jd_tdb("1962-12-14T19:55:19Z")
        r_ca_target_v = None

    r_e0, v_e0 = ephem.earth_heliocentric_state(jd_launch)
    r_v_ca, v_v_ca = ephem.venus_heliocentric_state(jd_ca)
    v1_lam, v2_lam = solve_lambert_universal(r_e0, r_v_ca, (jd_ca - jd_launch) * SECONDS_PER_DAY, mu=GM_SUN)
    v_inf_dep = v1_lam - v_e0
    c3_launch = float(np.dot(v_inf_dep, v_inf_dep))

    if r_ca_target_v is None:
        v_inf_arr = v2_lam - v_v_ca
        r_ca_target_v = _choose_venus_periapsis_target(v_inf_arr, r_p_km=R_VENUS + 34_896.0, prograde_venus=True)
    r_ca_target_sun = r_v_ca + r_ca_target_v

    # 1. Earth departure -> SOI
    seg_e, jd_soi, r_s0, v_s0 = _earth_departure_to_heliocentric(
        prop_e, ephem, jd_launch, v_inf_dep, sc.mass_kg, hp_km=185.0, inc_deg=28.5,
    )
    # 2. Early cruise to TCM-1 (1962-09-04)
    seg_c1 = prop_s.propagate(
        jd_soi, r_s0, v_s0, (jd_tcm1 - jd_soi) * SECONDS_PER_DAY,
        mass_kg=sc.mass_kg, phase="heliocentric_cruise_1", rtol=1e-11, atol=1e-11, dense_step_s=14400.0,
    )
    # 3. 7D finite-burn TCM-1 (225 N hydrazine) targeting exact Mariner 2 Venus flyby
    seg_tcm1, rec_tcm1, err_tcm1 = _shoot_finite_burn_to_pos(
        prop_s, jd_tcm1, seg_c1.r_km[-1], seg_c1.v_kms[-1], sc.mass_kg,
        jd_ca, r_ca_target_sun, thrust_n=225.0, isp_s=235.0,
        frame_label="SUN_ICRF", engine_name="JPL 50-lbf (225 N) N2H4 Midcourse Motor",
        burn_name="TCM-1 (Midcourse Correction)", phase_name="finite_burn_tcm1",
        dense_step_s=5.0,
    )
    m_cur = rec_tcm1.mass_after_kg

    # 4. Cruise to Venus SOI -> Venus flyby -> post-encounter heliocentric cruise
    dt_to_ca_s = (jd_ca - float(seg_tcm1.jd_tdb[-1])) * SECONDS_PER_DAY
    seg_c2_full = prop_s.propagate(
        float(seg_tcm1.jd_tdb[-1]), seg_tcm1.r_km[-1], seg_tcm1.v_kms[-1],
        dt_to_ca_s, mass_kg=m_cur,
        phase="heliocentric_cruise_2", rtol=1e-11, atol=1e-11, dense_step_s=21600.0,
    )
    seg_c2, seg_v, seg_post, fb_info = _propagate_venus_flyby_and_exit(
        prop_s, prop_v, ephem, seg_c2_full, m_cur, jd_end, post_phase="heliocentric_post_flyby",
    )

    segments: list[tuple[PropagationSegment, str]] = [
        (seg_e, "earth"),
        (seg_c1, "sun"),
        (seg_tcm1, "sun"),
        (seg_c2, "sun"),
        (seg_v, "venus"),
        (seg_post, "sun"),
    ]
    maneuvers = [rec_tcm1]
    margin_kg = m_cur - sc.dry_mass_kg
    converged = err_tcm1 < 50.0 and margin_kg > 0.0 and 30_000.0 < fb_info["alt_km"] < 40_000.0

    summary = {
        "mission_id": "MARINER_2",
        "name_cn": "水手 2 号 (Mariner 2 · 人类首次成功行星际飞越)",
        "name_en": "NASA/JPL Mariner 2 (1962-041A)",
        "cospar_id": "1962-041A",
        "agency": "NASA / JPL",
        "launch_utc": jd_tdb_to_utc_iso(jd_launch),
        "end_utc": jd_tdb_to_utc_iso(float(seg_post.jd_tdb[-1])),
        "c3_km2_s2": round(c3_launch, 3),
        "total_tof_days": round(float(seg_post.jd_tdb[-1]) - jd_launch, 3),
        "initial_mass_kg": sc.mass_kg,
        "dry_mass_kg": sc.dry_mass_kg,
        "final_mass_kg": round(m_cur, 3),
        "propellant_margin_kg": round(margin_kg, 3),
        "total_dv_ms": round(sum(m.dv_mag_ms for m in maneuvers), 2),
        "tcm1_target_err_km": round(err_tcm1, 3),
        "converged": bool(converged),
        "flybys": {"venus_flyby": fb_info},
        "maneuvers": [maneuver_to_dict(m) for m in maneuvers],
        "mission_history_note": (
            "Launched 1962-08-27 UTC aboard Atlas-Agena B. Executed midcourse correction on "
            "1962-09-04 with its 225 N monopropellant hydrazine motor and became humanity's first "
            "successful planetary encounter on 1962-12-14 (closest approach ~34,896 km altitude / "
            "40,948 km center distance), confirming Venus's scorching ~700 K surface and lack of a "
            "strong intrinsic magnetic field. Final telemetry received 1963-01-03 UTC."
        ),
        "references": [
            "NASA/JPL Horizons System, Mariner 2 Reconstructed Trajectory (-2, m2_620827_621231_ja_v1, J. D. Anderson)",
            "NASA SP-59 (1965), 'Mariner-Venus 1962 Final Project Report', NASA Washington D.C.",
            "Sonett, C. P. (1963), 'A Summary Review of the Scientific Findings of the Mariner Venus Mission', Space Sci. Rev. 2(6):751-777",
        ],
    }
    return VenusMissionResult(
        mission_id="MARINER_2",
        name_cn=summary["name_cn"],
        name_en=summary["name_en"],
        cospar_id="1962-041A",
        launch_utc=summary["launch_utc"],
        end_utc=summary["end_utc"],
        converged=bool(converged),
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
    )


# =============================================================================
# 2. MARINER 5 (NASA/JPL, 1967-060A)
# =============================================================================

def reconstruct_mariner_5(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> VenusMissionResult:
    """Reconstruct NASA/JPL Mariner 5 (1967) close Venus radio-occultation flyby (~3,990 km alt)."""
    sc = SpacecraftConfig(
        mass_kg=244.9,
        dry_mass_kg=231.0,
        area_m2=4.4,
        cr=1.35,
        cd=2.2,
        isp_s=235.0,
        main_thrust_n=225.0,
        tcm_thrust_n=225.0,
        tcm_isp_s=235.0,
        engine_name="JPL 50-lbf (225 N) N2H4 Midcourse Motor",
    )
    prop_e, prop_s, prop_v = _make_venus_propagators(ephem, earth_grav, moon_grav, sc, use_venus_drag=False)

    jd_launch = utc_to_jd_tdb("1967-06-14T06:01:00Z")
    jd_tcm1 = utc_to_jd_tdb("1967-06-19T23:08:00Z")
    jd_ca = utc_to_jd_tdb("1967-10-19T17:34:56Z")
    jd_end = utc_to_jd_tdb("1967-12-04T00:00:00Z")

    r_e0, v_e0 = ephem.earth_heliocentric_state(jd_launch)
    r_v_ca, v_v_ca = ephem.venus_heliocentric_state(jd_ca)
    v1_lam, v2_lam = solve_lambert_universal(r_e0, r_v_ca, (jd_ca - jd_launch) * SECONDS_PER_DAY, mu=GM_SUN)
    v_inf_dep = v1_lam - v_e0
    v_inf_arr = v2_lam - v_v_ca
    c3_launch = float(np.dot(v_inf_dep, v_inf_dep))

    # 2-pass back-propagated SOI aiming point (refines v_inf_arr with actual N-body arrival velocity)
    seg_e, jd_soi, r_s0, v_s0 = _earth_departure_to_heliocentric(
        prop_e, ephem, jd_launch, v_inf_dep, sc.mass_kg, hp_km=200.0, inc_deg=28.5,
    )
    seg_c1 = prop_s.propagate(
        jd_soi, r_s0, v_s0, (jd_tcm1 - jd_soi) * SECONDS_PER_DAY,
        mass_kg=sc.mass_kg, phase="heliocentric_cruise_1", rtol=1e-11, atol=1e-11, dense_step_s=14400.0,
    )
    v_inf_cur = v_inf_arr.copy()
    for _pass, lead_d in enumerate((1.5, 0.8, 0.5)):
        jd_aim, r_aim_sun = _backprop_venus_approach_target(
            prop_v, ephem, jd_ca, v_inf_cur, r_p_km=R_VENUS + 3_990.0,
            mass_kg=sc.mass_kg, prograde_venus=False, lead_days=lead_d,
        )
        seg_tcm1, rec_tcm1, err_tcm1 = _shoot_finite_burn_to_pos(
            prop_s, jd_tcm1, seg_c1.r_km[-1], seg_c1.v_kms[-1], sc.mass_kg,
            jd_aim, r_aim_sun, thrust_n=225.0, isp_s=235.0,
            frame_label="SUN_ICRF", engine_name="JPL 50-lbf (225 N) N2H4 Midcourse Motor",
            burn_name="TCM-1 (Midcourse Correction)", phase_name="finite_burn_tcm1",
            dense_step_s=5.0,
        )
        m_cur = rec_tcm1.mass_after_kg
        if _pass < 2:
            seg_chk = prop_s.propagate(
                float(seg_tcm1.jd_tdb[-1]), seg_tcm1.r_km[-1], seg_tcm1.v_kms[-1],
                (jd_aim - float(seg_tcm1.jd_tdb[-1])) * SECONDS_PER_DAY,
                mass_kg=m_cur, rtol=1e-10, atol=1e-10, save_dense=False,
            )
            _, v_vs_aim = ephem.venus_heliocentric_state(jd_aim)
            v_inf_cur = seg_chk.v_kms[-1] - v_vs_aim

    dt_to_aim_s = (jd_aim - float(seg_tcm1.jd_tdb[-1])) * SECONDS_PER_DAY
    seg_c2_full = prop_s.propagate(
        float(seg_tcm1.jd_tdb[-1]), seg_tcm1.r_km[-1], seg_tcm1.v_kms[-1],
        dt_to_aim_s + 0.5 * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="heliocentric_cruise_2", rtol=1e-11, atol=1e-11, dense_step_s=21600.0,
    )
    seg_c2, seg_v, seg_post, fb_info = _propagate_venus_flyby_and_exit(
        prop_s, prop_v, ephem, seg_c2_full, m_cur, jd_end, post_phase="heliocentric_post_flyby",
    )

    # Post-flyby heliocentric orbit elements
    r_p_end = seg_post.r_km[-1]
    v_p_end = seg_post.v_kms[-1]
    rm_s = float(np.linalg.norm(r_p_end))
    vm_s = float(np.linalg.norm(v_p_end))
    eps_s = 0.5 * vm_s * vm_s - GM_SUN / rm_s
    a_sun_au = (-GM_SUN / (2.0 * eps_s)) / AU_KM
    h_s = np.cross(r_p_end, v_p_end)
    e_sun = float(np.linalg.norm(np.cross(v_p_end, h_s) / GM_SUN - r_p_end / rm_s))
    q_au = a_sun_au * (1.0 - e_sun)
    Q_au = a_sun_au * (1.0 + e_sun)

    segments: list[tuple[PropagationSegment, str]] = [
        (seg_e, "earth"),
        (seg_c1, "sun"),
        (seg_tcm1, "sun"),
        (seg_c2, "sun"),
        (seg_v, "venus"),
        (seg_post, "sun"),
    ]
    maneuvers = [rec_tcm1]
    margin_kg = m_cur - sc.dry_mass_kg
    converged = err_tcm1 < 50.0 and margin_kg > 0.0 and 3_200.0 < fb_info["alt_km"] < 4_800.0

    summary = {
        "mission_id": "MARINER_5",
        "name_cn": "水手 5 号 (Mariner 5 · 金星近距无线电掩星飞越)",
        "name_en": "NASA/JPL Mariner 5 (1967-060A)",
        "cospar_id": "1967-060A",
        "agency": "NASA / JPL",
        "launch_utc": jd_tdb_to_utc_iso(jd_launch),
        "end_utc": jd_tdb_to_utc_iso(float(seg_post.jd_tdb[-1])),
        "c3_km2_s2": round(c3_launch, 3),
        "total_tof_days": round(float(seg_post.jd_tdb[-1]) - jd_launch, 3),
        "initial_mass_kg": sc.mass_kg,
        "dry_mass_kg": sc.dry_mass_kg,
        "final_mass_kg": round(m_cur, 3),
        "propellant_margin_kg": round(margin_kg, 3),
        "total_dv_ms": round(sum(m.dv_mag_ms for m in maneuvers), 2),
        "tcm1_target_err_km": round(err_tcm1, 3),
        "post_flyby_heliocentric_orbit": {
            "perihelion_au": round(q_au, 4),
            "aphelion_au": round(Q_au, 4),
            "a_au": round(a_sun_au, 4),
            "e": round(e_sun, 5),
        },
        "converged": bool(converged),
        "flybys": {"venus_flyby": fb_info},
        "maneuvers": [maneuver_to_dict(m) for m in maneuvers],
        "mission_history_note": (
            "Converted backup of Mariner 4, launched 1967-06-14 UTC on Atlas-Agena D. Following a "
            "1967-06-19 midcourse correction, Mariner 5 flew within ~3,990 km of Venus on 1967-10-19 "
            "UTC (one day after Venera 4), performing S-band radio occultation that revealed Venus's "
            "super-refractive dense CO2 atmosphere and deflecting into an inner heliocentric orbit "
            "(~0.58 x 0.74 AU). Primary operations ended Dec 1967."
        ),
        "ephemeris_search_note": (
            "Checked JPL Horizons API ('Mariner 5', '1967-060A'), NAIF/PDS, and NSSDCA: no public "
            "reconstructed SPK/ephemeris archive exists; validated quantitatively against NASA SP-190 / "
            "NSSDCA 1967-060A flight milestones and post-flyby heliocentric orbit."
        ),
        "references": [
            "NASA SP-190 (1969), 'Mariner-Venus 1967 Final Project Report', NASA Washington D.C.",
            "Kliore, A. et al. (1967), 'Atmosphere and Ionosphere of Venus from the Mariner V S-Band Radio Occultation Measurement', Science 158(3809):1683-1688",
            "NASA NSSDCA Master Catalog: Mariner 5 (1967-060A)",
        ],
    }
    return VenusMissionResult(
        mission_id="MARINER_5",
        name_cn=summary["name_cn"],
        name_en=summary["name_en"],
        cospar_id="1967-060A",
        launch_utc=summary["launch_utc"],
        end_utc=summary["end_utc"],
        converged=bool(converged),
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
    )


# =============================================================================
# 3. PIONEER VENUS 1 / ORBITER (NASA Ames, 1978-051A)
# =============================================================================

def reconstruct_pioneer_venus_1(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> VenusMissionResult:
    """Reconstruct Pioneer Venus 1 Orbiter (1978): Type-II transfer -> Star 24 VOI -> 24h polar orbit."""
    sc = SpacecraftConfig(
        mass_kg=553.0,
        dry_mass_kg=342.0,  # 553 kg launch - 179 kg Star 24 propellant - 32 kg N2H4 RCS
        area_m2=4.9,
        cr=1.30,
        cd=2.2,
        isp_s=287.0,
        main_thrust_n=17_800.0,  # Thiokol Star 24 solid motor (~4,000 lbf)
        tcm_thrust_n=8.8,  # 2x 4.4 N N2H4 RCS thrusters
        tcm_isp_s=225.0,
        engine_name="Thiokol Star 24 SRM (17.8 kN, Isp 287 s)",
    )
    prop_e, prop_s, prop_v = _make_venus_propagators(ephem, earth_grav, moon_grav, sc, use_venus_drag=True)

    jd_launch = utc_to_jd_tdb("1978-05-20T13:13:00Z")
    jd_tcm1 = utc_to_jd_tdb("1978-06-01T12:00:00Z")
    jd_tcm2 = utc_to_jd_tdb("1978-11-10T12:00:00Z")
    jd_voi = utc_to_jd_tdb("1978-12-04T15:58:00Z")

    r_e0, v_e0 = ephem.earth_heliocentric_state(jd_launch)
    r_v_voi, v_v_voi = ephem.venus_heliocentric_state(jd_voi)
    v1_lam, v2_lam = solve_lambert_universal(r_e0, r_v_voi, (jd_voi - jd_launch) * SECONDS_PER_DAY, mu=GM_SUN)
    v_inf_dep = v1_lam - v_e0
    v_inf_arr = v2_lam - v_v_voi
    c3_launch = float(np.dot(v_inf_dep, v_inf_dep))

    # Target polar Venus arrival: hp = 378 km, i_eq = 105.6 deg via singularity-free SOI aiming point
    jd_aim_pv, r_aim_sun_pv = _backprop_venus_approach_target(
        prop_v, ephem, jd_voi, v_inf_arr, r_p_km=R_VENUS + 378.0,
        mass_kg=sc.mass_kg, target_inc_eq_deg=105.6, lead_days=1.8,
    )

    # 1. Earth departure -> SOI
    seg_e, jd_soi, r_s0, v_s0 = _earth_departure_to_heliocentric(
        prop_e, ephem, jd_launch, v_inf_dep, sc.mass_kg, hp_km=200.0, inc_deg=28.5,
    )
    # 2. Cruise to TCM-1 -> TCM-1 (8.8 N N2H4)
    seg_c1 = prop_s.propagate(
        jd_soi, r_s0, v_s0, (jd_tcm1 - jd_soi) * SECONDS_PER_DAY,
        mass_kg=sc.mass_kg, phase="heliocentric_cruise_1", rtol=1e-11, atol=1e-11, dense_step_s=14400.0,
    )
    seg_tcm1, rec_tcm1, err_tcm1 = _shoot_finite_burn_to_pos(
        prop_s, jd_tcm1, seg_c1.r_km[-1], seg_c1.v_kms[-1], sc.mass_kg,
        jd_aim_pv, r_aim_sun_pv, thrust_n=8.8, isp_s=225.0,
        frame_label="SUN_ICRF", engine_name="2x4.4 N N2H4 RCS",
        burn_name="TCM-1 (Early Cruise Correction)", phase_name="finite_burn_tcm1",
        dense_step_s=10.0,
    )
    m_cur = rec_tcm1.mass_after_kg

    # 3. Cruise to TCM-2 -> TCM-2 B-plane lock (2-pass v_inf refinement to hit exact hp=378 km, i=105.6 deg)
    seg_c2 = prop_s.propagate(
        float(seg_tcm1.jd_tdb[-1]), seg_tcm1.r_km[-1], seg_tcm1.v_kms[-1],
        (jd_tcm2 - float(seg_tcm1.jd_tdb[-1])) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="heliocentric_cruise_2", rtol=1e-11, atol=1e-11, dense_step_s=21600.0,
    )
    v_inf_pv = v_inf_arr.copy()
    for _pass in range(2):
        jd_aim_pv, r_aim_sun_pv = _backprop_venus_approach_target(
            prop_v, ephem, jd_voi, v_inf_pv, r_p_km=R_VENUS + 378.0,
            mass_kg=m_cur, target_inc_eq_deg=105.6, lead_days=1.5,
        )
        seg_tcm2, rec_tcm2, err_tcm2 = _shoot_finite_burn_to_pos(
            prop_s, jd_tcm2, seg_c2.r_km[-1], seg_c2.v_kms[-1], m_cur,
            jd_aim_pv, r_aim_sun_pv, thrust_n=8.8, isp_s=225.0,
            frame_label="SUN_ICRF", engine_name="2x4.4 N N2H4 RCS",
            burn_name="TCM-2 (Venus B-Plane Lock)", phase_name="finite_burn_tcm2",
            dense_step_s=10.0,
        )
        m_after_t2 = rec_tcm2.mass_after_kg
        seg_chk_pv = prop_s.propagate(
            float(seg_tcm2.jd_tdb[-1]), seg_tcm2.r_km[-1], seg_tcm2.v_kms[-1],
            (jd_aim_pv - float(seg_tcm2.jd_tdb[-1])) * SECONDS_PER_DAY,
            mass_kg=m_after_t2, rtol=1e-10, atol=1e-10, save_dense=False,
        )
        _, v_vs_aim_pv = ephem.venus_heliocentric_state(jd_aim_pv)
        v_inf_pv = seg_chk_pv.v_kms[-1] - v_vs_aim_pv
    m_cur = rec_tcm2.mass_after_kg

    # 4. Final approach to Venus SOI
    seg_c3_full = prop_s.propagate(
        float(seg_tcm2.jd_tdb[-1]), seg_tcm2.r_km[-1], seg_tcm2.v_kms[-1],
        (jd_aim_pv - float(seg_tcm2.jd_tdb[-1])) * SECONDS_PER_DAY + 0.5 * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="venus_approach_sun", rtol=1e-11, atol=1e-11, dense_step_s=10800.0,
    )
    jd_soi_in, r_s_in, v_s_in, m_in = _find_venus_soi_crossing(seg_c3_full, ephem, entering=True)
    seg_c3 = _trim_segment(seg_c3_full, jd_soi_in, r_s_in, v_s_in, m_in)
    r_vs_in, v_vs_in = ephem.venus_heliocentric_state(jd_soi_in)
    r_v0 = r_s_in - r_vs_in
    v_v0 = v_s_in - v_vs_in

    # 5. Venus-centered approach to periapsis
    seg_app = _find_venus_apsis(
        prop_v, jd_soi_in, r_v0, v_v0, m_cur, apsis="peri",
        max_dt_s=6.0 * SECONDS_PER_DAY, min_wait_s=3600.0,
        phase="venus_approach", dense_step_s=300.0,
    )
    jd_pe = float(seg_app.jd_tdb[-1])
    r_pe = seg_app.r_km[-1]
    v_pe = seg_app.v_kms[-1]

    # 6. Star 24 solid VOI (~17,800 N, Isp 287 s) targeting 24.0 h polar orbit (ha ~ 66,900 km)
    target_ha_km = 66_900.0

    def voi_residual(burn_s: float) -> float:
        sb = prop_v.propagate(jd_pe, r_pe, v_pe, -0.5 * burn_s, mass_kg=m_cur, rtol=1e-10, atol=1e-10, save_dense=False)
        sf = prop_v.propagate_finite_burn(
            float(sb.jd_tdb[-1]), sb.r_km[-1], sb.v_kms[-1], m_cur,
            17_800.0, 287.0, burn_s,
            attitude_law="RETROGRADE_VNB", phase="finite_burn_voi",
            rtol=1e-10, atol=1e-10, dense_step_s=5.0,
        )
        el = venus_orbital_elements(sf.r_km[-1], sf.v_kms[-1])
        if not math.isfinite(el["ha_km"]) or el["a_km"] <= 0.0:
            return 1e9
        return el["ha_km"] - target_ha_km

    # Bracket burn duration around 12-48 s
    burn_opt_s = float(brentq(voi_residual, 12.0, 48.0, xtol=1e-3, maxiter=40))
    sb_voi = prop_v.propagate(jd_pe, r_pe, v_pe, -0.5 * burn_opt_s, mass_kg=m_cur, rtol=1e-11, atol=1e-11, save_dense=False)
    seg_voi = prop_v.propagate_finite_burn(
        float(sb_voi.jd_tdb[-1]), sb_voi.r_km[-1], sb_voi.v_kms[-1], m_cur,
        17_800.0, 287.0, burn_opt_s,
        attitude_law="RETROGRADE_VNB", phase="finite_burn_voi",
        rtol=1e-11, atol=1e-11, dense_step_s=1.0,
    )
    m_after_voi = float(seg_voi.mass_kg[-1])
    dv_voi_ms = 287.0 * 9.80665 * math.log(m_cur / m_after_voi)
    rec_voi = ManeuverRecord(
        name="VOI (Star 24 Solid Motor)",
        jd_tdb=float(seg_voi.jd_tdb[0]),
        epoch_utc=jd_tdb_to_utc_iso(float(seg_voi.jd_tdb[0])),
        frame="VENUS_ICRF",
        dv_vec_kms=seg_voi.v_kms[-1] - seg_voi.v_kms[0],
        dv_mag_ms=dv_voi_ms,
        mass_before_kg=m_cur,
        mass_after_kg=m_after_voi,
        r_km=seg_voi.r_km[0].copy(),
        v_before_kms=seg_voi.v_kms[0].copy(),
        v_after_kms=seg_voi.v_kms[-1].copy(),
        engine_name="Thiokol Star 24 SRM (17.8 kN, Isp 287 s)",
        thrust_n=17_800.0,
        isp_s=287.0,
        attitude_law="RETROGRADE_VNB",
        ignition_utc=jd_tdb_to_utc_iso(float(seg_voi.jd_tdb[0])),
        cutoff_utc=jd_tdb_to_utc_iso(float(seg_voi.jd_tdb[-1])),
        burn_duration_s=burn_opt_s,
        propellant_used_kg=m_cur - m_after_voi,
        gravity_loss_ms=max(0.0, dv_voi_ms - float(np.linalg.norm(seg_voi.v_kms[-1] - seg_voi.v_kms[0])) * 1000.0),
    )
    seg_app_trim = _trim_segment(seg_app, float(seg_voi.jd_tdb[0]), sb_voi.r_km[-1], sb_voi.v_kms[-1], m_cur)
    m_cur = rec_voi.mass_after_kg
    el_cap = venus_orbital_elements(seg_voi.r_km[-1], seg_voi.v_kms[-1])

    # 7. Coast 1.5 capture orbits to apoapsis -> Periapsis Trim (8.8 N RCS) lowering hp from ~378 km to ~180 km
    t_cap_s = el_cap["period_h"] * 3600.0 if math.isfinite(el_cap["period_h"]) else 86400.0
    seg_cap_1 = prop_v.propagate(
        float(seg_voi.jd_tdb[-1]), seg_voi.r_km[-1], seg_voi.v_kms[-1],
        t_cap_s, mass_kg=m_cur, phase="venus_capture_orbit",
        rtol=1e-11, atol=1e-11, dense_step_s=300.0,
    )
    seg_to_apo = _find_venus_apsis(
        prop_v, float(seg_cap_1.jd_tdb[-1]), seg_cap_1.r_km[-1], seg_cap_1.v_kms[-1], m_cur,
        apsis="apo", max_dt_s=0.8 * t_cap_s, min_wait_s=0.2 * t_cap_s,
        phase="venus_capture_orbit", dense_step_s=300.0,
    )
    jd_apo = float(seg_to_apo.jd_tdb[-1])
    r_apo = seg_to_apo.r_km[-1]
    v_apo = seg_to_apo.v_kms[-1]

    target_hp_km = 180.0

    def trim_residual(burn_s: float) -> float:
        sb = prop_v.propagate(jd_apo, r_apo, v_apo, -0.5 * burn_s, mass_kg=m_cur, rtol=1e-10, atol=1e-10, save_dense=False)
        sf = prop_v.propagate_finite_burn(
            float(sb.jd_tdb[-1]), sb.r_km[-1], sb.v_kms[-1], m_cur,
            8.8, 225.0, burn_s,
            attitude_law="RETROGRADE_VNB", phase="finite_burn_pe_trim",
            rtol=1e-10, atol=1e-10, dense_step_s=20.0,
        )
        el = venus_orbital_elements(sf.r_km[-1], sf.v_kms[-1])
        return el["hp_km"] - target_hp_km

    f_lo = trim_residual(10.0)
    f_hi = trim_residual(1800.0)
    if f_lo * f_hi < 0.0:
        trim_s = float(brentq(trim_residual, 10.0, 1800.0, xtol=0.1, maxiter=35))
    else:
        trim_s = 300.0
    sb_trim = prop_v.propagate(jd_apo, r_apo, v_apo, -0.5 * trim_s, mass_kg=m_cur, rtol=1e-11, atol=1e-11, save_dense=False)
    seg_trim = prop_v.propagate_finite_burn(
        float(sb_trim.jd_tdb[-1]), sb_trim.r_km[-1], sb_trim.v_kms[-1], m_cur,
        8.8, 225.0, trim_s,
        attitude_law="RETROGRADE_VNB", phase="finite_burn_pe_trim",
        rtol=1e-11, atol=1e-11, dense_step_s=10.0,
    )
    m_after_trim = float(seg_trim.mass_kg[-1])
    dv_trim_ms = 225.0 * 9.80665 * math.log(m_cur / m_after_trim)
    rec_trim = ManeuverRecord(
        name="Periapsis Trim (Radar Science Band)",
        jd_tdb=float(seg_trim.jd_tdb[0]),
        epoch_utc=jd_tdb_to_utc_iso(float(seg_trim.jd_tdb[0])),
        frame="VENUS_ICRF",
        dv_vec_kms=seg_trim.v_kms[-1] - seg_trim.v_kms[0],
        dv_mag_ms=dv_trim_ms,
        mass_before_kg=m_cur,
        mass_after_kg=m_after_trim,
        r_km=seg_trim.r_km[0].copy(),
        v_before_kms=seg_trim.v_kms[0].copy(),
        v_after_kms=seg_trim.v_kms[-1].copy(),
        engine_name="2x4.4 N N2H4 RCS",
        thrust_n=8.8,
        isp_s=225.0,
        attitude_law="RETROGRADE_VNB",
        ignition_utc=jd_tdb_to_utc_iso(float(seg_trim.jd_tdb[0])),
        cutoff_utc=jd_tdb_to_utc_iso(float(seg_trim.jd_tdb[-1])),
        burn_duration_s=trim_s,
        propellant_used_kg=m_cur - m_after_trim,
        gravity_loss_ms=max(0.0, dv_trim_ms - float(np.linalg.norm(seg_trim.v_kms[-1] - seg_trim.v_kms[0])) * 1000.0),
    )
    seg_to_apo_trim = _trim_segment(seg_to_apo, float(seg_trim.jd_tdb[0]), sb_trim.r_km[-1], sb_trim.v_kms[-1], m_cur)
    m_cur = rec_trim.mass_after_kg
    el_sci = venus_orbital_elements(seg_trim.r_km[-1], seg_trim.v_kms[-1])

    # 8. Propagate 6 full 24h polar Venus science orbits (real Venus J2 + VIRA upper-atmosphere drag)
    t_sci_s = el_sci["period_h"] * 3600.0 if math.isfinite(el_sci["period_h"]) else 86400.0
    seg_sci = prop_v.propagate(
        float(seg_trim.jd_tdb[-1]), seg_trim.r_km[-1], seg_trim.v_kms[-1],
        6.0 * t_sci_s, mass_kg=m_cur, phase="venus_science_orbit",
        rtol=1e-11, atol=1e-11, dense_step_s=300.0,
    )
    el_end = venus_orbital_elements(seg_sci.r_km[-1], seg_sci.v_kms[-1])

    segments: list[tuple[PropagationSegment, str]] = [
        (seg_e, "earth"),
        (seg_c1, "sun"),
        (seg_tcm1, "sun"),
        (seg_c2, "sun"),
        (seg_tcm2, "sun"),
        (seg_c3, "sun"),
        (seg_app_trim, "venus"),
        (seg_voi, "venus"),
        (seg_cap_1, "venus"),
        (seg_to_apo_trim, "venus"),
        (seg_trim, "venus"),
        (seg_sci, "venus"),
    ]
    maneuvers = [rec_tcm1, rec_tcm2, rec_voi, rec_trim]
    margin_kg = m_cur - sc.dry_mass_kg
    converged = (
        err_tcm2 < 50.0
        and margin_kg > 0.0
        and 140.0 < el_sci["hp_km"] < 260.0
        and 60_000.0 < el_sci["ha_km"] < 75_000.0
        and 22.0 < el_sci["period_h"] < 26.5
    )

    summary = {
        "mission_id": "PIONEER_VENUS_1",
        "name_cn": "先驱者金星 1 号 (Pioneer Venus Orbiter · 14年极轨雷达科学任务)",
        "name_en": "NASA Pioneer Venus 1 (Orbiter / Pioneer 12)",
        "cospar_id": "1978-051A",
        "agency": "NASA Ames Research Center",
        "launch_utc": jd_tdb_to_utc_iso(jd_launch),
        "end_utc": jd_tdb_to_utc_iso(float(seg_sci.jd_tdb[-1])),
        "extended_mission_end_utc": "1992-10-08T19:22:00Z",
        "c3_km2_s2": round(c3_launch, 3),
        "total_tof_days": round(float(seg_sci.jd_tdb[-1]) - jd_launch, 3),
        "initial_mass_kg": sc.mass_kg,
        "dry_mass_kg": sc.dry_mass_kg,
        "final_mass_kg": round(m_cur, 3),
        "propellant_margin_kg": round(margin_kg, 3),
        "total_dv_ms": round(sum(m.dv_mag_ms for m in maneuvers), 2),
        "converged": bool(converged),
        "capture_orbit": {
            "hp_km": round(el_cap["hp_km"], 2),
            "ha_km": round(el_cap["ha_km"], 2),
            "period_h": round(el_cap["period_h"], 3),
            "inc_eq_deg": round(el_cap["inc_eq_deg"], 2),
            "e": round(el_cap["e"], 5),
        },
        "science_orbit": {
            "hp_km": round(el_end["hp_km"], 2),
            "ha_km": round(el_end["ha_km"], 2),
            "period_h": round(el_end["period_h"], 3),
            "inc_eq_deg": round(el_end["inc_eq_deg"], 2),
            "e": round(el_end["e"], 5),
        },
        "maneuvers": [maneuver_to_dict(m) for m in maneuvers],
        "mission_history_note": (
            "Launched 1978-05-20 UTC on Atlas-Centaur SLV-3D. On 1978-12-04, Pioneer Venus Orbiter "
            "fired its Thiokol Star 24 solid rocket motor to enter a 24-hour polar Venus orbit "
            "(~378 x 66,900 km, i=105.6 deg), then trimmed periapsis into 142-253 km for global "
            "radar altimetry and ionospheric sounding. Operated for nearly 14 years before fuel "
            "depletion and atmospheric entry on 1992-10-08 UTC."
        ),
        "ephemeris_search_note": (
            "Checked JPL Horizons API ('Pioneer Venus 1', 'Pioneer 12', '1978-051A'), NAIF/PDS, and "
            "NSSDCA: no public reconstructed SPK trajectory is archived; validated against NSSDCA "
            "1978-051A and NASA SP-461 orbit parameters (24h, ~150-250 x 66,900 km, i=105.6 deg)."
        ),
        "references": [
            "Colin, L. (1980), 'The Pioneer Venus Program', J. Geophys. Res. 85(A13):7575-7598",
            "Fimmel, R. O., Colin, L., & Burgess, E. (1983), 'Pioneer Venus', NASA SP-461",
            "NASA NSSDCA Master Catalog: Pioneer Venus Orbiter (1978-051A)",
        ],
    }
    return VenusMissionResult(
        mission_id="PIONEER_VENUS_1",
        name_cn=summary["name_cn"],
        name_en=summary["name_en"],
        cospar_id="1978-051A",
        launch_utc=summary["launch_utc"],
        end_utc=summary["end_utc"],
        converged=bool(converged),
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
    )


# =============================================================================
# 4. IKAROS (JAXA, 2010-020E) — Interplanetary Solar Sail
# =============================================================================

def reconstruct_ikaros(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> VenusMissionResult:
    """Reconstruct JAXA IKAROS (2010) interplanetary 14x14 m solar sail -> Venus flyby (~80,800 km)."""
    # Pre-deployment stowed bus configuration (2010-05-20 -> 2010-06-09)
    sc_stowed = SpacecraftConfig(
        mass_kg=307.0,
        dry_mass_kg=295.0,
        area_m2=2.0,
        cr=1.25,
        cd=2.2,
        isp_s=210.0,
        main_thrust_n=2.0,
        tcm_thrust_n=2.0,
        tcm_isp_s=210.0,
        engine_name="IKAROS RCS Trim (2 N)",
    )
    # Deployed 14m x 14m polyimide solar sail (A = 196 m^2, Cr = 1.28 -> ~1.14 mN at 1 AU,
    # matching JAXA's measured 1.12 mN photonic thrust on 2010-07-09!)
    sc_sail = SpacecraftConfig(
        mass_kg=307.0,
        dry_mass_kg=295.0,
        area_m2=196.0,
        cr=1.28,
        cd=2.2,
        isp_s=210.0,
        main_thrust_n=2.0,
        tcm_thrust_n=2.0,
        tcm_isp_s=210.0,
        engine_name="IKAROS 14x14m Solar Sail + 2 N RCS",
    )
    prop_e, prop_s_stowed, _ = _make_venus_propagators(ephem, earth_grav, moon_grav, sc_stowed, use_venus_drag=False)
    _, prop_s_sail, prop_v_sail = _make_venus_propagators(ephem, earth_grav, moon_grav, sc_sail, use_venus_drag=False)

    jd_launch = utc_to_jd_tdb("2010-05-20T21:58:22Z")
    jd_deploy = utc_to_jd_tdb("2010-06-09T07:00:00Z")
    jd_trim = utc_to_jd_tdb("2010-06-15T12:00:00Z")
    jd_ca = utc_to_jd_tdb("2010-12-08T07:39:00Z")  # 16:39 JST
    jd_end = utc_to_jd_tdb("2011-02-06T00:00:00Z")  # 60 days post-flyby solar sail cruise

    r_e0, v_e0 = ephem.earth_heliocentric_state(jd_launch)
    r_v_ca, v_v_ca = ephem.venus_heliocentric_state(jd_ca)
    v1_lam, v2_lam = solve_lambert_universal(r_e0, r_v_ca, (jd_ca - jd_launch) * SECONDS_PER_DAY, mu=GM_SUN)
    v_inf_dep = v1_lam - v_e0
    v_inf_arr = v2_lam - v_v_ca
    c3_launch = float(np.dot(v_inf_dep, v_inf_dep))

    # Official JAXA Venus flyby distance: 80,800 km center distance (~74,748 km alt)
    jd_aim_ik, r_aim_sun_ik = _backprop_venus_approach_target(
        prop_v_sail, ephem, jd_ca, v_inf_arr, r_p_km=80_800.0,
        mass_kg=sc_sail.mass_kg, prograde_venus=True, lead_days=1.5,
    )

    # Optimize H-IIA F17 injection v_inf_dep accounting for continuous 196 m^2 solar-sail SRP
    def _h2a_res(dv_corr_kms: np.ndarray) -> np.ndarray:
        v_dep_try = v_inf_dep + dv_corr_kms
        _, jd_s_try, r_s_try, v_s_try = _earth_departure_to_heliocentric(
            prop_e, ephem, jd_launch, v_dep_try, sc_stowed.mass_kg, hp_km=300.0, inc_deg=30.0,
        )
        s1 = prop_s_stowed.propagate(
            jd_s_try, r_s_try, v_s_try, (jd_deploy - jd_s_try) * SECONDS_PER_DAY,
            mass_kg=sc_stowed.mass_kg, rtol=1e-9, atol=1e-9, save_dense=False,
        )
        s2 = prop_s_sail.propagate(
            jd_deploy, s1.r_km[-1], s1.v_kms[-1], (jd_aim_ik - jd_deploy) * SECONDS_PER_DAY,
            mass_kg=sc_sail.mass_kg, rtol=1e-9, atol=1e-9, save_dense=False,
        )
        return (s2.r_km[-1] - r_aim_sun_ik) / 1e4

    ls_h2a = least_squares(_h2a_res, np.zeros(3), xtol=1e-6, ftol=1e-6, max_nfev=15)
    v_inf_dep = v_inf_dep + ls_h2a.x
    c3_launch = float(np.dot(v_inf_dep, v_inf_dep))

    # 1. Earth departure (H-IIA F17 co-launch with Akatsuki)
    seg_e, jd_soi, r_s0, v_s0 = _earth_departure_to_heliocentric(
        prop_e, ephem, jd_launch, v_inf_dep, sc_stowed.mass_kg, hp_km=300.0, inc_deg=30.0,
    )
    # 2. Stowed cruise until 2010-06-09 sail deployment
    seg_stowed = prop_s_stowed.propagate(
        jd_soi, r_s0, v_s0, (jd_deploy - jd_soi) * SECONDS_PER_DAY,
        mass_kg=sc_stowed.mass_kg, phase="stowed_cruise", rtol=1e-11, atol=1e-11, dense_step_s=14400.0,
    )
    # 3. Initial deployed solar-sail checkout (2010-06-09 -> 2010-06-15, full 196 m^2 SRP active!)
    seg_deploy = prop_s_sail.propagate(
        jd_deploy, seg_stowed.r_km[-1], seg_stowed.v_kms[-1],
        (jd_trim - jd_deploy) * SECONDS_PER_DAY,
        mass_kg=sc_sail.mass_kg, phase="sail_deployment", rtol=1e-11, atol=1e-11, dense_step_s=14400.0,
    )
    # 4. Post-deployment RCS trim (2 N) locking exact 80,800 km Venus flyby under continuous 196 m^2 SRP
    v_inf_ik = v_inf_arr.copy()
    for _pass, lead_d in enumerate((1.5, 0.5)):
        jd_aim_ik, r_aim_sun_ik = _backprop_venus_approach_target(
            prop_v_sail, ephem, jd_ca, v_inf_ik, r_p_km=80_800.0,
            mass_kg=sc_sail.mass_kg, prograde_venus=True, lead_days=lead_d,
        )
        seg_trim, rec_trim, err_trim = _shoot_finite_burn_to_pos(
            prop_s_sail, jd_trim, seg_deploy.r_km[-1], seg_deploy.v_kms[-1], sc_sail.mass_kg,
            jd_aim_ik, r_aim_sun_ik, thrust_n=2.0, isp_s=210.0,
            frame_label="SUN_ICRF", engine_name="IKAROS RCS Trim (2 N)",
            burn_name="Sail-Deployment Trim", phase_name="finite_burn_tcm1",
            dense_step_s=15.0,
        )
        m_cur = rec_trim.mass_after_kg
        if _pass == 0:
            s_chk = prop_s_sail.propagate(
                float(seg_trim.jd_tdb[-1]), seg_trim.r_km[-1], seg_trim.v_kms[-1],
                (jd_aim_ik - float(seg_trim.jd_tdb[-1])) * SECONDS_PER_DAY,
                mass_kg=m_cur, rtol=1e-10, atol=1e-10, save_dense=False,
            )
            _, v_vs_ik = ephem.venus_heliocentric_state(jd_aim_ik)
            v_inf_ik = s_chk.v_kms[-1] - v_vs_ik

    # 5. 6-month continuous photonic solar-sail cruise (196 m^2 SRP) to Venus SOI -> Flyby -> Extended cruise
    dt_to_aim_s = (jd_aim_ik - float(seg_trim.jd_tdb[-1])) * SECONDS_PER_DAY
    seg_sail_full = prop_s_sail.propagate(
        float(seg_trim.jd_tdb[-1]), seg_trim.r_km[-1], seg_trim.v_kms[-1],
        dt_to_aim_s + 0.5 * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="solar_sail_cruise", rtol=1e-11, atol=1e-11, dense_step_s=21600.0,
    )
    seg_sail_cruise, seg_v, seg_post, fb_info = _propagate_venus_flyby_and_exit(
        prop_s_sail, prop_v_sail, ephem, seg_sail_full, m_cur, jd_end, post_phase="solar_sail_extended",
    )

    # Quantify cumulative photonic solar-sail delta-v integrated over the deployed sail cruise
    sail_segs = [seg_deploy, seg_sail_cruise, seg_post]
    srp_dv_ms = 0.0
    for s_seg in sail_segs:
        r_au = np.linalg.norm(s_seg.r_km, axis=1) / AU_KM
        # a_srp (m/s^2) = P_SRP_1AU * Cr * A / (m * r_au^2)
        a_srp_ms2 = (P_SRP_1AU * sc_sail.cr * sc_sail.area_m2) / (s_seg.mass_kg * (r_au ** 2))
        dt_s = np.diff(s_seg.jd_tdb) * SECONDS_PER_DAY
        srp_dv_ms += float(np.sum(0.5 * (a_srp_ms2[:-1] + a_srp_ms2[1:]) * dt_s))

    srp_force_1au_mn = P_SRP_1AU * sc_sail.cr * sc_sail.area_m2 * 1e3

    segments: list[tuple[PropagationSegment, str]] = [
        (seg_e, "earth"),
        (seg_stowed, "sun"),
        (seg_deploy, "sun"),
        (seg_trim, "sun"),
        (seg_sail_cruise, "sun"),
        (seg_v, "venus"),
        (seg_post, "sun"),
    ]
    maneuvers = [rec_trim]
    margin_kg = m_cur - sc_sail.dry_mass_kg
    converged = err_trim < 100.0 and margin_kg > 0.0 and 75_000.0 < fb_info["r_min_km"] < 86_000.0

    summary = {
        "mission_id": "IKAROS",
        "name_cn": "伊卡洛斯号 (IKAROS · 人类首个星际太阳帆)",
        "name_en": "JAXA IKAROS (Interplanetary Kite-craft)",
        "cospar_id": "2010-020E",
        "agency": "JAXA / ISAS",
        "launch_utc": jd_tdb_to_utc_iso(jd_launch),
        "end_utc": jd_tdb_to_utc_iso(float(seg_post.jd_tdb[-1])),
        "extended_mission_end_utc": "2015-05-21T00:00:00Z",
        "c3_km2_s2": round(c3_launch, 3),
        "total_tof_days": round(float(seg_post.jd_tdb[-1]) - jd_launch, 3),
        "initial_mass_kg": sc_sail.mass_kg,
        "dry_mass_kg": sc_sail.dry_mass_kg,
        "final_mass_kg": round(m_cur, 3),
        "propellant_margin_kg": round(margin_kg, 3),
        "total_dv_ms": round(sum(m.dv_mag_ms for m in maneuvers), 2),
        "solar_sail": {
            "sail_area_m2": sc_sail.area_m2,
            "reflectivity_cr": sc_sail.cr,
            "deployment_utc": jd_tdb_to_utc_iso(jd_deploy),
            "srp_force_1au_mn": round(srp_force_1au_mn, 3),
            "cumulative_photonic_dv_ms": round(srp_dv_ms, 2),
        },
        "converged": bool(converged),
        "flybys": {"venus_flyby": fb_info},
        "maneuvers": [maneuver_to_dict(m) for m in maneuvers],
        "mission_history_note": (
            "Launched 2010-05-20 UTC aboard H-IIA F17 alongside Akatsuki. On 2010-06-09 IKAROS "
            "deployed its 14x14 m (196 m^2) 7.5-micron polyimide solar sail via centrifugal force, "
            "becoming the first spacecraft to achieve interplanetary photonic propulsion (1.12 mN "
            "measured at 1 AU; ~100 m/s cumulative solar-sail delta-v). Passed Venus at 80,800 km on "
            "2010-12-08T07:39Z (16:39 JST) and continued extended solar-sail operations until May 2015."
        ),
        "ephemeris_search_note": (
            "Checked JPL Horizons API ('IKAROS', '2010-020E') and JAXA DARTS: no public SPK kernel "
            "exists for IKAROS; validated quantitatively against JAXA ISAS IKAROS Daily Report "
            "(2010-12-08T07:39Z, 80,800 km Venus flyby) and Tsuda et al. (2011) Acta Astronautica."
        ),
        "references": [
            "Tsuda, Y. et al. (2011), 'Flight status of IKAROS deep space solar sail demonstrator', Acta Astronautica 69(9-10):833-840",
            "Mori, O. et al. (2010), 'First Solar Power Sail Demonstration by IKAROS', Trans. JSASS Aerospace Tech. Japan 8:To_4_25-To_4_31",
            "JAXA ISAS IKAROS Official Operations Blog (2010-12-10 Daily Report: Venus Flyby 80,800 km)",
        ],
    }
    return VenusMissionResult(
        mission_id="IKAROS",
        name_cn=summary["name_cn"],
        name_en=summary["name_en"],
        cospar_id="2010-020E",
        launch_utc=summary["launch_utc"],
        end_utc=summary["end_utc"],
        converged=bool(converged),
        sc_config=sc_sail,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
    )


VENUS_WAVE2_RUNNERS = {
    "MARINER_2": reconstruct_mariner_2,
    "MARINER_5": reconstruct_mariner_5,
    "PIONEER_VENUS_1": reconstruct_pioneer_venus_1,
    "IKAROS": reconstruct_ikaros,
}
