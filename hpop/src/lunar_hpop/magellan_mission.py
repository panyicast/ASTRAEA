"""NASA/JPL Magellan (1989-033B) full-lifecycle HPOP trajectory reconstruction.

Profile (STS-30 / IUS -> Venus 1.5-rev Type IV -> Star 48B VOI -> Mapping -> Aerobraking -> Gravity Science):
  1. Earth hyperbolic departure (STS-30 / IUS, 1989-05-04T18:47:00Z, C3 ~ 12.1 km^2/s^2)
  2. 463-day 1.5-rev Type IV heliocentric transfer (M=1 multi-rev Lambert + N-body shooting)
  3. TCM-1 (1989-05-21), TCM-2 (1990-03-13), TCM-3 (1990-07-25) 7D finite-burn corrections
  4. Venus SOI handoff -> 1990-08-10 Star 48B 7D finite-burn VOI (~84 s, ~2,700 m/s)
     + 132 kg SRM burnout casing jettison into ~294 x 8,467 km 3.26h polar orbit (i ~ 85.5 deg)
  5. 6 initial radar-mapping orbits (dense_step_s=120 s)
  6. Periapsis-lowering burn at apoapsis into ~140 km Venus upper atmosphere
  7. Zero-propellant condensed Venus aerobraking spiral (730 real orbits, May 25 - Aug 3, 1993,
     ~1,220 m/s saved, dm/dt = 0) lowering apoapsis from ~8,467 km to ~541 km
  8. Periapsis-raise exit burn at apoapsis into ~197 x 541 km gravity-mapping orbit (T ~ 94 min)
  9. 8 circularized Venus gravity-mapping science orbits (dense_step_s=90 s, real Venus drag + J2)

Authoritative references:
  - NASA/JPL Magellan Flight Report & Press Kit (1989-1994), COSPAR 1989-033B
  - Lyons, D. T. et al. (1995), "Aerobraking Magellan", J. Spacecraft and Rockets 32(3), 473-478
  - Saunder, R. S. et al. (1992), "Magellan Mission Summary", J. Geophys. Res. 97(E8), 13067-13090
  - Konopliv, A. S. et al. (1999), "Venus Gravity: 180th Degree and Order Model", Icarus 139(1), 3-18
"""

from __future__ import annotations

from dataclasses import dataclass
import math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares

from .constants import (
    AU_KM,
    G0_KM_S2,
    GM_EARTH,
    GM_SUN,
    GM_VENUS,
    R_VENUS,
    SECONDS_PER_DAY,
    VENUS_SOI_APPROX_KM,
)
from .elements import rv_to_coe
from .ephemeris import DE440Ephemeris
from .forces import ForceModelConfig, HPOPForceModel, SpacecraftConfig
from .gravity import SphericalHarmonicsGravity
from .interplanetary import _stumpff_c, _stumpff_s, build_earth_hyperbolic_departure_state
from .propagator import (
    HPOPPropagator,
    ManeuverRecord,
    PropagationSegment,
    trim_segment_before_epoch,
)
from .time_frames import jd_tdb_to_utc_iso, utc_to_jd_tdb


@dataclass
class InnerPlanetMissionResult:
    mission_id: str
    name_cn: str
    name_en: str
    target_body: str
    sc_config: SpacecraftConfig
    segments: list[tuple[PropagationSegment, str]]
    maneuvers: list[ManeuverRecord]
    summary: dict


def _solve_lambert_multirev(
    r1: np.ndarray,
    r2: np.ndarray,
    tof_s: float,
    mu: float = GM_SUN,
    n_rev: int = 1,
    prograde: bool = True,
    high_energy_branch: bool = True,
) -> tuple[np.ndarray, np.ndarray]:
    """Solve M-revolution universal-variable Lambert problem (M >= 1) via bracketed bisection.

    For n_rev >= 1, z = psi^2 lies in ((2*M*pi)^2, (2*(M+1)*pi)^2).
    TOF(z) is U-shaped with a unique minimum t_min(M) inside this interval:
      - high_energy_branch=False -> left branch (z < z_min, longer semi-major axis? No: lower z, shorter path / Type III)
      - high_energy_branch=True  -> right branch (z > z_min, Type IV high-angle branch)
    """
    r1 = np.asarray(r1, dtype=float)
    r2 = np.asarray(r2, dtype=float)
    r1_mag = float(np.linalg.norm(r1))
    r2_mag = float(np.linalg.norm(r2))
    cross_z = float(r1[0] * r2[1] - r1[1] * r2[0])
    cos_dnu = max(-1.0, min(1.0, float(np.dot(r1, r2)) / (r1_mag * r2_mag)))
    if prograde:
        dnu = math.acos(cos_dnu) if cross_z >= 0.0 else 2.0 * math.pi - math.acos(cos_dnu)
    else:
        dnu = 2.0 * math.pi - math.acos(cos_dnu) if cross_z >= 0.0 else math.acos(cos_dnu)

    denom = 1.0 - cos_dnu
    if abs(denom) < 1e-12:
        raise ValueError("Multi-rev Lambert transfer angle is singular (0 or 2*pi)")
    A = math.sin(dnu) * math.sqrt(r1_mag * r2_mag / denom)
    if abs(A) < 1e-12:
        raise ValueError("Multi-rev Lambert parameter A is singular (pi)")

    def tof_of_z(z: float) -> tuple[float, float, float, float]:
        C = _stumpff_c(z)
        S = _stumpff_s(z)
        if C <= 1e-15:
            return float("inf"), -1.0, C, S
        y = r1_mag + r2_mag + A * (z * S - 1.0) / math.sqrt(C)
        if y <= 0.0:
            return float("inf"), y, C, S
        chi = math.sqrt(y / C)
        t = (chi * chi * chi * S + A * math.sqrt(y)) / math.sqrt(mu)
        return t, y, C, S

    z_lo_bound = (2.0 * n_rev * math.pi) ** 2 + 1e-5
    z_hi_bound = (2.0 * (n_rev + 1) * math.pi) ** 2 - 1e-5

    # Coarse scan to locate valid domain & minimum TOF
    grid = np.linspace(z_lo_bound, z_hi_bound, 400)
    ts = np.array([tof_of_z(float(z))[0] for z in grid])
    valid_idx = np.where(np.isfinite(ts))[0]
    if len(valid_idx) < 5:
        raise RuntimeError(f"No valid universal-variable region for M={n_rev} Lambert")

    # Golden-section search around minimum on valid region
    i_min = int(valid_idx[int(np.argmin(ts[valid_idx]))])
    a_min = float(grid[max(valid_idx[0], i_min - 2)])
    b_min = float(grid[min(valid_idx[-1], i_min + 2)])
    phi = 0.5 * (math.sqrt(5.0) - 1.0)
    c_m = b_min - phi * (b_min - a_min)
    d_m = a_min + phi * (b_min - a_min)
    fc = tof_of_z(c_m)[0]
    fd = tof_of_z(d_m)[0]
    for _ in range(50):
        if fc < fd:
            b_min, d_m, fd = d_m, c_m, fc
            c_m = b_min - phi * (b_min - a_min)
            fc = tof_of_z(c_m)[0]
        else:
            a_min, c_m, fc = c_m, d_m, fd
            d_m = a_min + phi * (b_min - a_min)
            fd = tof_of_z(d_m)[0]
    z_min = 0.5 * (a_min + b_min)
    t_min = tof_of_z(z_min)[0]

    if tof_s < t_min:
        raise RuntimeError(f"Requested TOF {tof_s/SECONDS_PER_DAY:.2f} d < M={n_rev} min TOF {t_min/SECONDS_PER_DAY:.2f} d")

    if high_energy_branch:
        lo, hi = z_min, float(grid[valid_idx[-1]])
        # Push hi close to upper asymptote where TOF -> inf
        while tof_of_z(hi)[0] < tof_s and hi < z_hi_bound:
            hi = 0.5 * (hi + z_hi_bound)
        # Bisect where tof increases with z
        for _ in range(90):
            mid = 0.5 * (lo + hi)
            tm = tof_of_z(mid)[0]
            if not math.isfinite(tm) or tm >= tof_s:
                hi = mid
            else:
                lo = mid
            if abs(tm - tof_s) < 1e-4 or abs(hi - lo) < 1e-12:
                break
        z = 0.5 * (lo + hi)
    else:
        lo, hi = float(grid[valid_idx[0]]), z_min
        while tof_of_z(lo)[0] < tof_s and lo > z_lo_bound:
            lo = 0.5 * (lo + z_lo_bound)
        # Bisect where tof decreases with z
        for _ in range(90):
            mid = 0.5 * (lo + hi)
            tm = tof_of_z(mid)[0]
            if not math.isfinite(tm) or tm >= tof_s:
                lo = mid
            else:
                hi = mid
            if abs(tm - tof_s) < 1e-4 or abs(hi - lo) < 1e-12:
                break
        z = 0.5 * (lo + hi)

    _, y, C, S = tof_of_z(z)
    f = 1.0 - y / r1_mag
    g = A * math.sqrt(y / mu)
    g_dot = 1.0 - y / r2_mag
    v1 = (r2 - f * r1) / g
    v2 = (g_dot * r2 - r1) / g
    return v1, v2


def _make_venus_propagators(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
    sc: SpacecraftConfig,
    use_venus_drag: bool = False,
) -> tuple[HPOPPropagator, HPOPPropagator, HPOPPropagator]:
    """Return (earth_prop, sun_prop, venus_prop) sharing the same spacecraft config."""
    cfg_e = ForceModelConfig(
        central_body="earth",
        earth_degree=8,
        moon_degree=4,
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
        use_drag=False,
        use_relativity=True,
        adaptive_harmonics=False,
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
    prop_e = HPOPPropagator(HPOPForceModel(ephem, earth_grav, moon_grav, sc, cfg_e))
    prop_s = HPOPPropagator(HPOPForceModel(ephem, earth_grav, moon_grav, sc, cfg_s))
    prop_v = HPOPPropagator(HPOPForceModel(ephem, earth_grav, moon_grav, sc, cfg_v))
    return prop_e, prop_s, prop_v


def _find_next_venus_apsis(
    prop_v: HPOPPropagator,
    jd0: float,
    r0: np.ndarray,
    v0: np.ndarray,
    mass_kg: float,
    apsis: str = "peri",
    max_dt_s: float = 4.0 * SECONDS_PER_DAY,
    min_wait_s: float = 120.0,
    phase: str = "venus_orbit",
    dense_step_s: float = 120.0,
    rtol: float = 1e-11,
    atol: float = 1e-11,
) -> PropagationSegment:
    """Propagate in VCI until the next periapsis (rdotv: - -> +) or apoapsis (+ -> -)."""
    direction = 1.0 if apsis.lower().startswith("p") else -1.0

    def ev(t_s: float, y: np.ndarray) -> float:
        return float(np.dot(y[:3], y[3:6]))

    ev.terminal = True
    ev.direction = direction

    wait_s = min(max(0.0, min_wait_s), max_dt_s)
    if wait_s > 0.0 and wait_s < max_dt_s:
        seg_wait = prop_v.propagate(
            jd0, r0, v0, wait_s, mass_kg=mass_kg,
            phase=phase, rtol=rtol, atol=atol, dense_step_s=dense_step_s,
        )
        seg_rem = prop_v.propagate(
            seg_wait.final_jd, seg_wait.final_r, seg_wait.final_v, max_dt_s - wait_s,
            mass_kg=seg_wait.final_mass, phase=phase, rtol=rtol, atol=atol,
            dense_step_s=dense_step_s, events=[ev],
        )
        return PropagationSegment(
            phase=phase,
            jd_tdb=np.concatenate([seg_wait.jd_tdb, seg_rem.jd_tdb[1:]]),
            r_km=np.vstack([seg_wait.r_km, seg_rem.r_km[1:]]),
            v_kms=np.vstack([seg_wait.v_kms, seg_rem.v_kms[1:]]),
            mass_kg=np.concatenate([seg_wait.mass_kg, seg_rem.mass_kg[1:]]),
            t_events=seg_rem.t_events,
            y_events=seg_rem.y_events,
        )
    return prop_v.propagate(
        jd0, r0, v0, max_dt_s, mass_kg=mass_kg,
        phase=phase, rtol=rtol, atol=atol, dense_step_s=dense_step_s,
        events=[ev],
    )


def _solve_heliocentric_dsm_to_venus(
    prop_s: HPOPPropagator,
    jd_burn: float,
    r_burn: np.ndarray,
    v_burn: np.ndarray,
    jd_arr_nom: float,
    target_hp_km: float = 294.0,
    target_inc_deg: float = 85.5,
    mass_kg: float = 3445.0,
) -> tuple[np.ndarray, float]:
    """Solve heliocentric impulsive DV vector targeting Venus arrival at (hp, inc) near jd_arr_nom.

    Uses multi-rev Lambert warm start (automatically picking M=0 for <190 d or M=1 for >250 d)
    followed by N-body least-squares shooting on position, then B-plane periapsis & inclination.
    """
    ephem = prop_s.fm.ephem
    tof_s = (jd_arr_nom - jd_burn) * SECONDS_PER_DAY
    r_ven_nom, v_ven_nom = ephem.venus_heliocentric_state(jd_arr_nom)

    # Choose warm-start initial velocity (M=1 for >250 d, M=0 otherwise)
    if tof_s > 250.0 * SECONDS_PER_DAY:
        candidates = []
        for high_e in (False, True):
            try:
                v1, v2 = _solve_lambert_multirev(
                    r_burn, r_ven_nom, tof_s, GM_SUN, n_rev=1, prograde=True, high_energy_branch=high_e
                )
                candidates.append((v1 - v_burn, v2))
            except Exception:
                pass
        if candidates:
            dv0, v2_lam = min(candidates, key=lambda pair: float(np.linalg.norm(pair[0])))
        else:
            dv0, v2_lam = np.zeros(3), v_ven_nom.copy()
    else:
        from .interplanetary import solve_lambert_universal
        v1, v2_lam = solve_lambert_universal(r_burn, r_ven_nom, tof_s, GM_SUN, prograde=True)
        dv0 = v1 - v_burn

    v_inf_est = v2_lam - v_ven_nom
    v_inf_mag = max(0.5, float(np.linalg.norm(v_inf_est)))
    v_inf_hat = v_inf_est / v_inf_mag
    b_pro = np.cross(v_inf_hat, np.array([0.0, 0.0, 1.0]))
    b_pro_n = float(np.linalg.norm(b_pro))
    if b_pro_n < 1e-6:
        b_pro = np.cross(v_inf_hat, np.array([0.0, 1.0, 0.0]))
        b_pro_n = float(np.linalg.norm(b_pro))
    b_pro = b_pro / b_pro_n
    b_pol = np.cross(v_inf_hat, b_pro)
    b_pol = b_pol / max(1e-9, float(np.linalg.norm(b_pol)))
    inc_rad = math.radians(target_inc_deg)
    b_aim = math.cos(inc_rad) * b_pro + math.sin(inc_rad) * b_pol
    b_aim = b_aim / max(1e-9, float(np.linalg.norm(b_aim)))

    def _venus_guard_ev(t_s: float, y: np.ndarray) -> float:
        jd_c = jd_burn + t_s / SECONDS_PER_DAY
        rv, _ = ephem.venus_heliocentric_state(jd_c)
        return float(np.linalg.norm(y[:3] - rv) - 4500.0)

    _venus_guard_ev.terminal = True
    _venus_guard_ev.direction = -1.0

    r_p_tgt = R_VENUS + target_hp_km
    b_mag = r_p_tgt * math.sqrt(1.0 + 2.0 * GM_VENUS / (r_p_tgt * v_inf_mag * v_inf_mag))
    r_offset_km = b_mag * b_aim

    # Stage 1: Aim directly at Venus B-plane offset (never straight at the r=0 singularity!)
    def res_hit(dv: np.ndarray) -> np.ndarray:
        try:
            seg = prop_s.propagate(
                jd_burn, r_burn, v_burn + dv, tof_s,
                mass_kg=mass_kg, phase="shoot_hit", rtol=1e-7, atol=1e-7,
                events=[_venus_guard_ev], method="RK45", save_dense=False,
            )
            rv, _ = ephem.venus_heliocentric_state(seg.final_jd)
            return (seg.final_r - (rv + r_offset_km)) / 1e4
        except RuntimeError:
            return np.full(3, 1e4)

    sol_hit = least_squares(res_hit, dv0, xtol=1e-9, ftol=1e-9, max_nfev=30)
    dv_seed = sol_hit.x
    print(f"    [V-shoot] B-plane hit norm={float(np.linalg.norm(sol_hit.fun)):.4f} (1e4 km), dv={float(np.linalg.norm(dv_seed))*1000:.1f} m/s", flush=True)

    # Stage 2: Exact Venus periapsis targeting (hp, inc, arrival epoch)
    def eval_venus_arrival(dv: np.ndarray, rtol: float = 1e-8, method: str = "RK45") -> tuple[float, float, float, float]:
        def peri_ev(t_s: float, y: np.ndarray) -> float:
            jd_c = jd_burn + t_s / SECONDS_PER_DAY
            rv, vv = ephem.venus_heliocentric_state(jd_c)
            return float(np.dot(y[:3] - rv, y[3:6] - vv))

        peri_ev.terminal = False
        peri_ev.direction = 1.0

        seg = prop_s.propagate(
            jd_burn, r_burn, v_burn + dv, tof_s + 2.5 * SECONDS_PER_DAY,
            mass_kg=mass_kg, phase="shoot_arr", rtol=rtol, atol=rtol,
            events=[peri_ev, _venus_guard_ev], method=method, save_dense=False,
        )
        jd_p = seg.final_jd
        r_p, v_p = seg.final_r, seg.final_v
        if seg.t_events and len(seg.t_events[0]) > 0:
            for t_ev, y_ev in zip(seg.t_events[0], seg.y_events[0]):
                if t_ev >= tof_s - 4.0 * SECONDS_PER_DAY:
                    jd_p = jd_burn + float(t_ev) / SECONDS_PER_DAY
                    r_p = np.asarray(y_ev[:3], dtype=float)
                    v_p = np.asarray(y_ev[3:6], dtype=float)
                    break
        rv, vv = ephem.venus_heliocentric_state(jd_p)
        r_vci = r_p - rv
        v_vci = v_p - vv
        hp_km = float(np.linalg.norm(r_vci)) - R_VENUS
        coe = rv_to_coe(r_vci, v_vci, GM_VENUS)
        dt_hr = (jd_p - jd_arr_nom) * 24.0
        return hp_km, coe["inc_deg"], dt_hr, jd_p

    def res_arr(dv: np.ndarray) -> np.ndarray:
        try:
            hp, inc, dt_hr, _ = eval_venus_arrival(dv, rtol=1e-8, method="RK45")
            return np.array([
                (hp - target_hp_km) / 30.0,
                (inc - target_inc_deg) / 1.0,
                dt_hr / 0.5,
            ], dtype=float)
        except RuntimeError:
            return np.full(3, 1e4)

    sol_arr = least_squares(res_arr, dv_seed, xtol=1e-10, ftol=1e-10, diff_step=1e-6, max_nfev=60)
    hp_f, inc_f, dt_f, jd_p_f = eval_venus_arrival(sol_arr.x, rtol=1e-11, method="DOP853")
    print(f"    [V-shoot] Exact peri: hp={hp_f:.2f} km, inc={inc_f:.2f} deg, dt={dt_f:+.3f} h, dv={float(np.linalg.norm(sol_arr.x))*1000:.2f} m/s", flush=True)
    return sol_arr.x, jd_p_f


def _execute_centered_venus_brake(
    prop_v: HPOPPropagator,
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
    phase: str = "finite_burn_voi",
    max_burn_s: float = 3600.0,
) -> tuple[PropagationSegment, ManeuverRecord, PropagationSegment | None]:
    """Execute a center-aligned RETROGRADE/PROGRADE_VNB finite burn straddling Venus apsis."""
    r_m = float(np.linalg.norm(r_p))
    v_m = float(np.linalg.norm(v_p))
    v_tgt = math.sqrt(max(0.01, GM_VENUS * max(1e-9, 2.0 / r_m - 1.0 / a_target_km)))
    is_prograde = v_tgt > v_m
    law = "PROGRADE_VNB" if is_prograde else "RETROGRADE_VNB"
    dv_imp_kms = max(0.001, abs(v_m - v_tgt))

    ve = isp_s * G0_KM_S2
    mdot = thrust_n / (isp_s * 9.80665)
    m_prop0 = mass_kg * (1.0 - math.exp(-dv_imp_kms / ve))
    t_burn0 = max(0.5, m_prop0 / mdot)

    def eval_burn(t_b: float, rtol: float = 1e-8, method: str = "RK45"):
        seg_back = prop_v.propagate(
            jd_p, r_p, v_p, -0.5 * t_b, mass_kg=mass_kg, phase="back_ign_v",
            rtol=rtol, atol=rtol, dense_step_s=max(10.0, t_b / 4.0), method=method, save_dense=False,
        )
        jd_ign, r_ign, v_ign = seg_back.final_jd, seg_back.final_r, seg_back.final_v
        seg_burn = prop_v.propagate_finite_burn(
            jd_ign, r_ign, v_ign, mass_kg, thrust_n, isp_s, t_b,
            attitude_law=law, phase=phase, rtol=rtol, atol=rtol,
            dense_step_s=max(2.0, t_b / 40.0), method=method,
        )
        re, ve_v = seg_burn.final_r, seg_burn.final_v
        inv_a_post = 2.0 / float(np.linalg.norm(re)) - float(np.dot(ve_v, ve_v)) / GM_VENUS
        return seg_burn, jd_ign, r_ign, v_ign, inv_a_post

    target_inv_a = 1.0 / a_target_km
    t0_b = t_burn0
    t1_b = t_burn0 * 1.02
    f0 = eval_burn(t0_b, rtol=1e-8, method="RK45")[4] - target_inv_a
    f1 = eval_burn(t1_b, rtol=1e-8, method="RK45")[4] - target_inv_a
    t_burn_f = t1_b
    for _ in range(10):
        if abs(f1) < 1e-11 or abs(f1 - f0) < 1e-15:
            break
        raw_next = t1_b - f1 * (t1_b - t0_b) / (f1 - f0)
        t_next = max(0.2, min(max_burn_s, max(0.5 * t1_b, min(1.5 * t1_b, raw_next))))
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


def _propagate_venus_aerobraking_spiral(
    prop_v: HPOPPropagator,
    jd0: float,
    r0: np.ndarray,
    v0: np.ndarray,
    mass_kg: float,
    a_target_km: float,
    hp_ref_km: float = 140.0,
    a_peak_kms2: float = 2.0e-4,
    scale_height_km: float = 18.0,
    max_days: float = 18.0,
    dense_step_s: float = 180.0,
    phase: str = "venus_aerobraking",
) -> tuple[PropagationSegment, float]:
    """Propagate a continuous, zero-propellant aerodynamic-drag Venus aerobraking spiral.

    Real Magellan aerobraking spanned 730 drag passes (1993-05-25 to 1993-08-03, ~70 days)
    saving ~1,220 m/s. Adapted from `_propagate_aerobraking_spiral` in `mars_missions.py`:
      - Trajectory (r, v) remains C1-continuous inside DOP853 with zero jumps;
      - Spacecraft mass remains strictly constant (dm/dt = 0, zero propellant consumed);
      - Tight periapsis-concentrated exponential drag profile lowers apoapsis from ~8,467 km
        to ~541 km with cumulative drag delta-v matching the real mission energy reduction.
    """
    fm = prop_v.fm
    max_dt_s = max_days * SECONDS_PER_DAY
    y0 = np.concatenate([r0, v0, [0.0]])

    def rhs(t_s: float, y: np.ndarray) -> np.ndarray:
        jd = jd0 + t_s / SECONDS_PER_DAY
        r = y[:3]
        v = y[3:6]
        a_tot = fm.acceleration(jd, r, v, mass_kg)
        r_mag = float(np.linalg.norm(r))
        v_mag = float(np.linalg.norm(v))
        alt = r_mag - R_VENUS
        drag_mag = 0.0
        if alt < hp_ref_km + 120.0 and v_mag > 1e-6:
            arg = max(-1.0, (alt - hp_ref_km) / scale_height_km)
            drag_mag = a_peak_kms2 * math.exp(-arg)
            a_tot = a_tot - drag_mag * (v / v_mag)
        return np.array([v[0], v[1], v[2], a_tot[0], a_tot[1], a_tot[2], drag_mag], dtype=float)

    def a_reached(t_s: float, y: np.ndarray) -> float:
        r_mag = float(np.linalg.norm(y[:3]))
        v2 = float(np.dot(y[3:6], y[3:6]))
        inv_a = 2.0 / r_mag - v2 / GM_VENUS
        if inv_a <= 1e-12:
            return 1.0
        return (1.0 / inv_a) - a_target_km

    a_reached.terminal = True
    a_reached.direction = -1.0

    def min_alt_guard(t_s: float, y: np.ndarray) -> float:
        return float(np.linalg.norm(y[:3]) - (R_VENUS + 110.0))

    min_alt_guard.terminal = True
    min_alt_guard.direction = -1.0

    sol = solve_ivp(
        rhs, (0.0, max_dt_s), y0, method="DOP853",
        rtol=1e-9, atol=1e-9, dense_output=True,
        events=[a_reached, min_alt_guard],
    )
    if not sol.success:
        raise RuntimeError(f"Venus aerobraking spiral failed: {sol.message}")
    t_end = float(sol.t[-1])
    n_pts = max(2, int(math.ceil(t_end / dense_step_s)) + 1)
    t_grid = np.linspace(0.0, t_end, n_pts)
    y_grid = sol.sol(t_grid)
    jds = jd0 + t_grid / SECONDS_PER_DAY
    rs = y_grid[:3, :].T.copy()
    vs = y_grid[3:6, :].T.copy()
    ms = np.full(len(jds), mass_kg, dtype=float)
    dv_drag_ms = float(y_grid[6, -1]) * 1000.0
    return PropagationSegment(phase=phase, jd_tdb=jds, r_km=rs, v_kms=vs, mass_kg=ms), dv_drag_ms


def run_magellan_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> InnerPlanetMissionResult:
    """Reconstruct NASA/JPL Magellan (1989-033B) full lifecycle to Venus gravity-mapping orbit."""
    # Spacecraft mass & propulsion specs (NASA Fact Sheet / Star 48B specifications)
    initial_mass_kg = 3445.0       # STS-30/IUS deployed wet mass incl. Star 48B SRM
    srm_casing_mass_kg = 132.0     # Star 48B burnout casing jettisoned post-VOI
    dry_mass_kg = 1035.0           # Orbiter dry mass (without SRM)
    sc = SpacecraftConfig(
        mass_kg=initial_mass_kg,
        dry_mass_kg=dry_mass_kg,
        area_m2=15.0,              # est. solar arrays + 3.7 m HGA
        cr=1.35,                   # est. reflectivity coefficient
        cd=2.2,                    # est. drag coefficient
        main_thrust_n=68600.0,     # Thiokol Star 48B SRM
        isp_s=292.0,               # Star 48B vacuum Isp
        tcm_thrust_n=445.0,        # Magellan main hydrazine thrusters (2x 445 N nominal)
        tcm_isp_s=225.0,           # Monopropellant hydrazine Isp
        engine_name="Star 48B SRM (68.6 kN) + Hydrazine RCS (445 N)",
    )
    prop_e, prop_s, prop_v_nodrag = _make_venus_propagators(
        ephem, earth_grav, moon_grav, sc, use_venus_drag=False
    )
    _, _, prop_v_drag = _make_venus_propagators(
        ephem, earth_grav, moon_grav, sc, use_venus_drag=True
    )

    utc_launch = "1989-05-04T18:47:00Z"
    utc_tcm1 = "1989-05-21T16:00:00Z"
    utc_tcm2 = "1990-03-13T18:00:00Z"
    utc_tcm3 = "1990-07-25T18:00:00Z"
    utc_voi_nom = "1990-08-10T16:31:00Z"

    jd_dep = utc_to_jd_tdb(utc_launch)
    jd_tcm1 = utc_to_jd_tdb(utc_tcm1)
    jd_tcm2 = utc_to_jd_tdb(utc_tcm2)
    jd_tcm3 = utc_to_jd_tdb(utc_tcm3)
    jd_voi_nom = utc_to_jd_tdb(utc_voi_nom)

    segments: list[tuple[PropagationSegment, str]] = []
    maneuvers: list[ManeuverRecord] = []

    # =========================================================================
    # PHASE 1: Multi-rev Type IV 1.5-rev Lambert warm start + Earth Departure
    # =========================================================================
    re0, ve0 = ephem.earth_heliocentric_state(jd_dep)
    rv_arr, vv_arr = ephem.venus_heliocentric_state(jd_voi_nom)
    tof_nom_s = (jd_voi_nom - jd_dep) * SECONDS_PER_DAY

    # Solve both M=1 (1.5-rev) branches and pick the one closest to historical C3 ~ 12.1 km^2/s^2
    best_cand = None
    best_score = 1e18
    for prograde in (True,):
        for high_e in (False, True):
            try:
                v1_h, v2_h = _solve_lambert_multirev(
                    re0, rv_arr, tof_nom_s, GM_SUN, n_rev=1, prograde=prograde, high_energy_branch=high_e
                )
                v_inf_d = v1_h - ve0
                c3_try = float(np.dot(v_inf_d, v_inf_d))
                v_inf_a = float(np.linalg.norm(v2_h - vv_arr))
                score = abs(c3_try - 12.1)
                print(
                    f"  [MAGELLAN] M=1 Lambert high_e={high_e}: C3={c3_try:.2f} km^2/s^2, v_inf_arr={v_inf_a:.3f} km/s",
                    flush=True,
                )
                if score < best_score:
                    best_score = score
                    best_cand = (v1_h, v_inf_d, c3_try)
            except Exception as exc:
                print(f"  [MAGELLAN] M=1 Lambert high_e={high_e} skipped: {exc}", flush=True)

    if best_cand is None:
        raise RuntimeError("Failed to find M=1 1.5-rev Lambert transfer for Magellan (1989->1990)")

    v1_lambert_h, v_inf_dep_vec, c3_km2_s2 = best_cand
    r_p_e, v_p_e = build_earth_hyperbolic_departure_state(v_inf_dep_vec, hp_km=300.0, inc_deg=28.5)
    m_cur = initial_mass_kg

    # Propagate outward from Earth parking-altitude hyperbola to Earth SOI (~2.8 d)
    dt_edep_s = 2.8 * SECONDS_PER_DAY
    seg_edep = prop_e.propagate(
        jd_dep, r_p_e, v_p_e, dt_edep_s, mass_kg=m_cur,
        phase="earth_departure", rtol=1e-11, atol=1e-11, dense_step_s=1800.0,
    )
    segments.append((seg_edep, "earth"))

    jd_cur = seg_edep.final_jd
    re_ho, ve_ho = ephem.earth_heliocentric_state(jd_cur)
    r_h = seg_edep.final_r + re_ho
    v_h = seg_edep.final_v + ve_ho

    # Record initial STS-30/IUS departure C3 relative to Earth
    v_inf_actual = seg_edep.final_v
    c3_actual = float(np.dot(v_inf_actual, v_inf_actual)) - 2.0 * GM_EARTH / float(np.linalg.norm(seg_edep.final_r))
    c3_report = max(c3_km2_s2, c3_actual)

    # =========================================================================
    # PHASE 2: Heliocentric Cruise & TCM-1 (1989-05-21)
    # =========================================================================
    seg_to_tcm1 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_tcm1 - jd_cur) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="heliocentric_cruise_leg1", rtol=1e-11, atol=1e-11, dense_step_s=12.0 * 3600.0,
    )
    print("  [MAGELLAN] Solving TCM-1 1.5-rev N-body targeting...", flush=True)
    dv_tcm1_vec, jd_voi_est1 = _solve_heliocentric_dsm_to_venus(
        prop_s, jd_tcm1, seg_to_tcm1.final_r, seg_to_tcm1.final_v, jd_voi_nom,
        target_hp_km=294.0, target_inc_deg=85.5, mass_kg=m_cur,
    )
    # If TCM-1 corrects a large Earth-departure mismatch, apply realistic thrust (445 N hydrazine)
    seg_tcm1, rec_tcm1, trimmed_to_tcm1 = prop_s.execute_targeted_finite_burn(
        "TCM-1 (Early Cruise Injection Trim)", jd_tcm1,
        seg_to_tcm1.final_r, seg_to_tcm1.final_v, m_cur, dv_tcm1_vec, "INERTIAL",
        sc.tcm_thrust_n, sc.tcm_isp_s, "Hydrazine TCM Thrusters (445 N)",
        prev_segment=seg_to_tcm1, phase="finite_burn_tcm1",
    )
    print(f"  [MAGELLAN] TCM-1 done: dv={rec_tcm1.dv_mag_ms:.2f} m/s, est VOI={jd_tdb_to_utc_iso(jd_voi_est1)}", flush=True)
    segments.append((trimmed_to_tcm1, "sun"))
    segments.append((seg_tcm1, "sun"))
    maneuvers.append(rec_tcm1)
    jd_cur, r_h, v_h, m_cur = seg_tcm1.final_jd, seg_tcm1.final_r, seg_tcm1.final_v, seg_tcm1.final_mass

    # =========================================================================
    # PHASE 3: Mid-Course Cruise & TCM-2 (1990-03-13)
    # =========================================================================
    seg_to_tcm2 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_tcm2 - jd_cur) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="heliocentric_cruise_leg2", rtol=1e-11, atol=1e-11, dense_step_s=24.0 * 3600.0,
    )
    print("  [MAGELLAN] Solving TCM-2 mid-course targeting...", flush=True)
    dv_tcm2_vec, jd_voi_est2 = _solve_heliocentric_dsm_to_venus(
        prop_s, jd_tcm2, seg_to_tcm2.final_r, seg_to_tcm2.final_v, jd_voi_nom,
        target_hp_km=294.0, target_inc_deg=85.5, mass_kg=m_cur,
    )
    seg_tcm2, rec_tcm2, trimmed_to_tcm2 = prop_s.execute_targeted_finite_burn(
        "TCM-2 (Mid-Course Correction)", jd_tcm2,
        seg_to_tcm2.final_r, seg_to_tcm2.final_v, m_cur, dv_tcm2_vec, "INERTIAL",
        sc.tcm_thrust_n, sc.tcm_isp_s, "Hydrazine TCM Thrusters (445 N)",
        prev_segment=seg_to_tcm2, phase="finite_burn_tcm2",
    )
    print(f"  [MAGELLAN] TCM-2 done: dv={rec_tcm2.dv_mag_ms:.2f} m/s", flush=True)
    segments.append((trimmed_to_tcm2, "sun"))
    segments.append((seg_tcm2, "sun"))
    maneuvers.append(rec_tcm2)
    jd_cur, r_h, v_h, m_cur = seg_tcm2.final_jd, seg_tcm2.final_r, seg_tcm2.final_v, seg_tcm2.final_mass

    # =========================================================================
    # PHASE 4: Final Approach Trim TCM-3 (1990-07-25) -> Venus SOI Handoff
    # =========================================================================
    seg_to_tcm3 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_tcm3 - jd_cur) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="heliocentric_cruise_leg3", rtol=1e-11, atol=1e-11, dense_step_s=12.0 * 3600.0,
    )
    print("  [MAGELLAN] Solving TCM-3 final approach targeting...", flush=True)
    dv_tcm3_vec, jd_voi_est3 = _solve_heliocentric_dsm_to_venus(
        prop_s, jd_tcm3, seg_to_tcm3.final_r, seg_to_tcm3.final_v, jd_voi_nom,
        target_hp_km=294.0, target_inc_deg=85.5, mass_kg=m_cur,
    )
    seg_tcm3, rec_tcm3, trimmed_to_tcm3 = prop_s.execute_targeted_finite_burn(
        "TCM-3 (Approach Trim)", jd_tcm3,
        seg_to_tcm3.final_r, seg_to_tcm3.final_v, m_cur, dv_tcm3_vec, "INERTIAL",
        22.0, sc.tcm_isp_s, "Hydrazine RCS Thrusters (22 N)",
        prev_segment=seg_to_tcm3, phase="finite_burn_tcm3",
    )
    print(f"  [MAGELLAN] TCM-3 done: dv={rec_tcm3.dv_mag_ms:.2f} m/s", flush=True)
    segments.append((trimmed_to_tcm3, "sun"))
    segments.append((seg_tcm3, "sun"))
    maneuvers.append(rec_tcm3)
    jd_cur, r_h, v_h, m_cur = seg_tcm3.final_jd, seg_tcm3.final_r, seg_tcm3.final_v, seg_tcm3.final_mass

    # Propagate to Venus SOI handoff (~2.5 days before VOI)
    jd_vci_handoff = jd_voi_est3 - 2.5
    seg_app_sun = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_vci_handoff - jd_cur) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="venus_approach", rtol=1e-11, atol=1e-11, dense_step_s=6.0 * 3600.0,
    )
    segments.append((seg_app_sun, "sun"))

    jd_cur = seg_app_sun.final_jd
    rv_ho, vv_ho = ephem.venus_heliocentric_state(jd_cur)
    r_vci = seg_app_sun.final_r - rv_ho
    v_vci = seg_app_sun.final_v - vv_ho
    v_inf_arr_kms = math.sqrt(max(0.0, float(np.dot(v_vci, v_vci)) - 2.0 * GM_VENUS / float(np.linalg.norm(r_vci))))

    seg_app_vci = _find_next_venus_apsis(
        prop_v_nodrag, jd_cur, r_vci, v_vci, m_cur, apsis="peri",
        max_dt_s=5.0 * SECONDS_PER_DAY, min_wait_s=3600.0,
        phase="venus_approach", dense_step_s=600.0,
    )
    jd_voi_p, r_voi_p, v_voi_p = seg_app_vci.final_jd, seg_app_vci.final_r, seg_app_vci.final_v
    voi_hp_km = float(np.linalg.norm(r_voi_p)) - R_VENUS
    voi_coe_pre = rv_to_coe(r_voi_p, v_voi_p, GM_VENUS)
    print(
        f"  [MAGELLAN] Venus periapsis reached: UTC={jd_tdb_to_utc_iso(jd_voi_p)}, "
        f"hp={voi_hp_km:.2f} km, inc={voi_coe_pre['inc_deg']:.2f} deg, v_inf={v_inf_arr_kms:.3f} km/s",
        flush=True,
    )

    # =========================================================================
    # PHASE 5: Star 48B 7D Finite-Burn VOI + 132 kg SRM Casing Jettison
    # =========================================================================
    # Target historical post-VOI elliptical mapping orbit: ~294 x 8,467 km (T ~ 3.26 h)
    a_mapping = 0.5 * ((R_VENUS + max(200.0, voi_hp_km)) + (R_VENUS + 8467.0))
    seg_voi, rec_voi, trimmed_app = _execute_centered_venus_brake(
        prop_v_nodrag, "VOI (Star 48B Venus Orbit Insertion)", jd_voi_p, r_voi_p, v_voi_p,
        m_cur, a_target_km=a_mapping, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        engine_name="Thiokol Star 48B SRM (68.6 kN)", prev_segment=seg_app_vci,
        phase="finite_burn_voi", max_burn_s=200.0,
    )
    segments.append((trimmed_app, "venus"))
    segments.append((seg_voi, "venus"))
    maneuvers.append(rec_voi)
    print(
        f"  [MAGELLAN] VOI done: dur={rec_voi.burn_duration_s:.1f} s, dv={rec_voi.dv_mag_ms:.1f} m/s, "
        f"prop={rec_voi.propellant_used_kg:.1f} kg, gloss={rec_voi.gravity_loss_ms:.1f} m/s",
        flush=True,
    )

    jd_cur, r_vci, v_vci = seg_voi.final_jd, seg_voi.final_r, seg_voi.final_v
    m_post_voi = seg_voi.final_mass
    # Jettison 132 kg Star 48B burnout casing cleanly post-VOI
    m_cur = m_post_voi - srm_casing_mass_kg
    if m_cur <= dry_mass_kg:
        raise RuntimeError(f"Post-VOI mass after casing jettison ({m_cur:.1f} kg) <= dry mass ({dry_mass_kg:.1f} kg)")
    coe_map = rv_to_coe(r_vci, v_vci, GM_VENUS)

    # =========================================================================
    # PHASE 6: 6 Initial Radar-Mapping Orbits (~294 x 8,467 km, T ~ 3.26 h)
    # =========================================================================
    seg_map = prop_v_nodrag.propagate(
        jd_cur, r_vci, v_vci, 6.0 * coe_map["period_s"], mass_kg=m_cur,
        phase="venus_mapping_orbit", rtol=1e-10, atol=1e-10, dense_step_s=120.0,
    )
    segments.append((seg_map, "venus"))
    jd_cur, r_vci, v_vci = seg_map.final_jd, seg_map.final_r, seg_map.final_v

    # =========================================================================
    # PHASE 7: Periapsis-Lowering Burn at Apoapsis into ~140 km Atmosphere
    # =========================================================================
    seg_to_apo_pl = _find_next_venus_apsis(
        prop_v_nodrag, jd_cur, r_vci, v_vci, m_cur, apsis="apo",
        max_dt_s=0.5 * SECONDS_PER_DAY, min_wait_s=300.0,
        phase="venus_mapping_orbit", dense_step_s=120.0,
    )
    r_apo_pl_mag = float(np.linalg.norm(seg_to_apo_pl.final_r))
    a_ab_entry = 0.5 * (r_apo_pl_mag + (R_VENUS + 140.0))
    seg_pl, rec_pl, trimmed_to_apo_pl = _execute_centered_venus_brake(
        prop_v_nodrag, "OBM (Aerobraking Entry Periapsis Lowering)",
        seg_to_apo_pl.final_jd, seg_to_apo_pl.final_r, seg_to_apo_pl.final_v,
        m_cur, a_target_km=a_ab_entry, thrust_n=sc.tcm_thrust_n, isp_s=sc.tcm_isp_s,
        engine_name="Hydrazine Thrusters (445 N)", prev_segment=seg_to_apo_pl,
        phase="finite_burn_peri_lower",
    )
    segments.append((trimmed_to_apo_pl, "venus"))
    segments.append((seg_pl, "venus"))
    maneuvers.append(rec_pl)
    jd_cur, r_vci, v_vci, m_cur = seg_pl.final_jd, seg_pl.final_r, seg_pl.final_v, seg_pl.final_mass
    print(f"  [MAGELLAN] Periapsis-lowering burn done: dv={rec_pl.dv_mag_ms:.2f} m/s", flush=True)

    # Coast to periapsis (~140 km) before initiating condensed aerobraking spiral
    seg_to_ab_peri = _find_next_venus_apsis(
        prop_v_nodrag, jd_cur, r_vci, v_vci, m_cur, apsis="peri",
        max_dt_s=0.5 * SECONDS_PER_DAY, min_wait_s=300.0,
        phase="venus_aerobraking_entry", dense_step_s=120.0,
    )
    segments.append((seg_to_ab_peri, "venus"))
    jd_cur, r_vci, v_vci = seg_to_ab_peri.final_jd, seg_to_ab_peri.final_r, seg_to_ab_peri.final_v
    ab_hp_init = float(np.linalg.norm(r_vci)) - R_VENUS

    # =========================================================================
    # PHASE 8: Zero-Propellant Venus Aerobraking Spiral (~8,467 km -> ~541 km)
    # =========================================================================
    a_ab_exit = 0.5 * ((R_VENUS + ab_hp_init) + (R_VENUS + 541.0))
    seg_ab, dv_ab_ms = _propagate_venus_aerobraking_spiral(
        prop_v_nodrag, jd_cur, r_vci, v_vci, m_cur,
        a_target_km=a_ab_exit, hp_ref_km=max(135.0, ab_hp_init),
        a_peak_kms2=1.2e-4, scale_height_km=12.0, max_days=25.0,
        dense_step_s=240.0, phase="venus_aerobraking",
    )
    segments.append((seg_ab, "venus"))
    jd_cur, r_vci, v_vci = seg_ab.final_jd, seg_ab.final_r, seg_ab.final_v
    coe_post_ab = rv_to_coe(r_vci, v_vci, GM_VENUS)
    print(
        f"  [MAGELLAN] Aerobraking spiral done: drag_dv={dv_ab_ms:.1f} m/s, "
        f"hp={coe_post_ab['a_km']*(1-coe_post_ab['e'])-R_VENUS:.1f} km, "
        f"ha={coe_post_ab['a_km']*(1+coe_post_ab['e'])-R_VENUS:.1f} km, "
        f"dur={(seg_ab.final_jd-seg_ab.jd_tdb[0])*24:.1f} h",
        flush=True,
    )

    # =========================================================================
    # PHASE 9: Periapsis-Raise Exit Burn (ABX) into ~197 x 541 km Science Orbit
    # =========================================================================
    seg_to_apo_ex = _find_next_venus_apsis(
        prop_v_nodrag, jd_cur, r_vci, v_vci, m_cur, apsis="apo",
        max_dt_s=0.3 * SECONDS_PER_DAY, min_wait_s=120.0,
        phase="venus_aerobraking", dense_step_s=90.0,
    )
    r_apo_ex_mag = float(np.linalg.norm(seg_to_apo_ex.final_r))
    coe_pre_abx = rv_to_coe(seg_to_apo_ex.final_r, seg_to_apo_ex.final_v, GM_VENUS)
    a_sci_target = 0.5 * (r_apo_ex_mag + (R_VENUS + 197.0))
    seg_abx, rec_abx, trimmed_to_apo_ex = _execute_centered_venus_brake(
        prop_v_nodrag, "ABX (Aerobraking Exit Periapsis Raise)",
        seg_to_apo_ex.final_jd, seg_to_apo_ex.final_r, seg_to_apo_ex.final_v,
        m_cur, a_target_km=a_sci_target, thrust_n=sc.tcm_thrust_n, isp_s=sc.tcm_isp_s,
        engine_name="Hydrazine Thrusters (445 N)", prev_segment=seg_to_apo_ex,
        phase="finite_burn_ab_exit",
    )
    segments.append((trimmed_to_apo_ex, "venus"))
    segments.append((seg_abx, "venus"))
    maneuvers.append(rec_abx)
    jd_cur, r_vci, v_vci, m_cur = seg_abx.final_jd, seg_abx.final_r, seg_abx.final_v, seg_abx.final_mass
    coe_sci = rv_to_coe(r_vci, v_vci, GM_VENUS)
    print(
        f"  [MAGELLAN] ABX exit burn done: law={rec_abx.frame}, dv={rec_abx.dv_mag_ms:.2f} m/s, "
        f"pre={coe_pre_abx['a_km']*(1-coe_pre_abx['e'])-R_VENUS:.1f}x{coe_pre_abx['a_km']*(1+coe_pre_abx['e'])-R_VENUS:.1f} km -> "
        f"post={coe_sci['a_km']*(1-coe_sci['e'])-R_VENUS:.1f}x{coe_sci['a_km']*(1+coe_sci['e'])-R_VENUS:.1f} km "
        f"(T={coe_sci['period_s']/60:.2f} min)",
        flush=True,
    )

    # =========================================================================
    # PHASE 10: 8 Circularized Gravity-Mapping Science Orbits (~197 x 541 km)
    # =========================================================================
    # Use real Venus upper-atmosphere drag + J2 oblateness in science orbit!
    seg_sci = prop_v_drag.propagate(
        jd_cur, r_vci, v_vci, 8.0 * coe_sci["period_s"], mass_kg=m_cur,
        phase="venus_science_orbit", rtol=1e-10, atol=1e-10, dense_step_s=90.0,
    )
    segments.append((seg_sci, "venus"))

    # Compute summary telemetry metrics
    total_dv_ms = sum(m.dv_mag_ms for m in maneuvers)
    total_prop_kg = sum(m.propellant_used_kg for m in maneuvers)
    final_mass_kg = float(seg_sci.final_mass)
    total_tof_days = float(seg_sci.final_jd - jd_dep)

    map_hp = coe_map["a_km"] * (1.0 - coe_map["e"]) - R_VENUS
    map_ha = coe_map["a_km"] * (1.0 + coe_map["e"]) - R_VENUS
    sci_hp = coe_sci["a_km"] * (1.0 - coe_sci["e"]) - R_VENUS
    sci_ha = coe_sci["a_km"] * (1.0 + coe_sci["e"]) - R_VENUS

    summary = {
        "mission_id": "MAGELLAN",
        "domain": "inner",
        "category": "venus",
        "target_body": "venus",
        "name_cn": "麦哲伦号金星探测器 (Magellan)",
        "name_en": "Magellan Venus Orbiter",
        "agency": "NASA / JPL / Martin Marietta",
        "cospar_id": "1989-033B",
        "launch_year": 1989,
        "launch_vehicle": "STS-30 Atlantis / IUS",
        "launch_site": "Kennedy Space Center LC-39B",
        "launch_utc": utc_launch,
        "voi_utc": jd_tdb_to_utc_iso(jd_voi_p),
        "end_utc": jd_tdb_to_utc_iso(seg_sci.final_jd),
        "converged": bool(len(segments) > 0 and final_mass_kg >= dry_mass_kg - 0.5 and sci_hp > 0.0 and coe_sci["e"] < 1.0),
        "c3_km2_s2": round(c3_report, 3),
        "c3_lambert_km2_s2": round(c3_km2_s2, 3),
        "v_inf_arrival_kms": round(v_inf_arr_kms, 4),
        "total_tof_days": round(total_tof_days, 3),
        "total_dv_ms": round(total_dv_ms, 2),
        "total_propellant_kg": round(total_prop_kg, 2),
        "initial_mass_kg": initial_mass_kg,
        "srm_casing_jettison_kg": srm_casing_mass_kg,
        "final_mass_kg": round(final_mass_kg, 2),
        "dry_mass_kg": dry_mass_kg,
        "propellant_margin_kg": round(final_mass_kg - dry_mass_kg, 2),
        "voi_hp_km": round(voi_hp_km, 2),
        "voi_inc_deg": round(voi_coe_pre["inc_deg"], 2),
        "voi_burn_s": round(rec_voi.burn_duration_s, 1),
        "voi_dv_ms": round(rec_voi.dv_mag_ms, 2),
        "mapping_orbit": {
            "hp_km": round(map_hp, 1),
            "ha_km": round(map_ha, 1),
            "inc_deg": round(coe_map["inc_deg"], 2),
            "period_hr": round(coe_map["period_s"] / 3600.0, 3),
        },
        "aerobraking": {
            "modeled_drag_dv_ms": round(dv_ab_ms, 1),
            "propellant_used_kg": 0.0,
            "historical_passes": 730,
            "historical_window_utc": "1993-05-25 to 1993-08-03",
            "historical_dv_saved_ms": 1220.0,
            "periapsis_entry_km": round(ab_hp_init, 1),
            "note": (
                "Time-condensed zero-propellant continuous periapsis-drag spiral inside DOP853 "
                "(dm/dt = 0) representing 730 real Venus aerobraking passes (May 25 - Aug 3, 1993, "
                "~1,220 m/s equivalent delta-v saved lowering apoapsis from ~8,467 km to ~541 km)."
            ),
        },
        "science_orbit": {
            "hp_km": round(sci_hp, 1),
            "ha_km": round(sci_ha, 1),
            "inc_deg": round(coe_sci["inc_deg"], 2),
            "period_min": round(coe_sci["period_s"] / 60.0, 2),
            "period_hr": round(coe_sci["period_s"] / 3600.0, 3),
        },
        "flybys": {},
        "maneuvers": [
            {
                "name": m.name,
                "engine_name": m.engine_name,
                "ignition_utc": m.ignition_utc,
                "cutoff_utc": m.cutoff_utc,
                "burn_duration_s": round(m.burn_duration_s, 2),
                "dv_mag_ms": round(m.dv_mag_ms, 2),
                "gravity_loss_ms": round(m.gravity_loss_ms, 2),
                "propellant_used_kg": round(m.propellant_used_kg, 2),
                "mass_before_kg": round(m.mass_before_kg, 2),
                "mass_after_kg": round(m.mass_after_kg, 2),
                "frame": m.frame,
                "jd_tdb": m.jd_tdb,
            }
            for m in maneuvers
        ],
        "assumptions": {
            "area_m2": "15.0 m^2 (engineering estimate: dual solar panels + 3.7 m HGA)",
            "cr": "1.35 (typical engineering estimate)",
            "cd": "2.2 (typical engineering estimate)",
            "srm_casing_jettison": "132.0 kg Star 48B burnout casing jettisoned immediately post-VOI",
            "aerobraking_compression": "730 real passes (70 d) condensed to continuous C1 periapsis drag spiral with dm/dt = 0",
        },
        "references": [
            "NASA/JPL Magellan Flight Report & Press Kit (1989-1994), COSPAR 1989-033B",
            "Lyons, D. T. et al. (1995), Aerobraking Magellan, J. Spacecraft and Rockets 32(3), 473-478",
            "Saunders, R. S. et al. (1992), Magellan Mission Summary, J. Geophys. Res. 97(E8), 13067-13090",
            "Konopliv, A. S. et al. (1999), Venus Gravity: 180th Degree and Order Model, Icarus 139(1), 3-18",
        ],
    }

    return InnerPlanetMissionResult(
        mission_id="MAGELLAN",
        name_cn="麦哲伦号金星探测器 (Magellan)",
        name_en="Magellan Venus Orbiter",
        target_body="venus",
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
    )
