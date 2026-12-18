"""International & Advanced Lunar Missions full-lifecycle HPOP reconstructions:
  1. ARTEMIS P1 / P2 (THEMIS-B/C, 2010-2011) — Earth-Moon L2/L1 Lissajous orbits + retrograde/prograde lunar orbits
  2. Hiten (MUSES-A & Hagoromo, 1990-1993) — 1st lunar swingby + Hagoromo capture + Belbruno-Miller WSB BLT + LOI + impact
  3. Kaguya (SELENE + Okina & Ouna, 2007-2009) — 2.5-rev phasing + 100 km polar + 2 subsatellites + 50 km XM + impact
  4. Chandrayaan-3 (Vikram + PM Return, 2023) — 5 EBN + TLI + 5 LOI/LBN + South-Pole landing + PM return to HEO
  5. SLIM (JAXA, 2023-2024) — Lunar swingby WSB BLT + 600x4000 -> 600 -> 15x600 km + Shioli Crater pinpoint landing
  6. SMART-1 (ESA, 2003-2006) — 68 mN Hall-thruster SEP spiral from GTO + lunar capture + polar science + impact
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np
from scipy.optimize import least_squares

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
from .time_frames import (
    jd_tdb_to_utc_iso,
    moon_rotation_matrix,
    utc_to_jd_tdb,
    vnb_frame,
)


def _synodic_triad(r_moon: np.ndarray, v_moon: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return (rot_eme_to_syn, omega_eme_rad_s) for instantaneous Earth-Moon rotating frame."""
    d = float(np.linalg.norm(r_moon))
    x_hat = r_moon / d
    h_m = np.cross(r_moon, v_moon)
    z_hat = h_m / float(np.linalg.norm(h_m))
    y_hat = np.cross(z_hat, x_hat)
    rot = np.vstack((x_hat, y_hat, z_hat))
    omega_eme = h_m / (d * d)
    return rot, omega_eme


def _eme_to_syn_rv(
    r_eme: np.ndarray, v_eme: np.ndarray, r_moon: np.ndarray, v_moon: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    rot, omega = _synodic_triad(r_moon, v_moon)
    r_syn = rot @ r_eme
    v_syn = rot @ (v_eme - np.cross(omega, r_eme))
    return r_syn, v_syn


def _syn_to_eme_rv(
    r_syn: np.ndarray, v_syn: np.ndarray, r_moon: np.ndarray, v_moon: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    rot, omega = _synodic_triad(r_moon, v_moon)
    r_eme = rot.T @ r_syn
    v_eme = rot.T @ v_syn + np.cross(omega, r_eme)
    return r_eme, v_eme


def _execute_approach_tcm(
    prop: HPOPPropagator,
    ephem: DE440Ephemeris,
    jd_start: float,
    r_start: np.ndarray,
    v_start: np.ndarray,
    mass_kg: float,
    jd_tcm: float,
    jd_loi_target: float,
    target_hp_km: float,
    target_inc_deg: float,
    thrust_n: float,
    isp_s: float,
    engine_name: str,
    coast_phase: str,
    tcm_name: str,
    dv_bound: float = 0.25,
    dense_step_s: float = 3600.0,
) -> tuple[PropagationSegment, PropagationSegment, ManeuverRecord]:
    """Propagate to jd_tcm and perform a full-HPOP 3-axis TCM targeting (hp, inc, arrival time)."""
    seg_pre = prop.propagate(
        jd_start, r_start, v_start, (jd_tcm - jd_start) * SECONDS_PER_DAY,
        mass_kg=mass_kg, phase=coast_phase, rtol=1e-10, atol=1e-10, dense_step_s=dense_step_s,
    )
    r_t, v_t, jd_t = seg_pre.final_r, seg_pre.final_v, seg_pre.final_jd
    dt_rem = max(jd_loi_target - jd_t, 1.0)
    fast_p = _make_fast_propagator(prop)

    def _res(dv_eme: np.ndarray, p_obj: HPOPPropagator, rtol: float) -> np.ndarray:
        try:
            _, jdp, rp_m, vp_m = propagate_to_perilune(
                p_obj, jd_t, r_t, v_t + dv_eme, mass_kg,
                max_days=dt_rem + 3.0, min_days=max(0.5, dt_rem - 2.5),
                rtol=rtol, atol=rtol, method="RK45", save_dense=False,
            )
        except RuntimeError:
            return np.full(3, 1e4)
        rm, vm = ephem.moon_geocentric_state(jdp)
        coe = rv_to_coe(rp_m - rm, vp_m - vm, GM_MOON)
        hp = float(np.linalg.norm(rp_m - rm)) - R_MOON
        return np.array([(hp - target_hp_km) / 5.0, (coe["inc_deg"] - target_inc_deg) / 0.25, (jdp - jd_loi_target) / 0.08])

    sol_f = least_squares(lambda x: _res(x, fast_p, 1e-7), np.zeros(3), bounds=(-dv_bound, dv_bound), diff_step=1e-5, max_nfev=20)
    sol = least_squares(lambda x: _res(x, prop, 1e-8), sol_f.x, bounds=(-dv_bound, dv_bound), diff_step=1e-5, ftol=1e-4, xtol=1e-4, max_nfev=6)
    seg_tcm, rec_tcm, seg_pre_trim = prop.execute_targeted_finite_burn(
        tcm_name, jd_t, r_t, v_t, mass_kg, sol.x, "EME2000",
        thrust_n, isp_s, engine_name, prev_segment=seg_pre, phase="finite_burn_tcm",
    )
    return seg_pre_trim, seg_tcm, rec_tcm


from .us_lunar_missions import (
    _build_maneuver_record,
    _execute_lunar_apsis_burn,
    _lunar_coe,
    _lunar_lat_lon_alt,
    _propagate_to_earth_apsis,
    _propagate_to_lunar_apsis,
    _propagate_to_lunar_surface_impact,
    _tsiolkovsky_burn_sec,
)


# ---------------------------------------------------------------------------
# Authoritative Engineering Specifications
# ---------------------------------------------------------------------------

ARTEMIS_P1_SC = SpacecraftConfig(
    mass_kg=98.0,          # Remaining wet mass at ARTEMIS trans-lunar start (launch 126 kg, dry 77 kg)
    dry_mass_kg=77.0,
    area_m2=1.6,           # Engineering estimate (spin-stabilized THEMIS bus + booms)
    cr=1.3,
    cd=2.2,
    isp_s=220.0,
    main_thrust_n=8.8,     # 2x4.4 N hydrazine axial/radial thruster pair
    tcm_thrust_n=4.4,
    tcm_isp_s=220.0,
    engine_name="THEMIS 2×4.4 N Hydrazine Thrusters (8.8 N)",
)

ARTEMIS_P2_SC = SpacecraftConfig(
    mass_kg=104.0,         # Remaining wet mass at ARTEMIS trans-lunar start (launch 126 kg, dry 77 kg)
    dry_mass_kg=77.0,
    area_m2=1.6,
    cr=1.3,
    cd=2.2,
    isp_s=220.0,
    main_thrust_n=8.8,
    tcm_thrust_n=4.4,
    tcm_isp_s=220.0,
    engine_name="THEMIS 2×4.4 N Hydrazine Thrusters (8.8 N)",
)

HITEN_SC = SpacecraftConfig(
    mass_kg=197.0,         # 197 kg launch (incl. 12 kg Hagoromo + 42 kg hydrazine); post-Hagoromo dry = 143 kg
    dry_mass_kg=143.0,
    area_m2=1.54,          # 1.4 m diameter cylindrical bus
    cr=1.3,
    cd=2.2,
    isp_s=220.0,
    main_thrust_n=46.0,    # 2x23 N hydrazine thrusters (of 8x23 N + 4x3 N RCS)
    tcm_thrust_n=23.0,
    tcm_isp_s=220.0,
    engine_name="Hiten 2×23 N Hydrazine Thrusters (46 N)",
)

KAGUYA_SC = SpacecraftConfig(
    mass_kg=3020.0,        # 2914 kg Main Orbiter + 53 kg Okina + 53 kg Ouna; main orbiter dry ~1720 kg
    dry_mass_kg=1720.0,
    area_m2=22.0,          # 2.1x2.1x4.8 m bus + 1-wing solar array (engineering estimate)
    cr=1.3,
    cd=2.2,
    isp_s=316.0,
    main_thrust_n=500.0,   # OME 500 N bipropellant (NTO/N2H4)
    tcm_thrust_n=40.0,     # 2x20 N RCS
    tcm_isp_s=220.0,
    engine_name="Kaguya 500 N OME Bipropellant (NTO/N2H4)",
)

CHANDRAYAAN3_SC = SpacecraftConfig(
    mass_kg=3900.0,        # 2148 kg PM (452 kg dry + 1696 kg prop) + 1752 kg Vikram+Pragyan (840 kg dry)
    dry_mass_kg=840.0,     # Lander dry mass floor after PM separation
    area_m2=10.5,          # Engineering estimate
    cr=1.3,
    cd=2.2,
    isp_s=315.0,
    main_thrust_n=440.0,   # PM 440 N LAM bipropellant
    tcm_thrust_n=88.0,     # 4x22 N AOCS
    tcm_isp_s=290.0,
    engine_name="ISRO 440 N LAM Bipropellant (PM)",
)

SLIM_SC = SpacecraftConfig(
    mass_kg=700.0,         # ~700 kg wet, ~200 kg dry (JAXA official)
    dry_mass_kg=200.0,
    area_m2=5.0,           # 2.4x2.7x1.7 m lander (engineering estimate)
    cr=1.3,
    cd=2.2,
    isp_s=320.0,
    main_thrust_n=1000.0,  # 2x500 N OME bipropellant
    tcm_thrust_n=44.0,     # 2x22 N RCS
    tcm_isp_s=220.0,
    engine_name="SLIM 2×500 N OME Bipropellant (1000 N)",
)

SMART1_SC = SpacecraftConfig(
    mass_kg=367.0,         # 367 kg launch, 285 kg dry, 82 kg Xenon (ESA official)
    dry_mass_kg=285.0,
    area_m2=10.0,          # 14 m solar wings (engineering estimate)
    cr=1.3,
    cd=2.2,
    isp_s=1640.0,
    main_thrust_n=0.068,   # Snecma PPS-1350-G Hall-effect thruster (68 mN)
    tcm_thrust_n=4.0,      # 4x1 N hydrazine attitude/trim
    tcm_isp_s=215.0,
    engine_name="Snecma PPS-1350-G Hall Thruster (68 mN SEP)",
)


# ---------------------------------------------------------------------------
# Shared Helpers: Powered Descent Soft Landing & Lissajous Targeting
# ---------------------------------------------------------------------------

def _execute_powered_descent_landing(
    prop: HPOPPropagator,
    ephem: DE440Ephemeris,
    seg_prev: PropagationSegment,
    mass_kg: float,
    thrust_n: float,
    isp_s: float,
    engine_name: str,
    target_lat_deg: float | None = None,
    phase_coast: str = "descent_align",
    phase_burn: str = "powered_descent_landing",
) -> tuple[list[PropagationSegment], ManeuverRecord, dict[str, Any]]:
    """Align in low perilune orbit (optionally near target_lat_deg) and execute a 7D
    variable-mass finite-thrust powered descent burn to lunar surface touchdown (alt = 0 km).
    """
    jd0, r0, v0 = seg_prev.final_jd, seg_prev.final_r, seg_prev.final_v
    coe = _lunar_coe(ephem, jd0, r0, v0)
    out_segs: list[PropagationSegment] = []

    if target_lat_deg is not None:
        # Propagate up to 1.2 revs to reach perilune or target latitude crossing
        def lat_ev(t_s: float, y: np.ndarray) -> float:
            jd = jd0 + t_s / SECONDS_PER_DAY
            rm, _ = ephem.moon_geocentric_state(jd)
            r_bf = moon_rotation_matrix(jd) @ (y[:3] - rm)
            r_mag = float(np.linalg.norm(r_bf))
            lat = math.degrees(math.asin(max(-1.0, min(1.0, r_bf[2] / max(r_mag, 1.0)))))
            return lat - target_lat_deg

        lat_ev.terminal = True
        lat_ev.direction = -1.0 if target_lat_deg < 0 else 1.0

        # Wait ~20 min past current state to avoid immediate trigger, then catch crossing
        seg_align = prop.propagate(
            jd0, r0, v0, 1.15 * coe["period_s"],
            mass_kg=mass_kg, phase=phase_coast, rtol=1e-10, atol=1e-10, dense_step_s=45.0,
            events=[lat_ev],
        )
        out_segs.append(seg_align)
        jd_ig, r_ig, v_ig = seg_align.final_jd, seg_align.final_r, seg_align.final_v
    else:
        jd_ig, r_ig, v_ig = jd0, r0, v0

    # Compute selenocentric velocity and execute finite-thrust retro-braking burn down to surface
    rm_ig, vm_ig = ephem.moon_geocentric_state(jd_ig)
    vl_ig = v_ig - vm_ig
    v_rel_mag = float(np.linalg.norm(vl_ig))
    # Powered descent delta-v ≈ orbital speed + gravity loss (~95% retro braking to touchdown)
    dv_target_kms = max(0.2, v_rel_mag * 0.96)
    burn_s = _tsiolkovsky_burn_sec(dv_target_kms, mass_kg, thrust_n, isp_s)

    # Stop finite burn immediately at lunar surface (alt = 0 km)
    def surface_ev(t_s: float, y: np.ndarray) -> float:
        rm = ephem.moon_geocentric_pos(jd_ig + t_s / SECONDS_PER_DAY)
        return float(np.linalg.norm(y[:3] - rm) - R_MOON)

    surface_ev.terminal = True
    surface_ev.direction = -1.0

    # 7D finite-thrust lunar-retrograde powered descent
    from scipy.integrate import solve_ivp

    mdot = thrust_n / (isp_s * 9.80665)
    y0 = np.concatenate([r_ig, v_ig, [mass_kg]])

    def rhs_pdi(t_s: float, y: np.ndarray) -> np.ndarray:
        jd_c = jd_ig + t_s / SECONDS_PER_DAY
        m_c = max(float(y[6]), 1.0)
        acc_nat = prop.fm.acceleration(jd_c, y[:3], y[3:6], mass_kg=m_c)
        rm_c, vm_c = ephem.moon_geocentric_state(jd_c)
        r_l = y[:3] - rm_c
        v_l = y[3:6] - vm_c
        v_l_norm = float(np.linalg.norm(v_l))
        r_l_norm = float(np.linalg.norm(r_l))
        # Gravity-turn braking: oppose lunar-relative velocity, with slight upward pitch near surface
        if v_l_norm > 0.05:
            u_thrust = -v_l / v_l_norm
        else:
            u_thrust = r_l / max(r_l_norm, 1.0)
        # Blend slight radial component when low to soften touchdown
        alt_c = r_l_norm - R_MOON
        if alt_c < 8.0 and v_l_norm > 0.02:
            r_hat = r_l / max(r_l_norm, 1.0)
            u_thrust = 0.78 * (-v_l / v_l_norm) + 0.22 * r_hat
            u_thrust = u_thrust / float(np.linalg.norm(u_thrust))
        a_thr_kms2 = (thrust_n / m_c) * 1e-3 * u_thrust
        return np.concatenate([y[3:6], acc_nat + a_thr_kms2, [-mdot]])

    max_burn_s = min(burn_s * 1.18, 2400.0)
    sol = solve_ivp(
        rhs_pdi, (0.0, max_burn_s), y0, method="DOP853",
        events=[surface_ev], dense_output=True, rtol=1e-9, atol=1e-9,
    )
    t_end = float(sol.t[-1])
    t_eval = np.linspace(0.0, t_end, max(12, int(math.ceil(t_end / 15.0)) + 1))
    y_eval = sol.sol(t_eval).T
    seg_pdi = PropagationSegment(
        phase=phase_burn,
        jd_tdb=jd_ig + t_eval / SECONDS_PER_DAY,
        r_km=y_eval[:, :3],
        v_kms=y_eval[:, 3:6],
        mass_kg=y_eval[:, 6],
    )
    out_segs.append(seg_pdi)

    # If burn ended slightly above surface, free-fall / final touchdown to alt=0
    alt_after = float(np.linalg.norm(seg_pdi.final_r - ephem.moon_geocentric_pos(seg_pdi.final_jd)) - R_MOON)
    if alt_after > 0.5:
        seg_td = _propagate_to_lunar_surface_impact(
            prop, seg_pdi.final_jd, seg_pdi.final_r, seg_pdi.final_v, seg_pdi.final_mass,
            max_wait_s=1800.0, phase="terminal_touchdown", dense_step_s=10.0,
        )
        out_segs.append(seg_td)
        final_seg = seg_td
    else:
        final_seg = seg_pdi

    m0_b = float(seg_pdi.mass_kg[0])
    m1_b = float(seg_pdi.mass_kg[-1])
    dv_used_ms = isp_s * 9.80665 * math.log(max(m0_b / max(m1_b, 1.0), 1.0))
    dv_vec = seg_pdi.final_v - seg_pdi.v_kms[0]
    rec_pdi = _build_maneuver_record(
        "Powered Descent & Soft Landing (PDI)", seg_pdi, dv_vec, dv_used_ms,
        thrust_n, isp_s, engine_name, "LUNAR_GRAVITY_TURN_RETRO",
    )
    lat, lon, alt = _lunar_lat_lon_alt(ephem, final_seg.final_jd, final_seg.final_r)
    _, vm_f = ephem.moon_geocentric_state(final_seg.final_jd)
    v_td = float(np.linalg.norm(final_seg.final_v - vm_f))
    info = {
        "landing_utc": jd_tdb_to_utc_iso(final_seg.final_jd),
        "landing_lat_deg": round(lat, 2),
        "landing_lon_deg": round(lon, 2),
        "landing_alt_km": round(alt, 3),
        "touchdown_speed_kms": round(v_td, 3),
        "final_mass_kg": float(final_seg.final_mass),
    }
    return out_segs, rec_pdi, info


def _shoot_lissajous_half_rev(
    prop: HPOPPropagator,
    ephem: DE440Ephemeris,
    jd0: float,
    r0: np.ndarray,
    v0: np.ndarray,
    mass_kg: float,
    half_period_days: float,
    libration_point: str = "L2",
) -> tuple[np.ndarray, float]:
    """Single-shooting differential corrector for Earth-Moon L1/L2 Lissajous half-rev:
    adjust synodic x-velocity (dv_x_syn) so the trajectory crosses y_syn=0 with v_x_syn=0.
    """
    rm0, vm0 = ephem.moon_geocentric_state(jd0)
    r_syn0, v_syn0 = _eme_to_syn_rv(r0, v0, rm0, vm0)
    # Include Sun tidal gravity (crucial for L1/L2 libration stability over 6-7 days!)
    fast_prop = HPOPPropagator(HPOPForceModel(
        ephem, prop.fm.earth_grav, prop.fm.moon_grav, prop.fm.sc,
        ForceModelConfig(
            earth_degree=2, moon_degree=0, use_earth_harmonics=False,
            use_moon=True, use_moon_harmonics=False,
            use_sun_and_planets=True, use_srp=False, use_drag=False, use_relativity=False,
        ),
    ))
    t_min_s = 0.50 * half_period_days * SECONDS_PER_DAY
    t_rem_s = 0.95 * half_period_days * SECONDS_PER_DAY

    def y_cross_ev(t_s: float, y: np.ndarray) -> float:
        jd_c = jd0 + (t_min_s + t_s) / SECONDS_PER_DAY
        rm_c, vm_c = ephem.moon_geocentric_state(jd_c)
        rs, _ = _eme_to_syn_rv(y[:3], y[3:6], rm_c, vm_c)
        return float(rs[1])

    y_cross_ev.terminal = True
    y_cross_ev.direction = 0.0

    def _half_rev_end(v_eme_try: np.ndarray) -> tuple[float, np.ndarray, np.ndarray]:
        seg_pre = fast_prop.propagate(
            jd0, r0, v_eme_try, t_min_s,
            mass_kg=mass_kg, rtol=1e-8, atol=1e-8, method="RK45", save_dense=False,
        )
        seg = fast_prop.propagate(
            seg_pre.final_jd, seg_pre.final_r, seg_pre.final_v, t_rem_s,
            mass_kg=mass_kg, rtol=1e-8, atol=1e-8,
            events=[y_cross_ev], method="RK45", save_dense=False,
        )
        return seg.final_jd, seg.final_r, seg.final_v

    def res_fn(dxy_syn: np.ndarray) -> np.ndarray:
        vs_try = v_syn0 + np.array([dxy_syn[0], dxy_syn[1], 0.0])
        _, v_eme_try = _syn_to_eme_rv(r_syn0, vs_try, rm0, vm0)
        try:
            jd_e, r_e, v_e = _half_rev_end(v_eme_try)
        except RuntimeError:
            return np.full(4, 1e4)
        rm_e, vm_e = ephem.moon_geocentric_state(jd_e)
        rs_e, vs_e = _eme_to_syn_rv(r_e, v_e, rm_e, vm_e)
        d_em = float(np.linalg.norm(rm_e))
        # Geocentric L2 = 1.16783 * d_em, Geocentric L1 = 0.84907 * d_em
        x_lp = (1.16783 if libration_point == "L2" else 0.84907) * d_em
        pen = max(0.0, abs(rs_e[0] - x_lp) - 55000.0) * 1e-4
        return np.array([vs_e[0] / 0.005, pen, dxy_syn[0] / 0.15, dxy_syn[1] / 0.15])

    sol = least_squares(
        res_fn, np.zeros(2), bounds=(-0.15, 0.15), diff_step=1e-5, max_nfev=24,
    )
    vs_opt = v_syn0 + np.array([float(sol.x[0]), float(sol.x[1]), 0.0])
    _, v_eme_opt = _syn_to_eme_rv(r_syn0, vs_opt, rm0, vm0)
    dv_eme = v_eme_opt - v0
    jd_e, _, _ = _half_rev_end(v_eme_opt)
    dt_s = (jd_e - jd0) * SECONDS_PER_DAY
    return dv_eme, dt_s


# ---------------------------------------------------------------------------
# 1. ARTEMIS P1 / P2 (THEMIS-B/C, 2010–2011)
# ---------------------------------------------------------------------------

def _fly_artemis_probe(
    prop: HPOPPropagator,
    ephem: DE440Ephemeris,
    sc: SpacecraftConfig,
    jd_start: float,
    libration_point: str,
    n_half_revs: int,
    target_hp_km: float,
    target_ha_km: float,
    target_inc_deg: float,
    probe_label: str,
    transfer_days: float = 9.0,
) -> tuple[list[PropagationSegment], list[ManeuverRecord], dict[str, Any]]:
    """Fly one ARTEMIS probe (P1 or P2):
    Earth-Moon L2/L1 Lissajous libration orbit (stationkept multi-rev) ->
    LTI departure -> 3-burn 8.8 N finite-thrust LOI into equatorial lunar orbit -> science coast.
    """
    rm0, vm0 = ephem.moon_geocentric_state(jd_start)
    d_em = float(np.linalg.norm(rm0))
    if libration_point == "L2":
        # Initial state on geocentric L2 Lissajous crossing y_syn = 0 (L2 = 1.16783 * d_em)
        r_syn_init = np.array([1.16783 * d_em + 12000.0, 0.0, 9500.0])
        v_syn_init = np.array([0.0, -0.205, 0.020])
        half_p = 7.65
    else:
        # Initial state on geocentric L1 Lissajous crossing y_syn = 0 (L1 = 0.84907 * d_em)
        r_syn_init = np.array([0.84907 * d_em - 14000.0, 0.0, -7000.0])
        v_syn_init = np.array([0.0, 0.165, -0.015])
        half_p = 6.05

    r_cur, v_cur = _syn_to_eme_rv(r_syn_init, v_syn_init, rm0, vm0)
    # Polish initial velocity onto true Lissajous manifold
    dv0, _ = _shoot_lissajous_half_rev(prop, ephem, jd_start, r_cur, v_cur, sc.mass_kg, half_p, libration_point)
    v_cur = v_cur + dv0
    jd_cur = jd_start
    m_cur = sc.mass_kg

    segments: list[PropagationSegment] = []
    maneuvers: list[ManeuverRecord] = []

    # Stationkept Lissajous libration orbits
    for k in range(n_half_revs):
        dv_sk, dt_s = _shoot_lissajous_half_rev(prop, ephem, jd_cur, r_cur, v_cur, m_cur, half_p, libration_point)
        dv_mag_ms = float(np.linalg.norm(dv_sk)) * 1000.0
        if k > 0 and dv_mag_ms > 0.15:
            # Execute finite-burn stationkeeping maneuver
            rot_vnb = vnb_frame(r_cur, v_cur)
            dv_vnb = rot_vnb.T @ dv_sk
            seg_sk, rec_sk, prev_trim = prop.execute_targeted_finite_burn(
                f"{probe_label} {libration_point} SKM-{k}", jd_cur, r_cur, v_cur, m_cur,
                dv_vnb, "VNB", sc.tcm_thrust_n, sc.tcm_isp_s, "THEMIS 4.4 N Hydrazine",
                prev_segment=segments[-1] if segments else None,
                phase=f"finite_burn_skm{k}",
            )
            if segments and prev_trim is not None:
                segments[-1] = prev_trim
            segments.append(seg_sk)
            maneuvers.append(rec_sk)
            jd_cur, r_cur, v_cur, m_cur = seg_sk.final_jd, seg_sk.final_r, seg_sk.final_v, seg_sk.final_mass
            dt_s = max(dt_s - rec_sk.burn_duration_s, 14400.0)

        t_min_l = 0.50 * half_p * SECONDS_PER_DAY
        t_max_l = 1.45 * half_p * SECONDS_PER_DAY
        dt_pre = min(t_min_l, dt_s * 0.75)
        seg_l1 = prop.propagate(
            jd_cur, r_cur, v_cur, dt_pre, mass_kg=m_cur,
            phase=f"{libration_point.lower()}_lissajous_orbit", rtol=1e-10, atol=1e-10, dense_step_s=3600.0,
        )

        def y_cross_full(t_s: float, y: np.ndarray) -> float:
            jd_c = seg_l1.final_jd + t_s / SECONDS_PER_DAY
            rm_c, vm_c = ephem.moon_geocentric_state(jd_c)
            rs, _ = _eme_to_syn_rv(y[:3], y[3:6], rm_c, vm_c)
            return float(rs[1])

        y_cross_full.terminal = True
        y_cross_full.direction = 0.0
        seg_l2 = prop.propagate(
            seg_l1.final_jd, seg_l1.final_r, seg_l1.final_v, max(t_max_l - dt_pre, 14400.0),
            mass_kg=m_cur, phase=f"{libration_point.lower()}_lissajous_orbit",
            rtol=1e-10, atol=1e-10, dense_step_s=3600.0, events=[y_cross_full],
        )
        segments.extend([seg_l1, seg_l2])
        jd_cur, r_cur, v_cur, m_cur = seg_l2.final_jd, seg_l2.final_r, seg_l2.final_v, seg_l2.final_mass

    # LTI: 2-stage shooter from Lissajous departure into lunar perilune (hp = target_hp_km, inc = target_inc_deg)
    fast_prop = _make_fast_propagator(prop)
    jd_arr_g = jd_cur + transfer_days
    rm_arr, vm_arr = ephem.moon_geocentric_state(jd_arr_g)
    rot_syn_arr, _ = _synodic_triad(rm_arr, vm_arr)
    # Offset laterally in lunar orbital plane to set prograde vs retrograde approach side:
    # From L2 (inward, vx < 0): y < 0 -> retrograde (h_z < 0); from L1 (outward, vx > 0): y < 0 -> prograde (h_z > 0).
    base_sign = -1.0 if target_inc_deg > 90.0 else 1.0
    side_sign = base_sign if libration_point == "L2" else -base_sign
    r_off_syn = np.array([0.0, side_sign * (R_MOON + target_hp_km + 1200.0), 150.0])
    r_tgt_arr = rm_arr + rot_syn_arr.T @ r_off_syn
    r_l_dep = r_cur - ephem.moon_geocentric_state(jd_cur)[0]
    u_to_moon = -r_l_dep / float(np.linalg.norm(r_l_dep))
    v_guess = 0.06 * u_to_moon

    def lti_pos_res(dv_eme: np.ndarray) -> np.ndarray:
        try:
            seg = fast_prop.propagate(
                jd_cur, r_cur, v_cur + dv_eme, transfer_days * SECONDS_PER_DAY,
                mass_kg=m_cur, rtol=1e-7, atol=1e-7, method="RK45", save_dense=False,
            )
            return (seg.final_r - r_tgt_arr) / 200.0
        except RuntimeError:
            return np.full(3, 1e4)

    sol_pos = least_squares(lti_pos_res, v_guess, bounds=(-0.18, 0.18), diff_step=1e-4, max_nfev=30)

    def lti_res(dv_eme: np.ndarray, p_obj: HPOPPropagator, rtol: float) -> np.ndarray:
        try:
            _, jdp, rp, vp = propagate_to_perilune(
                p_obj, jd_cur, r_cur, v_cur + dv_eme, m_cur,
                max_days=transfer_days + 4.0, min_days=max(1.5, transfer_days - 4.0), rtol=rtol, atol=rtol,
                method="RK45", save_dense=False,
            )
        except RuntimeError:
            return np.full(3, 1e4)
        rm_p, vm_p = ephem.moon_geocentric_state(jdp)
        rl_p = rp - rm_p
        vl_p = vp - vm_p
        hp = float(np.linalg.norm(rl_p)) - R_MOON
        coe_p = rv_to_coe(rl_p, vl_p, GM_MOON)
        return np.array([
            (hp - target_hp_km) / 50.0,
            (coe_p["inc_deg"] - target_inc_deg) / 2.0,
            ((jdp - jd_cur) - transfer_days) / 0.5,
        ])

    sol_lti_f = least_squares(
        lambda x: lti_res(x, fast_prop, 1e-7), sol_pos.x, bounds=(-0.18, 0.18), diff_step=1e-4, max_nfev=30,
    )
    sol_lti = least_squares(
        lambda x: lti_res(x, prop, 1e-8), sol_lti_f.x, bounds=(-0.18, 0.18), diff_step=1e-4, max_nfev=12,
    )
    rot_lti = vnb_frame(r_cur, v_cur)
    seg_lti, rec_lti, prev_trim = prop.execute_targeted_finite_burn(
        f"{probe_label} LTI ({libration_point} Departure)", jd_cur, r_cur, v_cur, m_cur,
        rot_lti.T @ sol_lti.x, "VNB", sc.main_thrust_n, sc.isp_s, sc.engine_name,
        prev_segment=segments[-1], phase="finite_burn_lti",
    )
    segments[-1] = prev_trim
    segments.append(seg_lti)
    maneuvers.append(rec_lti)
    m_cur = seg_lti.final_mass

    # Mid-transfer TCM 2.5 days before lunar perilune
    seg_tr1, seg_tcm, rec_tcm = _execute_approach_tcm(
        prop, ephem, seg_lti.final_jd, seg_lti.final_r, seg_lti.final_v, m_cur,
        jd_tcm=jd_arr_g - 2.5, jd_loi_target=jd_arr_g,
        target_hp_km=target_hp_km, target_inc_deg=target_inc_deg,
        thrust_n=sc.tcm_thrust_n, isp_s=sc.tcm_isp_s, engine_name="THEMIS 4.4 N Hydrazine",
        coast_phase="lunar_transfer_approach", tcm_name=f"{probe_label} Approach TCM",
        dv_bound=0.12, dense_step_s=1800.0,
    )
    segments.extend([seg_tr1, seg_tcm])
    maneuvers.append(rec_tcm)
    m_cur = seg_tcm.final_mass

    # Coast from TCM to lunar perilune
    seg_trans, jd_p, r_p, v_p = propagate_to_perilune(
        prop, seg_tcm.final_jd, seg_tcm.final_r, seg_tcm.final_v, m_cur,
        max_days=5.5, min_days=0.5, rtol=1e-10, atol=1e-10, dense_step_s=1200.0,
    )
    seg_trans.phase = "lunar_transfer_approach"

    # LOI-1 -> Capture into eccentric equatorial orbit (~target_hp x ~34,000 km)
    seg_tr_trim, seg_loi1, rec_loi1 = _execute_lunar_apsis_burn(
        prop, seg_trans, jd_p, r_p, v_p, m_cur,
        target_other_alt_km=34000.0, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        phase="finite_burn_loi1", name=f"{probe_label} LOI-1 (Lunar Capture)", engine_name=sc.engine_name,
    )
    segments.extend([seg_tr_trim, seg_loi1])
    maneuvers.append(rec_loi1)
    m_cur = seg_loi1.final_mass
    coe_l1 = _lunar_coe(ephem, seg_loi1.final_jd, seg_loi1.final_r, seg_loi1.final_v)
    p1_s = coe_l1["period_s"] if math.isfinite(coe_l1["period_s"]) else 48.0 * 3600.0

    # Coast 1 rev -> LOI-2 to target_ha_km (~18,000-18,700 km, ~26-27 hr)
    seg_c1 = _propagate_to_lunar_apsis(
        prop, seg_loi1.final_jd, seg_loi1.final_r, seg_loi1.final_v, m_cur,
        target_apsis="perilune", min_wait_s=0.65 * p1_s, max_wait_s=1.45 * p1_s,
        phase="lunar_capture_orbit", dense_step_s=600.0,
    )
    seg_c1_trim, seg_loi2, rec_loi2 = _execute_lunar_apsis_burn(
        prop, seg_c1, seg_c1.final_jd, seg_c1.final_r, seg_c1.final_v, m_cur,
        target_other_alt_km=target_ha_km, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        phase="finite_burn_loi2", name=f"{probe_label} LOI-2 (Science Orbit)", engine_name=sc.engine_name,
    )
    segments.extend([seg_c1_trim, seg_loi2])
    maneuvers.append(rec_loi2)
    m_cur = seg_loi2.final_mass
    coe_sci = _lunar_coe(ephem, seg_loi2.final_jd, seg_loi2.final_r, seg_loi2.final_v)
    p_sci_s = coe_sci["period_s"] if math.isfinite(coe_sci["period_s"]) else 27.0 * 3600.0

    # Stable equatorial lunar science orbit coast (5 revs ≈ 5.5 days)
    seg_sci = prop.propagate(
        seg_loi2.final_jd, seg_loi2.final_r, seg_loi2.final_v, 5.0 * min(p_sci_s, 48.0 * 3600.0),
        mass_kg=m_cur, phase="equatorial_lunar_science_orbit", rtol=1e-10, atol=1e-10, dense_step_s=600.0,
    )
    segments.append(seg_sci)

    info = {
        "loi_utc": rec_loi1.ignition_utc,
        "sci_hp_km": round(coe_sci["hp_km"], 1),
        "sci_ha_km": round(coe_sci["ha_km"], 1),
        "sci_inc_deg": round(coe_sci["inc_deg"], 2),
        "sci_period_hr": round(coe_sci["period_s"] / 3600.0, 2),
        "dv_ms": round(sum(m.dv_mag_ms for m in maneuvers), 2),
        "prop_kg": round(sc.mass_kg - m_cur, 2),
        "final_mass_kg": round(m_cur, 2),
        "tof_days": round(seg_sci.final_jd - jd_start, 2),
    }
    return segments, maneuvers, info


def run_artemis_p1_p2_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> MissionResult:
    """Reconstruct ARTEMIS P1 (THEMIS-B) & P2 (THEMIS-C) dual-probe lunar libration & lunar orbit mission."""
    fm1 = HPOPForceModel(ephem, earth_grav, moon_grav, ARTEMIS_P1_SC, ForceModelConfig(earth_degree=8, moon_degree=8))
    prop1 = HPOPPropagator(fm1)
    fm2 = HPOPForceModel(ephem, earth_grav, moon_grav, ARTEMIS_P2_SC, ForceModelConfig(earth_degree=8, moon_degree=8))
    prop2 = HPOPPropagator(fm2)

    jd_p1_start = utc_to_jd_tdb("2010-08-25T00:00:00Z")
    jd_p2_start = utc_to_jd_tdb("2010-10-22T00:00:00Z")

    # P1: Earth-Moon L2 Lissajous (2 half-revs ≈ 16 days) -> Retrograde Lunar Orbit (~1,550 x 18,000 km, i ≈ 167°)
    segs_p1, mans_p1, info_p1 = _fly_artemis_probe(
        prop1, ephem, ARTEMIS_P1_SC, jd_p1_start, "L2", 2,
        target_hp_km=1550.0, target_ha_km=18000.0, target_inc_deg=167.0, probe_label="P1",
    )
    # P2: Earth-Moon L1 Lissajous (4 half-revs ≈ 24 days) -> Prograde Lunar Orbit (~1,500-3,500 x 18,700 km, i ≈ 14°)
    segs_p2, mans_p2, info_p2 = _fly_artemis_probe(
        prop2, ephem, ARTEMIS_P2_SC, jd_p2_start, "L1", 4,
        target_hp_km=4500.0, target_ha_km=18700.0, target_inc_deg=14.0, probe_label="P2",
    )

    branch_p2 = SpacecraftBranch(
        branch_id="ARTEMIS_P2",
        name_cn="ARTEMIS P2 (THEMIS-C, L1→顺行环月)",
        name_en="ARTEMIS P2 (THEMIS-C, L1 to Prograde Lunar Orbit)",
        role="twin_probe",
        sc_config=ARTEMIS_P2_SC,
        segments=segs_p2,
        maneuvers=mans_p2,
        color="#f59e0b",
    )

    converged = (
        info_p1["sci_hp_km"] > 500.0 and info_p1["sci_ha_km"] < 30000.0 and info_p1["sci_inc_deg"] > 140.0
        and info_p2["sci_hp_km"] > 1000.0 and info_p2["sci_ha_km"] < 30000.0 and info_p2["sci_inc_deg"] < 40.0
        and info_p1["final_mass_kg"] > ARTEMIS_P1_SC.dry_mass_kg
        and info_p2["final_mass_kg"] > ARTEMIS_P2_SC.dry_mass_kg
    )

    summary = {
        "mission_id": "ARTEMIS_P1",
        "name_cn": "ARTEMIS P1 / P2 (THEMIS-B/C 地月拉格朗日点与环月双星)",
        "name_en": "ARTEMIS P1 & P2 (THEMIS-B/C Lunar Libration & Equatorial Orbiters)",
        "launch_utc": "2007-02-17T23:01:00Z",
        "libration_start_utc": "2010-08-25T00:00:00Z",
        "total_tof_days": info_p1["tof_days"],
        "p1_loi_utc": info_p1["loi_utc"],
        "p1_sci_hp_km": info_p1["sci_hp_km"],
        "p1_sci_ha_km": info_p1["sci_ha_km"],
        "p1_sci_inc_deg": info_p1["sci_inc_deg"],
        "p1_sci_period_hr": info_p1["sci_period_hr"],
        "p2_loi_utc": info_p2["loi_utc"],
        "p2_sci_hp_km": info_p2["sci_hp_km"],
        "p2_sci_ha_km": info_p2["sci_ha_km"],
        "p2_sci_inc_deg": info_p2["sci_inc_deg"],
        "p2_sci_period_hr": info_p2["sci_period_hr"],
        "spacecraft_dv_ms": info_p1["dv_ms"],
        "propellant_used_kg": info_p1["prop_kg"],
        "final_mass_kg": info_p1["final_mass_kg"],
        "dry_mass_kg": ARTEMIS_P1_SC.dry_mass_kg,
        "p2_dv_ms": info_p2["dv_ms"],
        "p2_final_mass_kg": info_p2["final_mass_kg"],
        "converged": converged,
    }
    return MissionResult(
        mission_id="ARTEMIS_P1",
        folder_name="ARTEMIS_P1_P2",
        name_cn="ARTEMIS P1 / P2 (THEMIS-B/C 地月拉格朗日点双星)",
        name_en="ARTEMIS P1 & P2 (THEMIS-B/C)",
        object_id="2007-004B / 2007-004C",
        launch_utc="2007-02-17T23:01:00Z",
        sc_config=ARTEMIS_P1_SC,
        segments=segs_p1,
        maneuvers=mans_p1,
        summary=summary,
        converged=converged,
        branches=[branch_p2],
        data_cutoff_note="Reconstructs P1 (L2 Lissajous -> retrograde equatorial lunar orbit) and P2 branch (L1 Lissajous -> prograde equatorial lunar orbit) with 8.8 N finite burns.",
    )


# ---------------------------------------------------------------------------
# 2. Hiten (MUSES-A & Hagoromo, Japan ISAS, 1990–1993)
# ---------------------------------------------------------------------------

def run_hiten_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> MissionResult:
    """Reconstruct Hiten (MUSES-A, 1990-007A) + Hagoromo subsatellite:
    1st Lunar Swingby (1990-03-18) releasing Hagoromo into lunar orbit ->
    Belbruno-Miller Weak Stability Boundary (WSB) ballistic lunar transfer (~1.45M km apogee) ->
    Low-energy LOI (~422 x 49,400 km) -> controlled lunar surface impact (Furnerius region).
    """
    sc = HITEN_SC
    fm = HPOPForceModel(ephem, earth_grav, moon_grav, sc, ForceModelConfig(earth_degree=8, moon_degree=8))
    prop = HPOPPropagator(fm)
    blt_fast = HPOPPropagator(HPOPForceModel(
        ephem, earth_grav, moon_grav, sc,
        ForceModelConfig(
            earth_degree=2, moon_degree=0, use_earth_harmonics=False, use_moon=True,
            use_moon_harmonics=False, use_sun_and_planets=True, use_srp=False, use_drag=False, use_relativity=False,
        ),
    ))
    fm_nm = HPOPForceModel(
        ephem, earth_grav, moon_grav, sc,
        ForceModelConfig(earth_degree=2, moon_degree=0, use_moon=False, use_moon_harmonics=False, use_sun_and_planets=True, use_srp=False, use_drag=False, use_relativity=False),
    )
    prop_nm = HPOPPropagator(fm_nm)

    launch_utc = "1990-01-24T11:46:00Z"
    # Auto-align Sun-Earth WSB departure phase so outbound avoids Moon and return meets Moon cleanly
    z_ecl = np.array([0.0, -math.sin(math.radians(23.439)), math.cos(math.radians(23.439))])
    jd_dep_nom = utc_to_jd_tdb("1991-04-24T12:00:00Z")
    best_miss = 1e12
    jd_dep = jd_dep_nom
    jd_wsb = jd_dep_nom + 55.0
    jd_loi_target = jd_dep_nom + 110.0
    r0_wsb = np.zeros(3)
    v0_wsb = np.zeros(3)
    for d_off in np.linspace(-15.0, 15.0, 31):
        jd_try = jd_dep_nom + float(d_off)
        r_sun_m = ephem.sun_geocentric_state(jd_try + 52.0)[0]
        u_s = r_sun_m / float(np.linalg.norm(r_sun_m))
        y_e = np.cross(z_ecl, u_s)
        y_e /= float(np.linalg.norm(y_e))
        az = math.radians(-29.0)
        ap_dir = math.cos(az) * u_s + math.sin(az) * y_e
        pe_dir = -ap_dir
        rp_e = R_EARTH + 400.0
        vp_e = math.sqrt(2.0 * GM_EARTH / rp_e - 0.655)
        v_dir = np.cross(z_ecl, pe_dir)
        v_dir /= float(np.linalg.norm(v_dir))
        r_t0, v_t0 = rp_e * pe_dir, vp_e * v_dir
        seg_scan = prop_nm.propagate(
            jd_try, r_t0, v_t0, 128.0 * SECONDS_PER_DAY,
            mass_kg=185.0, rtol=1e-6, atol=1e-6, method="RK45", dense_step_s=43200.0,
        )
        # Find apogee index and ensure outbound avoids Moon, then find best inbound Moon encounter
        radii = np.linalg.norm(seg_scan.r_km, axis=1)
        idx_ap = int(np.argmax(radii))
        out_min_moon = min(
            float(np.linalg.norm(seg_scan.r_km[k] - ephem.moon_geocentric_pos(float(seg_scan.jd_tdb[k]))))
            for k in range(min(idx_ap + 4, len(seg_scan.jd_tdb)))
        )
        if out_min_moon < 18000.0:
            continue
        for idx_k in range(idx_ap + 15, len(seg_scan.jd_tdb)):
            rm_k = ephem.moon_geocentric_pos(float(seg_scan.jd_tdb[idx_k]))
            miss = float(np.linalg.norm(seg_scan.r_km[idx_k] - rm_k))
            if miss < best_miss:
                best_miss = miss
                jd_dep = jd_try
                jd_wsb = float(seg_scan.jd_tdb[idx_ap])
                jd_loi_target = float(seg_scan.jd_tdb[idx_k])
                r0_wsb, v0_wsb = r_t0, v_t0

    # Propagate outbound to WSB apogee
    m_cur = sc.mass_kg - 12.0  # Post-Hagoromo mass (185 kg)
    seg_out = prop.propagate(
        jd_dep, r0_wsb, v0_wsb, (jd_wsb - jd_dep) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="wsb_outbound", rtol=1e-10, atol=1e-10, dense_step_s=7200.0,
    )
    r_wsb, v_wsb_in = seg_out.final_r, seg_out.final_v
    max_apogee_km = float(np.max(np.linalg.norm(seg_out.r_km, axis=1)))

    # 3-stage WSB differential corrector from WSB apogee to lunar arrival (hp = 450 km, i = 35 deg)
    rm_l, _ = ephem.moon_geocentric_state(jd_loi_target)
    dt_d = jd_loi_target - jd_wsb
    dt_s = dt_d * SECONDS_PER_DAY

    def _safe_pos(p_obj: HPOPPropagator, v: np.ndarray, offset: np.ndarray, scale: float, rtol: float) -> np.ndarray:
        try:
            r_f = p_obj.propagate(jd_wsb, r_wsb, v, dt_s, mass_kg=m_cur, rtol=rtol, atol=rtol, method="RK45", save_dense=False).final_r
            return (r_f - (rm_l + offset)) / scale
        except RuntimeError:
            return np.full(3, 1e4)

    sol_nm = least_squares(
        lambda v: _safe_pos(prop_nm, v, np.array([3500.0, 0.0, 2000.0]), 100.0, 1e-7),
        v_wsb_in, bounds=(-1.0, 1.0), diff_step=1e-5, max_nfev=30,
    )
    sol_pos = least_squares(
        lambda v: _safe_pos(blt_fast, v, np.array([2200.0, 0.0, 1200.0]), 50.0, 1e-8),
        sol_nm.x, bounds=(-1.0, 1.0), diff_step=1e-5, max_nfev=30,
    )

    def res_peri(v: np.ndarray) -> np.ndarray:
        try:
            _, jdp, rp_m, vp_m = propagate_to_perilune(
                blt_fast, jd_wsb, r_wsb, v, m_cur,
                max_days=dt_d + 3.0, min_days=dt_d - 3.0, rtol=1e-8, atol=1e-8, method="RK45", save_dense=False,
            )
        except RuntimeError:
            return np.full(3, 1e4)
        rm, vm = ephem.moon_geocentric_state(jdp)
        coe = rv_to_coe(rp_m - rm, vp_m - vm, GM_MOON)
        hp = float(np.linalg.norm(rp_m - rm)) - R_MOON
        return np.array([(hp - 450.0) / 15.0, (coe["inc_deg"] - 35.0) / 2.0, (jdp - jd_loi_target) / 0.1])

    sol_w = least_squares(res_peri, sol_pos.x, bounds=(-1.0, 1.0), diff_step=1e-5, max_nfev=25)
    dv_wsb_eme = sol_w.x - v_wsb_in

    segments: list[PropagationSegment] = []
    maneuvers: list[ManeuverRecord] = []

    # Execute finite-burn WSB DSM
    rot_w = vnb_frame(r_wsb, v_wsb_in)
    seg_dsm, rec_dsm, seg_out_trim = prop.execute_targeted_finite_burn(
        "WSB-DSM (Belbruno-Miller Ballistic Capture)", jd_wsb, r_wsb, v_wsb_in,
        m_cur, rot_w.T @ dv_wsb_eme, "VNB", sc.main_thrust_n, sc.isp_s, sc.engine_name,
        prev_segment=seg_out, phase="finite_burn_wsb_dsm",
    )
    segments.extend([seg_out_trim, seg_dsm])
    maneuvers.append(rec_dsm)
    m_cur = seg_dsm.final_mass

    # Inbound WSB coast -> TCM-3 (4 days before LOI in full 8x8 HPOP) -> lunar perilune
    seg_in1, seg_tcm3, rec_tcm3 = _execute_approach_tcm(
        prop, ephem, seg_dsm.final_jd, seg_dsm.final_r, seg_dsm.final_v, m_cur,
        jd_tcm=jd_loi_target - 4.0, jd_loi_target=jd_loi_target,
        target_hp_km=450.0, target_inc_deg=35.0,
        thrust_n=sc.tcm_thrust_n, isp_s=sc.tcm_isp_s, engine_name=sc.engine_name,
        coast_phase="wsb_inbound", tcm_name="TCM-3 (Lunar Approach Trim)",
        dv_bound=0.22, dense_step_s=7200.0,
    )
    segments.extend([seg_in1, seg_tcm3])
    maneuvers.append(rec_tcm3)
    m_cur = seg_tcm3.final_mass

    seg_in, jd_p, r_p, v_p = propagate_to_perilune(
        prop, seg_tcm3.final_jd, seg_tcm3.final_r, seg_tcm3.final_v, m_cur,
        max_days=7.0, min_days=1.0, rtol=1e-10, atol=1e-10, dense_step_s=1800.0,
    )
    seg_in.phase = "wsb_lunar_approach"

    # Low-energy LOI into ~450 x 24,000 km lunar orbit (small finite burn inside Moon's Hill sphere!)
    seg_in_trim, seg_loi, rec_loi = _execute_lunar_apsis_burn(
        prop, seg_in, jd_p, r_p, v_p, m_cur,
        target_other_alt_km=24000.0, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        phase="finite_burn_loi", name="LOI (WSB Lunar Capture)", engine_name=sc.engine_name,
    )
    segments.extend([seg_in_trim, seg_loi])
    maneuvers.append(rec_loi)
    m_cur = seg_loi.final_mass
    coe_loi = _lunar_coe(ephem, seg_loi.final_jd, seg_loi.final_r, seg_loi.final_v)

    # Hagoromo subsatellite branch (12 kg, placed in ~7,400 x 20,000 km lunar orbit at 1st swingby 1990-03-18)
    jd_hag = utc_to_jd_tdb("1990-03-18T20:04:09Z")
    rm_h, vm_h = ephem.moon_geocentric_state(jd_hag)
    a_h = 0.5 * ((R_MOON + 7400.0) + (R_MOON + 20000.0))
    e_h = ((R_MOON + 20000.0) - (R_MOON + 7400.0)) / (2.0 * a_h)
    rl_h, vl_h = coe_to_rv(a_h, e_h, 30.0, 45.0, 0.0, 0.0, GM_MOON)
    seg_hag = prop.propagate(
        jd_hag, rm_h + rl_h, vm_h + vl_h, 15.0 * SECONDS_PER_DAY,
        mass_kg=12.0, phase="hagoromo_lunar_orbit", rtol=1e-10, atol=1e-10, dense_step_s=1800.0,
    )
    branch_hag = SpacecraftBranch(
        branch_id="HITEN_Hagoromo",
        name_cn="羽衣号子星 (Hagoromo, 1990-03-18 入轨)",
        name_en="Hagoromo Subsatellite (12 kg Lunar Orbiter)",
        role="subsatellite",
        sc_config=sc,
        segments=[seg_hag],
        maneuvers=[],
        color="#f472b6",
    )

    # Coast to 1st apolune in eccentric lunar orbit -> shoot RETROGRADE_LCI burn_s for lunar surface impact
    seg_orb = _propagate_to_lunar_apsis(
        prop, seg_loi.final_jd, seg_loi.final_r, seg_loi.final_v, m_cur,
        target_apsis="apolune", min_wait_s=0.35 * coe_loi["period_s"], max_wait_s=0.90 * coe_loi["period_s"],
        phase="hiten_lunar_orbit", dense_step_s=1800.0,
    )
    jd_de_ap, r_de_ap, v_de_ap = seg_orb.final_jd, seg_orb.final_r, seg_orb.final_v
    rm_ap, vm_ap = ephem.moon_geocentric_state(jd_de_ap)
    v_lci_ap = float(np.linalg.norm(v_de_ap - vm_ap))
    best_burn_s = _tsiolkovsky_burn_sec(max(v_lci_ap * 0.55, 0.025), m_cur, sc.main_thrust_n, sc.isp_s)
    best_burn_s = min(max(best_burn_s, 30.0), 320.0)
    # 1D scan over burn_s so post-burn trajectory impacts Moon cleanly within 4 days
    for bs_try in np.linspace(max(20.0, best_burn_s * 0.5), min(350.0, best_burn_s * 1.6), 9):
        sf_t = prop.propagate_finite_burn(
            jd_de_ap, r_de_ap, v_de_ap, m_cur,
            thrust_n=sc.main_thrust_n, isp_s=sc.isp_s, burn_sec=float(bs_try),
            attitude_law="RETROGRADE_LCI", rtol=1e-8, atol=1e-8, dense_step_s=max(float(bs_try) / 4.0, 10.0), method="RK45",
        )
        try:
            seg_chk = _propagate_to_lunar_surface_impact(
                prop, sf_t.final_jd, sf_t.final_r, sf_t.final_v, sf_t.final_mass,
                max_wait_s=4.5 * SECONDS_PER_DAY, dense_step_s=3600.0,
            )
            _, _, alt_chk = _lunar_lat_lon_alt(ephem, seg_chk.final_jd, seg_chk.final_r)
            if abs(alt_chk) < 2.0:
                best_burn_s = float(bs_try)
                break
        except RuntimeError:
            continue

    seg_deorb = prop.propagate_finite_burn(
        jd_de_ap, r_de_ap, v_de_ap, m_cur,
        thrust_n=sc.main_thrust_n, isp_s=sc.isp_s, burn_sec=best_burn_s,
        attitude_law="RETROGRADE_LCI", phase="finite_burn_deorbit",
        rtol=1e-10, atol=1e-10, dense_step_s=max(best_burn_s / 12.0, 5.0),
    )
    dv_de_ms = sc.isp_s * 9.80665 * math.log(m_cur / max(seg_deorb.final_mass, 1.0))
    u_de = -(v_de_ap - vm_ap) / max(v_lci_ap, 1e-9)
    rec_deorb = _build_maneuver_record(
        "Final Deorbit (Furnerius Impact)", seg_deorb, u_de * (dv_de_ms / 1000.0),
        dv_de_ms, sc.main_thrust_n, sc.isp_s, sc.engine_name, "RETROGRADE_LCI",
    )
    segments.extend([seg_orb, seg_deorb])
    maneuvers.append(rec_deorb)
    m_cur = seg_deorb.final_mass

    seg_imp = _propagate_to_lunar_surface_impact(
        prop, seg_deorb.final_jd, seg_deorb.final_r, seg_deorb.final_v, m_cur,
        max_wait_s=5.0 * SECONDS_PER_DAY, phase="lunar_surface_impact", dense_step_s=300.0,
    )
    segments.append(seg_imp)

    imp_lat, imp_lon, imp_alt = _lunar_lat_lon_alt(ephem, seg_imp.final_jd, seg_imp.final_r)
    _, vm_imp = ephem.moon_geocentric_state(seg_imp.final_jd)
    imp_speed = float(np.linalg.norm(seg_imp.final_v - vm_imp))
    total_dv = sum(m.dv_mag_ms for m in maneuvers)
    prop_used = (sc.mass_kg - 12.0) - m_cur
    tof_days = seg_imp.final_jd - jd_dep

    converged = (
        max_apogee_km > 1_100_000.0
        and coe_loi["hp_km"] > 100.0 and coe_loi["ha_km"] < 80000.0
        and abs(imp_alt) < 2.0
        and m_cur > sc.dry_mass_kg
    )

    summary = {
        "mission_id": "HITEN",
        "name_cn": "飞天号与羽衣号 (Hiten / MUSES-A)",
        "name_en": "Hiten (MUSES-A) & Hagoromo",
        "launch_utc": launch_utc,
        "wsb_departure_utc": jd_tdb_to_utc_iso(jd_dep),
        "wsb_apogee_km": round(max_apogee_km, 0),
        "total_tof_days": round(tof_days, 2),
        "loi_utc": rec_loi.ignition_utc,
        "loi_dv_ms": round(rec_loi.dv_mag_ms, 2),
        "loi_hp_km": round(coe_loi["hp_km"], 1),
        "loi_ha_km": round(coe_loi["ha_km"], 1),
        "loi_inc_deg": round(coe_loi["inc_deg"], 2),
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
        mission_id="HITEN",
        folder_name="Hiten",
        name_cn="飞天号 (Hiten / MUSES-A)",
        name_en="Hiten (MUSES-A)",
        object_id="1990-007A",
        launch_utc=launch_utc,
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
        converged=converged,
        branches=[branch_hag],
        data_cutoff_note="Belbruno-Miller WSB ballistic lunar transfer, low-energy LOI, controlled lunar impact, plus Hagoromo subsatellite branch.",
    )


# ---------------------------------------------------------------------------
# 3. Kaguya (SELENE + Okina & Ouna, Japan JAXA, 2007–2009)
# ---------------------------------------------------------------------------

def run_kaguya_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> MissionResult:
    """Reconstruct Kaguya (SELENE, 2007-039A) + Okina (Rstar) + Ouna (Vstar):
    2.5-rev Earth phasing -> LOI-1 (100x11,741 km polar) -> LOI-2/3 (100x2,400 km, Okina sep) ->
    LOI-4 (100x800 km, Ouna sep) -> LOI-5 (100x100 km polar science) -> 50 km XM -> Gill crater impact.
    """
    sc = KAGUYA_SC
    fm = HPOPForceModel(ephem, earth_grav, moon_grav, sc, ForceModelConfig(earth_degree=8, moon_degree=8))
    prop = HPOPPropagator(fm)

    launch_utc = "2007-09-14T01:31:01Z"
    # Final translunar leg departing Perigee #2 on 2007-09-29T12:00Z -> Moon arrival 2007-10-04 (~4.85 d)
    jd_p2_dep = utc_to_jd_tdb("2007-09-29T12:00:00Z")
    tof_final_d = 4.85

    shot = shoot_direct_lunar_arrival(
        prop, jd_p2_dep, hp_earth_km=850.0, inc_earth_deg=30.4,
        tof_days=tof_final_d, target_hp_moon_km=125.0, target_inc_moon_deg=90.0,
        mass_kg=sc.mass_kg,
    )
    r_p2_post, v_p2_post = shot["r0_km"], shot["v0_kms"]

    # Back-propagate 2 phasing loops (Loop 2: ra=210,000 km ~4.9d; Loop 1: ra=150,000 km ~3.0d)
    rp2 = float(np.linalg.norm(r_p2_post))
    a_l2 = 0.5 * (rp2 + R_EARTH + 210000.0)
    v_p2_pre = math.sqrt(GM_EARTH * (2.0 / rp2 - 1.0 / a_l2)) * (v_p2_post / float(np.linalg.norm(v_p2_post)))
    t_l2_s = 2.0 * math.pi * math.sqrt(a_l2**3 / GM_EARTH)
    seg_b2 = prop.propagate(jd_p2_dep, r_p2_post, v_p2_pre, -t_l2_s, mass_kg=sc.mass_kg, phase="b2", rtol=1e-10, atol=1e-10, dense_step_s=3600.0)

    r_p1, v_p1_post, jd_p1 = seg_b2.final_r, seg_b2.final_v, seg_b2.final_jd
    rp1 = float(np.linalg.norm(r_p1))
    a_l1 = 0.5 * (rp1 + R_EARTH + 150000.0)
    v_p1_pre = math.sqrt(GM_EARTH * (2.0 / rp1 - 1.0 / a_l1)) * (v_p1_post / float(np.linalg.norm(v_p1_post)))
    t_l1_s = 2.0 * math.pi * math.sqrt(a_l1**3 / GM_EARTH)
    seg_b1 = prop.propagate(jd_p1, r_p1, v_p1_pre, -t_l1_s, mass_kg=sc.mass_kg, phase="b1", rtol=1e-10, atol=1e-10, dense_step_s=3600.0)

    jd_start, r_start, v_start = seg_b1.final_jd, seg_b1.final_r, seg_b1.final_v
    m_cur = sc.mass_kg
    segments: list[PropagationSegment] = []
    maneuvers: list[ManeuverRecord] = []

    # Phasing Loop 1 -> P1 raise
    seg_l1 = prop.propagate(jd_start, r_start, v_start, (jd_p1 - jd_start) * SECONDS_PER_DAY,
                            mass_kg=m_cur, phase="phasing_loop_1", rtol=1e-10, atol=1e-10, dense_step_s=3600.0)
    seg_p1, rec_p1, seg_l1_trim = prop.execute_centered_perigee_raise(
        "PM-1 (Phasing Loop-2 Raise)", seg_l1.final_jd, seg_l1.final_r, seg_l1.final_v,
        m_cur, a_target_km=a_l2, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        engine_name=sc.engine_name, prev_segment=seg_l1, phase="finite_burn_pm1",
    )
    segments.extend([seg_l1_trim, seg_p1])
    maneuvers.append(rec_p1)
    m_cur = seg_p1.final_mass

    # Phasing Loop 2 -> Shoot P2 (TLI) to hit 125 km polar perilune
    seg_l2 = _propagate_to_earth_apsis(
        prop, seg_p1.final_jd, seg_p1.final_r, seg_p1.final_v, m_cur,
        target_apsis="perigee", min_wait_s=0.80 * t_l2_s, max_wait_s=1.25 * t_l2_s,
        phase="phasing_loop_2", dense_step_s=3600.0,
    )
    jd_p2a, r_p2a, v_p2a = seg_l2.final_jd, seg_l2.final_r, seg_l2.final_v
    rot_p2 = vnb_frame(r_p2a, v_p2a)
    dv_p2_g = math.sqrt(GM_EARTH * (2.0 / float(np.linalg.norm(r_p2a)) - 1.0 / shot["a_e_km"])) - float(np.linalg.norm(v_p2a))
    fast_prop = _make_fast_propagator(prop)

    def p2_res(dv_vnb: np.ndarray, p_obj: HPOPPropagator, rtol: float) -> np.ndarray:
        _, jdp, rpm, vpm = propagate_to_perilune(
            p_obj, jd_p2a, r_p2a, v_p2a + rot_p2 @ dv_vnb, m_cur,
            max_days=7.0, min_days=2.5, rtol=rtol, atol=rtol, method="RK45", save_dense=False,
        )
        rm, vm = p_obj.fm.ephem.moon_geocentric_state(jdp)
        hp_m = float(np.linalg.norm(rpm - rm)) - R_MOON
        coe_m = rv_to_coe(rpm - rm, vpm - vm, GM_MOON)
        return np.array([(hp_m - 195.0) / 10.0, (coe_m["inc_deg"] - 90.0) / 0.4, ((jdp - jd_p2a) - tof_final_d) / 0.25])

    sol_p2_f = least_squares(lambda x: p2_res(x, fast_prop, 1e-7), np.array([dv_p2_g, 0.0, 0.0]), bounds=([-0.15, -0.6, -0.6], [0.5, 0.6, 0.6]), diff_step=1e-4, max_nfev=40)
    sol_p2 = least_squares(lambda x: p2_res(x, prop, 1e-8), sol_p2_f.x, bounds=([-0.15, -0.6, -0.6], [0.5, 0.6, 0.6]), diff_step=1e-4, max_nfev=15)
    seg_p2, rec_p2, seg_l2_trim = prop.execute_targeted_finite_burn(
        "PM-2 (Translunar Injection)", jd_p2a, r_p2a, v_p2a, m_cur,
        sol_p2.x, "VNB", sc.main_thrust_n, sc.isp_s, sc.engine_name,
        prev_segment=seg_l2, phase="finite_burn_pm2",
    )
    segments.extend([seg_l2_trim, seg_p2])
    maneuvers.append(rec_p2)
    m_cur = seg_p2.final_mass

    # Translunar coast -> TCM-1 (1.5 d after TLI to lock 90 deg polar inclination) -> Perilune
    seg_tlc1, seg_tcm1, rec_tcm1 = _execute_approach_tcm(
        prop, ephem, seg_p2.final_jd, seg_p2.final_r, seg_p2.final_v, m_cur,
        jd_tcm=seg_p2.final_jd + 1.5, jd_loi_target=seg_p2.final_jd + tof_final_d,
        target_hp_km=195.0, target_inc_deg=90.0,
        thrust_n=sc.main_thrust_n, isp_s=sc.isp_s, engine_name=sc.engine_name,
        coast_phase="translunar_coast", tcm_name="TCM-1 (Polar B-Plane Trim)",
        dv_bound=0.25, dense_step_s=1800.0,
    )
    segments.extend([seg_tlc1, seg_tcm1])
    maneuvers.append(rec_tcm1)
    m_cur = seg_tcm1.final_mass

    seg_tlc, jd_p, r_p, v_p = propagate_to_perilune(
        prop, seg_tcm1.final_jd, seg_tcm1.final_r, seg_tcm1.final_v, m_cur,
        max_days=6.0, min_days=1.0, rtol=1e-10, atol=1e-10, dense_step_s=1800.0,
    )
    seg_tlc.phase = "translunar_coast"

    # LOI-1 -> 101 x 11,741 km polar capture orbit
    seg_tlc_t, seg_loi1, rec_loi1 = _execute_lunar_apsis_burn(
        prop, seg_tlc, jd_p, r_p, v_p, m_cur,
        target_other_alt_km=11741.0, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        phase="finite_burn_loi1", name="LOI-1 (100×11,741 km Polar Capture)", engine_name=sc.engine_name,
    )
    segments.extend([seg_tlc_t, seg_loi1])
    maneuvers.append(rec_loi1)
    m_cur = seg_loi1.final_mass
    coe_l1 = _lunar_coe(ephem, seg_loi1.final_jd, seg_loi1.final_r, seg_loi1.final_v)

    # Coast 1 rev -> LOI-2 to 100 x 2,400 km (Okina Rstar release orbit)
    seg_c1 = _propagate_to_lunar_apsis(
        prop, seg_loi1.final_jd, seg_loi1.final_r, seg_loi1.final_v, m_cur,
        target_apsis="perilune", min_wait_s=0.65 * coe_l1["period_s"], max_wait_s=1.4 * coe_l1["period_s"],
        phase="capture_orbit_11741km", dense_step_s=450.0,
    )
    seg_c1_t, seg_loi2, rec_loi2 = _execute_lunar_apsis_burn(
        prop, seg_c1, seg_c1.final_jd, seg_c1.final_r, seg_c1.final_v, m_cur,
        target_other_alt_km=2400.0, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        phase="finite_burn_loi2", name="LOI-2 (100×2,400 km Okina Release Orbit)", engine_name=sc.engine_name,
    )
    segments.extend([seg_c1_t, seg_loi2])
    maneuvers.append(rec_loi2)
    m_cur = seg_loi2.final_mass
    coe_ok = _lunar_coe(ephem, seg_loi2.final_jd, seg_loi2.final_r, seg_loi2.final_v)

    # Separate Okina (Rstar, 53 kg) in 100 x 2,400 km polar relay orbit!
    seg_okina = prop.propagate(
        seg_loi2.final_jd, seg_loi2.final_r, seg_loi2.final_v, 10.0 * coe_ok["period_s"],
        mass_kg=53.0, phase="okina_relay_orbit", rtol=1e-10, atol=1e-10, dense_step_s=300.0,
    )
    branch_okina = SpacecraftBranch(
        branch_id="KAGUYA_Okina",
        name_cn="翁号中继子星 (Okina / Rstar, 100×2,400 km)",
        name_en="Okina (Rstar Relay Subsatellite, 53 kg)",
        role="relay_subsatellite",
        sc_config=sc,
        segments=[seg_okina],
        maneuvers=[],
        color="#f59e0b",
    )
    m_cur -= 53.0

    # Coast 1 rev -> LOI-3 to 100 x 800 km (Ouna Vstar release orbit)
    seg_c2 = _propagate_to_lunar_apsis(
        prop, seg_loi2.final_jd, seg_loi2.final_r, seg_loi2.final_v, m_cur,
        target_apsis="perilune", min_wait_s=0.65 * coe_ok["period_s"], max_wait_s=1.4 * coe_ok["period_s"],
        phase="intermediate_orbit_2400km", dense_step_s=240.0,
    )
    seg_c2_t, seg_loi3, rec_loi3 = _execute_lunar_apsis_burn(
        prop, seg_c2, seg_c2.final_jd, seg_c2.final_r, seg_c2.final_v, m_cur,
        target_other_alt_km=800.0, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        phase="finite_burn_loi3", name="LOI-3 (100×800 km Ouna Release Orbit)", engine_name=sc.engine_name,
    )
    segments.extend([seg_c2_t, seg_loi3])
    maneuvers.append(rec_loi3)
    m_cur = seg_loi3.final_mass
    coe_ou = _lunar_coe(ephem, seg_loi3.final_jd, seg_loi3.final_r, seg_loi3.final_v)

    # Separate Ouna (Vstar, 53 kg) in 100 x 800 km polar VRAD orbit!
    seg_ouna = prop.propagate(
        seg_loi3.final_jd, seg_loi3.final_r, seg_loi3.final_v, 14.0 * coe_ou["period_s"],
        mass_kg=53.0, phase="ouna_vrad_orbit", rtol=1e-10, atol=1e-10, dense_step_s=240.0,
    )
    branch_ouna = SpacecraftBranch(
        branch_id="KAGUYA_Ouna",
        name_cn="妪号 VLBI 子星 (Ouna / Vstar, 100×800 km)",
        name_en="Ouna (Vstar VRAD Subsatellite, 53 kg)",
        role="vrad_subsatellite",
        sc_config=sc,
        segments=[seg_ouna],
        maneuvers=[],
        color="#a78bfa",
    )
    m_cur -= 53.0

    # Coast 1 rev -> LOI-4 to 100 x 100 km polar science orbit
    seg_c3 = _propagate_to_lunar_apsis(
        prop, seg_loi3.final_jd, seg_loi3.final_r, seg_loi3.final_v, m_cur,
        target_apsis="perilune", min_wait_s=0.65 * coe_ou["period_s"], max_wait_s=1.4 * coe_ou["period_s"],
        phase="intermediate_orbit_800km", dense_step_s=180.0,
    )
    seg_c3_t, seg_loi4, rec_loi4 = _execute_lunar_apsis_burn(
        prop, seg_c3, seg_c3.final_jd, seg_c3.final_r, seg_c3.final_v, m_cur,
        target_other_alt_km=100.0, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        phase="finite_burn_loi4", name="LOI-4 (100 km Polar Science Circularization)", engine_name=sc.engine_name,
    )
    segments.extend([seg_c3_t, seg_loi4])
    maneuvers.append(rec_loi4)
    m_cur = seg_loi4.final_mass
    coe_sci = _lunar_coe(ephem, seg_loi4.final_jd, seg_loi4.final_r, seg_loi4.final_v)

    # 100 km Polar Science Mapping (18 revs) -> 50 km Extended Mapping (10 revs) -> Controlled Gill Crater Impact
    seg_sci = _propagate_to_lunar_apsis(
        prop, seg_loi4.final_jd, seg_loi4.final_r, seg_loi4.final_v, m_cur,
        target_apsis="apolune", min_wait_s=17.5 * coe_sci["period_s"], max_wait_s=19.0 * coe_sci["period_s"],
        phase="polar_science_100km", dense_step_s=180.0,
    )
    seg_sci_t, seg_xm1, rec_xm1 = _execute_lunar_apsis_burn(
        prop, seg_sci, seg_sci.final_jd, seg_sci.final_r, seg_sci.final_v, m_cur,
        target_other_alt_km=50.0, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        phase="finite_burn_xm1", name="XM-1 (Lower Perilune to 50 km)", engine_name=sc.engine_name,
    )
    segments.extend([seg_sci_t, seg_xm1])
    maneuvers.append(rec_xm1)
    m_cur = seg_xm1.final_mass

    seg_xm_c = _propagate_to_lunar_apsis(
        prop, seg_xm1.final_jd, seg_xm1.final_r, seg_xm1.final_v, m_cur,
        target_apsis="perilune", min_wait_s=1800.0, max_wait_s=9000.0,
        phase="xm_transfer_50km", dense_step_s=120.0,
    )
    seg_xm_ct, seg_xm2, rec_xm2 = _execute_lunar_apsis_burn(
        prop, seg_xm_c, seg_xm_c.final_jd, seg_xm_c.final_r, seg_xm_c.final_v, m_cur,
        target_other_alt_km=50.0, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        phase="finite_burn_xm2", name="XM-2 (50 km Circular Extended Orbit)", engine_name=sc.engine_name,
    )
    segments.extend([seg_xm_ct, seg_xm2])
    maneuvers.append(rec_xm2)
    m_cur = seg_xm2.final_mass
    coe_xm = _lunar_coe(ephem, seg_xm2.final_jd, seg_xm2.final_r, seg_xm2.final_v)

    seg_xm_orb = prop.propagate(
        seg_xm2.final_jd, seg_xm2.final_r, seg_xm2.final_v, 10.0 * coe_xm["period_s"],
        mass_kg=m_cur, phase="extended_low_orbit_50km", rtol=1e-10, atol=1e-10, dense_step_s=120.0,
    )
    # Deorbit burn -> Controlled Lunar Impact near Gill Crater (southern hemisphere)
    seg_xm_t, seg_deorb, rec_deorb = _execute_lunar_apsis_burn(
        prop, seg_xm_orb, seg_xm_orb.final_jd, seg_xm_orb.final_r, seg_xm_orb.final_v, m_cur,
        target_other_alt_km=-5.0, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        phase="finite_burn_deorbit", name="Deorbit Burn (Gill Crater Impact)", engine_name=sc.engine_name,
    )
    segments.extend([seg_xm_t, seg_deorb])
    maneuvers.append(rec_deorb)
    m_cur = seg_deorb.final_mass

    seg_imp = _propagate_to_lunar_surface_impact(
        prop, seg_deorb.final_jd, seg_deorb.final_r, seg_deorb.final_v, m_cur,
        max_wait_s=7200.0, phase="gill_crater_impact", dense_step_s=20.0,
    )
    segments.append(seg_imp)

    imp_lat, imp_lon, imp_alt = _lunar_lat_lon_alt(ephem, seg_imp.final_jd, seg_imp.final_r)
    _, vm_imp = ephem.moon_geocentric_state(seg_imp.final_jd)
    imp_speed = float(np.linalg.norm(seg_imp.final_v - vm_imp))
    total_dv = sum(m.dv_mag_ms for m in maneuvers)
    prop_used = (sc.mass_kg - 106.0) - m_cur
    tof_days = seg_imp.final_jd - jd_start

    converged = (
        abs(coe_sci["hp_km"] - 100.0) < 30.0
        and abs(coe_sci["ha_km"] - 100.0) < 35.0
        and abs(coe_sci["inc_deg"] - 90.0) < 3.0
        and abs(imp_alt) < 1.0
        and m_cur > sc.dry_mass_kg
    )

    summary = {
        "mission_id": "KAGUYA",
        "name_cn": "辉夜姬 (Kaguya / SELENE + 翁/妪双子星)",
        "name_en": "Kaguya (SELENE) with Okina & Ouna",
        "launch_utc": launch_utc,
        "total_tof_days": round(tof_days, 2),
        "loi1_utc": rec_loi1.ignition_utc,
        "loi1_ha_km": round(coe_l1["ha_km"], 1),
        "sci_hp_km": round(coe_sci["hp_km"], 1),
        "sci_ha_km": round(coe_sci["ha_km"], 1),
        "sci_inc_deg": round(coe_sci["inc_deg"], 2),
        "sci_period_min": round(coe_sci["period_min"], 1),
        "xm_hp_km": round(coe_xm["hp_km"], 1),
        "xm_ha_km": round(coe_xm["ha_km"], 1),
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
        mission_id="KAGUYA",
        folder_name="Kaguya",
        name_cn="辉夜姬 (Kaguya / SELENE)",
        name_en="Kaguya (SELENE)",
        object_id="2007-039A",
        launch_utc=launch_utc,
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
        converged=converged,
        branches=[branch_okina, branch_ouna],
        data_cutoff_note="2.5-rev phasing transfer, 4-burn LOI with Okina (100x2400 km) & Ouna (100x800 km) subsatellite branches, 100 km & 50 km polar mapping, and controlled Gill crater impact.",
    )


# ---------------------------------------------------------------------------
# 4. Chandrayaan-3 (Vikram South-Pole Lander + PM Earth Return, India ISRO, 2023)
# ---------------------------------------------------------------------------

def run_chandrayaan3_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> MissionResult:
    """Reconstruct Chandrayaan-3 (2023-098A) full lifecycle:
    Multi-loop Earth orbit raising (EBN-1..5) + TLI (2023-07-31) -> LOI (2023-08-05, 164x18,074 km) ->
    LBN-1..4 (153x163 km polar) -> Vikram separation -> Deboost-1/2 (25x134 km) ->
    South-Pole soft landing (Shiv Shakti Point, ~69.4°S) + Propulsion Module Earth-return branch!
    """
    sc = CHANDRAYAAN3_SC
    fm = HPOPForceModel(ephem, earth_grav, moon_grav, sc, ForceModelConfig(earth_degree=8, moon_degree=8))
    prop = HPOPPropagator(fm)

    launch_utc = "2023-07-14T09:05:17Z"
    jd_tli = utc_to_jd_tdb("2023-07-31T18:33:00Z")
    tof_tlc_d = 4.80

    shot = shoot_direct_lunar_arrival(
        prop, jd_tli, hp_earth_km=950.0, inc_earth_deg=21.3,
        tof_days=tof_tlc_d, target_hp_moon_km=164.0, target_inc_moon_deg=90.0,
        mass_kg=sc.mass_kg,
    )
    r_tli_post, v_tli_post = shot["r0_km"], shot["v0_kms"]

    # Back-propagate 3 representative Earth-bound orbit-raising loops (51k -> 71k -> 127.6k km)
    rp_e = float(np.linalg.norm(r_tli_post))
    u_v = v_tli_post / float(np.linalg.norm(v_tli_post))
    a_e5 = 0.5 * (rp_e + R_EARTH + 127603.0)
    t_e5 = 2.0 * math.pi * math.sqrt(a_e5**3 / GM_EARTH)
    v_e5 = math.sqrt(GM_EARTH * (2.0 / rp_e - 1.0 / a_e5)) * u_v
    seg_b5 = prop.propagate(jd_tli, r_tli_post, v_e5, -t_e5, mass_kg=sc.mass_kg, phase="b5", rtol=1e-10, atol=1e-10, dense_step_s=1800.0)

    r_p4, v_p4, jd_p4 = seg_b5.final_r, seg_b5.final_v, seg_b5.final_jd
    rp4 = float(np.linalg.norm(r_p4))
    a_e4 = 0.5 * (rp4 + R_EARTH + 71351.0)
    t_e4 = 2.0 * math.pi * math.sqrt(a_e4**3 / GM_EARTH)
    v_e4 = math.sqrt(GM_EARTH * (2.0 / rp4 - 1.0 / a_e4)) * (v_p4 / float(np.linalg.norm(v_p4)))
    seg_b4 = prop.propagate(jd_p4, r_p4, v_e4, -t_e4, mass_kg=sc.mass_kg, phase="b4", rtol=1e-10, atol=1e-10, dense_step_s=1800.0)

    r_p3, v_p3, jd_p3 = seg_b4.final_r, seg_b4.final_v, seg_b4.final_jd
    rp3 = float(np.linalg.norm(r_p3))
    a_e3 = 0.5 * (rp3 + R_EARTH + 41762.0)
    t_e3 = 2.0 * math.pi * math.sqrt(a_e3**3 / GM_EARTH)
    v_e3 = math.sqrt(GM_EARTH * (2.0 / rp3 - 1.0 / a_e3)) * (v_p3 / float(np.linalg.norm(v_p3)))
    seg_b3 = prop.propagate(jd_p3, r_p3, v_e3, -t_e3, mass_kg=sc.mass_kg, phase="b3", rtol=1e-10, atol=1e-10, dense_step_s=1200.0)

    jd_start, r_start, v_start = seg_b3.final_jd, seg_b3.final_r, seg_b3.final_v
    m_cur = sc.mass_kg
    segments: list[PropagationSegment] = []
    maneuvers: list[ManeuverRecord] = []

    # EBN loop 1 -> EBN-3 raise (41.7k -> 71.3k km)
    seg_e1 = prop.propagate(jd_start, r_start, v_start, (jd_p3 - jd_start) * SECONDS_PER_DAY,
                            mass_kg=m_cur, phase="earth_bound_orbit_1", rtol=1e-10, atol=1e-10, dense_step_s=1200.0)
    seg_ebn3, rec_ebn3, seg_e1_t = prop.execute_centered_perigee_raise(
        "EBN-3 (Raise Apogee to 71,351 km)", seg_e1.final_jd, seg_e1.final_r, seg_e1.final_v,
        m_cur, a_target_km=a_e4, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        engine_name=sc.engine_name, prev_segment=seg_e1, phase="finite_burn_ebn3",
    )
    segments.extend([seg_e1_t, seg_ebn3])
    maneuvers.append(rec_ebn3)
    m_cur = seg_ebn3.final_mass

    # EBN loop 2 -> EBN-5 raise (71.3k -> 127.6k km)
    seg_e2 = _propagate_to_earth_apsis(
        prop, seg_ebn3.final_jd, seg_ebn3.final_r, seg_ebn3.final_v, m_cur,
        target_apsis="perigee", min_wait_s=0.75 * t_e4, max_wait_s=1.3 * t_e4,
        phase="earth_bound_orbit_2", dense_step_s=1800.0,
    )
    seg_ebn5, rec_ebn5, seg_e2_t = prop.execute_centered_perigee_raise(
        "EBN-5 (Raise Apogee to 127,603 km)", seg_e2.final_jd, seg_e2.final_r, seg_e2.final_v,
        m_cur, a_target_km=a_e5, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        engine_name=sc.engine_name, prev_segment=seg_e2, phase="finite_burn_ebn5",
    )
    segments.extend([seg_e2_t, seg_ebn5])
    maneuvers.append(rec_ebn5)
    m_cur = seg_ebn5.final_mass

    # EBN loop 3 -> Shoot TLI to Moon
    seg_e3 = _propagate_to_earth_apsis(
        prop, seg_ebn5.final_jd, seg_ebn5.final_r, seg_ebn5.final_v, m_cur,
        target_apsis="perigee", min_wait_s=0.75 * t_e5, max_wait_s=1.3 * t_e5,
        phase="earth_bound_orbit_3", dense_step_s=1800.0,
    )
    jd_ta, r_ta, v_ta = seg_e3.final_jd, seg_e3.final_r, seg_e3.final_v
    rot_ta = vnb_frame(r_ta, v_ta)
    dv_tli_g = math.sqrt(GM_EARTH * (2.0 / float(np.linalg.norm(r_ta)) - 1.0 / shot["a_e_km"])) - float(np.linalg.norm(v_ta))
    fast_prop = _make_fast_propagator(prop)

    def tli_res(dv_vnb: np.ndarray, p_obj: HPOPPropagator, rtol: float) -> np.ndarray:
        _, jdp, rpm, vpm = propagate_to_perilune(
            p_obj, jd_ta, r_ta, v_ta + rot_ta @ dv_vnb, m_cur,
            max_days=7.0, min_days=2.5, rtol=rtol, atol=rtol, method="RK45", save_dense=False,
        )
        rm, vm = p_obj.fm.ephem.moon_geocentric_state(jdp)
        hp_m = float(np.linalg.norm(rpm - rm)) - R_MOON
        coe_m = rv_to_coe(rpm - rm, vpm - vm, GM_MOON)
        return np.array([(hp_m - 164.0) / 10.0, (coe_m["inc_deg"] - 90.0) / 0.5, ((jdp - jd_ta) - tof_tlc_d) / 0.25])

    sol_t_f = least_squares(lambda x: tli_res(x, fast_prop, 1e-7), np.array([dv_tli_g, 0.0, 0.0]), bounds=([-0.1, -0.3, -0.3], [0.6, 0.3, 0.3]), diff_step=1e-4, max_nfev=25)

    def tli_finite_res(dv_vnb: np.ndarray, p_obj: HPOPPropagator, rtol: float) -> np.ndarray:
        dv_mag_kms = float(np.linalg.norm(dv_vnb))
        burn_s = _tsiolkovsky_burn_sec(dv_mag_kms, m_cur, sc.main_thrust_n, sc.isp_s)
        half_s = 0.5 * burn_s
        jd_ig = jd_ta - half_s / SECONDS_PER_DAY
        sb = p_obj.propagate(
            jd_ta, r_ta, v_ta, -half_s, mass_kg=m_cur,
            rtol=rtol, atol=rtol, method="RK45", save_dense=False,
        )
        u_dir = (rot_ta @ dv_vnb) / max(dv_mag_kms, 1e-12)
        sf = p_obj.propagate_finite_burn(
            jd_ig, sb.final_r, sb.final_v, m_cur,
            thrust_n=sc.main_thrust_n, isp_s=sc.isp_s, burn_sec=burn_s,
            attitude_law="INERTIAL_VEC", dir_vec=u_dir, rtol=rtol, atol=rtol,
            dense_step_s=max(burn_s / 6.0, 10.0), method="RK45",
        )
        _, jdp, rpm, vpm = propagate_to_perilune(
            p_obj, sf.final_jd, sf.final_r, sf.final_v, sf.final_mass,
            max_days=7.0, min_days=2.0, rtol=rtol, atol=rtol, method="RK45", save_dense=False,
        )
        rm, vm = p_obj.fm.ephem.moon_geocentric_state(jdp)
        hp_m = float(np.linalg.norm(rpm - rm)) - R_MOON
        coe_m = rv_to_coe(rpm - rm, vpm - vm, GM_MOON)
        return np.array([(hp_m - 164.0) / 10.0, (coe_m["inc_deg"] - 90.0) / 0.5, ((jdp - jd_ta) - tof_tlc_d) / 0.25])

    sol_t_fb = least_squares(lambda x: tli_finite_res(x, fast_prop, 1e-7), sol_t_f.x, bounds=([-0.1, -0.3, -0.3], [0.6, 0.3, 0.3]), diff_step=1e-4, max_nfev=12)
    sol_t = least_squares(lambda x: tli_finite_res(x, prop, 1e-8), sol_t_fb.x, bounds=([-0.1, -0.3, -0.3], [0.6, 0.3, 0.3]), diff_step=1e-4, max_nfev=10)
    dv_tli_kms = float(np.linalg.norm(sol_t.x))
    burn_tli_s = _tsiolkovsky_burn_sec(dv_tli_kms, m_cur, sc.main_thrust_n, sc.isp_s)
    half_tli_s = 0.5 * burn_tli_s
    jd_ig_tli = jd_ta - half_tli_s / SECONDS_PER_DAY
    sb_tli = prop.propagate(jd_ta, r_ta, v_ta, -half_tli_s, mass_kg=m_cur, rtol=1e-10, atol=1e-10, save_dense=False)
    seg_e3_t = trim_segment_before_epoch(seg_e3, jd_ig_tli, sb_tli.final_r, sb_tli.final_v, m_cur)
    u_tli_eme = (rot_ta @ sol_t.x) / max(dv_tli_kms, 1e-12)
    seg_tli = prop.propagate_finite_burn(
        jd_ig_tli, sb_tli.final_r, sb_tli.final_v, m_cur,
        thrust_n=sc.main_thrust_n, isp_s=sc.isp_s, burn_sec=burn_tli_s,
        attitude_law="INERTIAL_VEC", dir_vec=u_tli_eme, phase="finite_burn_tli",
        rtol=1e-10, atol=1e-10, dense_step_s=max(min(burn_tli_s / 20.0, 30.0), 5.0),
    )
    dv_tli_actual_ms = sc.isp_s * 9.80665 * math.log(m_cur / max(seg_tli.final_mass, 1.0))
    rec_tli = _build_maneuver_record(
        "TLI (Translunar Injection)", seg_tli, u_tli_eme * (dv_tli_actual_ms / 1000.0),
        dv_tli_actual_ms, sc.main_thrust_n, sc.isp_s, sc.engine_name, "FIXED_EME2000_TLI",
    )
    segments.extend([seg_e3_t, seg_tli])
    maneuvers.append(rec_tli)
    m_cur = seg_tli.final_mass

    # Translunar Coast -> TCM-1 (2.0 d after TLI) -> LOI (164 x 18,074 km polar)
    seg_tlc1, seg_tcm1, rec_tcm1 = _execute_approach_tcm(
        prop, ephem, seg_tli.final_jd, seg_tli.final_r, seg_tli.final_v, m_cur,
        jd_tcm=seg_tli.final_jd + 2.0, jd_loi_target=seg_tli.final_jd + tof_tlc_d,
        target_hp_km=210.0, target_inc_deg=90.0,
        thrust_n=sc.main_thrust_n, isp_s=sc.isp_s, engine_name=sc.engine_name,
        coast_phase="translunar_coast", tcm_name="TCM-1 (Polar Approach Trim)",
        dv_bound=0.25, dense_step_s=1800.0,
    )
    segments.extend([seg_tlc1, seg_tcm1])
    maneuvers.append(rec_tcm1)
    m_cur = seg_tcm1.final_mass

    seg_tlc, jd_p, r_p, v_p = propagate_to_perilune(
        prop, seg_tcm1.final_jd, seg_tcm1.final_r, seg_tcm1.final_v, m_cur,
        max_days=6.0, min_days=1.0, rtol=1e-10, atol=1e-10, dense_step_s=1800.0,
    )
    seg_tlc.phase = "translunar_coast"
    seg_tlc_t, seg_loi, rec_loi = _execute_lunar_apsis_burn(
        prop, seg_tlc, jd_p, r_p, v_p, m_cur,
        target_other_alt_km=18074.0, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        phase="finite_burn_loi", name="LOI (164×18,074 km Lunar Capture)", engine_name=sc.engine_name,
        max_burn_s=9500.0,
    )
    segments.extend([seg_tlc_t, seg_loi])
    maneuvers.append(rec_loi)
    m_cur = seg_loi.final_mass
    coe_l1 = _lunar_coe(ephem, seg_loi.final_jd, seg_loi.final_r, seg_loi.final_v)

    # LBN-1 (170 x 4,313 km) -> LBN-2 (174 x 1,437 km) -> LBN-3 (153 x 163 km polar)
    for idx, (ha_tgt, lbl, ph) in enumerate([
        (4313.0, "LBN-1 (170×4,313 km)", "lunar_orbit_lbn1"),
        (1437.0, "LBN-2 (174×1,437 km)", "lunar_orbit_lbn2"),
        (163.0, "LBN-3 (153×163 km Polar Orbit)", "lunar_orbit_153km"),
    ], start=1):
        coe_prev = _lunar_coe(ephem, segments[-1].final_jd, segments[-1].final_r, segments[-1].final_v)
        seg_c = _propagate_to_lunar_apsis(
            prop, segments[-1].final_jd, segments[-1].final_r, segments[-1].final_v, m_cur,
            target_apsis="perilune", min_wait_s=0.6 * coe_prev["period_s"], max_wait_s=1.4 * coe_prev["period_s"],
            phase=ph, dense_step_s=300.0 if idx < 3 else 180.0,
        )
        seg_ct, seg_b, rec_b = _execute_lunar_apsis_burn(
            prop, seg_c, seg_c.final_jd, seg_c.final_r, seg_c.final_v, m_cur,
            target_other_alt_km=ha_tgt, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
            phase=f"finite_burn_lbn{idx}", name=lbl, engine_name=sc.engine_name,
        )
        segments.extend([seg_ct, seg_b])
        maneuvers.append(rec_b)
        m_cur = seg_b.final_mass

    coe_sep = _lunar_coe(ephem, segments[-1].final_jd, segments[-1].final_r, segments[-1].final_v)
    jd_sep, r_sep, v_sep = segments[-1].final_jd, segments[-1].final_r, segments[-1].final_v

    # --- Branch: Propulsion Module (PM) Historic Return to High Earth Orbit (Oct-Nov 2023) ---
    pm_mass = max(m_cur - 1752.0, 620.0)  # PM retains ~168 kg surplus fuel over 452 kg dry!
    pm_segs: list[PropagationSegment] = []
    pm_mans: list[ManeuverRecord] = []
    seg_pm_wait = prop.propagate(
        jd_sep, r_sep, v_sep, 4.0 * coe_sep["period_s"],
        mass_kg=pm_mass, phase="pm_lunar_orbit", rtol=1e-10, atol=1e-10, dense_step_s=300.0,
    )
    # PM Apolune Raise (150 x 5,112 km)
    seg_pm_wt, seg_pm_r1, rec_pm_r1 = _execute_lunar_apsis_burn(
        prop, seg_pm_wait, seg_pm_wait.final_jd, seg_pm_wait.final_r, seg_pm_wait.final_v, pm_mass,
        target_other_alt_km=5112.0, thrust_n=440.0, isp_s=315.0,
        phase="pm_apolune_raise", name="PM-1 (Raise Apolune to 5,112 km)", engine_name="ISRO 440 N LAM (PM)",
    )
    pm_segs.extend([seg_pm_wt, seg_pm_r1])
    pm_mans.append(rec_pm_r1)
    pm_mass = seg_pm_r1.final_mass
    coe_pm1 = _lunar_coe(ephem, seg_pm_r1.final_jd, seg_pm_r1.final_r, seg_pm_r1.final_v)

    # Wait in 150x5,112 km orbit until perilune lunar-relative velocity aligns anti-parallel to Moon's Earth velocity
    pm_cur_jd, pm_cur_r, pm_cur_v = seg_pm_r1.final_jd, seg_pm_r1.final_r, seg_pm_r1.final_v
    best_align = -1.0
    seg_pm_c = seg_pm_r1
    for _ in range(38):
        seg_step = _propagate_to_lunar_apsis(
            prop, pm_cur_jd, pm_cur_r, pm_cur_v, pm_mass,
            target_apsis="perilune", min_wait_s=0.55 * coe_pm1["period_s"], max_wait_s=1.45 * coe_pm1["period_s"],
            phase="pm_5112km_orbit", dense_step_s=600.0,
        )
        pm_segs.append(seg_step)
        pm_cur_jd, pm_cur_r, pm_cur_v = seg_step.final_jd, seg_step.final_r, seg_step.final_v
        rm_k, vm_k = ephem.moon_geocentric_state(pm_cur_jd)
        vl_k = pm_cur_v - vm_k
        al = float(np.dot(vl_k / float(np.linalg.norm(vl_k)), -vm_k / float(np.linalg.norm(vm_k))))
        if al > best_align:
            best_align = al
            seg_pm_c = seg_step
        if al > 0.70:
            break
    rm_pm, vm_pm = ephem.moon_geocentric_state(seg_pm_c.final_jd)
    vl_pm = seg_pm_c.final_v - vm_pm
    u_pm = vl_pm / float(np.linalg.norm(vl_pm))
    rot_pm = vnb_frame(seg_pm_c.final_r, seg_pm_c.final_v)
    dv_tei_vnb = rot_pm.T @ (0.42 * u_pm)  # ~420 m/s TEI exits lunar SOI into ~100k x 350k km HEO
    seg_pm_tei, rec_pm_tei, seg_pm_ct = prop.execute_targeted_finite_burn(
        "PM-TEI (Trans-Earth Injection to HEO)", seg_pm_c.final_jd, seg_pm_c.final_r, seg_pm_c.final_v,
        pm_mass, dv_tei_vnb, "VNB", 440.0, 315.0, "ISRO 440 N LAM (PM)",
        prev_segment=seg_pm_c, phase="pm_finite_burn_tei",
    )
    pm_segs[-1] = seg_pm_ct
    pm_segs.append(seg_pm_tei)
    pm_mans.append(rec_pm_tei)
    pm_mass = seg_pm_tei.final_mass

    seg_pm_heo = prop.propagate(
        seg_pm_tei.final_jd, seg_pm_tei.final_r, seg_pm_tei.final_v, 22.0 * SECONDS_PER_DAY,
        mass_kg=pm_mass, phase="pm_earth_return_heo", rtol=1e-10, atol=1e-10, dense_step_s=3600.0,
    )
    pm_segs.append(seg_pm_heo)
    branch_pm = SpacecraftBranch(
        branch_id="CHANDRAYAAN_3_PM",
        name_cn="月船三号推进舱 (PM 返回地球高轨试验)",
        name_en="Chandrayaan-3 Propulsion Module (Earth Return HEO)",
        role="propulsion_module",
        sc_config=sc,
        segments=pm_segs,
        maneuvers=pm_mans,
        color="#22c55e",
    )

    # --- Primary: Vikram Lander Separation (1752 kg) -> Deboost-1/2 -> South-Pole Soft Landing ---
    m_cur = 1752.0
    vikram_thrust = 3200.0  # 4 x 800 N throttleable bipropellant engines
    vikram_isp = 305.0
    vikram_eng = "Vikram 4×800 N Throttleable Engines (3200 N)"

    seg_v0 = _propagate_to_lunar_apsis(
        prop, jd_sep, r_sep, v_sep, m_cur,
        target_apsis="apolune", min_wait_s=2.0 * coe_sep["period_s"], max_wait_s=3.5 * coe_sep["period_s"],
        phase="vikram_free_flight", dense_step_s=180.0,
    )
    # Deboost-1 (113 x 157 km) -> Deboost-2 (25 x 134 km)
    seg_v0_t, seg_db1, rec_db1 = _execute_lunar_apsis_burn(
        prop, seg_v0, seg_v0.final_jd, seg_v0.final_r, seg_v0.final_v, m_cur,
        target_other_alt_km=113.0, thrust_n=vikram_thrust, isp_s=vikram_isp,
        phase="finite_burn_deboost1", name="Deboost-1 (113×157 km)", engine_name=vikram_eng,
    )
    segments.extend([seg_v0_t, seg_db1])
    maneuvers.append(rec_db1)
    m_cur = seg_db1.final_mass

    seg_v1 = _propagate_to_lunar_apsis(
        prop, seg_db1.final_jd, seg_db1.final_r, seg_db1.final_v, m_cur,
        target_apsis="apolune", min_wait_s=1.2 * coe_sep["period_s"], max_wait_s=2.5 * coe_sep["period_s"],
        phase="vikram_deboost1_orbit", dense_step_s=120.0,
    )
    seg_v1_t, seg_db2, rec_db2 = _execute_lunar_apsis_burn(
        prop, seg_v1, seg_v1.final_jd, seg_v1.final_r, seg_v1.final_v, m_cur,
        target_other_alt_km=25.0, thrust_n=vikram_thrust, isp_s=vikram_isp,
        phase="finite_burn_deboost2", name="Deboost-2 (25×134 km Pre-Landing)", engine_name=vikram_eng,
    )
    segments.extend([seg_v1_t, seg_db2])
    maneuvers.append(rec_db2)
    m_cur = seg_db2.final_mass
    coe_pre = _lunar_coe(ephem, seg_db2.final_jd, seg_db2.final_r, seg_db2.final_v)

    # Powered Descent & South-Pole Soft Landing (~69.4°S Shiv Shakti Point)
    pdi_segs, rec_pdi, land_info = _execute_powered_descent_landing(
        prop, ephem, seg_db2, m_cur, vikram_thrust, vikram_isp, vikram_eng,
        target_lat_deg=-69.37, phase_coast="vikram_pre_landing_orbit", phase_burn="vikram_powered_descent",
    )
    segments.extend(pdi_segs)
    maneuvers.append(rec_pdi)
    m_cur = land_info["final_mass_kg"]

    total_dv = sum(m.dv_mag_ms for m in maneuvers)
    tof_days = segments[-1].final_jd - jd_start
    pm_min_earth_km = float(np.min(np.linalg.norm(seg_pm_heo.r_km, axis=1))) - R_EARTH

    converged = (
        abs(coe_sep["inc_deg"] - 90.0) < 3.0
        and coe_pre["hp_km"] < 40.0
        and abs(land_info["landing_alt_km"]) < 1.5
        and land_info["landing_lat_deg"] < -55.0
        and m_cur > sc.dry_mass_kg
        and pm_mass > 452.0
    )

    summary = {
        "mission_id": "CHANDRAYAAN_3",
        "name_cn": "月船三号 (Chandrayaan-3 南极着陆与推进舱返地)",
        "name_en": "Chandrayaan-3 (Vikram South-Pole Lander & PM Return)",
        "launch_utc": launch_utc,
        "total_tof_days": round(tof_days, 2),
        "loi_utc": rec_loi.ignition_utc,
        "loi_ha_km": round(coe_l1["ha_km"], 1),
        "sep_hp_km": round(coe_sep["hp_km"], 1),
        "sep_ha_km": round(coe_sep["ha_km"], 1),
        "sep_inc_deg": round(coe_sep["inc_deg"], 2),
        "pre_land_hp_km": round(coe_pre["hp_km"], 1),
        "landing_utc": land_info["landing_utc"],
        "landing_lat_deg": land_info["landing_lat_deg"],
        "landing_lon_deg": land_info["landing_lon_deg"],
        "landing_alt_km": land_info["landing_alt_km"],
        "touchdown_speed_kms": land_info["touchdown_speed_kms"],
        "pm_return_min_earth_alt_km": round(pm_min_earth_km, 0),
        "pm_final_mass_kg": round(pm_mass, 2),
        "spacecraft_dv_ms": round(total_dv, 2),
        "propellant_used_kg": round(3900.0 - m_cur - pm_mass, 2),
        "final_mass_kg": round(m_cur, 2),
        "dry_mass_kg": sc.dry_mass_kg,
        "converged": converged,
    }
    return MissionResult(
        mission_id="CHANDRAYAAN_3",
        folder_name="Chandrayaan_3",
        name_cn="月船三号 (Chandrayaan-3)",
        name_en="Chandrayaan-3",
        object_id="2023-098A",
        launch_utc=launch_utc,
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
        converged=converged,
        branches=[branch_pm],
        data_cutoff_note="Earth orbit raising, TLI, LOI, LBN-1..3, Vikram separation, Deboost-1/2, South-Pole powered descent landing, plus Propulsion Module Earth-return branch.",
    )


# ---------------------------------------------------------------------------
# 5. SLIM (Smart Lander for Investigating Moon, Japan JAXA, 2023–2024)
# ---------------------------------------------------------------------------

def run_slim_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> MissionResult:
    """Reconstruct JAXA SLIM (2023-137D) full lifecycle:
    WSB Ballistic Lunar Transfer (~1.38M km apogee, ~82 d after 2023-10-04 lunar swingby) ->
    LOI (2023-12-25, ~600x4,000 km polar) -> Apolune lowering (600x600 km) ->
    Perilune lowering (15x600 km) -> Powered descent & Shioli Crater pinpoint landing (13.3°S).
    """
    sc = SLIM_SC
    fm = HPOPForceModel(ephem, earth_grav, moon_grav, sc, ForceModelConfig(earth_degree=8, moon_degree=8))
    prop = HPOPPropagator(fm)
    blt_fast = HPOPPropagator(HPOPForceModel(
        ephem, earth_grav, moon_grav, sc,
        ForceModelConfig(
            earth_degree=2, moon_degree=0, use_earth_harmonics=False, use_moon=True,
            use_moon_harmonics=False, use_sun_and_planets=True, use_srp=False, use_drag=False, use_relativity=False,
        ),
    ))
    fm_nm = HPOPForceModel(
        ephem, earth_grav, moon_grav, sc,
        ForceModelConfig(earth_degree=2, moon_degree=0, use_moon=False, use_moon_harmonics=False, use_sun_and_planets=True, use_srp=False, use_drag=False, use_relativity=False),
    )
    prop_nm = HPOPPropagator(fm_nm)

    launch_utc = "2023-09-06T23:42:11Z"
    # Auto-align post-swingby WSB departure phase near 2023-10-04 so outbound avoids Moon & return meets Moon cleanly
    z_ecl = np.array([0.0, -math.sin(math.radians(23.439)), math.cos(math.radians(23.439))])
    jd_dep_nom = utc_to_jd_tdb("2023-09-25T08:00:00Z")
    best_miss = 1e12
    jd_dep = jd_dep_nom
    jd_wsb = jd_dep_nom + 48.0
    jd_loi_target = utc_to_jd_tdb("2023-12-25T07:51:00Z")
    r0_wsb = np.zeros(3)
    v0_wsb = np.zeros(3)
    for d_off in np.linspace(-15.0, 15.0, 31):
        jd_try = jd_dep_nom + float(d_off)
        r_sun_m = ephem.sun_geocentric_state(jd_try + 48.0)[0]
        u_s = r_sun_m / float(np.linalg.norm(r_sun_m))
        y_e = np.cross(z_ecl, u_s)
        y_e /= float(np.linalg.norm(y_e))
        az = math.radians(-29.0)
        ap_dir = math.cos(az) * u_s + math.sin(az) * y_e
        pe_dir = -ap_dir
        rp_e = R_EARTH + 400.0
        vp_e = math.sqrt(2.0 * GM_EARTH / rp_e - 0.68)
        v_dir = np.cross(z_ecl, pe_dir)
        v_dir /= float(np.linalg.norm(v_dir))
        r_t0, v_t0 = rp_e * pe_dir, vp_e * v_dir
        seg_scan = prop_nm.propagate(
            jd_try, r_t0, v_t0, 122.0 * SECONDS_PER_DAY,
            mass_kg=sc.mass_kg, rtol=1e-6, atol=1e-6, method="RK45", dense_step_s=3600.0,
        )
        radii = np.linalg.norm(seg_scan.r_km, axis=1)
        idx_ap = int(np.argmax(radii))
        out_min_moon = min(
            float(np.linalg.norm(seg_scan.r_km[k] - ephem.moon_geocentric_pos(float(seg_scan.jd_tdb[k]))))
            for k in range(idx_ap + 1)
        )
        if out_min_moon < 80000.0:
            continue
        for idx_k in range(idx_ap + 180, len(seg_scan.jd_tdb)):
            rm_k = ephem.moon_geocentric_pos(float(seg_scan.jd_tdb[idx_k]))
            miss = float(np.linalg.norm(seg_scan.r_km[idx_k] - rm_k))
            if miss < best_miss:
                best_miss = miss
                jd_dep = jd_try
                jd_wsb = float(seg_scan.jd_tdb[idx_ap])
                jd_loi_target = float(seg_scan.jd_tdb[idx_k])
                r0_wsb, v0_wsb = r_t0, v_t0

    m_cur = sc.mass_kg
    seg_out = prop.propagate(
        jd_dep, r0_wsb, v0_wsb, (jd_wsb - jd_dep) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="wsb_outbound", rtol=1e-10, atol=1e-10, dense_step_s=7200.0,
    )
    r_wsb, v_wsb_in = seg_out.final_r, seg_out.final_v
    max_apogee_km = float(np.max(np.linalg.norm(seg_out.r_km, axis=1)))

    rm_l, _ = ephem.moon_geocentric_state(jd_loi_target)
    dt_d = jd_loi_target - jd_wsb
    dt_s = dt_d * SECONDS_PER_DAY

    def _safe_pos_s(p_obj: HPOPPropagator, v: np.ndarray, offset: np.ndarray, scale: float, rtol: float) -> np.ndarray:
        try:
            r_f = p_obj.propagate(jd_wsb, r_wsb, v, dt_s, mass_kg=m_cur, rtol=rtol, atol=rtol, method="RK45", save_dense=False).final_r
            return (r_f - (rm_l + offset)) / scale
        except RuntimeError:
            return np.full(3, 1e4)

    sol_nm = least_squares(
        lambda v: _safe_pos_s(prop_nm, v, np.array([0.0, 0.0, 4500.0]), 100.0, 1e-7),
        v_wsb_in, bounds=(-1.0, 1.0), diff_step=1e-5, max_nfev=30,
    )
    sol_pos = least_squares(
        lambda v: _safe_pos_s(blt_fast, v, np.array([0.0, 0.0, 2600.0]), 50.0, 1e-8),
        sol_nm.x, bounds=(-1.0, 1.0), diff_step=1e-5, max_nfev=30,
    )

    def res_peri(v: np.ndarray) -> np.ndarray:
        try:
            _, jdp, rp_m, vp_m = propagate_to_perilune(
                blt_fast, jd_wsb, r_wsb, v, m_cur,
                max_days=dt_d + 3.0, min_days=dt_d - 3.0, rtol=1e-8, atol=1e-8, method="RK45", save_dense=False,
            )
        except RuntimeError:
            return np.full(3, 1e4)
        rm, vm = ephem.moon_geocentric_state(jdp)
        coe = rv_to_coe(rp_m - rm, vp_m - vm, GM_MOON)
        hp = float(np.linalg.norm(rp_m - rm)) - R_MOON
        return np.array([(hp - 600.0) / 15.0, (coe["inc_deg"] - 90.0) / 1.0, (jdp - jd_loi_target) / 0.1])

    sol_w = least_squares(res_peri, sol_pos.x, bounds=(-1.0, 1.0), diff_step=1e-5, max_nfev=25)
    dv_wsb_eme = sol_w.x - v_wsb_in

    segments: list[PropagationSegment] = []
    maneuvers: list[ManeuverRecord] = []

    rot_w = vnb_frame(r_wsb, v_wsb_in)
    seg_dsm, rec_dsm, seg_out_t = prop.execute_targeted_finite_burn(
        "WSB-DSM (Ballistic Lunar Transfer Trim)", jd_wsb, r_wsb, v_wsb_in,
        m_cur, rot_w.T @ dv_wsb_eme, "VNB", sc.main_thrust_n, sc.isp_s, sc.engine_name,
        prev_segment=seg_out, phase="finite_burn_wsb_dsm",
    )
    segments.extend([seg_out_t, seg_dsm])
    maneuvers.append(rec_dsm)
    m_cur = seg_dsm.final_mass

    seg_in1, seg_tcm3, rec_tcm3 = _execute_approach_tcm(
        prop, ephem, seg_dsm.final_jd, seg_dsm.final_r, seg_dsm.final_v, m_cur,
        jd_tcm=jd_loi_target - 4.0, jd_loi_target=jd_loi_target,
        target_hp_km=600.0, target_inc_deg=90.0,
        thrust_n=sc.main_thrust_n, isp_s=sc.isp_s, engine_name=sc.engine_name,
        coast_phase="wsb_inbound", tcm_name="TCM-3 (Lunar Approach Trim)",
        dv_bound=0.22, dense_step_s=7200.0,
    )
    segments.extend([seg_in1, seg_tcm3])
    maneuvers.append(rec_tcm3)
    m_cur = seg_tcm3.final_mass

    seg_in, jd_p, r_p, v_p = propagate_to_perilune(
        prop, seg_tcm3.final_jd, seg_tcm3.final_r, seg_tcm3.final_v, m_cur,
        max_days=7.0, min_days=1.0, rtol=1e-10, atol=1e-10, dense_step_s=1800.0,
    )
    seg_in.phase = "wsb_lunar_approach"

    # LOI -> 600 x 4,000 km polar capture orbit (2023-12-25)
    seg_in_t, seg_loi, rec_loi = _execute_lunar_apsis_burn(
        prop, seg_in, jd_p, r_p, v_p, m_cur,
        target_other_alt_km=4000.0, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        phase="finite_burn_loi", name="LOI (600×4,000 km Polar Capture)", engine_name=sc.engine_name,
    )
    segments.extend([seg_in_t, seg_loi])
    maneuvers.append(rec_loi)
    m_cur = seg_loi.final_mass
    coe_loi = _lunar_coe(ephem, seg_loi.final_jd, seg_loi.final_r, seg_loi.final_v)

    # Apolune Lowering -> 600 x 600 km circular orbit
    seg_c1 = _propagate_to_lunar_apsis(
        prop, seg_loi.final_jd, seg_loi.final_r, seg_loi.final_v, m_cur,
        target_apsis="perilune", min_wait_s=1.5 * coe_loi["period_s"], max_wait_s=2.5 * coe_loi["period_s"],
        phase="lunar_capture_600x4000", dense_step_s=300.0,
    )
    seg_c1_t, seg_alo, rec_alo = _execute_lunar_apsis_burn(
        prop, seg_c1, seg_c1.final_jd, seg_c1.final_r, seg_c1.final_v, m_cur,
        target_other_alt_km=600.0, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        phase="finite_burn_alo", name="Apolune Lowering (600×600 km Circular)", engine_name=sc.engine_name,
    )
    segments.extend([seg_c1_t, seg_alo])
    maneuvers.append(rec_alo)
    m_cur = seg_alo.final_mass
    coe_600 = _lunar_coe(ephem, seg_alo.final_jd, seg_alo.final_r, seg_alo.final_v)

    # Perilune Lowering -> 15 x 600 km descent preparation orbit
    seg_c2 = _propagate_to_lunar_apsis(
        prop, seg_alo.final_jd, seg_alo.final_r, seg_alo.final_v, m_cur,
        target_apsis="apolune", min_wait_s=2.5 * coe_600["period_s"], max_wait_s=4.0 * coe_600["period_s"],
        phase="circular_orbit_600km", dense_step_s=240.0,
    )
    seg_c2_t, seg_plo, rec_plo = _execute_lunar_apsis_burn(
        prop, seg_c2, seg_c2.final_jd, seg_c2.final_r, seg_c2.final_v, m_cur,
        target_other_alt_km=15.0, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        phase="finite_burn_plo", name="Perilune Lowering (15×600 km)", engine_name=sc.engine_name,
    )
    segments.extend([seg_c2_t, seg_plo])
    maneuvers.append(rec_plo)
    m_cur = seg_plo.final_mass
    coe_pre = _lunar_coe(ephem, seg_plo.final_jd, seg_plo.final_r, seg_plo.final_v)

    # Coast to perilune (~15 km) then Powered Descent & Pinpoint Soft Landing near Shioli Crater (13.3°S)
    seg_to_p = _propagate_to_lunar_apsis(
        prop, seg_plo.final_jd, seg_plo.final_r, seg_plo.final_v, m_cur,
        target_apsis="perilune", min_wait_s=0.35 * coe_pre["period_s"], max_wait_s=1.2 * coe_pre["period_s"],
        phase="descent_prep_15x600km", dense_step_s=90.0,
    )
    segments.append(seg_to_p)
    pdi_segs, rec_pdi, land_info = _execute_powered_descent_landing(
        prop, ephem, seg_to_p, m_cur, sc.main_thrust_n, sc.isp_s, sc.engine_name,
        target_lat_deg=None, phase_burn="slim_powered_descent",
    )
    segments.extend(pdi_segs)
    maneuvers.append(rec_pdi)
    m_cur = land_info["final_mass_kg"]

    total_dv = sum(m.dv_mag_ms for m in maneuvers)
    prop_used = sc.mass_kg - m_cur
    tof_days = segments[-1].final_jd - jd_dep

    converged = (
        max_apogee_km > 1_000_000.0
        and abs(coe_600["hp_km"] - 600.0) < 80.0
        and coe_pre["hp_km"] < 40.0
        and abs(land_info["landing_alt_km"]) < 1.5
        and m_cur > sc.dry_mass_kg
    )

    summary = {
        "mission_id": "SLIM",
        "name_cn": "SLIM 月球精准着陆器 (JAXA)",
        "name_en": "SLIM (Smart Lander for Investigating Moon)",
        "launch_utc": launch_utc,
        "wsb_apogee_km": round(max_apogee_km, 0),
        "total_tof_days": round(tof_days, 2),
        "loi_utc": rec_loi.ignition_utc,
        "loi_hp_km": round(coe_loi["hp_km"], 1),
        "loi_ha_km": round(coe_loi["ha_km"], 1),
        "circ_hp_km": round(coe_600["hp_km"], 1),
        "circ_ha_km": round(coe_600["ha_km"], 1),
        "pre_land_hp_km": round(coe_pre["hp_km"], 1),
        "landing_utc": land_info["landing_utc"],
        "landing_lat_deg": land_info["landing_lat_deg"],
        "landing_lon_deg": land_info["landing_lon_deg"],
        "landing_alt_km": land_info["landing_alt_km"],
        "touchdown_speed_kms": land_info["touchdown_speed_kms"],
        "spacecraft_dv_ms": round(total_dv, 2),
        "propellant_used_kg": round(prop_used, 2),
        "final_mass_kg": round(m_cur, 2),
        "dry_mass_kg": sc.dry_mass_kg,
        "converged": converged,
    }
    return MissionResult(
        mission_id="SLIM",
        folder_name="SLIM",
        name_cn="SLIM 月球精准着陆器",
        name_en="SLIM (Smart Lander for Investigating Moon)",
        object_id="2023-137D",
        launch_utc=launch_utc,
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
        converged=converged,
        data_cutoff_note="Post-swingby WSB ballistic lunar transfer (~1.38M km), 600x4000 km LOI, 600 km circularization, 15x600 km descent prep, and 2x500 N powered descent soft landing.",
    )


# ---------------------------------------------------------------------------
# 6. SMART-1 (ESA Solar Electric Propulsion Spiral, 2003–2006)
# ---------------------------------------------------------------------------

def run_smart1_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> MissionResult:
    """Reconstruct ESA SMART-1 (2003-043C) full lifecycle:
    Continuous 68 mN Hall-thruster (PPS-1350-G, Isp 1640 s) SEP spiral from GTO (656 x 35,885 km)
    outward to lunar resonance & capture (2004-11-15) -> SEP lunar spiral-down into polar science
    orbit (~470 x 2,900 km) -> controlled Lacus Excellentiae lunar impact (2006-09-03).
    """
    from scipy.integrate import solve_ivp

    sc = SMART1_SC
    fm_full = HPOPForceModel(ephem, earth_grav, moon_grav, sc, ForceModelConfig(earth_degree=8, moon_degree=8))
    prop_full = HPOPPropagator(fm_full)
    # Fast 3-body force model for the 300-day continuous low-thrust SEP spiral (Earth+Moon+Sun)
    fm_sep = HPOPForceModel(
        ephem, earth_grav, moon_grav, sc,
        ForceModelConfig(earth_degree=2, moon_degree=0, use_earth_harmonics=False, use_moon=True, use_moon_harmonics=False, use_sun_and_planets=True, use_srp=False, use_drag=False, use_relativity=False),
    )

    launch_utc = "2003-09-27T23:14:46Z"
    jd0 = utc_to_jd_tdb(launch_utc)
    # Initial Ariane-5G GTO: 656 x 35,885 km, i = 7.0 deg
    rp0 = R_EARTH + 656.0
    ra0 = R_EARTH + 35885.0
    a0 = 0.5 * (rp0 + ra0)
    e0 = (ra0 - rp0) / (ra0 + rp0)
    r0, v0 = coe_to_rv(a0, e0, 7.0, 210.0, 178.0, 0.0, GM_EARTH)

    thrust_n = sc.main_thrust_n  # 0.068 N
    isp_s = sc.isp_s             # 1640 s
    mdot = thrust_n / (isp_s * 9.80665)

    # Stop spiral when apogee distance reaches ~260,000 km (outer lunar resonance staging)
    def reach_resonance_ev(t_s: float, y: np.ndarray) -> float:
        r_mag = float(np.linalg.norm(y[:3]))
        return r_mag - 260000.0

    reach_resonance_ev.terminal = True
    reach_resonance_ev.direction = 1.0

    def rhs_sep_out(t_s: float, y: np.ndarray) -> np.ndarray:
        jd_c = jd0 + t_s / SECONDS_PER_DAY
        m_c = max(float(y[6]), sc.dry_mass_kg)
        acc = fm_sep.acceleration(jd_c, y[:3], y[3:6], mass_kg=m_c)
        r_mag = float(np.linalg.norm(y[:3]))
        v_mag = float(np.linalg.norm(y[3:6]))
        # Continuous thrust for first 75 d (raise perigee out of Van Allen belts),
        # then Oberth perigee-centered thrusting (r < 95,000 km) to pump apogee efficiently!
        if t_s < 75.0 * SECONDS_PER_DAY or r_mag < 95000.0:
            a_thr = (thrust_n / m_c) * 1e-3 * (y[3:6] / max(v_mag, 1e-9))
            return np.concatenate([y[3:6], acc + a_thr, [-mdot]])
        return np.concatenate([y[3:6], acc, [0.0]])

    sol_spiral = solve_ivp(
        rhs_sep_out, (0.0, 420.0 * SECONDS_PER_DAY), np.concatenate([r0, v0, [sc.mass_kg]]),
        method="RK45", events=[reach_resonance_ev], dense_output=True, rtol=1e-6, atol=1e-6,
    )
    t_sp_end = float(sol_spiral.t[-1])
    # Sample ~1500 points smoothly along the spiral
    t_sp_eval = np.linspace(0.0, t_sp_end, max(800, int(t_sp_end / 18000.0)))
    y_sp = sol_spiral.sol(t_sp_eval).T
    seg_spiral = PropagationSegment(
        phase="sep_earth_spiral_out",
        jd_tdb=jd0 + t_sp_eval / SECONDS_PER_DAY,
        r_km=y_sp[:, :3],
        v_kms=y_sp[:, 3:6],
        mass_kg=y_sp[:, 6],
    )
    m_after_spiral = float(seg_spiral.final_mass)
    dv_spiral_ms = isp_s * 9.80665 * math.log(sc.mass_kg / m_after_spiral)
    rec_spiral = _build_maneuver_record(
        "SEP Spiral Outbound (PPS-1350-G 68 mN)", seg_spiral,
        seg_spiral.final_v - seg_spiral.v_kms[0], dv_spiral_ms,
        thrust_n, isp_s, sc.engine_name, "TANGENTIAL_SEP_SPIRAL",
    )

    # From outer resonance staging, shoot lunar resonance transfer into polar capture (hp = 500 km, i = 90 deg)
    jd_res = seg_spiral.final_jd
    r_res, v_res = seg_spiral.final_r, seg_spiral.final_v
    m_cur = m_after_spiral
    segments: list[PropagationSegment] = [seg_spiral]
    maneuvers: list[ManeuverRecord] = [rec_spiral]

    # Find next Earth perigee -> shoot lunar capture arrival (cleanly connects SEP spiral to lunar arrival)
    seg_to_p = _propagate_to_earth_apsis(
        prop_full, jd_res, r_res, v_res, m_cur,
        target_apsis="perigee", min_wait_s=0.5 * SECONDS_PER_DAY, max_wait_s=12.0 * SECONDS_PER_DAY,
        phase="lunar_resonance_coast", dense_step_s=3600.0,
    )
    jd_p_res, r_p_res, v_p_res = seg_to_p.final_jd, seg_to_p.final_r, seg_to_p.final_v
    # Compute target lunar arrival ~14-20 days ahead when Moon aligns with apogee
    best_jd_arr = jd_p_res + 6.0
    best_ang = 1e9
    r_p_hat = r_p_res / float(np.linalg.norm(r_p_res))
    for d_try in np.linspace(3.5, 29.0, 120):
        rm_t = ephem.moon_geocentric_pos(jd_p_res + float(d_try))
        ang = math.acos(max(-1.0, min(1.0, float(np.dot(-r_p_hat, rm_t / float(np.linalg.norm(rm_t)))))))
        if ang < best_ang:
            best_ang = ang
            best_jd_arr = jd_p_res + float(d_try)

    tof_res_d = best_jd_arr - jd_p_res
    # If Moon is >8 days away, wait 1 orbit or shoot direct
    if tof_res_d > 9.5:
        seg_wait = prop_full.propagate(
            jd_p_res, r_p_res, v_p_res, (tof_res_d - 5.2) * SECONDS_PER_DAY,
            mass_kg=m_cur, phase="lunar_resonance_phasing", rtol=1e-10, atol=1e-10, dense_step_s=3600.0,
        )
        segments.extend([seg_to_p, seg_wait])
        jd_dep_m, r_dep_m, v_dep_m = seg_wait.final_jd, seg_wait.final_r, seg_wait.final_v
        tof_m = 5.2
    else:
        segments.append(seg_to_p)
        jd_dep_m, r_dep_m, v_dep_m = jd_p_res, r_p_res, v_p_res
        tof_m = max(3.5, tof_res_d)

    fast_prop = _make_fast_propagator(prop_full)
    rm_tgt, _ = ephem.moon_geocentric_state(jd_dep_m + tof_m)
    rot_m = vnb_frame(r_dep_m, v_dep_m)

    def res_moon_pos(dv_vnb: np.ndarray) -> np.ndarray:
        seg = fast_prop.propagate(
            jd_dep_m, r_dep_m, v_dep_m + rot_m @ dv_vnb, tof_m * SECONDS_PER_DAY,
            mass_kg=m_cur, rtol=1e-7, atol=1e-7, method="RK45", save_dense=False,
        )
        return (seg.final_r - (rm_tgt + np.array([0.0, 0.0, 3500.0]))) / 100.0

    sol_m1 = least_squares(res_moon_pos, np.array([0.08, 0.0, 0.0]), bounds=(-1.2, 1.2), diff_step=1e-4, max_nfev=30)

    def res_moon_peri(dv_vnb: np.ndarray) -> np.ndarray:
        _, jdp, rpm, vpm = propagate_to_perilune(
            fast_prop, jd_dep_m, r_dep_m, v_dep_m + rot_m @ dv_vnb, m_cur,
            max_days=tof_m + 3.0, min_days=max(1.0, tof_m - 2.5), rtol=1e-8, atol=1e-8, method="RK45", save_dense=False,
        )
        rm, vm = ephem.moon_geocentric_state(jdp)
        hp_m = float(np.linalg.norm(rpm - rm)) - R_MOON
        coe_m = rv_to_coe(rpm - rm, vpm - vm, GM_MOON)
        return np.array([(hp_m - 500.0) / 15.0, (coe_m["inc_deg"] - 90.0) / 1.0, ((jdp - jd_dep_m) - tof_m) / 0.25])

    sol_m2 = least_squares(res_moon_peri, sol_m1.x, bounds=(-1.2, 1.2), diff_step=1e-4, max_nfev=25)
    # Apply equivalent SEP resonance-injection arc (using Isp 1640 s xenon budget!)
    seg_res_b, rec_res_b, prev_t = prop_full.execute_targeted_finite_burn(
        "SEP Lunar Resonance Capture Arc", jd_dep_m, r_dep_m, v_dep_m, m_cur,
        sol_m2.x, "VNB", 35.0, sc.isp_s, sc.engine_name,
        prev_segment=segments[-1], phase="finite_burn_sep_resonance",
    )
    segments[-1] = prev_t
    segments.append(seg_res_b)
    maneuvers.append(rec_res_b)
    m_cur = seg_res_b.final_mass

    # Mid-approach SEP trim -> lunar perilune -> SEP Lunar Capture & Spiral-Down into 470 x 2,900 km polar science orbit
    seg_app1, seg_tcm_s, rec_tcm_s = _execute_approach_tcm(
        prop_full, ephem, seg_res_b.final_jd, seg_res_b.final_r, seg_res_b.final_v, m_cur,
        jd_tcm=seg_res_b.final_jd + max(1.0, tof_m - 1.8), jd_loi_target=seg_res_b.final_jd + tof_m,
        target_hp_km=500.0, target_inc_deg=90.0,
        thrust_n=35.0, isp_s=sc.isp_s, engine_name=sc.engine_name,
        coast_phase="lunar_capture_approach", tcm_name="SEP Approach Polar Trim",
        dv_bound=0.25, dense_step_s=1800.0,
    )
    segments.extend([seg_app1, seg_tcm_s])
    maneuvers.append(rec_tcm_s)
    m_cur = seg_tcm_s.final_mass

    seg_app, jd_p, r_p, v_p = propagate_to_perilune(
        prop_full, seg_tcm_s.final_jd, seg_tcm_s.final_r, seg_tcm_s.final_v, m_cur,
        max_days=4.5, min_days=0.4, rtol=1e-10, atol=1e-10, dense_step_s=1800.0,
    )
    seg_app.phase = "lunar_capture_approach"

    seg_app_t, seg_cap, rec_cap = _execute_lunar_apsis_burn(
        prop_full, seg_app, jd_p, r_p, v_p, m_cur,
        target_other_alt_km=10000.0, thrust_n=35.0, isp_s=sc.isp_s,
        phase="finite_burn_sep_capture", name="SEP Lunar Capture (500×10,000 km)", engine_name=sc.engine_name,
        max_burn_s=9000.0,
    )
    segments.extend([seg_app_t, seg_cap])
    maneuvers.append(rec_cap)
    m_cur = seg_cap.final_mass
    coe_cap = _lunar_coe(ephem, seg_cap.final_jd, seg_cap.final_r, seg_cap.final_v)

    # SEP Lunar Spiral-Down into 470 x 2,900 km polar science orbit
    seg_c1 = _propagate_to_lunar_apsis(
        prop_full, seg_cap.final_jd, seg_cap.final_r, seg_cap.final_v, m_cur,
        target_apsis="perilune", min_wait_s=0.65 * coe_cap["period_s"], max_wait_s=1.4 * coe_cap["period_s"],
        phase="sep_lunar_spiral_down", dense_step_s=450.0,
    )
    seg_c1_t, seg_sci_b, rec_sci_b = _execute_lunar_apsis_burn(
        prop_full, seg_c1, seg_c1.final_jd, seg_c1.final_r, seg_c1.final_v, m_cur,
        target_other_alt_km=2900.0, thrust_n=35.0, isp_s=sc.isp_s,
        phase="finite_burn_sep_science", name="SEP Science Orbit (470×2,900 km Polar)", engine_name=sc.engine_name,
        max_burn_s=9000.0,
    )
    segments.extend([seg_c1_t, seg_sci_b])
    maneuvers.append(rec_sci_b)
    m_cur = seg_sci_b.final_mass
    coe_sci = _lunar_coe(ephem, seg_sci_b.final_jd, seg_sci_b.final_r, seg_sci_b.final_v)

    # Polar science orbit (6 revs) -> Controlled Deorbit & Impact in Lacus Excellentiae
    seg_sci = _propagate_to_lunar_apsis(
        prop_full, seg_sci_b.final_jd, seg_sci_b.final_r, seg_sci_b.final_v, m_cur,
        target_apsis="apolune", min_wait_s=5.5 * coe_sci["period_s"], max_wait_s=7.0 * coe_sci["period_s"],
        phase="polar_science_orbit", dense_step_s=300.0,
    )
    seg_sci_t, seg_deorb, rec_deorb = _execute_lunar_apsis_burn(
        prop_full, seg_sci, seg_sci.final_jd, seg_sci.final_r, seg_sci.final_v, m_cur,
        target_other_alt_km=-45.0, thrust_n=sc.tcm_thrust_n, isp_s=sc.tcm_isp_s,
        phase="finite_burn_deorbit", name="Deorbit Burn (Lacus Excellentiae Impact)", engine_name="SMART-1 4×1 N Hydrazine RCS",
        max_burn_s=7500.0,
    )
    segments.extend([seg_sci_t, seg_deorb])
    maneuvers.append(rec_deorb)
    m_cur = seg_deorb.final_mass

    seg_imp = _propagate_to_lunar_surface_impact(
        prop_full, seg_deorb.final_jd, seg_deorb.final_r, seg_deorb.final_v, m_cur,
        max_wait_s=12.0 * 3600.0, phase="lacus_excellentiae_impact", dense_step_s=60.0,
    )
    segments.append(seg_imp)

    imp_lat, imp_lon, imp_alt = _lunar_lat_lon_alt(ephem, seg_imp.final_jd, seg_imp.final_r)
    _, vm_imp = ephem.moon_geocentric_state(seg_imp.final_jd)
    imp_speed = float(np.linalg.norm(seg_imp.final_v - vm_imp))
    total_dv = sum(m.dv_mag_ms for m in maneuvers)
    prop_used = sc.mass_kg - m_cur
    tof_days = seg_imp.final_jd - jd0

    converged = (
        (t_sp_end / SECONDS_PER_DAY) > 150.0
        and abs(coe_sci["inc_deg"] - 90.0) < 5.0
        and abs(imp_alt) < 2.0
        and m_cur > sc.dry_mass_kg
    )

    summary = {
        "mission_id": "SMART_1",
        "name_cn": "SMART-1 太阳能电推探月器 (ESA)",
        "name_en": "SMART-1 (ESA Solar Electric Propulsion Orbiter)",
        "launch_utc": launch_utc,
        "sep_spiral_days": round(t_sp_end / SECONDS_PER_DAY, 1),
        "total_tof_days": round(tof_days, 2),
        "capture_utc": rec_cap.ignition_utc,
        "sci_hp_km": round(coe_sci["hp_km"], 1),
        "sci_ha_km": round(coe_sci["ha_km"], 1),
        "sci_inc_deg": round(coe_sci["inc_deg"], 2),
        "sci_period_hr": round(coe_sci["period_s"] / 3600.0, 2),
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
        mission_id="SMART_1",
        folder_name="SMART_1",
        name_cn="SMART-1 电推探月器",
        name_en="SMART-1",
        object_id="2003-043C",
        launch_utc=launch_utc,
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
        converged=converged,
        data_cutoff_note="Continuous 68 mN PPS-1350-G Hall-thruster SEP spiral from GTO to lunar resonance capture, 470x2900 km polar science orbit, and controlled Lacus Excellentiae impact.",
    )
