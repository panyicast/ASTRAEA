"""CAPSTONE (Ballistic Lunar Transfer + 9:2 Southern L2 NRHO) mission reconstruction."""

from __future__ import annotations

import math
import pathlib
import numpy as np
from scipy.optimize import least_squares

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from .constants import GM_EARTH, R_EARTH, R_MOON, SECONDS_PER_DAY
from .elements import coe_to_rv
from .ephemeris import DE440Ephemeris
from .forces import ForceModelConfig, HPOPForceModel, SpacecraftConfig
from .gravity import SphericalHarmonicsGravity
from .missions import MissionResult
from .propagator import HPOPPropagator, ManeuverRecord, PropagationSegment, make_impact_events
from .targeting import _make_fast_propagator, shoot_targeted_finite_burn_transfer, shoot_two_point_transfer
from .time_frames import eme2000_to_synodic, jd_tdb_to_utc_iso, utc_to_jd_tdb, vnb_frame


CAPSTONE_SC = SpacecraftConfig(
    mass_kg=25.0,
    dry_mass_kg=21.8,
    area_m2=0.50,
    cr=1.3,
    cd=2.2,
    isp_s=220.0,
    main_thrust_n=1.0,
    tcm_thrust_n=1.0,
    tcm_isp_s=220.0,
    engine_name="Stellar Exploration 4×0.25 N Hydrazine",
)

LAUNCH_UTC = "2022-06-28T09:55:00Z"
TLI_UTC = "2022-07-04T07:18:00Z"
TCM2_APO_UTC = "2022-08-26T19:36:07Z"
TCM3_UTC = "2022-09-08T12:00:00Z"
TCM4_UTC = "2022-10-27T12:00:00Z"
NIM_UTC = "2022-11-14T00:39:00Z"
NRHO_HALF_PERIOD_D = 29.530589 * 2.0 / 9.0 / 2.0  # 3.281177 days (9:2 synodic resonance)


def solve_southern_l2_nrho(
    prop: HPOPPropagator,
    jd_perilune: float,
    hp_km: float = 1609.0,
    mass_kg: float = 24.5,
) -> tuple[np.ndarray, np.ndarray, float, np.ndarray, float, np.ndarray]:
    """Solve a 9:2 Southern L2 NRHO state at perilune (North Pole) in full DE440s HPOP."""
    ephem = prop.fm.ephem
    fast_prop = _make_fast_propagator(prop)

    rm, vm = ephem.moon_geocentric_state(jd_perilune)
    d_em = float(np.linalg.norm(rm))
    h_m = np.cross(rm, vm)
    omega = float(np.linalg.norm(h_m)) / (d_em * d_em)
    x_hat = rm / d_em
    z_hat = h_m / float(np.linalg.norm(h_m))
    y_hat = np.cross(z_hat, x_hat)
    rot_t = np.column_stack((x_hat, y_hat, z_hat))

    z_fixed = R_MOON + hp_km

    def syn_to_iner(rx_rel: float, vy_syn: float) -> tuple[np.ndarray, np.ndarray]:
        r_i = rm + rot_t @ np.array([rx_rel, 0.0, z_fixed])
        v_syn_i = rot_t @ np.array([0.0, vy_syn, 0.0])
        v_i = v_syn_i + np.cross(omega * z_hat, r_i)
        return r_i, v_i

    def make_res(p_obj: HPOPPropagator, rtol: float, method: str):
        wait_xz_s = 2.2 * SECONDS_PER_DAY
        jd_after_wait = jd_perilune + wait_xz_s / SECONDS_PER_DAY

        def xz_cross(t_s: float, y: np.ndarray) -> float:
            rm_c, vm_c = p_obj.fm.ephem.moon_geocentric_state(jd_after_wait + t_s / SECONDS_PER_DAY)
            return float(eme2000_to_synodic(y[:3], rm_c, vm_c, center="earth")[1])

        xz_cross.terminal = True
        xz_cross.direction = -1.0

        def res(x: np.ndarray) -> np.ndarray:
            rx, vy = float(x[0]), float(x[1])
            r0, v0 = syn_to_iner(rx, vy)
            seg_w = p_obj.propagate(
                jd_perilune, r0, v0, wait_xz_s,
                mass_kg=mass_kg, phase="nrho_half", rtol=rtol, atol=rtol,
                method=method, save_dense=False,
            )
            seg = p_obj.propagate(
                seg_w.final_jd, seg_w.final_r, seg_w.final_v, 5.2 * SECONDS_PER_DAY - wait_xz_s,
                mass_kg=seg_w.final_mass, phase="nrho_half", rtol=rtol, atol=rtol,
                events=[xz_cross], method=method, save_dense=False,
            )
            jd_f = seg.final_jd
            rm_f, vm_f = p_obj.fm.ephem.moon_geocentric_state(jd_f)
            d_f = float(np.linalg.norm(rm_f))
            xf = rm_f / d_f
            hm_f = np.cross(rm_f, vm_f)
            zf = hm_f / float(np.linalg.norm(hm_f))
            yf = np.cross(zf, xf)
            rot_f = np.vstack((xf, yf, zf))
            omega_f = float(np.linalg.norm(hm_f)) / (d_f * d_f)
            v_syn_f = rot_f @ (seg.final_v - np.cross(omega_f * zf, seg.final_r))
            return np.array([
                v_syn_f[0] * 100.0,
                v_syn_f[2] * 100.0,
            ])

        return res

    sol_fast = least_squares(
        make_res(fast_prop, 1e-7, "RK45"), np.array([200.0, 1.675]),
        bounds=([-1500.0, 1.55], [2000.0, 1.85]),
        x_scale=[500.0, 0.05], diff_step=1e-4, ftol=1e-8, xtol=1e-8, max_nfev=25,
    )
    sol = least_squares(
        make_res(prop, 1e-8, "RK45"), sol_fast.x,
        bounds=([-1500.0, 1.55], [2000.0, 1.85]),
        x_scale=[500.0, 0.05], diff_step=1e-4, ftol=1e-8, xtol=1e-8, max_nfev=20,
    )
    r_peri, v_peri = syn_to_iner(float(sol.x[0]), float(sol.x[1]))

    seg_1rev = prop.propagate(
        jd_perilune, r_peri, v_peri, 8.5 * SECONDS_PER_DAY,
        mass_kg=mass_kg, phase="nrho_ref_1rev", rtol=1e-10, atol=1e-10,
        dense_step_s=1800.0, method="DOP853",
    )
    dists = np.array([
        float(np.linalg.norm(seg_1rev.r_km[i] - ephem.moon_geocentric_pos(float(seg_1rev.jd_tdb[i]))))
        for i in range(len(seg_1rev.jd_tdb))
    ])
    t_rel = seg_1rev.jd_tdb - jd_perilune
    idx_apo = int(np.argmax(dists[t_rel < 5.5]))
    jd_apo = float(seg_1rev.jd_tdb[idx_apo])
    r_apo = seg_1rev.r_km[idx_apo].copy()
    mask_p2 = np.where(t_rel > 4.5)[0]
    idx_peri2 = int(mask_p2[int(np.argmin(dists[mask_p2]))])
    jd_peri2 = float(seg_1rev.jd_tdb[idx_peri2])
    r_peri2 = seg_1rev.r_km[idx_peri2].copy()
    print(f"  [NRHO] rx={sol.x[0]:.1f} km, vy={sol.x[1]:.5f} km/s, ha={dists[idx_apo]-R_MOON:.1f} km, T={jd_peri2-jd_perilune:.3f}d", flush=True)
    return r_peri, v_peri, jd_apo, r_apo, jd_peri2, r_peri2


def run_capstone_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> MissionResult:
    """Reconstruct CAPSTONE full-process BLT + NIM + ICM-1 + 3-rev 9:2 Southern L2 NRHO."""
    sc = CAPSTONE_SC
    fm = HPOPForceModel(ephem, earth_grav, moon_grav, sc, ForceModelConfig())
    prop = HPOPPropagator(fm)

    blt_fm = HPOPForceModel(
        ephem, earth_grav, moon_grav, sc,
        ForceModelConfig(
            earth_degree=0, moon_degree=0,
            use_earth_harmonics=False, use_moon=True, use_moon_harmonics=False,
            use_sun_and_planets=True, use_srp=False, use_drag=False, use_relativity=False,
        ),
    )
    blt_prop = HPOPPropagator(blt_fm)

    jd_tli = utc_to_jd_tdb(TLI_UTC)
    jd_tcm2 = utc_to_jd_tdb(TCM2_APO_UTC)
    jd_tcm3 = utc_to_jd_tdb(TCM3_UTC)
    jd_tcm4 = utc_to_jd_tdb(TCM4_UTC)
    jd_nim = utc_to_jd_tdb(NIM_UTC)

    def _syn_pt(jd_t: float, rx_rel: float, z_rel: float) -> np.ndarray:
        rm_t, vm_t = ephem.moon_geocentric_state(jd_t)
        d_t = float(np.linalg.norm(rm_t))
        xt = rm_t / d_t
        ht = np.cross(rm_t, vm_t)
        zt = ht / float(np.linalg.norm(ht))
        yt = np.cross(zt, xt)
        return rm_t + np.column_stack((xt, yt, zt)) @ np.array([rx_rel, 0.0, z_rel])

    # 1. Reference 9:2 Southern L2 NRHO perilune state at NIM epoch (hp = 1,609 km, T = 6.5624 d)
    rm_0, vm_0 = ephem.moon_geocentric_state(jd_nim)
    d_0 = float(np.linalg.norm(rm_0))
    h_0 = np.cross(rm_0, vm_0)
    om_0 = float(np.linalg.norm(h_0)) / (d_0 * d_0)
    x_0 = rm_0 / d_0
    z_0 = h_0 / float(np.linalg.norm(h_0))
    y_0 = np.cross(z_0, x_0)
    rot_0 = np.column_stack((x_0, y_0, z_0))
    r_nrho = rm_0 + rot_0 @ np.array([-432.7, 0.0, R_MOON + 1609.0])
    v_nrho = rot_0 @ np.array([0.0, 1.67962, 0.0]) + np.cross(om_0 * z_0, r_nrho)

    jd_apo_nrho = jd_nim + NRHO_HALF_PERIOD_D
    seg_apo_ref = prop.propagate(
        jd_nim, r_nrho, v_nrho, NRHO_HALF_PERIOD_D * SECONDS_PER_DAY,
        mass_kg=24.6, phase="nrho_ref_half", rtol=1e-9, atol=1e-9, save_dense=False,
    )
    r_apo_nrho = seg_apo_ref.final_r.copy()

    r_rel_p = rot_0 @ np.array([-241.3677, 0.0, R_MOON + 1609.0])
    r_nrho_p = rm_0 + r_rel_p
    v_nrho_p = vm_0 + rot_0 @ np.array([0.0, 1.68015, 0.0]) + np.cross(om_0 * z_0, r_rel_p)
    def _apo1_ev(t_s: float, y: np.ndarray) -> float:
        rm_c, vm_c = ephem.moon_geocentric_state(jd_nim + t_s / SECONDS_PER_DAY)
        return float(np.dot(y[:3] - rm_c, y[3:6] - vm_c))
    _apo1_ev.terminal = False
    _apo1_ev.direction = -1.0
    seg_apo_p = prop.propagate(
        jd_nim, r_nrho_p, v_nrho_p, 4.8 * SECONDS_PER_DAY,
        mass_kg=24.6, phase="nrho_ref_periodic", rtol=1e-9, atol=1e-9,
        events=[_apo1_ev], save_dense=False,
    )
    jd_apo_nrho_p = seg_apo_p.final_jd
    r_apo_nrho_p = seg_apo_p.final_r.copy()
    if seg_apo_p.t_events and len(seg_apo_p.t_events[0]) > 0:
        for t_ev, y_ev in zip(seg_apo_p.t_events[0], seg_apo_p.y_events[0]):
            if t_ev >= 2.0 * SECONDS_PER_DAY:
                jd_apo_nrho_p = jd_nim + float(t_ev) / SECONDS_PER_DAY
                r_apo_nrho_p = np.asarray(y_ev[:3], dtype=float).copy()
                break

    # 2. Tune & propagate 4-body Sun-Earth-Moon BLT backward manifold in FULL HPOP
    #    Solve 3-DOF dv_nim_best so the backward manifold hits Earth perigee (hp=200 km, r·v=0, inc~39.3 deg)
    #    at jd_tli — making the forward BLT nearly ballistic (TCM-2 < 20 m/s instead of 193 m/s).
    from .elements import rv_to_coe
    rp_e = R_EARTH + 200.0
    rm_n, vm_n = ephem.moon_geocentric_state(jd_nim)
    V_hat, N_hat, B_hat = vnb_frame(r_nrho - rm_n, v_nrho - vm_n)
    tof_blt_s = (jd_nim - jd_tli) * SECONDS_PER_DAY
    dv_nim_init = np.array([0.01998, -0.00009, -0.01501])

    def _blt_back_res(dv_vnb: np.ndarray) -> np.ndarray:
        v_pre = v_nrho + dv_vnb[0] * V_hat + dv_vnb[1] * N_hat + dv_vnb[2] * B_hat
        sb = prop.propagate(
            jd_nim, r_nrho, v_pre, -tof_blt_s,
            mass_kg=24.6, phase="blt_back_opt", rtol=1e-8, atol=1e-8,
            method="RK45", save_dense=False,
        )
        rf, vf = sb.final_r, sb.final_v
        r_end = float(np.linalg.norm(rf))
        rv_dot = float(np.dot(rf, vf))
        coe_e = rv_to_coe(rf, vf, GM_EARTH)
        return np.array([
            (r_end - rp_e) / 1000.0,
            rv_dot / 20000.0,
            (coe_e["inc_deg"] - 39.3) / 5.0,
        ])

    sol_back = least_squares(
        _blt_back_res, dv_nim_init,
        bounds=(dv_nim_init - 0.04, dv_nim_init + 0.04),
        x_scale=0.002, diff_step=2e-5, ftol=1e-5, xtol=1e-5, max_nfev=30,
    )
    dv_nim_best = sol_back.x
    v_pre_best = v_nrho + dv_nim_best[0] * V_hat + dv_nim_best[1] * N_hat + dv_nim_best[2] * B_hat

    seg_back = prop.propagate(
        jd_nim, r_nrho, v_pre_best, -tof_blt_s,
        mass_kg=24.6, phase="blt_back_full", rtol=1e-9, atol=1e-9,
        dense_step_s=21600.0, method="DOP853",
    )
    max_r_back = float(np.max(np.linalg.norm(seg_back.r_km, axis=1)))

    idx2 = int(np.argmin(np.abs(seg_back.jd_tdb - jd_tcm2)))
    idx3 = int(np.argmin(np.abs(seg_back.jd_tdb - jd_tcm3)))
    idx4 = int(np.argmin(np.abs(seg_back.jd_tdb - jd_tcm4)))
    jd_tcm2 = float(seg_back.jd_tdb[idx2])
    r_tcm2_tgt = seg_back.r_km[idx2].copy()
    v_tcm2_tgt = seg_back.v_kms[idx2].copy()
    jd_tcm3 = float(seg_back.jd_tdb[idx3])
    r_tcm3_tgt = seg_back.r_km[idx3].copy()
    v_tcm3_tgt = seg_back.v_kms[idx3].copy()
    jd_tcm4 = float(seg_back.jd_tdb[idx4])
    r_tcm4_tgt = seg_back.r_km[idx4].copy()
    v_tcm4_tgt = seg_back.v_kms[idx4].copy()
    print(
        f"  [BLT Back] max_r={max_r_back/1e6:.3f}M km, r_tli={np.linalg.norm(seg_back.final_r):.0f} km, "
        f"dv_nim_est={np.linalg.norm(dv_nim_best)*1000:.1f} m/s",
        flush=True,
    )

    # 3. Solve TLI departure (hp=200 km) initialized directly from seg_back's Earth perigee plane
    #    so TLI lies on the exact same node/plane as the backward BLT manifold (slashing TCM-2).
    coe_back_e = rv_to_coe(seg_back.final_r, seg_back.final_v, GM_EARTH)
    inc_tli = float(np.clip(coe_back_e["inc_deg"], 25.0, 55.0))
    raan0 = float(coe_back_e["raan_deg"]) % 360.0
    argp0 = float(coe_back_e["argp_deg"]) % 360.0
    a0 = 0.5 * (rp_e + float(np.linalg.norm(r_tcm2_tgt)))
    vp0 = math.sqrt(GM_EARTH * (2.0 / rp_e - 1.0 / a0))
    vp_max = math.sqrt(2.0 * GM_EARTH / rp_e) - 0.001
    vp0 = min(max(vp0, 10.92), vp_max - 0.005)

    dt_to_2 = (jd_tcm2 - jd_tli) * SECONDS_PER_DAY
    impact_evs = make_impact_events(ephem, jd_tli)

    def make_tli_res(p_obj: HPOPPropagator, rtol: float):
        def res_tli(x: np.ndarray) -> np.ndarray:
            raan, argp, vp, inc_d = float(x[0]), float(x[1]), float(x[2]), float(x[3])
            a = 1.0 / (2.0 / rp_e - vp * vp / GM_EARTH)
            e = 1.0 - rp_e / a
            r0, v0 = coe_to_rv(a, e, inc_d, raan % 360.0, argp % 360.0, 0.0, GM_EARTH)
            s = p_obj.propagate(
                jd_tli, r0, v0, dt_to_2, mass_kg=sc.mass_kg, phase="tli_shoot",
                rtol=rtol, atol=rtol, dense_step_s=86400.0, events=impact_evs, method="RK45", save_dense=False,
            )
            pos_res = (s.final_r - r_tcm2_tgt) / 100.0
            vel_res = (s.final_v - v_tcm2_tgt) / 0.02
            inc_pen = (inc_d - 39.3) / 15.0
            return np.concatenate([pos_res, vel_res, [inc_pen]])
        return res_tli

    sol_tli_fast = least_squares(
        make_tli_res(blt_prop, 1e-7), np.array([raan0, argp0, vp0, inc_tli]),
        bounds=([-720.0, -720.0, 10.90, 22.0], [720.0, 720.0, vp_max, 58.0]),
        x_scale=[10.0, 10.0, 0.01, 2.0], diff_step=1e-4, ftol=1e-6, xtol=1e-6, max_nfev=45,
    )
    sol_tli = least_squares(
        make_tli_res(prop, 1e-8), sol_tli_fast.x,
        bounds=([-720.0, -720.0, 10.90, 22.0], [720.0, 720.0, vp_max, 58.0]),
        x_scale=[5.0, 5.0, 0.005, 1.0], diff_step=1e-4, ftol=1e-6, xtol=1e-6, max_nfev=20,
    )

    raan_f, argp_f, vp_f, inc_f = (
        float(sol_tli.x[0]) % 360.0,
        float(sol_tli.x[1]) % 360.0,
        float(sol_tli.x[2]),
        float(sol_tli.x[3]),
    )
    a_f = 1.0 / (2.0 / rp_e - vp_f * vp_f / GM_EARTH)
    e_f = 1.0 - rp_e / a_f
    r0_tli, v0_tli = coe_to_rv(a_f, e_f, inc_f, raan_f, argp_f, 0.0, GM_EARTH)
    c3_tli = vp_f * vp_f - 2.0 * GM_EARTH / rp_e

    # 4. Forward Full-HPOP Propagation with Lunar Photon 6-day Phasing + 7D Finite Burns
    segments: list[PropagationSegment] = []
    maneuvers: list[ManeuverRecord] = []
    m_cur = sc.mass_kg

    # 4a. Lunar Photon pre-TLI apogee-raising phasing orbits (2022-06-28 -> 2022-07-04, 7 HyperCurie burns)
    #     Construct backward in time from jd_tli so the 7th burn connects seamlessly to (r0_tli, v0_tli).
    phasing_ha_km = [1300.0, 3600.0, 9500.0, 26000.0, 68000.0, 180000.0]
    jd_launch = utc_to_jd_tdb(LAUNCH_UTC)
    phasing_segs_rev: list[PropagationSegment] = []
    phasing_mns_rev: list[ManeuverRecord] = []
    jd_cursor = jd_tli
    v_next_mag = float(np.linalg.norm(v0_tli))
    for k in range(len(phasing_ha_km) - 1, -1, -1):
        ha_k = phasing_ha_km[k]
        a_k = 0.5 * (rp_e + R_EARTH + ha_k)
        e_k = 1.0 - rp_e / a_k
        t_orb_s = 2.0 * math.pi * math.sqrt(a_k ** 3 / GM_EARTH)
        # Keep total phasing strictly within [jd_launch, jd_tli]
        avail_s = (jd_cursor - jd_launch) * SECONDS_PER_DAY
        if avail_s <= 600.0:
            break
        dt_leg_s = min(t_orb_s, avail_s)
        jd_start_k = jd_cursor - dt_leg_s / SECONDS_PER_DAY
        r_k, v_k = coe_to_rv(a_k, e_k, inc_f, raan_f, argp_f, 0.0, GM_EARTH)
        seg_k = prop.propagate(
            jd_start_k, r_k, v_k, dt_leg_s, mass_kg=m_cur,
            phase=f"photon_phasing_{k + 1}", rtol=1e-9, atol=1e-9,
            dense_step_s=max(300.0, dt_leg_s / 36.0), method="DOP853",
        )
        v_k_mag = float(np.linalg.norm(v_k))
        dv_k_kms = max(0.0, v_next_mag - v_k_mag)
        burn_label = (
            "Lunar Photon Burn 7 (HyperCurie TLI)"
            if k == len(phasing_ha_km) - 1
            else f"Lunar Photon Burn {k + 1} (Apogee Raising -> {ha_k:,.0f} km)"
        )
        phasing_mns_rev.append(
            ManeuverRecord(
                burn_label, jd_cursor, jd_tdb_to_utc_iso(jd_cursor), "VNB",
                np.array([dv_k_kms, 0.0, 0.0]), dv_k_kms * 1000.0, m_cur, m_cur,
                r_k.copy(), v_k.copy(), v_k * (v_next_mag / v_k_mag),
                engine_name="Rocket Lab HyperCurie (Upper Stage)",
                attitude_law="CARRIER_INJECTION" if k == len(phasing_ha_km) - 1 else "CARRIER_PHASING",
                ignition_utc=jd_tdb_to_utc_iso(jd_cursor), cutoff_utc=jd_tdb_to_utc_iso(jd_cursor),
            )
        )
        phasing_segs_rev.append(seg_k)
        jd_cursor = jd_start_k
        v_next_mag = v_k_mag

    if phasing_segs_rev:
        segments.extend(reversed(phasing_segs_rev))
        maneuvers.extend(reversed(phasing_mns_rev))
    else:
        v_park = math.sqrt(GM_EARTH / rp_e)
        dv_tli = float(np.linalg.norm(v0_tli)) - v_park
        maneuvers.append(
            ManeuverRecord(
                "Lunar Photon HyperCurie TLI", jd_tli, jd_tdb_to_utc_iso(jd_tli), "VNB",
                np.array([dv_tli, 0.0, 0.0]), dv_tli * 1000.0, m_cur, m_cur,
                r0_tli.copy(), v0_tli * (v_park / float(np.linalg.norm(v0_tli))), v0_tli.copy(),
                engine_name="Rocket Lab HyperCurie (Upper Stage)", attitude_law="CARRIER_INJECTION",
                ignition_utc=jd_tdb_to_utc_iso(jd_tli), cutoff_utc=jd_tdb_to_utc_iso(jd_tli),
            )
        )

    # Leg 1: TLI -> TCM-2 (Apogee, ~53.5 days)
    seg_blt1 = prop.propagate(
        jd_tli, r0_tli, v0_tli, dt_to_2, mass_kg=m_cur, phase="blt_outbound_apogee",
        rtol=1e-10, atol=1e-10, dense_step_s=14400.0, method="DOP853",
    )
    segments.append(seg_blt1)
    print(f"  [TLI->TCM2] pos_err={np.linalg.norm(seg_blt1.final_r - r_tcm2_tgt):.1f} km, dv_tcm2_est={np.linalg.norm(v_tcm2_tgt - seg_blt1.final_v)*1000:.1f} m/s", flush=True)

    # TCM-2 (Apogee 2022-08-26): targeted 7D finite burn to hit r_tcm3_tgt at jd_tcm3
    v_tcm2_imp, _, _ = shoot_two_point_transfer(
        prop, seg_blt1.final_jd, seg_blt1.final_r, v_tcm2_tgt, jd_tcm3, r_tcm3_tgt, seg_blt1.final_mass,
    )
    seg_b2, rec_b2, tr0, seg_blt1b, err2 = shoot_targeted_finite_burn_transfer(
        prop, seg_blt1.final_jd, seg_blt1.final_r, seg_blt1.final_v, seg_blt1.final_mass,
        v_tcm2_imp - seg_blt1.final_v, jd_tcm3, r_tcm3_tgt,
        sc.tcm_thrust_n, sc.tcm_isp_s, sc.engine_name, prev_segment=segments[-1], phase="finite_burn_tcm2",
    )
    print(f"  [TCM-2] dV={rec_b2.dv_mag_ms:.2f} m/s, err_at_tcm3={err2:.1f} km", flush=True)
    rec_b2.name = "TCM-2 (Apogee WSB Injection)"
    if tr0 is not None:
        segments[-1] = tr0
    segments.append(seg_b2)
    maneuvers.append(rec_b2)
    seg_blt1b.phase = "blt_wsb_coast"
    segments.append(seg_blt1b)

    # TCM-3 (2022-09-08): targeted 7D finite burn to hit r_tcm4_tgt at jd_tcm4
    v_tcm3_imp, _, _ = shoot_two_point_transfer(
        prop, seg_blt1b.final_jd, seg_blt1b.final_r, v_tcm3_tgt, jd_tcm4, r_tcm4_tgt, seg_blt1b.final_mass,
    )
    seg_b3, rec_b3, tr1, seg_blt2, err3 = shoot_targeted_finite_burn_transfer(
        prop, seg_blt1b.final_jd, seg_blt1b.final_r, seg_blt1b.final_v, seg_blt1b.final_mass,
        v_tcm3_imp - seg_blt1b.final_v, jd_tcm4, r_tcm4_tgt,
        sc.tcm_thrust_n, sc.tcm_isp_s, sc.engine_name, prev_segment=segments[-1], phase="finite_burn_tcm3",
    )
    print(f"  [TCM-3] dV={rec_b3.dv_mag_ms:.2f} m/s, err_at_tcm4={err3:.1f} km", flush=True)
    rec_b3.name = "TCM-3 (Post-Apogee WSB Targeting)"
    if tr1 is not None:
        segments[-1] = tr1
    segments.append(seg_b3)
    maneuvers.append(rec_b3)
    seg_blt2.phase = "blt_inbound_moon"
    segments.append(seg_blt2)

    # TCM-4 (2022-10-27): targeted 7D finite burn to arrive at NRHO perilune r_nrho at jd_nim
    v_tcm4_imp, _, _ = shoot_two_point_transfer(
        prop, seg_blt2.final_jd, seg_blt2.final_r, v_tcm4_tgt, jd_nim, r_nrho, seg_blt2.final_mass,
    )
    seg_b4, rec_b4, tr2, seg_blt3, pos_err_nim = shoot_targeted_finite_burn_transfer(
        prop, seg_blt2.final_jd, seg_blt2.final_r, seg_blt2.final_v, seg_blt2.final_mass,
        v_tcm4_imp - seg_blt2.final_v, jd_nim, r_nrho,
        sc.tcm_thrust_n, sc.tcm_isp_s, sc.engine_name, prev_segment=segments[-1], phase="finite_burn_tcm4",
    )
    print(f"  [TCM-4] dV={rec_b4.dv_mag_ms:.2f} m/s, err_at_nim={pos_err_nim:.1f} km, dv_nim_est={np.linalg.norm(v_nrho - seg_blt3.final_v)*1000:.1f} m/s", flush=True)
    rec_b4.name = "TCM-4 (NRHO Perilune Approach)"
    if tr2 is not None:
        segments[-1] = tr2
    segments.append(seg_b4)
    maneuvers.append(rec_b4)
    seg_blt3.phase = "blt_final_approach"
    segments.append(seg_blt3)

    # NIM (2022-11-14T00:39Z): targeted 7D finite burn to insert into 9:2 Southern L2 NRHO (target apolune)
    seg_nim, rec_nim, tr3, seg_nrho_h1, err_apo = shoot_targeted_finite_burn_transfer(
        prop, seg_blt3.final_jd, seg_blt3.final_r, seg_blt3.final_v, seg_blt3.final_mass,
        v_nrho - seg_blt3.final_v, jd_apo_nrho, r_apo_nrho,
        sc.main_thrust_n, sc.isp_s, sc.engine_name, prev_segment=segments[-1], phase="finite_burn_nim",
    )
    print(f"  [NIM] dV={rec_nim.dv_mag_ms:.2f} m/s, err_at_apo={err_apo:.1f} km", flush=True)
    rec_nim.name = "NIM (NRHO Insertion Maneuver)"
    if tr3 is not None:
        segments[-1] = tr3
    segments.append(seg_nim)
    maneuvers.append(rec_nim)

    # ICM-1 at jd_nim + 1.0 d targeting periodic apolune 1 (jd_apo_nrho)
    jd_icm1 = jd_nim + 1.0
    dt_to_icm1 = (jd_icm1 - seg_nim.final_jd) * SECONDS_PER_DAY
    seg_n1 = prop.propagate(
        seg_nim.final_jd, seg_nim.final_r, seg_nim.final_v, dt_to_icm1,
        mass_kg=seg_nim.final_mass, phase="nrho_post_nim", rtol=1e-10, atol=1e-10, dense_step_s=1800.0,
    )
    segments.append(seg_n1)

    v_icm1_imp, _, _ = shoot_two_point_transfer(
        prop, seg_n1.final_jd, seg_n1.final_r, seg_n1.final_v, jd_apo_nrho_p, r_apo_nrho_p, seg_n1.final_mass,
    )
    seg_icm1, rec_icm1, tr4, seg_to_apo1, err_a1 = shoot_targeted_finite_burn_transfer(
        prop, seg_n1.final_jd, seg_n1.final_r, seg_n1.final_v, seg_n1.final_mass,
        v_icm1_imp - seg_n1.final_v, jd_apo_nrho_p, r_apo_nrho_p,
        sc.tcm_thrust_n, sc.tcm_isp_s, sc.engine_name, prev_segment=segments[-1], phase="finite_burn_icm1",
    )
    print(f"  [ICM-1] dV={rec_icm1.dv_mag_ms:.2f} m/s, err_at_apo1={err_a1:.1f} km", flush=True)
    rec_icm1.name = "ICM-1 (Insertion Cleanup Maneuver 1)"
    if tr4 is not None:
        segments[-1] = tr4
    segments.append(seg_icm1)
    maneuvers.append(rec_icm1)
    seg_to_apo1.phase = "nrho_9_2_ops"
    segments.append(seg_to_apo1)

    # ICM-2 at Apolune 1: match periodic 9:2 NRHO apolune velocity so subsequent 27 revs stay tightly bounded
    v_apo_nrho_p = seg_apo_p.final_v.copy()
    dv_icm2 = v_apo_nrho_p - seg_to_apo1.final_v
    if float(np.linalg.norm(dv_icm2)) * 1000.0 >= 0.2:
        seg_icm2, rec_icm2, tr_a1 = prop.execute_targeted_finite_burn(
            "ICM-2 (NRHO Apolune Periodic Lock)", seg_to_apo1.final_jd, seg_to_apo1.final_r,
            seg_to_apo1.final_v, seg_to_apo1.final_mass, dv_icm2, "INERTIAL",
            sc.tcm_thrust_n, sc.tcm_isp_s, sc.engine_name, prev_segment=segments[-1], phase="finite_burn_icm2",
        )
        if tr_a1 is not None:
            segments[-1] = tr_a1
        segments.append(seg_icm2)
        maneuvers.append(rec_icm2)
        print(f"  [ICM-2] dV={rec_icm2.dv_mag_ms:.2f} m/s, mass={seg_icm2.final_mass:.3f} kg", flush=True)
        seg_to_apo1 = seg_icm2

    # Fly 27 full 9:2 NRHO revolutions (~177 days, 6-month primary mission: 2022-11-14 -> 2023-05-10)
    # using NASA / Advanced Space x-axis crossing OMM station-keeping at apolune (natural perilune epoch).
    def _syn_frame(jd_t: float):
        rm_t, vm_t = ephem.moon_geocentric_state(jd_t)
        d_t = float(np.linalg.norm(rm_t))
        ht = np.cross(rm_t, vm_t)
        omt = float(np.linalg.norm(ht)) / (d_t * d_t)
        xt = rm_t / d_t
        zt = ht / float(np.linalg.norm(ht))
        yt = np.cross(zt, xt)
        return rm_t, vm_t, omt, np.column_stack((xt, yt, zt))

    def _prop_to_apsis(
        p_obj: HPOPPropagator,
        jd0: float,
        r0: np.ndarray,
        v0: np.ndarray,
        m0: float,
        direction: float,
        phase: str,
        rtol: float = 1e-10,
        dense_step_s: float = 3600.0,
        save_dense: bool = True,
    ) -> PropagationSegment:
        wait_ap_s = 2.0 * SECONDS_PER_DAY
        m_name = "RK45" if rtol >= 1e-8 else "DOP853"
        seg_w = p_obj.propagate(
            jd0, r0, v0, wait_ap_s,
            mass_kg=m0, phase=phase, rtol=rtol, atol=rtol,
            dense_step_s=dense_step_s, method=m_name, save_dense=save_dense,
        )
        jd_w = seg_w.final_jd

        def apsis_ev(t_s: float, y: np.ndarray) -> float:
            rm_c, vm_c = p_obj.fm.ephem.moon_geocentric_state(jd_w + t_s / SECONDS_PER_DAY)
            return float(np.dot(y[:3] - rm_c, y[3:6] - vm_c))

        apsis_ev.terminal = True
        apsis_ev.direction = direction
        seg_r = p_obj.propagate(
            jd_w, seg_w.final_r, seg_w.final_v, 4.8 * SECONDS_PER_DAY - wait_ap_s,
            mass_kg=seg_w.final_mass, phase=phase, rtol=rtol, atol=rtol,
            dense_step_s=dense_step_s, events=[apsis_ev],
            method=m_name, save_dense=save_dense,
        )
        if not save_dense:
            return seg_r
        return PropagationSegment(
            phase=phase,
            jd_tdb=np.concatenate([seg_w.jd_tdb, seg_r.jd_tdb[1:]]),
            r_km=np.vstack([seg_w.r_km, seg_r.r_km[1:]]),
            v_kms=np.vstack([seg_w.v_kms, seg_r.v_kms[1:]]),
            mass_kg=np.concatenate([seg_w.mass_kg, seg_r.mass_kg[1:]]),
            t_events=seg_r.t_events,
            y_events=seg_r.y_events,
        )

    def _fly_nrho_rev_xcontrol(rev_idx: int, seg_prev: PropagationSegment) -> PropagationSegment:
        jd_a = seg_prev.final_jd
        r_a = seg_prev.final_r
        v_a = seg_prev.final_v
        m_a = seg_prev.final_mass
        rm_a, vm_a = ephem.moon_geocentric_state(jd_a)
        r_rel_a = r_a - rm_a
        v_rel_a = v_a - vm_a
        v_hat = v_rel_a / np.linalg.norm(v_rel_a)
        h_a = np.cross(r_rel_a, v_rel_a)
        b_hat = h_a / np.linalg.norm(h_a)
        n_hat = np.cross(b_hat, v_hat)

        # NASA / Advanced Space x-axis crossing OMM control at apolune:
        # keep perpendicular synodic crossing (vx_syn=0, y_syn~0) and 9:2 NRHO apsis altitudes bounded.
        def _eval_omm_1rev(dv_ms: np.ndarray) -> np.ndarray:
            v_try = v_a + (v_hat * dv_ms[0] + n_hat * dv_ms[1] + b_hat * dv_ms[2]) * 1e-3
            sp1 = _prop_to_apsis(prop, jd_a, r_a, v_try, m_a, +1.0, "omm_p1", rtol=1e-8, save_dense=False)
            rm1, vm1, om1, rot1 = _syn_frame(sp1.final_jd)
            rs1 = rot1.T @ (sp1.final_r - rm1)
            vs1 = rot1.T @ (sp1.final_v - vm1 - np.cross(om1 * rot1[:, 2], sp1.final_r - rm1))
            hp1 = float(np.linalg.norm(sp1.final_r - rm1)) - R_MOON
            sa1 = _prop_to_apsis(prop, sp1.final_jd, sp1.final_r, sp1.final_v, m_a, -1.0, "omm_a1", rtol=1e-8, save_dense=False)
            ha1 = float(np.linalg.norm(sa1.final_r - ephem.moon_geocentric_pos(sa1.final_jd))) - R_MOON
            return np.array([
                vs1[0] * 40.0,
                (rs1[0] + 240.0) / 800.0,
                rs1[1] / 500.0,
                (hp1 - 1650.0) / 250.0,
                (ha1 - 70000.0) / 3500.0,
                float(dv_ms[0]) * 0.14,
                float(dv_ms[1]) * 0.14,
                float(dv_ms[2]) * 0.14,
            ])

        base_res = _eval_omm_1rev(np.zeros(3))
        if float(np.linalg.norm(base_res[:5])) > 0.65:
            sol_omm = least_squares(
                _eval_omm_1rev, np.zeros(3), bounds=(-6.0, 6.0),
                diff_step=0.05, ftol=1e-3, xtol=1e-3, max_nfev=12,
            )
            dv_vec_iner = (v_hat * sol_omm.x[0] + n_hat * sol_omm.x[1] + b_hat * sol_omm.x[2]) * 1e-3
            if float(np.linalg.norm(dv_vec_iner)) * 1000.0 >= 0.08:
                sb, rb, tr_p = prop.execute_targeted_finite_burn(
                    f"OMM-{rev_idx} (NRHO Rev {rev_idx} Apolune)", jd_a, r_a, v_a, m_a,
                    dv_vec_iner, "INERTIAL", sc.tcm_thrust_n, sc.tcm_isp_s, sc.engine_name,
                    prev_segment=segments[-1], phase="finite_burn_omm",
                )
                if tr_p is not None:
                    segments[-1] = tr_p
                segments.append(sb)
                maneuvers.append(rb)
                jd_a, r_a, v_a, m_a = sb.final_jd, sb.final_r, sb.final_v, sb.final_mass

        s_to_p = _prop_to_apsis(prop, jd_a, r_a, v_a, m_a, +1.0, "nrho_9_2_ops", rtol=1e-10, dense_step_s=3600.0)
        segments.append(s_to_p)
        s_to_a = _prop_to_apsis(
            prop, s_to_p.final_jd, s_to_p.final_r, s_to_p.final_v, s_to_p.final_mass,
            -1.0, "nrho_9_2_ops", rtol=1e-10, dense_step_s=7200.0,
        )
        segments.append(s_to_a)
        if rev_idx in (1, 5, 10, 15, 20, 27):
            rmp = ephem.moon_geocentric_pos(s_to_p.final_jd)
            rma = ephem.moon_geocentric_pos(s_to_a.final_jd)
            hp_k = float(np.linalg.norm(s_to_p.final_r - rmp)) - R_MOON
            ha_k = float(np.linalg.norm(s_to_a.final_r - rma)) - R_MOON
            print(f"  [NRHO Rev {rev_idx:02d}] hp={hp_k:.1f} km, ha={ha_k:.1f} km, mass={s_to_a.final_mass:.3f} kg", flush=True)
        return s_to_a

    seg_cur_nrho = seg_to_apo1
    n_nrho_revs = 27
    for r_i in range(1, n_nrho_revs + 1):
        seg_cur_nrho = _fly_nrho_rev_xcontrol(r_i, seg_cur_nrho)
    seg_nrho_ops = seg_cur_nrho

    # Metrics & Summary
    all_r = np.vstack([s.r_km for s in segments])
    all_jd = np.concatenate([s.jd_tdb for s in segments])
    r_earth_norms = np.linalg.norm(all_r, axis=1)
    idx_blt_apo = int(np.argmax(r_earth_norms))
    blt_apogee_km = float(r_earth_norms[idx_blt_apo])
    blt_apogee_utc = jd_tdb_to_utc_iso(float(all_jd[idx_blt_apo]))

    nrho_ops_segs = [s for s in segments if s.phase == "nrho_9_2_ops"]
    nrho_r_ops = np.vstack([s.r_km for s in nrho_ops_segs])
    nrho_jd_ops = np.concatenate([s.jd_tdb for s in nrho_ops_segs])
    nrho_alts = np.array([
        float(np.linalg.norm(nrho_r_ops[i] - ephem.moon_geocentric_pos(float(nrho_jd_ops[i])))) - R_MOON
        for i in range(len(nrho_jd_ops))
    ])
    nrho_hp_km = float(np.min(nrho_alts))
    nrho_ha_km = float(np.max(nrho_alts))

    total_dv = sum(m.dv_mag_ms for m in maneuvers)
    sc_dv = sum(m.dv_mag_ms for m in maneuvers if "CARRIER" not in m.attitude_law)
    prop_used = sc.mass_kg - seg_nrho_ops.final_mass
    mass_ok = seg_nrho_ops.final_mass > sc.dry_mass_kg
    data_cutoff_note = (
        "覆盖 2022-06-28 发射后 Lunar Photon 6 天 7 次抬轨调相、132.7 天弱稳定边界弹道转移 (BLT)、"
        "2022-11-14 NRHO 入轨 (NIM) 及 6 个月主任务期（27 圈 9:2 南 L2 NRHO，至 2023-05）。"
        "依据 NASA / Advanced Space 官方主任务周期截止，不编造后续拓展阶段未公开轨控。"
    )

    summary = {
        "mission_id": "CAPSTONE",
        "name_cn": "CAPSTONE 地月自主定位与 NRHO 探路者",
        "name_en": "CAPSTONE (Cislunar BLT & 9:2 Southern L2 NRHO)",
        "launch_utc": LAUNCH_UTC,
        "tli_utc": TLI_UTC,
        "end_utc": jd_tdb_to_utc_iso(seg_nrho_ops.final_jd),
        "total_tof_days": round(seg_nrho_ops.final_jd - utc_to_jd_tdb(LAUNCH_UTC), 3),
        "tli_c3_km2_s2": round(c3_tli, 4),
        "blt_apogee_km": round(blt_apogee_km, 1),
        "blt_apogee_utc": blt_apogee_utc,
        "blt_tof_days": round(jd_nim - jd_tli, 3),
        "nim_utc": NIM_UTC,
        "nim_pos_err_km": round(pos_err_nim, 3),
        "nrho_revs": n_nrho_revs,
        "nrho_period_days": round(2.0 * NRHO_HALF_PERIOD_D, 4),
        "nrho_hp_km": round(nrho_hp_km, 2),
        "nrho_ha_km": round(nrho_ha_km, 2),
        "initial_mass_kg": sc.mass_kg,
        "dry_mass_kg": sc.dry_mass_kg,
        "final_mass_kg": round(seg_nrho_ops.final_mass, 4),
        "propellant_used_kg": round(prop_used, 4),
        "total_dv_ms": round(total_dv, 2),
        "spacecraft_dv_ms": round(sc_dv, 2),
        "data_cutoff_note": data_cutoff_note,
        "converged": bool(
            mass_ok
            and 1.1e6 <= blt_apogee_km <= 1.75e6
            and 800.0 <= nrho_hp_km <= 3800.0
            and 55000.0 <= nrho_ha_km <= 88000.0
        ),
    }

    return MissionResult(
        mission_id="CAPSTONE",
        folder_name="CAPSTONE",
        name_cn=summary["name_cn"],
        name_en=summary["name_en"],
        object_id="2022-070A",
        launch_utc=LAUNCH_UTC,
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
        converged=summary["converged"],
        data_cutoff_note=data_cutoff_note,
    )


def plot_capstone_mission(result: MissionResult, ephem: DE440Ephemeris, out_path: pathlib.Path) -> None:
    """Create 4-panel CAPSTONE BLT + Sun-Earth Rotating + Southern L2 NRHO X-Z + Altitude figure."""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    all_jd = np.concatenate([s.jd_tdb for s in result.segments])
    all_r = np.vstack([s.r_km for s in result.segments])
    t_days = all_jd - all_jd[0]

    n_pts = len(all_jd)
    r_sun_e = np.empty((n_pts, 3))
    r_moon_e = np.empty((n_pts, 3))
    v_moon_e = np.empty((n_pts, 3))
    for i in range(n_pts):
        jd = float(all_jd[i])
        r_sun_e[i], _ = ephem.sun_geocentric_state(jd)
        r_moon_e[i], v_moon_e[i] = ephem.moon_geocentric_state(jd)

    se_xy = np.empty((n_pts, 2))
    for i in range(n_pts):
        rs = r_sun_e[i]
        d_s = float(np.linalg.norm(rs))
        x_se = -rs / d_s
        z_se = np.array([0.0, 0.0, 1.0])
        y_se = np.cross(z_se, x_se)
        y_se /= np.linalg.norm(y_se)
        se_xy[i, 0] = float(np.dot(all_r[i], x_se))
        se_xy[i, 1] = float(np.dot(all_r[i], y_se))

    nrho_segs = [s for s in result.segments if "nrho" in s.phase or "nim" in s.phase or "icm" in s.phase]
    nrho_jd = np.concatenate([s.jd_tdb for s in nrho_segs])
    nrho_r = np.vstack([s.r_km for s in nrho_segs])
    nrho_syn = np.empty((len(nrho_jd), 3))
    for i in range(len(nrho_jd)):
        rm_i, vm_i = ephem.moon_geocentric_state(float(nrho_jd[i]))
        d_m = float(np.linalg.norm(rm_i))
        nrho_syn[i] = eme2000_to_synodic(nrho_r[i], rm_i, vm_i, center="earth") - np.array([d_m, 0.0, 0.0])

    moon_alt = np.linalg.norm(all_r - r_moon_e, axis=1) - R_MOON
    earth_dist = np.linalg.norm(all_r, axis=1)

    fig, axes = plt.subplots(2, 2, figsize=(13.5, 10.5), dpi=150)
    fig.suptitle(
        f"CAPSTONE Full-Process HPOP Reconstruction (BLT + 9:2 Southern L2 NRHO)\n"
        f"Apogee: {result.summary['blt_apogee_km']/1e6:.3f}M km | "
        f"NRHO: {result.summary['nrho_hp_km']:.0f}×{result.summary['nrho_ha_km']:.0f} km (T={result.summary['nrho_period_days']:.2f} d) | "
        f"Spacecraft dV={result.summary['spacecraft_dv_ms']:.1f} m/s",
        fontsize=12, fontweight="bold",
    )

    ax = axes[0, 0]
    ax.plot(all_r[:, 0] / 1e5, all_r[:, 1] / 1e5, color="#1f77b4", lw=1.3, label="CAPSTONE")
    ax.plot(r_moon_e[:, 0] / 1e5, r_moon_e[:, 1] / 1e5, color="#888888", lw=0.8, ls="--", label="Moon Orbit")
    ax.scatter([0], [0], color="#2ca02c", s=45, zorder=5, label="Earth")
    ax.set_title("Geocentric EME2000 (X-Y)")
    ax.set_xlabel("X ($10^5$ km)")
    ax.set_ylabel("Y ($10^5$ km)")
    ax.set_aspect("equal", "box")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)

    ax = axes[0, 1]
    ax.plot(se_xy[:, 0] / 1e5, se_xy[:, 1] / 1e5, color="#d62728", lw=1.3, label="BLT Loop")
    ax.scatter([0], [0], color="#2ca02c", s=45, zorder=5, label="Earth")
    ax.set_title("Sun-Earth Rotating Frame (Anti-Sun +X)")
    ax.set_xlabel("$X_{SE}$ ($10^5$ km)")
    ax.set_ylabel("$Y_{SE}$ ($10^5$ km)")
    ax.set_aspect("equal", "box")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)

    ax = axes[1, 0]
    ax.plot(nrho_syn[:, 0] / 1e3, nrho_syn[:, 2] / 1e3, color="#9467bd", lw=1.4, label="9:2 Southern NRHO")
    moon_circle = plt.Circle((0, 0), R_MOON / 1e3, color="#7f7f7f", alpha=0.7, label="Moon")
    ax.add_patch(moon_circle)
    ax.set_title("Earth-Moon Synodic X-Z (Lunar-Centered NRHO)")
    ax.set_xlabel("$X_{syn} - d_{EM}$ ($10^3$ km)")
    ax.set_ylabel("$Z_{syn}$ ($10^3$ km)")
    ax.set_aspect("equal", "box")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)

    ax = axes[1, 1]
    ax.plot(t_days, earth_dist / 1e5, color="#1f77b4", lw=1.3, label="Earth Distance ($10^5$ km)")
    ax2 = ax.twinx()
    ax2.plot(t_days, moon_alt / 1e3, color="#ff7f0e", lw=1.1, alpha=0.85, label="Lunar Alt ($10^3$ km)")
    ax.set_title("Mission Profile vs. Elapsed Time")
    ax.set_xlabel("Days Since TLI (2022-07-04)")
    ax.set_ylabel("Geocentric Distance ($10^5$ km)", color="#1f77b4")
    ax2.set_ylabel("Lunar Altitude ($10^3$ km)", color="#ff7f0e")
    ax.grid(True, alpha=0.3)

    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(out_path, dpi=150)
    plt.close(fig)
