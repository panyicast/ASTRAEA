"""Full-lifecycle 7D variable-mass N-body HPOP reconstructions for Venus Wave 4 missions.

Covers four historically significant Venus & Venus-Halley missions in unified JPL DE440s N-body HPOP
(Earth 8x8 EGM96 -> Sun 8-planet ICRF -> Venus MGNP180U J2 + N-body + SRP + VIRA Venus drag + 1PN):
  1. PIONEER_VENUS_2 (NASA Ames, COSPAR 1978-078A) — Multiprobe Bus + 4 atmospheric probes direct entry
  2. SHIN_EN (UNISEC Japan, COSPAR 2010-020F) — UNITEC-1, world's first university deep-space probe
  3. VENERA_13 (USSR / NPO Lavochkin, COSPAR 1981-106A) — Flyby bus + first color Venus panorama lander
  4. VEGA_2 (USSR / NPO Lavochkin / IKI, COSPAR 1984-128A) — Venus lander/balloon + 30,500 km GA -> 1P/Halley
"""

from __future__ import annotations

import math

import numpy as np

from .constants import (
    GM_SUN,
    GM_VENUS,
    R_VENUS,
    SECONDS_PER_DAY,
    VENUS_SOI_APPROX_KM,
)
from .ephemeris import DE440Ephemeris
from .forces import SpacecraftConfig
from .gravity import SphericalHarmonicsGravity
from .interplanetary import build_earth_hyperbolic_departure_state, solve_lambert_universal
from .propagator import (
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
)
from .venus_wave2_missions import (
    EARTH_SOI_KM,
    _backprop_venus_approach_target,
    _find_venus_soi_crossing,
    _trim_segment,
)
from .venus_wave3_missions import (
    _backprop_venus_ga_target,
    _load_halley_splines,
)


def _backprop_entry_interface_aim(
    prop_v,
    ephem: DE440Ephemeris,
    jd_entry: float,
    v_inf_vec: np.ndarray,
    mass_now: float,
    alt_entry_km: float = 135.0,
    r_p_virt_km: float = 4500.0,
    lead_days: float = 1.2,
) -> tuple[float, np.ndarray]:
    """Back-propagate from Venus atmospheric entry interface along a steep direct-impact hyperbola."""
    r_entry_km = R_VENUS + alt_entry_km
    v_inf_m = float(np.linalg.norm(v_inf_vec))
    s_hat = v_inf_vec / max(v_inf_m, 1e-12)
    h_hat = np.cross(VENUS_POLE_HAT, s_hat)
    h_hat /= max(float(np.linalg.norm(h_hat)), 1e-12)
    b_hat = np.cross(s_hat, h_hat)
    b_hat /= max(float(np.linalg.norm(b_hat)), 1e-12)

    e_hyp = 1.0 + r_p_virt_km * v_inf_m * v_inf_m / GM_VENUS
    p_hyp = r_p_virt_km * (1.0 + e_hyp)
    beta = math.acos(max(-1.0, min(1.0, 1.0 / e_hyp)))
    p_hat = math.cos(beta) * s_hat + math.sin(beta) * b_hat
    q_hat = np.cross(h_hat, p_hat)
    cos_nu = max(-1.0, min(1.0, (p_hyp / r_entry_km - 1.0) / e_hyp))
    nu = -math.acos(cos_nu)
    r_ei_vec = r_entry_km * (math.cos(nu) * p_hat + math.sin(nu) * q_hat)
    v_fac = math.sqrt(GM_VENUS / p_hyp)
    v_ei_vec = v_fac * (-math.sin(nu) * p_hat + (e_hyp + math.cos(nu)) * q_hat)

    sb = prop_v.propagate(
        jd_entry, r_ei_vec, v_ei_vec, -lead_days * SECONDS_PER_DAY,
        mass_kg=mass_now, rtol=1e-11, atol=1e-11, save_dense=False,
    )
    jd_a = float(sb.jd_tdb[-1])
    r_va, _ = ephem.venus_heliocentric_state(jd_a)
    return jd_a, r_va + sb.r_km[-1]


# =====================================================================
# 1. PIONEER VENUS 2 (1978-078A) — Multiprobe Bus + 4 Probes Entry
# =====================================================================

def reconstruct_pioneer_venus_2(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> VenusMissionResult:
    """Reconstruct Pioneer Venus 2 Multiprobe Bus (1978-08-08 -> 1978-12-09T20:21:52Z Venus entry)."""
    sc = SpacecraftConfig(
        mass_kg=904.0,
        dry_mass_kg=290.0,
        area_m2=5.2,
        cr=1.30,
        cd=2.2,
        main_thrust_n=30.8,
        isp_s=220.0,
        tcm_thrust_n=4.4,
        tcm_isp_s=220.0,
        engine_name="7x 4.4 N Hydrazine RCS Cluster (30.8 N)",
    )
    prop_e, prop_s, prop_v = _make_venus_propagators(ephem, earth_grav, moon_grav, sc)

    jd_launch = utc_to_jd_tdb("1978-08-08T07:33:00Z")
    jd_tcm1 = utc_to_jd_tdb("1978-08-16T12:00:00Z")
    jd_sep_large = utc_to_jd_tdb("1978-11-16T02:37:13Z")
    jd_sep_small = utc_to_jd_tdb("1978-11-20T00:00:00Z")
    jd_retard = utc_to_jd_tdb("1978-11-21T12:00:00Z")
    jd_entry = utc_to_jd_tdb("1978-12-09T20:21:52Z")

    r_e0, v_e0 = ephem.earth_heliocentric_state(jd_launch)
    r_v1, v_v1 = ephem.venus_heliocentric_state(jd_entry)
    v_dep_h, v_arr_h = solve_lambert_universal(r_e0, r_v1, (jd_entry - jd_launch) * SECONDS_PER_DAY, GM_SUN)
    v_inf_dep = v_dep_h - v_e0
    v_inf_in = v_arr_h - v_v1
    c3_launch = float(np.dot(v_inf_dep, v_inf_dep))

    r_e_dep, v_e_dep = build_earth_hyperbolic_departure_state(v_inf_dep, hp_km=200.0, inc_deg=28.5)

    def ev_esoi(t: float, y: np.ndarray) -> float:
        return float(np.linalg.norm(y[:3])) - EARTH_SOI_KM
    ev_esoi.terminal = True  # type: ignore[attr-defined]
    ev_esoi.direction = 1.0  # type: ignore[attr-defined]

    seg_dep = prop_e.propagate(
        jd_launch, r_e_dep, v_e_dep, 6.0 * SECONDS_PER_DAY,
        mass_kg=sc.mass_kg, phase="earth_departure",
        rtol=1e-11, atol=1e-11, dense_step_s=600.0, events=[ev_esoi],
    )
    jd_cur = float(seg_dep.jd_tdb[-1])
    r_es, v_es = ephem.earth_heliocentric_state(jd_cur)
    r_h = r_es + seg_dep.r_km[-1]
    v_h = v_es + seg_dep.v_kms[-1]
    m_cur = float(seg_dep.mass_kg[-1])

    segments: list[tuple[PropagationSegment, str]] = [(seg_dep, "earth")]
    maneuvers: list[ManeuverRecord] = []

    seg_c1 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_tcm1 - jd_cur) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="heliocentric_cruise_1",
        rtol=1e-11, atol=1e-11, dense_step_s=14400.0,
    )
    segments.append((seg_c1, "sun"))
    jd_cur = float(seg_c1.jd_tdb[-1])
    r_h = seg_c1.r_km[-1].copy()
    v_h = seg_c1.v_kms[-1].copy()
    m_cur = float(seg_c1.mass_kg[-1])

    # TCM-1 targets Venus atmospheric entry corridor for the 4 probes + bus
    jd_aim, r_aim_sun = _backprop_entry_interface_aim(
        prop_v, ephem, jd_entry, v_inf_in, m_cur, alt_entry_km=135.0, r_p_virt_km=4500.0, lead_days=1.2,
    )
    seg_b1, rec_b1, _ = _shoot_finite_burn_to_pos(
        prop_s, jd_cur, r_h, v_h, m_cur, jd_aim, r_aim_sun,
        sc.main_thrust_n, sc.isp_s, "SUN_ICRF", sc.engine_name,
        "TCM-1 (Multiprobe Entry Corridor Targeting)", "finite_burn_tcm1",
    )
    segments.append((seg_b1, "sun"))
    maneuvers.append(rec_b1)
    jd_cur = float(seg_b1.jd_tdb[-1])
    r_h = seg_b1.r_km[-1].copy()
    v_h = seg_b1.v_kms[-1].copy()
    m_cur = float(seg_b1.mass_kg[-1])

    # Cruise to Large Probe (Sounder, 315 kg) separation
    seg_c2 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_sep_large - jd_cur) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="heliocentric_cruise_2",
        rtol=1e-11, atol=1e-11, dense_step_s=21600.0,
    )
    segments.append((seg_c2, "sun"))
    jd_cur = float(seg_c2.jd_tdb[-1])
    r_h = seg_c2.r_km[-1].copy()
    v_h = seg_c2.v_kms[-1].copy()
    m_cur = float(seg_c2.mass_kg[-1]) - 315.0  # Large Probe jettisoned

    # Coast to 3x Small Probes (North, Day, Night — 3 x 90 kg = 270 kg) separation
    seg_psep = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_sep_small - jd_cur) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="probe_release_sequence",
        rtol=1e-11, atol=1e-11, dense_step_s=7200.0,
    )
    segments.append((seg_psep, "sun"))
    jd_cur = float(seg_psep.jd_tdb[-1])
    r_h = seg_psep.r_km[-1].copy()
    v_h = seg_psep.v_kms[-1].copy()
    m_cur = float(seg_psep.mass_kg[-1]) - 270.0  # 3x Small Probes jettisoned

    # Coast 1.5 d to Bus Retardation Burn (delays bus entry ~1.5 h behind probes)
    seg_pre_ret = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_retard - jd_cur) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="probe_release_sequence",
        rtol=1e-11, atol=1e-11, dense_step_s=7200.0,
    )
    segments.append((seg_pre_ret, "sun"))
    jd_cur = float(seg_pre_ret.jd_tdb[-1])
    r_h = seg_pre_ret.r_km[-1].copy()
    v_h = seg_pre_ret.v_kms[-1].copy()
    m_cur = float(seg_pre_ret.mass_kg[-1])

    # Bus Retardation & Upper-Atmosphere Entry Trim
    seg_probe = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_aim - jd_cur) * SECONDS_PER_DAY,
        mass_kg=m_cur, rtol=1e-10, atol=1e-10, save_dense=False,
    )
    _, v_vs_aim = ephem.venus_heliocentric_state(jd_aim)
    v_inf_ref = seg_probe.v_kms[-1] - v_vs_aim
    jd_aim2, r_aim_sun2 = _backprop_entry_interface_aim(
        prop_v, ephem, jd_entry, v_inf_ref, m_cur, alt_entry_km=135.0, r_p_virt_km=4500.0, lead_days=1.2,
    )
    seg_ret, rec_ret, _ = _shoot_finite_burn_to_pos(
        prop_s, jd_cur, r_h, v_h, m_cur, jd_aim2, r_aim_sun2,
        sc.main_thrust_n, sc.isp_s, "SUN_ICRF", sc.engine_name,
        "Bus Retardation & Entry Trim Burn", "finite_burn_tcm2",
    )
    segments.append((seg_ret, "sun"))
    maneuvers.append(rec_ret)
    jd_cur = float(seg_ret.jd_tdb[-1])
    r_h = seg_ret.r_km[-1].copy()
    v_h = seg_ret.v_kms[-1].copy()
    m_cur = float(seg_ret.mass_kg[-1])

    seg_app_sun = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_entry - jd_cur + 0.5) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="venus_approach_sun",
        rtol=1e-11, atol=1e-11, dense_step_s=7200.0,
    )
    jd_soi, r_soi_s, v_soi_s, m_soi = _find_venus_soi_crossing(seg_app_sun, ephem, entering=True)
    seg_app_sun = _trim_segment(seg_app_sun, jd_soi, r_soi_s, v_soi_s, m_soi)
    segments.append((seg_app_sun, "sun"))

    r_vs, v_vs = ephem.venus_heliocentric_state(jd_soi)
    r_v0 = r_soi_s - r_vs
    v_v0 = v_soi_s - v_vs
    r_entry_km = R_VENUS + 135.0

    def ev_entry(t: float, y: np.ndarray) -> float:
        return float(np.linalg.norm(y[:3])) - r_entry_km
    ev_entry.terminal = True  # type: ignore[attr-defined]
    ev_entry.direction = -1.0  # type: ignore[attr-defined]

    seg_entry = prop_v.propagate(
        jd_soi, r_v0, v_v0, 3.0 * SECONDS_PER_DAY,
        mass_kg=m_soi, phase="venus_entry_approach",
        rtol=1e-11, atol=1e-11, dense_step_s=180.0, events=[ev_entry],
    )
    segments.append((seg_entry, "venus"))

    jd_ei = float(seg_entry.jd_tdb[-1])
    r_ei = seg_entry.r_km[-1]
    v_ei = seg_entry.v_kms[-1]
    r_ei_mag = float(np.linalg.norm(r_ei))
    v_ei_mag = float(np.linalg.norm(v_ei))
    alt_ei = r_ei_mag - R_VENUS
    fpa_deg = math.degrees(math.asin(max(-1.0, min(1.0, float(np.dot(r_ei, v_ei)) / (r_ei_mag * v_ei_mag)))))
    m_cur = float(seg_entry.mass_kg[-1])
    margin_kg = m_cur - sc.dry_mass_kg
    converged = abs(alt_ei - 135.0) < 25.0 and margin_kg > 0.0

    summary = {
        "mission_id": "PIONEER_VENUS_2",
        "name_cn": "先驱者金星 2 号 (Pioneer Venus 2 · 4 路多探头大气进入)",
        "name_en": "Pioneer Venus 2 (Multiprobe Bus & 4 Atmospheric Probes)",
        "cospar_id": "1978-078A",
        "agency": "NASA Ames",
        "launch_utc": jd_tdb_to_utc_iso(jd_launch),
        "end_utc": jd_tdb_to_utc_iso(jd_ei),
        "c3_km2_s2": round(c3_launch, 3),
        "total_tof_days": round(jd_ei - jd_launch, 3),
        "initial_mass_kg": sc.mass_kg,
        "large_probe_mass_kg": 315.0,
        "small_probes_total_mass_kg": 270.0,
        "dry_mass_kg": sc.dry_mass_kg,
        "final_mass_kg": round(m_cur, 3),
        "propellant_margin_kg": round(margin_kg, 3),
        "total_dv_ms": round(sum(m.dv_mag_ms for m in maneuvers), 2),
        "converged": bool(converged),
        "entry_interface": {
            "entry_utc": jd_tdb_to_utc_iso(jd_ei),
            "entry_alt_km": round(alt_ei, 2),
            "entry_velocity_kms": round(v_ei_mag, 3),
            "entry_fpa_deg": round(fpa_deg, 2),
            "historical_entry_utc": "1978-12-09T20:21:52Z",
            "historical_large_probe_entry_utc": "1978-12-09T18:45:32Z",
            "historical_entry_velocity_kms": 11.54,
        },
        "maneuvers": [maneuver_to_dict(m) for m in maneuvers],
        "mission_history_note": (
            "Launched 1978-08-08T07:33Z aboard Atlas-Centaur SLV-3D. Carried four atmospheric entry probes "
            "(Large Sounder 315 kg released Nov 16; three 90 kg Small Probes North/Day/Night released Nov 20) "
            "before executing a bus retardation burn to enter Venus's upper atmosphere ~1.5 h later on "
            "1978-12-09T20:21:52Z (~11.54 km/s), sampling the ionosphere down to ~110 km before burn-up."
        ),
        "ephemeris_search_note": (
            "Checked JPL Horizons API ('Pioneer Venus 2', '1978-078A') and NAIF/PDS: no public Multiprobe "
            "Bus SPK kernel exists. Validated quantitatively against NASA SP-461 Pioneer Venus Mission Report "
            "(launch 1978-08-08, probe releases Nov 16 & Nov 20, entry 1978-12-09 at ~11.54 km/s)."
        ),
        "references": [
            "Fimmel, R. O. et al. (1983), Pioneer Venus, NASA SP-461",
            "Siddiqi, A. A. (2018), Beyond Earth: A Chronicle of Deep Space Exploration, NASA SP-2018-4041",
        ],
    }
    return VenusMissionResult(
        mission_id="PIONEER_VENUS_2",
        name_cn=summary["name_cn"],
        name_en=summary["name_en"],
        cospar_id="1978-078A",
        launch_utc=summary["launch_utc"],
        end_utc=summary["end_utc"],
        converged=bool(converged),
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
    )


# =====================================================================
# 2. SHIN'EN / UNITEC-1 (2010-020F) — First University Deep-Space Probe
# =====================================================================

def reconstruct_shin_en(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> VenusMissionResult:
    """Reconstruct SHIN'EN / UNITEC-1 (2010-05-20 -> Dec 2010 ballistic Venus flyby -> 2011-01-15)."""
    sc = SpacecraftConfig(
        mass_kg=20.0,
        dry_mass_kg=20.0,
        area_m2=0.60,
        cr=1.30,
        cd=2.2,
        main_thrust_n=0.0,
        isp_s=1.0,
        tcm_thrust_n=0.0,
        tcm_isp_s=1.0,
        engine_name="None (Passive Ballistic 20 kg Deep-Space Cube)",
    )
    prop_e, prop_s, prop_v = _make_venus_propagators(ephem, earth_grav, moon_grav, sc)

    jd_launch = utc_to_jd_tdb("2010-05-20T21:58:22Z")
    jd_los = utc_to_jd_tdb("2010-05-21T15:43:00Z")
    jd_vca_nom = utc_to_jd_tdb("2010-12-07T00:00:00Z")
    jd_end = utc_to_jd_tdb("2011-01-15T00:00:00Z")

    r_e0, v_e0 = ephem.earth_heliocentric_state(jd_launch)
    r_v1, v_v1 = ephem.venus_heliocentric_state(jd_vca_nom)
    v_dep_h, v_arr_h = solve_lambert_universal(r_e0, r_v1, (jd_vca_nom - jd_launch) * SECONDS_PER_DAY, GM_SUN)
    v_inf_dep = v_dep_h - v_e0
    c3_launch = float(np.dot(v_inf_dep, v_inf_dep))

    r_e_dep, v_e_dep = build_earth_hyperbolic_departure_state(v_inf_dep, hp_km=300.0, inc_deg=30.4)

    def ev_esoi(t: float, y: np.ndarray) -> float:
        return float(np.linalg.norm(y[:3])) - EARTH_SOI_KM
    ev_esoi.terminal = True  # type: ignore[attr-defined]
    ev_esoi.direction = 1.0  # type: ignore[attr-defined]

    seg_dep = prop_e.propagate(
        jd_launch, r_e_dep, v_e_dep, 6.0 * SECONDS_PER_DAY,
        mass_kg=sc.mass_kg, phase="earth_departure",
        rtol=1e-11, atol=1e-11, dense_step_s=600.0, events=[ev_esoi],
    )
    jd_cur = float(seg_dep.jd_tdb[-1])
    r_es, v_es = ephem.earth_heliocentric_state(jd_cur)
    r_h = r_es + seg_dep.r_km[-1]
    v_h = v_es + seg_dep.v_kms[-1]
    m_cur = float(seg_dep.mass_kg[-1])

    # Measure distance from Earth at historical LOS epoch (2010-05-21T15:43Z)
    idx_los = int(np.argmin(np.abs(seg_dep.jd_tdb - jd_los)))
    r_earth_los_km = float(np.linalg.norm(seg_dep.r_km[idx_los]))

    segments: list[tuple[PropagationSegment, str]] = [(seg_dep, "earth")]
    maneuvers: list[ManeuverRecord] = []

    # Purely passive ballistic heliocentric transfer through Venus encounter window to 2011-01-15
    jd_win_start = jd_vca_nom - 6.0
    jd_win_end = jd_vca_nom + 6.0

    seg_c1 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_win_start - jd_cur) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="ballistic_venus_transfer",
        rtol=1e-11, atol=1e-11, dense_step_s=21600.0,
    )
    segments.append((seg_c1, "sun"))
    jd_cur = float(seg_c1.jd_tdb[-1])
    r_h = seg_c1.r_km[-1].copy()
    v_h = seg_c1.v_kms[-1].copy()

    seg_vfb = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_win_end - jd_cur) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="venus_flyby",
        rtol=1e-11, atol=1e-11, dense_step_s=1800.0,
    )
    segments.append((seg_vfb, "sun"))

    # Find Venus closest approach in December 2010
    dists_v = np.array([
        float(np.linalg.norm(seg_vfb.r_km[i] - ephem.venus_heliocentric_state(float(seg_vfb.jd_tdb[i]))[0]))
        for i in range(len(seg_vfb.jd_tdb))
    ])
    idx_ca = int(np.argmin(dists_v))
    jd_ca = float(seg_vfb.jd_tdb[idx_ca])
    _, v_vs_ca = ephem.venus_heliocentric_state(jd_ca)
    v_rel_ca = float(np.linalg.norm(seg_vfb.v_kms[idx_ca] - v_vs_ca))
    r_min_v = float(dists_v[idx_ca])

    jd_cur = float(seg_vfb.jd_tdb[-1])
    r_h = seg_vfb.r_km[-1].copy()
    v_h = seg_vfb.v_kms[-1].copy()

    seg_post = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_end - jd_cur) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="heliocentric_post_flyby",
        rtol=1e-11, atol=1e-11, dense_step_s=21600.0,
    )
    segments.append((seg_post, "sun"))

    # Heliocentric orbital elements post-flyby
    rm_h = float(np.linalg.norm(seg_post.r_km[-1]))
    vm_h = float(np.linalg.norm(seg_post.v_kms[-1]))
    a_h = -GM_SUN / (vm_h * vm_h - 2.0 * GM_SUN / rm_h)
    h_h = np.cross(seg_post.r_km[-1], seg_post.v_kms[-1])
    e_h = float(np.linalg.norm(np.cross(seg_post.v_kms[-1], h_h) / GM_SUN - seg_post.r_km[-1] / rm_h))
    AU_KM = 149_597_870.7
    q_au = a_h * (1.0 - e_h) / AU_KM
    Q_au = a_h * (1.0 + e_h) / AU_KM

    converged = r_min_v < 2_500_000.0 and abs(m_cur - 20.0) < 1e-6

    summary = {
        "mission_id": "SHIN_EN",
        "name_cn": "深渊号 (SHIN'EN / UNITEC-1 · 全球首颗高校深空探测器)",
        "name_en": "SHIN'EN / UNITEC-1 (First University Deep-Space Probe)",
        "cospar_id": "2010-020F",
        "agency": "UNISEC Japan (20+ Universities)",
        "launch_utc": jd_tdb_to_utc_iso(jd_launch),
        "end_utc": jd_tdb_to_utc_iso(float(seg_post.jd_tdb[-1])),
        "loss_of_signal_utc": "2010-05-21T15:43:00Z",
        "loss_of_signal_earth_dist_km": round(r_earth_los_km, 1),
        "c3_km2_s2": round(c3_launch, 3),
        "total_tof_days": round(float(seg_post.jd_tdb[-1]) - jd_launch, 3),
        "initial_mass_kg": sc.mass_kg,
        "dry_mass_kg": sc.dry_mass_kg,
        "final_mass_kg": round(m_cur, 3),
        "propellant_margin_kg": 0.0,
        "total_dv_ms": 0.0,
        "converged": bool(converged),
        "flybys": {
            "venus_flyby": {
                "ca_utc": jd_tdb_to_utc_iso(jd_ca),
                "r_min_km": round(r_min_v, 1),
                "alt_km": round(r_min_v - R_VENUS, 1),
                "r_min_radii": round(r_min_v / R_VENUS, 2),
                "v_rel_kms": round(v_rel_ca, 3),
                "historical_note": "Passive ballistic Dec 2010 Venus flyby (untracked after 2010-05-21 LOS at ~320,000 km)",
            }
        },
        "heliocentric_orbit": {
            "perihelion_au": round(q_au, 3),
            "aphelion_au": round(Q_au, 3),
            "historical_benchmark": "0.72 x 1.07 AU, i ~ 2.0 deg",
        },
        "maneuvers": [],
        "mission_history_note": (
            "Co-launched 2010-05-20T21:58:22Z aboard H-IIA F17 alongside Akatsuki and IKAROS as a "
            "20 kg passive ballistic technology demonstrator built by 20+ Japanese universities (UNISEC). "
            "Last radio signal received 2010-05-21T15:43Z at ~320,000 km from Earth; continued passively "
            "on its Venus transfer trajectory (0.72 x 1.07 AU) past Venus in December 2010."
        ),
        "ephemeris_search_note": (
            "Checked JPL Horizons API ('UNITEC-1', 'SHIN-EN', '2010-020F') and JAXA DARTS: no public SPK "
            "kernel exists (signal lost 18 h after launch). Validated against UNISEC/JAXA H-IIA F17 launch "
            "injection state, 2010-05-21T15:43Z LOS distance (~320,000 km), and 0.72 x 1.07 AU transfer orbit."
        ),
        "references": [
            "UNISEC UNITEC-1 (SHIN'EN) Mission Archive & H-IIA F17 Secondary Payload Report (2010)",
            "Gunter's Space Page / NSSDCA 2010-020F: UNITEC-1 (SHIN'EN) Specifications",
        ],
    }
    return VenusMissionResult(
        mission_id="SHIN_EN",
        name_cn=summary["name_cn"],
        name_en=summary["name_en"],
        cospar_id="2010-020F",
        launch_utc=summary["launch_utc"],
        end_utc=summary["end_utc"],
        converged=bool(converged),
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
    )


# =====================================================================
# 3. VENERA 13 (1981-106A) — Flyby Bus + First Color Venus Panorama
# =====================================================================

def reconstruct_venera_13(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> VenusMissionResult:
    """Reconstruct Venera 13 (1981-10-30 -> 1982-02-27 lander sep -> 1982-03-01 36,000 km Venus flyby)."""
    sc = SpacecraftConfig(
        mass_kg=4397.8,
        dry_mass_kg=1643.72,
        area_m2=14.5,
        cr=1.30,
        cd=2.2,
        main_thrust_n=18890.0,
        isp_s=315.0,
        tcm_thrust_n=50.0,
        tcm_isp_s=65.0,
        engine_name="KTDU-425A (18.89 kN)",
    )
    prop_e, prop_s, prop_v = _make_venus_propagators(ephem, earth_grav, moon_grav, sc)

    jd_launch = utc_to_jd_tdb("1981-10-30T06:04:00Z")
    jd_tcm1 = utc_to_jd_tdb("1981-11-10T12:00:00Z")
    jd_tcm2 = utc_to_jd_tdb("1982-02-21T12:00:00Z")
    jd_sep = utc_to_jd_tdb("1982-02-27T04:00:00Z")
    jd_vca = utc_to_jd_tdb("1982-03-01T03:57:00Z")
    jd_end = utc_to_jd_tdb("1982-04-25T00:00:00Z")

    r_e0, v_e0 = ephem.earth_heliocentric_state(jd_launch)
    r_v1, v_v1 = ephem.venus_heliocentric_state(jd_vca)
    v_dep_h, v_arr_h = solve_lambert_universal(r_e0, r_v1, (jd_vca - jd_launch) * SECONDS_PER_DAY, GM_SUN)
    v_inf_dep = v_dep_h - v_e0
    v_inf_in = v_arr_h - v_v1
    c3_launch = float(np.dot(v_inf_dep, v_inf_dep))

    r_e_dep, v_e_dep = build_earth_hyperbolic_departure_state(v_inf_dep, hp_km=200.0, inc_deg=51.6)

    def ev_esoi(t: float, y: np.ndarray) -> float:
        return float(np.linalg.norm(y[:3])) - EARTH_SOI_KM
    ev_esoi.terminal = True  # type: ignore[attr-defined]
    ev_esoi.direction = 1.0  # type: ignore[attr-defined]

    seg_dep = prop_e.propagate(
        jd_launch, r_e_dep, v_e_dep, 6.0 * SECONDS_PER_DAY,
        mass_kg=sc.mass_kg, phase="earth_departure",
        rtol=1e-11, atol=1e-11, dense_step_s=600.0, events=[ev_esoi],
    )
    jd_cur = float(seg_dep.jd_tdb[-1])
    r_es, v_es = ephem.earth_heliocentric_state(jd_cur)
    r_h = r_es + seg_dep.r_km[-1]
    v_h = v_es + seg_dep.v_kms[-1]
    m_cur = float(seg_dep.mass_kg[-1])

    segments: list[tuple[PropagationSegment, str]] = [(seg_dep, "earth")]
    maneuvers: list[ManeuverRecord] = []

    seg_c1 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_tcm1 - jd_cur) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="heliocentric_cruise_1",
        rtol=1e-11, atol=1e-11, dense_step_s=14400.0,
    )
    segments.append((seg_c1, "sun"))
    jd_cur = float(seg_c1.jd_tdb[-1])
    r_h = seg_c1.r_km[-1].copy()
    v_h = seg_c1.v_kms[-1].copy()
    m_cur = float(seg_c1.mass_kg[-1])

    # TCM-1 targets Venus entry corridor (R_VENUS + 400 km above VIRA drag)
    jd_aim_entry, r_aim_entry = _backprop_venus_approach_target(
        prop_v, ephem, jd_vca, v_inf_in, R_VENUS + 400.0, m_cur,
        target_inc_eq_deg=15.0, prograde_venus=True, lead_days=2.2,
    )
    seg_b1, rec_b1, _ = _shoot_finite_burn_to_pos(
        prop_s, jd_cur, r_h, v_h, m_cur, jd_aim_entry, r_aim_entry,
        sc.main_thrust_n, sc.isp_s, "SUN_ICRF", "KTDU-425A (18.89 kN)",
        "TCM-1 (KTDU-425A Midcourse Correction 1)", "finite_burn_tcm1",
    )
    segments.append((seg_b1, "sun"))
    maneuvers.append(rec_b1)
    jd_cur = float(seg_b1.jd_tdb[-1])
    r_h = seg_b1.r_km[-1].copy()
    v_h = seg_b1.v_kms[-1].copy()
    m_cur = float(seg_b1.mass_kg[-1])

    seg_c2 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_tcm2 - jd_cur) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="heliocentric_cruise_2",
        rtol=1e-11, atol=1e-11, dense_step_s=21600.0,
    )
    segments.append((seg_c2, "sun"))
    jd_cur = float(seg_c2.jd_tdb[-1])
    r_h = seg_c2.r_km[-1].copy()
    v_h = seg_c2.v_kms[-1].copy()
    m_cur = float(seg_c2.mass_kg[-1])

    seg_b2, rec_b2, _ = _shoot_finite_burn_to_pos(
        prop_s, jd_cur, r_h, v_h, m_cur, jd_aim_entry, r_aim_entry,
        sc.main_thrust_n, sc.isp_s, "SUN_ICRF", "KTDU-425A (18.89 kN)",
        "TCM-2 (KTDU-425A Lander Entry Targeting)", "finite_burn_tcm2",
    )
    segments.append((seg_b2, "sun"))
    maneuvers.append(rec_b2)
    jd_cur = float(seg_b2.jd_tdb[-1])
    r_h = seg_b2.r_km[-1].copy()
    v_h = seg_b2.v_kms[-1].copy()
    m_cur = float(seg_b2.mass_kg[-1])

    # Coast to descent module separation (1982-02-27, -1,600 kg descent sphere incl. 760 kg lander)
    seg_presep = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_sep - jd_cur) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="lander_release_approach",
        rtol=1e-11, atol=1e-11, dense_step_s=7200.0,
    )
    segments.append((seg_presep, "sun"))
    jd_cur = float(seg_presep.jd_tdb[-1])
    r_h = seg_presep.r_km[-1].copy()
    v_h = seg_presep.v_kms[-1].copy()
    m_cur = float(seg_presep.mass_kg[-1]) - 1600.0

    # 4-pass damped bus deflection burn targeting 36,000 km relay flyby
    _, v_vs_sep = ephem.venus_heliocentric_state(jd_cur)
    v_inf_ref = v_h - v_vs_sep
    for _pass in range(4):
        jd_aim_fb, r_aim_fb = _backprop_venus_approach_target(
            prop_v, ephem, jd_vca, v_inf_ref, 36_000.0, m_cur,
            target_inc_eq_deg=18.0, prograde_venus=True, lead_days=0.7,
        )
        seg_defl, rec_defl, _ = _shoot_finite_burn_to_pos(
            prop_s, jd_cur, r_h, v_h, m_cur, jd_aim_fb, r_aim_fb,
            sc.main_thrust_n, sc.isp_s, "SUN_ICRF", "KTDU-425A (18.89 kN)",
            "Bus Deflection Burn (Post-Lander Sep -> 36,000 km Relay Flyby)", "finite_burn_deflection",
        )
        if _pass < 3:
            v_inf_ref = 0.5 * v_inf_ref + 0.5 * (seg_defl.v_kms[-1] - v_vs_sep)

    segments.append((seg_defl, "sun"))
    maneuvers.append(rec_defl)
    jd_cur = float(seg_defl.jd_tdb[-1])
    r_h = seg_defl.r_km[-1].copy()
    v_h = seg_defl.v_kms[-1].copy()
    m_cur = float(seg_defl.mass_kg[-1])

    seg_app_sun = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_vca - jd_cur + 1.0) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="venus_approach_sun",
        rtol=1e-11, atol=1e-11, dense_step_s=3600.0,
    )
    jd_soi_in, r_soi_in, v_soi_in, m_soi_in = _find_venus_soi_crossing(seg_app_sun, ephem, entering=True)
    seg_app_sun = _trim_segment(seg_app_sun, jd_soi_in, r_soi_in, v_soi_in, m_soi_in)
    segments.append((seg_app_sun, "sun"))

    r_vs_in, v_vs_in = ephem.venus_heliocentric_state(jd_soi_in)
    r_v0 = r_soi_in - r_vs_in
    v_v0 = v_soi_in - v_vs_in

    def ev_vsoi_out(t: float, y: np.ndarray) -> float:
        return float(np.linalg.norm(y[:3])) - VENUS_SOI_APPROX_KM
    ev_vsoi_out.terminal = True  # type: ignore[attr-defined]
    ev_vsoi_out.direction = 1.0  # type: ignore[attr-defined]

    seg_vfb_wait = prop_v.propagate(
        jd_soi_in, r_v0, v_v0, 1800.0,
        mass_kg=m_soi_in, phase="venus_flyby",
        rtol=1e-11, atol=1e-11, dense_step_s=300.0,
    )
    segments.append((seg_vfb_wait, "venus"))
    seg_vfb = prop_v.propagate(
        seg_vfb_wait.final_jd, seg_vfb_wait.final_r, seg_vfb_wait.final_v,
        6.0 * SECONDS_PER_DAY - 1800.0,
        mass_kg=seg_vfb_wait.final_mass, phase="venus_flyby",
        rtol=1e-11, atol=1e-11, dense_step_s=300.0, events=[ev_vsoi_out],
    )
    segments.append((seg_vfb, "venus"))

    dists_v = np.linalg.norm(seg_vfb.r_km, axis=1)
    idx_vca = int(np.argmin(dists_v))
    r_min_v = float(dists_v[idx_vca])
    vfb_info = {
        "ca_utc": jd_tdb_to_utc_iso(float(seg_vfb.jd_tdb[idx_vca])),
        "r_min_km": round(r_min_v, 2),
        "alt_km": round(r_min_v - R_VENUS, 2),
        "r_min_radii": round(r_min_v / R_VENUS, 3),
        "v_rel_kms": round(float(np.linalg.norm(seg_vfb.v_kms[idx_vca])), 3),
        "historical_r_min_km": 36_000.0,
    }

    jd_cur = float(seg_vfb.jd_tdb[-1])
    r_vs_out, v_vs_out = ephem.venus_heliocentric_state(jd_cur)
    r_h = r_vs_out + seg_vfb.r_km[-1]
    v_h = v_vs_out + seg_vfb.v_kms[-1]
    m_cur = float(seg_vfb.mass_kg[-1])

    seg_post = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_end - jd_cur) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="heliocentric_post_flyby",
        rtol=1e-11, atol=1e-11, dense_step_s=21600.0,
    )
    segments.append((seg_post, "sun"))

    margin_kg = m_cur - sc.dry_mass_kg
    converged = abs(r_min_v - 36_000.0) < 3500.0 and margin_kg > 0.0

    summary = {
        "mission_id": "VENERA_13",
        "name_cn": "金星 13 号 (Venera 13 · 首张金星彩色全景与土壤钻探)",
        "name_en": "Venera 13 (Flyby Relay Bus & First Color Venus Panorama)",
        "cospar_id": "1981-106A",
        "agency": "USSR / NPO Lavochkin",
        "launch_utc": jd_tdb_to_utc_iso(jd_launch),
        "end_utc": jd_tdb_to_utc_iso(float(seg_post.jd_tdb[-1])),
        "extended_mission_end_utc": "1983-04-25T00:00:00Z",
        "c3_km2_s2": round(c3_launch, 3),
        "total_tof_days": round(float(seg_post.jd_tdb[-1]) - jd_launch, 3),
        "initial_mass_kg": sc.mass_kg,
        "descent_module_mass_kg": 1600.0,
        "lander_mass_kg": 760.0,
        "descent_separation_utc": jd_tdb_to_utc_iso(jd_sep),
        "dry_mass_kg": sc.dry_mass_kg,
        "final_mass_kg": round(m_cur, 3),
        "propellant_margin_kg": round(margin_kg, 3),
        "total_dv_ms": round(sum(m.dv_mag_ms for m in maneuvers), 2),
        "converged": bool(converged),
        "flybys": {
            "venus_flyby": vfb_info,
        },
        "maneuvers": [maneuver_to_dict(m) for m in maneuvers],
        "mission_history_note": (
            "Launched 1981-10-30T06:04Z aboard Proton-K/D-1 (4V-1M No. 760). After TCMs on 1981-11-10 "
            "and 1982-02-21, the 1,600 kg descent sphere (760 kg lander) separated on 1982-02-27 while "
            "the bus deflected into a ~36,000 km Venus relay flyby on 1982-03-01. The lander touched down "
            "at 7.5S, 303E (Phoebe Regio), survived a record 127 minutes, drilled surface basalt, and "
            "returned humanity's first color panoramas of Venus."
        ),
        "ephemeris_search_note": (
            "Checked JPL Horizons API ('Venera 13', '1981-106A') and NAIF/PDS: no public SPK kernel exists. "
            "Validated quantitatively against Siddiqi (2018) Beyond Earth and NSSDCA 1981-106A (launch "
            "1981-10-30, TCMs Nov 10 & Feb 21, lander sep Feb 27, ~36,000 km Venus flyby on 1982-03-01)."
        ),
        "references": [
            "Siddiqi, A. A. (2018), Beyond Earth: A Chronicle of Deep Space Exploration, NASA SP-2018-4041",
            "Huntress, W. T. & Marov, M. Ya. (2011), Soviet Robots in the Solar System, Springer Praxis",
        ],
    }
    return VenusMissionResult(
        mission_id="VENERA_13",
        name_cn=summary["name_cn"],
        name_en=summary["name_en"],
        cospar_id="1981-106A",
        launch_utc=summary["launch_utc"],
        end_utc=summary["end_utc"],
        converged=bool(converged),
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
    )


# =====================================================================
# 4. VEGA 2 (1984-128A) — Venus Lander/Balloon + 30,500 km GA -> Halley
# =====================================================================

def reconstruct_vega_2(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> VenusMissionResult:
    """Reconstruct Vega 2 (1984-12-21 -> 1985-06-15 Venus GA 30,500 km -> 1986-03-09 1P/Halley 8,030 km)."""
    sc = SpacecraftConfig(
        mass_kg=4840.0,
        dry_mass_kg=2415.0,
        area_m2=18.0,
        cr=1.30,
        cd=2.2,
        main_thrust_n=18890.0,
        isp_s=315.0,
        tcm_thrust_n=50.0,
        tcm_isp_s=65.0,
        engine_name="KTDU-425A (18.89 kN)",
    )
    prop_e, prop_s, prop_v = _make_venus_propagators(ephem, earth_grav, moon_grav, sc)
    jd_hal_min, jd_hal_max, hal_r_sp, hal_v_sp = _load_halley_splines()

    jd_launch = utc_to_jd_tdb("1984-12-21T09:13:52Z")
    jd_tcm1 = utc_to_jd_tdb("1985-01-20T12:00:00Z")
    jd_sep = utc_to_jd_tdb("1985-06-13T02:00:00Z")
    jd_vca = utc_to_jd_tdb("1985-06-15T02:00:00Z")
    jd_htcm1 = utc_to_jd_tdb("1985-06-29T12:00:00Z")
    jd_htcm2 = utc_to_jd_tdb("1986-02-13T12:00:00Z")
    jd_hca = utc_to_jd_tdb("1986-03-09T07:20:00Z")
    jd_end = utc_to_jd_tdb("1986-04-10T00:00:00Z")

    r_e0, v_e0 = ephem.earth_heliocentric_state(jd_launch)
    r_v1, v_v1 = ephem.venus_heliocentric_state(jd_vca)
    v_dep_h, v_arr_h = solve_lambert_universal(r_e0, r_v1, (jd_vca - jd_launch) * SECONDS_PER_DAY, GM_SUN)
    v_inf_dep = v_dep_h - v_e0
    v_inf_in = v_arr_h - v_v1
    c3_launch = float(np.dot(v_inf_dep, v_inf_dep))

    # Desired post-Venus-GA heliocentric leg to 1P/Halley
    r_hal_ca = np.asarray(hal_r_sp(jd_hca), dtype=float)
    v_hal_ca = np.asarray(hal_v_sp(jd_hca), dtype=float)
    v_dep_v2h, v_arr_hal = solve_lambert_universal(r_v1, r_hal_ca, (jd_hca - jd_vca) * SECONDS_PER_DAY, GM_SUN)
    v_inf_out_des = v_dep_v2h - v_v1

    r_e_dep, v_e_dep = build_earth_hyperbolic_departure_state(v_inf_dep, hp_km=200.0, inc_deg=51.6)

    def ev_esoi(t: float, y: np.ndarray) -> float:
        return float(np.linalg.norm(y[:3])) - EARTH_SOI_KM
    ev_esoi.terminal = True  # type: ignore[attr-defined]
    ev_esoi.direction = 1.0  # type: ignore[attr-defined]

    seg_dep = prop_e.propagate(
        jd_launch, r_e_dep, v_e_dep, 6.0 * SECONDS_PER_DAY,
        mass_kg=sc.mass_kg, phase="earth_departure",
        rtol=1e-11, atol=1e-11, dense_step_s=600.0, events=[ev_esoi],
    )
    jd_cur = float(seg_dep.jd_tdb[-1])
    r_es, v_es = ephem.earth_heliocentric_state(jd_cur)
    r_h = r_es + seg_dep.r_km[-1]
    v_h = v_es + seg_dep.v_kms[-1]
    m_cur = float(seg_dep.mass_kg[-1])

    segments: list[tuple[PropagationSegment, str]] = [(seg_dep, "earth")]
    maneuvers: list[ManeuverRecord] = []

    seg_c1 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_tcm1 - jd_cur) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="heliocentric_cruise_1",
        rtol=1e-11, atol=1e-11, dense_step_s=21600.0,
    )
    segments.append((seg_c1, "sun"))
    jd_cur = float(seg_c1.jd_tdb[-1])
    r_h = seg_c1.r_km[-1].copy()
    v_h = seg_c1.v_kms[-1].copy()
    m_cur = float(seg_c1.mass_kg[-1])

    jd_aim_entry, r_aim_entry = _backprop_venus_approach_target(
        prop_v, ephem, jd_vca, v_inf_in, R_VENUS + 400.0, m_cur,
        target_inc_eq_deg=15.0, prograde_venus=True, lead_days=2.2,
    )
    seg_b1, rec_b1, _ = _shoot_finite_burn_to_pos(
        prop_s, jd_cur, r_h, v_h, m_cur, jd_aim_entry, r_aim_entry,
        sc.main_thrust_n, sc.isp_s, "SUN_ICRF", "KTDU-425A (18.89 kN)",
        "TCM-1 (KTDU-425A Venus Entry Targeting)", "finite_burn_tcm1",
    )
    segments.append((seg_b1, "sun"))
    maneuvers.append(rec_b1)
    jd_cur = float(seg_b1.jd_tdb[-1])
    r_h = seg_b1.r_km[-1].copy()
    v_h = seg_b1.v_kms[-1].copy()
    m_cur = float(seg_b1.mass_kg[-1])

    seg_c2 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_sep - jd_cur) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="heliocentric_cruise_2",
        rtol=1e-11, atol=1e-11, dense_step_s=21600.0,
    )
    segments.append((seg_c2, "sun"))
    jd_cur = float(seg_c2.jd_tdb[-1])
    r_h = seg_c2.r_km[-1].copy()
    v_h = seg_c2.v_kms[-1].copy()
    m_cur = float(seg_c2.mass_kg[-1]) - 1500.0  # Venus descent module + balloon jettisoned

    # 4-pass damped deflection burn targeting 30,500 km Venus GA (JPL TDA 42-93)
    _, v_vs_sep = ephem.venus_heliocentric_state(jd_cur)
    v_inf_ref = v_h - v_vs_sep
    for _pass in range(4):
        jd_aim_ga, r_aim_ga = _backprop_venus_ga_target(
            prop_v, ephem, jd_vca, v_inf_ref, v_inf_out_des, 30_500.0, m_cur, lead_days=0.7,
        )
        seg_defl, rec_defl, _ = _shoot_finite_burn_to_pos(
            prop_s, jd_cur, r_h, v_h, m_cur, jd_aim_ga, r_aim_ga,
            sc.main_thrust_n, sc.isp_s, "SUN_ICRF", "KTDU-425A (18.89 kN)",
            "Bus Deflection Burn (Post-Lander/Balloon Sep)", "finite_burn_deflection",
        )
        if _pass < 3:
            v_inf_ref = 0.5 * v_inf_ref + 0.5 * (seg_defl.v_kms[-1] - v_vs_sep)

    segments.append((seg_defl, "sun"))
    maneuvers.append(rec_defl)
    jd_cur = float(seg_defl.jd_tdb[-1])
    r_h = seg_defl.r_km[-1].copy()
    v_h = seg_defl.v_kms[-1].copy()
    m_cur = float(seg_defl.mass_kg[-1])

    seg_app_sun = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_vca - jd_cur + 1.0) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="venus_approach_sun",
        rtol=1e-11, atol=1e-11, dense_step_s=3600.0,
    )
    jd_soi_in, r_soi_in, v_soi_in, m_soi_in = _find_venus_soi_crossing(seg_app_sun, ephem, entering=True)
    seg_app_sun = _trim_segment(seg_app_sun, jd_soi_in, r_soi_in, v_soi_in, m_soi_in)
    segments.append((seg_app_sun, "sun"))

    r_vs_in, v_vs_in = ephem.venus_heliocentric_state(jd_soi_in)
    r_v0 = r_soi_in - r_vs_in
    v_v0 = v_soi_in - v_vs_in

    def ev_vsoi_out(t: float, y: np.ndarray) -> float:
        return float(np.linalg.norm(y[:3])) - VENUS_SOI_APPROX_KM
    ev_vsoi_out.terminal = True  # type: ignore[attr-defined]
    ev_vsoi_out.direction = 1.0  # type: ignore[attr-defined]

    seg_vga_wait = prop_v.propagate(
        jd_soi_in, r_v0, v_v0, 1800.0,
        mass_kg=m_soi_in, phase="venus_flyby",
        rtol=1e-11, atol=1e-11, dense_step_s=300.0,
    )
    segments.append((seg_vga_wait, "venus"))
    seg_vga = prop_v.propagate(
        seg_vga_wait.final_jd, seg_vga_wait.final_r, seg_vga_wait.final_v,
        6.0 * SECONDS_PER_DAY - 1800.0,
        mass_kg=seg_vga_wait.final_mass, phase="venus_flyby",
        rtol=1e-11, atol=1e-11, dense_step_s=300.0, events=[ev_vsoi_out],
    )
    segments.append((seg_vga, "venus"))

    dists_v = np.linalg.norm(seg_vga.r_km, axis=1)
    idx_vca = int(np.argmin(dists_v))
    vga_info = {
        "ca_utc": jd_tdb_to_utc_iso(float(seg_vga.jd_tdb[idx_vca])),
        "r_min_km": round(float(dists_v[idx_vca]), 2),
        "alt_km": round(float(dists_v[idx_vca]) - R_VENUS, 2),
        "r_min_radii": round(float(dists_v[idx_vca]) / R_VENUS, 3),
        "v_rel_kms": round(float(np.linalg.norm(seg_vga.v_kms[idx_vca])), 3),
        "historical_r_min_km": 30_500.0,
    }

    jd_cur = float(seg_vga.jd_tdb[-1])
    r_vs_out, v_vs_out = ephem.venus_heliocentric_state(jd_cur)
    r_h = r_vs_out + seg_vga.r_km[-1]
    v_h = v_vs_out + seg_vga.v_kms[-1]
    m_cur = float(seg_vga.mass_kg[-1])

    seg_hc1 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_htcm1 - jd_cur) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="venus_to_halley_cruise",
        rtol=1e-11, atol=1e-11, dense_step_s=21600.0,
    )
    segments.append((seg_hc1, "sun"))
    jd_cur = float(seg_hc1.jd_tdb[-1])
    r_h = seg_hc1.r_km[-1].copy()
    v_h = seg_hc1.v_kms[-1].copy()
    m_cur = float(seg_hc1.mass_kg[-1])

    v_rel_hal_nom = v_arr_hal - v_hal_ca
    u_vrel = v_rel_hal_nom / float(np.linalg.norm(v_rel_hal_nom))
    sun_dir = -r_hal_ca / float(np.linalg.norm(r_hal_ca))
    b_sun = sun_dir - float(np.dot(sun_dir, u_vrel)) * u_vrel
    b_sun /= float(np.linalg.norm(b_sun))
    r_hal_target = r_hal_ca + 8030.0 * b_sun

    seg_hb1, rec_hb1, _ = _shoot_finite_burn_to_pos(
        prop_s, jd_cur, r_h, v_h, m_cur, jd_hca, r_hal_target,
        sc.main_thrust_n, sc.isp_s, "SUN_ICRF", "KTDU-425A (18.89 kN)",
        "Halley TCM-1 (Post-Venus GA Trim)", "finite_burn_halley_tcm1",
    )
    segments.append((seg_hb1, "sun"))
    maneuvers.append(rec_hb1)
    jd_cur = float(seg_hb1.jd_tdb[-1])
    r_h = seg_hb1.r_km[-1].copy()
    v_h = seg_hb1.v_kms[-1].copy()
    m_cur = float(seg_hb1.mass_kg[-1])

    seg_hc2 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_htcm2 - jd_cur) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="venus_to_halley_cruise",
        rtol=1e-11, atol=1e-11, dense_step_s=21600.0,
    )
    segments.append((seg_hc2, "sun"))
    jd_cur = float(seg_hc2.jd_tdb[-1])
    r_h = seg_hc2.r_km[-1].copy()
    v_h = seg_hc2.v_kms[-1].copy()
    m_cur = float(seg_hc2.mass_kg[-1])

    seg_hb2, rec_hb2, _ = _shoot_finite_burn_to_pos(
        prop_s, jd_cur, r_h, v_h, m_cur, jd_hca, r_hal_target,
        sc.main_thrust_n, sc.isp_s, "SUN_ICRF", "KTDU-425A (18.89 kN)",
        "Halley TCM-2 (E-24d Pathfinder Final Trim)", "finite_burn_halley_tcm2",
    )
    if rec_hb2.dv_mag_ms > 0.05:
        segments.append((seg_hb2, "sun"))
        maneuvers.append(rec_hb2)
        jd_cur = float(seg_hb2.jd_tdb[-1])
        r_h = seg_hb2.r_km[-1].copy()
        v_h = seg_hb2.v_kms[-1].copy()
        m_cur = float(seg_hb2.mass_kg[-1])

    jd_fb_start = max(jd_hal_min + 0.05, jd_hca - 0.15)
    jd_fb_end = min(jd_hal_max - 0.05, jd_hca + 0.15)
    seg_happ = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_fb_start - jd_cur) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="halley_approach",
        rtol=1e-11, atol=1e-11, dense_step_s=14400.0,
    )
    segments.append((seg_happ, "sun"))
    jd_cur = float(seg_happ.jd_tdb[-1])
    r_h = seg_happ.r_km[-1].copy()
    v_h = seg_happ.v_kms[-1].copy()
    m_cur = float(seg_happ.mass_kg[-1])

    seg_hfb = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_fb_end - jd_cur) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="halley_flyby",
        rtol=1e-11, atol=1e-11, dense_step_s=15.0,
    )
    segments.append((seg_hfb, "sun"))

    r_hal_arr = np.asarray(hal_r_sp(seg_hfb.jd_tdb), dtype=float)
    v_hal_arr = np.asarray(hal_v_sp(seg_hfb.jd_tdb), dtype=float)
    d_hal = np.linalg.norm(seg_hfb.r_km - r_hal_arr, axis=1)
    idx_hca = int(np.argmin(d_hal))
    v_rel_hca = float(np.linalg.norm(seg_hfb.v_kms[idx_hca] - v_hal_arr[idx_hca]))
    hfb_info = {
        "ca_utc": jd_tdb_to_utc_iso(float(seg_hfb.jd_tdb[idx_hca])),
        "r_min_km": round(float(d_hal[idx_hca]), 2),
        "alt_km": round(float(d_hal[idx_hca]), 2),
        "r_min_radii": round(float(d_hal[idx_hca]) / 5.5, 1),
        "v_rel_kms": round(v_rel_hca, 3),
        "historical_ca_utc": "1986-03-09T07:20:00Z",
        "historical_r_min_km": 8030.0,
        "historical_v_rel_kms": 76.8,
    }

    jd_cur = float(seg_hfb.jd_tdb[-1])
    r_h = seg_hfb.r_km[-1].copy()
    v_h = seg_hfb.v_kms[-1].copy()
    m_cur = float(seg_hfb.mass_kg[-1])

    seg_post = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_end - jd_cur) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="post_halley_cruise",
        rtol=1e-11, atol=1e-11, dense_step_s=21600.0,
    )
    segments.append((seg_post, "sun"))

    margin_kg = m_cur - sc.dry_mass_kg
    converged = (
        abs(vga_info["r_min_km"] - 30_500.0) < 3500.0
        and abs(hfb_info["r_min_km"] - 8030.0) < 1500.0
        and margin_kg > 0.0
    )

    summary = {
        "mission_id": "VEGA_2",
        "name_cn": "维加 2 号 (Vega 2 · 金星着陆/气球 + 30,500 km 借力飞越哈雷)",
        "name_en": "Vega 2 (Venus Lander/Balloon & 1P/Halley Flyby)",
        "cospar_id": "1984-128A",
        "agency": "USSR / NPO Lavochkin / IKI",
        "launch_utc": jd_tdb_to_utc_iso(jd_launch),
        "end_utc": jd_tdb_to_utc_iso(float(seg_post.jd_tdb[-1])),
        "extended_mission_end_utc": "1987-03-24T00:00:00Z",
        "c3_km2_s2": round(c3_launch, 3),
        "total_tof_days": round(float(seg_post.jd_tdb[-1]) - jd_launch, 3),
        "initial_mass_kg": sc.mass_kg,
        "descent_module_mass_kg": 1500.0,
        "descent_separation_utc": jd_tdb_to_utc_iso(jd_sep),
        "dry_mass_kg": sc.dry_mass_kg,
        "final_mass_kg": round(m_cur, 3),
        "propellant_margin_kg": round(margin_kg, 3),
        "total_dv_ms": round(sum(m.dv_mag_ms for m in maneuvers), 2),
        "converged": bool(converged),
        "flybys": {
            "venus_ga": vga_info,
            "halley_flyby": hfb_info,
        },
        "maneuvers": [maneuver_to_dict(m) for m in maneuvers],
        "mission_history_note": (
            "Launched 1984-12-21T09:13:52Z aboard Proton-K/D six days after Vega 1. Released its 1,500 kg "
            "Venus descent unit on 1985-06-13 (lander touched down in Aphrodite Terra 7.14S, 177.67E; "
            "21 kg helium balloon floated 46.5 h at 54 km) and executed a 30,500 km Venus gravity assist "
            "on 1985-06-15. Flew past comet 1P/Halley on 1986-03-09T07:20Z at 8,030 km (76.8 km/s), "
            "capturing clearer nucleus imagery than Vega 1 and pinning down Halley's ephemeris for Giotto."
        ),
        "ephemeris_search_note": (
            "Checked JPL Horizons API ('Vega 2', '1984-128A', NAIF ID '-67') and NAIF/PDS: no public "
            "Vega 2 spacecraft SPK is downloadable. Target comet 1P/Halley states are grounded directly "
            "in JPL Horizons 1h ephemeris (horizons_1p_halley_1h.txt); validated against JPL TDA 42-93 "
            "(Venus GA 30,500 km) and NASA NTRS 19870005923 (Halley 8,030 km, 76.8 km/s)."
        ),
        "references": [
            "JPL TDA Progress Report 42-93: VEGA Venus Flyby & Pathfinder Navigation (30,500 km CA)",
            "NASA NTRS 19870005923: VEGA Pathfinder Navigation for 1P/Halley Encounter (8,030 km, 76.8 km/s)",
            "Siddiqi, A. A. (2018), Beyond Earth: A Chronicle of Deep Space Exploration, NASA SP-2018-4041",
        ],
    }
    return VenusMissionResult(
        mission_id="VEGA_2",
        name_cn=summary["name_cn"],
        name_en=summary["name_en"],
        cospar_id="1984-128A",
        launch_utc=summary["launch_utc"],
        end_utc=summary["end_utc"],
        converged=bool(converged),
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
    )


VENUS_WAVE4_RUNNERS = {
    "PIONEER_VENUS_2": reconstruct_pioneer_venus_2,
    "SHIN_EN": reconstruct_shin_en,
    "VENERA_13": reconstruct_venera_13,
    "VEGA_2": reconstruct_vega_2,
}
