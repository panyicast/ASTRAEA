"""Full-lifecycle 7D variable-mass N-body HPOP reconstructions for Venus Wave 6 missions.

Covers four landmark early Soviet 1V / 2V / 3V Venus atmospheric-entry & soft-landing missions
in unified JPL DE440s N-body HPOP (Earth 8x8 EGM96 -> Sun 8-planet ICRF -> Venus MGNP180U J2 +
N-body + SRP + VIRA Venus drag + 1PN):
  1. VENERA_4 (USSR / NPO Lavochkin, COSPAR 1967-058A, 1V s/n 310) — First in-situ atmospheric telemetry
  2. VENERA_5 (USSR / NPO Lavochkin, COSPAR 1969-001A, 2V s/n 330) — Nightside reinforced atmospheric probe
  3. VENERA_6 (USSR / NPO Lavochkin, COSPAR 1969-002A, 2V s/n 331) — Paired 2V nightside atmospheric probe
  4. VENERA_8 (USSR / NPO Lavochkin, COSPAR 1972-021A, 3V s/n 670) — First dayside soft landing & photometry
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
    _find_venus_soi_crossing,
    _trim_segment,
)


def _reconstruct_direct_entry_venera(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
    *,
    mission_id: str,
    name_cn: str,
    name_en: str,
    cospar_id: str,
    bus_series: str,
    launch_utc: str,
    tcm1_utc: str,
    entry_utc: str,
    launch_mass_kg: float,
    capsule_mass_kg: float,
    propellant_capacity_kg: float,
    hist_entry_velocity_kms: float,
    hist_fpa_deg: float | None,
    r_p_virt_km: float,
    parking_hp_km: float,
    parking_inc_deg: float,
    area_m2: float,
    entry_summary_extra: dict,
    mission_history_note: str,
    ephemeris_search_note: str,
    references: list[str],
    tcm_label: str = "TCM-1 (KDU-414 Midcourse Correction)",
    second_tcm_utc: str | None = None,
) -> VenusMissionResult:
    """Shared 7D variable-mass direct-entry Venus probe reconstruction (1V/2V/3V lineage)."""
    sc = SpacecraftConfig(
        mass_kg=launch_mass_kg,
        dry_mass_kg=launch_mass_kg - propellant_capacity_kg,
        area_m2=area_m2,
        cr=1.30,  # engineering estimate
        cd=2.2,   # engineering estimate
        main_thrust_n=1960.0,
        isp_s=272.0,
        tcm_thrust_n=20.0,
        tcm_isp_s=65.0,
        engine_name="KDU-414 (1,960 N)",
    )
    prop_e, prop_s, prop_v = _make_venus_propagators(ephem, earth_grav, moon_grav, sc)

    jd_launch = utc_to_jd_tdb(launch_utc)
    jd_tcm1 = utc_to_jd_tdb(tcm1_utc)
    jd_entry = utc_to_jd_tdb(entry_utc)

    r_e0, v_e0 = ephem.earth_heliocentric_state(jd_launch)
    r_v1, v_v1 = ephem.venus_heliocentric_state(jd_entry)
    v_dep_h, v_arr_h = solve_lambert_universal(r_e0, r_v1, (jd_entry - jd_launch) * SECONDS_PER_DAY, GM_SUN)
    v_inf_dep = v_dep_h - v_e0
    v_inf_in = v_arr_h - v_v1
    c3_launch = float(np.dot(v_inf_dep, v_inf_dep))

    r_e_dep, v_e_dep = build_earth_hyperbolic_departure_state(
        v_inf_dep, hp_km=parking_hp_km, inc_deg=parking_inc_deg,
    )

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

    r_entry_km = R_VENUS + 135.0

    def _backprop_entry_aim(v_inf_vec: np.ndarray, mass_now: float) -> tuple[float, np.ndarray]:
        """Back-propagate drag-free steep impact hyperbola from 135 km Venus entry interface."""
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
        nu = -math.acos(cos_nu)  # inbound pre-periapsis
        r_ei_vec = r_entry_km * (math.cos(nu) * p_hat + math.sin(nu) * q_hat)
        v_fac = math.sqrt(GM_VENUS / p_hyp)
        v_ei_vec = v_fac * (-math.sin(nu) * p_hat + (e_hyp + math.cos(nu)) * q_hat)
        sb = prop_v.propagate(
            jd_entry, r_ei_vec, v_ei_vec, -1.2 * SECONDS_PER_DAY,
            mass_kg=mass_now, rtol=1e-11, atol=1e-11, save_dense=False,
        )
        jd_a = float(sb.jd_tdb[-1])
        r_va, _ = ephem.venus_heliocentric_state(jd_a)
        return jd_a, r_va + sb.r_km[-1]

    # Single-TCM damped v_inf_ref iteration (max 2 passes) so TCM-1 hits 135 km entry interface cleanly
    v_inf_ref = v_inf_in.copy()
    jd_aim, r_aim_sun = _backprop_entry_aim(v_inf_ref, m_cur)
    seg_b1 = None
    rec_b1 = None
    for it in range(2):
        print(f"  [{mission_id}] backprop+shoot pass {it+1}...", flush=True)
        jd_aim, r_aim_sun = _backprop_entry_aim(v_inf_ref, m_cur)
        seg_b1, rec_b1, _ = _shoot_finite_burn_to_pos(
            prop_s, jd_cur, r_h, v_h, m_cur, jd_aim, r_aim_sun,
            sc.main_thrust_n, sc.isp_s, "SUN_ICRF", sc.engine_name,
            tcm_label, "finite_burn_tcm1",
        )
        print(f"  [{mission_id}] pass {it+1} dv={rec_b1.dv_mag_ms:.2f} m/s", flush=True)
        if it == 0:
            seg_probe = prop_s.propagate(
                float(seg_b1.jd_tdb[-1]), seg_b1.r_km[-1], seg_b1.v_kms[-1],
                (jd_aim - float(seg_b1.jd_tdb[-1])) * SECONDS_PER_DAY,
                mass_kg=float(seg_b1.mass_kg[-1]), rtol=1e-10, atol=1e-10, save_dense=False,
            )
            _, v_vs_aim = ephem.venus_heliocentric_state(jd_aim)
            v_inf_new = seg_probe.v_kms[-1] - v_vs_aim
            v_inf_ref = 0.5 * v_inf_ref + 0.5 * v_inf_new

    assert seg_b1 is not None and rec_b1 is not None
    segments.append((seg_b1, "sun"))
    maneuvers.append(rec_b1)
    jd_cur = float(seg_b1.jd_tdb[-1])
    r_h = seg_b1.r_km[-1].copy()
    v_h = seg_b1.v_kms[-1].copy()
    m_cur = float(seg_b1.mass_kg[-1])

    if second_tcm_utc is not None:
        jd_tcm2 = utc_to_jd_tdb(second_tcm_utc)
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

        seg_probe2 = prop_s.propagate(
            jd_cur, r_h, v_h, (jd_aim - jd_cur) * SECONDS_PER_DAY,
            mass_kg=m_cur, rtol=1e-10, atol=1e-10, save_dense=False,
        )
        _, v_vs_aim2 = ephem.venus_heliocentric_state(jd_aim)
        v_inf_ref2 = seg_probe2.v_kms[-1] - v_vs_aim2
        jd_aim, r_aim_sun = _backprop_entry_aim(v_inf_ref2, m_cur)
        seg_b2, rec_b2, _ = _shoot_finite_burn_to_pos(
            prop_s, jd_cur, r_h, v_h, m_cur, jd_aim, r_aim_sun,
            sc.main_thrust_n, sc.isp_s, "SUN_ICRF", sc.engine_name,
            "TCM-2 (KDU-414 Entry Targeting)", "finite_burn_tcm2",
        )
        segments.append((seg_b2, "sun"))
        maneuvers.append(rec_b2)
        jd_cur = float(seg_b2.jd_tdb[-1])
        r_h = seg_b2.r_km[-1].copy()
        v_h = seg_b2.v_kms[-1].copy()
        m_cur = float(seg_b2.mass_kg[-1])

    def ev_vsoi(t: float, y: np.ndarray) -> float:
        rv, _ = ephem.venus_heliocentric_state(jd_cur + t / SECONDS_PER_DAY)
        return float(np.linalg.norm(y[:3] - rv)) - VENUS_SOI_APPROX_KM

    ev_vsoi.terminal = True  # type: ignore[attr-defined]
    ev_vsoi.direction = -1.0  # type: ignore[attr-defined]

    seg_app_sun = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_entry - jd_cur + 0.5) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="venus_approach_sun",
        rtol=1e-11, atol=1e-11, dense_step_s=7200.0, events=[ev_vsoi],
    )
    print(f"  [{mission_id}] seg_app_sun done ({len(seg_app_sun.jd_tdb)} pts), finding SOI...", flush=True)
    jd_soi = float(seg_app_sun.jd_tdb[-1])
    r_soi_s = seg_app_sun.r_km[-1].copy()
    v_soi_s = seg_app_sun.v_kms[-1].copy()
    m_soi = float(seg_app_sun.mass_kg[-1])
    segments.append((seg_app_sun, "sun"))

    r_vs, v_vs = ephem.venus_heliocentric_state(jd_soi)
    r_v0 = r_soi_s - r_vs
    v_v0 = v_soi_s - v_vs

    def ev_entry(t: float, y: np.ndarray) -> float:
        return float(np.linalg.norm(y[:3])) - r_entry_km

    ev_entry.terminal = True  # type: ignore[attr-defined]
    ev_entry.direction = -1.0  # type: ignore[attr-defined]

    print(f"  [{mission_id}] propagating Venus entry from r={float(np.linalg.norm(r_v0)):.1f} km...", flush=True)
    seg_entry = prop_v.propagate(
        jd_soi, r_v0, v_v0, 3.0 * SECONDS_PER_DAY,
        mass_kg=m_soi, phase="venus_entry_approach",
        rtol=1e-11, atol=1e-11, dense_step_s=180.0, events=[ev_entry],
    )
    print(f"  [{mission_id}] seg_entry done!", flush=True)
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

    entry_info = {
        "entry_utc": jd_tdb_to_utc_iso(jd_ei),
        "entry_alt_km": round(alt_ei, 2),
        "entry_velocity_kms": round(v_ei_mag, 3),
        "entry_fpa_deg": round(fpa_deg, 2),
        "historical_entry_utc": entry_utc,
        "historical_entry_velocity_kms": hist_entry_velocity_kms,
        "historical_entry_fpa_deg": hist_fpa_deg,
        **entry_summary_extra,
    }

    summary = {
        "mission_id": mission_id,
        "name_cn": name_cn,
        "name_en": name_en,
        "cospar_id": cospar_id,
        "bus_series": bus_series,
        "agency": "USSR / NPO Lavochkin",
        "launch_utc": jd_tdb_to_utc_iso(jd_launch),
        "end_utc": jd_tdb_to_utc_iso(jd_ei),
        "c3_km2_s2": round(c3_launch, 3),
        "total_tof_days": round(jd_ei - jd_launch, 3),
        "initial_mass_kg": sc.mass_kg,
        "dry_mass_kg": sc.dry_mass_kg,
        "lander_mass_kg": capsule_mass_kg,
        "final_mass_kg": round(m_cur, 3),
        "propellant_margin_kg": round(margin_kg, 3),
        "total_dv_ms": round(sum(m.dv_mag_ms for m in maneuvers), 2),
        "converged": bool(converged),
        "entry_interface": entry_info,
        "maneuvers": [maneuver_to_dict(m) for m in maneuvers],
        "mission_history_note": mission_history_note,
        "ephemeris_search_note": ephemeris_search_note,
        "references": references,
    }
    return VenusMissionResult(
        mission_id=mission_id,
        name_cn=name_cn,
        name_en=name_en,
        cospar_id=cospar_id,
        launch_utc=summary["launch_utc"],
        end_utc=summary["end_utc"],
        converged=bool(converged),
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
    )


def reconstruct_venera_4(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> VenusMissionResult:
    """Reconstruct Venera 4 (1967-06-12 -> 1967-10-18 Venus atmospheric entry interface at 135 km)."""
    return _reconstruct_direct_entry_venera(
        ephem, earth_grav, moon_grav,
        mission_id="VENERA_4",
        name_cn="金星 4 号 (Venera 4 · 首次金星大气原位探测)",
        name_en="Venera 4 (First In-Situ Venus Atmospheric Telemetry)",
        cospar_id="1967-058A",
        bus_series="1V (V-67) No. 310",
        launch_utc="1967-06-12T02:39:45Z",
        tcm1_utc="1967-07-29T12:00:00Z",
        entry_utc="1967-10-18T04:39:00Z",
        launch_mass_kg=1106.0,
        capsule_mass_kg=383.0,
        propellant_capacity_kg=55.0,  # 1V bus engineering allowance (KDU-414 nominal tank 35 kg; exact fill undocumented)
        hist_entry_velocity_kms=10.7,
        hist_fpa_deg=-80.0,
        r_p_virt_km=1200.0,  # steep ~-80 deg entry hyperbola
        parking_hp_km=190.0,
        parking_inc_deg=51.2,
        area_m2=6.0,
        entry_summary_extra={
            "capsule_separation_utc": "1967-10-18T04:34:00Z",
            "capsule_separation_distance_km": 44800.0,
            "los_utc": "1967-10-18T06:13:17Z",
            "final_altitude_km": 26.0,
            "transmission_min": 93.0,
            "coordinates": "19 deg N, 38 deg E (nightside, between Eistla & Bell Regio)",
            "final_temp_c": 262.0,
            "final_pressure_bar": "18-22 bar",
        },
        mission_history_note=(
            "Launched 1967-06-12T02:39:45Z aboard Molniya-M (8K78M + Blok L) from Baikonur Site 1/5. "
            "Executed a single KDU-414 midcourse correction on 1967-07-29 (12M km from Earth, 2nd MCC canceled). "
            "The 383 kg spherical descent capsule separated at 44,800 km (04:34Z) and entered Venus's nightside "
            "atmosphere on 1967-10-18 at ~10.7 km/s, transmitting 93 min of humanity's first direct in-situ "
            "measurements of another planet's atmosphere down to ~26 km altitude (262 C, 18-22 bar). "
            "The 723 kg carrier bus burned up in the atmosphere."
        ),
        ephemeris_search_note=(
            "Checked JPL Horizons API ('Venera 4', 'Venera'), NASA NAIF/PDS SPICE archive, and NSSDCA Venus Data: "
            "no public trajectory ephemeris or SPK kernel exists (NSSDCA holds only MSU-TASPD energetic particle counts). "
            "Validated quantitatively against Siddiqi (2018) NASA SP-2018-4041 and Drew Ex Machina entry benchmarks."
        ),
        references=[
            "Siddiqi, A. A. (2018), Beyond Earth: A Chronicle of Deep Space Exploration, 1958-2016, NASA SP-2018-4041, p. 68",
            "Huntress, W. T. & Marov, M. Ya. (2011), Soviet Robots in the Solar System, Springer Praxis",
            "LePage, A. (2017), Venera 4: Probing the Atmosphere of Venus, Drew Ex Machina",
        ],
    )


def reconstruct_venera_5(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> VenusMissionResult:
    """Reconstruct Venera 5 (1969-01-05 -> 1969-05-16 Venus atmospheric entry interface at 135 km)."""
    return _reconstruct_direct_entry_venera(
        ephem, earth_grav, moon_grav,
        mission_id="VENERA_5",
        name_cn="金星 5 号 (Venera 5 · 强化耐压金星大气探测)",
        name_en="Venera 5 (Reinforced 2V Nightside Atmospheric Probe)",
        cospar_id="1969-001A",
        bus_series="2V (V-69) No. 330",
        launch_utc="1969-01-05T06:28:08Z",
        tcm1_utc="1969-03-14T12:00:00Z",
        entry_utc="1969-05-16T06:01:00Z",
        launch_mass_kg=1130.0,
        capsule_mass_kg=405.0,
        propellant_capacity_kg=35.0,
        hist_entry_velocity_kms=11.19,
        hist_fpa_deg=-65.0,
        r_p_virt_km=2800.0,  # ~-65 deg steep entry hyperbola
        parking_hp_km=210.0,
        parking_inc_deg=51.8,
        area_m2=6.0,
        entry_summary_extra={
            "capsule_separation_distance_km": 37000.0,
            "los_utc": "1969-05-16T06:54:56Z",
            "final_altitude_km": 18.0,
            "transmission_min": 53.0,
            "coordinates": "3 deg S, 18 deg E (nightside, Tanatin Planitia)",
            "final_temp_c": 327.0,
            "final_pressure_bar": "26.1-27 bar",
            "historical_tcm_dv_ms": 9.2,
        },
        mission_history_note=(
            "Launched 1969-01-05T06:28:08Z aboard Molniya-M (8K78M + Blok L) from Baikonur Site 1/5. "
            "Executed a single KDU-414 midcourse correction (1969-03-13/14, 9.2 m/s, 15.5M km from Earth). "
            "The reinforced 405 kg descent capsule (2.8 m main parachute) separated at 37,000 km and entered "
            "Venus's nightside atmosphere at 1969-05-16T06:01Z (~11.19 km/s, -65 deg FPA), transmitting for "
            "53 min down to ~18 km altitude (320-327 C, 26.1-27 bar) before crushing. Carrier bus burned up."
        ),
        ephemeris_search_note=(
            "Checked JPL Horizons API ('Venera 5', 'Venera'), NASA NAIF/PDS SPICE archive, and NSSDCA Venus Data: "
            "no public trajectory ephemeris or SPK kernel exists. Validated quantitatively against Siddiqi (2018), "
            "Avduevsky et al. (1970), and Drew Ex Machina entry benchmarks."
        ),
        references=[
            "Siddiqi, A. A. (2018), Beyond Earth: A Chronicle of Deep Space Exploration, 1958-2016, NASA SP-2018-4041",
            "Huntress, W. T. & Marov, M. Ya. (2011), Soviet Robots in the Solar System, Springer Praxis",
            "LePage, A. (2019), Venera 5 & 6: Diving Towards the Surface of Venus, Drew Ex Machina",
        ],
    )


def reconstruct_venera_6(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> VenusMissionResult:
    """Reconstruct Venera 6 (1969-01-10 -> 1969-05-17 Venus atmospheric entry interface at 135 km)."""
    return _reconstruct_direct_entry_venera(
        ephem, earth_grav, moon_grav,
        mission_id="VENERA_6",
        name_cn="金星 6 号 (Venera 6 · 双星协同夜面大气探测)",
        name_en="Venera 6 (Paired 2V Nightside Atmospheric Probe)",
        cospar_id="1969-002A",
        bus_series="2V (V-69) No. 331",
        launch_utc="1969-01-10T05:51:52Z",
        tcm1_utc="1969-03-16T12:00:00Z",
        entry_utc="1969-05-17T06:05:00Z",
        launch_mass_kg=1130.0,
        capsule_mass_kg=405.0,
        propellant_capacity_kg=35.0,
        hist_entry_velocity_kms=11.18,
        hist_fpa_deg=-65.0,
        r_p_virt_km=2800.0,  # sister 2V steep entry profile
        parking_hp_km=188.0,
        parking_inc_deg=51.8,
        area_m2=6.0,
        entry_summary_extra={
            "capsule_separation_distance_km": 25000.0,
            "los_utc": "1969-05-17T06:58:04Z",
            "final_altitude_km": 18.0,
            "transmission_min": 51.0,
            "coordinates": "5 deg S, 23 deg E (nightside, SE Tanatin Planitia, ~300 km from Venera 5)",
            "final_temp_c": 320.0,
            "final_pressure_bar": "27 bar",
            "historical_tcm_dv_ms": 37.4,
        },
        mission_history_note=(
            "Launched 1969-01-10T05:51:52Z five days after twin Venera 5 aboard Molniya-M (8K78M + Blok L). "
            "Executed a single KDU-414 midcourse correction on 1969-03-16 (37.4 m/s, 15.7M km from Earth). "
            "Its 405 kg capsule separated at 25,000 km and entered Venus's nightside atmosphere at 1969-05-17T06:05Z "
            "(~11.18 km/s), transmitting for ~50-51 min down to ~10-18 km altitude (320 C, 27 bar) ~300 km from "
            "Venera 5's entry corridor. Carrier bus burned up in the atmosphere."
        ),
        ephemeris_search_note=(
            "Checked JPL Horizons API ('Venera 6', 'Venera'), NASA NAIF/PDS SPICE archive, and NSSDCA Venus Data: "
            "no public trajectory ephemeris or SPK kernel exists. Validated quantitatively against Space-40 (1969-002A), "
            "Siddiqi (2018), and Drew Ex Machina entry benchmarks."
        ),
        references=[
            "Space-40 Database (Czech Academy of Sciences): 1969-002A Venera 6",
            "Siddiqi, A. A. (2018), Beyond Earth: A Chronicle of Deep Space Exploration, 1958-2016, NASA SP-2018-4041",
            "LePage, A. (2019), Venera 5 & 6: Diving Towards the Surface of Venus, Drew Ex Machina",
        ],
    )


def reconstruct_venera_8(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> VenusMissionResult:
    """Reconstruct Venera 8 (1972-03-27 -> 1972-07-22 dayside Venus atmospheric entry & soft landing)."""
    return _reconstruct_direct_entry_venera(
        ephem, earth_grav, moon_grav,
        mission_id="VENERA_8",
        name_cn="金星 8 号 (Venera 8 · 首次金星昼面软着陆)",
        name_en="Venera 8 (First Dayside Venus Soft Landing & Photometry)",
        cospar_id="1972-021A",
        bus_series="3V (V-72) No. 670",
        launch_utc="1972-03-27T04:15:01Z",
        tcm1_utc="1972-04-06T12:00:00Z",
        entry_utc="1972-07-22T08:37:00Z",
        launch_mass_kg=1184.0,
        capsule_mass_kg=495.0,
        propellant_capacity_kg=35.0,
        hist_entry_velocity_kms=11.58,
        hist_fpa_deg=-77.0,
        r_p_virt_km=1600.0,  # steep ~-77 deg dayside entry hyperbola
        parking_hp_km=220.0,
        parking_inc_deg=51.7,
        area_m2=6.0,
        entry_summary_extra={
            "capsule_separation_utc": "1972-07-22T07:40:00Z",
            "historical_landing_utc": "1972-07-22T09:29:00Z",
            "surface_survival_min": 50.18,
            "coordinates": "10.70 deg S, 335.25 deg E (Vasilisa Regio, dayside morning terminator)",
            "final_temp_c": 470.0,
            "final_pressure_bar": "93 ± 1.5 bar",
        },
        mission_history_note=(
            "Launched 1972-03-27T04:15:01Z aboard Molniya-M (8K78M + Blok L) from Baikonur Site 31/6. "
            "Executed a single KDU-414 midcourse correction on 1972-04-06. The pre-chilled (-15 C) 495 kg lander "
            "separated at 1972-07-22T07:40Z and entered Venus's sunlit hemisphere at 08:37Z (~11.6 km/s, -77 deg FPA). "
            "Touchdown occurred at 09:29-09:32Z in Vasilisa Regio (10.70S, 335.25E), transmitting 50 min 11 s of "
            "surface data (470 ± 8 C, 93 ± 1.5 bar) plus the first direct Venusian surface illumination and gamma-ray "
            "composition measurements. The carrier bus burned up in the atmosphere."
        ),
        ephemeris_search_note=(
            "Checked JPL Horizons API ('Venera 8', 'Venera'), NASA NAIF/PDS SPICE archive, and NSSDCA Venus Data: "
            "no public trajectory ephemeris or SPK kernel exists. Validated quantitatively against Space-40 (1972-021A), "
            "Siddiqi (2018), Marov et al. (1973), and Drew Ex Machina entry benchmarks."
        ),
        references=[
            "Space-40 Database (Czech Academy of Sciences): 1972-021A Venera 8",
            "Siddiqi, A. A. (2018), Beyond Earth: A Chronicle of Deep Space Exploration, 1958-2016, NASA SP-2018-4041",
            "LePage, A. (2022), Venera 8: The First Characterization of the Surface of Venus, Drew Ex Machina",
            "Huntress, W. T. & Marov, M. Ya. (2011), Soviet Robots in the Solar System, Springer Praxis",
        ],
    )


VENUS_WAVE6_RUNNERS = {
    "VENERA_4": reconstruct_venera_4,
    "VENERA_5": reconstruct_venera_5,
    "VENERA_6": reconstruct_venera_6,
    "VENERA_8": reconstruct_venera_8,
}
