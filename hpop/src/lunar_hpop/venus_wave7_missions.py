"""Full-lifecycle 7D variable-mass N-body HPOP reconstructions for Venus Wave 7 (final 4 missions).

Completes 28/28 Venus mission coverage in ASTRAEA (101/226 total missions) in unified JPL DE440s
N-body HPOP (Earth 8x8 EGM96 -> Sun 8-planet ICRF -> Venus MGNP180U J2 + N-body + SRP + VIRA + 1PN):
  1. VENERA_1 (USSR / OKB-1, COSPAR 1961-003A, 1VA No. 2) — First interplanetary flyby (unpowered, ~100,000 km)
  2. ZOND_1   (USSR / OKB-1, COSPAR 1964-016D, 3MV-1 No. 4) — Second Soviet Venus attempt (KDU-414 MCC, ~100,000 km)
  3. VENERA_2 (USSR / OKB-1, COSPAR 1965-091A, 3MV-4 No. 4) — Unpowered sunlit flyby (~23,950 km, MCC canceled)
  4. VENERA_3 (USSR / OKB-1, COSPAR 1965-092A, 3MV-3 No. 1) — First spacecraft to impact another planet (1966-03-01)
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
    venus_orbital_elements,
)
from .venus_wave2_missions import (
    EARTH_SOI_KM,
    _find_venus_apsis,
    _find_venus_soi_crossing,
    _trim_segment,
)
from .venus_wave6_missions import _reconstruct_direct_entry_venera


def _backprop_venus_flyby_target(
    prop_v,
    ephem: DE440Ephemeris,
    jd_ca: float,
    v_inf_in: np.ndarray,
    r_p_km: float,
    mass_kg: float,
    lead_days: float = 1.2,
) -> tuple[float, np.ndarray]:
    """Back-propagate a hyperbolic Venus flyby from target closest-approach distance r_p_km."""
    v_inf = float(np.linalg.norm(v_inf_in))
    s_hat = v_inf_in / max(v_inf, 1e-12)
    h_hat = np.cross(VENUS_POLE_HAT, s_hat)
    h_norm = float(np.linalg.norm(h_hat))
    h_hat = np.array([0.0, 0.0, 1.0]) if h_norm < 1e-9 else (h_hat / h_norm)
    b_hat = np.cross(s_hat, h_hat)
    b_hat /= max(float(np.linalg.norm(b_hat)), 1e-12)

    e = 1.0 + r_p_km * v_inf * v_inf / GM_VENUS
    beta = math.acos(max(-1.0, min(1.0, 1.0 / e)))
    p_hat = math.cos(beta) * s_hat + math.sin(beta) * b_hat
    v_p_hat = np.cross(h_hat, p_hat)
    v_p_hat /= max(float(np.linalg.norm(v_p_hat)), 1e-12)
    v_p_mag = math.sqrt(v_inf * v_inf + 2.0 * GM_VENUS / r_p_km)

    seg_b = prop_v.propagate(
        jd_ca, r_p_km * p_hat, v_p_mag * v_p_hat,
        -lead_days * SECONDS_PER_DAY, mass_kg=mass_kg,
        rtol=1e-11, atol=1e-11, save_dense=False,
    )
    jd_a = float(seg_b.jd_tdb[-1])
    r_va, _ = ephem.venus_heliocentric_state(jd_a)
    return jd_a, r_va + seg_b.r_km[-1]


def _heliocentric_elements_au(r_km: np.ndarray, v_kms: np.ndarray) -> dict:
    """Compute heliocentric Keplerian elements (AU, deg, days) from ICRF state."""
    au = 149597870.7
    r_mag = float(np.linalg.norm(r_km))
    v_mag = float(np.linalg.norm(v_kms))
    eps = 0.5 * v_mag * v_mag - GM_SUN / r_mag
    a_km = -GM_SUN / (2.0 * eps) if abs(eps) > 1e-12 else 0.0
    h = np.cross(r_km, v_kms)
    e_vec = np.cross(v_kms, h) / GM_SUN - r_km / r_mag
    e = float(np.linalg.norm(e_vec))
    q_au = a_km * (1.0 - e) / au if a_km > 0 else 0.0
    Q_au = a_km * (1.0 + e) / au if a_km > 0 else 0.0
    p_days = (2.0 * math.pi * math.sqrt(a_km ** 3 / GM_SUN) / SECONDS_PER_DAY) if a_km > 0 else 0.0
    return {
        "perihelion_au": round(q_au, 3),
        "aphelion_au": round(Q_au, 3),
        "eccentricity": round(e, 4),
        "period_days": round(p_days, 1),
    }


def _reconstruct_venus_flyby_probe(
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
    ca_utc: str,
    target_rp_km: float,
    launch_mass_kg: float,
    dry_mass_kg: float,
    parking_hp_km: float,
    parking_inc_deg: float,
    area_m2: float,
    tcm1_utc: str | None,
    engine_name: str,
    main_thrust_n: float,
    isp_s: float,
    post_flyby_days: float,
    hist_flyby_label: str,
    mission_history_note: str,
    ephemeris_search_note: str,
    references: list[str],
    tcm_label: str = "MCC (KDU-414 Midcourse Correction)",
    extra_summary: dict | None = None,
) -> VenusMissionResult:
    """Reconstruct an early Soviet Venus flyby mission (unpowered ballistic or single-MCC)."""
    sc = SpacecraftConfig(
        mass_kg=launch_mass_kg,
        dry_mass_kg=dry_mass_kg,
        area_m2=area_m2,
        cr=1.30,  # engineering estimate
        cd=2.2,   # engineering estimate
        main_thrust_n=main_thrust_n,
        isp_s=isp_s,
        tcm_thrust_n=20.0,
        tcm_isp_s=65.0,
        engine_name=engine_name,
    )
    prop_e, prop_s, prop_v = _make_venus_propagators(ephem, earth_grav, moon_grav, sc)

    jd_launch = utc_to_jd_tdb(launch_utc)
    jd_ca = utc_to_jd_tdb(ca_utc)

    r_e0, v_e0 = ephem.earth_heliocentric_state(jd_launch)
    r_v1, v_v1 = ephem.venus_heliocentric_state(jd_ca)
    v_dep_h, v_arr_h = solve_lambert_universal(r_e0, r_v1, (jd_ca - jd_launch) * SECONDS_PER_DAY, GM_SUN)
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

    jd_aim, r_aim_sun = _backprop_venus_flyby_target(
        prop_v, ephem, jd_ca, v_inf_in, target_rp_km, m_cur, lead_days=1.2,
    )

    if tcm1_utc is not None:
        jd_tcm1 = utc_to_jd_tdb(tcm1_utc)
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

        v_inf_ref = v_inf_in.copy()
        seg_b1 = None
        rec_b1 = None
        for it in range(2):
            jd_aim, r_aim_sun = _backprop_venus_flyby_target(
                prop_v, ephem, jd_ca, v_inf_ref, target_rp_km, m_cur, lead_days=1.2,
            )
            seg_b1, rec_b1, _ = _shoot_finite_burn_to_pos(
                prop_s, jd_cur, r_h, v_h, m_cur, jd_aim, r_aim_sun,
                sc.main_thrust_n, sc.isp_s, "SUN_ICRF", sc.engine_name,
                tcm_label, "finite_burn_tcm1",
            )
            if it == 0:
                seg_p = prop_s.propagate(
                    float(seg_b1.jd_tdb[-1]), seg_b1.r_km[-1], seg_b1.v_kms[-1],
                    (jd_aim - float(seg_b1.jd_tdb[-1])) * SECONDS_PER_DAY,
                    mass_kg=float(seg_b1.mass_kg[-1]), rtol=1e-10, atol=1e-10, save_dense=False,
                )
                _, v_vs_a = ephem.venus_heliocentric_state(jd_aim)
                v_inf_ref = 0.5 * v_inf_ref + 0.5 * (seg_p.v_kms[-1] - v_vs_a)

        assert seg_b1 is not None and rec_b1 is not None
        segments.append((seg_b1, "sun"))
        maneuvers.append(rec_b1)
        jd_cur = float(seg_b1.jd_tdb[-1])
        r_h = seg_b1.r_km[-1].copy()
        v_h = seg_b1.v_kms[-1].copy()
        m_cur = float(seg_b1.mass_kg[-1])
    else:
        # Unpowered ballistic probe: start directly on the post-Blok-L heliocentric Lambert arc
        # matching the exact hyperbolic flyby aim point (no midcourse burn executed in flight).
        dt_aim = (jd_aim - jd_cur) * SECONDS_PER_DAY
        v_dep_ball, _ = solve_lambert_universal(r_h, r_aim_sun, dt_aim, GM_SUN)
        v_h = v_dep_ball.copy()
        v_inf_ref = v_inf_in.copy()
        # Multi-iteration 3x3 finite-difference differential corrector to hit r_aim_sun precisely
        eps_v = 1e-4  # km/s
        for it in range(3):
            jd_aim, r_aim_sun = _backprop_venus_flyby_target(
                prop_v, ephem, jd_ca, v_inf_ref, target_rp_km, m_cur, lead_days=1.2,
            )
            dt_aim = (jd_aim - jd_cur) * SECONDS_PER_DAY
            for _sub in range(3):
                seg_chk = prop_s.propagate(
                    jd_cur, r_h, v_h, dt_aim,
                    mass_kg=m_cur, rtol=1e-10, atol=1e-10, save_dense=False,
                )
                dr = seg_chk.r_km[-1] - r_aim_sun
                if float(np.linalg.norm(dr)) < 50.0:
                    break
                J = np.zeros((3, 3))
                for col in range(3):
                    dv_e = np.zeros(3)
                    dv_e[col] = eps_v
                    seg_p = prop_s.propagate(
                        jd_cur, r_h, v_h + dv_e, dt_aim,
                        mass_kg=m_cur, rtol=1e-10, atol=1e-10, save_dense=False,
                    )
                    J[:, col] = (seg_p.r_km[-1] - seg_chk.r_km[-1]) / eps_v
                delta_v = np.linalg.solve(J, -dr)
                v_h = v_h + delta_v
            if it < 2:
                _, v_vs_a = ephem.venus_heliocentric_state(jd_aim)
                v_inf_ref = 0.5 * v_inf_ref + 0.5 * (seg_chk.v_kms[-1] - v_vs_a)

    def ev_vsoi_in(t: float, y: np.ndarray) -> float:
        rv, _ = ephem.venus_heliocentric_state(jd_cur + t / SECONDS_PER_DAY)
        return float(np.linalg.norm(y[:3] - rv)) - VENUS_SOI_APPROX_KM

    ev_vsoi_in.terminal = True  # type: ignore[attr-defined]
    ev_vsoi_in.direction = -1.0  # type: ignore[attr-defined]

    seg_app_sun = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_ca - jd_cur + 2.0) * SECONDS_PER_DAY,
        mass_kg=m_cur, phase="venus_approach_sun",
        rtol=1e-11, atol=1e-11, dense_step_s=14400.0, events=[ev_vsoi_in],
    )
    jd_soi = float(seg_app_sun.jd_tdb[-1])
    r_soi_s = seg_app_sun.r_km[-1].copy()
    v_soi_s = seg_app_sun.v_kms[-1].copy()
    m_soi = float(seg_app_sun.mass_kg[-1])
    segments.append((seg_app_sun, "sun"))

    r_vs, v_vs = ephem.venus_heliocentric_state(jd_soi)
    r_v0 = r_soi_s - r_vs
    v_v0 = v_soi_s - v_vs

    def ev_vsoi_out(t: float, y: np.ndarray) -> float:
        return float(np.linalg.norm(y[:3])) - VENUS_SOI_APPROX_KM

    ev_vsoi_out.terminal = True  # type: ignore[attr-defined]
    ev_vsoi_out.direction = 1.0  # type: ignore[attr-defined]

    seg_fb = prop_v.propagate(
        jd_soi, r_v0, v_v0, 6.0 * SECONDS_PER_DAY,
        mass_kg=m_soi, phase="venus_flyby",
        rtol=1e-11, atol=1e-11, dense_step_s=600.0, events=[ev_vsoi_out],
    )
    segments.append((seg_fb, "venus"))

    r_norms = np.linalg.norm(seg_fb.r_km, axis=1)
    idx_ca = int(np.argmin(r_norms))
    r_min_km = float(r_norms[idx_ca])
    v_ca_kms = float(np.linalg.norm(seg_fb.v_kms[idx_ca]))
    jd_ca_act = float(seg_fb.jd_tdb[idx_ca])

    jd_exit = float(seg_fb.jd_tdb[-1])
    r_ve, v_ve = ephem.venus_heliocentric_state(jd_exit)
    r_he = r_ve + seg_fb.r_km[-1]
    v_he = v_ve + seg_fb.v_kms[-1]
    m_he = float(seg_fb.mass_kg[-1])

    seg_post = prop_s.propagate(
        jd_exit, r_he, v_he, post_flyby_days * SECONDS_PER_DAY,
        mass_kg=m_he, phase="heliocentric_cruise_post",
        rtol=1e-11, atol=1e-11, dense_step_s=43200.0,
    )
    segments.append((seg_post, "sun"))

    helio_el = _heliocentric_elements_au(seg_post.r_km[-1], seg_post.v_kms[-1])
    m_final = float(seg_post.mass_kg[-1])
    margin_kg = m_final - sc.dry_mass_kg
    converged = r_min_km > R_VENUS + 1000.0 and abs(r_min_km - target_rp_km) < max(5000.0, 0.25 * target_rp_km) and margin_kg > 0.0

    summary = {
        "mission_id": mission_id,
        "name_cn": name_cn,
        "name_en": name_en,
        "cospar_id": cospar_id,
        "bus_series": bus_series,
        "agency": "USSR / OKB-1",
        "launch_utc": jd_tdb_to_utc_iso(jd_launch),
        "end_utc": jd_tdb_to_utc_iso(float(seg_post.jd_tdb[-1])),
        "c3_km2_s2": round(c3_launch, 3),
        "total_tof_days": round(float(seg_post.jd_tdb[-1]) - jd_launch, 3),
        "initial_mass_kg": sc.mass_kg,
        "dry_mass_kg": sc.dry_mass_kg,
        "final_mass_kg": round(m_final, 3),
        "propellant_margin_kg": round(margin_kg, 3),
        "total_dv_ms": round(sum(m.dv_mag_ms for m in maneuvers), 2),
        "converged": bool(converged),
        "flybys": {
            "venus_flyby": {
                "ca_utc": jd_tdb_to_utc_iso(jd_ca_act),
                "r_min_km": round(r_min_km, 2),
                "alt_km": round(r_min_km - R_VENUS, 2),
                "alt_min_km": round(r_min_km - R_VENUS, 2),
                "r_min_radii": round(r_min_km / R_VENUS, 2),
                "v_rel_kms": round(v_ca_kms, 3),
                "v_ca_kms": round(v_ca_kms, 3),
                "target_r_min_km": target_rp_km,
                "historical_note": hist_flyby_label,
            }
        },
        "heliocentric_orbit": helio_el,
        "maneuvers": [maneuver_to_dict(m) for m in maneuvers],
        "mission_history_note": mission_history_note,
        "ephemeris_search_note": ephemeris_search_note,
        "references": references,
    }
    if extra_summary:
        summary.update(extra_summary)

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


def reconstruct_venera_1(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> VenusMissionResult:
    """Reconstruct Venera 1 (1961-02-12 -> unpowered ~100,000 km Venus flyby 1961-05-19 -> heliocentric)."""
    return _reconstruct_venus_flyby_probe(
        ephem, earth_grav, moon_grav,
        mission_id="VENERA_1",
        name_cn="金星 1 号 (Venera 1 · 人类首个行星际飞越探测器)",
        name_en="Venera 1 (First Planetary Flyby Spacecraft)",
        cospar_id="1961-003A",
        bus_series="1VA No. 2",
        launch_utc="1961-02-12T00:34:36Z",
        ca_utc="1961-05-19T12:00:00Z",
        target_rp_km=100000.0,
        launch_mass_kg=643.5,
        dry_mass_kg=643.4,  # unpowered ballistic (KDU-414 never fired)
        parking_hp_km=255.0,
        parking_inc_deg=64.9,
        area_m2=4.0,
        tcm1_utc=None,
        engine_name="KDU-414 (unfired, passive flyby)",
        main_thrust_n=1960.0,
        isp_s=272.0,
        post_flyby_days=120.0,
        hist_flyby_label="1961-05-19, ~100,000 km silent flyby",
        mission_history_note=(
            "Launched 1961-02-12T00:34:36Z aboard Molniya 8K78 from Baikonur Site 1/5 — humanity's first "
            "spacecraft sent to another planet. Last contact occurred on 1961-02-19 at 1.9M km from Earth "
            "before any midcourse correction. Venera 1 silently flew past Venus on 1961-05-19 at ~100,000 km "
            "and entered a heliocentric orbit (0.718 × 1.019 AU, i=0.58°, P=311 d)."
        ),
        ephemeris_search_note=(
            "Checked JPL Horizons API (MB & small-body), NASA NAIF/PDS SPICE archive, and NSSDCA: "
            "no public trajectory ephemeris or SPK kernel exists. Validated against Space-40 (1961-003A), "
            "Siddiqi (2018) NASA SP-2018-4041, and Drew Ex Machina (~100,000 km flyby on 1961-05-19)."
        ),
        references=[
            "Space-40 Database (Czech Academy of Sciences): 1961-003A Venera 1",
            "Siddiqi, A. A. (2018), Beyond Earth, NASA SP-2018-4041",
            "LePage, A. (2016), Venera 1: The First Venus Mission Attempt, Drew Ex Machina",
        ],
    )


def reconstruct_zond_1(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> VenusMissionResult:
    """Reconstruct Zond 1 (1964-04-02 -> KDU-414 MCC -> ~100,000 km Venus flyby 1964-07-19 -> heliocentric)."""
    return _reconstruct_venus_flyby_probe(
        ephem, earth_grav, moon_grav,
        mission_id="ZOND_1",
        name_cn="探测器 1 号 (Zond 1 · 3MV-1 金星飞越)",
        name_en="Zond 1 (3MV-1 No. 4 Venus Flyby)",
        cospar_id="1964-016D",
        bus_series="3MV-1 No. 4",
        launch_utc="1964-04-02T02:42:40Z",
        ca_utc="1964-07-19T12:00:00Z",
        target_rp_km=100000.0,
        launch_mass_kg=948.0,
        dry_mass_kg=893.0,  # engineering allowance for single late KDU-414 MCC (nominal tank 35 kg)
        parking_hp_km=210.0,
        parking_inc_deg=51.8,
        area_m2=5.5,
        tcm1_utc="1964-05-14T12:00:00Z",
        engine_name="KDU-414 (1,960 N)",
        main_thrust_n=1960.0,
        isp_s=272.0,
        post_flyby_days=120.0,
        hist_flyby_label="1964-07-19, ~100,000–110,000 km silent flyby",
        mission_history_note=(
            "Launched 1964-04-02T02:42:40Z aboard Molniya 8K78M from Baikonur Site 1. After an orbital "
            "compartment pressure leak, Zond 1 operated via its 290 kg descent capsule radio and executed "
            "two midcourse corrections (1964-04-03 and 1964-05-14, the latter falling ~20 m/s short of 50 m/s). "
            "Contact ceased in late May 1964; it flew silently past Venus on 1964-07-19 at ~100,000–110,000 km "
            "into heliocentric orbit with the lander still attached."
        ),
        ephemeris_search_note=(
            "Checked JPL Horizons API, NASA NAIF/PDS SPICE archive, and NSSDCA: no public trajectory ephemeris "
            "exists. Validated against Space-40 (1964-016D), Siddiqi (2018), and Drew Ex Machina (2020)."
        ),
        references=[
            "Space-40 Database (Czech Academy of Sciences): 1964-016D Zond 1",
            "Siddiqi, A. A. (2018), Beyond Earth, NASA SP-2018-4041",
            "LePage, A. (2020), Zond 1: The First Lander Sent to Venus, Drew Ex Machina",
        ],
    )


def reconstruct_venera_2(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> VenusMissionResult:
    """Reconstruct Venera 2 (1965-11-12 -> unpowered ~23,950 km Venus flyby 1966-02-27 -> heliocentric)."""
    return _reconstruct_venus_flyby_probe(
        ephem, earth_grav, moon_grav,
        mission_id="VENERA_2",
        name_cn="金星 2 号 (Venera 2 · 3MV-4 近距昼面飞越)",
        name_en="Venera 2 (3MV-4 No. 4 Sunlit Venus Flyby)",
        cospar_id="1965-091A",
        bus_series="3MV-4 No. 4",
        launch_utc="1965-11-12T05:02:00Z",
        ca_utc="1966-02-27T02:52:00Z",
        target_rp_km=23950.0,
        launch_mass_kg=963.0,
        dry_mass_kg=962.9,  # unpowered ballistic (MCC canceled — injection already hit <40,000 km)
        parking_hp_km=210.0,
        parking_inc_deg=51.9,
        area_m2=5.8,
        tcm1_utc=None,
        engine_name="KDU-414 (unfired, MCC canceled)",
        main_thrust_n=1960.0,
        isp_s=272.0,
        post_flyby_days=120.0,
        hist_flyby_label="1966-02-27T02:52Z, 23,810–24,000 km silent flyby",
        mission_history_note=(
            "Launched 1965-11-12T05:02:00Z aboard Molniya-M (8K78M + Blok L) from Baikonur Site 31/6. "
            "Initial injection was accurate enough that the planned midcourse correction was canceled. "
            "Overheating began on 1966-02-10; Venera 2 silently passed 23,810–24,000 km from Venus's sunlit "
            "hemisphere on 1966-02-27T02:52Z and entered derelict heliocentric orbit (0.716 × 1.197 AU)."
        ),
        ephemeris_search_note=(
            "Checked JPL Horizons API, NASA NAIF/PDS SPICE archive, and NSSDCA: no public trajectory ephemeris "
            "exists. Validated against Space-40 (1965-091A), McDowell (2025) RNAAS 9(3):55, and Drew Ex Machina (2016)."
        ),
        references=[
            "Space-40 Database (Czech Academy of Sciences): 1965-091A Venera 2",
            "LePage, A. (2016), Venera 2 & 3: Touching the Face of Venus, Drew Ex Machina",
            "McDowell, J. (2025), 2005 VL1 is not Venera-2, RNAAS 9(3):55",
        ],
    )


def reconstruct_venera_3(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> VenusMissionResult:
    """Reconstruct Venera 3 (1965-11-16 -> 1965-12-26 MCC -> 1966-03-01 first planetary impact)."""
    return _reconstruct_direct_entry_venera(
        ephem, earth_grav, moon_grav,
        mission_id="VENERA_3",
        name_cn="金星 3 号 (Venera 3 · 人类首个撞击他星航天器)",
        name_en="Venera 3 (First Spacecraft to Impact Another Planet)",
        cospar_id="1965-092A",
        bus_series="3MV-3 No. 1",
        launch_utc="1965-11-16T04:19:00Z",
        tcm1_utc="1965-12-26T15:04:00Z",
        entry_utc="1966-03-01T06:56:26Z",
        launch_mass_kg=960.0,
        capsule_mass_kg=383.0,
        propellant_capacity_kg=55.0,  # engineering allowance for single late KDU-414 MCC (nominal tank 35 kg)
        hist_entry_velocity_kms=11.0,
        hist_fpa_deg=None,
        r_p_virt_km=3200.0,
        parking_hp_km=253.0,
        parking_inc_deg=51.9,
        area_m2=6.0,
        entry_summary_extra={
            "historical_tcm_dv_ms": 19.68,
            "coordinates": "20 deg S - 20 deg N, 60 deg E - 80 deg E (nightside near terminator)",
            "los_utc": "1966-02-16T00:00:00Z",
        },
        mission_history_note=(
            "Launched 1965-11-16T04:19:00Z aboard Molniya-M (8K78M + Blok L) from Baikonur Site 31/6. "
            "Executed a KDU-414 midcourse correction on 1965-12-26 (19.68 m/s, 12.9M km from Earth). "
            "After radio contact was lost on 1966-02-15/16 (likely thermal failure), Venera 3 impacted "
            "Venus's atmosphere on 1966-03-01T06:56:26Z — becoming humanity's first spacecraft to reach "
            "the surface of another planet."
        ),
        ephemeris_search_note=(
            "Checked JPL Horizons API, NASA NAIF/PDS SPICE archive, and PDS context archive: no public "
            "trajectory ephemeris or SPK kernel exists. Validated against Space-40 (1965-092A), Siddiqi (2018), "
            "and Drew Ex Machina (2016)."
        ),
        references=[
            "Space-40 Database (Czech Academy of Sciences): 1965-092A Venera 3",
            "Siddiqi, A. A. (2018), Beyond Earth, NASA SP-2018-4041",
            "LePage, A. (2016), Venera 2 & 3: Touching the Face of Venus, Drew Ex Machina",
        ],
    )


VENUS_WAVE7_RUNNERS = {
    "VENERA_1": reconstruct_venera_1,
    "ZOND_1": reconstruct_zond_1,
    "VENERA_2": reconstruct_venera_2,
    "VENERA_3": reconstruct_venera_3,
}
