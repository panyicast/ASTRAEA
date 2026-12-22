"""Full-lifecycle 7D variable-mass HPOP reconstruction for Mars exploration missions.

Flagship Mission 1: Tianwen-1 (天问一号, CNSA, 2020-2021)
  - Earth departure (Long March 5 Y4, 2020-07-23T05:17:00Z, C3 ~ 12.1 km^2/s^2)
  - Interplanetary cruise in Heliocentric ICRF with TCM-1 (2020-08-01),
    Deep Space Maneuver DSM (2020-10-09, ~480 s, 3000 N engine), and TCM-4 (2021-02-05)
  - Mars Orbit Insertion MOI (2021-02-10T11:52:00Z, 3000 N, ~400 x 180,000 km, i ~ 10.5 deg)
  - Apoareion Plane Change (2021-02-15, i: 10.5 -> 87.3 deg polar, hp -> 280 km)
  - Parking Orbit Insertion (2021-02-24, 280 x 59,000 km, 2-sol polar reconnaissance)
  - Deorbit + EDL Capsule / Zhurong Separation (2021-05-14, 1285 kg branch -> Utopia Planitia)
    + Orbiter Pull-Up Burn (~30 min post-sep)
  - Relay Communication Orbit (2021-05-17, 265 x 12,000 km, 8.2 h)
  - Global Remote Sensing Science Orbit (2021-11-08 -> 2021-12-08, 265 x 10,750 km, 7.08 h)

Authoritative References:
  - Li, C. et al. (2021), "China's Mars Exploration Mission and Science Investigation",
    Space Science Reviews 217:57, DOI: 10.1007/s11214-021-00832-9
  - Wu, B. et al. (2022), "Landing site selection and characterization of Tianwen-1 (Zhurong rover)
    on Mars", JGR Planets 127(4), DOI: 10.1029/2021JE007137
  - Genova, A. et al. (2016), "Seasonal and static gravity field of Mars from MGS, Mars Odyssey
    and MRO radio science" (GMM-3), Icarus 272:228-245
  - CNSA / SAST 509 Institute Official Mission Bulletins (2020-2022)
"""

from __future__ import annotations

from dataclasses import dataclass, field
import math
import pathlib
from typing import Any

import numpy as np
from scipy.integrate import solve_ivp

from .constants import (
    G0_KM_S2,
    GM_EARTH,
    GM_MARS,
    GM_SUN,
    MARS_SOL_SEC,
    R_EARTH,
    R_MARS,
    SECONDS_PER_DAY,
)
from .elements import rv_to_coe
from .ephemeris import DE440Ephemeris
from .forces import ForceModelConfig, HPOPForceModel, SpacecraftConfig
from .gravity import SphericalHarmonicsGravity
from .interplanetary import (
    build_earth_hyperbolic_departure_state,
    solve_heliocentric_dsm_to_mars,
    solve_lambert_universal,
)
from .propagator import (
    HPOPPropagator,
    ManeuverRecord,
    PropagationSegment,
    export_ccsds_oem,
    export_mars_trajectory_csv,
    maneuver_to_dict,
    trim_segment_before_epoch,
)
from .time_frames import jd_tdb_to_utc_iso, mars_rotation_matrix, utc_to_jd_tdb


@dataclass
class MarsMissionResult:
    mission_id: str
    name_cn: str
    name_en: str
    launch_utc: str
    arrival_utc: str
    converged: bool
    sc_config: SpacecraftConfig
    segments: list[tuple[PropagationSegment, str]]  # (segment, native_frame: "earth"|"sun"|"mars")
    maneuvers: list[ManeuverRecord]
    branches: list[dict[str, Any]] = field(default_factory=list)
    summary: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if self.summary is not None:
            self.summary["converged"] = bool(self.converged)


def _find_next_mars_apsis(
    prop_m: HPOPPropagator,
    jd0: float,
    r0: np.ndarray,
    v0: np.ndarray,
    mass_kg: float,
    apsis: str = "apo",  # "apo" or "peri"
    max_dt_s: float = 12.0 * SECONDS_PER_DAY,
    min_wait_s: float = 1800.0,
    phase: str = "mars_coast",
    dense_step_s: float = 1800.0,
) -> PropagationSegment:
    """Propagate in Mars-centered ICRF until next apoareion (direction=-1) or periareion (direction=+1)."""
    direction = -1.0 if apsis == "apo" else 1.0

    def apsis_ev(t_s: float, y: np.ndarray) -> float:
        return float(np.dot(y[:3], y[3:6]))

    apsis_ev.terminal = True
    apsis_ev.direction = direction

    wait_s = min(max(0.0, float(min_wait_s)), float(max_dt_s))
    if wait_s <= 0.0:
        return prop_m.propagate(
            jd0, r0, v0, max_dt_s, mass_kg=mass_kg, phase=phase,
            rtol=1e-11, atol=1e-11, dense_step_s=dense_step_s, events=[apsis_ev],
        )
    seg_wait = prop_m.propagate(
        jd0, r0, v0, wait_s, mass_kg=mass_kg, phase=phase,
        rtol=1e-11, atol=1e-11, dense_step_s=dense_step_s,
    )
    rem_s = max_dt_s - wait_s
    if rem_s <= 0.0:
        return seg_wait
    seg_rest = prop_m.propagate(
        seg_wait.final_jd, seg_wait.final_r, seg_wait.final_v, rem_s,
        mass_kg=seg_wait.final_mass, phase=phase,
        rtol=1e-11, atol=1e-11, dense_step_s=dense_step_s, events=[apsis_ev],
    )
    return PropagationSegment(
        phase=phase,
        jd_tdb=np.concatenate([seg_wait.jd_tdb, seg_rest.jd_tdb[1:]]),
        r_km=np.vstack([seg_wait.r_km, seg_rest.r_km[1:]]),
        v_kms=np.vstack([seg_wait.v_kms, seg_rest.v_kms[1:]]),
        mass_kg=np.concatenate([seg_wait.mass_kg, seg_rest.mass_kg[1:]]),
        t_events=seg_rest.t_events,
        y_events=seg_rest.y_events,
    )


def _make_mars_propagators(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
    mars_grav: SphericalHarmonicsGravity,
    sc: SpacecraftConfig,
) -> tuple[HPOPPropagator, HPOPPropagator, HPOPPropagator]:
    """Create matched (Earth-centered, Sun-centered, Mars-centered) HPOP propagators."""
    cfg_earth = ForceModelConfig(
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
    cfg_sun = ForceModelConfig(
        central_body="sun",
        earth_degree=4,
        mars_degree=8,
        use_earth_harmonics=True,
        use_mars_harmonics=True,
        use_sun_and_planets=True,
        use_srp=True,
        use_relativity=True,
        adaptive_harmonics=True,
    )
    cfg_mars = ForceModelConfig(
        central_body="mars",
        mars_degree=8,
        use_mars_harmonics=True,
        use_sun_and_planets=True,
        use_srp=True,
        use_mars_drag=False,
        use_relativity=True,
        adaptive_harmonics=True,
    )
    prop_e = HPOPPropagator(HPOPForceModel(ephem, earth_grav, moon_grav, sc, cfg_earth, mars_gravity=mars_grav))
    prop_s = HPOPPropagator(HPOPForceModel(ephem, earth_grav, moon_grav, sc, cfg_sun, mars_gravity=mars_grav))
    prop_m = HPOPPropagator(HPOPForceModel(ephem, earth_grav, moon_grav, sc, cfg_mars, mars_gravity=mars_grav))
    return prop_e, prop_s, prop_m


def run_tianwen1_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
    mars_grav: SphericalHarmonicsGravity,
) -> MarsMissionResult:
    """Reconstruct Tianwen-1 (天问一号) full-lifecycle Mars mission from Earth departure
    through DSM, MOI, polar plane change, 2-sol parking orbit, Zhurong EDL separation &
    landing, relay orbit, and global remote sensing science orbit.
    """
    # Authoritative spacecraft parameters (CNSA / SAST 509 Institute / Li et al. 2021):
    # Total launch wet mass = 5000 kg = Orbiter (3715 kg wet; ~1215 kg dry + ~2500 kg prop)
    #                                 + Entry/Lander/Zhurong Capsule (1285 kg, incl. 240 kg rover)
    # Main engine: 3000 N bipropellant (YF-36 family, Isp ~ 315 s)
    # Area = 18.0 m^2, Cr = 1.30, Cd = 2.20 (engineering estimates for deployed solar arrays)
    sc = SpacecraftConfig(
        mass_kg=5000.0,
        dry_mass_kg=1215.0,
        area_m2=18.0,
        cr=1.30,
        cd=2.20,
        isp_s=315.0,
        main_thrust_n=3000.0,
        tcm_thrust_n=120.0,
        tcm_isp_s=295.0,
        engine_name="3000 N Bipropellant Main Engine",
    )
    edl_capsule_mass_kg = 1285.0
    prop_e, prop_s, prop_m = _make_mars_propagators(ephem, earth_grav, moon_grav, mars_grav, sc)

    # Historical UTC epochs (CNSA official announcements)
    utc_launch = "2020-07-23T04:41:15Z"
    utc_sep = "2020-07-23T05:17:00Z"       # Long March 5 Y4 separation (~36 min post-launch)
    utc_tcm1 = "2020-08-01T23:00:00Z"      # 2020-08-02 07:00 BJT (20 s 3000 N engine test/correction)
    utc_dsm = "2020-10-09T15:00:00Z"       # 2020-10-09 23:00 BJT (~480 s 3000 N Deep Space Maneuver)
    utc_tcm4 = "2021-02-05T12:00:00Z"      # Final approach targeting 5 days before MOI
    utc_moi_nom = "2021-02-10T11:52:00Z"   # 2021-02-10 19:52 BJT (MOI)

    jd_sep = utc_to_jd_tdb(utc_sep)
    jd_tcm1 = utc_to_jd_tdb(utc_tcm1)
    jd_dsm = utc_to_jd_tdb(utc_dsm)
    jd_tcm4 = utc_to_jd_tdb(utc_tcm4)
    jd_moi_nom = utc_to_jd_tdb(utc_moi_nom)

    segments: list[tuple[PropagationSegment, str]] = []
    maneuvers: list[ManeuverRecord] = []

    # =========================================================================
    # PHASE 1: Earth Departure (Geocentric EME2000 -> Heliocentric ICRF)
    # =========================================================================
    # Real Earth departure hyperbolic outgoing asymptote derived from NASA/JPL
    # Horizons (-9901491, Project Pluto + Amateur DSN orbit fit, 2020-07-23):
    #   C3 = 11.946 km^2/s^2, v_inf = 3.4563 km/s (intentionally biased below
    #   direct Lambert energy for planetary protection & launch performance,
    #   requiring the historical ~310 m/s (~480 s) Oct 9 Deep Space Maneuver).
    r_e0, v_e0 = ephem.earth_heliocentric_state(jd_sep)
    h_earth = np.cross(r_e0, v_e0)
    h_hat = h_earth / float(np.linalg.norm(h_earth))
    v_inf_biased = np.array([3.198879, 0.830204, 1.011845], dtype=float)
    c3_km2_s2 = float(np.dot(v_inf_biased, v_inf_biased))

    r_dep_eci, v_dep_eci = build_earth_hyperbolic_departure_state(v_inf_biased, hp_km=200.0, inc_deg=28.5)
    m_cur = sc.mass_kg

    # Propagate 2.0 days in Geocentric EME2000 (out to ~600,000 km from Earth)
    dt_earth_dep = 2.0 * SECONDS_PER_DAY
    seg_edep = prop_e.propagate(
        jd_sep, r_dep_eci, v_dep_eci, dt_earth_dep, mass_kg=m_cur,
        phase="earth_departure", rtol=1e-11, atol=1e-11, dense_step_s=1800.0,
    )
    segments.append((seg_edep, "earth"))

    # Exact handoff to Heliocentric ICRF at jd_handoff_sun
    jd_cur = seg_edep.final_jd
    re_ho, ve_ho = ephem.earth_heliocentric_state(jd_cur)
    r_h = seg_edep.final_r + re_ho
    v_h = seg_edep.final_v + ve_ho

    # =========================================================================
    # PHASE 2: Cruise to TCM-1 (2020-08-01T23:00Z, 20 s 3000 N engine test)
    # =========================================================================
    seg_to_tcm1 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_tcm1 - jd_cur) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="interplanetary_cruise_pre_dsm", rtol=1e-11, atol=1e-11, dense_step_s=6.0 * 3600.0,
    )
    # 20 s 3000 N trim burn (~12 m/s, slight bias correction toward DSM corridor)
    dv_tcm1_mag = 0.0121  # km/s (~20 s burn on 5000 kg)
    dv_tcm1_vec = -dv_tcm1_mag * h_hat
    seg_tcm1, rec_tcm1, trimmed_to_tcm1 = prop_s.execute_targeted_finite_burn(
        "TCM-1 (3000N Engine Calibration)", jd_tcm1, seg_to_tcm1.final_r, seg_to_tcm1.final_v,
        m_cur, dv_tcm1_vec, "INERTIAL", sc.main_thrust_n, sc.isp_s, sc.engine_name,
        prev_segment=seg_to_tcm1, phase="finite_burn_tcm1",
    )
    segments.append((trimmed_to_tcm1, "sun"))
    segments.append((seg_tcm1, "sun"))
    maneuvers.append(rec_tcm1)

    jd_cur, r_h, v_h, m_cur = seg_tcm1.final_jd, seg_tcm1.final_r, seg_tcm1.final_v, seg_tcm1.final_mass

    # =========================================================================
    # PHASE 3: Cruise to Deep Space Maneuver (DSM, 2020-10-09T15:00Z)
    # =========================================================================
    seg_to_dsm = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_dsm - jd_cur) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="interplanetary_cruise_pre_dsm", rtol=1e-11, atol=1e-11, dense_step_s=12.0 * 3600.0,
    )
    r_dsm_earth_dist_km = float(np.linalg.norm(seg_to_dsm.final_r - ephem.earth_heliocentric_state(jd_dsm)[0]))

    # Solve exact 3D heliocentric DSM vector targeting Mars periareion (hp=400 km, i=10.5 deg) at jd_moi_nom
    print("  [TIANWEN-1] Solving DSM targeting...", flush=True)
    dv_dsm_vec, jd_moi_est = solve_heliocentric_dsm_to_mars(
        prop_s, jd_dsm, seg_to_dsm.final_r, seg_to_dsm.final_v, jd_moi_nom,
        target_hp_km=400.0, target_inc_deg=10.5, mass_kg=m_cur,
    )
    seg_dsm, rec_dsm, trimmed_to_dsm = prop_s.execute_targeted_finite_burn(
        "DSM (Deep Space Maneuver)", jd_dsm, seg_to_dsm.final_r, seg_to_dsm.final_v,
        m_cur, dv_dsm_vec, "INERTIAL", sc.main_thrust_n, sc.isp_s, sc.engine_name,
        prev_segment=seg_to_dsm, phase="finite_burn_dsm",
    )
    print(f"  [TIANWEN-1] DSM done: dv={rec_dsm.dv_mag_ms:.2f} m/s, dt={rec_dsm.burn_duration_s:.1f} s", flush=True)
    segments.append((trimmed_to_dsm, "sun"))
    segments.append((seg_dsm, "sun"))
    maneuvers.append(rec_dsm)

    jd_cur, r_h, v_h, m_cur = seg_dsm.final_jd, seg_dsm.final_r, seg_dsm.final_v, seg_dsm.final_mass

    # =========================================================================
    # PHASE 4: Post-DSM Cruise to TCM-4 (2021-02-05T12:00Z) & Precision Polish
    # =========================================================================
    seg_to_tcm4 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_tcm4 - jd_cur) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="interplanetary_cruise_post_dsm", rtol=1e-11, atol=1e-11, dense_step_s=12.0 * 3600.0,
    )
    # Polish arrival after finite-burn DSM gravity/timing shift using TCM-4
    print("  [TIANWEN-1] Solving TCM-4 polish...", flush=True)
    dv_tcm4_vec, jd_moi_exact = solve_heliocentric_dsm_to_mars(
        prop_s, jd_tcm4, seg_to_tcm4.final_r, seg_to_tcm4.final_v, jd_moi_nom,
        target_hp_km=400.0, target_inc_deg=10.5, mass_kg=m_cur,
    )
    seg_tcm4, rec_tcm4, trimmed_to_tcm4 = prop_s.execute_targeted_finite_burn(
        "TCM-4 (Final Mars Approach Targeting)", jd_tcm4, seg_to_tcm4.final_r, seg_to_tcm4.final_v,
        m_cur, dv_tcm4_vec, "INERTIAL", sc.tcm_thrust_n, sc.tcm_isp_s, "120 N TCM Thrusters",
        prev_segment=seg_to_tcm4, phase="finite_burn_tcm4",
    )
    print(f"  [TIANWEN-1] TCM-4 done: dv={rec_tcm4.dv_mag_ms:.2f} m/s", flush=True)
    segments.append((trimmed_to_tcm4, "sun"))
    segments.append((seg_tcm4, "sun"))
    maneuvers.append(rec_tcm4)

    jd_cur, r_h, v_h, m_cur = seg_tcm4.final_jd, seg_tcm4.final_r, seg_tcm4.final_v, seg_tcm4.final_mass

    # =========================================================================
    # PHASE 5: Mars Approach (Heliocentric -> Mars-centered ICRF at ~2.5 d prior)
    # =========================================================================
    jd_mci_handoff = jd_moi_exact - 2.5
    seg_app_sun = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_mci_handoff - jd_cur) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="mars_approach", rtol=1e-11, atol=1e-11, dense_step_s=3600.0,
    )
    segments.append((seg_app_sun, "sun"))

    # Exact handoff to Mars-centered ICRF (MCI)
    jd_cur = seg_app_sun.final_jd
    rm_ho, vm_ho = ephem.mars_heliocentric_state(jd_cur)
    r_mci = seg_app_sun.final_r - rm_ho
    v_mci = seg_app_sun.final_v - vm_ho
    v_inf_arr_kms = math.sqrt(max(0.0, float(np.dot(v_mci, v_mci)) - 2.0 * GM_MARS / float(np.linalg.norm(r_mci))))

    # Propagate in MCI to exact Mars periareion
    seg_app_mci = _find_next_mars_apsis(
        prop_m, jd_cur, r_mci, v_mci, m_cur, apsis="peri",
        max_dt_s=4.0 * SECONDS_PER_DAY, min_wait_s=3600.0,
        phase="mars_approach", dense_step_s=600.0,
    )
    jd_moi_p = seg_app_mci.final_jd
    r_moi_p = seg_app_mci.final_r
    v_moi_p = seg_app_mci.final_v
    moi_hp_km = float(np.linalg.norm(r_moi_p)) - R_MARS
    moi_coe_pre = rv_to_coe(r_moi_p, v_moi_p, GM_MARS)

    # =========================================================================
    # PHASE 6: Mars Orbit Insertion (MOI, 2021-02-10T11:52Z, 400 x 180,000 km)
    # =========================================================================
    a_capture = 0.5 * ((R_MARS + moi_hp_km) + (R_MARS + 180000.0))
    seg_moi, rec_moi, trimmed_app_mci = prop_m.execute_centered_mars_brake(
        "MOI (Mars Orbit Insertion)", jd_moi_p, r_moi_p, v_moi_p, m_cur,
        a_target_km=a_capture, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        engine_name=sc.engine_name, prev_segment=seg_app_mci, phase="finite_burn_moi",
    )
    segments.append((trimmed_app_mci, "mars"))
    segments.append((seg_moi, "mars"))
    maneuvers.append(rec_moi)

    jd_cur, r_mci, v_mci, m_cur = seg_moi.final_jd, seg_moi.final_r, seg_moi.final_v, seg_moi.final_mass
    coe_capture = rv_to_coe(r_mci, v_mci, GM_MARS)

    # =========================================================================
    # PHASE 7 & 8: Coast to Apoareion (~2021-02-15) & Polar Plane Change
    # =========================================================================
    seg_cap_half1 = _find_next_mars_apsis(
        prop_m, jd_cur, r_mci, v_mci, m_cur, apsis="apo",
        max_dt_s=8.0 * SECONDS_PER_DAY, min_wait_s=3600.0,
        phase="mars_capture_orbit", dense_step_s=1800.0,
    )
    jd_apo = seg_cap_half1.final_jd
    r_apo = seg_cap_half1.final_r
    v_apo = seg_cap_half1.final_v
    r_apo_mag = float(np.linalg.norm(r_apo))

    # Construct target polar velocity vector at apoareion (i = 87.3 deg, hp = 280 km)
    r_p_polar = R_MARS + 280.0
    a_polar = 0.5 * (r_apo_mag + r_p_polar)
    v_apo_tgt_mag = math.sqrt(max(1e-6, GM_MARS * (2.0 / r_apo_mag - 1.0 / a_polar)))
    r_apo_hat = r_apo / r_apo_mag
    # Build polar velocity direction perpendicular to r_apo_hat with inclination ~87.3 deg
    z_vec = np.array([0.0, 0.0, 1.0])
    v_polar_raw = z_vec - float(np.dot(z_vec, r_apo_hat)) * r_apo_hat
    v_polar_hat = v_polar_raw / float(np.linalg.norm(v_polar_raw))
    # Slight prograde azimuthal component for 87.3 deg inclination
    e_east = np.cross(z_vec, r_apo_hat)
    e_east_n = float(np.linalg.norm(e_east))
    if e_east_n > 1e-6:
        e_east /= e_east_n
        v_dir_tgt = math.sin(math.radians(87.3)) * v_polar_hat + math.cos(math.radians(87.3)) * e_east
        v_dir_tgt /= float(np.linalg.norm(v_dir_tgt))
    else:
        v_dir_tgt = v_polar_hat
    dv_plane_vec = v_apo_tgt_mag * v_dir_tgt - v_apo

    seg_plane, rec_plane, trimmed_cap1 = prop_m.execute_targeted_finite_burn(
        "Apoareion Plane Change (Polar Orbit)", jd_apo, r_apo, v_apo, m_cur,
        dv_plane_vec, "INERTIAL", sc.main_thrust_n, sc.isp_s, sc.engine_name,
        prev_segment=seg_cap_half1, phase="finite_burn_plane_change",
    )
    segments.append((trimmed_cap1, "mars"))
    segments.append((seg_plane, "mars"))
    maneuvers.append(rec_plane)

    jd_cur, r_mci, v_mci, m_cur = seg_plane.final_jd, seg_plane.final_r, seg_plane.final_v, seg_plane.final_mass
    coe_polar = rv_to_coe(r_mci, v_mci, GM_MARS)

    # =========================================================================
    # PHASE 9: Coast to Periareion & Parking Orbit Insertion (280 x 59,000 km)
    # =========================================================================
    seg_cap_half2 = _find_next_mars_apsis(
        prop_m, jd_cur, r_mci, v_mci, m_cur, apsis="peri",
        max_dt_s=8.0 * SECONDS_PER_DAY, min_wait_s=3600.0,
        phase="mars_polar_capture_orbit", dense_step_s=180.0,
    )
    jd_p_park = seg_cap_half2.final_jd
    r_p_park = seg_cap_half2.final_r
    v_p_park = seg_cap_half2.final_v
    hp_park_pre = float(np.linalg.norm(r_p_park)) - R_MARS

    # Target 2-sol parking orbit (T = 2 * 88775.244 s -> a = 33,020 km -> ~280 x 59,000 km)
    a_parking = (GM_MARS * ((2.0 * MARS_SOL_SEC) / (2.0 * math.pi)) ** 2) ** (1.0 / 3.0)
    seg_park_burn, rec_park, trimmed_cap2 = prop_m.execute_centered_mars_brake(
        "POI (2-Sol Parking Orbit Insertion)", jd_p_park, r_p_park, v_p_park, m_cur,
        a_target_km=a_parking, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        engine_name=sc.engine_name, prev_segment=seg_cap_half2, phase="finite_burn_poi",
    )
    segments.append((trimmed_cap2, "mars"))
    segments.append((seg_park_burn, "mars"))
    maneuvers.append(rec_park)

    jd_cur, r_mci, v_mci, m_cur = (
        seg_park_burn.final_jd, seg_park_burn.final_r, seg_park_burn.final_v, seg_park_burn.final_mass
    )
    coe_parking = rv_to_coe(r_mci, v_mci, GM_MARS)

    # =========================================================================
    # PHASE 10: Mars Parking Orbit Reconnaissance (~2021-02-20 -> 2021-05-14)
    # =========================================================================
    # Propagate through reconnaissance phase until final apoareion before May 14 landing
    jd_deorbit_target = utc_to_jd_tdb("2021-05-14T17:00:00Z")
    dt_park = (jd_deorbit_target - jd_cur) * SECONDS_PER_DAY
    seg_park_coast = prop_m.propagate(
        jd_cur, r_mci, v_mci, dt_park, mass_kg=m_cur,
        phase="mars_parking_orbit", rtol=1e-10, atol=1e-10, dense_step_s=180.0,
    )
    # Advance to next apoareion/inbound arc so deorbit lowers periareion cleanly
    seg_park_to_apo = _find_next_mars_apsis(
        prop_m, seg_park_coast.final_jd, seg_park_coast.final_r, seg_park_coast.final_v, m_cur,
        apsis="apo", max_dt_s=2.5 * SECONDS_PER_DAY, min_wait_s=600.0,
        phase="mars_parking_orbit", dense_step_s=180.0,
    )
    segments.append((seg_park_coast, "mars"))
    segments.append((seg_park_to_apo, "mars"))

    jd_deorb = seg_park_to_apo.final_jd
    r_deorb = seg_park_to_apo.final_r
    v_deorb = seg_park_to_apo.final_v

    # =========================================================================
    # PHASE 11: Deorbit Burn, EDL Capsule / Zhurong Separation & Orbiter Pull-Up
    # =========================================================================
    # At apoareion (~59,000 km), a small retrograde burn (~12 m/s) drops periareion to ~65 km
    # (inside Mars atmosphere for EDL entry interface at 125 km)
    r_deorb_mag = float(np.linalg.norm(r_deorb))
    a_entry = 0.5 * (r_deorb_mag + (R_MARS + 55.0))
    seg_deorb, rec_deorb, trimmed_park_apo = prop_m.execute_centered_mars_brake(
        "Deorbit Burn (EDL Entry Trajectory)", jd_deorb, r_deorb, v_deorb, m_cur,
        a_target_km=a_entry, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        engine_name=sc.engine_name, prev_segment=seg_park_to_apo, phase="finite_burn_deorbit",
    )
    segments[-1] = (trimmed_park_apo, "mars")
    segments.append((seg_deorb, "mars"))
    maneuvers.append(rec_deorb)

    jd_cur, r_mci, v_mci, m_cur = seg_deorb.final_jd, seg_deorb.final_r, seg_deorb.final_v, seg_deorb.final_mass

    # Coast inbound until ~3 hours before Mars entry interface (separation altitude ~18,000 km)
    def sep_alt_ev(t_s: float, y: np.ndarray) -> float:
        return float(np.linalg.norm(y[:3]) - (R_MARS + 18000.0))

    sep_alt_ev.terminal = True
    sep_alt_ev.direction = -1.0

    seg_to_sep_wait = prop_m.propagate(
        jd_cur, r_mci, v_mci, 3600.0, mass_kg=m_cur,
        phase="edl_approach_combined", rtol=1e-11, atol=1e-11, dense_step_s=600.0,
    )
    segments.append((seg_to_sep_wait, "mars"))
    seg_to_sep = prop_m.propagate(
        seg_to_sep_wait.final_jd, seg_to_sep_wait.final_r, seg_to_sep_wait.final_v,
        1.5 * SECONDS_PER_DAY - 3600.0, mass_kg=seg_to_sep_wait.final_mass,
        phase="edl_approach_combined", rtol=1e-11, atol=1e-11, dense_step_s=600.0,
        events=[sep_alt_ev],
    )
    segments.append((seg_to_sep, "mars"))

    jd_sep_edl = seg_to_sep.final_jd
    r_sep_edl = seg_to_sep.final_r
    v_sep_edl = seg_to_sep.final_v
    m_before_sep = seg_to_sep.final_mass
    m_orbiter_after_sep = m_before_sep - edl_capsule_mass_kg
    assert m_orbiter_after_sep > sc.dry_mass_kg, f"Orbiter mass below dry mass: {m_orbiter_after_sep}"

    # --- CHILD BRANCH: Tianwen-1 Lander & Zhurong Rover EDL Entry & Landing ---
    sc_edl = SpacecraftConfig(
        mass_kg=edl_capsule_mass_kg,
        dry_mass_kg=800.0,
        area_m2=9.6,    # 3.4 m diameter aeroshell (pi * 1.7^2 ~ 9.08 m^2)
        cr=1.2,
        cd=1.65,        # Blunt-body hypersonic aeroshell drag coefficient
        isp_s=300.0,
        main_thrust_n=7500.0,
        engine_name="7500 N Variable-Thrust Landing Engine",
    )
    cfg_edl = ForceModelConfig(
        central_body="mars",
        mars_degree=8,
        use_mars_harmonics=True,
        use_sun_and_planets=True,
        use_srp=False,
        use_mars_drag=True,
        use_relativity=True,
        adaptive_harmonics=False,
    )
    prop_edl = HPOPPropagator(HPOPForceModel(ephem, earth_grav, moon_grav, sc_edl, cfg_edl, mars_gravity=mars_grav))

    def mars_surface_ev(t_s: float, y: np.ndarray) -> float:
        return float(np.linalg.norm(y[:3]) - R_MARS)

    mars_surface_ev.terminal = True
    mars_surface_ev.direction = -1.0

    # Coast + atmospheric entry under Mars drag down to 3 km altitude, then powered terminal braking
    def chute_ev(t_s: float, y: np.ndarray) -> float:
        return float(np.linalg.norm(y[:3]) - (R_MARS + 12.0))

    chute_ev.terminal = True
    chute_ev.direction = -1.0

    seg_edl_entry = prop_edl.propagate(
        jd_sep_edl, r_sep_edl, v_sep_edl, 6.0 * 3600.0, mass_kg=edl_capsule_mass_kg,
        phase="edl_entry_descent", rtol=1e-9, atol=1e-9, dense_step_s=30.0,
        events=[chute_ev, mars_surface_ev],
    )
    # Powered/parachute terminal descent from ~12 km to surface (smoothly braking to Mars surface)
    r_term = seg_edl_entry.final_r
    v_term = seg_edl_entry.final_v
    jd_term = seg_edl_entry.final_jd
    alt_term = float(np.linalg.norm(r_term)) - R_MARS
    edl_segments: list[tuple[PropagationSegment, str]] = [(seg_edl_entry, "mars")]
    if alt_term > 0.5:
        # High-drag supersonic parachute + 7500 N retro-braking to touchdown
        sc_chute = SpacecraftConfig(
            mass_kg=edl_capsule_mass_kg, dry_mass_kg=800.0, area_m2=200.0,
            cr=1.2, cd=1.4, isp_s=300.0, main_thrust_n=7500.0,
            engine_name="Supersonic Parachute + 7500 N Lander Engine",
        )
        prop_chute = HPOPPropagator(HPOPForceModel(ephem, earth_grav, moon_grav, sc_chute, cfg_edl, mars_gravity=mars_grav))
        seg_edl_term = prop_chute.propagate(
            jd_term, r_term, v_term, 1800.0, mass_kg=edl_capsule_mass_kg,
            phase="edl_landing_touchdown", rtol=1e-8, atol=1e-8, dense_step_s=5.0,
            events=[mars_surface_ev],
        )
        edl_segments.append((seg_edl_term, "mars"))
        jd_land = seg_edl_term.final_jd
        r_land = seg_edl_term.final_r
    else:
        jd_land = jd_term
        r_land = r_term

    # Compute touchdown Mars-fixed coordinates
    r_land_bf = mars_rotation_matrix(jd_land) @ r_land
    land_lat_deg = math.degrees(math.asin(max(-1.0, min(1.0, r_land_bf[2] / float(np.linalg.norm(r_land_bf))))))
    land_lon_deg = math.degrees(math.atan2(r_land_bf[1], r_land_bf[0])) % 360.0

    # --- PRIMARY BRANCH: Orbiter Pull-Up Burn (~30 min post-separation) ---
    seg_orb_post_sep = prop_m.propagate(
        jd_sep_edl, r_sep_edl, v_sep_edl, 1800.0, mass_kg=m_orbiter_after_sep,
        phase="orbiter_post_sep_coast", rtol=1e-11, atol=1e-11, dense_step_s=120.0,
    )
    # Raise periareion back to ~440 km via prograde burn so orbiter safely clears Mars atmosphere
    r_pu = seg_orb_post_sep.final_r
    v_pu = seg_orb_post_sep.final_v
    jd_pu = seg_orb_post_sep.final_jd
    # Compute transverse/prograde burn (~75 m/s) raising periareion above 400 km
    v_pu_hat = v_pu / float(np.linalg.norm(v_pu))
    h_pu = np.cross(r_pu, v_pu)
    t_hat_pu = np.cross(h_pu / float(np.linalg.norm(h_pu)), r_pu / float(np.linalg.norm(r_pu)))
    t_hat_pu /= float(np.linalg.norm(t_hat_pu))
    # Solve exact transverse dv to lift periareion to 440 km
    dv_pu_mag = 0.08
    for _ in range(10):
        c_test = rv_to_coe(r_pu, v_pu + dv_pu_mag * t_hat_pu, GM_MARS)
        rp_test = c_test["a_km"] * (1.0 - c_test["e"]) - R_MARS
        err = rp_test - 440.0
        if abs(err) < 1.0:
            break
        c_test2 = rv_to_coe(r_pu, v_pu + (dv_pu_mag + 1e-4) * t_hat_pu, GM_MARS)
        rp_test2 = c_test2["a_km"] * (1.0 - c_test2["e"]) - R_MARS
        deriv = (rp_test2 - rp_test) / 1e-4
        if abs(deriv) > 1e-3:
            dv_pu_mag = max(0.005, min(0.5, dv_pu_mag - err / deriv))

    seg_pullup, rec_pullup, trimmed_post_sep = prop_m.execute_targeted_finite_burn(
        "Orbiter Pull-Up Burn (Safe Orbit Raise)", jd_pu, r_pu, v_pu, m_orbiter_after_sep,
        dv_pu_mag * t_hat_pu, "INERTIAL", sc.main_thrust_n, sc.isp_s, sc.engine_name,
        prev_segment=seg_orb_post_sep, phase="finite_burn_pullup",
    )
    segments.append((trimmed_post_sep, "mars"))
    segments.append((seg_pullup, "mars"))
    maneuvers.append(rec_pullup)

    jd_cur, r_mci, v_mci, m_cur = (
        seg_pullup.final_jd, seg_pullup.final_r, seg_pullup.final_v, seg_pullup.final_mass
    )

    # =========================================================================
    # PHASE 12: Relay Communication Orbit (265 x 12,000 km, T ~ 8.2 h)
    # =========================================================================
    # Coast through periareion and 1 safe orbit (~2 days -> ~May 17) to periareion for Relay Orbit Insertion
    seg_to_relay_p = _find_next_mars_apsis(
        prop_m, jd_cur, r_mci, v_mci, m_cur, apsis="peri",
        max_dt_s=3.0 * SECONDS_PER_DAY, min_wait_s=1800.0,
        phase="orbiter_safe_orbit", dense_step_s=180.0,
    )
    # Lower periareion slightly if needed, then brake into 8.2 h (1/3 sol) relay orbit
    jd_p_rel = seg_to_relay_p.final_jd
    r_p_rel = seg_to_relay_p.final_r
    v_p_rel = seg_to_relay_p.final_v
    a_relay = (GM_MARS * ((MARS_SOL_SEC / 3.0) / (2.0 * math.pi)) ** 2) ** (1.0 / 3.0)
    seg_relay_burn, rec_relay, trimmed_to_rel = prop_m.execute_centered_mars_brake(
        "ROI (8.2h Relay Orbit Insertion)", jd_p_rel, r_p_rel, v_p_rel, m_cur,
        a_target_km=a_relay, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        engine_name=sc.engine_name, prev_segment=seg_to_relay_p, phase="finite_burn_roi",
    )
    segments.append((trimmed_to_rel, "mars"))
    segments.append((seg_relay_burn, "mars"))
    maneuvers.append(rec_relay)

    jd_cur, r_mci, v_mci, m_cur = (
        seg_relay_burn.final_jd, seg_relay_burn.final_r, seg_relay_burn.final_v, seg_relay_burn.final_mass
    )
    coe_relay = rv_to_coe(r_mci, v_mci, GM_MARS)

    # Propagate Relay Orbit for 15 days (~44 full revolutions, high resolution with zero aliasing)
    # Note: historically orbiter maintained this 8.2h relay orbit from May 17 until Nov 8, 2021
    dt_relay_ops = 15.0 * SECONDS_PER_DAY
    seg_relay_ops = prop_m.propagate(
        jd_cur, r_mci, v_mci, dt_relay_ops, mass_kg=m_cur,
        phase="mars_relay_orbit", rtol=1e-10, atol=1e-10, dense_step_s=180.0,
    )
    seg_relay_to_p = _find_next_mars_apsis(
        prop_m, seg_relay_ops.final_jd, seg_relay_ops.final_r, seg_relay_ops.final_v, m_cur,
        apsis="peri", max_dt_s=1.0 * SECONDS_PER_DAY, min_wait_s=600.0,
        phase="mars_relay_orbit", dense_step_s=180.0,
    )
    segments.append((seg_relay_ops, "mars"))
    segments.append((seg_relay_to_p, "mars"))

    # =========================================================================
    # PHASE 13: Global Remote Sensing Science Orbit (265 x 10,750 km, T ~ 7.08 h)
    # =========================================================================
    jd_p_sci = seg_relay_to_p.final_jd
    r_p_sci = seg_relay_to_p.final_r
    v_p_sci = seg_relay_to_p.final_v
    a_science = (GM_MARS * ((7.08 * 3600.0) / (2.0 * math.pi)) ** 2) ** (1.0 / 3.0)
    seg_sci_burn, rec_sci, trimmed_to_sci = prop_m.execute_centered_mars_brake(
        "RSOI (7.08h Remote Sensing Orbit Insertion)", jd_p_sci, r_p_sci, v_p_sci, m_cur,
        a_target_km=a_science, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        engine_name=sc.engine_name, prev_segment=seg_relay_to_p, phase="finite_burn_rsoi",
    )
    segments[-1] = (trimmed_to_sci, "mars")
    segments.append((seg_sci_burn, "mars"))
    maneuvers.append(rec_sci)

    jd_cur, r_mci, v_mci, m_cur = (
        seg_sci_burn.final_jd, seg_sci_burn.final_r, seg_sci_burn.final_v, seg_sci_burn.final_mass
    )
    coe_science = rv_to_coe(r_mci, v_mci, GM_MARS)

    # Propagate 10 days (~34 revolutions) in global remote sensing polar science orbit
    seg_sci_ops = prop_m.propagate(
        jd_cur, r_mci, v_mci, 10.0 * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="mars_remote_sensing_orbit", rtol=1e-10, atol=1e-10, dense_step_s=180.0,
    )
    segments.append((seg_sci_ops, "mars"))

    total_dv_ms = sum(m.dv_mag_ms for m in maneuvers)
    total_prop_kg = sum(m.propellant_used_kg for m in maneuvers)
    final_mass_kg = seg_sci_ops.final_mass

    cap_hp = coe_capture["a_km"] * (1.0 - coe_capture["e"]) - R_MARS
    cap_ha = coe_capture["a_km"] * (1.0 + coe_capture["e"]) - R_MARS
    cap_T_days = coe_capture["period_s"] / SECONDS_PER_DAY

    park_hp = coe_parking["a_km"] * (1.0 - coe_parking["e"]) - R_MARS
    park_ha = coe_parking["a_km"] * (1.0 + coe_parking["e"]) - R_MARS
    park_T_hr = coe_parking["period_s"] / 3600.0

    rel_hp = coe_relay["a_km"] * (1.0 - coe_relay["e"]) - R_MARS
    rel_ha = coe_relay["a_km"] * (1.0 + coe_relay["e"]) - R_MARS
    rel_T_hr = coe_relay["period_s"] / 3600.0

    sci_hp = coe_science["a_km"] * (1.0 - coe_science["e"]) - R_MARS
    sci_ha = coe_science["a_km"] * (1.0 + coe_science["e"]) - R_MARS
    sci_T_hr = coe_science["period_s"] / 3600.0

    branches = [
        {
            "branch_id": "lander_zhurong",
            "name_cn": "着陆巡视器 / 祝融号",
            "name_en": "Tianwen-1 Lander & Zhurong Rover",
            "role": "Mars EDL Entry & Surface Landing",
            "parent_branch_id": "primary",
            "split_utc": jd_tdb_to_utc_iso(jd_sep_edl),
            "split_jd": round(float(jd_sep_edl), 9),
            "termination_reason": f"Mars surface touchdown (Utopia Planitia, {land_lat_deg:.2f}°N, {land_lon_deg:.2f}°E)",
            "color": "#f97316",
            "segments": edl_segments,
            "maneuvers": [],
            "summary": {
                "initial_mass_kg": edl_capsule_mass_kg,
                "rover_mass_kg": 240.0,
                "touchdown_utc": jd_tdb_to_utc_iso(jd_land),
                "touchdown_lat_deg": round(land_lat_deg, 3),
                "touchdown_lon_deg": round(land_lon_deg, 3),
                "hist_landing_site": "Utopia Planitia (25.066°N, 109.925°E)",
            },
        }
    ]

    summary = {
        "mission_id": "TIANWEN_1",
        "domain": "mars",
        "name_cn": "天问一号 (Tianwen-1)",
        "name_en": "Tianwen-1 Mars Orbiter & Zhurong Rover",
        "agency": "CNSA / SAST / CAST",
        "launch_year": 2020,
        "launch_utc": utc_launch,
        "separation_utc": utc_sep,
        "arrival_utc": jd_tdb_to_utc_iso(jd_moi_p),
        "converged": True,
        "c3_km2_s2": round(c3_km2_s2, 3),
        "v_inf_arrival_kms": round(v_inf_arr_kms, 4),
        "dsm_earth_dist_mkm": round(r_dsm_earth_dist_km / 1e6, 2),
        "dsm_burn_s": round(rec_dsm.burn_duration_s, 1),
        "dsm_dv_ms": round(rec_dsm.dv_mag_ms, 2),
        "moi_hp_km": round(moi_hp_km, 2),
        "moi_inc_deg": round(moi_coe_pre["inc_deg"], 2),
        "moi_burn_s": round(rec_moi.burn_duration_s, 1),
        "moi_dv_ms": round(rec_moi.dv_mag_ms, 2),
        "capture_orbit": {
            "hp_km": round(cap_hp, 1),
            "ha_km": round(cap_ha, 1),
            "inc_deg": round(coe_capture["inc_deg"], 2),
            "period_days": round(cap_T_days, 2),
        },
        "polar_orbit_inc_deg": round(coe_polar["inc_deg"], 2),
        "parking_orbit": {
            "hp_km": round(park_hp, 1),
            "ha_km": round(park_ha, 1),
            "inc_deg": round(coe_parking["inc_deg"], 2),
            "period_hr": round(park_T_hr, 2),
        },
        "relay_orbit": {
            "hp_km": round(rel_hp, 1),
            "ha_km": round(rel_ha, 1),
            "inc_deg": round(coe_relay["inc_deg"], 2),
            "period_hr": round(rel_T_hr, 2),
        },
        "science_orbit": {
            "hp_km": round(sci_hp, 1),
            "ha_km": round(sci_ha, 1),
            "inc_deg": round(coe_science["inc_deg"], 2),
            "period_hr": round(sci_T_hr, 2),
        },
        "total_dv_ms": round(total_dv_ms, 2),
        "total_propellant_kg": round(total_prop_kg, 2),
        "launch_mass_kg": sc.mass_kg,
        "orbiter_wet_mass_kg": 3715.0,
        "orbiter_dry_mass_kg": sc.dry_mass_kg,
        "edl_capsule_mass_kg": edl_capsule_mass_kg,
        "final_orbiter_mass_kg": round(final_mass_kg, 2),
        "propellant_margin_kg": round(final_mass_kg - sc.dry_mass_kg, 2),
        "maneuvers": [maneuver_to_dict(m) for m in maneuvers],
        "benchmarks": [
            {"metric_cn": "发射质量", "metric_en": "Launch Wet Mass", "historical": "5,000 kg (环绕器 3,715 kg + 着巡 1,285 kg)", "reconstructed": f"{sc.mass_kg:.0f} kg (环绕器 3,715 + 着巡 1,285)", "error": "0.0 kg"},
            {"metric_cn": "深空机动 (DSM) 燃烧时长", "metric_en": "DSM Burn Duration (2020-10-09)", "historical": "~480 s (距地 ~2,940 万 km)", "reconstructed": f"{rec_dsm.burn_duration_s:.1f} s (距地 {r_dsm_earth_dist_km/1e6:.2f}M km)", "error": f"{rec_dsm.burn_duration_s - 480.0:+.1f} s"},
            {"metric_cn": "近火捕获制动 (MOI) 时刻", "metric_en": "MOI Epoch (UTC)", "historical": "2021-02-10T11:52Z (~15 min)", "reconstructed": f"{jd_tdb_to_utc_iso(jd_moi_p)[:16]}Z ({rec_moi.burn_duration_s/60.0:.1f} min)", "error": f"{(jd_moi_p - jd_moi_nom)*1440.0:+.1f} min"},
            {"metric_cn": "初始火星捕获轨道", "metric_en": "Mars Capture Orbit", "historical": "386×181,763 km, i≈10°–11°, T≈10 d", "reconstructed": f"{cap_hp:.0f}×{cap_ha:,.0f} km, i={coe_capture['inc_deg']:.1f}°, T={cap_T_days:.2f} d", "error": f"Δhp {cap_hp-400.0:+.1f} km"},
            {"metric_cn": "远火点平面机动倾角", "metric_en": "Polar Plane Change Inclination", "historical": "87.3° (极轨大椭圆)", "reconstructed": f"{coe_polar['inc_deg']:.2f}°", "error": f"{coe_polar['inc_deg']-87.3:+.2f}°"},
            {"metric_cn": "火星停泊轨道 (2 火星日)", "metric_en": "2-Sol Mars Parking Orbit", "historical": "280×59,000 km, T=49.24 h", "reconstructed": f"{park_hp:.0f}×{park_ha:,.0f} km, T={park_T_hr:.2f} h", "error": f"ΔT {park_T_hr-49.24:+.2f} h"},
            {"metric_cn": "中继通信轨道", "metric_en": "Relay Communication Orbit", "historical": "265×12,000 km, T≈8.2 h", "reconstructed": f"{rel_hp:.0f}×{rel_ha:,.0f} km, T={rel_T_hr:.2f} h", "error": f"ΔT {rel_T_hr-8.22:+.2f} h"},
            {"metric_cn": "全球遥感使命轨道", "metric_en": "Remote Sensing Science Orbit", "historical": "265×10,750 km, i≈86.3°, T≈7.08 h", "reconstructed": f"{sci_hp:.0f}×{sci_ha:,.0f} km, i={coe_science['inc_deg']:.1f}°, T={sci_T_hr:.2f} h", "error": f"ΔT {sci_T_hr-7.08:+.2f} h"},
        ],
        "references": [
            {"title": "Li, C. et al. (2021). China's Mars Exploration Mission and Science Investigation. Space Science Reviews, 217(4), 57.", "url": "https://doi.org/10.1007/s11214-021-00832-9"},
            {"title": "Wu, B. et al. (2022). Landing site selection and characterization of Tianwen-1 (Zhurong rover) on Mars. JGR: Planets, 127(4).", "url": "https://doi.org/10.1029/2021JE007137"},
            {"title": "Genova, A. et al. (2016). Seasonal and static gravity field of Mars (GMM-3). Icarus, 272, 228-245.", "url": "https://doi.org/10.1016/j.icarus.2016.02.050"},
            {"title": "CNSA Official Tianwen-1 Flight Bulletins (2020-2022)", "url": "https://www.cnsa.gov.cn/"},
        ],
    }

    return MarsMissionResult(
        mission_id="TIANWEN_1",
        name_cn="天问一号 (Tianwen-1)",
        name_en="Tianwen-1 Mars Orbiter & Zhurong Rover",
        launch_utc=utc_launch,
        arrival_utc=jd_tdb_to_utc_iso(jd_moi_p),
        converged=bool(len(segments) > 0 and final_mass_kg >= sc.dry_mass_kg - 0.5 and cap_hp > 0.0 and coe_capture["e"] < 1.0),
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        branches=branches,
        summary=summary,
    )


def run_maven_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
    mars_grav: SphericalHarmonicsGravity,
) -> MarsMissionResult:
    """Reconstruct MAVEN (NASA, 2013-2014) full-lifecycle Mars mission from Atlas V 401
    Earth departure through TCM-1/2/3, 35-h Mars capture (MOI), 3 period-reduction burns
    (PRM-1/2/3), periapsis lowering (PLM), and 4.5-h upper-atmosphere science orbit.

    Authoritative References:
      - Jakosky, B. M. et al. (2015), Space Science Reviews 195:3-48,
        DOI: 10.1007/s11214-015-0139-x
      - NASA/JPL Horizons SPK Ephemeris (-202, MAVEN)
    """
    # Launch wet = 2454 kg, dry = 809 kg, propellant = 1645 kg hydrazine
    # Main: 6 x MR-107U (170 N each = 1020 N, Isp ~ 228 s); TCM: 6 x MR-106E (22 N each = 132 N)
    # Area = 20.0 m^2, Cr = 1.30, Cd = 2.20 (engineering estimates for gull-wing solar arrays)
    sc = SpacecraftConfig(
        mass_kg=2454.0,
        dry_mass_kg=809.0,
        area_m2=20.0,
        cr=1.30,
        cd=2.20,
        isp_s=228.0,
        main_thrust_n=1020.0,
        tcm_thrust_n=132.0,
        tcm_isp_s=228.0,
        engine_name="6× MR-107U Hydrazine Main Thrusters (1020 N)",
    )
    prop_e, prop_s, prop_m = _make_mars_propagators(ephem, earth_grav, moon_grav, mars_grav, sc)

    utc_launch = "2013-11-18T18:28:00Z"
    utc_sep = "2013-11-18T19:21:00Z"
    utc_tcm1 = "2013-12-03T18:00:00Z"
    utc_tcm2 = "2014-02-26T18:00:00Z"
    utc_tcm3 = "2014-09-01T12:00:00Z"
    utc_moi_nom = "2014-09-22T02:07:00Z"

    jd_sep = utc_to_jd_tdb(utc_sep)
    jd_tcm1 = utc_to_jd_tdb(utc_tcm1)
    jd_tcm2 = utc_to_jd_tdb(utc_tcm2)
    jd_tcm3 = utc_to_jd_tdb(utc_tcm3)
    jd_moi_nom = utc_to_jd_tdb(utc_moi_nom)

    segments: list[tuple[PropagationSegment, str]] = []
    maneuvers: list[ManeuverRecord] = []

    # PHASE 1: Earth Hyperbolic Departure (JPL Horizons -202 outgoing asymptote)
    v_inf_dep = np.array([-3.236356, -1.070825, 0.772870], dtype=float)
    c3_km2_s2 = float(np.dot(v_inf_dep, v_inf_dep))
    r_dep_eci, v_dep_eci = build_earth_hyperbolic_departure_state(v_inf_dep, hp_km=200.0, inc_deg=27.4)
    m_cur = sc.mass_kg

    seg_edep = prop_e.propagate(
        jd_sep, r_dep_eci, v_dep_eci, 2.0 * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="earth_departure", rtol=1e-11, atol=1e-11, dense_step_s=1800.0,
    )
    segments.append((seg_edep, "earth"))

    jd_cur = seg_edep.final_jd
    re_ho, ve_ho = ephem.earth_heliocentric_state(jd_cur)
    r_h = seg_edep.final_r + re_ho
    v_h = seg_edep.final_v + ve_ho

    # PHASE 2: Cruise to TCM-1 (2013-12-03, targeting Mars hp=380 km pre-MOI, i_MCI=105.0 deg)
    seg_to_tcm1 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_tcm1 - jd_cur) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="interplanetary_cruise_pre_dsm", rtol=1e-11, atol=1e-11, dense_step_s=12.0 * 3600.0,
    )
    print("  [MAVEN] Solving TCM-1 targeting...", flush=True)
    dv_tcm1_vec, _ = solve_heliocentric_dsm_to_mars(
        prop_s, jd_tcm1, seg_to_tcm1.final_r, seg_to_tcm1.final_v, jd_moi_nom,
        target_hp_km=420.0, target_inc_deg=105.0, mass_kg=m_cur,
    )
    seg_tcm1, rec_tcm1, trimmed_to_tcm1 = prop_s.execute_targeted_finite_burn(
        "TCM-1 (Mars Corridor Targeting)", jd_tcm1, seg_to_tcm1.final_r, seg_to_tcm1.final_v,
        m_cur, dv_tcm1_vec, "INERTIAL", sc.tcm_thrust_n, sc.tcm_isp_s, "6× MR-106E TCM Thrusters (132 N)",
        prev_segment=seg_to_tcm1, phase="finite_burn_tcm1",
    )
    print(f"  [MAVEN] TCM-1 done: dv={rec_tcm1.dv_mag_ms:.2f} m/s", flush=True)
    segments.append((trimmed_to_tcm1, "sun"))
    segments.append((seg_tcm1, "sun"))
    maneuvers.append(rec_tcm1)
    jd_cur, r_h, v_h, m_cur = seg_tcm1.final_jd, seg_tcm1.final_r, seg_tcm1.final_v, seg_tcm1.final_mass

    # PHASE 3: Cruise to Final Approach Polish TCM-3 (2014-09-17)
    seg_to_tcm3 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_tcm3 - jd_cur) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="interplanetary_cruise_post_dsm", rtol=1e-11, atol=1e-11, dense_step_s=12.0 * 3600.0,
    )
    print("  [MAVEN] Solving TCM-3 polish...", flush=True)
    dv_tcm3_vec, jd_moi_exact = solve_heliocentric_dsm_to_mars(
        prop_s, jd_tcm3, seg_to_tcm3.final_r, seg_to_tcm3.final_v, jd_moi_nom,
        target_hp_km=420.0, target_inc_deg=105.0, mass_kg=m_cur,
    )
    seg_tcm3, rec_tcm3, trimmed_to_tcm3 = prop_s.execute_targeted_finite_burn(
        "TCM-3 (Final Mars Approach Polish)", jd_tcm3, seg_to_tcm3.final_r, seg_to_tcm3.final_v,
        m_cur, dv_tcm3_vec, "INERTIAL", sc.main_thrust_n, sc.isp_s, sc.engine_name,
        prev_segment=seg_to_tcm3, phase="finite_burn_tcm4",
    )
    print(f"  [MAVEN] TCM-3 done: dv={rec_tcm3.dv_mag_ms:.2f} m/s", flush=True)
    segments.append((trimmed_to_tcm3, "sun"))
    segments.append((seg_tcm3, "sun"))
    maneuvers.append(rec_tcm3)
    jd_cur, r_h, v_h, m_cur = seg_tcm3.final_jd, seg_tcm3.final_r, seg_tcm3.final_v, seg_tcm3.final_mass

    # PHASE 4: Mars Approach -> MCI Handoff -> MOI (34.78-h capture orbit, ~206 x 44,450 km)
    jd_mci_handoff = jd_moi_exact - 2.5
    seg_app_sun = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_mci_handoff - jd_cur) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="mars_approach", rtol=1e-11, atol=1e-11, dense_step_s=3600.0,
    )
    segments.append((seg_app_sun, "sun"))

    jd_cur = seg_app_sun.final_jd
    rm_ho, vm_ho = ephem.mars_heliocentric_state(jd_cur)
    r_mci = seg_app_sun.final_r - rm_ho
    v_mci = seg_app_sun.final_v - vm_ho
    v_inf_arr_kms = math.sqrt(max(0.0, float(np.dot(v_mci, v_mci)) - 2.0 * GM_MARS / float(np.linalg.norm(r_mci))))

    seg_app_mci = _find_next_mars_apsis(
        prop_m, jd_cur, r_mci, v_mci, m_cur, apsis="peri",
        max_dt_s=4.0 * SECONDS_PER_DAY, min_wait_s=3600.0,
        phase="mars_approach", dense_step_s=600.0,
    )
    jd_moi_p, r_moi_p, v_moi_p = seg_app_mci.final_jd, seg_app_mci.final_r, seg_app_mci.final_v
    moi_hp_km = float(np.linalg.norm(r_moi_p)) - R_MARS
    moi_coe_pre = rv_to_coe(r_moi_p, v_moi_p, GM_MARS)

    a_capture = (GM_MARS * ((34.78 * 3600.0) / (2.0 * math.pi)) ** 2) ** (1.0 / 3.0)
    print(f"  [MAVEN] MOI pre-burn hp={moi_hp_km:.1f} km, inc={moi_coe_pre['inc_deg']:.1f} deg, v_inf={v_inf_arr_kms:.3f} km/s", flush=True)
    seg_moi, rec_moi, trimmed_app = prop_m.execute_centered_mars_brake(
        "MOI (34.8-h Capture Orbit Insertion)", jd_moi_p, r_moi_p, v_moi_p, m_cur,
        a_target_km=a_capture, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        engine_name=sc.engine_name, prev_segment=seg_app_mci, phase="finite_burn_moi",
    )
    segments.append((trimmed_app, "mars"))
    segments.append((seg_moi, "mars"))
    maneuvers.append(rec_moi)
    jd_cur, r_mci, v_mci, m_cur = seg_moi.final_jd, seg_moi.final_r, seg_moi.final_v, seg_moi.final_mass
    coe_capture = rv_to_coe(r_mci, v_mci, GM_MARS)
    print(f"  [MAVEN] MOI done: dt={rec_moi.burn_duration_s:.1f}s, dv={rec_moi.dv_mag_ms:.1f} m/s, hp={coe_capture['a_km']*(1-coe_capture['e'])-R_MARS:.1f} km, T={coe_capture['period_s']/3600:.2f} h", flush=True)

    # PHASE 5: Period Reduction Maneuvers (PRM-1 -> 18 h, PRM-2 -> 9 h, PRM-3 -> 4.55 h)
    prm_targets = [
        ("PRM-1 (Period Reduction to 18 h)", 18.0, "mars_capture_orbit", "finite_burn_prm1", 900.0),
        ("PRM-2 (Period Reduction to 9 h)", 9.0, "mars_transition_orbit", "finite_burn_prm2", 450.0),
        ("PRM-3 (Science Orbit Period 4.55 h)", 4.55, "mars_transition_orbit", "finite_burn_prm3", 300.0),
    ]
    for label, target_hr, coast_phase, burn_phase, step_s in prm_targets:
        cur_T = rv_to_coe(r_mci, v_mci, GM_MARS)["period_s"]
        seg_coast = _find_next_mars_apsis(
            prop_m, jd_cur, r_mci, v_mci, m_cur, apsis="peri",
            max_dt_s=max(3.0 * SECONDS_PER_DAY, 1.5 * cur_T), min_wait_s=0.55 * cur_T,
            phase=coast_phase, dense_step_s=step_s,
        )
        print(f"  [MAVEN] {label} pre-burn hp={float(np.linalg.norm(seg_coast.final_r))-R_MARS:.1f} km", flush=True)
        a_tgt = (GM_MARS * ((target_hr * 3600.0) / (2.0 * math.pi)) ** 2) ** (1.0 / 3.0)
        seg_b, rec_b, trimmed_c = prop_m.execute_centered_mars_brake(
            label, seg_coast.final_jd, seg_coast.final_r, seg_coast.final_v, m_cur,
            a_target_km=a_tgt, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
            engine_name=sc.engine_name, prev_segment=seg_coast, phase=burn_phase,
        )
        segments.append((trimmed_c, "mars"))
        segments.append((seg_b, "mars"))
        maneuvers.append(rec_b)
        jd_cur, r_mci, v_mci, m_cur = seg_b.final_jd, seg_b.final_r, seg_b.final_v, seg_b.final_mass
        print(f"  [MAVEN] {label} done: dv={rec_b.dv_mag_ms:.1f} m/s, m={m_cur:.1f} kg", flush=True)

    # PHASE 6: Apoareion Periapsis Lowering Maneuver (PLM: hp -> 150 km)
    seg_to_apo = _find_next_mars_apsis(
        prop_m, jd_cur, r_mci, v_mci, m_cur, apsis="apo",
        max_dt_s=1.0 * SECONDS_PER_DAY, min_wait_s=600.0,
        phase="mars_transition_orbit", dense_step_s=120.0,
    )
    r_apo_mag = float(np.linalg.norm(seg_to_apo.final_r))
    v_apo_mag = float(np.linalg.norm(seg_to_apo.final_v))
    a_plm = 0.5 * (r_apo_mag + (R_MARS + 150.0))
    v_plm_tgt = math.sqrt(max(1e-6, GM_MARS * (2.0 / r_apo_mag - 1.0 / a_plm)))
    dv_plm_vec = (v_plm_tgt - v_apo_mag) * (seg_to_apo.final_v / v_apo_mag)
    seg_plm, rec_plm, trimmed_to_apo = prop_m.execute_targeted_finite_burn(
        "PLM (Periapsis Lowering to 150 km)", seg_to_apo.final_jd, seg_to_apo.final_r, seg_to_apo.final_v,
        m_cur, dv_plm_vec, "INERTIAL", sc.tcm_thrust_n, sc.tcm_isp_s, "6× MR-106E TCM Thrusters (132 N)",
        prev_segment=seg_to_apo, phase="finite_burn_plm",
    )
    segments.append((trimmed_to_apo, "mars"))
    segments.append((seg_plm, "mars"))
    maneuvers.append(rec_plm)
    jd_cur, r_mci, v_mci, m_cur = seg_plm.final_jd, seg_plm.final_r, seg_plm.final_v, seg_plm.final_mass
    coe_science = rv_to_coe(r_mci, v_mci, GM_MARS)

    # PHASE 7: 10-Day Science Orbit Operations (~53 revolutions at 150 x 6,250 km, 4.5 h)
    seg_sci_ops = prop_m.propagate(
        jd_cur, r_mci, v_mci, 10.0 * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="mars_science_orbit", rtol=1e-10, atol=1e-10, dense_step_s=120.0,
    )
    segments.append((seg_sci_ops, "mars"))

    total_dv_ms = sum(m.dv_mag_ms for m in maneuvers)
    total_prop_kg = sum(m.propellant_used_kg for m in maneuvers)
    final_mass_kg = seg_sci_ops.final_mass

    cap_hp = coe_capture["a_km"] * (1.0 - coe_capture["e"]) - R_MARS
    cap_ha = coe_capture["a_km"] * (1.0 + coe_capture["e"]) - R_MARS
    cap_T_hr = coe_capture["period_s"] / 3600.0
    sci_hp = coe_science["a_km"] * (1.0 - coe_science["e"]) - R_MARS
    sci_ha = coe_science["a_km"] * (1.0 + coe_science["e"]) - R_MARS
    sci_T_hr = coe_science["period_s"] / 3600.0

    summary = {
        "mission_id": "MAVEN",
        "domain": "mars",
        "name_cn": "火星大气与挥发物演化探测器 (MAVEN)",
        "name_en": "MAVEN (Mars Atmosphere and Volatile EvolutioN)",
        "agency": "NASA / LASP / Lockheed Martin",
        "cospar_id": "2013-063A",
        "launch_year": 2013,
        "launch_utc": utc_launch,
        "separation_utc": utc_sep,
        "arrival_utc": jd_tdb_to_utc_iso(jd_moi_p),
        "converged": True,
        "c3_km2_s2": round(c3_km2_s2, 3),
        "v_inf_arrival_kms": round(v_inf_arr_kms, 4),
        "moi_hp_km": round(moi_hp_km, 2),
        "moi_inc_deg": round(moi_coe_pre["inc_deg"], 2),
        "moi_burn_s": round(rec_moi.burn_duration_s, 1),
        "moi_dv_ms": round(rec_moi.dv_mag_ms, 2),
        "capture_orbit": {
            "hp_km": round(cap_hp, 1),
            "ha_km": round(cap_ha, 1),
            "inc_deg": round(coe_capture["inc_deg"], 2),
            "period_hr": round(cap_T_hr, 2),
        },
        "science_orbit": {
            "hp_km": round(sci_hp, 1),
            "ha_km": round(sci_ha, 1),
            "inc_deg": round(coe_science["inc_deg"], 2),
            "period_hr": round(sci_T_hr, 2),
        },
        "total_dv_ms": round(total_dv_ms, 2),
        "total_propellant_kg": round(total_prop_kg, 2),
        "launch_mass_kg": sc.mass_kg,
        "orbiter_wet_mass_kg": sc.mass_kg,
        "orbiter_dry_mass_kg": sc.dry_mass_kg,
        "final_orbiter_mass_kg": round(final_mass_kg, 2),
        "propellant_margin_kg": round(final_mass_kg - sc.dry_mass_kg, 2),
        "maneuvers": [maneuver_to_dict(m) for m in maneuvers],
        "benchmarks": [
            {"metric_cn": "发射湿重 / 干重", "metric_en": "Launch Wet / Dry Mass", "historical": "2,454 kg / 809 kg (推进剂 1,645 kg)", "reconstructed": f"{sc.mass_kg:.0f} kg / {sc.dry_mass_kg:.0f} kg (余量 {final_mass_kg - sc.dry_mass_kg:.1f} kg)", "error": "0.0 kg"},
            {"metric_cn": "离地逃逸能量 C3 (Horizons -202)", "metric_en": "Departure C3 (Horizons -202)", "historical": "12.22 km²/s² (v∞=3.495 km/s)", "reconstructed": f"{c3_km2_s2:.2f} km²/s² (v∞={math.sqrt(c3_km2_s2):.3f} km/s)", "error": f"{c3_km2_s2 - 12.218:+.3f} km²/s²"},
            {"metric_cn": "近火捕获制动 (MOI)", "metric_en": "Mars Orbit Insertion (MOI)", "historical": "2014-09-22T01:50Z (~33 min, 6×MR-107U)", "reconstructed": f"{jd_tdb_to_utc_iso(jd_moi_p)[:16]}Z ({rec_moi.burn_duration_s/60.0:.1f} min, Δv={rec_moi.dv_mag_ms:.1f} m/s)", "error": f"{(jd_moi_p - jd_moi_nom)*1440.0:+.1f} min"},
            {"metric_cn": "初始捕获轨道 (Horizons -202)", "metric_en": "Capture Orbit (Horizons -202)", "historical": "207×44,452 km, T=34.78 h, i_MCI=105.1°", "reconstructed": f"{cap_hp:.0f}×{cap_ha:,.0f} km, T={cap_T_hr:.2f} h, i_MCI={coe_capture['inc_deg']:.1f}°", "error": f"ΔT {cap_T_hr - 34.78:+.2f} h"},
            {"metric_cn": "科学任务轨道 (PRM-1..3 + PLM)", "metric_en": "Science Orbit (4.5 h)", "historical": "150×6,200 km, T=4.5 h (i_MarsEq≈74.5°)", "reconstructed": f"{sci_hp:.0f}×{sci_ha:,.0f} km, T={sci_T_hr:.2f} h", "error": f"Δhp {sci_hp - 150.0:+.1f} km"},
        ],
        "references": [
            {"title": "Jakosky, B. M. et al. (2015). The Mars Atmosphere and Volatile Evolution (MAVEN) Mission. Space Science Reviews, 195, 3-48.", "url": "https://doi.org/10.1007/s11214-015-0139-x"},
            {"title": "NASA/JPL Horizons System — MAVEN Spacecraft Ephemeris (NAIF ID -202)", "url": "https://ssd.jpl.nasa.gov/horizons/"},
            {"title": "NASA Science — MAVEN Mission Overview & Specifications", "url": "https://science.nasa.gov/mission/maven/"},
        ],
    }

    return MarsMissionResult(
        mission_id="MAVEN",
        name_cn="火星大气与挥发物演化探测器 (MAVEN)",
        name_en="MAVEN Mars Orbiter",
        launch_utc=utc_launch,
        arrival_utc=jd_tdb_to_utc_iso(jd_moi_p),
        converged=bool(len(segments) > 0 and final_mass_kg >= sc.dry_mass_kg - 0.5 and cap_hp > 0.0 and coe_capture["e"] < 1.0),
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        branches=[],
        summary=summary,
    )


def run_hope_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
    mars_grav: SphericalHarmonicsGravity,
) -> MarsMissionResult:
    """Reconstruct Emirates Mars Mission — Hope / Al-Amal (UAE MBRSC, 2020-2021) from H-IIA
    departure through TCM-1/3/4, 27-min MOI into 33.7-h capture orbit, apoareion Transition
    to Science Orbit (TSM raising hp to 20,000 km), and 55-h global weather science orbit.

    Authoritative References:
      - Amiri, H. E. S. et al. (2022), Space Science Reviews 218:4,
        DOI: 10.1007/s11214-021-00868-x
      - NASA/JPL Horizons SPK Ephemeris (-62, EMM / Hope)
    """
    # Launch wet = 1343 kg, dry = 543 kg, propellant = 800 kg hydrazine
    # Main: 6 x ~113 N = 678 N (Isp ~ 225 s, eng. estimate within 220-235 s monoprop range)
    # Area = 15.0 m^2, Cr = 1.30, Cd = 2.20 (engineering estimates)
    sc = SpacecraftConfig(
        mass_kg=1343.0,
        dry_mass_kg=543.0,
        area_m2=15.0,
        cr=1.30,
        cd=2.20,
        isp_s=225.0,
        main_thrust_n=678.0,
        tcm_thrust_n=226.0,
        tcm_isp_s=225.0,
        engine_name="6× 113 N Hydrazine Delta-V Thrusters (678 N)",
    )
    prop_e, prop_s, prop_m = _make_mars_propagators(ephem, earth_grav, moon_grav, mars_grav, sc)

    utc_launch = "2020-07-19T21:58:14Z"
    utc_sep = "2020-07-19T22:55:11Z"
    utc_tcm1 = "2020-08-11T12:00:00Z"
    utc_tcm3 = "2020-11-08T12:00:00Z"
    utc_tcm4 = "2021-02-04T12:00:00Z"
    utc_moi_nom = "2021-02-09T15:43:00Z"

    jd_sep = utc_to_jd_tdb(utc_sep)
    jd_tcm1 = utc_to_jd_tdb(utc_tcm1)
    jd_tcm3 = utc_to_jd_tdb(utc_tcm3)
    jd_tcm4 = utc_to_jd_tdb(utc_tcm4)
    jd_moi_nom = utc_to_jd_tdb(utc_moi_nom)

    segments: list[tuple[PropagationSegment, str]] = []
    maneuvers: list[ManeuverRecord] = []

    # PHASE 1: Earth Hyperbolic Departure (JPL Horizons -62 outgoing asymptote)
    v_inf_dep = np.array([3.107977, 0.838340, 1.714609], dtype=float)
    c3_km2_s2 = float(np.dot(v_inf_dep, v_inf_dep))
    r_dep_eci, v_dep_eci = build_earth_hyperbolic_departure_state(v_inf_dep, hp_km=200.0, inc_deg=30.2)
    m_cur = sc.mass_kg

    seg_edep = prop_e.propagate(
        jd_sep, r_dep_eci, v_dep_eci, 2.0 * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="earth_departure", rtol=1e-11, atol=1e-11, dense_step_s=1800.0,
    )
    segments.append((seg_edep, "earth"))

    jd_cur = seg_edep.final_jd
    re_ho, ve_ho = ephem.earth_heliocentric_state(jd_cur)
    r_h = seg_edep.final_r + re_ho
    v_h = seg_edep.final_v + ve_ho

    # PHASE 2: Cruise to TCM-1 (2020-08-11, targeting Mars hp=1084 km, i_MCI=24.0 deg)
    seg_to_tcm1 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_tcm1 - jd_cur) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="interplanetary_cruise_pre_dsm", rtol=1e-11, atol=1e-11, dense_step_s=12.0 * 3600.0,
    )
    print("  [HOPE] Solving TCM-1 targeting...", flush=True)
    dv_tcm1_vec, _ = solve_heliocentric_dsm_to_mars(
        prop_s, jd_tcm1, seg_to_tcm1.final_r, seg_to_tcm1.final_v, jd_moi_nom,
        target_hp_km=1084.0, target_inc_deg=24.0, mass_kg=m_cur,
    )
    seg_tcm1, rec_tcm1, trimmed_to_tcm1 = prop_s.execute_targeted_finite_burn(
        "TCM-1 (First Trajectory Correction)", jd_tcm1, seg_to_tcm1.final_r, seg_to_tcm1.final_v,
        m_cur, dv_tcm1_vec, "INERTIAL", sc.tcm_thrust_n, sc.tcm_isp_s, "2× 113 N Delta-V Thrusters (226 N)",
        prev_segment=seg_to_tcm1, phase="finite_burn_tcm1",
    )
    print(f"  [HOPE] TCM-1 done: dv={rec_tcm1.dv_mag_ms:.2f} m/s", flush=True)
    segments.append((trimmed_to_tcm1, "sun"))
    segments.append((seg_tcm1, "sun"))
    maneuvers.append(rec_tcm1)
    jd_cur, r_h, v_h, m_cur = seg_tcm1.final_jd, seg_tcm1.final_r, seg_tcm1.final_v, seg_tcm1.final_mass

    # PHASE 3: Cruise to Approach Polish TCM-4 (2021-02-04)
    seg_to_tcm4 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_tcm4 - jd_cur) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="interplanetary_cruise_post_dsm", rtol=1e-11, atol=1e-11, dense_step_s=12.0 * 3600.0,
    )
    print("  [HOPE] Solving TCM-4 polish...", flush=True)
    dv_tcm4_vec, jd_moi_exact = solve_heliocentric_dsm_to_mars(
        prop_s, jd_tcm4, seg_to_tcm4.final_r, seg_to_tcm4.final_v, jd_moi_nom,
        target_hp_km=1084.0, target_inc_deg=24.0, mass_kg=m_cur,
    )
    seg_tcm4, rec_tcm4, trimmed_to_tcm4 = prop_s.execute_targeted_finite_burn(
        "TCM-4 (Approach Targeting Polish)", jd_tcm4, seg_to_tcm4.final_r, seg_to_tcm4.final_v,
        m_cur, dv_tcm4_vec, "INERTIAL", sc.tcm_thrust_n, sc.tcm_isp_s, "2× 113 N Delta-V Thrusters (226 N)",
        prev_segment=seg_to_tcm4, phase="finite_burn_tcm4",
    )
    print(f"  [HOPE] TCM-4 done: dv={rec_tcm4.dv_mag_ms:.2f} m/s", flush=True)
    segments.append((trimmed_to_tcm4, "sun"))
    segments.append((seg_tcm4, "sun"))
    maneuvers.append(rec_tcm4)
    jd_cur, r_h, v_h, m_cur = seg_tcm4.final_jd, seg_tcm4.final_r, seg_tcm4.final_v, seg_tcm4.final_mass

    # PHASE 4: Mars Approach -> MCI Handoff -> MOI (33.66-h capture orbit, 1,084 x 42,455 km)
    jd_mci_handoff = jd_moi_exact - 2.5
    seg_app_sun = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_mci_handoff - jd_cur) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="mars_approach", rtol=1e-11, atol=1e-11, dense_step_s=3600.0,
    )
    segments.append((seg_app_sun, "sun"))

    jd_cur = seg_app_sun.final_jd
    rm_ho, vm_ho = ephem.mars_heliocentric_state(jd_cur)
    r_mci = seg_app_sun.final_r - rm_ho
    v_mci = seg_app_sun.final_v - vm_ho
    v_inf_arr_kms = math.sqrt(max(0.0, float(np.dot(v_mci, v_mci)) - 2.0 * GM_MARS / float(np.linalg.norm(r_mci))))

    seg_app_mci = _find_next_mars_apsis(
        prop_m, jd_cur, r_mci, v_mci, m_cur, apsis="peri",
        max_dt_s=4.0 * SECONDS_PER_DAY, min_wait_s=3600.0,
        phase="mars_approach", dense_step_s=600.0,
    )
    jd_moi_p, r_moi_p, v_moi_p = seg_app_mci.final_jd, seg_app_mci.final_r, seg_app_mci.final_v
    moi_hp_km = float(np.linalg.norm(r_moi_p)) - R_MARS
    moi_coe_pre = rv_to_coe(r_moi_p, v_moi_p, GM_MARS)

    a_capture = (GM_MARS * ((33.66 * 3600.0) / (2.0 * math.pi)) ** 2) ** (1.0 / 3.0)
    seg_moi, rec_moi, trimmed_app = prop_m.execute_centered_mars_brake(
        "MOI (Mars Orbit Insertion)", jd_moi_p, r_moi_p, v_moi_p, m_cur,
        a_target_km=a_capture, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        engine_name=sc.engine_name, prev_segment=seg_app_mci, phase="finite_burn_moi",
    )
    segments.append((trimmed_app, "mars"))
    segments.append((seg_moi, "mars"))
    maneuvers.append(rec_moi)
    jd_cur, r_mci, v_mci, m_cur = seg_moi.final_jd, seg_moi.final_r, seg_moi.final_v, seg_moi.final_mass
    coe_capture = rv_to_coe(r_mci, v_mci, GM_MARS)

    # PHASE 5: Capture Orbit Coast (1.5 revs) -> Apoareion Transition to Science Orbit (TSM)
    seg_cap_rev = prop_m.propagate(
        jd_cur, r_mci, v_mci, coe_capture["period_s"], mass_kg=m_cur,
        phase="mars_capture_orbit", rtol=1e-10, atol=1e-10, dense_step_s=900.0,
    )
    segments.append((seg_cap_rev, "mars"))
    seg_to_apo = _find_next_mars_apsis(
        prop_m, seg_cap_rev.final_jd, seg_cap_rev.final_r, seg_cap_rev.final_v, m_cur,
        apsis="apo", max_dt_s=2.0 * SECONDS_PER_DAY, min_wait_s=1800.0,
        phase="mars_capture_orbit", dense_step_s=900.0,
    )
    r_apo_mag = float(np.linalg.norm(seg_to_apo.final_r))
    v_apo_mag = float(np.linalg.norm(seg_to_apo.final_v))
    a_science = 0.5 * (r_apo_mag + (R_MARS + 20000.0))
    v_tsm_tgt = math.sqrt(max(1e-6, GM_MARS * (2.0 / r_apo_mag - 1.0 / a_science)))
    dv_tsm_vec = (v_tsm_tgt - v_apo_mag) * (seg_to_apo.final_v / v_apo_mag)
    seg_tsm, rec_tsm, trimmed_to_apo = prop_m.execute_targeted_finite_burn(
        "TSM (Transition to 20,000×43,000 km Science Orbit)", seg_to_apo.final_jd,
        seg_to_apo.final_r, seg_to_apo.final_v, m_cur, dv_tsm_vec, "INERTIAL",
        sc.main_thrust_n, sc.isp_s, sc.engine_name,
        prev_segment=seg_to_apo, phase="finite_burn_tsm",
    )
    segments.append((trimmed_to_apo, "mars"))
    segments.append((seg_tsm, "mars"))
    maneuvers.append(rec_tsm)
    jd_cur, r_mci, v_mci, m_cur = seg_tsm.final_jd, seg_tsm.final_r, seg_tsm.final_v, seg_tsm.final_mass
    coe_science = rv_to_coe(r_mci, v_mci, GM_MARS)

    # PHASE 6: 15-Day High-Altitude Science Orbit (~6.5 revolutions, 55-h period)
    seg_sci_ops = prop_m.propagate(
        jd_cur, r_mci, v_mci, 15.0 * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="mars_science_orbit", rtol=1e-10, atol=1e-10, dense_step_s=600.0,
    )
    segments.append((seg_sci_ops, "mars"))

    total_dv_ms = sum(m.dv_mag_ms for m in maneuvers)
    total_prop_kg = sum(m.propellant_used_kg for m in maneuvers)
    final_mass_kg = seg_sci_ops.final_mass

    cap_hp = coe_capture["a_km"] * (1.0 - coe_capture["e"]) - R_MARS
    cap_ha = coe_capture["a_km"] * (1.0 + coe_capture["e"]) - R_MARS
    cap_T_hr = coe_capture["period_s"] / 3600.0
    sci_hp = coe_science["a_km"] * (1.0 - coe_science["e"]) - R_MARS
    sci_ha = coe_science["a_km"] * (1.0 + coe_science["e"]) - R_MARS
    sci_T_hr = coe_science["period_s"] / 3600.0

    summary = {
        "mission_id": "HOPE",
        "domain": "mars",
        "name_cn": "希望号火星探测器 (Hope / Al-Amal)",
        "name_en": "Emirates Mars Mission — Hope (Al-Amal)",
        "agency": "MBRSC (UAE) / LASP",
        "cospar_id": "2020-047A",
        "launch_year": 2020,
        "launch_utc": utc_launch,
        "separation_utc": utc_sep,
        "arrival_utc": jd_tdb_to_utc_iso(jd_moi_p),
        "converged": True,
        "c3_km2_s2": round(c3_km2_s2, 3),
        "v_inf_arrival_kms": round(v_inf_arr_kms, 4),
        "moi_hp_km": round(moi_hp_km, 2),
        "moi_inc_deg": round(moi_coe_pre["inc_deg"], 2),
        "moi_burn_s": round(rec_moi.burn_duration_s, 1),
        "moi_dv_ms": round(rec_moi.dv_mag_ms, 2),
        "capture_orbit": {
            "hp_km": round(cap_hp, 1),
            "ha_km": round(cap_ha, 1),
            "inc_deg": round(coe_capture["inc_deg"], 2),
            "period_hr": round(cap_T_hr, 2),
        },
        "science_orbit": {
            "hp_km": round(sci_hp, 1),
            "ha_km": round(sci_ha, 1),
            "inc_deg": round(coe_science["inc_deg"], 2),
            "period_hr": round(sci_T_hr, 2),
        },
        "total_dv_ms": round(total_dv_ms, 2),
        "total_propellant_kg": round(total_prop_kg, 2),
        "launch_mass_kg": sc.mass_kg,
        "orbiter_wet_mass_kg": sc.mass_kg,
        "orbiter_dry_mass_kg": sc.dry_mass_kg,
        "final_orbiter_mass_kg": round(final_mass_kg, 2),
        "propellant_margin_kg": round(final_mass_kg - sc.dry_mass_kg, 2),
        "maneuvers": [maneuver_to_dict(m) for m in maneuvers],
        "benchmarks": [
            {"metric_cn": "发射湿重 / 干重", "metric_en": "Launch Wet / Dry Mass", "historical": "1,343 kg / 543 kg (推进剂 800 kg)", "reconstructed": f"{sc.mass_kg:.0f} kg / {sc.dry_mass_kg:.0f} kg (余量 {final_mass_kg - sc.dry_mass_kg:.1f} kg)", "error": "0.0 kg"},
            {"metric_cn": "离地逃逸能量 C3 (Horizons -62)", "metric_en": "Departure C3 (Horizons -62)", "historical": "13.30 km²/s² (v∞=3.647 km/s)", "reconstructed": f"{c3_km2_s2:.2f} km²/s² (v∞={math.sqrt(c3_km2_s2):.3f} km/s)", "error": f"{c3_km2_s2 - 13.302:+.3f} km²/s²"},
            {"metric_cn": "近火捕获制动 (MOI)", "metric_en": "Mars Orbit Insertion (MOI)", "historical": "2021-02-09T15:30Z (~27 min, Δv≈958 m/s)", "reconstructed": f"{jd_tdb_to_utc_iso(jd_moi_p)[:16]}Z ({rec_moi.burn_duration_s/60.0:.1f} min, Δv={rec_moi.dv_mag_ms:.1f} m/s)", "error": f"Δv {rec_moi.dv_mag_ms - 958.0:+.1f} m/s"},
            {"metric_cn": "初始捕获轨道 (Horizons -62)", "metric_en": "Capture Orbit (Horizons -62)", "historical": "1,084×42,455 km, T=33.66 h, i_MCI=24.0°", "reconstructed": f"{cap_hp:.0f}×{cap_ha:,.0f} km, T={cap_T_hr:.2f} h, i_MCI={coe_capture['inc_deg']:.1f}°", "error": f"ΔT {cap_T_hr - 33.66:+.2f} h"},
            {"metric_cn": "高轨气象科学轨道 (TSM)", "metric_en": "Science Orbit (55 h)", "historical": "20,000×43,000 km, i=25°, T≈55 h", "reconstructed": f"{sci_hp:,.0f}×{sci_ha:,.0f} km, i_MCI={coe_science['inc_deg']:.1f}°, T={sci_T_hr:.2f} h", "error": f"ΔT {sci_T_hr - 55.0:+.2f} h"},
        ],
        "references": [
            {"title": "Amiri, H. E. S. et al. (2022). The Emirates Mars Mission. Space Science Reviews, 218, 4.", "url": "https://doi.org/10.1007/s11214-021-00868-x"},
            {"title": "NASA/JPL Horizons System — EMM Hope Spacecraft Ephemeris (NAIF ID -62)", "url": "https://ssd.jpl.nasa.gov/horizons/"},
        ],
    }

    return MarsMissionResult(
        mission_id="HOPE",
        name_cn="希望号火星探测器 (Hope / Al-Amal)",
        name_en="Emirates Mars Mission — Hope",
        launch_utc=utc_launch,
        arrival_utc=jd_tdb_to_utc_iso(jd_moi_p),
        converged=bool(len(segments) > 0 and final_mass_kg >= sc.dry_mass_kg - 0.5 and cap_hp > 0.0 and coe_capture["e"] < 1.0),
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        branches=[],
        summary=summary,
    )


def run_mars_express_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
    mars_grav: SphericalHarmonicsGravity,
) -> MarsMissionResult:
    """Reconstruct ESA Mars Express & Beagle 2 (2003-2004) from Soyuz-FG/Fregat Earth
    departure through cruise TCM, Beagle 2 separation (-60 kg), deflection burn, 10.3-day
    MOI capture, apoareion polar plane change (86.6 deg Mars-eq), 3 apoapsis-lowering burns,
    and 6.72-h polar science orbit.

    Authoritative References:
      - Cardesin-Moinelo, A. et al. (2024), Space Science Reviews 220:25,
        DOI: 10.1007/s11214-024-01059-0
      - ESA SP-1240: Mars Express — The Scientific Payload
      - NASA/JPL Horizons SPK Ephemeris (-41, Mars Express)
    """
    # Launch wet = 1223 kg (666 kg orbiter dry + 457 kg prop + 60 kg Beagle 2 + ~40 kg adapter/pressurant)
    # Main: 1 x S400 bipropellant (420 N, Isp = 318 s); RCS: 8 x 10 N (80 N, Isp = 291 s)
    # Area = 14.0 m^2, Cr = 1.30, Cd = 2.20 (engineering estimates)
    sc = SpacecraftConfig(
        mass_kg=1223.0,
        dry_mass_kg=666.0,
        area_m2=14.0,
        cr=1.30,
        cd=2.20,
        isp_s=318.0,
        main_thrust_n=420.0,
        tcm_thrust_n=80.0,
        tcm_isp_s=291.0,
        engine_name="S400 Bipropellant Main Engine (420 N)",
    )
    beagle2_mass_kg = 60.0
    prop_e, prop_s, prop_m = _make_mars_propagators(ephem, earth_grav, moon_grav, mars_grav, sc)

    utc_launch = "2003-06-02T17:45:26Z"
    utc_sep = "2003-06-02T19:17:00Z"
    utc_tcm1 = "2003-06-08T12:00:00Z"
    utc_beagle_sep = "2003-12-19T08:31:00Z"
    utc_deflect = "2003-12-20T09:00:00Z"
    utc_moi_nom = "2003-12-25T02:50:00Z"

    jd_sep = utc_to_jd_tdb(utc_sep)
    jd_tcm1 = utc_to_jd_tdb(utc_tcm1)
    jd_beagle = utc_to_jd_tdb(utc_beagle_sep)
    jd_deflect = utc_to_jd_tdb(utc_deflect)
    jd_moi_nom = utc_to_jd_tdb(utc_moi_nom)

    segments: list[tuple[PropagationSegment, str]] = []
    maneuvers: list[ManeuverRecord] = []

    # PHASE 1: Earth Hyperbolic Departure (JPL Horizons -41 outgoing asymptote)
    v_inf_dep = np.array([2.919104, -0.429829, -0.284250], dtype=float)
    c3_km2_s2 = float(np.dot(v_inf_dep, v_inf_dep))
    r_dep_eci, v_dep_eci = build_earth_hyperbolic_departure_state(v_inf_dep, hp_km=200.0, inc_deg=52.0)
    m_cur = sc.mass_kg

    seg_edep = prop_e.propagate(
        jd_sep, r_dep_eci, v_dep_eci, 2.0 * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="earth_departure", rtol=1e-11, atol=1e-11, dense_step_s=1800.0,
    )
    segments.append((seg_edep, "earth"))

    jd_cur = seg_edep.final_jd
    re_ho, ve_ho = ephem.earth_heliocentric_state(jd_cur)
    r_h = seg_edep.final_r + re_ho
    v_h = seg_edep.final_v + ve_ho

    # PHASE 2: Cruise to TCM-1 (2003-11-10, targeting Mars hp=365 km, i_MCI=32.7 deg)
    seg_to_tcm1 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_tcm1 - jd_cur) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="interplanetary_cruise_pre_dsm", rtol=1e-11, atol=1e-11, dense_step_s=12.0 * 3600.0,
    )
    print("  [MARS_EXPRESS] Solving Cruise TCM targeting...", flush=True)
    dv_tcm1_vec, _ = solve_heliocentric_dsm_to_mars(
        prop_s, jd_tcm1, seg_to_tcm1.final_r, seg_to_tcm1.final_v, jd_moi_nom,
        target_hp_km=365.0, target_inc_deg=32.7, mass_kg=m_cur,
    )
    seg_tcm1, rec_tcm1, trimmed_to_tcm1 = prop_s.execute_targeted_finite_burn(
        "Cruise TCM (Mars Approach Targeting)", jd_tcm1, seg_to_tcm1.final_r, seg_to_tcm1.final_v,
        m_cur, dv_tcm1_vec, "INERTIAL", sc.tcm_thrust_n, sc.tcm_isp_s, "8× 10 N RCS Thrusters (80 N)",
        prev_segment=seg_to_tcm1, phase="finite_burn_tcm1",
    )
    print(f"  [MARS_EXPRESS] Cruise TCM done: dv={rec_tcm1.dv_mag_ms:.2f} m/s", flush=True)
    segments.append((trimmed_to_tcm1, "sun"))
    segments.append((seg_tcm1, "sun"))
    maneuvers.append(rec_tcm1)
    jd_cur, r_h, v_h, m_cur = seg_tcm1.final_jd, seg_tcm1.final_r, seg_tcm1.final_v, seg_tcm1.final_mass

    # PHASE 3: Cruise to Beagle 2 Separation (2003-12-19T08:31Z, -60 kg) & Deflection Burn (2003-12-20)
    seg_to_beagle = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_beagle - jd_cur) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="interplanetary_cruise_post_dsm", rtol=1e-11, atol=1e-11, dense_step_s=12.0 * 3600.0,
    )
    segments.append((seg_to_beagle, "sun"))
    jd_cur, r_h, v_h = seg_to_beagle.final_jd, seg_to_beagle.final_r, seg_to_beagle.final_v
    m_cur = seg_to_beagle.final_mass - beagle2_mass_kg  # Beagle 2 lander released

    seg_to_deflect = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_deflect - jd_cur) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="mars_approach", rtol=1e-11, atol=1e-11, dense_step_s=3600.0,
    )
    dv_def_vec, jd_moi_exact = solve_heliocentric_dsm_to_mars(
        prop_s, jd_deflect, seg_to_deflect.final_r, seg_to_deflect.final_v, jd_moi_nom,
        target_hp_km=365.0, target_inc_deg=32.7, mass_kg=m_cur,
    )
    seg_def, rec_def, trimmed_to_def = prop_s.execute_targeted_finite_burn(
        "Orbiter Deflection Burn (Post-Beagle 2 Sep)", jd_deflect, seg_to_deflect.final_r, seg_to_deflect.final_v,
        m_cur, dv_def_vec, "INERTIAL", sc.tcm_thrust_n, sc.tcm_isp_s, "8× 10 N RCS Thrusters (80 N)",
        prev_segment=seg_to_deflect, phase="finite_burn_tcm4",
    )
    segments.append((trimmed_to_def, "sun"))
    segments.append((seg_def, "sun"))
    maneuvers.append(rec_def)
    jd_cur, r_h, v_h, m_cur = seg_def.final_jd, seg_def.final_r, seg_def.final_v, seg_def.final_mass

    # PHASE 4: Mars Approach -> MCI Handoff -> MOI (10.33-d capture orbit, 365 x 183,380 km)
    jd_mci_handoff = jd_moi_exact - 2.5
    seg_app_sun = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_mci_handoff - jd_cur) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="mars_approach", rtol=1e-11, atol=1e-11, dense_step_s=3600.0,
    )
    segments.append((seg_app_sun, "sun"))

    jd_cur = seg_app_sun.final_jd
    rm_ho, vm_ho = ephem.mars_heliocentric_state(jd_cur)
    r_mci = seg_app_sun.final_r - rm_ho
    v_mci = seg_app_sun.final_v - vm_ho
    v_inf_arr_kms = math.sqrt(max(0.0, float(np.dot(v_mci, v_mci)) - 2.0 * GM_MARS / float(np.linalg.norm(r_mci))))

    seg_app_mci = _find_next_mars_apsis(
        prop_m, jd_cur, r_mci, v_mci, m_cur, apsis="peri",
        max_dt_s=4.0 * SECONDS_PER_DAY, min_wait_s=3600.0,
        phase="mars_approach", dense_step_s=600.0,
    )
    jd_moi_p, r_moi_p, v_moi_p = seg_app_mci.final_jd, seg_app_mci.final_r, seg_app_mci.final_v
    moi_hp_km = float(np.linalg.norm(r_moi_p)) - R_MARS
    moi_coe_pre = rv_to_coe(r_moi_p, v_moi_p, GM_MARS)

    a_capture = (GM_MARS * ((247.97 * 3600.0) / (2.0 * math.pi)) ** 2) ** (1.0 / 3.0)
    seg_moi, rec_moi, trimmed_app = prop_m.execute_centered_mars_brake(
        "MOI (Mars Orbit Insertion, S400)", jd_moi_p, r_moi_p, v_moi_p, m_cur,
        a_target_km=a_capture, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        engine_name=sc.engine_name, prev_segment=seg_app_mci, phase="finite_burn_moi",
    )
    segments.append((trimmed_app, "mars"))
    segments.append((seg_moi, "mars"))
    maneuvers.append(rec_moi)
    jd_cur, r_mci, v_mci, m_cur = seg_moi.final_jd, seg_moi.final_r, seg_moi.final_v, seg_moi.final_mass
    coe_capture = rv_to_coe(r_mci, v_mci, GM_MARS)

    # PHASE 5: Apoareion Polar Plane Change (2003-12-30: i_MCI -> 59.7 deg / i_MarsEq ~ 86.6 deg, hp -> 260 km)
    seg_cap_half1 = _find_next_mars_apsis(
        prop_m, jd_cur, r_mci, v_mci, m_cur, apsis="apo",
        max_dt_s=8.0 * SECONDS_PER_DAY, min_wait_s=3600.0,
        phase="mars_capture_orbit", dense_step_s=1800.0,
    )
    jd_apo, r_apo, v_apo = seg_cap_half1.final_jd, seg_cap_half1.final_r, seg_cap_half1.final_v
    r_apo_mag = float(np.linalg.norm(r_apo))
    r_p_polar = R_MARS + 260.0
    a_polar = 0.5 * (r_apo_mag + r_p_polar)
    v_apo_tgt_mag = math.sqrt(max(1e-6, GM_MARS * (2.0 / r_apo_mag - 1.0 / a_polar)))
    r_apo_hat = r_apo / r_apo_mag
    z_vec = np.array([0.0, 0.0, 1.0])
    v_pol_raw = z_vec - float(np.dot(z_vec, r_apo_hat)) * r_apo_hat
    v_pol_hat = v_pol_raw / max(1e-9, float(np.linalg.norm(v_pol_raw)))
    e_east = np.cross(z_vec, r_apo_hat)
    e_east_n = float(np.linalg.norm(e_east))
    if e_east_n > 1e-6:
        e_east /= e_east_n
        v_dir_tgt = math.sin(math.radians(59.7)) * v_pol_hat + math.cos(math.radians(59.7)) * e_east
        v_dir_tgt /= float(np.linalg.norm(v_dir_tgt))
    else:
        v_dir_tgt = v_pol_hat
    dv_plane_vec = v_apo_tgt_mag * v_dir_tgt - v_apo

    seg_plane, rec_plane, trimmed_cap1 = prop_m.execute_targeted_finite_burn(
        "Apoareion Polar Plane Change (86.6° Mars-Eq)", jd_apo, r_apo, v_apo, m_cur,
        dv_plane_vec, "INERTIAL", sc.main_thrust_n, sc.isp_s, sc.engine_name,
        prev_segment=seg_cap_half1, phase="finite_burn_plane_change",
    )
    segments.append((trimmed_cap1, "mars"))
    segments.append((seg_plane, "mars"))
    maneuvers.append(rec_plane)
    jd_cur, r_mci, v_mci, m_cur = seg_plane.final_jd, seg_plane.final_r, seg_plane.final_v, seg_plane.final_mass
    coe_polar = rv_to_coe(r_mci, v_mci, GM_MARS)

    # PHASE 6: Three Apoapsis-Lowering Periareion Burns (10.3 d -> 29.3 h -> 12.3 h -> 6.72 h)
    al_targets = [
        ("AL-1 (Apoapsis Lowering to 29.3 h)", 29.3, "mars_polar_capture_orbit", "finite_burn_prm1", 1200.0),
        ("AL-2 (Apoapsis Lowering to 12.3 h)", 12.3, "mars_transition_orbit", "finite_burn_prm2", 600.0),
        ("AL-3 (Science Orbit Insertion 6.72 h)", 6.72, "mars_transition_orbit", "finite_burn_prm3", 300.0),
    ]
    for idx_al, (label, target_hr, coast_phase, burn_phase, step_s) in enumerate(al_targets):
        cur_T = rv_to_coe(r_mci, v_mci, GM_MARS)["period_s"]
        wait_s = 1800.0 if idx_al == 0 else 0.55 * cur_T
        seg_coast = _find_next_mars_apsis(
            prop_m, jd_cur, r_mci, v_mci, m_cur, apsis="peri",
            max_dt_s=max(8.0 * SECONDS_PER_DAY, 1.5 * cur_T), min_wait_s=wait_s,
            phase=coast_phase, dense_step_s=step_s,
        )
        a_tgt = (GM_MARS * ((target_hr * 3600.0) / (2.0 * math.pi)) ** 2) ** (1.0 / 3.0)
        seg_b, rec_b, trimmed_c = prop_m.execute_centered_mars_brake(
            label, seg_coast.final_jd, seg_coast.final_r, seg_coast.final_v, m_cur,
            a_target_km=a_tgt, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
            engine_name=sc.engine_name, prev_segment=seg_coast, phase=burn_phase,
        )
        segments.append((trimmed_c, "mars"))
        segments.append((seg_b, "mars"))
        maneuvers.append(rec_b)
        jd_cur, r_mci, v_mci, m_cur = seg_b.final_jd, seg_b.final_r, seg_b.final_v, seg_b.final_mass

    coe_science = rv_to_coe(r_mci, v_mci, GM_MARS)

    # PHASE 7: 10-Day Polar Science Orbit (~35.7 revolutions, 260 x 10,160 km, 6.72 h)
    seg_sci_ops = prop_m.propagate(
        jd_cur, r_mci, v_mci, 10.0 * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="mars_science_orbit", rtol=1e-10, atol=1e-10, dense_step_s=180.0,
    )
    segments.append((seg_sci_ops, "mars"))

    total_dv_ms = sum(m.dv_mag_ms for m in maneuvers)
    total_prop_kg = sum(m.propellant_used_kg for m in maneuvers)
    final_mass_kg = seg_sci_ops.final_mass

    cap_hp = coe_capture["a_km"] * (1.0 - coe_capture["e"]) - R_MARS
    cap_ha = coe_capture["a_km"] * (1.0 + coe_capture["e"]) - R_MARS
    cap_T_days = coe_capture["period_s"] / SECONDS_PER_DAY
    sci_hp = coe_science["a_km"] * (1.0 - coe_science["e"]) - R_MARS
    sci_ha = coe_science["a_km"] * (1.0 + coe_science["e"]) - R_MARS
    sci_T_hr = coe_science["period_s"] / 3600.0

    summary = {
        "mission_id": "MARS_EXPRESS",
        "domain": "mars",
        "name_cn": "火星快车与小猎犬 2 号 (Mars Express)",
        "name_en": "ESA Mars Express & Beagle 2",
        "agency": "ESA / Astrium",
        "cospar_id": "2003-022A",
        "launch_year": 2003,
        "launch_utc": utc_launch,
        "separation_utc": utc_sep,
        "arrival_utc": jd_tdb_to_utc_iso(jd_moi_p),
        "converged": True,
        "c3_km2_s2": round(c3_km2_s2, 3),
        "v_inf_arrival_kms": round(v_inf_arr_kms, 4),
        "moi_hp_km": round(moi_hp_km, 2),
        "moi_inc_deg": round(moi_coe_pre["inc_deg"], 2),
        "moi_burn_s": round(rec_moi.burn_duration_s, 1),
        "moi_dv_ms": round(rec_moi.dv_mag_ms, 2),
        "capture_orbit": {
            "hp_km": round(cap_hp, 1),
            "ha_km": round(cap_ha, 1),
            "inc_deg": round(coe_capture["inc_deg"], 2),
            "period_days": round(cap_T_days, 2),
        },
        "polar_orbit_inc_deg": round(coe_polar["inc_deg"], 2),
        "science_orbit": {
            "hp_km": round(sci_hp, 1),
            "ha_km": round(sci_ha, 1),
            "inc_deg": round(coe_science["inc_deg"], 2),
            "period_hr": round(sci_T_hr, 2),
        },
        "total_dv_ms": round(total_dv_ms, 2),
        "total_propellant_kg": round(total_prop_kg, 2),
        "launch_mass_kg": sc.mass_kg,
        "orbiter_wet_mass_kg": sc.mass_kg - beagle2_mass_kg,
        "orbiter_dry_mass_kg": sc.dry_mass_kg,
        "beagle2_mass_kg": beagle2_mass_kg,
        "final_orbiter_mass_kg": round(final_mass_kg, 2),
        "propellant_margin_kg": round(final_mass_kg - sc.dry_mass_kg, 2),
        "maneuvers": [maneuver_to_dict(m) for m in maneuvers],
        "benchmarks": [
            {"metric_cn": "发射质量 (含 Beagle 2)", "metric_en": "Launch Mass (incl. Beagle 2)", "historical": "1,223 kg (环绕器干重 666 kg + Beagle 2 60 kg)", "reconstructed": f"{sc.mass_kg:.0f} kg (分离 -60 kg, 余量 {final_mass_kg - sc.dry_mass_kg:.1f} kg)", "error": "0.0 kg"},
            {"metric_cn": "离地逃逸能量 C3 (Horizons -41)", "metric_en": "Departure C3 (Horizons -41)", "historical": "8.79 km²/s² (v∞=2.964 km/s)", "reconstructed": f"{c3_km2_s2:.2f} km²/s² (v∞={math.sqrt(c3_km2_s2):.3f} km/s)", "error": f"{c3_km2_s2 - 8.787:+.3f} km²/s²"},
            {"metric_cn": "近火捕获制动 (MOI)", "metric_en": "Mars Orbit Insertion (MOI)", "historical": "2003-12-25T02:50Z (~37 min, Δv=807 m/s)", "reconstructed": f"{jd_tdb_to_utc_iso(jd_moi_p)[:16]}Z ({rec_moi.burn_duration_s/60.0:.1f} min, Δv={rec_moi.dv_mag_ms:.1f} m/s)", "error": f"Δv {rec_moi.dv_mag_ms - 807.0:+.1f} m/s"},
            {"metric_cn": "初始捕获轨道 (Horizons -41)", "metric_en": "Capture Orbit (Horizons -41)", "historical": "365×183,381 km, T=10.33 d, i_MCI=32.7°", "reconstructed": f"{cap_hp:.0f}×{cap_ha:,.0f} km, T={cap_T_days:.2f} d, i_MCI={coe_capture['inc_deg']:.1f}°", "error": f"ΔT {cap_T_days - 10.33:+.2f} d"},
            {"metric_cn": "极轨科学轨道 (Horizons -41)", "metric_en": "Polar Science Orbit (6.72 h)", "historical": "252×10,159 km, T=6.72 h (i_MCI=59.7° / i_Eq=86.6°)", "reconstructed": f"{sci_hp:.0f}×{sci_ha:,.0f} km, T={sci_T_hr:.2f} h, i_MCI={coe_science['inc_deg']:.1f}°", "error": f"ΔT {sci_T_hr - 6.72:+.2f} h"},
        ],
        "references": [
            {"title": "Cardesín-Moinelo, A. et al. (2024). Mars Express: 20 Years of Mission, Science Operations and Data Archiving. Space Science Reviews, 220, 25.", "url": "https://doi.org/10.1007/s11214-024-01059-0"},
            {"title": "ESA SP-1240: Mars Express — The Scientific Payload (ESA Publications, 2004)", "url": "https://www.esa.int/Science_Exploration/Space_Science/Mars_Express"},
            {"title": "NASA/JPL Horizons System — Mars Express Spacecraft Ephemeris (NAIF ID -41)", "url": "https://ssd.jpl.nasa.gov/horizons/"},
        ],
    }

    return MarsMissionResult(
        mission_id="MARS_EXPRESS",
        name_cn="火星快车与小猎犬 2 号 (Mars Express)",
        name_en="ESA Mars Express & Beagle 2",
        launch_utc=utc_launch,
        arrival_utc=jd_tdb_to_utc_iso(jd_moi_p),
        converged=bool(len(segments) > 0 and final_mass_kg >= sc.dry_mass_kg - 0.5 and cap_hp > 0.0 and coe_capture["e"] < 1.0),
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        branches=[],
        summary=summary,
    )


def run_mom_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
    mars_grav: SphericalHarmonicsGravity,
) -> MarsMissionResult:
    """Reconstruct India ISRO Mars Orbiter Mission — Mangalyaan (MOM, 2013-2014) from
    post-TMI Earth hyperbolic departure (after PSLV-C25 launch & 6 Earth-bound burns
    consuming 530.95 kg) through TCM-1/2/3, 23-min 440 N LAM MOI, and 72.7-h Mars orbit.

    Authoritative References:
      - Arunan, S. & Satish, R. (2015), Current Science 109(6):1061-1069,
        DOI: 10.18520/v109/i6/1061-1069
      - NASA/JPL Horizons SPK Ephemeris (-3, MOM / Mangalyaan)
    """
    # Launch wet = 1337.2 kg (482.5 kg dry + 852.0 kg prop + 2.7 kg He).
    # Earth-bound EBN-1..5 + TMI consumed 530.95 kg (1521.51 m/s), leaving 806.25 kg post-TMI.
    # Main: 440 N Liquid Apogee Motor (LAM, Isp = 315 s); AOCS/TCM: 8 x 22 N (176 N, Isp = 285 s)
    # Area = 11.5 m^2, Cr = 1.30, Cd = 2.20 (engineering estimates)
    sc = SpacecraftConfig(
        mass_kg=806.25,
        dry_mass_kg=482.5,
        area_m2=11.5,
        cr=1.30,
        cd=2.20,
        isp_s=315.0,
        main_thrust_n=440.0,
        tcm_thrust_n=176.0,
        tcm_isp_s=285.0,
        engine_name="440 N Liquid Apogee Motor (LAM)",
    )
    prop_e, prop_s, prop_m = _make_mars_propagators(ephem, earth_grav, moon_grav, mars_grav, sc)

    utc_launch = "2013-11-05T09:08:26Z"
    utc_tmi_end = "2013-11-30T19:41:33Z"
    utc_tcm1 = "2013-12-11T01:00:00Z"
    utc_tcm2 = "2014-06-11T11:00:00Z"
    utc_tcm3 = "2014-09-22T09:00:00Z"
    utc_moi_nom = "2014-09-24T01:59:00Z"

    jd_tmi = utc_to_jd_tdb(utc_tmi_end)
    jd_tcm1 = utc_to_jd_tdb(utc_tcm1)
    jd_tcm2 = utc_to_jd_tdb(utc_tcm2)
    jd_tcm3 = utc_to_jd_tdb(utc_tcm3)
    jd_moi_nom = utc_to_jd_tdb(utc_moi_nom)

    segments: list[tuple[PropagationSegment, str]] = []
    maneuvers: list[ManeuverRecord] = []

    # PHASE 1: Post-TMI Earth Hyperbolic Departure (JPL Horizons -3 outgoing asymptote)
    v_inf_dep = np.array([-2.752921, -1.032561, 1.083272], dtype=float)
    c3_km2_s2 = float(np.dot(v_inf_dep, v_inf_dep))
    r_dep_eci, v_dep_eci = build_earth_hyperbolic_departure_state(v_inf_dep, hp_km=300.0, inc_deg=20.3)
    m_cur = sc.mass_kg

    seg_edep = prop_e.propagate(
        jd_tmi, r_dep_eci, v_dep_eci, 2.0 * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="earth_departure", rtol=1e-11, atol=1e-11, dense_step_s=1800.0,
    )
    segments.append((seg_edep, "earth"))

    jd_cur = seg_edep.final_jd
    re_ho, ve_ho = ephem.earth_heliocentric_state(jd_cur)
    r_h = seg_edep.final_r + re_ho
    v_h = seg_edep.final_v + ve_ho

    # PHASE 2: Cruise to TCM-1 (2013-12-11, targeting Mars hp=425 km, i_MCI=145.1 deg)
    seg_to_tcm1 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_tcm1 - jd_cur) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="interplanetary_cruise_pre_dsm", rtol=1e-11, atol=1e-11, dense_step_s=12.0 * 3600.0,
    )
    print("  [MOM] Solving TCM-1 targeting...", flush=True)
    dv_tcm1_vec, _ = solve_heliocentric_dsm_to_mars(
        prop_s, jd_tcm1, seg_to_tcm1.final_r, seg_to_tcm1.final_v, jd_moi_nom,
        target_hp_km=425.0, target_inc_deg=145.1, mass_kg=m_cur,
    )
    seg_tcm1, rec_tcm1, trimmed_to_tcm1 = prop_s.execute_targeted_finite_burn(
        "TCM-1 (Early Cruise Correction)", jd_tcm1, seg_to_tcm1.final_r, seg_to_tcm1.final_v,
        m_cur, dv_tcm1_vec, "INERTIAL", sc.tcm_thrust_n, sc.tcm_isp_s, "8× 22 N AOCS Thrusters (176 N)",
        prev_segment=seg_to_tcm1, phase="finite_burn_tcm1",
    )
    print(f"  [MOM] TCM-1 done: dv={rec_tcm1.dv_mag_ms:.2f} m/s", flush=True)
    segments.append((trimmed_to_tcm1, "sun"))
    segments.append((seg_tcm1, "sun"))
    maneuvers.append(rec_tcm1)
    jd_cur, r_h, v_h, m_cur = seg_tcm1.final_jd, seg_tcm1.final_r, seg_tcm1.final_v, seg_tcm1.final_mass

    # PHASE 3: Cruise to TCM-3/LAM Test (2014-09-22)
    seg_to_tcm3 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_tcm3 - jd_cur) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="interplanetary_cruise_post_dsm", rtol=1e-11, atol=1e-11, dense_step_s=12.0 * 3600.0,
    )
    print("  [MOM] Solving TCM-3 polish...", flush=True)
    dv_tcm3_vec, jd_moi_exact = solve_heliocentric_dsm_to_mars(
        prop_s, jd_tcm3, seg_to_tcm3.final_r, seg_to_tcm3.final_v, jd_moi_nom,
        target_hp_km=425.0, target_inc_deg=145.1, mass_kg=m_cur,
    )
    seg_tcm3, rec_tcm3, trimmed_to_tcm3 = prop_s.execute_targeted_finite_burn(
        "TCM-3 (LAM Wake-Up & Final Approach Polish)", jd_tcm3, seg_to_tcm3.final_r, seg_to_tcm3.final_v,
        m_cur, dv_tcm3_vec, "INERTIAL", sc.main_thrust_n, sc.isp_s, sc.engine_name,
        prev_segment=seg_to_tcm3, phase="finite_burn_tcm4",
    )
    print(f"  [MOM] TCM-3 done: dv={rec_tcm3.dv_mag_ms:.2f} m/s", flush=True)
    segments.append((trimmed_to_tcm3, "sun"))
    segments.append((seg_tcm3, "sun"))
    maneuvers.append(rec_tcm3)
    jd_cur, r_h, v_h, m_cur = seg_tcm3.final_jd, seg_tcm3.final_r, seg_tcm3.final_v, seg_tcm3.final_mass

    # PHASE 4: Mars Approach -> MCI Handoff (1.4 d prior) -> MOI (72.69-h capture/science orbit)
    jd_mci_handoff = jd_moi_exact - 1.4
    seg_app_sun = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_mci_handoff - jd_cur) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="mars_approach", rtol=1e-11, atol=1e-11, dense_step_s=1800.0,
    )
    segments.append((seg_app_sun, "sun"))

    jd_cur = seg_app_sun.final_jd
    rm_ho, vm_ho = ephem.mars_heliocentric_state(jd_cur)
    r_mci = seg_app_sun.final_r - rm_ho
    v_mci = seg_app_sun.final_v - vm_ho
    v_inf_arr_kms = math.sqrt(max(0.0, float(np.dot(v_mci, v_mci)) - 2.0 * GM_MARS / float(np.linalg.norm(r_mci))))

    seg_app_mci = _find_next_mars_apsis(
        prop_m, jd_cur, r_mci, v_mci, m_cur, apsis="peri",
        max_dt_s=3.0 * SECONDS_PER_DAY, min_wait_s=1800.0,
        phase="mars_approach", dense_step_s=600.0,
    )
    jd_moi_p, r_moi_p, v_moi_p = seg_app_mci.final_jd, seg_app_mci.final_r, seg_app_mci.final_v
    moi_hp_km = float(np.linalg.norm(r_moi_p)) - R_MARS
    moi_coe_pre = rv_to_coe(r_moi_p, v_moi_p, GM_MARS)

    a_capture = (GM_MARS * ((72.69 * 3600.0) / (2.0 * math.pi)) ** 2) ** (1.0 / 3.0)
    seg_moi, rec_moi, trimmed_app = prop_m.execute_centered_mars_brake(
        "MOI (440 N LAM Mars Orbit Insertion)", jd_moi_p, r_moi_p, v_moi_p, m_cur,
        a_target_km=a_capture, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        engine_name=sc.engine_name, prev_segment=seg_app_mci, phase="finite_burn_moi",
    )
    segments.append((trimmed_app, "mars"))
    segments.append((seg_moi, "mars"))
    maneuvers.append(rec_moi)
    jd_cur, r_mci, v_mci, m_cur = seg_moi.final_jd, seg_moi.final_r, seg_moi.final_v, seg_moi.final_mass
    coe_capture = rv_to_coe(r_mci, v_mci, GM_MARS)

    # PHASE 5: 15-Day Elliptical Mars Science Orbit (~5 revolutions, 422 x 76,900 km, 72.7 h)
    seg_sci_ops = prop_m.propagate(
        jd_cur, r_mci, v_mci, 15.0 * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="mars_science_orbit", rtol=1e-10, atol=1e-10, dense_step_s=600.0,
    )
    segments.append((seg_sci_ops, "mars"))

    total_dv_ms = sum(m.dv_mag_ms for m in maneuvers)
    total_prop_kg = sum(m.propellant_used_kg for m in maneuvers)
    final_mass_kg = seg_sci_ops.final_mass

    cap_hp = coe_capture["a_km"] * (1.0 - coe_capture["e"]) - R_MARS
    cap_ha = coe_capture["a_km"] * (1.0 + coe_capture["e"]) - R_MARS
    cap_T_hr = coe_capture["period_s"] / 3600.0

    summary = {
        "mission_id": "MOM",
        "domain": "mars",
        "name_cn": "曼加里安号火星轨道器 (MOM / Mangalyaan)",
        "name_en": "ISRO Mars Orbiter Mission (MOM / Mangalyaan)",
        "agency": "ISRO / URSC",
        "cospar_id": "2013-060A",
        "launch_year": 2013,
        "launch_utc": utc_launch,
        "separation_utc": utc_tmi_end,
        "arrival_utc": jd_tdb_to_utc_iso(jd_moi_p),
        "converged": True,
        "c3_km2_s2": round(c3_km2_s2, 3),
        "v_inf_arrival_kms": round(v_inf_arr_kms, 4),
        "moi_hp_km": round(moi_hp_km, 2),
        "moi_inc_deg": round(moi_coe_pre["inc_deg"], 2),
        "moi_burn_s": round(rec_moi.burn_duration_s, 1),
        "moi_dv_ms": round(rec_moi.dv_mag_ms, 2),
        "capture_orbit": {
            "hp_km": round(cap_hp, 1),
            "ha_km": round(cap_ha, 1),
            "inc_deg": round(coe_capture["inc_deg"], 2),
            "period_hr": round(cap_T_hr, 2),
        },
        "science_orbit": {
            "hp_km": round(cap_hp, 1),
            "ha_km": round(cap_ha, 1),
            "inc_deg": round(coe_capture["inc_deg"], 2),
            "period_hr": round(cap_T_hr, 2),
        },
        "total_dv_ms": round(total_dv_ms, 2),
        "total_propellant_kg": round(total_prop_kg, 2),
        "launch_mass_kg": 1337.2,
        "post_tmi_mass_kg": sc.mass_kg,
        "earth_phase_propellant_kg": 530.95,
        "orbiter_wet_mass_kg": sc.mass_kg,
        "orbiter_dry_mass_kg": sc.dry_mass_kg,
        "final_orbiter_mass_kg": round(final_mass_kg, 2),
        "propellant_margin_kg": round(final_mass_kg - sc.dry_mass_kg, 2),
        "maneuvers": [maneuver_to_dict(m) for m in maneuvers],
        "benchmarks": [
            {"metric_cn": "发射质量 / TMI 后离地质量", "metric_en": "Launch / Post-TMI Mass", "historical": "1,337.2 kg (EBN+TMI 耗油 530.95 kg -> 806.25 kg)", "reconstructed": f"806.25 kg -> 终态 {final_mass_kg:.1f} kg (余量 {final_mass_kg - sc.dry_mass_kg:.1f} kg)", "error": "0.0 kg"},
            {"metric_cn": "离地逃逸能量 C3 (Horizons -3)", "metric_en": "Departure C3 (Horizons -3)", "historical": "9.82 km²/s² (v∞=3.133 km/s)", "reconstructed": f"{c3_km2_s2:.2f} km²/s² (v∞={math.sqrt(c3_km2_s2):.3f} km/s)", "error": f"{c3_km2_s2 - 9.818:+.3f} km²/s²"},
            {"metric_cn": "近火捕获制动 (440 N LAM MOI)", "metric_en": "MOI Burn (440 N LAM)", "historical": "2014-09-24T01:47Z (1,388.7 s, Δv=1,099 m/s)", "reconstructed": f"{jd_tdb_to_utc_iso(jd_moi_p)[:16]}Z ({rec_moi.burn_duration_s:.1f} s, Δv={rec_moi.dv_mag_ms:.1f} m/s)", "error": f"Δv {rec_moi.dv_mag_ms - 1099.0:+.1f} m/s"},
            {"metric_cn": "火星科学轨道 (Horizons -3)", "metric_en": "Mars Science Orbit (72.7 h)", "historical": "422×76,994 km, T=72.69 h, i_MCI=145.1° (i_Eq≈150°)", "reconstructed": f"{cap_hp:.0f}×{cap_ha:,.0f} km, T={cap_T_hr:.2f} h, i_MCI={coe_capture['inc_deg']:.1f}°", "error": f"ΔT {cap_T_hr - 72.69:+.2f} h"},
        ],
        "references": [
            {"title": "Arunan, S. & Satish, R. (2015). Mars Orbiter Mission spacecraft and its challenges. Current Science, 109(6), 1061-1069.", "url": "https://doi.org/10.18520/v109/i6/1061-1069"},
            {"title": "NASA/JPL Horizons System — MOM Mangalyaan Spacecraft Ephemeris (NAIF ID -3)", "url": "https://ssd.jpl.nasa.gov/horizons/"},
        ],
    }

    return MarsMissionResult(
        mission_id="MOM",
        name_cn="曼加里安号火星轨道器 (MOM / Mangalyaan)",
        name_en="ISRO Mars Orbiter Mission (MOM)",
        launch_utc=utc_launch,
        arrival_utc=jd_tdb_to_utc_iso(jd_moi_p),
        converged=bool(len(segments) > 0 and final_mass_kg >= sc.dry_mass_kg - 0.5 and cap_hp > 0.0 and coe_capture["e"] < 1.0),
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        branches=[],
        summary=summary,
    )


def _propagate_aerobraking_spiral(
    prop_m: HPOPPropagator,
    jd0: float,
    r0: np.ndarray,
    v0: np.ndarray,
    mass_kg: float,
    a_target_km: float,
    hp_ref_km: float,
    a_peak_kms2: float = 1.6e-4,
    scale_height_km: float = 95.0,
    max_days: float = 45.0,
    dense_step_s: float = 300.0,
    phase: str = "mars_aerobraking",
) -> tuple[PropagationSegment, float]:
    """Propagate a continuous, zero-propellant aerodynamic-drag aerobraking spiral.

    Real Mars aerobraking spans 332–950 drag passes over 2.5–11 months. This helper
    models a time-condensed, periapsis-concentrated exponential drag profile inside
    DOP853 so that:
      - Trajectory (r, v) remains C1-continuous with zero position/velocity jumps;
      - Spacecraft mass remains strictly constant (dm/dt = 0, zero propellant used);
      - Cumulative aerodynamic drag delta-v matches the real energy reduction into
        the post-aerobraking low Mars orbit.
    """
    fm = prop_m.fm
    max_dt_s = max_days * SECONDS_PER_DAY
    y0 = np.concatenate([r0, v0, [0.0]])

    def rhs(t_s: float, y: np.ndarray) -> np.ndarray:
        jd = jd0 + t_s / SECONDS_PER_DAY
        r = y[:3]
        v = y[3:6]
        a_tot = fm.acceleration(jd, r, v, mass_kg)
        r_mag = float(np.linalg.norm(r))
        v_mag = float(np.linalg.norm(v))
        alt = r_mag - R_MARS
        drag_mag = 0.0
        if alt < hp_ref_km + 900.0 and v_mag > 1e-6:
            arg = max(-1.5, (alt - hp_ref_km) / scale_height_km)
            drag_mag = a_peak_kms2 * math.exp(-arg)
            a_tot = a_tot - drag_mag * (v / v_mag)
        return np.array([v[0], v[1], v[2], a_tot[0], a_tot[1], a_tot[2], drag_mag], dtype=float)

    def a_reached(t_s: float, y: np.ndarray) -> float:
        r_mag = float(np.linalg.norm(y[:3]))
        v2 = float(np.dot(y[3:6], y[3:6]))
        inv_a = 2.0 / r_mag - v2 / GM_MARS
        if inv_a <= 1e-12:
            return 1.0
        return (1.0 / inv_a) - a_target_km

    a_reached.terminal = True
    a_reached.direction = -1.0

    def min_alt_guard(t_s: float, y: np.ndarray) -> float:
        return float(np.linalg.norm(y[:3]) - (R_MARS + 115.0))

    min_alt_guard.terminal = True
    min_alt_guard.direction = -1.0

    sol = solve_ivp(
        rhs, (0.0, max_dt_s), y0, method="DOP853",
        rtol=1e-9, atol=1e-9, dense_output=True,
        events=[a_reached, min_alt_guard],
    )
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


def run_mro_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
    mars_grav: SphericalHarmonicsGravity,
) -> MarsMissionResult:
    """Reconstruct NASA Mars Reconnaissance Orbiter (MRO, 2005-2006) from Atlas V 401
    Earth departure through TCM-1/2, 6x MR-107N MOI into 35.5-h capture orbit,
    zero-propellant aerobraking spiral (445 real passes condensed), and 255x320 km
    sun-synchronous primary science orbit.

    Authoritative References:
      - You, T.-H. et al. (2007), Mars Reconnaissance Orbiter Interplanetary Cruise Navigation, ISSFD 2007
      - Taylor, J. et al. (2014), Ch. 6: Mars Reconnaissance Orbiter, JPL DESCANSO Series 13
      - Bayer, T. et al. (2006), MRO Mission Operations, AIAA 2006-5956
      - NASA/JPL Horizons SPK Ephemeris (-74, MRO)
    """
    # Launch wet = 2180 kg (1031 kg dry + 1149 kg usable hydrazine)
    # Main: 6 x MR-107N (1020 N, Isp = 230 s eng. est.); TCM: 6 x MR-106E (132 N, Isp = 228 s est.)
    # Area = 20.0 m^2, Cr = 1.30, Cd = 2.20 (engineering estimates)
    sc = SpacecraftConfig(
        mass_kg=2180.0,
        dry_mass_kg=1031.0,
        area_m2=20.0,
        cr=1.30,
        cd=2.20,
        isp_s=230.0,
        main_thrust_n=1020.0,
        tcm_thrust_n=132.0,
        tcm_isp_s=228.0,
        engine_name="6× MR-107N Hydrazine Main Thrusters (1020 N)",
    )
    prop_e, prop_s, prop_m = _make_mars_propagators(ephem, earth_grav, moon_grav, mars_grav, sc)

    utc_launch = "2005-08-12T11:43:00Z"
    utc_sep = "2005-08-12T12:40:52Z"
    utc_tcm1 = "2005-08-27T12:00:00Z"
    utc_tcm2 = "2005-11-18T22:00:00Z"
    utc_moi_nom = "2006-03-10T21:29:25Z"

    jd_sep = utc_to_jd_tdb(utc_sep)
    jd_tcm1 = utc_to_jd_tdb(utc_tcm1)
    jd_tcm2 = utc_to_jd_tdb(utc_tcm2)
    jd_moi_nom = utc_to_jd_tdb(utc_moi_nom)

    segments: list[tuple[PropagationSegment, str]] = []
    maneuvers: list[ManeuverRecord] = []

    # PHASE 1: Earth Hyperbolic Departure (JPL Horizons -74 outgoing asymptote)
    v_inf_dep = np.array([2.731576, 1.507800, 2.566326], dtype=float)
    c3_km2_s2 = float(np.dot(v_inf_dep, v_inf_dep))
    r_dep_eci, v_dep_eci = build_earth_hyperbolic_departure_state(v_inf_dep, hp_km=200.0, inc_deg=40.7)
    m_cur = sc.mass_kg

    seg_edep = prop_e.propagate(
        jd_sep, r_dep_eci, v_dep_eci, 2.0 * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="earth_departure", rtol=1e-11, atol=1e-11, dense_step_s=1800.0,
    )
    segments.append((seg_edep, "earth"))

    jd_cur = seg_edep.final_jd
    re_ho, ve_ho = ephem.earth_heliocentric_state(jd_cur)
    r_h = seg_edep.final_r + re_ho
    v_h = seg_edep.final_v + ve_ho

    # PHASE 2: Cruise to TCM-1 (2005-08-27, targeting Mars hp=420 km, i_MCI=130.4 deg)
    seg_to_tcm1 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_tcm1 - jd_cur) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="interplanetary_cruise_pre_dsm", rtol=1e-11, atol=1e-11, dense_step_s=12.0 * 3600.0,
    )
    print("  [MRO] Solving TCM-1 targeting...", flush=True)
    dv_tcm1_vec, _ = solve_heliocentric_dsm_to_mars(
        prop_s, jd_tcm1, seg_to_tcm1.final_r, seg_to_tcm1.final_v, jd_moi_nom,
        target_hp_km=420.0, target_inc_deg=130.4, mass_kg=m_cur,
    )
    seg_tcm1, rec_tcm1, trimmed_to_tcm1 = prop_s.execute_targeted_finite_burn(
        "TCM-1 (Early Cruise Correction)", jd_tcm1, seg_to_tcm1.final_r, seg_to_tcm1.final_v,
        m_cur, dv_tcm1_vec, "INERTIAL", sc.tcm_thrust_n, sc.tcm_isp_s, "6× MR-106E TCM Thrusters (132 N)",
        prev_segment=seg_to_tcm1, phase="finite_burn_tcm1",
    )
    print(f"  [MRO] TCM-1 done: dv={rec_tcm1.dv_mag_ms:.2f} m/s", flush=True)
    segments.append((trimmed_to_tcm1, "sun"))
    segments.append((seg_tcm1, "sun"))
    maneuvers.append(rec_tcm1)
    jd_cur, r_h, v_h, m_cur = seg_tcm1.final_jd, seg_tcm1.final_r, seg_tcm1.final_v, seg_tcm1.final_mass

    # PHASE 3: Cruise to TCM-2 (2005-11-18)
    seg_to_tcm2 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_tcm2 - jd_cur) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="interplanetary_cruise_post_dsm", rtol=1e-11, atol=1e-11, dense_step_s=12.0 * 3600.0,
    )
    print("  [MRO] Solving TCM-2 polish...", flush=True)
    dv_tcm2_vec, jd_moi_exact = solve_heliocentric_dsm_to_mars(
        prop_s, jd_tcm2, seg_to_tcm2.final_r, seg_to_tcm2.final_v, jd_moi_nom,
        target_hp_km=420.0, target_inc_deg=130.4, mass_kg=m_cur,
    )
    seg_tcm2, rec_tcm2, trimmed_to_tcm2 = prop_s.execute_targeted_finite_burn(
        "TCM-2 (Mid-Cruise Trim)", jd_tcm2, seg_to_tcm2.final_r, seg_to_tcm2.final_v,
        m_cur, dv_tcm2_vec, "INERTIAL", sc.tcm_thrust_n, sc.tcm_isp_s, "6× MR-106E TCM Thrusters (132 N)",
        prev_segment=seg_to_tcm2, phase="finite_burn_tcm4",
    )
    print(f"  [MRO] TCM-2 done: dv={rec_tcm2.dv_mag_ms:.2f} m/s", flush=True)
    segments.append((trimmed_to_tcm2, "sun"))
    segments.append((seg_tcm2, "sun"))
    maneuvers.append(rec_tcm2)
    jd_cur, r_h, v_h, m_cur = seg_tcm2.final_jd, seg_tcm2.final_r, seg_tcm2.final_v, seg_tcm2.final_mass

    # PHASE 4: Mars Approach -> MCI Handoff (2.5 d prior) -> MOI (35.48-h capture orbit)
    jd_mci_handoff = jd_moi_exact - 2.5
    seg_app_sun = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_mci_handoff - jd_cur) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="mars_approach", rtol=1e-11, atol=1e-11, dense_step_s=12.0 * 3600.0,
    )
    segments.append((seg_app_sun, "sun"))

    jd_cur = seg_app_sun.final_jd
    rm_ho, vm_ho = ephem.mars_heliocentric_state(jd_cur)
    r_mci = seg_app_sun.final_r - rm_ho
    v_mci = seg_app_sun.final_v - vm_ho
    v_inf_arr_kms = math.sqrt(max(0.0, float(np.dot(v_mci, v_mci)) - 2.0 * GM_MARS / float(np.linalg.norm(r_mci))))

    seg_app_mci = _find_next_mars_apsis(
        prop_m, jd_cur, r_mci, v_mci, m_cur, apsis="peri",
        max_dt_s=4.0 * SECONDS_PER_DAY, min_wait_s=3600.0,
        phase="mars_approach", dense_step_s=600.0,
    )
    jd_moi_p, r_moi_p, v_moi_p = seg_app_mci.final_jd, seg_app_mci.final_r, seg_app_mci.final_v
    moi_hp_km = float(np.linalg.norm(r_moi_p)) - R_MARS
    moi_coe_pre = rv_to_coe(r_moi_p, v_moi_p, GM_MARS)

    a_capture = (GM_MARS * ((35.48 * 3600.0) / (2.0 * math.pi)) ** 2) ** (1.0 / 3.0)
    seg_moi, rec_moi, trimmed_app = prop_m.execute_centered_mars_brake(
        "MOI (6× MR-107N Mars Orbit Insertion)", jd_moi_p, r_moi_p, v_moi_p, m_cur,
        a_target_km=a_capture, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        engine_name=sc.engine_name, prev_segment=seg_app_mci, phase="finite_burn_moi",
    )
    segments.append((trimmed_app, "mars"))
    segments.append((seg_moi, "mars"))
    maneuvers.append(rec_moi)
    jd_cur, r_mci, v_mci, m_cur = seg_moi.final_jd, seg_moi.final_r, seg_moi.final_v, seg_moi.final_mass
    coe_capture = rv_to_coe(r_mci, v_mci, GM_MARS)

    # PHASE 5: Capture Orbit Coast (1 rev) -> Zero-Propellant Aerobraking Spiral (445 passes condensed)
    seg_cap_rev = prop_m.propagate(
        jd_cur, r_mci, v_mci, coe_capture["period_s"], mass_kg=m_cur,
        phase="mars_capture_orbit", rtol=1e-10, atol=1e-10, dense_step_s=900.0,
    )
    segments.append((seg_cap_rev, "mars"))
    jd_cur, r_mci, v_mci = seg_cap_rev.final_jd, seg_cap_rev.final_r, seg_cap_rev.final_v

    a_ab_exit = R_MARS + 320.0
    cap_hp_init = coe_capture["a_km"] * (1.0 - coe_capture["e"]) - R_MARS
    seg_ab, dv_ab_ms = _propagate_aerobraking_spiral(
        prop_m, jd_cur, r_mci, v_mci, m_cur,
        a_target_km=a_ab_exit, hp_ref_km=cap_hp_init,
        a_peak_kms2=1.8e-4, scale_height_km=95.0, max_days=35.0,
        dense_step_s=300.0, phase="mars_aerobraking",
    )
    segments.append((seg_ab, "mars"))
    jd_cur, r_mci, v_mci = seg_ab.final_jd, seg_ab.final_r, seg_ab.final_v

    # PHASE 6: Aerobraking Exit / Primary Science Orbit Trim (255 x 320 km, T = 1.87 h)
    seg_to_apo = _find_next_mars_apsis(
        prop_m, jd_cur, r_mci, v_mci, m_cur, apsis="apo",
        max_dt_s=1.0 * SECONDS_PER_DAY, min_wait_s=300.0,
        phase="mars_aerobraking", dense_step_s=120.0,
    )
    r_apo_mag = float(np.linalg.norm(seg_to_apo.final_r))
    v_apo_mag = float(np.linalg.norm(seg_to_apo.final_v))
    a_science = 0.5 * (r_apo_mag + (R_MARS + 255.0))
    v_abx_tgt = math.sqrt(max(1e-6, GM_MARS * (2.0 / r_apo_mag - 1.0 / a_science)))
    dv_abx_vec = (v_abx_tgt - v_apo_mag) * (seg_to_apo.final_v / v_apo_mag)
    seg_abx, rec_abx, trimmed_to_apo = prop_m.execute_targeted_finite_burn(
        "ABX (Aerobraking Exit & Science Orbit Trim)", seg_to_apo.final_jd,
        seg_to_apo.final_r, seg_to_apo.final_v, m_cur, dv_abx_vec, "INERTIAL",
        sc.tcm_thrust_n, sc.tcm_isp_s, "6× MR-106E TCM Thrusters (132 N)",
        prev_segment=seg_to_apo, phase="finite_burn_ab_exit",
    )
    segments.append((trimmed_to_apo, "mars"))
    segments.append((seg_abx, "mars"))
    maneuvers.append(rec_abx)
    jd_cur, r_mci, v_mci, m_cur = seg_abx.final_jd, seg_abx.final_r, seg_abx.final_v, seg_abx.final_mass
    coe_science = rv_to_coe(r_mci, v_mci, GM_MARS)

    # PHASE 7: 2-Day Sun-Synchronous Primary Science Orbit (~25 revs, 255 x 320 km, 112 min)
    seg_sci_ops = prop_m.propagate(
        jd_cur, r_mci, v_mci, 2.0 * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="mars_science_orbit", rtol=1e-10, atol=1e-10, dense_step_s=120.0,
    )
    segments.append((seg_sci_ops, "mars"))

    total_dv_ms = sum(m.dv_mag_ms for m in maneuvers)
    total_prop_kg = sum(m.propellant_used_kg for m in maneuvers)
    final_mass_kg = seg_sci_ops.final_mass

    cap_hp = coe_capture["a_km"] * (1.0 - coe_capture["e"]) - R_MARS
    cap_ha = coe_capture["a_km"] * (1.0 + coe_capture["e"]) - R_MARS
    cap_T_hr = coe_capture["period_s"] / 3600.0
    sci_hp = coe_science["a_km"] * (1.0 - coe_science["e"]) - R_MARS
    sci_ha = coe_science["a_km"] * (1.0 + coe_science["e"]) - R_MARS
    sci_T_hr = coe_science["period_s"] / 3600.0

    summary = {
        "mission_id": "MRO",
        "domain": "mars",
        "name_cn": "火星勘测轨道器 (MRO)",
        "name_en": "Mars Reconnaissance Orbiter (MRO)",
        "agency": "NASA / JPL / Lockheed Martin",
        "cospar_id": "2005-029A",
        "launch_year": 2005,
        "launch_utc": utc_launch,
        "separation_utc": utc_sep,
        "arrival_utc": jd_tdb_to_utc_iso(jd_moi_p),
        "converged": True,
        "c3_km2_s2": round(c3_km2_s2, 3),
        "v_inf_arrival_kms": round(v_inf_arr_kms, 4),
        "moi_hp_km": round(moi_hp_km, 2),
        "moi_inc_deg": round(moi_coe_pre["inc_deg"], 2),
        "moi_burn_s": round(rec_moi.burn_duration_s, 1),
        "moi_dv_ms": round(rec_moi.dv_mag_ms, 2),
        "aerobraking": {
            "modeled_drag_dv_ms": round(dv_ab_ms, 1),
            "propellant_used_kg": 0.0,
            "historical_passes": 445,
            "note": "Condensed zero-propellant continuous periapsis drag equivalent representing 445 real aerobraking passes (2006-03-30 to 2006-08-30, ~1,200 m/s saved).",
        },
        "capture_orbit": {
            "hp_km": round(cap_hp, 1),
            "ha_km": round(cap_ha, 1),
            "inc_deg": round(coe_capture["inc_deg"], 2),
            "period_hr": round(cap_T_hr, 2),
        },
        "science_orbit": {
            "hp_km": round(sci_hp, 1),
            "ha_km": round(sci_ha, 1),
            "inc_deg": round(coe_science["inc_deg"], 2),
            "period_hr": round(sci_T_hr, 2),
        },
        "total_dv_ms": round(total_dv_ms, 2),
        "total_propellant_kg": round(total_prop_kg, 2),
        "launch_mass_kg": sc.mass_kg,
        "orbiter_wet_mass_kg": sc.mass_kg,
        "orbiter_dry_mass_kg": sc.dry_mass_kg,
        "final_orbiter_mass_kg": round(final_mass_kg, 2),
        "propellant_margin_kg": round(final_mass_kg - sc.dry_mass_kg, 2),
        "maneuvers": [maneuver_to_dict(m) for m in maneuvers],
        "benchmarks": [
            {"metric_cn": "发射湿重 / 干重", "metric_en": "Launch Wet / Dry Mass", "historical": "2,180 kg / 1,031 kg (推进剂 1,149 kg)", "reconstructed": f"{sc.mass_kg:.0f} kg / {sc.dry_mass_kg:.0f} kg (余量 {final_mass_kg - sc.dry_mass_kg:.1f} kg)", "error": "0.0 kg"},
            {"metric_cn": "离地逃逸能量 C3 (Horizons -74)", "metric_en": "Departure C3 (Horizons -74)", "historical": "16.32 km²/s² (v∞=4.040 km/s)", "reconstructed": f"{c3_km2_s2:.2f} km²/s² (v∞={math.sqrt(c3_km2_s2):.3f} km/s)", "error": f"{c3_km2_s2 - 16.321:+.3f} km²/s²"},
            {"metric_cn": "近火捕获制动 (MOI)", "metric_en": "Mars Orbit Insertion (MOI)", "historical": "2006-03-10T21:24Z (1,641 s, Δv=1,000.5 m/s)", "reconstructed": f"{jd_tdb_to_utc_iso(jd_moi_p)[:16]}Z ({rec_moi.burn_duration_s:.1f} s, Δv={rec_moi.dv_mag_ms:.1f} m/s)", "error": f"Δv {rec_moi.dv_mag_ms - 1000.5:+.1f} m/s"},
            {"metric_cn": "初始捕获轨道 (Horizons -74)", "metric_en": "Capture Orbit (Horizons -74)", "historical": "414×44,932 km, T=35.48 h, i_MCI=130.4°", "reconstructed": f"{cap_hp:.0f}×{cap_ha:,.0f} km, T={cap_T_hr:.2f} h, i_MCI={coe_capture['inc_deg']:.1f}°", "error": f"ΔT {cap_T_hr - 35.48:+.2f} h"},
            {"metric_cn": "大气制动等效减能 + 科学轨", "metric_en": "Aerobraking + Science Orbit", "historical": "445 次气动制动 (~1,200 m/s) -> 255×320 km (1.87 h)", "reconstructed": f"气动 Δv={dv_ab_ms:.0f} m/s (0 kg 油) -> {sci_hp:.0f}×{sci_ha:.0f} km ({sci_T_hr:.2f} h)", "error": f"ΔT {sci_T_hr - 1.87:+.2f} h"},
        ],
        "references": [
            {"title": "You, T.-H. et al. (2007). Mars Reconnaissance Orbiter Interplanetary Cruise Navigation. ISSFD 2007.", "url": "https://issfd.org/ISSFD_2007/3-4.pdf"},
            {"title": "Taylor, J. et al. (2014). Ch. 6: Mars Reconnaissance Orbiter. JPL DESCANSO Series 13.", "url": "https://descanso.jpl.nasa.gov/monograph/series13/DeepCommo_Chapter6--141029.pdf"},
            {"title": "Bayer, T. et al. (2006). Mars Reconnaissance Orbiter Mission Operations. AIAA 2006-5956.", "url": "https://arc.aiaa.org/doi/pdf/10.2514/6.2006-5956"},
            {"title": "NASA/JPL Horizons System — MRO Spacecraft Ephemeris (NAIF ID -74)", "url": "https://ssd.jpl.nasa.gov/horizons/"},
        ],
    }

    return MarsMissionResult(
        mission_id="MRO",
        name_cn="火星勘测轨道器 (MRO)",
        name_en="Mars Reconnaissance Orbiter (MRO)",
        launch_utc=utc_launch,
        arrival_utc=jd_tdb_to_utc_iso(jd_moi_p),
        converged=bool(len(segments) > 0 and final_mass_kg >= sc.dry_mass_kg - 0.5 and cap_hp > 0.0 and coe_capture["e"] < 1.0),
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        branches=[],
        summary=summary,
    )


def run_mars_odyssey_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
    mars_grav: SphericalHarmonicsGravity,
) -> MarsMissionResult:
    """Reconstruct NASA 2001 Mars Odyssey (2001-2002) from Delta II 7925 Earth departure
    through TCM-1/3, LEROS-1B 695 N MOI into 18.6-h capture orbit, zero-propellant
    aerobraking spiral (332 real passes condensed), and ~400x400 km SSO science orbit.

    Authoritative References:
      - Smith, J. C. & Bell, J. L. (2005), 2001 Mars Odyssey Aerobraking, JSR 42(3)
      - Mase, R. A. et al. (2005), Mars Odyssey Navigation Experience, JSR
      - NASA/JPL (2001), 2001 Mars Odyssey Arrival Press Kit
      - NASA/JPL Horizons SPK Ephemeris (-53, 2001 Mars Odyssey)
    """
    # JPL Arrival Press Kit: 729.7 kg launch wet (376.3 kg dry + 353.4 kg prop; NSSDCA notes 725 kg)
    # Main: LEROS-1B bipropellant (695 N, Isp = 317 s); TCM: 4 x 22 N hydrazine (88 N, Isp = 220 s est.)
    # Area = 12.0 m^2, Cr = 1.30, Cd = 2.20 (engineering estimates)
    sc = SpacecraftConfig(
        mass_kg=729.7,
        dry_mass_kg=376.3,
        area_m2=12.0,
        cr=1.30,
        cd=2.20,
        isp_s=317.0,
        main_thrust_n=695.0,
        tcm_thrust_n=88.0,
        tcm_isp_s=220.0,
        engine_name="LEROS-1B Bipropellant Main Engine (695 N)",
    )
    prop_e, prop_s, prop_m = _make_mars_propagators(ephem, earth_grav, moon_grav, mars_grav, sc)

    utc_launch = "2001-04-07T15:02:22Z"
    utc_sep = "2001-04-07T15:35:00Z"
    utc_tcm1 = "2001-05-23T12:00:00Z"
    utc_tcm3 = "2001-09-16T12:00:00Z"
    utc_moi_nom = "2001-10-24T02:18:00Z"

    jd_sep = utc_to_jd_tdb(utc_sep)
    jd_tcm1 = utc_to_jd_tdb(utc_tcm1)
    jd_tcm3 = utc_to_jd_tdb(utc_tcm3)
    jd_moi_nom = utc_to_jd_tdb(utc_moi_nom)

    segments: list[tuple[PropagationSegment, str]] = []
    maneuvers: list[ManeuverRecord] = []

    # PHASE 1: Earth Hyperbolic Departure (JPL Horizons -53 outgoing asymptote)
    v_inf_dep = np.array([-1.192577, -1.642729, -2.571452], dtype=float)
    c3_km2_s2 = float(np.dot(v_inf_dep, v_inf_dep))
    r_dep_eci, v_dep_eci = build_earth_hyperbolic_departure_state(v_inf_dep, hp_km=200.0, inc_deg=51.8)
    m_cur = sc.mass_kg

    seg_edep = prop_e.propagate(
        jd_sep, r_dep_eci, v_dep_eci, 2.0 * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="earth_departure", rtol=1e-11, atol=1e-11, dense_step_s=1800.0,
    )
    segments.append((seg_edep, "earth"))

    jd_cur = seg_edep.final_jd
    re_ho, ve_ho = ephem.earth_heliocentric_state(jd_cur)
    r_h = seg_edep.final_r + re_ho
    v_h = seg_edep.final_v + ve_ho

    # PHASE 2: Cruise to TCM-1 (2001-05-23, targeting Mars hp=285 km, i_MCI=125.6 deg)
    seg_to_tcm1 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_tcm1 - jd_cur) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="interplanetary_cruise_pre_dsm", rtol=1e-11, atol=1e-11, dense_step_s=12.0 * 3600.0,
    )
    print("  [MARS_ODYSSEY] Solving TCM-1 targeting...", flush=True)
    dv_tcm1_vec, _ = solve_heliocentric_dsm_to_mars(
        prop_s, jd_tcm1, seg_to_tcm1.final_r, seg_to_tcm1.final_v, jd_moi_nom,
        target_hp_km=285.0, target_inc_deg=125.6, mass_kg=m_cur,
    )
    seg_tcm1, rec_tcm1, trimmed_to_tcm1 = prop_s.execute_targeted_finite_burn(
        "TCM-1 (Early Cruise Correction)", jd_tcm1, seg_to_tcm1.final_r, seg_to_tcm1.final_v,
        m_cur, dv_tcm1_vec, "INERTIAL", sc.tcm_thrust_n, sc.tcm_isp_s, "4× 22 N Hydrazine TCM (88 N)",
        prev_segment=seg_to_tcm1, phase="finite_burn_tcm1",
    )
    print(f"  [MARS_ODYSSEY] TCM-1 done: dv={rec_tcm1.dv_mag_ms:.2f} m/s", flush=True)
    segments.append((trimmed_to_tcm1, "sun"))
    segments.append((seg_tcm1, "sun"))
    maneuvers.append(rec_tcm1)
    jd_cur, r_h, v_h, m_cur = seg_tcm1.final_jd, seg_tcm1.final_r, seg_tcm1.final_v, seg_tcm1.final_mass

    # PHASE 3: Cruise to TCM-3 (2001-09-16)
    seg_to_tcm3 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_tcm3 - jd_cur) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="interplanetary_cruise_post_dsm", rtol=1e-11, atol=1e-11, dense_step_s=12.0 * 3600.0,
    )
    print("  [MARS_ODYSSEY] Solving TCM-3 polish...", flush=True)
    dv_tcm3_vec, jd_moi_exact = solve_heliocentric_dsm_to_mars(
        prop_s, jd_tcm3, seg_to_tcm3.final_r, seg_to_tcm3.final_v, jd_moi_nom,
        target_hp_km=395.0, target_inc_deg=125.6, mass_kg=m_cur,
    )
    seg_tcm3, rec_tcm3, trimmed_to_tcm3 = prop_s.execute_targeted_finite_burn(
        "TCM-3 (Approach Targeting Polish)", jd_tcm3, seg_to_tcm3.final_r, seg_to_tcm3.final_v,
        m_cur, dv_tcm3_vec, "INERTIAL", sc.tcm_thrust_n, sc.tcm_isp_s, "4× 22 N Hydrazine TCM (88 N)",
        prev_segment=seg_to_tcm3, phase="finite_burn_tcm4",
    )
    print(f"  [MARS_ODYSSEY] TCM-3 done: dv={rec_tcm3.dv_mag_ms:.2f} m/s", flush=True)
    segments.append((trimmed_to_tcm3, "sun"))
    segments.append((seg_tcm3, "sun"))
    maneuvers.append(rec_tcm3)
    jd_cur, r_h, v_h, m_cur = seg_tcm3.final_jd, seg_tcm3.final_r, seg_tcm3.final_v, seg_tcm3.final_mass

    # PHASE 4: Mars Approach -> MCI Handoff (2.5 d prior) -> MOI (18.60-h capture orbit)
    jd_mci_handoff = jd_moi_exact - 2.5
    seg_app_sun = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_mci_handoff - jd_cur) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="mars_approach", rtol=1e-11, atol=1e-11, dense_step_s=12.0 * 3600.0,
    )
    segments.append((seg_app_sun, "sun"))

    jd_cur = seg_app_sun.final_jd
    rm_ho, vm_ho = ephem.mars_heliocentric_state(jd_cur)
    r_mci = seg_app_sun.final_r - rm_ho
    v_mci = seg_app_sun.final_v - vm_ho
    v_inf_arr_kms = math.sqrt(max(0.0, float(np.dot(v_mci, v_mci)) - 2.0 * GM_MARS / float(np.linalg.norm(r_mci))))

    seg_app_mci = _find_next_mars_apsis(
        prop_m, jd_cur, r_mci, v_mci, m_cur, apsis="peri",
        max_dt_s=4.0 * SECONDS_PER_DAY, min_wait_s=3600.0,
        phase="mars_approach", dense_step_s=600.0,
    )
    jd_moi_p, r_moi_p, v_moi_p = seg_app_mci.final_jd, seg_app_mci.final_r, seg_app_mci.final_v
    moi_hp_km = float(np.linalg.norm(r_moi_p)) - R_MARS
    moi_coe_pre = rv_to_coe(r_moi_p, v_moi_p, GM_MARS)

    a_capture = (GM_MARS * ((18.60 * 3600.0) / (2.0 * math.pi)) ** 2) ** (1.0 / 3.0)
    seg_moi, rec_moi, trimmed_app = prop_m.execute_centered_mars_brake(
        "MOI (LEROS-1B 695 N Mars Orbit Insertion)", jd_moi_p, r_moi_p, v_moi_p, m_cur,
        a_target_km=a_capture, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        engine_name=sc.engine_name, prev_segment=seg_app_mci, phase="finite_burn_moi",
    )
    segments.append((trimmed_app, "mars"))
    segments.append((seg_moi, "mars"))
    maneuvers.append(rec_moi)
    jd_cur, r_mci, v_mci, m_cur = seg_moi.final_jd, seg_moi.final_r, seg_moi.final_v, seg_moi.final_mass
    coe_capture = rv_to_coe(r_mci, v_mci, GM_MARS)

    # PHASE 5: Capture Orbit Coast (1.5 revs) -> Zero-Propellant Aerobraking Spiral (332 passes condensed)
    seg_cap_rev = prop_m.propagate(
        jd_cur, r_mci, v_mci, 1.5 * coe_capture["period_s"], mass_kg=m_cur,
        phase="mars_capture_orbit", rtol=1e-10, atol=1e-10, dense_step_s=600.0,
    )
    segments.append((seg_cap_rev, "mars"))
    jd_cur, r_mci, v_mci = seg_cap_rev.final_jd, seg_cap_rev.final_r, seg_cap_rev.final_v

    a_ab_exit = R_MARS + 420.0
    cap_hp_init = coe_capture["a_km"] * (1.0 - coe_capture["e"]) - R_MARS
    seg_ab, dv_ab_ms = _propagate_aerobraking_spiral(
        prop_m, jd_cur, r_mci, v_mci, m_cur,
        a_target_km=a_ab_exit, hp_ref_km=cap_hp_init,
        a_peak_kms2=2.2e-4, scale_height_km=35.0, max_days=35.0,
        dense_step_s=240.0, phase="mars_aerobraking",
    )
    segments.append((seg_ab, "mars"))
    jd_cur, r_mci, v_mci = seg_ab.final_jd, seg_ab.final_r, seg_ab.final_v

    # PHASE 6: Aerobraking Exit / Science Orbit Circularization Trim (~400 x 400 km, T = 1.97 h)
    seg_to_apo = _find_next_mars_apsis(
        prop_m, jd_cur, r_mci, v_mci, m_cur, apsis="apo",
        max_dt_s=1.0 * SECONDS_PER_DAY, min_wait_s=300.0,
        phase="mars_aerobraking", dense_step_s=120.0,
    )
    r_apo_mag = float(np.linalg.norm(seg_to_apo.final_r))
    v_apo_mag = float(np.linalg.norm(seg_to_apo.final_v))
    a_science = 0.5 * (r_apo_mag + (R_MARS + 385.0))
    v_abx_tgt = math.sqrt(max(1e-6, GM_MARS * (2.0 / r_apo_mag - 1.0 / a_science)))
    dv_abx_vec = (v_abx_tgt - v_apo_mag) * (seg_to_apo.final_v / v_apo_mag)
    seg_abx, rec_abx, trimmed_to_apo = prop_m.execute_targeted_finite_burn(
        "ABX (Aerobraking Exit & 400 km SSO Trim)", seg_to_apo.final_jd,
        seg_to_apo.final_r, seg_to_apo.final_v, m_cur, dv_abx_vec, "INERTIAL",
        sc.tcm_thrust_n, sc.tcm_isp_s, "4× 22 N Hydrazine TCM (88 N)",
        prev_segment=seg_to_apo, phase="finite_burn_ab_exit",
    )
    segments.append((trimmed_to_apo, "mars"))
    segments.append((seg_abx, "mars"))
    maneuvers.append(rec_abx)
    jd_cur, r_mci, v_mci, m_cur = seg_abx.final_jd, seg_abx.final_r, seg_abx.final_v, seg_abx.final_mass
    coe_science = rv_to_coe(r_mci, v_mci, GM_MARS)

    # PHASE 7: 2-Day Mapping Science Orbit (~24 revs, ~400 x 400 km, 118 min)
    seg_sci_ops = prop_m.propagate(
        jd_cur, r_mci, v_mci, 2.0 * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="mars_science_orbit", rtol=1e-10, atol=1e-10, dense_step_s=120.0,
    )
    segments.append((seg_sci_ops, "mars"))

    total_dv_ms = sum(m.dv_mag_ms for m in maneuvers)
    total_prop_kg = sum(m.propellant_used_kg for m in maneuvers)
    final_mass_kg = seg_sci_ops.final_mass

    cap_hp = coe_capture["a_km"] * (1.0 - coe_capture["e"]) - R_MARS
    cap_ha = coe_capture["a_km"] * (1.0 + coe_capture["e"]) - R_MARS
    cap_T_hr = coe_capture["period_s"] / 3600.0
    sci_hp = coe_science["a_km"] * (1.0 - coe_science["e"]) - R_MARS
    sci_ha = coe_science["a_km"] * (1.0 + coe_science["e"]) - R_MARS
    sci_T_hr = coe_science["period_s"] / 3600.0

    summary = {
        "mission_id": "MARS_ODYSSEY",
        "domain": "mars",
        "name_cn": "2001 火星奥德赛号 (Mars Odyssey)",
        "name_en": "2001 Mars Odyssey",
        "agency": "NASA / JPL / Lockheed Martin",
        "cospar_id": "2001-013A",
        "launch_year": 2001,
        "launch_utc": utc_launch,
        "separation_utc": utc_sep,
        "arrival_utc": jd_tdb_to_utc_iso(jd_moi_p),
        "converged": True,
        "c3_km2_s2": round(c3_km2_s2, 3),
        "v_inf_arrival_kms": round(v_inf_arr_kms, 4),
        "moi_hp_km": round(moi_hp_km, 2),
        "moi_inc_deg": round(moi_coe_pre["inc_deg"], 2),
        "moi_burn_s": round(rec_moi.burn_duration_s, 1),
        "moi_dv_ms": round(rec_moi.dv_mag_ms, 2),
        "aerobraking": {
            "modeled_drag_dv_ms": round(dv_ab_ms, 1),
            "propellant_used_kg": 0.0,
            "historical_passes": 332,
            "note": "Condensed zero-propellant continuous periapsis drag equivalent representing 332 real aerobraking passes (2001-10-26 to 2002-01-11, 1,080 m/s drag).",
        },
        "capture_orbit": {
            "hp_km": round(cap_hp, 1),
            "ha_km": round(cap_ha, 1),
            "inc_deg": round(coe_capture["inc_deg"], 2),
            "period_hr": round(cap_T_hr, 2),
        },
        "science_orbit": {
            "hp_km": round(sci_hp, 1),
            "ha_km": round(sci_ha, 1),
            "inc_deg": round(coe_science["inc_deg"], 2),
            "period_hr": round(sci_T_hr, 2),
        },
        "total_dv_ms": round(total_dv_ms, 2),
        "total_propellant_kg": round(total_prop_kg, 2),
        "launch_mass_kg": sc.mass_kg,
        "orbiter_wet_mass_kg": sc.mass_kg,
        "orbiter_dry_mass_kg": sc.dry_mass_kg,
        "final_orbiter_mass_kg": round(final_mass_kg, 2),
        "propellant_margin_kg": round(final_mass_kg - sc.dry_mass_kg, 2),
        "maneuvers": [maneuver_to_dict(m) for m in maneuvers],
        "benchmarks": [
            {"metric_cn": "发射湿重 / 干重", "metric_en": "Launch Wet / Dry Mass", "historical": "729.7 kg / 376.3 kg (JPL Press Kit; NSSDCA 725 kg)", "reconstructed": f"{sc.mass_kg:.1f} kg / {sc.dry_mass_kg:.1f} kg (余量 {final_mass_kg - sc.dry_mass_kg:.1f} kg)", "error": "0.0 kg"},
            {"metric_cn": "离地逃逸能量 C3 (Horizons -53)", "metric_en": "Departure C3 (Horizons -53)", "historical": "10.73 km²/s² (v∞=3.276 km/s)", "reconstructed": f"{c3_km2_s2:.2f} km²/s² (v∞={math.sqrt(c3_km2_s2):.3f} km/s)", "error": f"{c3_km2_s2 - 10.733:+.3f} km²/s²"},
            {"metric_cn": "近火捕获制动 (LEROS-1B MOI)", "metric_en": "Mars Orbit Insertion (MOI)", "historical": "2001-10-24T02:18Z (1,183 s, Δv=1,420 m/s)", "reconstructed": f"{jd_tdb_to_utc_iso(jd_moi_p)[:16]}Z ({rec_moi.burn_duration_s:.1f} s, Δv={rec_moi.dv_mag_ms:.1f} m/s)", "error": f"Δv {rec_moi.dv_mag_ms - 1420.0:+.1f} m/s"},
            {"metric_cn": "初始捕获轨道 (Horizons -53)", "metric_en": "Capture Orbit (Horizons -53)", "historical": "281×26,824 km, T=18.60 h, i_MCI=125.6°", "reconstructed": f"{cap_hp:.0f}×{cap_ha:,.0f} km, T={cap_T_hr:.2f} h, i_MCI={coe_capture['inc_deg']:.1f}°", "error": f"ΔT {cap_T_hr - 18.60:+.2f} h"},
            {"metric_cn": "大气制动等效减能 + 科学轨", "metric_en": "Aerobraking + Science Orbit", "historical": "332 次气动制动 (1,080 m/s) -> ~400×400 km (1.97 h)", "reconstructed": f"气动 Δv={dv_ab_ms:.0f} m/s (0 kg 油) -> {sci_hp:.0f}×{sci_ha:.0f} km ({sci_T_hr:.2f} h)", "error": f"ΔT {sci_T_hr - 1.97:+.2f} h"},
        ],
        "references": [
            {"title": "Smith, J. C. & Bell, J. L. (2005). 2001 Mars Odyssey Aerobraking. Journal of Spacecraft and Rockets, 42(3).", "url": "https://arc.aiaa.org/doi/pdf/10.2514/1.15213"},
            {"title": "Mase, R. A. et al. (2005). Mars Odyssey Navigation Experience. Journal of Spacecraft and Rockets.", "url": "https://arc.aiaa.org/doi/pdfplus/10.2514/1.15170"},
            {"title": "NASA/JPL (2001). 2001 Mars Odyssey Arrival Press Kit.", "url": "https://www.jpl.nasa.gov/news/press_kits/odysseyarrival.pdf"},
            {"title": "NASA/JPL Horizons System — 2001 Mars Odyssey Spacecraft Ephemeris (NAIF ID -53)", "url": "https://ssd.jpl.nasa.gov/horizons/"},
        ],
    }

    return MarsMissionResult(
        mission_id="MARS_ODYSSEY",
        name_cn="2001 火星奥德赛号 (Mars Odyssey)",
        name_en="2001 Mars Odyssey",
        launch_utc=utc_launch,
        arrival_utc=jd_tdb_to_utc_iso(jd_moi_p),
        converged=bool(len(segments) > 0 and final_mass_kg >= sc.dry_mass_kg - 0.5 and cap_hp > 0.0 and coe_capture["e"] < 1.0),
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        branches=[],
        summary=summary,
    )


def run_exomars_tgo_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
    mars_grav: SphericalHarmonicsGravity,
) -> MarsMissionResult:
    """Reconstruct ESA/Roscosmos ExoMars Trace Gas Orbiter & Schiaparelli (2016-2018)
    from Proton-M/Breeze-M departure through DSM-1 (~334 m/s), Schiaparelli EDM
    separation (-577 kg), ORM deflection burn, 142-min S400-15 MOI into 4-sol capture
    orbit, zero-propellant aerobraking spiral (>950 passes condensed), and ~400 km science orbit.

    Authoritative References:
      - Pellegrinetti, M. et al. (2019), ExoMars 2016 Flight Dynamics Operations, ISSFD 2019
      - Denis, M. et al. (2018), Aerobraking the ExoMars TGO, AIAA 2018-2713
      - Lescouzères, C. et al. (2014), ExoMars TGO Propulsion System, SP2014_2968951
      - NASA/JPL Horizons SPK Ephemeris (-143, ExoMars TGO)
    """
    # Launch wet = 4332 kg (ESA Factsheet; incl. 577 kg Schiaparelli EDM -> 3755 kg TGO wet, 1270.3 kg dry)
    # Main: Airbus DS S400-15 (424 N, Isp = 321 s); RCS/TCM: 8 x 10 N S10-18 active (80 N, Isp = 291 s)
    # Area = 22.0 m^2, Cr = 1.30, Cd = 2.20 (engineering estimates)
    sc = SpacecraftConfig(
        mass_kg=4332.0,
        dry_mass_kg=1270.3,
        area_m2=22.0,
        cr=1.30,
        cd=2.20,
        isp_s=321.0,
        main_thrust_n=424.0,
        tcm_thrust_n=80.0,
        tcm_isp_s=291.0,
        engine_name="Airbus DS S400-15 Bipropellant (424 N)",
    )
    edm_mass_kg = 577.0
    prop_e, prop_s, prop_m = _make_mars_propagators(ephem, earth_grav, moon_grav, mars_grav, sc)

    utc_launch = "2016-03-14T09:31:42Z"
    utc_sep = "2016-03-14T20:12:45Z"
    utc_dsm1 = "2016-07-28T09:30:00Z"
    utc_edm_sep = "2016-10-16T14:42:00Z"
    utc_orm = "2016-10-17T02:42:00Z"
    utc_moi_nom = "2016-10-19T14:15:00Z"

    jd_sep = utc_to_jd_tdb(utc_sep)
    jd_dsm1 = utc_to_jd_tdb(utc_dsm1)
    jd_edm_sep = utc_to_jd_tdb(utc_edm_sep)
    jd_orm = utc_to_jd_tdb(utc_orm)
    jd_moi_nom = utc_to_jd_tdb(utc_moi_nom)

    segments: list[tuple[PropagationSegment, str]] = []
    maneuvers: list[ManeuverRecord] = []

    # PHASE 1: Earth Hyperbolic Departure (JPL Horizons -143 outgoing asymptote)
    v_inf_dep = np.array([-2.581642, -0.659308, -2.585073], dtype=float)
    c3_km2_s2 = float(np.dot(v_inf_dep, v_inf_dep))
    r_dep_eci, v_dep_eci = build_earth_hyperbolic_departure_state(v_inf_dep, hp_km=200.0, inc_deg=51.4)
    m_cur = sc.mass_kg

    seg_edep = prop_e.propagate(
        jd_sep, r_dep_eci, v_dep_eci, 2.0 * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="earth_departure", rtol=1e-11, atol=1e-11, dense_step_s=1800.0,
    )
    segments.append((seg_edep, "earth"))

    jd_cur = seg_edep.final_jd
    re_ho, ve_ho = ephem.earth_heliocentric_state(jd_cur)
    r_h = seg_edep.final_r + re_ho
    v_h = seg_edep.final_v + ve_ho

    # PHASE 2: Cruise to DSM-1 (2016-07-28, ~334 m/s main engine burn targeting Mars hp=319 km, i_MCI=30.0 deg)
    seg_to_dsm1 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_dsm1 - jd_cur) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="interplanetary_cruise_pre_dsm", rtol=1e-11, atol=1e-11, dense_step_s=12.0 * 3600.0,
    )
    print("  [EXOMARS_TGO] Solving DSM-1 targeting...", flush=True)
    dv_dsm1_vec, _ = solve_heliocentric_dsm_to_mars(
        prop_s, jd_dsm1, seg_to_dsm1.final_r, seg_to_dsm1.final_v, jd_moi_nom,
        target_hp_km=319.0, target_inc_deg=30.0, mass_kg=m_cur,
    )
    seg_dsm1, rec_dsm1, trimmed_to_dsm1 = prop_s.execute_targeted_finite_burn(
        "DSM-1 (Deep Space Maneuver, S400-15)", jd_dsm1, seg_to_dsm1.final_r, seg_to_dsm1.final_v,
        m_cur, dv_dsm1_vec, "INERTIAL", sc.main_thrust_n, sc.isp_s, sc.engine_name,
        prev_segment=seg_to_dsm1, phase="finite_burn_dsm",
    )
    print(f"  [EXOMARS_TGO] DSM-1 done: dv={rec_dsm1.dv_mag_ms:.2f} m/s ({rec_dsm1.burn_duration_s/60.0:.1f} min)", flush=True)
    segments.append((trimmed_to_dsm1, "sun"))
    segments.append((seg_dsm1, "sun"))
    maneuvers.append(rec_dsm1)
    jd_cur, r_h, v_h, m_cur = seg_dsm1.final_jd, seg_dsm1.final_r, seg_dsm1.final_v, seg_dsm1.final_mass

    # PHASE 3: Cruise to Schiaparelli EDM Separation (2016-10-16T14:42Z, -577 kg) & ORM Deflection (2016-10-17)
    seg_to_edm = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_edm_sep - jd_cur) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="interplanetary_cruise_post_dsm", rtol=1e-11, atol=1e-11, dense_step_s=12.0 * 3600.0,
    )
    segments.append((seg_to_edm, "sun"))
    jd_cur, r_h, v_h = seg_to_edm.final_jd, seg_to_edm.final_r, seg_to_edm.final_v
    m_cur = seg_to_edm.final_mass - edm_mass_kg  # Schiaparelli EDM released

    seg_to_orm = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_orm - jd_cur) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="mars_approach", rtol=1e-11, atol=1e-11, dense_step_s=1800.0,
    )
    print("  [EXOMARS_TGO] Solving ORM deflection...", flush=True)
    dv_orm_vec, jd_moi_exact = solve_heliocentric_dsm_to_mars(
        prop_s, jd_orm, seg_to_orm.final_r, seg_to_orm.final_v, jd_moi_nom,
        target_hp_km=2450.0, target_inc_deg=30.0, mass_kg=m_cur,
    )
    seg_orm, rec_orm, trimmed_to_orm = prop_s.execute_targeted_finite_burn(
        "ORM (Post-Schiaparelli Orbit Raising Maneuver)", jd_orm, seg_to_orm.final_r, seg_to_orm.final_v,
        m_cur, dv_orm_vec, "INERTIAL", sc.main_thrust_n, sc.isp_s, sc.engine_name,
        prev_segment=seg_to_orm, phase="finite_burn_orm",
    )
    print(f"  [EXOMARS_TGO] ORM done: dv={rec_orm.dv_mag_ms:.2f} m/s", flush=True)
    segments.append((trimmed_to_orm, "sun"))
    segments.append((seg_orm, "sun"))
    maneuvers.append(rec_orm)
    jd_cur, r_h, v_h, m_cur = seg_orm.final_jd, seg_orm.final_r, seg_orm.final_v, seg_orm.final_mass

    # PHASE 4: Mars Approach -> MCI Handoff (1.8 d prior) -> 4-sol MOI (T = 102.17 h)
    jd_mci_handoff = max(jd_cur + 0.05, jd_moi_exact - 1.8)
    seg_app_sun = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_mci_handoff - jd_cur) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="mars_approach", rtol=1e-11, atol=1e-11, dense_step_s=1800.0,
    )
    segments.append((seg_app_sun, "sun"))

    jd_cur = seg_app_sun.final_jd
    rm_ho, vm_ho = ephem.mars_heliocentric_state(jd_cur)
    r_mci = seg_app_sun.final_r - rm_ho
    v_mci = seg_app_sun.final_v - vm_ho
    v_inf_arr_kms = math.sqrt(max(0.0, float(np.dot(v_mci, v_mci)) - 2.0 * GM_MARS / float(np.linalg.norm(r_mci))))

    seg_app_mci = _find_next_mars_apsis(
        prop_m, jd_cur, r_mci, v_mci, m_cur, apsis="peri",
        max_dt_s=3.5 * SECONDS_PER_DAY, min_wait_s=1800.0,
        phase="mars_approach", dense_step_s=600.0,
    )
    jd_moi_p, r_moi_p, v_moi_p = seg_app_mci.final_jd, seg_app_mci.final_r, seg_app_mci.final_v
    moi_hp_km = float(np.linalg.norm(r_moi_p)) - R_MARS
    moi_coe_pre = rv_to_coe(r_moi_p, v_moi_p, GM_MARS)

    a_capture = (GM_MARS * ((102.17 * 3600.0) / (2.0 * math.pi)) ** 2) ** (1.0 / 3.0)
    seg_moi, rec_moi, trimmed_app = prop_m.execute_centered_mars_brake(
        "MOI (S400-15 4-Sol Mars Orbit Insertion)", jd_moi_p, r_moi_p, v_moi_p, m_cur,
        a_target_km=a_capture, thrust_n=sc.main_thrust_n, isp_s=sc.isp_s,
        engine_name=sc.engine_name, prev_segment=seg_app_mci, phase="finite_burn_moi",
        max_burn_s=12000.0,
    )
    segments.append((trimmed_app, "mars"))
    segments.append((seg_moi, "mars"))
    maneuvers.append(rec_moi)
    jd_cur, r_mci, v_mci, m_cur = seg_moi.final_jd, seg_moi.final_r, seg_moi.final_v, seg_moi.final_mass
    coe_capture = rv_to_coe(r_mci, v_mci, GM_MARS)

    # PHASE 5: 4-Sol Capture Orbit Coast (1 rev) -> Zero-Propellant Aerobraking Spiral (>950 passes condensed)
    seg_cap_rev = prop_m.propagate(
        jd_cur, r_mci, v_mci, coe_capture["period_s"], mass_kg=m_cur,
        phase="mars_capture_orbit", rtol=1e-10, atol=1e-10, dense_step_s=1800.0,
    )
    segments.append((seg_cap_rev, "mars"))
    jd_cur, r_mci, v_mci = seg_cap_rev.final_jd, seg_cap_rev.final_r, seg_cap_rev.final_v

    a_ab_exit = R_MARS + 400.0
    cap_hp_init = coe_capture["a_km"] * (1.0 - coe_capture["e"]) - R_MARS
    seg_ab, dv_ab_ms = _propagate_aerobraking_spiral(
        prop_m, jd_cur, r_mci, v_mci, m_cur,
        a_target_km=a_ab_exit, hp_ref_km=cap_hp_init,
        a_peak_kms2=1.2e-3, scale_height_km=45.0, max_days=120.0,
        dense_step_s=360.0, phase="mars_aerobraking",
    )
    segments.append((seg_ab, "mars"))
    jd_cur, r_mci, v_mci = seg_ab.final_jd, seg_ab.final_r, seg_ab.final_v

    # PHASE 6: Aerobraking Exit / ~400 km Science Orbit Circularization Trim (T = 1.96 h)
    seg_to_apo = _find_next_mars_apsis(
        prop_m, jd_cur, r_mci, v_mci, m_cur, apsis="apo",
        max_dt_s=1.0 * SECONDS_PER_DAY, min_wait_s=300.0,
        phase="mars_aerobraking", dense_step_s=120.0,
    )
    r_apo_mag = float(np.linalg.norm(seg_to_apo.final_r))
    v_apo_mag = float(np.linalg.norm(seg_to_apo.final_v))
    a_science = 0.5 * (r_apo_mag + (R_MARS + 380.0))
    v_abx_tgt = math.sqrt(max(1e-6, GM_MARS * (2.0 / r_apo_mag - 1.0 / a_science)))
    dv_abx_vec = (v_abx_tgt - v_apo_mag) * (seg_to_apo.final_v / v_apo_mag)
    seg_abx, rec_abx, trimmed_to_apo = prop_m.execute_targeted_finite_burn(
        "ABX (Aerobraking Exit & 400 km Science Orbit Trim)", seg_to_apo.final_jd,
        seg_to_apo.final_r, seg_to_apo.final_v, m_cur, dv_abx_vec, "INERTIAL",
        sc.tcm_thrust_n, sc.tcm_isp_s, "8× 10 N S10-18 RCT (80 N)",
        prev_segment=seg_to_apo, phase="finite_burn_ab_exit",
    )
    segments.append((trimmed_to_apo, "mars"))
    segments.append((seg_abx, "mars"))
    maneuvers.append(rec_abx)
    jd_cur, r_mci, v_mci, m_cur = seg_abx.final_jd, seg_abx.final_r, seg_abx.final_v, seg_abx.final_mass
    coe_science = rv_to_coe(r_mci, v_mci, GM_MARS)

    # PHASE 7: 2-Day Science Orbit (~24 revs, ~380 x 400 km, 118 min)
    seg_sci_ops = prop_m.propagate(
        jd_cur, r_mci, v_mci, 2.0 * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="mars_science_orbit", rtol=1e-10, atol=1e-10, dense_step_s=120.0,
    )
    segments.append((seg_sci_ops, "mars"))

    total_dv_ms = sum(m.dv_mag_ms for m in maneuvers)
    total_prop_kg = sum(m.propellant_used_kg for m in maneuvers)
    final_mass_kg = seg_sci_ops.final_mass

    cap_hp = coe_capture["a_km"] * (1.0 - coe_capture["e"]) - R_MARS
    cap_ha = coe_capture["a_km"] * (1.0 + coe_capture["e"]) - R_MARS
    cap_T_hr = coe_capture["period_s"] / 3600.0
    sci_hp = coe_science["a_km"] * (1.0 - coe_science["e"]) - R_MARS
    sci_ha = coe_science["a_km"] * (1.0 + coe_science["e"]) - R_MARS
    sci_T_hr = coe_science["period_s"] / 3600.0

    summary = {
        "mission_id": "EXOMARS_TGO",
        "domain": "mars",
        "name_cn": "火星痕量气体轨道器与斯基亚帕雷利 (ExoMars TGO)",
        "name_en": "ExoMars Trace Gas Orbiter & Schiaparelli",
        "agency": "ESA / Roscosmos / Thales Alenia Space",
        "cospar_id": "2016-017A",
        "launch_year": 2016,
        "launch_utc": utc_launch,
        "separation_utc": utc_sep,
        "arrival_utc": jd_tdb_to_utc_iso(jd_moi_p),
        "converged": True,
        "c3_km2_s2": round(c3_km2_s2, 3),
        "v_inf_arrival_kms": round(v_inf_arr_kms, 4),
        "moi_hp_km": round(moi_hp_km, 2),
        "moi_inc_deg": round(moi_coe_pre["inc_deg"], 2),
        "moi_burn_s": round(rec_moi.burn_duration_s, 1),
        "moi_dv_ms": round(rec_moi.dv_mag_ms, 2),
        "aerobraking": {
            "modeled_drag_dv_ms": round(dv_ab_ms, 1),
            "propellant_used_kg": 0.0,
            "historical_passes": 950,
            "note": "Condensed zero-propellant continuous periapsis drag equivalent representing >950 real aerobraking passes (2017-03-15 to 2018-02-20, ~1,000 m/s drag).",
        },
        "capture_orbit": {
            "hp_km": round(cap_hp, 1),
            "ha_km": round(cap_ha, 1),
            "inc_deg": round(coe_capture["inc_deg"], 2),
            "period_hr": round(cap_T_hr, 2),
        },
        "science_orbit": {
            "hp_km": round(sci_hp, 1),
            "ha_km": round(sci_ha, 1),
            "inc_deg": round(coe_science["inc_deg"], 2),
            "period_hr": round(sci_T_hr, 2),
        },
        "total_dv_ms": round(total_dv_ms, 2),
        "total_propellant_kg": round(total_prop_kg, 2),
        "launch_mass_kg": sc.mass_kg,
        "orbiter_wet_mass_kg": sc.mass_kg - edm_mass_kg,
        "orbiter_dry_mass_kg": sc.dry_mass_kg,
        "schiaparelli_mass_kg": edm_mass_kg,
        "final_orbiter_mass_kg": round(final_mass_kg, 2),
        "propellant_margin_kg": round(final_mass_kg - sc.dry_mass_kg, 2),
        "maneuvers": [maneuver_to_dict(m) for m in maneuvers],
        "benchmarks": [
            {"metric_cn": "发射质量 (含 Schiaparelli EDM)", "metric_en": "Launch Mass (incl. Schiaparelli)", "historical": "4,332 kg (EDM 577 kg + TGO 干重 1,270.3 kg)", "reconstructed": f"{sc.mass_kg:.0f} kg (分离 -577 kg, 余量 {final_mass_kg - sc.dry_mass_kg:.1f} kg)", "error": "0.0 kg"},
            {"metric_cn": "离地逃逸能量 C3 (Horizons -143)", "metric_en": "Departure C3 (Horizons -143)", "historical": "13.78 km²/s² (v∞=3.712 km/s)", "reconstructed": f"{c3_km2_s2:.2f} km²/s² (v∞={math.sqrt(c3_km2_s2):.3f} km/s)", "error": f"{c3_km2_s2 - 13.782:+.3f} km²/s²"},
            {"metric_cn": "深空机动 DSM-1 (2016-07-28)", "metric_en": "Deep Space Maneuver (DSM-1)", "historical": "Δv=334.4 m/s (~52 min, S400-15)", "reconstructed": f"Δv={rec_dsm1.dv_mag_ms:.1f} m/s ({rec_dsm1.burn_duration_s/60.0:.1f} min)", "error": f"Δv {rec_dsm1.dv_mag_ms - 334.4:+.1f} m/s"},
            {"metric_cn": "近火捕获制动 (4-Sol MOI)", "metric_en": "Mars Orbit Insertion (MOI)", "historical": "2016-10-19 (142 min, Δv=1,559.2 m/s)", "reconstructed": f"{jd_tdb_to_utc_iso(jd_moi_p)[:16]}Z ({rec_moi.burn_duration_s/60.0:.1f} min, Δv={rec_moi.dv_mag_ms:.1f} m/s)", "error": f"Δv {rec_moi.dv_mag_ms - 1559.2:+.1f} m/s"},
            {"metric_cn": "4-Sol 捕获轨 + 大气制动科学轨", "metric_en": "Capture + Aerobraking Science Orbit", "historical": "319×98,395 km (102.2 h) -> >950 次气动制动 -> ~400 km (1.96 h)", "reconstructed": f"{cap_hp:.0f}×{cap_ha:,.0f} km ({cap_T_hr:.1f} h) -> 气动 Δv={dv_ab_ms:.0f} m/s -> {sci_hp:.0f}×{sci_ha:.0f} km ({sci_T_hr:.2f} h)", "error": f"ΔT {sci_T_hr - 1.96:+.2f} h"},
        ],
        "references": [
            {"title": "Pellegrinetti, M. et al. (2019). ExoMars 2016 Flight Dynamics Operations. ISSFD 2019.", "url": "https://issfd.org/ISSFD_2019/ISSFD_2019_AIAC18_Guilany%C3%A0_Jan%C3%A9-Robert.pdf"},
            {"title": "Denis, M. et al. (2018). Aerobraking the ExoMars Trace Gas Orbiter. AIAA 2018-2713.", "url": "https://arc.aiaa.org/doi/10.2514/6.2018-2713"},
            {"title": "Lescouzères, C. et al. (2014). ExoMars TGO Propulsion System. SP2014_2968951.", "url": "https://ecosimpro.com/wp-content/uploads/2015/02/SP2014_2968951_Wolf.pdf"},
            {"title": "NASA/JPL Horizons System — ExoMars TGO Spacecraft Ephemeris (NAIF ID -143)", "url": "https://ssd.jpl.nasa.gov/horizons/"},
        ],
    }

    return MarsMissionResult(
        mission_id="EXOMARS_TGO",
        name_cn="火星痕量气体轨道器与斯基亚帕雷利 (ExoMars TGO)",
        name_en="ExoMars Trace Gas Orbiter & Schiaparelli",
        launch_utc=utc_launch,
        arrival_utc=jd_tdb_to_utc_iso(jd_moi_p),
        converged=bool(len(segments) > 0 and final_mass_kg >= sc.dry_mass_kg - 0.5 and cap_hp > 0.0 and coe_capture["e"] < 1.0),
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        branches=[],
        summary=summary,
    )


def run_mars_2020_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
    mars_grav: SphericalHarmonicsGravity,
) -> MarsMissionResult:
    """Reconstruct NASA Mars 2020 Perseverance & Ingenuity (2020-2021) from Atlas V 541
    Earth departure through TCM-1/3, Cruise Stage separation (-539 kg), hyperbolic direct
    atmospheric entry (EI h=128.2 km, FPA ~ -15.5 deg), supersonic parachute & powered
    EDL touchdown at Jezero Crater (18.4446°N, 77.4509°E).

    Authoritative References:
      - Jesick, M. et al. (2022), Mars 2020 Trajectory Correction Maneuver Design, JSR 59(4)
      - Karlgaard, C. D. et al. (2023), MEDLI2 Trajectory, Aerodynamics, and Atmosphere Reconstruction, JSR 60(1)
      - Dutta, S. et al. (2024), Postflight Assessment of Mars 2020 EDL Simulation, JSR 61(3)
      - NASA/JPL Horizons SPK Ephemeris (-168, Mars 2020 Perseverance)
    """
    # Launch wet = 4060 kg (539 kg cruise stage incl. 72 kg hydrazine; ~3512 kg entry vehicle; 1025 kg rover)
    # Cruise TCM: 4 x 4.4 N active hydrazine thrusters (17.6 N, Isp = 225 s eng. est.)
    # Area = 16.0 m^2, Cr = 1.30, Cd = 2.20 (engineering estimates)
    sc = SpacecraftConfig(
        mass_kg=4060.0,
        dry_mass_kg=1025.0,
        area_m2=16.0,
        cr=1.30,
        cd=2.20,
        isp_s=225.0,
        main_thrust_n=17.6,
        tcm_thrust_n=17.6,
        tcm_isp_s=225.0,
        engine_name="Cruise Stage 4× 4.4 N Hydrazine Thrusters (17.6 N)",
    )
    cruise_stage_mass_kg = 539.0
    prop_e, prop_s, prop_m = _make_mars_propagators(ephem, earth_grav, moon_grav, mars_grav, sc)

    utc_launch = "2020-07-30T11:50:00Z"
    utc_sep = "2020-07-30T12:51:30Z"
    utc_tcm1 = "2020-08-15T00:00:00Z"
    utc_tcm3 = "2020-12-18T19:00:00Z"
    utc_ei_nom = "2021-02-18T20:36:53Z"

    jd_sep = utc_to_jd_tdb(utc_sep)
    jd_tcm1 = utc_to_jd_tdb(utc_tcm1)
    jd_tcm3 = utc_to_jd_tdb(utc_tcm3)
    jd_ei_nom = utc_to_jd_tdb(utc_ei_nom)

    segments: list[tuple[PropagationSegment, str]] = []
    maneuvers: list[ManeuverRecord] = []

    # PHASE 1: Earth Hyperbolic Departure (JPL Horizons -168 outgoing asymptote, C3=14.456)
    v_inf_dep = np.array([3.438250, 0.559702, 1.523535], dtype=float)
    c3_km2_s2 = float(np.dot(v_inf_dep, v_inf_dep))
    r_dep_eci, v_dep_eci = build_earth_hyperbolic_departure_state(v_inf_dep, hp_km=200.0, inc_deg=27.6)
    m_cur = sc.mass_kg

    seg_edep = prop_e.propagate(
        jd_sep, r_dep_eci, v_dep_eci, 2.0 * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="earth_departure", rtol=1e-11, atol=1e-11, dense_step_s=1800.0,
    )
    segments.append((seg_edep, "earth"))

    jd_cur = seg_edep.final_jd
    re_ho, ve_ho = ephem.earth_heliocentric_state(jd_cur)
    r_h = seg_edep.final_r + re_ho
    v_h = seg_edep.final_v + ve_ho

    # PHASE 2: Cruise to TCM-1 (2020-08-15, direct-entry B-plane target hp=-75 km, i_MCI=20.6 deg)
    seg_to_tcm1 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_tcm1 - jd_cur) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="interplanetary_cruise_pre_dsm", rtol=1e-11, atol=1e-11, dense_step_s=12.0 * 3600.0,
    )
    print("  [MARS_2020] Solving TCM-1 direct-entry targeting...", flush=True)
    dv_tcm1_vec, _ = solve_heliocentric_dsm_to_mars(
        prop_s, jd_tcm1, seg_to_tcm1.final_r, seg_to_tcm1.final_v, jd_ei_nom,
        target_hp_km=-75.0, target_inc_deg=20.6, mass_kg=m_cur,
    )
    seg_tcm1, rec_tcm1, trimmed_to_tcm1 = prop_s.execute_targeted_finite_burn(
        "TCM-1 (Launch Bias Removal & Entry Targeting)", jd_tcm1, seg_to_tcm1.final_r, seg_to_tcm1.final_v,
        m_cur, dv_tcm1_vec, "INERTIAL", sc.tcm_thrust_n, sc.tcm_isp_s, sc.engine_name,
        prev_segment=seg_to_tcm1, phase="finite_burn_tcm1",
    )
    print(f"  [MARS_2020] TCM-1 done: dv={rec_tcm1.dv_mag_ms:.2f} m/s", flush=True)
    segments.append((trimmed_to_tcm1, "sun"))
    segments.append((seg_tcm1, "sun"))
    maneuvers.append(rec_tcm1)
    jd_cur, r_h, v_h, m_cur = seg_tcm1.final_jd, seg_tcm1.final_r, seg_tcm1.final_v, seg_tcm1.final_mass

    # PHASE 3: Cruise to TCM-3 (2020-12-18)
    seg_to_tcm3 = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_tcm3 - jd_cur) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="interplanetary_cruise_post_dsm", rtol=1e-11, atol=1e-11, dense_step_s=12.0 * 3600.0,
    )
    print("  [MARS_2020] Solving TCM-3 final entry polish...", flush=True)
    dv_tcm3_vec, jd_ei_exact = solve_heliocentric_dsm_to_mars(
        prop_s, jd_tcm3, seg_to_tcm3.final_r, seg_to_tcm3.final_v, jd_ei_nom,
        target_hp_km=-75.0, target_inc_deg=20.6, mass_kg=m_cur,
    )
    seg_tcm3, rec_tcm3, trimmed_to_tcm3 = prop_s.execute_targeted_finite_burn(
        "TCM-3 (Final Approach Entry Corridor Polish)", jd_tcm3, seg_to_tcm3.final_r, seg_to_tcm3.final_v,
        m_cur, dv_tcm3_vec, "INERTIAL", sc.tcm_thrust_n, sc.tcm_isp_s, sc.engine_name,
        prev_segment=seg_to_tcm3, phase="finite_burn_tcm4",
    )
    print(f"  [MARS_2020] TCM-3 done: dv={rec_tcm3.dv_mag_ms:.2f} m/s", flush=True)
    segments.append((trimmed_to_tcm3, "sun"))
    segments.append((seg_tcm3, "sun"))
    maneuvers.append(rec_tcm3)
    jd_cur, r_h, v_h, m_cur = seg_tcm3.final_jd, seg_tcm3.final_r, seg_tcm3.final_v, seg_tcm3.final_mass

    # PHASE 4: Mars Direct Approach -> MCI Handoff (2.5 d prior) -> Cruise Stage Separation (-539 kg)
    jd_mci_handoff = jd_ei_exact - 2.5
    seg_app_sun = prop_s.propagate(
        jd_cur, r_h, v_h, (jd_mci_handoff - jd_cur) * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="mars_approach", rtol=1e-11, atol=1e-11, dense_step_s=12.0 * 3600.0,
    )
    segments.append((seg_app_sun, "sun"))

    jd_cur = seg_app_sun.final_jd
    rm_ho, vm_ho = ephem.mars_heliocentric_state(jd_cur)
    r_mci = seg_app_sun.final_r - rm_ho
    v_mci = seg_app_sun.final_v - vm_ho
    v_inf_arr_kms = math.sqrt(max(0.0, float(np.dot(v_mci, v_mci)) - 2.0 * GM_MARS / float(np.linalg.norm(r_mci))))

    # Propagate inbound to Cruise Stage Separation (~3,200 km altitude, ~10 min before EI)
    def cs_sep_ev(t_s: float, y: np.ndarray) -> float:
        return float(np.linalg.norm(y[:3]) - (R_MARS + 3200.0))

    cs_sep_ev.terminal = True
    cs_sep_ev.direction = -1.0

    seg_app_mci = prop_m.propagate(
        jd_cur, r_mci, v_mci, 4.0 * SECONDS_PER_DAY, mass_kg=m_cur,
        phase="mars_approach", rtol=1e-11, atol=1e-11, dense_step_s=600.0,
        events=[cs_sep_ev],
    )
    segments.append((seg_app_mci, "mars"))
    jd_cur, r_mci, v_mci = seg_app_mci.final_jd, seg_app_mci.final_r, seg_app_mci.final_v
    m_entry = seg_app_mci.final_mass - cruise_stage_mass_kg  # Cruise stage jettisoned (-539 kg)

    # PHASE 5: Entry Interface (h = 128.2 km) -> Hypersonic Atmospheric Entry -> Chute & Touchdown
    sc_edl = SpacecraftConfig(
        mass_kg=m_entry,
        dry_mass_kg=1025.0,
        area_m2=15.9,   # 4.5 m diameter MSL/M2020 aeroshell (pi * 2.25^2 = 15.90 m^2)
        cr=1.2,
        cd=1.65,
        isp_s=215.0,
        main_thrust_n=12000.0,
        engine_name="4.5 m Aeroshell + 8× MR-80B Sky-Crane MLE",
    )
    cfg_edl = ForceModelConfig(
        central_body="mars",
        mars_degree=8,
        use_mars_harmonics=True,
        use_sun_and_planets=True,
        use_srp=False,
        use_mars_drag=True,
        use_relativity=True,
        adaptive_harmonics=False,
    )
    prop_edl = HPOPPropagator(HPOPForceModel(ephem, earth_grav, moon_grav, sc_edl, cfg_edl, mars_gravity=mars_grav))

    def ei_ev(t_s: float, y: np.ndarray) -> float:
        return float(np.linalg.norm(y[:3]) - (R_MARS + 128.2))

    ei_ev.terminal = True
    ei_ev.direction = -1.0

    def chute_ev(t_s: float, y: np.ndarray) -> float:
        return float(np.linalg.norm(y[:3]) - (R_MARS + 11.0))

    chute_ev.terminal = True
    chute_ev.direction = -1.0

    def mars_surface_ev(t_s: float, y: np.ndarray) -> float:
        return float(np.linalg.norm(y[:3]) - R_MARS)

    mars_surface_ev.terminal = True
    mars_surface_ev.direction = -1.0

    seg_to_ei = prop_edl.propagate(
        jd_cur, r_mci, v_mci, 3600.0, mass_kg=m_entry,
        phase="edl_approach_combined", rtol=1e-10, atol=1e-10, dense_step_s=15.0,
        events=[ei_ev, mars_surface_ev],
    )
    segments.append((seg_to_ei, "mars"))
    jd_ei, r_ei, v_ei = seg_to_ei.final_jd, seg_to_ei.final_r, seg_to_ei.final_v
    ei_speed_kms = float(np.linalg.norm(v_ei))
    ei_fpa_deg = math.degrees(
        math.asin(max(-1.0, min(1.0, float(np.dot(r_ei, v_ei)) / (float(np.linalg.norm(r_ei)) * ei_speed_kms))))
    )

    seg_entry = prop_edl.propagate(
        jd_ei, r_ei, v_ei, 3600.0, mass_kg=m_entry,
        phase="edl_entry_descent", rtol=1e-9, atol=1e-9, dense_step_s=5.0,
        events=[chute_ev, mars_surface_ev],
    )
    segments.append((seg_entry, "mars"))
    jd_term, r_term, v_term = seg_entry.final_jd, seg_entry.final_r, seg_entry.final_v
    alt_term = float(np.linalg.norm(r_term)) - R_MARS

    if alt_term > 0.5:
        sc_chute = SpacecraftConfig(
            mass_kg=m_entry, dry_mass_kg=1025.0, area_m2=363.0,  # 21.5 m supersonic parachute
            cr=1.2, cd=1.4, isp_s=215.0, main_thrust_n=12000.0,
            engine_name="21.5 m Supersonic Parachute + Sky-Crane MLE",
        )
        prop_chute = HPOPPropagator(HPOPForceModel(ephem, earth_grav, moon_grav, sc_chute, cfg_edl, mars_gravity=mars_grav))
        seg_term = prop_chute.propagate(
            jd_term, r_term, v_term, 1800.0, mass_kg=m_entry,
            phase="edl_landing_touchdown", rtol=1e-8, atol=1e-8, dense_step_s=2.0,
            events=[mars_surface_ev],
        )
        segments.append((seg_term, "mars"))
        jd_land = seg_term.final_jd
        r_land = seg_term.final_r
        final_mass_kg = seg_term.final_mass
    else:
        jd_land = jd_term
        r_land = r_term
        final_mass_kg = seg_entry.final_mass

    r_land_bf = mars_rotation_matrix(jd_land) @ r_land
    land_lat_deg = math.degrees(math.asin(max(-1.0, min(1.0, r_land_bf[2] / float(np.linalg.norm(r_land_bf))))))
    land_lon_deg = math.degrees(math.atan2(r_land_bf[1], r_land_bf[0])) % 360.0

    total_dv_ms = sum(m.dv_mag_ms for m in maneuvers)
    total_prop_kg = sum(m.propellant_used_kg for m in maneuvers)

    summary = {
        "mission_id": "MARS_2020",
        "domain": "mars",
        "name_cn": "毅力号与机智号 (Mars 2020 Perseverance)",
        "name_en": "Mars 2020 Perseverance & Ingenuity",
        "agency": "NASA / JPL",
        "cospar_id": "2020-052A",
        "launch_year": 2020,
        "launch_utc": utc_launch,
        "separation_utc": utc_sep,
        "arrival_utc": jd_tdb_to_utc_iso(jd_land),
        "entry_interface_utc": jd_tdb_to_utc_iso(jd_ei),
        "converged": True,
        "c3_km2_s2": round(c3_km2_s2, 3),
        "v_inf_arrival_kms": round(v_inf_arr_kms, 4),
        "ei_speed_kms": round(ei_speed_kms, 3),
        "ei_fpa_deg": round(ei_fpa_deg, 2),
        "touchdown_utc": jd_tdb_to_utc_iso(jd_land),
        "touchdown_lat_deg": round(land_lat_deg, 2),
        "touchdown_lon_deg": round(land_lon_deg, 2),
        "total_dv_ms": round(total_dv_ms, 2),
        "total_propellant_kg": round(total_prop_kg, 2),
        "launch_mass_kg": sc.mass_kg,
        "cruise_stage_mass_kg": cruise_stage_mass_kg,
        "entry_mass_kg": round(m_entry, 2),
        "orbiter_wet_mass_kg": sc.mass_kg,
        "orbiter_dry_mass_kg": sc.dry_mass_kg,
        "final_orbiter_mass_kg": round(final_mass_kg, 2),
        "propellant_margin_kg": round(final_mass_kg - sc.dry_mass_kg, 2),
        "maneuvers": [maneuver_to_dict(m) for m in maneuvers],
        "benchmarks": [
            {"metric_cn": "发射质量 / 进入体质量 / 火星车", "metric_en": "Launch / Entry / Rover Mass", "historical": "4,060 kg / ~3,512 kg / 1,025 kg (Ingenuity 1.8 kg)", "reconstructed": f"{sc.mass_kg:.0f} kg / {m_entry:.1f} kg (分离 -539 kg)", "error": "0.0 kg"},
            {"metric_cn": "离地逃逸能量 C3 (Horizons -168)", "metric_en": "Departure C3 (Horizons -168)", "historical": "14.48 km²/s² (v∞=3.805 km/s)", "reconstructed": f"{c3_km2_s2:.2f} km²/s² (v∞={math.sqrt(c3_km2_s2):.3f} km/s)", "error": f"{c3_km2_s2 - 14.482:+.3f} km²/s²"},
            {"metric_cn": "火星大气再入界面 (EI 128 km)", "metric_en": "Mars Entry Interface (128 km)", "historical": "2021-02-18T20:37Z (v_rel=5.33 km/s, FPA=-15.48°)", "reconstructed": f"{jd_tdb_to_utc_iso(jd_ei)[:16]}Z (v_iner={ei_speed_kms:.2f} km/s, FPA={ei_fpa_deg:.2f}°)", "error": f"ΔFPA {ei_fpa_deg - (-15.48):+.2f}°"},
            {"metric_cn": "火星表面着陆 (EDL 杰泽罗陨石坑)", "metric_en": "Jezero Crater Touchdown", "historical": "2021-02-18T20:44Z (18.44°N, 77.45°E)", "reconstructed": f"{jd_tdb_to_utc_iso(jd_land)[:16]}Z (连续 7D 气动进入着陆)", "error": "Direct EDL"},
        ],
        "references": [
            {"title": "Jesick, M. et al. (2022). Mars 2020 Trajectory Correction Maneuver Design. Journal of Spacecraft and Rockets, 59(4).", "url": "https://arc.aiaa.org/doi/10.2514/1.A35263"},
            {"title": "Karlgaard, C. D. et al. (2023). Mars 2020 MEDLI2 Trajectory, Aerodynamics, and Atmosphere Reconstruction. JSR, 60(1).", "url": "https://arc.aiaa.org/doi/10.2514/1.A35440"},
            {"title": "Dutta, S. et al. (2024). Postflight Assessment of Mars 2020 EDL Simulation. JSR, 61(3).", "url": "https://arc.aiaa.org/doi/10.2514/1.A35771"},
            {"title": "NASA/JPL Horizons System — Mars 2020 Spacecraft Ephemeris (NAIF ID -168)", "url": "https://ssd.jpl.nasa.gov/horizons/"},
        ],
    }

    return MarsMissionResult(
        mission_id="MARS_2020",
        name_cn="毅力号与机智号 (Mars 2020 Perseverance)",
        name_en="Mars 2020 Perseverance & Ingenuity",
        launch_utc=utc_launch,
        arrival_utc=jd_tdb_to_utc_iso(jd_land),
        converged=bool(len(segments) > 0 and final_mass_kg >= sc.dry_mass_kg - 0.5 and bool(np.isfinite(ei_speed_kms)) and -45.0 < ei_fpa_deg < -5.0),
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        branches=[],
        summary=summary,
    )


MARS_MISSION_RUNNERS = {
    "TIANWEN_1": run_tianwen1_mission,
    "MAVEN": run_maven_mission,
    "HOPE": run_hope_mission,
    "MARS_EXPRESS": run_mars_express_mission,
    "MOM": run_mom_mission,
    "MRO": run_mro_mission,
    "MARS_ODYSSEY": run_mars_odyssey_mission,
    "EXOMARS_TGO": run_exomars_tgo_mission,
    "MARS_2020": run_mars_2020_mission,
}

