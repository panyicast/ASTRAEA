"""Full-lifecycle 7D variable-mass N-body HPOP reconstructions for Small-Body missions.

Covers 6 flagship asteroid & comet exploration missions in full 8-planet JPL DE440s
N-body HPOP (DOP853, rtol=1e-11) with geocentric 8x8 Earth departure/flyby arcs and
7D variable-mass finite chemical burns:
  1. DART & LICIACube (NASA/ASI, 2021-2022) — Dimorphos kinetic impact
  2. Hera (ESA, 2024-2026) — Mars GA + Didymos/Dimorphos rendezvous
  3. OSIRIS-REx / OSIRIS-APEX (NASA, 2016-2029) — Bennu sample return + Apophis
  4. Stardust / Stardust-NExT (NASA, 1999-2011) — Wild 2 sample return + Tempel 1
  5. Rosetta & Philae (ESA, 2004-2016) — 3E+1M GA + Steins + Lutetia + 67P escort
  6. Lucy (NASA, 2021-2033) — 3E GA + Dinkinesh + Donaldjohanson + L4/L5 Trojans
"""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import least_squares

from .constants import (
    GM_EARTH,
    R_EARTH,
    R_MARS,
    SECONDS_PER_DAY,
)
from .ephemeris import DE440Ephemeris
from .forces import SpacecraftConfig
from .gravity import SphericalHarmonicsGravity
from .propagator import ManeuverRecord, PropagationSegment, maneuver_to_dict
from .time_frames import jd_tdb_to_utc_iso, utc_to_jd_tdb
from .voyager_missions import (
    OuterPlanetMissionResult,
    _execute_heliocentric_finite_tcm,
    _make_voyager_propagators,
    _measure_flyby_ca,
)

HPOP_ROOT = Path(__file__).resolve().parents[2]
EPHEM_BASE = HPOP_ROOT / "data" / "flight_ephem"


def _parse_horizons_vectors(path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    in_data = False
    jds, rs, vs = [], [], []
    for line in lines:
        if line.strip() == "$$SOE":
            in_data = True
            continue
        if line.strip() == "$$EOE":
            break
        if not in_data or not line.strip():
            continue
        parts = [p.strip() for p in line.split(",")]
        if len(parts) < 8:
            continue
        jds.append(float(parts[0]))
        rs.append([float(parts[2]), float(parts[3]), float(parts[4])])
        vs.append([float(parts[5]), float(parts[6]), float(parts[7])])
    return np.array(jds, dtype=float), np.array(rs, dtype=float), np.array(vs, dtype=float)


def _interp_state(
    jds: np.ndarray, rs: np.ndarray, vs: np.ndarray, jd_target: float
) -> tuple[np.ndarray, np.ndarray]:
    r = np.array([np.interp(jd_target, jds, rs[:, i]) for i in range(3)], dtype=float)
    v = np.array([np.interp(jd_target, jds, vs[:, i]) for i in range(3)], dtype=float)
    return r, v


def _shoot_helio_to_pos(
    prop_s,
    jd_burn: float,
    r_h: np.ndarray,
    v_h: np.ndarray,
    mass_kg: float,
    jd_target: float,
    r_target_h: np.ndarray,
    dv_bound_kms: float = 1.5,
    dv_guess: np.ndarray | None = None,
) -> np.ndarray:
    """Solve 3D heliocentric impulsive guess -> refined N-body delta-v to hit r_target_h at jd_target."""
    tof = (jd_target - jd_burn) * SECONDS_PER_DAY
    if tof <= 60.0:
        return np.zeros(3, dtype=float)
    x0 = np.zeros(3, dtype=float) if dv_guess is None else np.asarray(dv_guess, dtype=float)
    x0 = np.clip(x0, -dv_bound_kms * 0.95, dv_bound_kms * 0.95)

    def _res_fast(dv: np.ndarray) -> np.ndarray:
        try:
            seg = prop_s.propagate(
                jd_burn, r_h, v_h + dv, tof,
                mass_kg=mass_kg, phase="shoot_fast",
                rtol=1e-8, atol=1e-8, method="RK45", save_dense=False,
            )
            return (seg.final_r - r_target_h) / 1000.0
        except RuntimeError:
            return np.full(3, 1e6)

    sol1 = least_squares(
        _res_fast, x0=x0, bounds=(-dv_bound_kms, dv_bound_kms),
        diff_step=1e-5, xtol=1e-8, ftol=1e-8, max_nfev=30,
    )

    def _res_fine(dv: np.ndarray) -> np.ndarray:
        try:
            seg = prop_s.propagate(
                jd_burn, r_h, v_h + dv, tof,
                mass_kg=mass_kg, phase="shoot_fine",
                rtol=1e-10, atol=1e-10, method="DOP853", save_dense=False,
            )
            return (seg.final_r - r_target_h) / 1000.0
        except RuntimeError:
            return np.full(3, 1e6)

    sol2 = least_squares(
        _res_fine, x0=np.clip(sol1.x, -dv_bound_kms * 0.99, dv_bound_kms * 0.99),
        bounds=(-dv_bound_kms, dv_bound_kms),
        diff_step=1e-6, xtol=1e-10, ftol=1e-10, max_nfev=15,
    )
    return sol2.x


def _execute_finite_burn_helio(
    prop_s,
    name: str,
    phase: str,
    jd_h: float,
    r_h: np.ndarray,
    v_h: np.ndarray,
    mass: float,
    dv_vec_kms: np.ndarray,
    sc: SpacecraftConfig,
    use_main: bool = False,
) -> tuple[PropagationSegment, ManeuverRecord]:
    """Execute a 7D variable-mass finite burn in heliocentric HPOP."""
    sc_burn = SpacecraftConfig(
        mass_kg=mass,
        dry_mass_kg=sc.dry_mass_kg,
        area_m2=sc.area_m2,
        cr=sc.cr,
        cd=sc.cd,
        isp_s=sc.isp_s if use_main else sc.tcm_isp_s,
        main_thrust_n=sc.main_thrust_n if use_main else sc.tcm_thrust_n,
        tcm_thrust_n=sc.main_thrust_n if use_main else sc.tcm_thrust_n,
        tcm_isp_s=sc.isp_s if use_main else sc.tcm_isp_s,
        engine_name=sc.engine_name,
    )
    return _execute_heliocentric_finite_tcm(
        prop_s, name, phase, jd_h, r_h, v_h, mass, dv_vec_kms, sc_burn
    )


def _run_earth_ga_leg(
    prop_e,
    prop_s,
    ephem: DE440Ephemeris,
    sc: SpacecraftConfig,
    ga_label: str,
    phase_name: str,
    jd_h: float,
    r_h: np.ndarray,
    v_h: np.ndarray,
    mass: float,
    jd_ga_end: float,
    r_ga_end_geo: np.ndarray,
    v_ga_start_geo_ref: np.ndarray,
    segments: list[tuple[PropagationSegment, str]],
    maneuvers: list[ManeuverRecord],
    jettison_mass_kg: float = 0.0,
) -> tuple[float, np.ndarray, np.ndarray, float, dict[str, Any]]:
    """Propagate across an Earth Gravity Assist in geocentric 8x8 HPOP with pre-GA B-plane trim."""
    re0, ve0 = ephem.earth_heliocentric_state(jd_h)
    r_geo = r_h - re0
    v_geo = v_h - ve0
    tof_ga = (jd_ga_end - jd_h) * SECONDS_PER_DAY
    dv_bound = 0.45
    x0 = np.clip(v_ga_start_geo_ref - v_geo, -dv_bound * 0.95, dv_bound * 0.95)

    def _earth_guard(t_s: float, y: np.ndarray) -> float:
        return float(np.linalg.norm(y[:3]) - (R_EARTH + 120.0))

    _earth_guard.terminal = True
    _earth_guard.direction = -1.0

    def _res_ega(dv: np.ndarray) -> np.ndarray:
        try:
            seg = prop_e.propagate(
                jd_h, r_geo, v_geo + dv, tof_ga,
                mass_kg=mass, phase="s_ega", rtol=1e-7, atol=1e-7,
                method="RK45", events=[_earth_guard], save_dense=False,
            )
            if seg.final_jd < jd_ga_end - 1e-4:
                return np.full(3, 1e4)
            return (seg.final_r - r_ga_end_geo) / 100.0
        except RuntimeError:
            return np.full(3, 1e4)

    sol = least_squares(
        _res_ega, x0=x0, bounds=(-dv_bound, dv_bound),
        diff_step=1e-5, xtol=1e-8, ftol=1e-8, max_nfev=20,
    )
    if float(np.linalg.norm(sol.x)) * 1000.0 > 0.05:
        seg_tr, rec_tr = _execute_finite_burn_helio(
            prop_s, f"Pre-{ga_label} B-Plane Trim", f"tcm_{phase_name}_trim",
            jd_h, r_h, v_h, mass, sol.x, sc, use_main=False,
        )
        segments.append((seg_tr, "sun"))
        maneuvers.append(rec_tr)
        jd_h, r_h, v_h, mass = seg_tr.final_jd, seg_tr.final_r, seg_tr.final_v, seg_tr.final_mass
        re0, ve0 = ephem.earth_heliocentric_state(jd_h)
        r_geo = r_h - re0
        v_geo = v_h - ve0

    if jettison_mass_kg > 0.0:
        mass = max(sc.dry_mass_kg + 1.0, mass - jettison_mass_kg)

    seg_ega = prop_e.propagate(
        jd_h, r_geo, v_geo, (jd_ga_end - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase=phase_name,
        rtol=1e-11, atol=1e-11, dense_step_s=300.0,
    )
    segments.append((seg_ega, "earth"))

    # Measure Earth CA from geocentric segment
    dists = np.linalg.norm(seg_ega.r_km, axis=1)
    im = int(np.argmin(dists))
    ca_info = {
        "ca_utc": jd_tdb_to_utc_iso(float(seg_ega.jd_tdb[im])),
        "r_min_km": round(float(dists[im]), 2),
        "alt_km": round(float(dists[im] - R_EARTH), 2),
        "r_min_radii": round(float(dists[im] / R_EARTH), 3),
        "v_rel_kms": round(float(np.linalg.norm(seg_ega.v_kms[im])), 3),
    }

    jd_out = seg_ega.final_jd
    re_out, ve_out = ephem.earth_heliocentric_state(jd_out)
    r_out = seg_ega.final_r + re_out
    v_out = seg_ega.final_v + ve_out
    return jd_out, r_out, v_out, mass, ca_info


def _run_mars_ga_leg(
    prop_s,
    ephem: DE440Ephemeris,
    sc: SpacecraftConfig,
    ga_label: str,
    phase_name: str,
    jd_h: float,
    r_h: np.ndarray,
    v_h: np.ndarray,
    mass: float,
    jd_ga_end: float,
    r_ga_end_mars: np.ndarray,
    v_ga_start_mars_ref: np.ndarray,
    segments: list[tuple[PropagationSegment, str]],
    maneuvers: list[ManeuverRecord],
) -> tuple[float, np.ndarray, np.ndarray, float, dict[str, Any]]:
    """Propagate across a Mars Gravity Assist in heliocentric N-body HPOP with pre-MGA B-plane trim."""
    rm_end, _ = ephem.mars_heliocentric_state(jd_ga_end)
    r_ga_end_h = rm_end + r_ga_end_mars
    rm0, vm0 = ephem.mars_heliocentric_state(jd_h)
    tof_ga = (jd_ga_end - jd_h) * SECONDS_PER_DAY
    jd0_m = jd_h
    dv_bound = 0.45
    x0 = np.clip((vm0 + v_ga_start_mars_ref) - v_h, -dv_bound * 0.95, dv_bound * 0.95)

    def _mars_guard(t_s: float, y: np.ndarray) -> float:
        rm, _ = ephem.mars_heliocentric_state(jd0_m + t_s / SECONDS_PER_DAY)
        return float(np.linalg.norm(y[:3] - rm) - (R_MARS + 100.0))

    _mars_guard.terminal = True
    _mars_guard.direction = -1.0

    def _res_mga(dv: np.ndarray) -> np.ndarray:
        try:
            seg = prop_s.propagate(
                jd0_m, r_h, v_h + dv, tof_ga,
                mass_kg=mass, phase="s_mga", rtol=1e-7, atol=1e-7,
                method="RK45", events=[_mars_guard], save_dense=False,
            )
            if seg.final_jd < jd_ga_end - 1e-4:
                return np.full(3, 1e4)
            return (seg.final_r - r_ga_end_h) / 100.0
        except RuntimeError:
            return np.full(3, 1e4)

    sol = least_squares(
        _res_mga, x0=x0, bounds=(-dv_bound, dv_bound),
        diff_step=1e-5, xtol=1e-8, ftol=1e-8, max_nfev=20,
    )
    if float(np.linalg.norm(sol.x)) * 1000.0 > 0.05:
        seg_tr, rec_tr = _execute_finite_burn_helio(
            prop_s, f"Pre-{ga_label} B-Plane Trim", f"tcm_{phase_name}_trim",
            jd_h, r_h, v_h, mass, sol.x, sc, use_main=False,
        )
        segments.append((seg_tr, "sun"))
        maneuvers.append(rec_tr)
        jd_h, r_h, v_h, mass = seg_tr.final_jd, seg_tr.final_r, seg_tr.final_v, seg_tr.final_mass

    seg_mga = prop_s.propagate(
        jd_h, r_h, v_h, (jd_ga_end - jd_h) * SECONDS_PER_DAY,
        mass_kg=mass, phase=phase_name,
        rtol=1e-11, atol=1e-11, dense_step_s=300.0,
    )
    segments.append((seg_mga, "sun"))
    # Measure Mars CA directly from heliocentric flyby segment
    rel_r = np.array([seg_mga.r_km[i] - ephem.mars_heliocentric_state(float(seg_mga.jd_tdb[i]))[0] for i in range(len(seg_mga.jd_tdb))])
    rel_v = np.array([seg_mga.v_kms[i] - ephem.mars_heliocentric_state(float(seg_mga.jd_tdb[i]))[1] for i in range(len(seg_mga.jd_tdb))])
    dists = np.linalg.norm(rel_r, axis=1)
    im = int(np.argmin(dists))
    ca_info = {
        "ca_utc": jd_tdb_to_utc_iso(float(seg_mga.jd_tdb[im])),
        "r_min_km": round(float(dists[im]), 2),
        "alt_km": round(float(dists[im] - R_MARS), 2),
        "r_min_radii": round(float(dists[im] / R_MARS), 3),
        "v_rel_kms": round(float(np.linalg.norm(rel_v[im])), 3),
    }
    return seg_mga.final_jd, seg_mga.final_r, seg_mga.final_v, mass, ca_info


def _build_small_body_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
    mission_id: str,
    name_cn: str,
    name_en: str,
    cospar_id: str,
    launch_utc: str,
    ephem_subdir: str,
    cruise_file: str,
    sc: SpacecraftConfig,
    events_plan: list[dict[str, Any]],
    end_utc: str,
    extra_summary: dict[str, Any] | None = None,
) -> OuterPlanetMissionResult:
    """Unified 8-planet N-body HPOP + 7D finite-burn reconstructor for small-body missions.

    Each item in `events_plan` is one of:
      - {"kind": "burn", "name": str, "phase": str, "burn_utc": str, "target_utc": str,
         "cruise_phase": str, "use_main": bool, "bound_kms": float, "dense_days": float,
         "jettison_kg": float}
      - {"kind": "earth_ga", "key": str, "label": str, "phase": str, "file": str,
         "cruise_phase": str, "jettison_kg": float}
      - {"kind": "mars_ga", "key": str, "label": str, "phase": str, "file": str,
         "cruise_phase": str}
      - {"kind": "coast", "phase": str, "until_utc": str, "dense_days": float,
         "jettison_kg": float}
    """
    ref_dir = EPHEM_BASE / ephem_subdir
    jd_dep, r_dep, v_dep = _parse_horizons_vectors(ref_dir / "horizons_earth_dep_1h.txt")
    jd_cr, r_cr, v_cr = _parse_horizons_vectors(ref_dir / cruise_file)

    jd0 = float(jd_dep[0])
    r0_e = r_dep[0].copy()
    v0_e = v_dep[0].copy()
    c3 = float(np.dot(v0_e, v0_e) - 2.0 * GM_EARTH / np.linalg.norm(r0_e))

    jd_end_sim = min(utc_to_jd_tdb(end_utc), float(jd_cr[-1]))
    ephem.preload_helio_window(jd0 - 15.0, jd_end_sim + 15.0, dt_days=0.5)

    prop_e, prop_s = _make_voyager_propagators(ephem, earth_grav, moon_grav, sc)
    segments: list[tuple[PropagationSegment, str]] = []
    maneuvers: list[ManeuverRecord] = []
    flybys: dict[str, Any] = {}
    mass = sc.mass_kg

    # 1. Geocentric 8x8 Earth Hyperbolic Departure (2 days)
    seg_ed = prop_e.propagate(
        jd0, r0_e, v0_e, 2.0 * SECONDS_PER_DAY,
        mass_kg=mass, phase="earth_departure",
        rtol=1e-11, atol=1e-11, dense_step_s=1800.0,
    )
    segments.append((seg_ed, "earth"))

    jd_h = seg_ed.final_jd
    re_h, ve_h = ephem.earth_heliocentric_state(jd_h)
    r_h = seg_ed.final_r + re_h
    v_h = seg_ed.final_v + ve_h

    # Pre-load GA anchor tables
    ga_cache: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
    for ev in events_plan:
        if ev["kind"] in ("earth_ga", "mars_ga"):
            ga_cache[ev["file"]] = _parse_horizons_vectors(ref_dir / ev["file"])

    # Walk through planned legs
    for idx, ev in enumerate(events_plan):
        kind = ev["kind"]
        if kind == "burn":
            jd_b = utc_to_jd_tdb(ev["burn_utc"])
            if jd_b > jd_h + 1e-4:
                dense_d = float(ev.get("dense_days", 2.0))
                seg_c = prop_s.propagate(
                    jd_h, r_h, v_h, (jd_b - jd_h) * SECONDS_PER_DAY,
                    mass_kg=mass, phase=ev.get("cruise_phase", "heliocentric_cruise"),
                    rtol=1e-11, atol=1e-11, dense_step_s=dense_d * SECONDS_PER_DAY,
                )
                segments.append((seg_c, "sun"))
                jd_h, r_h, v_h = seg_c.final_jd, seg_c.final_r, seg_c.final_v

            if ev.get("jettison_kg", 0.0) > 0.0:
                mass = max(sc.dry_mass_kg + 1.0, mass - float(ev["jettison_kg"]))

            # Target position: either next GA entry anchor or Horizons cruise position at target_utc
            if "target_ga_file" in ev:
                jg, rg, _ = ga_cache[ev["target_ga_file"]]
                si = int(ev.get("target_ga_start_index", 0))
                jd_tgt = float(jg[si])
                if ev.get("target_ga_body") == "mars":
                    rb, _ = ephem.mars_heliocentric_state(jd_tgt)
                else:
                    rb, _ = ephem.earth_heliocentric_state(jd_tgt)
                r_tgt = rb + rg[si]
            else:
                jd_tgt = min(utc_to_jd_tdb(ev["target_utc"]), float(jd_cr[-1]))
                r_tgt, _ = _interp_state(jd_cr, r_cr, v_cr, jd_tgt)

            # Velocity guess from Horizons cruise delta-v if large burn
            _, v_ref_post = _interp_state(jd_cr, r_cr, v_cr, min(jd_h + 2.0, jd_tgt))
            dv_guess = None
            if ev.get("use_main", False):
                dv_raw = v_ref_post - v_h
                if float(np.linalg.norm(dv_raw)) < float(ev.get("bound_kms", 1.5)):
                    dv_guess = dv_raw

            dv_sol = _shoot_helio_to_pos(
                prop_s, jd_h, r_h, v_h, mass, jd_tgt, r_tgt,
                dv_bound_kms=float(ev.get("bound_kms", 1.5)),
                dv_guess=dv_guess,
            )
            seg_b, rec_b = _execute_finite_burn_helio(
                prop_s, ev["name"], ev["phase"],
                jd_h, r_h, v_h, mass, dv_sol, sc,
                use_main=bool(ev.get("use_main", False)),
            )
            segments.append((seg_b, "sun"))
            maneuvers.append(rec_b)
            jd_h, r_h, v_h, mass = seg_b.final_jd, seg_b.final_r, seg_b.final_v, seg_b.final_mass
            print(f"  [{mission_id}] {ev['name']}: dV={rec_b.dv_mag_ms:.2f} m/s, m={mass:.1f} kg", flush=True)

        elif kind == "earth_ga":
            jg, rg, vg = ga_cache[ev["file"]]
            si = int(ev.get("start_index", 0))
            jd_gs, jd_ge = float(jg[si]), float(jg[-1])
            if jd_gs - jd_h > 90.0:
                jd_tcm = jd_gs - 30.0
                seg_pre = prop_s.propagate(
                    jd_h, r_h, v_h, (jd_tcm - jd_h) * SECONDS_PER_DAY,
                    mass_kg=mass, phase=ev.get("cruise_phase", "cruise_to_earth"),
                    rtol=1e-11, atol=1e-11, dense_step_s=3.0 * SECONDS_PER_DAY,
                )
                segments.append((seg_pre, "sun"))
                jd_h, r_h, v_h = seg_pre.final_jd, seg_pre.final_r, seg_pre.final_v
                re_gs, _ = ephem.earth_heliocentric_state(jd_gs)
                dv_pre = _shoot_helio_to_pos(
                    prop_s, jd_h, r_h, v_h, mass, jd_gs, re_gs + rg[si], dv_bound_kms=0.25
                )
                seg_tb, rec_tb = _execute_finite_burn_helio(
                    prop_s, f"Approach TCM ({ev['label']})", f"tcm_{ev['phase']}_app",
                    jd_h, r_h, v_h, mass, dv_pre, sc, use_main=False,
                )
                segments.append((seg_tb, "sun"))
                maneuvers.append(rec_tb)
                jd_h, r_h, v_h, mass = seg_tb.final_jd, seg_tb.final_r, seg_tb.final_v, seg_tb.final_mass
                print(f"  [{mission_id}] Approach TCM ({ev['label']}): dV={rec_tb.dv_mag_ms:.2f} m/s, m={mass:.1f} kg", flush=True)
            if jd_gs > jd_h + 1e-4:
                seg_c = prop_s.propagate(
                    jd_h, r_h, v_h, (jd_gs - jd_h) * SECONDS_PER_DAY,
                    mass_kg=mass, phase=ev.get("cruise_phase", "cruise_to_earth"),
                    rtol=1e-11, atol=1e-11, dense_step_s=2.0 * SECONDS_PER_DAY,
                )
                segments.append((seg_c, "sun"))
                jd_h, r_h, v_h = seg_c.final_jd, seg_c.final_r, seg_c.final_v
            jd_h, r_h, v_h, mass, ca_info = _run_earth_ga_leg(
                prop_e, prop_s, ephem, sc, ev["label"], ev["phase"],
                jd_h, r_h, v_h, mass, jd_ge, rg[-1], vg[si],
                segments, maneuvers, jettison_mass_kg=float(ev.get("jettison_kg", 0.0)),
            )
            flybys[ev["key"]] = ca_info
            print(
                f"  [{mission_id}] {ev['label']}: CA={ca_info['ca_utc']}, "
                f"alt={ca_info['alt_km']:.1f} km, v={ca_info['v_rel_kms']:.2f} km/s",
                flush=True,
            )

        elif kind == "mars_ga":
            jg, rg, vg = ga_cache[ev["file"]]
            jd_gs, jd_ge = float(jg[0]), float(jg[-1])
            if jd_gs - jd_h > 90.0:
                jd_tcm = jd_gs - 30.0
                seg_pre = prop_s.propagate(
                    jd_h, r_h, v_h, (jd_tcm - jd_h) * SECONDS_PER_DAY,
                    mass_kg=mass, phase=ev.get("cruise_phase", "cruise_to_mars"),
                    rtol=1e-11, atol=1e-11, dense_step_s=3.0 * SECONDS_PER_DAY,
                )
                segments.append((seg_pre, "sun"))
                jd_h, r_h, v_h = seg_pre.final_jd, seg_pre.final_r, seg_pre.final_v
                rm_gs, _ = ephem.mars_heliocentric_state(jd_gs)
                dv_pre = _shoot_helio_to_pos(
                    prop_s, jd_h, r_h, v_h, mass, jd_gs, rm_gs + rg[0], dv_bound_kms=0.25
                )
                seg_tb, rec_tb = _execute_finite_burn_helio(
                    prop_s, f"Approach TCM ({ev['label']})", f"tcm_{ev['phase']}_app",
                    jd_h, r_h, v_h, mass, dv_pre, sc, use_main=False,
                )
                segments.append((seg_tb, "sun"))
                maneuvers.append(rec_tb)
                jd_h, r_h, v_h, mass = seg_tb.final_jd, seg_tb.final_r, seg_tb.final_v, seg_tb.final_mass
                print(f"  [{mission_id}] Approach TCM ({ev['label']}): dV={rec_tb.dv_mag_ms:.2f} m/s, m={mass:.1f} kg", flush=True)
            if jd_gs > jd_h + 1e-4:
                seg_c = prop_s.propagate(
                    jd_h, r_h, v_h, (jd_gs - jd_h) * SECONDS_PER_DAY,
                    mass_kg=mass, phase=ev.get("cruise_phase", "cruise_to_mars"),
                    rtol=1e-11, atol=1e-11, dense_step_s=2.0 * SECONDS_PER_DAY,
                )
                segments.append((seg_c, "sun"))
                jd_h, r_h, v_h = seg_c.final_jd, seg_c.final_r, seg_c.final_v
            jd_h, r_h, v_h, mass, ca_info = _run_mars_ga_leg(
                prop_s, ephem, sc, ev["label"], ev["phase"],
                jd_h, r_h, v_h, mass, jd_ge, rg[-1], vg[0],
                segments, maneuvers,
            )
            flybys[ev["key"]] = ca_info
            print(
                f"  [{mission_id}] {ev['label']}: CA={ca_info['ca_utc']}, "
                f"alt={ca_info['alt_km']:.1f} km, v={ca_info['v_rel_kms']:.2f} km/s",
                flush=True,
            )

        elif kind == "coast":
            if ev.get("jettison_kg", 0.0) > 0.0:
                mass = max(sc.dry_mass_kg + 1.0, mass - float(ev["jettison_kg"]))
            jd_u = min(utc_to_jd_tdb(ev["until_utc"]), jd_end_sim)
            if jd_u > jd_h + 1e-4:
                dense_d = float(ev.get("dense_days", 2.0))
                seg_c = prop_s.propagate(
                    jd_h, r_h, v_h, (jd_u - jd_h) * SECONDS_PER_DAY,
                    mass_kg=mass, phase=ev["phase"],
                    rtol=1e-11, atol=1e-11, dense_step_s=dense_d * SECONDS_PER_DAY,
                )
                segments.append((seg_c, "sun"))
                jd_h, r_h, v_h = seg_c.final_jd, seg_c.final_r, seg_c.final_v

    # Final coast to end_utc if needed
    if jd_end_sim > jd_h + 1e-4:
        seg_fin = prop_s.propagate(
            jd_h, r_h, v_h, (jd_end_sim - jd_h) * SECONDS_PER_DAY,
            mass_kg=mass, phase="final_cruise",
            rtol=1e-11, atol=1e-11, dense_step_s=2.0 * SECONDS_PER_DAY,
        )
        segments.append((seg_fin, "sun"))
        jd_h, r_h, v_h = seg_fin.final_jd, seg_fin.final_r, seg_fin.final_v

    total_dv = sum(m.dv_mag_ms for m in maneuvers)
    summary: dict[str, Any] = {
        "mission_id": mission_id,
        "name_cn": name_cn,
        "name_en": name_en,
        "cospar_id": cospar_id,
        "launch_utc": launch_utc,
        "end_utc": jd_tdb_to_utc_iso(jd_h),
        "c3_km2_s2": round(c3, 3),
        "total_tof_days": round(jd_h - jd0, 2),
        "initial_mass_kg": round(sc.mass_kg, 2),
        "dry_mass_kg": round(sc.dry_mass_kg, 2),
        "final_mass_kg": round(mass, 2),
        "propellant_margin_kg": round(mass - sc.dry_mass_kg, 2),
        "total_dv_ms": round(total_dv, 2),
        "converged": bool(mass > sc.dry_mass_kg),
        "flybys": flybys,
        "maneuvers": [maneuver_to_dict(m) for m in maneuvers],
    }
    if extra_summary:
        summary.update(extra_summary)

    return OuterPlanetMissionResult(
        mission_id=mission_id,
        name_cn=name_cn,
        name_en=name_en,
        launch_utc=launch_utc,
        end_utc=jd_tdb_to_utc_iso(jd_h),
        converged=bool(mass > sc.dry_mass_kg),
        sc_config=sc,
        segments=segments,
        maneuvers=maneuvers,
        summary=summary,
    )


# ---------------------------------------------------------------------------
# 1. DART & LICIACube (2021-11-24 -> 2022-09-26 Dimorphos Kinetic Impact)
# ---------------------------------------------------------------------------

def run_dart_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> OuterPlanetMissionResult:
    sc = SpacecraftConfig(
        mass_kg=610.0,           # NASA NTRS 20220006875 / 20230015804 (incl. 14 kg LICIACube)
        dry_mass_kg=500.0,       # Derived dry mass bound (impact mass 579.4 kg)
        area_m2=22.0,            # 22 m^2 ROSA solar arrays (NTRS 20230015804)
        cr=1.35,                 # Engineering estimate
        cd=2.2,
        isp_s=220.0,             # Aerojet Rocketdyne MR-103G hydrazine (206-227 s)
        main_thrust_n=10.0,      # 12x MR-103G (~1 N each) axial cluster
        tcm_thrust_n=4.0,
        tcm_isp_s=220.0,
        engine_name="12x MR-103G Hydrazine Thrusters (N2H4, + NEXT-C Demo)",
    )
    plan = [
        {
            "kind": "burn", "name": "TCM-1 (Early Cruise Correction)", "phase": "tcm_1",
            "burn_utc": "2022-01-15T00:00:00Z", "target_utc": "2022-06-15T00:00:00Z",
            "cruise_phase": "cruise_to_didymos", "use_main": False, "bound_kms": 0.15, "dense_days": 1.0,
        },
        {
            "kind": "burn", "name": "TCM-4 (Didymos Optical Approach)", "phase": "tcm_4",
            "burn_utc": "2022-06-15T00:00:00Z", "target_utc": "2022-09-11T23:14:00Z",
            "cruise_phase": "didymos_approach", "use_main": False, "bound_kms": 0.15, "dense_days": 1.0,
        },
        {
            "kind": "burn", "name": "TCM-6 / Terminal SMART Nav Trim (Post-LICIACube Sep)", "phase": "tcm_terminal",
            "burn_utc": "2022-09-11T23:14:00Z", "target_utc": "2022-09-26T23:00:00Z",
            "cruise_phase": "terminal_approach", "use_main": False, "bound_kms": 0.15, "dense_days": 0.25,
            "jettison_kg": 14.0,  # LICIACube 6U CubeSat separation at T-15d
        },
        {
            "kind": "coast", "phase": "terminal_impact", "until_utc": "2022-09-26T23:00:00Z", "dense_days": 0.25,
        },
    ]
    res = _build_small_body_mission(
        ephem, earth_grav, moon_grav,
        mission_id="DART",
        name_cn="双小行星重定向测试 (DART)",
        name_en="DART & LICIACube",
        cospar_id="2021-110A",
        launch_utc="2021-11-24T06:21:02Z",
        ephem_subdir="dart",
        cruise_file="horizons_helio_cruise_1d.txt",
        sc=sc,
        events_plan=plan,
        end_utc="2022-09-26T23:00:00Z",
    )
    # Measure terminal impact relative velocity against Didymos barycenter
    jd_d, r_d, v_d = _parse_horizons_vectors(EPHEM_BASE / "dart" / "horizons_didymos_impact_1h.txt")
    seg_last = res.segments[-1][0]
    jd_imp = float(seg_last.final_jd)
    rd_i, vd_i = _interp_state(jd_d, r_d, v_d, jd_imp)
    res.summary["flybys"]["dimorphos_impact"] = {
        "ca_utc": jd_tdb_to_utc_iso(jd_imp),
        "r_min_km": round(float(np.linalg.norm(seg_last.final_r - rd_i)), 2),
        "r_min_radii": round(float(np.linalg.norm(seg_last.final_r - rd_i) / 0.39), 2),
        "v_rel_kms": round(float(np.linalg.norm(seg_last.final_v - vd_i)), 3),
    }
    return res


# ---------------------------------------------------------------------------
# 2. Hera (2024-10-07 -> 2026-12-20 Mars GA + Didymos Rendezvous)
# ---------------------------------------------------------------------------

def run_hera_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> OuterPlanetMissionResult:
    sc = SpacecraftConfig(
        mass_kg=1081.0,          # ESA Hera Media Kit (Nov 2026)
        dry_mass_kg=696.0,       # Dry mass (ESA/KeepTrack)
        area_m2=14.0,            # 14 m^2 dual solar wings (ESA Media Kit Nov 2026)
        cr=1.35,                 # Engineering estimate
        cd=2.2,
        isp_s=295.0,             # Bipropellant 10 N OCT (engineering estimate)
        main_thrust_n=30.0,      # 3x 10 N OCT simultaneous firing (ESA Media Kit)
        tcm_thrust_n=20.0,
        tcm_isp_s=295.0,
        engine_name="6x 10 N Bipropellant OCT (30 N Active Cluster, MMH/MON)",
    )
    plan = [
        {
            "kind": "burn", "name": "DSM-1 (Mars Transfer)", "phase": "dsm_1",
            "burn_utc": "2024-11-06T00:00:00Z", "target_ga_file": "horizons_mga_mars_15m.txt",
            "target_ga_body": "mars", "cruise_phase": "cruise_to_mars",
            "use_main": True, "bound_kms": 0.40, "dense_days": 1.0,
        },
        {
            "kind": "mars_ga", "key": "mars_mga", "label": "Mars Gravity Assist",
            "phase": "mars_flyby", "file": "horizons_mga_mars_15m.txt",
            "cruise_phase": "cruise_to_mars",
        },
        {
            "kind": "burn", "name": "DSM-2 (Didymos Transfer)", "phase": "dsm_2",
            "burn_utc": "2026-02-26T00:00:00Z", "target_utc": "2026-10-08T00:00:00Z",
            "cruise_phase": "mars_to_didymos", "use_main": True, "bound_kms": 0.65, "dense_days": 2.0,
        },
        {
            "kind": "burn", "name": "BRM-1 (Didymos Arrival Braking 1)", "phase": "brm_1",
            "burn_utc": "2026-10-08T00:00:00Z", "target_utc": "2026-10-22T00:00:00Z",
            "cruise_phase": "didymos_approach", "use_main": True, "bound_kms": 0.45, "dense_days": 1.0,
        },
        {
            "kind": "burn", "name": "BRM-2 / TRM (Didymos Rendezvous)", "phase": "brm_2",
            "burn_utc": "2026-10-22T00:00:00Z", "target_utc": "2026-12-20T00:00:00Z",
            "cruise_phase": "didymos_rendezvous", "use_main": True, "bound_kms": 0.30, "dense_days": 1.0,
        },
        {
            "kind": "coast", "phase": "didymos_rendezvous", "until_utc": "2026-12-20T00:00:00Z", "dense_days": 1.0,
        },
    ]
    return _build_small_body_mission(
        ephem, earth_grav, moon_grav,
        mission_id="HERA",
        name_cn="赫拉号 (Hera)",
        name_en="ESA Hera",
        cospar_id="2024-180A",
        launch_utc="2024-10-07T14:52:11Z",
        ephem_subdir="hera",
        cruise_file="horizons_helio_cruise_2d.txt",
        sc=sc,
        events_plan=plan,
        end_utc="2026-12-20T00:00:00Z",
    )


# ---------------------------------------------------------------------------
# 3. OSIRIS-REx / OSIRIS-APEX (2016-09-08 -> 2029-06-25 Bennu + Apophis)
# ---------------------------------------------------------------------------

def run_osiris_rex_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> OuterPlanetMissionResult:
    sc = SpacecraftConfig(
        mass_kg=2110.0,          # NASA Press Kit / Wikipedia
        dry_mass_kg=834.0,       # 880 kg launch dry - 46 kg SRC jettisoned in 2023
        area_m2=12.0,            # NTRS 20150021375 canonical projected area
        cr=1.40,                 # NTRS 20150021375
        cd=2.2,
        isp_s=230.0,             # 4x MR-107S hydrazine monopropellant (est.)
        main_thrust_n=888.0,     # 4x 222 N MR-107S
        tcm_thrust_n=132.0,      # 6x 22 N MR-106L
        tcm_isp_s=228.0,
        engine_name="4x MR-107S (888 N) + 6x MR-106L Hydrazine Monopropellant",
    )
    plan = [
        {
            "kind": "burn", "name": "DSM-1 (Earth Return Targeting)", "phase": "dsm_1",
            "burn_utc": "2016-12-28T00:00:00Z", "target_ga_file": "horizons_ega1_earth_15m.txt",
            "target_ga_body": "earth", "cruise_phase": "outbound_cruise",
            "use_main": True, "bound_kms": 0.75, "dense_days": 2.0,
        },
        {
            "kind": "earth_ga", "key": "earth_ega1", "label": "Earth Gravity Assist 1",
            "phase": "earth_ega1", "file": "horizons_ega1_earth_15m.txt",
            "cruise_phase": "outbound_cruise",
        },
        {
            "kind": "burn", "name": "AAM-1 (Bennu Approach Braking)", "phase": "aam_bennu",
            "burn_utc": "2018-10-15T00:00:00Z", "target_utc": "2018-12-03T00:00:00Z",
            "cruise_phase": "cruise_to_bennu", "use_main": True, "bound_kms": 0.70, "dense_days": 2.0,
        },
        {
            "kind": "burn", "name": "Bennu Rendezvous Insertion", "phase": "bennu_insertion",
            "burn_utc": "2018-12-03T00:00:00Z", "target_utc": "2020-02-01T00:00:00Z",
            "cruise_phase": "bennu_proximity", "use_main": True, "bound_kms": 0.40, "dense_days": 3.0,
        },
        {
            "kind": "burn", "name": "Bennu Station-Keeping & TAG Phase Trim", "phase": "bennu_tag_trim",
            "burn_utc": "2020-02-01T00:00:00Z", "target_utc": "2021-05-10T00:00:00Z",
            "cruise_phase": "bennu_proximity", "use_main": False, "bound_kms": 0.10, "dense_days": 3.0,
        },
        {
            "kind": "burn", "name": "Bennu Departure Burn (Earth Return)", "phase": "bennu_departure",
            "burn_utc": "2021-05-10T20:00:00Z", "target_ga_file": "horizons_return_earth_15m.txt",
            "target_ga_body": "earth", "target_ga_start_index": 30, "cruise_phase": "bennu_proximity",
            "use_main": True, "bound_kms": 0.65, "dense_days": 3.0,
        },
        {
            "kind": "earth_ga", "key": "earth_return", "label": "Earth Sample Return & SRC Release",
            "phase": "earth_return_flyby", "file": "horizons_return_earth_15m.txt",
            "start_index": 30, "cruise_phase": "earth_return_cruise", "jettison_kg": 46.0,
        },
        {
            "kind": "burn", "name": "APEX Divert & Perihelion Targeting", "phase": "apex_dsm1",
            "burn_utc": "2024-07-17T00:00:00Z", "target_ga_file": "horizons_apex_ega1_15m.txt",
            "target_ga_body": "earth", "cruise_phase": "apex_perihelion_cruise",
            "use_main": False, "bound_kms": 0.25, "dense_days": 3.0,
        },
        {
            "kind": "earth_ga", "key": "apex_ega1", "label": "APEX Earth Gravity Assist 1",
            "phase": "apex_ega1", "file": "horizons_apex_ega1_15m.txt",
            "cruise_phase": "apex_perihelion_cruise",
        },
        {
            "kind": "burn", "name": "APEX DSM-2 (EGA-2 Targeting)", "phase": "apex_dsm2",
            "burn_utc": "2026-10-07T00:00:00Z", "target_ga_file": "horizons_apex_ega2_30m.txt",
            "target_ga_body": "earth", "cruise_phase": "apex_cruise",
            "use_main": False, "bound_kms": 0.20, "dense_days": 3.0,
        },
        {
            "kind": "earth_ga", "key": "apex_ega2", "label": "APEX Earth Flyby 2",
            "phase": "apex_ega2", "file": "horizons_apex_ega2_30m.txt",
            "cruise_phase": "apex_cruise",
        },
        {
            "kind": "burn", "name": "APEX DSM-3 (Apophis EGA-3 Targeting)", "phase": "apex_dsm3",
            "burn_utc": "2027-06-28T00:00:00Z", "target_ga_file": "horizons_apex_ega3_15m.txt",
            "target_ga_body": "earth", "cruise_phase": "apex_to_ega3",
            "use_main": True, "bound_kms": 0.45, "dense_days": 3.0,
        },
        {
            "kind": "earth_ga", "key": "apex_ega3", "label": "APEX Earth Gravity Assist 3",
            "phase": "apex_ega3", "file": "horizons_apex_ega3_15m.txt",
            "cruise_phase": "apex_to_ega3",
        },
        {
            "kind": "burn", "name": "Apophis Rendezvous Braking", "phase": "apophis_arrival",
            "burn_utc": "2029-04-22T00:00:00Z", "target_utc": "2029-06-25T00:00:00Z",
            "cruise_phase": "apex_to_apophis", "use_main": True, "bound_kms": 0.45, "dense_days": 2.0,
        },
        {
            "kind": "coast", "phase": "apophis_rendezvous", "until_utc": "2029-06-25T00:00:00Z", "dense_days": 2.0,
        },
    ]
    return _build_small_body_mission(
        ephem, earth_grav, moon_grav,
        mission_id="OSIRIS_REX",
        name_cn="奥西里斯-REx / APEX",
        name_en="OSIRIS-REx / OSIRIS-APEX",
        cospar_id="2016-055A",
        launch_utc="2016-09-08T23:05:00Z",
        ephem_subdir="osiris_rex",
        cruise_file="horizons_helio_cruise_5d.txt",
        sc=sc,
        events_plan=plan,
        end_utc="2029-06-25T00:00:00Z",
    )


# ---------------------------------------------------------------------------
# 4. Stardust / Stardust-NExT (1999-02-07 -> 2011-03-12 Wild 2 + Tempel 1)
# ---------------------------------------------------------------------------

def run_stardust_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> OuterPlanetMissionResult:
    sc = SpacecraftConfig(
        mass_kg=385.0,           # NASA Press Kit (305.4 kg dry incl. 45.8 kg SRC + 80 kg N2H4)
        dry_mass_kg=259.6,       # Post-SRC-release bus dry mass (305.4 - 45.8 kg)
        area_m2=6.5,             # Engineering estimate (dual Whipple-shielded arrays)
        cr=1.35,
        cd=2.2,
        isp_s=225.0,             # 8x 4.41 N hydrazine monopropellant (est.)
        main_thrust_n=35.3,      # 8x 4.41 N
        tcm_thrust_n=17.6,       # 4x 4.41 N
        tcm_isp_s=225.0,
        engine_name="8x 4.41 N + 8x 1 N Hydrazine Monopropellant (N2H4)",
    )
    plan = [
        {
            "kind": "burn", "name": "DSM-1 (Earth GA-1 Targeting)", "phase": "dsm_1",
            "burn_utc": "2000-01-18T00:00:00Z", "target_ga_file": "horizons_ega1_earth_15m.txt",
            "target_ga_body": "earth", "cruise_phase": "outbound_loop1",
            "use_main": True, "bound_kms": 0.40, "dense_days": 2.0,
        },
        {
            "kind": "earth_ga", "key": "earth_ega1", "label": "Earth Gravity Assist 1",
            "phase": "earth_ega1", "file": "horizons_ega1_earth_15m.txt",
            "cruise_phase": "outbound_loop1",
        },
        {
            "kind": "burn", "name": "DSM-2 (81P/Wild 2 Targeting)", "phase": "dsm_2",
            "burn_utc": "2003-06-17T00:00:00Z", "target_ga_file": "horizons_return_earth_15m.txt",
            "target_ga_body": "earth", "target_ga_start_index": 26, "cruise_phase": "wild2_encounter_loop",
            "use_main": True, "bound_kms": 0.35, "dense_days": 3.0,
        },
        {
            "kind": "earth_ga", "key": "earth_return", "label": "Earth Sample Return & SRC Release",
            "phase": "earth_return_flyby", "file": "horizons_return_earth_15m.txt",
            "start_index": 26, "cruise_phase": "earth_return_cruise", "jettison_kg": 45.8,
        },
        {
            "kind": "burn", "name": "NExT Divert & DSM-3 (EGA-2 Targeting)", "phase": "next_dsm3",
            "burn_utc": "2007-11-18T00:00:00Z", "target_ga_file": "horizons_ega2_earth_15m.txt",
            "target_ga_body": "earth", "cruise_phase": "next_phasing_loop",
            "use_main": True, "bound_kms": 0.30, "dense_days": 3.0,
        },
        {
            "kind": "earth_ga", "key": "earth_ega2", "label": "NExT Earth Gravity Assist 2",
            "phase": "earth_ega2", "file": "horizons_ega2_earth_15m.txt",
            "cruise_phase": "next_phasing_loop",
        },
        {
            "kind": "burn", "name": "NExT TCM (9P/Tempel 1 Targeting)", "phase": "next_tcm",
            "burn_utc": "2010-02-17T00:00:00Z", "target_utc": "2011-02-15T04:39:00Z",
            "cruise_phase": "cruise_to_tempel1", "use_main": False, "bound_kms": 0.25, "dense_days": 3.0,
        },
        {
            "kind": "coast", "phase": "tempel1_flyby", "until_utc": "2011-03-12T00:00:00Z", "dense_days": 2.0,
        },
    ]
    return _build_small_body_mission(
        ephem, earth_grav, moon_grav,
        mission_id="STARDUST",
        name_cn="星尘号 (Stardust-NExT)",
        name_en="Stardust / Stardust-NExT",
        cospar_id="1999-003A",
        launch_utc="1999-02-07T21:04:15Z",
        ephem_subdir="stardust",
        cruise_file="horizons_helio_cruise_5d.txt",
        sc=sc,
        events_plan=plan,
        end_utc="2011-03-12T00:00:00Z",
    )


# ---------------------------------------------------------------------------
# 5. Rosetta & Philae (2004-03-02 -> 2016-09-30 3E+1M + Steins/Lutetia/67P)
# ---------------------------------------------------------------------------

def run_rosetta_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> OuterPlanetMissionResult:
    sc = SpacecraftConfig(
        mass_kg=3000.0,          # ESA Media Factsheet (1,670 kg prop + 1,230 kg orbiter + 100 kg Philae)
        dry_mass_kg=1230.0,      # Post-Philae orbiter dry mass
        area_m2=64.0,            # 64 m^2 dual 14 m solar wings (ESA Media Factsheet)
        cr=1.35,
        cd=2.2,
        isp_s=292.0,             # Astrium/ArianeGroup 10 N bipropellant nominal Isp
        main_thrust_n=40.0,      # 4x 10 N active axial cluster
        tcm_thrust_n=20.0,
        tcm_isp_s=292.0,
        engine_name="24x 10 N ArianeGroup Bipropellant Thrusters (MMH/MON)",
    )
    plan = [
        {
            "kind": "burn", "name": "DSM-1 (Earth GA-1 Targeting)", "phase": "dsm_1",
            "burn_utc": "2004-05-10T00:00:00Z", "target_ga_file": "horizons_ega1_earth_15m.txt",
            "target_ga_body": "earth", "cruise_phase": "cruise_to_ega1",
            "use_main": True, "bound_kms": 0.35, "dense_days": 2.0,
        },
        {
            "kind": "earth_ga", "key": "earth_ega1", "label": "Earth Gravity Assist 1",
            "phase": "earth_ega1", "file": "horizons_ega1_earth_15m.txt",
            "cruise_phase": "cruise_to_ega1",
        },
        {
            "kind": "burn", "name": "TCM (Mars GA Targeting)", "phase": "tcm_mars",
            "burn_utc": "2006-09-29T00:00:00Z", "target_ga_file": "horizons_mga_mars_15m.txt",
            "target_ga_body": "mars", "cruise_phase": "cruise_to_mars",
            "use_main": False, "bound_kms": 0.15, "dense_days": 3.0,
        },
        {
            "kind": "mars_ga", "key": "mars_mga", "label": "Mars Gravity Assist (250 km)",
            "phase": "mars_flyby", "file": "horizons_mga_mars_15m.txt",
            "cruise_phase": "cruise_to_mars",
        },
        {
            "kind": "burn", "name": "TCM (Earth GA-2 Targeting)", "phase": "tcm_ega2",
            "burn_utc": "2007-06-01T00:00:00Z", "target_ga_file": "horizons_ega2_earth_15m.txt",
            "target_ga_body": "earth", "cruise_phase": "mars_to_ega2",
            "use_main": False, "bound_kms": 0.15, "dense_days": 2.0,
        },
        {
            "kind": "earth_ga", "key": "earth_ega2", "label": "Earth Gravity Assist 2",
            "phase": "earth_ega2", "file": "horizons_ega2_earth_15m.txt",
            "cruise_phase": "mars_to_ega2",
        },
        {
            "kind": "burn", "name": "TCM (Steins Flyby & EGA-3 Targeting)", "phase": "tcm_ega3",
            "burn_utc": "2008-10-01T00:00:00Z", "target_ga_file": "horizons_ega3_earth_15m.txt",
            "target_ga_body": "earth", "cruise_phase": "steins_to_ega3",
            "use_main": False, "bound_kms": 0.15, "dense_days": 3.0,
        },
        {
            "kind": "earth_ga", "key": "earth_ega3", "label": "Earth Gravity Assist 3",
            "phase": "earth_ega3", "file": "horizons_ega3_earth_15m.txt",
            "cruise_phase": "steins_to_ega3",
        },
        {
            "kind": "burn", "name": "DSM-2 (Pre-Hibernation Deep-Space Maneuver)", "phase": "dsm_hibernation",
            "burn_utc": "2011-01-21T00:00:00Z", "target_utc": "2014-05-21T00:00:00Z",
            "cruise_phase": "lutetia_and_hibernation", "use_main": True, "bound_kms": 1.20, "dense_days": 4.0,
        },
        {
            "kind": "burn", "name": "OCM-2 (67P Rendezvous Braking 1)", "phase": "ocm_rendezvous_1",
            "burn_utc": "2014-05-21T00:00:00Z", "target_utc": "2014-06-04T00:00:00Z",
            "cruise_phase": "hibernation_wakeup", "use_main": True, "bound_kms": 0.65, "dense_days": 2.0,
        },
        {
            "kind": "burn", "name": "OCM-3/4 (67P Rendezvous Braking 2)", "phase": "ocm_rendezvous_2",
            "burn_utc": "2014-06-04T00:00:00Z", "target_utc": "2014-07-02T00:00:00Z",
            "cruise_phase": "comet_67p_approach", "use_main": True, "bound_kms": 0.65, "dense_days": 2.0,
        },
        {
            "kind": "burn", "name": "OCM-5/Final (67P Arrival Match)", "phase": "ocm_rendezvous_3",
            "burn_utc": "2014-07-02T00:00:00Z", "target_utc": "2014-08-06T09:00:00Z",
            "cruise_phase": "comet_67p_approach", "use_main": True, "bound_kms": 0.40, "dense_days": 1.0,
        },
        {
            "kind": "burn", "name": "67P Escort Orbit Insertion & Philae Sep", "phase": "comet_escort_ins",
            "burn_utc": "2014-08-06T09:00:00Z", "target_utc": "2015-08-13T00:00:00Z",
            "cruise_phase": "comet_67p_escort", "use_main": False, "bound_kms": 0.25, "dense_days": 3.0,
            "jettison_kg": 100.0,  # Philae lander (2014-11-12)
        },
        {
            "kind": "burn", "name": "67P Perihelion Escort Trim", "phase": "comet_escort_trim",
            "burn_utc": "2015-08-13T00:00:00Z", "target_utc": "2016-09-30T00:00:00Z",
            "cruise_phase": "comet_67p_escort", "use_main": False, "bound_kms": 0.15, "dense_days": 3.0,
        },
        {
            "kind": "coast", "phase": "comet_67p_escort", "until_utc": "2016-09-30T00:00:00Z", "dense_days": 3.0,
        },
    ]
    return _build_small_body_mission(
        ephem, earth_grav, moon_grav,
        mission_id="ROSETTA",
        name_cn="罗塞塔号与菲莱号",
        name_en="Rosetta & Philae",
        cospar_id="2004-006A",
        launch_utc="2004-03-02T07:17:51Z",
        ephem_subdir="rosetta",
        cruise_file="horizons_helio_cruise_5d.txt",
        sc=sc,
        events_plan=plan,
        end_utc="2016-09-30T00:00:00Z",
    )


# ---------------------------------------------------------------------------
# 6. Lucy (2021-10-16 -> 2033-03-10 3E GA + Dinkinesh/Donaldjohanson/Trojans)
# ---------------------------------------------------------------------------

def run_lucy_mission(
    ephem: DE440Ephemeris,
    earth_grav: SphericalHarmonicsGravity,
    moon_grav: SphericalHarmonicsGravity,
) -> OuterPlanetMissionResult:
    sc = SpacecraftConfig(
        mass_kg=1550.0,          # NASA NSSDCA / JPL Horizons -49
        dry_mass_kg=821.0,       # NASA NSSDCA / JPL Horizons -49
        area_m2=83.7,            # Dual 7.3 m circular UltraFlex solar arrays
        cr=1.35,
        cd=2.2,
        isp_s=324.0,             # Nammo LEROS 1c bipropellant main engine
        main_thrust_n=458.0,     # LEROS 1c
        tcm_thrust_n=132.0,      # 6x 22 N MR-106L
        tcm_isp_s=230.0,
        engine_name="Nammo LEROS 1c (458 N, MON/N2H4) + 6x MR-106L TCM",
    )
    plan = [
        {
            "kind": "burn", "name": "DSM-1 / TCM-03 (EGA-1 Targeting)", "phase": "dsm_1",
            "burn_utc": "2022-05-01T00:00:00Z", "target_ga_file": "horizons_ega1_earth_15m.txt",
            "target_ga_body": "earth", "cruise_phase": "cruise_to_ega1",
            "use_main": False, "bound_kms": 0.25, "dense_days": 2.0,
        },
        {
            "kind": "earth_ga", "key": "earth_ega1", "label": "Earth Gravity Assist 1",
            "phase": "earth_ega1", "file": "horizons_ega1_earth_15m.txt",
            "cruise_phase": "cruise_to_ega1",
        },
        {
            "kind": "burn", "name": "DSM-2 (899 m/s, Post-Dinkinesh EGA-2 Transfer)", "phase": "dsm_2",
            "burn_utc": "2024-02-03T12:00:00Z", "target_ga_file": "horizons_ega2_earth_15m.txt",
            "target_ga_body": "earth", "cruise_phase": "dinkinesh_loop",
            "use_main": True, "bound_kms": 1.25, "dense_days": 3.0,
        },
        {
            "kind": "earth_ga", "key": "earth_ega2", "label": "Earth Gravity Assist 2",
            "phase": "earth_ega2", "file": "horizons_ega2_earth_15m.txt",
            "cruise_phase": "dinkinesh_loop",
        },
        {
            "kind": "burn", "name": "DSM-3 (313 m/s, L4 Eurybates Targeting)", "phase": "dsm_3",
            "burn_utc": "2027-04-03T23:30:00Z", "target_utc": "2027-09-28T17:00:00Z",
            "cruise_phase": "donaldjohanson_to_l4", "use_main": True, "bound_kms": 0.55, "dense_days": 4.0,
        },
        {
            "kind": "burn", "name": "DSM-4 (123 m/s, Leucus Targeting)", "phase": "dsm_4",
            "burn_utc": "2027-09-28T17:00:00Z", "target_utc": "2028-07-01T17:00:00Z",
            "cruise_phase": "l4_trojan_tour", "use_main": True, "bound_kms": 0.35, "dense_days": 3.0,
        },
        {
            "kind": "burn", "name": "DSM-5 (279 m/s, Orus Targeting)", "phase": "dsm_5",
            "burn_utc": "2028-07-01T17:00:00Z", "target_utc": "2028-11-25T21:00:00Z",
            "cruise_phase": "l4_trojan_tour", "use_main": True, "bound_kms": 0.50, "dense_days": 3.0,
        },
        {
            "kind": "burn", "name": "TCM-33 (65 m/s, EGA-3 Targeting)", "phase": "tcm_33",
            "burn_utc": "2028-11-25T21:00:00Z", "target_ga_file": "horizons_ega3_earth_15m.txt",
            "target_ga_body": "earth", "cruise_phase": "l4_to_ega3",
            "use_main": True, "bound_kms": 0.30, "dense_days": 4.0,
        },
        {
            "kind": "earth_ga", "key": "earth_ega3", "label": "Earth Gravity Assist 3 (to L5)",
            "phase": "earth_ega3", "file": "horizons_ega3_earth_15m.txt",
            "cruise_phase": "l4_to_ega3",
        },
        {
            "kind": "burn", "name": "TCM-37a (Patroclus-Menoetius L5 Targeting)", "phase": "tcm_37a",
            "burn_utc": "2031-06-26T17:00:00Z", "target_utc": "2033-03-02T00:00:00Z",
            "cruise_phase": "cruise_to_l5_patroclus", "use_main": False, "bound_kms": 0.25, "dense_days": 4.0,
        },
        {
            "kind": "coast", "phase": "l5_patroclus_flyby", "until_utc": "2033-03-10T00:00:00Z", "dense_days": 3.0,
        },
    ]
    return _build_small_body_mission(
        ephem, earth_grav, moon_grav,
        mission_id="LUCY",
        name_cn="露西号 (Lucy)",
        name_en="NASA Lucy",
        cospar_id="2021-093A",
        launch_utc="2021-10-16T09:34:00Z",
        ephem_subdir="lucy",
        cruise_file="horizons_helio_cruise_5d.txt",
        sc=sc,
        events_plan=plan,
        end_utc="2033-03-10T00:00:00Z",
    )


SMALL_BODY_RUNNERS = {
    "DART": run_dart_mission,
    "HERA": run_hera_mission,
    "OSIRIS_REX": run_osiris_rex_mission,
    "STARDUST": run_stardust_mission,
    "ROSETTA": run_rosetta_mission,
    "LUCY": run_lucy_mission,
}
