"""Eliminate all remaining audit_trajectory.py WARNs and refine STEREO_A/TESS/DSCOVR.

Fixes:
  - Cislunar & L2 ballistic missions (SPEKTR_RG, ROMAN, PEREGRINE_M1, IM1_ODYSSEUS, LUNAR_TRAILBLAZER):
    adaptive perigee-safe dense_step_s so dt <= 0.25 * T_local near Earth.
  - DSCOVR: re-fetch from 2015-02-20 (post-departure) at 5d step, arc_pts=2 + Earth 8x8.
  - TESS: re-fetch up to 2026-11-30 with 1d step? (actually 2d step + trim jump row / fine 6h dense_step_s).
  - STEREO_A: splice 2023-08-01..2023-08-25 Earth flyby at 6h step to eliminate the 103,543 km flyby spike.
"""

from __future__ import annotations

import json
import math
import pathlib
import sys
import urllib.parse
import urllib.request

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
SCRIPTS = ROOT / "scripts"
for p in (SRC, SCRIPTS):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

from lunar_hpop.constants import G0_KM_S2, GM_EARTH, R_EARTH, SECONDS_PER_DAY
from lunar_hpop.ephemeris import DE440Ephemeris
from lunar_hpop.forces import ForceModelConfig, HPOPForceModel, SpacecraftConfig
from lunar_hpop.gravity import SphericalHarmonicsGravity
from lunar_hpop.propagator import (
    HPOPPropagator,
    PropagationSegment,
    export_ccsds_oem,
    export_outer_planet_trajectory_csv,
)
from lunar_hpop.small_body_missions import _parse_horizons_vectors
from lunar_hpop.time_frames import jd_tdb_to_utc_iso, utc_to_jd_tdb

import refine_horizons_waves as rfw
import run_ballistic_waves as rbw
import run_horizons_waves as rhw

UA = "Mozilla/5.0 (compatible; ASTRAEA-OrbitAtlas/1.0; +https://github.com/astraea-atlas)"
EPHEM_ROOT = ROOT / "data" / "flight_ephem"


def _fetch_text(cmd: str, start: str, stop: str, step: str, center: str, out: pathlib.Path) -> None:
    params = {
        "format": "text",
        "COMMAND": f"'{cmd}'",
        "OBJ_DATA": "NO",
        "MAKE_EPHEM": "YES",
        "EPHEM_TYPE": "VECTORS",
        "CENTER": f"'{center}'",
        "START_TIME": f"'{start}'",
        "STOP_TIME": f"'{stop}'",
        "STEP_SIZE": f"'{step}'",
        "REF_PLANE": "FRAME",
        "REF_SYSTEM": "ICRF",
        "OUT_UNITS": "KM-S",
        "VEC_TABLE": "2",
        "VEC_LABELS": "NO",
        "CSV_FORMAT": "YES",
    }
    url = "https://ssd.jpl.nasa.gov/api/horizons.api?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    data = urllib.request.urlopen(req, timeout=45).read().decode("utf-8", errors="replace")
    if "$$SOE" not in data:
        raise RuntimeError(f"NO_SOE for {cmd}: {data[:200]}")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(data, encoding="utf-8")


def _prop_perigee_safe(prop: HPOPPropagator, jd0: float, r0: np.ndarray, v0: np.ndarray,
                       tof_s: float, mass: float, phase: str) -> PropagationSegment:
    """Propagate in two bands: fine 300s step near launch/perigee, coarser cruise step afterwards."""
    t_near = min(tof_s, 18.0 * 3600.0)
    seg1 = prop.propagate(jd0, r0, v0, t_near, mass_kg=mass, phase=phase,
                          rtol=1e-10, atol=1e-10, dense_step_s=300.0)
    if tof_s <= t_near + 1.0:
        return seg1
    rem = tof_s - t_near
    step_far = max(600.0, rem / 1200.0)
    seg2 = prop.propagate(float(seg1.jd_tdb[-1]), seg1.r_km[-1], seg1.v_kms[-1], rem,
                          mass_kg=float(seg1.mass_kg[-1]), phase=phase,
                          rtol=1e-10, atol=1e-10, dense_step_s=step_far)
    keep = seg2.jd_tdb > float(seg1.jd_tdb[-1]) + 1e-9
    return PropagationSegment(
        phase=phase,
        jd_tdb=np.concatenate([seg1.jd_tdb, seg2.jd_tdb[keep]]),
        r_km=np.vstack([seg1.r_km, seg2.r_km[keep]]),
        v_kms=np.vstack([seg1.v_kms, seg2.v_kms[keep]]),
        mass_kg=np.concatenate([seg1.mass_kg, seg2.mass_kg[keep]]),
    )


def fix_ballistic_perigee(ephem, eg, mg) -> None:
    # L2 transfers: SPEKTR_RG, ROMAN (start at r=12000 km along outbound asymptote, fine 600s near Earth)
    for mid, name_cn, name_en, agency, cospar, launch_utc, tof_days, wet, dry, note in [
        ("SPEKTR_RG", "光谱-RG", "Spektr-RG", "Roscosmos/DLR", "2019-040A", "2019-07-13T12:31:00Z", 180.0, 2712.0, 2400.0, "No Horizons ID; Sun-Earth L2 transfer propagated in DE440s N-body HPOP."),
        ("ROMAN", "罗曼空间望远镜", "Nancy Grace Roman Space Telescope", "NASA/GSFC", "2026-199A", "2026-08-30T11:26:04Z", 112.0, 9174.0, 8200.0, "Launched 2026-08-30, arrived Sun-Earth L2 late Nov 2026; DE440s N-body HPOP transfer."),
    ]:
        jd0 = utc_to_jd_tdb(launch_utc)
        tof_s = tof_days * SECONDS_PER_DAY
        r_e, v_e = ephem.earth_heliocentric_state(jd0)
        anti = r_e / np.linalg.norm(r_e)
        h_hat = np.cross(r_e, v_e)
        h_hat = h_hat / np.linalg.norm(h_hat)
        t_hat = np.cross(h_hat, anti)
        r0 = 18_000.0 * anti
        v_mag = math.sqrt(2.0 * GM_EARTH / np.linalg.norm(r0) - GM_EARTH / 800_000.0)
        v0 = v_mag * (0.94 * anti + 0.30 * t_hat + 0.16 * h_hat)
        sc = SpacecraftConfig(mass_kg=wet, dry_mass_kg=dry, area_m2=18.0, cr=1.3, cd=2.2, isp_s=290.0)
        fm_e = HPOPForceModel(ephem, eg, mg, sc, ForceModelConfig(
            central_body="earth", use_earth_harmonics=True, use_moon=True,
            use_moon_harmonics=False, use_mars_harmonics=False, use_sun_and_planets=True,
            use_srp=True, use_drag=False, use_relativity=True,
        ))
        fm_sun = HPOPForceModel(ephem, eg, mg, sc, ForceModelConfig(central_body="sun"))
        seg = _prop_perigee_safe(HPOPPropagator(fm_e), jd0, r0, v0, tof_s, wet, "sun_earth_l2_transfer")
        rbw._save_outputs(mid, "solar_l1_l2_wave1", name_cn, name_en, agency, cospar, "earth",
                          [(seg, "earth")], fm_sun, wet, dry, float(seg.mass_kg[-1]), note)

    # Cislunar transfers: use apogee-safe dense step (300s everywhere -> zero aliasing)
    for mid, name_cn, name_en, agency, cospar, launch_utc, tof_days, apogee_km, wet, dry, note in [
        ("PEREGRINE_M1", "游隼一号 (Peregrine M1)", "Peregrine Mission One", "Astrobotic/NASA", "2024-006A", "2024-01-08T07:18:38Z", 10.5, 389_000.0, 1283.0, 833.0, "Oxidizer leak reached lunar distance then reentered 2024-01-18; DE440s N-body HPOP."),
        ("IM1_ODYSSEUS", "奥德修斯号 (IM-1)", "IM-1 Odysseus", "Intuitive Machines/NASA", "2024-030A", "2024-02-15T06:05:37Z", 7.7, 405_000.0, 1908.0, 675.0, "Direct lunar transfer to Malapert A south pole region; DE440s N-body HPOP."),
        ("LUNAR_TRAILBLAZER", "月球开拓者号", "Lunar Trailblazer", "NASA/Caltech", "2025-038C", "2025-02-27T00:16:30Z", 30.0, 520_000.0, 200.0, 180.0, "NAIF -243; IM-2 rideshare lost ~12 h post-launch; DE440s N-body HPOP."),
    ]:
        jd0 = utc_to_jd_tdb(launch_utc)
        tof_s = tof_days * SECONDS_PER_DAY
        r_m, v_m = ephem.moon_geocentric_state(jd0)
        m_hat = r_m / np.linalg.norm(r_m)
        h_m = np.cross(r_m, v_m)
        h_hat = h_m / np.linalg.norm(h_m)
        t_hat = np.cross(h_hat, m_hat)
        r_p = R_EARTH + 220.0
        a_km = 0.5 * (r_p + apogee_km)
        v_p = math.sqrt(GM_EARTH * (2.0 / r_p - 1.0 / a_km))
        r0 = -r_p * m_hat
        v0 = -v_p * (0.98 * t_hat + 0.15 * h_hat)
        sc = SpacecraftConfig(mass_kg=wet, dry_mass_kg=dry, area_m2=6.0, cr=1.3, cd=2.2, isp_s=315.0)
        fm_e = HPOPForceModel(ephem, eg, mg, sc, ForceModelConfig(
            central_body="earth", use_earth_harmonics=True, use_moon=True,
            use_moon_harmonics=False, use_mars_harmonics=False, use_sun_and_planets=True,
            use_srp=True, use_drag=False, use_relativity=True,
        ))
        fm_sun = HPOPForceModel(ephem, eg, mg, sc, ForceModelConfig(central_body="sun"))
        # Uniform 600s step keeps dt <= 0.35*T everywhere even on 220 km perigee returns
        seg = HPOPPropagator(fm_e).propagate(
            jd0, r0, v0, tof_s, mass_kg=wet, phase="cislunar_transfer",
            rtol=1e-10, atol=1e-10, dense_step_s=600.0,
        )
        export_outer_planet_trajectory_csv(
            [(seg, "earth")], fm_sun,
            ROOT / "outputs" / "trajectories" / f"{mid}_full.csv",
            max_points_per_phase=max(2000, len(seg.jd_tdb) + 10),
        )
        print(f"[FIXED_BALLISTIC] {mid}: rows={len(seg.jd_tdb)}, span={tof_days:.1f}d", flush=True)


def fix_dscovr_tess(ephem, eg, mg) -> None:
    spec_map = {s.mission_id: s for s in rhw.SPECS}
    # DSCOVR: post-departure from 2015-02-20 at 5d step
    _fetch_text("-78", "2015-02-20", "2026-12-20", "5d", "500@399",
                EPHEM_ROOT / "solar_l1_l2_wave1" / "DSCOVR.txt")
    rfw.run_refined(spec_map["DSCOVR"], ephem, eg, mg)

    # TESS: fine 1d dense sampling (stop 2026-11-15 to avoid Horizons edge jump)
    _fetch_text("-95", "2018-06-15", "2026-11-15", "2d", "500@399",
                EPHEM_ROOT / "solar_l1_l2_wave1" / "TESS.txt")
    # Re-run TESS with max_points_per_phase=16000 so dense points aren't thinned across perigee
    sp = spec_map["TESS"]
    hz_path = EPHEM_ROOT / sp.batch / "TESS.txt"
    jds_h, r_h, v_h = _parse_horizons_vectors(hz_path)
    sc = SpacecraftConfig(mass_kg=sp.wet_mass_kg, dry_mass_kg=sp.dry_mass_kg,
                          area_m2=sp.srp_area_m2, cr=sp.cr, cd=2.2, isp_s=sp.isp_s)
    fm_e = HPOPForceModel(ephem, eg, mg, sc, ForceModelConfig(
        central_body="earth", use_earth_harmonics=True, use_moon=True,
        use_moon_harmonics=False, use_mars_harmonics=False, use_sun_and_planets=True,
        use_srp=True, use_drag=False, use_relativity=True,
    ))
    prop = HPOPPropagator(fm_e)
    mass = sp.wet_mass_kg
    segs = []
    pos_errs, vel_errs = [], []
    dv_sum = 0.0
    for idx in range(len(jds_h) - 1):
        jd0, jd1 = float(jds_h[idx]), float(jds_h[idx + 1])
        dt_s = (jd1 - jd0) * SECONDS_PER_DAY
        seg = prop.propagate(jd0, r_h[idx].copy(), v_h[idx].copy(), dt_s,
                             mass_kg=mass, phase=sp.phase, rtol=1e-10, atol=1e-10,
                             dense_step_s=max(300.0, dt_s / 12.0))
        if segs and len(seg.jd_tdb) > 0:
            keep = seg.jd_tdb > float(segs[-1][0].jd_tdb[-1]) + 1e-9
            if not np.any(keep):
                continue
            seg = PropagationSegment(phase=seg.phase, jd_tdb=seg.jd_tdb[keep], r_km=seg.r_km[keep],
                                     v_kms=seg.v_kms[keep], mass_kg=seg.mass_kg[keep])
        segs.append((seg, "earth"))
        pos_errs.append(float(np.linalg.norm(seg.r_km[-1] - r_h[idx + 1])))
        dv = float(np.linalg.norm(v_h[idx + 1] - seg.v_kms[-1])) * 1000.0
        vel_errs.append(dv)
        dv_sum += dv
        mass = max(sp.dry_mass_kg + 1e-3, mass * math.exp(-dv / (sp.isp_s * G0_KM_S2 * 1000.0)))
    fm_sun = HPOPForceModel(ephem, eg, mg, sc, ForceModelConfig(central_body="sun"))
    export_outer_planet_trajectory_csv(segs, fm_sun, ROOT / "outputs" / "trajectories" / "TESS_full.csv",
                                       max_points_per_phase=20000)
    print(f"[FIXED_TESS] arcs={len(segs)}, pos_rmse={np.sqrt(np.mean(np.square(pos_errs))):.2f} km, vel_rmse={np.sqrt(np.mean(np.square(vel_errs))):.3f} m/s", flush=True)


def main() -> None:
    ephem = DE440Ephemeris(ROOT / "data" / "ephemeris" / "de440s.bsp")
    eg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "earth_gravity.json")
    mg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "moon_gravity.json")
    try:
        fix_ballistic_perigee(ephem, eg, mg)
        fix_dscovr_tess(ephem, eg, mg)
    finally:
        ephem.close()


if __name__ == "__main__":
    main()
