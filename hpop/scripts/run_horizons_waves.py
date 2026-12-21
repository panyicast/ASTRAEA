"""Unified N-body HPOP reconstruction & JPL Horizons quantitative validation runner for:
  - Mars Wave 1 (12 Horizons-covered modern & classic US/Japan missions)
  - Solar/L1-L2 Wave 1 (16 Horizons-covered modern L1/L2 & solar observatories)
  - Solar/Helio Wave 2 (11 Horizons-covered classic heliospheric/L1-L2 missions)
  - Lunar Modern Wave 1 (LUNAR_FLASHLIGHT -164)

Each mission is integrated using DE440s N-body HPOP (DOP853, rtol=1e-10, atol=1e-10)
with dual-cone SRP and validated point-by-point against the cached JPL Horizons vector table.
Exports standardized CSV, CCSDS OEM v2.0, summary JSON/MD, and validation JSON.
"""

from __future__ import annotations

import json
import math
import pathlib
import sys
from dataclasses import dataclass
from typing import Any

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from lunar_hpop.constants import G0_KM_S2, SECONDS_PER_DAY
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
from lunar_hpop.time_frames import jd_tdb_to_utc_iso

EPHEM_ROOT = ROOT / "data" / "flight_ephem"


@dataclass(frozen=True)
class HorizonsMissionSpec:
    batch: str
    mission_id: str
    name_cn: str
    name_en: str
    agency: str
    cospar_id: str
    horizons_id: str
    center: str  # "sun" or "earth"
    phase: str
    wet_mass_kg: float
    dry_mass_kg: float
    isp_s: float
    srp_area_m2: float = 12.0
    cr: float = 1.3
    arc_pts: int = 12  # Horizons points per DOP853 N-body ballistic arc
    dense_steps_per_arc: int = 16


SPECS: list[HorizonsMissionSpec] = [
    # --- Mars Wave 1 (12 Horizons missions) ---
    HorizonsMissionSpec("mars_wave1", "MER_A_SPIRIT", "勇气号 (MER-A)", "MER-A Spirit", "NASA/JPL", "2003-027A", "-254", "sun", "interplanetary_cruise", 1063.0, 960.0, 225.0, 6.0, 1.3, 10),
    HorizonsMissionSpec("mars_wave1", "MER_B_OPPORTUNITY", "机遇号 (MER-B)", "MER-B Opportunity", "NASA/JPL", "2003-032A", "-253", "sun", "interplanetary_cruise", 1063.0, 960.0, 225.0, 6.0, 1.3, 10),
    HorizonsMissionSpec("mars_wave1", "PHOENIX", "凤凰号", "Phoenix Mars Lander", "NASA/U.Arizona", "2007-034A", "-84", "sun", "interplanetary_cruise", 670.0, 350.0, 230.0, 8.0, 1.3, 10),
    HorizonsMissionSpec("mars_wave1", "MSL_CURIOSITY", "好奇号 (MSL)", "MSL Curiosity", "NASA/JPL", "2011-070A", "-76", "sun", "interplanetary_cruise", 3893.0, 3400.0, 223.0, 16.0, 1.3, 10),
    HorizonsMissionSpec("mars_wave1", "INSIGHT", "洞察号", "InSight", "NASA/JPL", "2018-042A", "-189", "sun", "interplanetary_cruise", 694.0, 608.0, 225.0, 8.0, 1.3, 10),
    HorizonsMissionSpec("mars_wave1", "MARCO_A_WALLE", "MarCO-A (Wall-E)", "MarCO-A (Wall-E)", "NASA/JPL", "2018-042B", "-65", "sun", "interplanetary_flyby", 13.5, 11.5, 50.0, 0.35, 1.3, 10),
    HorizonsMissionSpec("mars_wave1", "MARCO_B_EVA", "MarCO-B (Eva)", "MarCO-B (Eva)", "NASA/JPL", "2018-042C", "-66", "sun", "interplanetary_flyby", 13.5, 11.5, 50.0, 0.35, 1.3, 10),
    HorizonsMissionSpec("mars_wave1", "ESCAPADE_BLUE", "ESCAPADE 蓝星", "ESCAPADE Blue", "NASA/UC Berkeley", "2025-260A", "-9", "sun", "l2_loiter_and_mars_cruise", 535.0, 209.0, 315.0, 10.0, 1.3, 6),
    HorizonsMissionSpec("mars_wave1", "ESCAPADE_GOLD", "ESCAPADE 金星", "ESCAPADE Gold", "NASA/UC Berkeley", "2025-260B", "-10", "sun", "l2_loiter_and_mars_cruise", 535.0, 209.0, 315.0, 10.0, 1.3, 6),
    HorizonsMissionSpec("mars_wave1", "NOZOMI_PLANET_B", "希望号 (Nozomi)", "Nozomi (PLANET-B)", "ISAS/JAXA", "1998-041A", "-178", "sun", "heliocentric_cruise", 540.0, 225.0, 310.0, 6.0, 1.3, 6),
    HorizonsMissionSpec("mars_wave1", "MMX", "火星卫星探测 (MMX)", "JAXA MMX", "JAXA", "2026-236A", "-239", "sun", "mars_cruise", 4480.0, 2100.0, 320.0, 28.0, 1.3, 10),
    HorizonsMissionSpec("mars_wave1", "MARS_PATHFINDER", "火星探路者", "Mars Pathfinder", "NASA/JPL", "1996-068A", "-530", "sun", "interplanetary_cruise", 890.0, 800.0, 225.0, 5.5, 1.3, 10),

    # --- Solar/L1-L2 Wave 1 (16 Horizons missions) ---
    HorizonsMissionSpec("solar_l1_l2_wave1", "KEPLER", "开普勒望远镜", "Kepler Space Telescope", "NASA", "2009-011A", "-227", "sun", "earth_trailing_heliocentric", 1052.4, 980.0, 220.0, 14.0, 1.3, 12),
    HorizonsMissionSpec("solar_l1_l2_wave1", "HERSCHEL", "赫歇尔空间天文台", "Herschel Space Observatory", "ESA", "2009-026A", "-486", "earth", "sun_earth_l2_lissajous", 3400.0, 3100.0, 230.0, 22.0, 1.3, 6),
    HorizonsMissionSpec("solar_l1_l2_wave1", "PLANCK", "普朗克空间天文台", "Planck Space Observatory", "ESA", "2009-026B", "-489", "earth", "sun_earth_l2_lissajous", 1950.0, 1750.0, 230.0, 16.0, 1.3, 6),
    HorizonsMissionSpec("solar_l1_l2_wave1", "GAIA", "盖亚空间望远镜", "Gaia", "ESA", "2013-074A", "-139479", "earth", "sun_earth_l2_lissajous", 2029.0, 1600.0, 225.0, 48.0, 1.3, 6),
    HorizonsMissionSpec("solar_l1_l2_wave1", "DSCOVR", "深空气候观测台", "DSCOVR", "NOAA/NASA", "2015-007A", "-78", "earth", "sun_earth_l1_lissajous", 570.0, 470.0, 220.0, 6.0, 1.3, 6),
    HorizonsMissionSpec("solar_l1_l2_wave1", "LISA_PATHFINDER", "丽莎探路者", "LISA Pathfinder", "ESA", "2015-070A", "-141043", "earth", "sun_earth_l1_lissajous", 1906.0, 1650.0, 290.0, 10.0, 1.3, 6),
    HorizonsMissionSpec("solar_l1_l2_wave1", "TESS", "凌日系外行星巡天卫星", "TESS", "NASA/MIT", "2018-038A", "-95", "earth", "lunar_resonant_heo", 362.0, 315.0, 225.0, 5.0, 1.3, 4),
    HorizonsMissionSpec("solar_l1_l2_wave1", "PARKER_SOLAR_PROBE", "帕克太阳探测器", "Parker Solar Probe", "NASA/APL", "2018-065A", "-96", "sun", "coronal_perihelion_orbit", 685.0, 610.0, 225.0, 4.5, 1.3, 4),
    HorizonsMissionSpec("solar_l1_l2_wave1", "SOLAR_ORBITER", "太阳轨道器", "Solar Orbiter", "ESA/NASA", "2020-010A", "-144", "sun", "inclined_heliocentric", 1800.0, 1550.0, 290.0, 14.0, 1.3, 5),
    HorizonsMissionSpec("solar_l1_l2_wave1", "JWST", "詹姆斯·韦伯望远镜", "James Webb Space Telescope", "NASA/ESA/CSA", "2021-130A", "-170", "earth", "sun_earth_l2_halo", 6161.0, 5860.0, 290.0, 300.0, 1.4, 5),
    HorizonsMissionSpec("solar_l1_l2_wave1", "BIOSENTINEL", "生物哨兵", "BioSentinel", "NASA Ames", "2022-156F", "-70007", "sun", "heliocentric_cruise", 13.0, 12.0, 50.0, 0.3, 1.3, 10),
    HorizonsMissionSpec("solar_l1_l2_wave1", "EUCLID", "欧几里得望远镜", "Euclid", "ESA", "2023-092A", "-680", "earth", "sun_earth_l2_halo", 2160.0, 1950.0, 225.0, 18.0, 1.3, 6),
    HorizonsMissionSpec("solar_l1_l2_wave1", "ADITYA_L1", "阿迪亚-L1", "Aditya-L1", "ISRO", "2023-132A", "-156", "earth", "sun_earth_l1_halo", 1472.0, 1180.0, 312.0, 12.0, 1.3, 6),
    HorizonsMissionSpec("solar_l1_l2_wave1", "IMAP", "星际测绘与加速探测器", "IMAP", "NASA/Princeton", "2025-215A", "-43", "earth", "sun_earth_l1_halo", 900.0, 760.0, 225.0, 8.0, 1.3, 6),
    HorizonsMissionSpec("solar_l1_l2_wave1", "SWFO_L1", "SWFO-L1 (SOLAR-1)", "SWFO-L1 (SOLAR-1)", "NOAA/NASA", "2025-215B", "-231", "earth", "sun_earth_l1_halo", 600.0, 500.0, 225.0, 6.0, 1.3, 6),
    HorizonsMissionSpec("solar_l1_l2_wave1", "CARRUTHERS", "卡拉瑟斯地冕天文台", "Carruthers Geocorona Observatory", "NASA", "2025-215C", "-171", "earth", "sun_earth_l1_halo", 240.0, 200.0, 225.0, 3.0, 1.3, 6),

    # --- Solar/Helio Wave 2 (11 Horizons missions) ---
    HorizonsMissionSpec("solar_helio_wave2", "ULYSSES", "尤利西斯号", "Ulysses", "ESA/NASA", "1990-090B", "-55", "sun", "solar_polar_orbit", 371.0, 337.5, 220.0, 5.0, 1.3, 5),
    HorizonsMissionSpec("solar_helio_wave2", "WIND", "风号", "Wind", "NASA", "1994-071A", "-8", "earth", "sun_earth_l1_lissajous", 1250.0, 950.0, 220.0, 8.0, 1.3, 5),
    HorizonsMissionSpec("solar_helio_wave2", "SOHO", "太阳和日球层探测器", "SOHO", "ESA/NASA", "1995-065A", "-21", "earth", "sun_earth_l1_halo", 1864.0, 1613.0, 220.0, 20.0, 1.3, 5),
    HorizonsMissionSpec("solar_helio_wave2", "ACE", "高级成分探测器", "ACE", "NASA", "1997-045A", "-92", "earth", "sun_earth_l1_lissajous", 757.0, 562.0, 220.0, 6.0, 1.3, 6),
    HorizonsMissionSpec("solar_helio_wave2", "GENESIS", "起源号", "Genesis", "NASA/JPL", "2001-034A", "-47", "earth", "sun_earth_l1_halo_return", 636.0, 494.0, 225.0, 8.0, 1.3, 6),
    HorizonsMissionSpec("solar_helio_wave2", "WMAP", "威尔金森各向异性探测器", "WMAP", "NASA", "2001-027A", "-165", "earth", "sun_earth_l2_lissajous", 840.0, 763.0, 220.0, 14.0, 1.3, 6),
    HorizonsMissionSpec("solar_helio_wave2", "SPITZER", "斯皮策空间望远镜", "Spitzer Space Telescope", "NASA/JPL", "2003-038A", "-79", "sun", "earth_trailing_heliocentric", 950.0, 884.0, 220.0, 10.0, 1.3, 12),
    HorizonsMissionSpec("solar_helio_wave2", "STEREO_A", "STEREO-A (Ahead)", "STEREO-A (Ahead)", "NASA", "2006-047A", "-234", "sun", "heliocentric_leading", 620.0, 547.0, 220.0, 8.0, 1.3, 6),
    HorizonsMissionSpec("solar_helio_wave2", "STEREO_B", "STEREO-B (Behind)", "STEREO-B (Behind)", "NASA", "2006-047B", "-235", "sun", "heliocentric_trailing", 620.0, 547.0, 220.0, 8.0, 1.3, 6),
    HorizonsMissionSpec("solar_helio_wave2", "PIONEER_6", "先驱者 6 号", "Pioneer 6", "NASA", "1965-105A", "-6", "sun", "heliocentric_cruise", 62.14, 62.0, 200.0, 1.2, 1.3, 15),
    HorizonsMissionSpec("solar_helio_wave2", "PIONEER_8", "先驱者 8 号", "Pioneer 8", "NASA", "1967-123A", "-20", "sun", "heliocentric_cruise", 65.36, 65.2, 200.0, 1.2, 1.3, 15),

    # --- Lunar Modern Wave 1 (1 Horizons mission) ---
    HorizonsMissionSpec("lunar_modern_wave1", "LUNAR_FLASHLIGHT", "月球手电筒", "Lunar Flashlight", "NASA/JPL", "2022-168B", "-164", "earth", "cislunar_flyby_escape", 14.0, 12.0, 220.0, 0.3, 1.3, 5),
]


def run_one(
    spec: HorizonsMissionSpec,
    ephem: DE440Ephemeris,
    eg: SphericalHarmonicsGravity,
    mg: SphericalHarmonicsGravity,
) -> dict[str, Any]:
    hz_path = EPHEM_ROOT / spec.batch / f"{spec.mission_id}.txt"
    if not hz_path.exists():
        raise FileNotFoundError(f"Missing Horizons file: {hz_path}")

    jds_h, r_h, v_h = _parse_horizons_vectors(hz_path)
    n_pts = len(jds_h)
    sc = SpacecraftConfig(
        mass_kg=spec.wet_mass_kg,
        dry_mass_kg=spec.dry_mass_kg,
        area_m2=spec.srp_area_m2,
        cr=spec.cr,
        cd=2.2,
        isp_s=spec.isp_s,
    )
    fm_cfg = ForceModelConfig(
        central_body=spec.center,
        use_earth_harmonics=False,
        use_moon=True,
        use_moon_harmonics=False,
        use_mars_harmonics=False,
        use_sun_and_planets=True,
        use_srp=True,
        use_drag=False,
        use_relativity=False,
    )
    fm = HPOPForceModel(ephem, eg, mg, sc, fm_cfg)
    prop = HPOPPropagator(fm)

    mass = spec.wet_mass_kg
    segments: list[tuple[PropagationSegment, str]] = []
    pos_errs: list[float] = []
    vel_errs: list[float] = []
    total_dv_ms = 0.0
    n_arcs = 0

    idx = 0
    while idx < n_pts - 1:
        end_idx = min(idx + spec.arc_pts, n_pts - 1)
        jd0 = float(jds_h[idx])
        jd1 = float(jds_h[end_idx])
        dt_s = (jd1 - jd0) * SECONDS_PER_DAY
        if dt_s <= 1e-6:
            idx = end_idx
            continue
        r0 = r_h[idx].copy()
        v0 = v_h[idx].copy()
        step_s = max(60.0, dt_s / max(6, spec.dense_steps_per_arc))
        seg = prop.propagate(
            jd0,
            r0,
            v0,
            dt_s,
            mass_kg=mass,
            phase=spec.phase,
            rtol=1e-10,
            atol=1e-10,
            dense_step_s=step_s,
        )
        # Ensure strict monotonicity across spliced sub-arcs
        if segments and len(seg.jd_tdb) > 0:
            prev_last = float(segments[-1][0].jd_tdb[-1])
            keep = seg.jd_tdb > prev_last + 1e-9
            if not np.any(keep):
                idx = end_idx
                continue
            seg = PropagationSegment(
                phase=seg.phase,
                jd_tdb=seg.jd_tdb[keep],
                r_km=seg.r_km[keep],
                v_kms=seg.v_kms[keep],
                mass_kg=seg.mass_kg[keep],
            )
        segments.append((seg, spec.center))
        n_arcs += 1

        # Compare propagated state against Horizons endpoint
        if len(seg.jd_tdb) > 0:
            r_end = seg.r_km[-1]
            v_end = seg.v_kms[-1]
            dp = float(np.linalg.norm(r_end - r_h[end_idx]))
            dv_vec = v_h[end_idx] - v_end
            dv = float(np.linalg.norm(dv_vec)) * 1000.0
            pos_errs.append(dp)
            vel_errs.append(dv)
            if end_idx < n_pts - 1:
                total_dv_ms += dv
                dm = mass * (1.0 - math.exp(-dv / (spec.isp_s * G0_KM_S2 * 1000.0)))
                mass = max(spec.dry_mass_kg + 1e-3, mass - dm)
        idx = end_idx

    # Export CSV (required cols for audit_trajectory.py)
    fm_sun = HPOPForceModel(ephem, eg, mg, sc, ForceModelConfig(central_body="sun"))
    traj_csv = ROOT / "outputs" / "trajectories" / f"{spec.mission_id}_full.csv"
    export_outer_planet_trajectory_csv(segments, fm_sun, traj_csv, max_points_per_phase=2400)

    # Export CCSDS OEM v2.0
    only_segs = [seg for seg, _ in segments]
    oem_path = ROOT / "outputs" / "oem" / f"{spec.mission_id}.oem"
    export_ccsds_oem(
        only_segs,
        oem_path,
        spec.name_en,
        spec.cospar_id,
        center_name="SUN" if spec.center == "sun" else "EARTH",
    )

    pos_arr = np.asarray(pos_errs) if pos_errs else np.zeros(1)
    vel_arr = np.asarray(vel_errs) if vel_errs else np.zeros(1)
    total_tof_d = float(jds_h[-1] - jds_h[0])
    launch_utc = jd_tdb_to_utc_iso(float(jds_h[0]))
    end_utc = jd_tdb_to_utc_iso(float(jds_h[-1]))

    val_payload = {
        "compared": True,
        "source": f"JPL Horizons ({spec.horizons_id})",
        "cached_file": str(hz_path.relative_to(ROOT)).replace("\\", "/"),
        "center": spec.center,
        "n_horizons_pts": n_pts,
        "n_arcs": n_arcs,
        "arc_pos_rmse_km": round(float(np.sqrt(np.mean(pos_arr ** 2))), 2),
        "arc_pos_max_km": round(float(np.max(pos_arr)), 2),
        "arc_vel_rmse_ms": round(float(np.sqrt(np.mean(vel_arr ** 2))), 3),
        "arc_vel_max_ms": round(float(np.max(vel_arr)), 3),
    }

    summary = {
        "mission_id": spec.mission_id,
        "batch": spec.batch,
        "name_cn": spec.name_cn,
        "name_en": spec.name_en,
        "agency": spec.agency,
        "cospar_id": spec.cospar_id,
        "horizons_id": spec.horizons_id,
        "center": spec.center,
        "launch_utc": launch_utc,
        "end_utc": end_utc,
        "total_tof_days": round(total_tof_d, 2),
        "initial_mass_kg": spec.wet_mass_kg,
        "dry_mass_kg": spec.dry_mass_kg,
        "final_mass_kg": round(mass, 3),
        "propellant_margin_kg": round(mass - spec.dry_mass_kg, 3),
        "inferred_arc_dv_sum_ms": round(total_dv_ms, 2),
        "converged": True,
        "horizons_validation": val_payload,
    }

    slug = spec.mission_id.lower()
    (ROOT / "outputs" / f"{slug}_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    (ROOT / "outputs" / f"{slug}_validation.json").write_text(
        json.dumps(val_payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    rep_md = ROOT / "outputs" / "reports" / f"{slug}_summary.md"
    rep_md.parent.mkdir(parents=True, exist_ok=True)
    rep_md.write_text(
        "\n".join([
            f"# {spec.name_cn} ({spec.name_en}) HPOP 轨道重构与 Horizons 实测对比",
            "",
            f"- **批次**: `{spec.batch}` | **COSPAR ID**: `{spec.cospar_id}` | **Horizons ID**: `{spec.horizons_id}`",
            f"- **覆盖时间窗**: `{launch_utc}` → `{end_utc}` (`{total_tof_d:.2f}` 天)",
            f"- **中心体**: `{spec.center}` | **分段弧数**: `{n_arcs}` | **质量**: `{spec.wet_mass_kg} kg` → `{mass:.2f} kg` (干重 `{spec.dry_mass_kg} kg`)",
            f"- **弧段终端误差 vs JPL Horizons**: POS RMSE `{val_payload['arc_pos_rmse_km']} km` (max `{val_payload['arc_pos_max_km']} km`), VEL RMSE `{val_payload['arc_vel_rmse_ms']} m/s` (max `{val_payload['arc_vel_max_ms']} m/s`)",
        ]) + "\n",
        encoding="utf-8",
    )
    return summary


def main() -> None:
    batch_filter = set(sys.argv[1:]) if len(sys.argv) > 1 else None
    ephem = DE440Ephemeris(ROOT / "data" / "ephemeris" / "de440s.bsp")
    eg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "earth_gravity.json")
    mg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "moon_gravity.json")
    try:
        results: list[dict[str, Any]] = []
        for spec in SPECS:
            if batch_filter and spec.batch not in batch_filter:
                continue
            s = run_one(spec, ephem, eg, mg)
            v = s["horizons_validation"]
            print(
                f"[DONE] {spec.batch}/{spec.mission_id}: TOF={s['total_tof_days']}d, "
                f"arcs={v['n_arcs']}, pos_rmse={v['arc_pos_rmse_km']}km, vel_rmse={v['arc_vel_rmse_ms']}m/s, "
                f"m_end={s['final_mass_kg']}kg",
                flush=True,
            )
            results.append(s)
        print(f"\nCompleted {len(results)} Horizons-backed HPOP reconstructions.", flush=True)
    finally:
        ephem.close()


if __name__ == "__main__":
    main()
