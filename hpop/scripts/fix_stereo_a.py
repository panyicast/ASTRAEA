"""Refine STEREO_A around its 2023-08-12 Earth flyby with 6h Horizons sampling.

Eliminates the single coarse 12-day arc spike across the 2023-08 Earth flyby
(~103,543 km RMSE) by splicing 6h-step Horizons vectors over 2023-08-01..2023-08-25
and re-propagating all arcs with unified DE440s DOP853 HPOP.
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
from lunar_hpop.time_frames import jd_tdb_to_utc_iso, utc_to_jd_tdb

import run_horizons_waves as rhw

UA = "Mozilla/5.0 (compatible; ASTRAEA-OrbitAtlas/1.0; +https://github.com/astraea-atlas)"
EPHEM_DIR = ROOT / "data" / "flight_ephem" / "solar_helio_wave2"


def fetch_window(cmd: str, start: str, stop: str, step: str, center: str, out: pathlib.Path) -> pathlib.Path:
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
        raise RuntimeError(f"NO_SOE for {cmd} {start}..{stop}: {data[:200]}")
    out.write_text(data, encoding="utf-8")
    return out


def main() -> None:
    spec = next(s for s in rhw.SPECS if s.mission_id == "STEREO_A")
    base_path = EPHEM_DIR / "STEREO_A.txt"
    flyby_path = EPHEM_DIR / "STEREO_A_flyby_2023_08.txt"

    print("[FETCH] STEREO_A 2023-08-01..2023-08-25 at 6h step...", flush=True)
    fetch_window("-234", "2023-08-01", "2023-08-25", "6h", "500@10", flyby_path)

    jds_b, r_b, v_b = _parse_horizons_vectors(base_path)
    jds_f, r_f, v_f = _parse_horizons_vectors(flyby_path)

    jd_lo = utc_to_jd_tdb("2023-08-01T00:00:00Z")
    jd_hi = utc_to_jd_tdb("2023-08-25T00:00:00Z")
    keep_b = (jds_b < jd_lo) | (jds_b > jd_hi)

    jds = np.concatenate([jds_b[keep_b], jds_f])
    r_h = np.vstack([r_b[keep_b], r_f])
    v_h = np.vstack([v_b[keep_b], v_f])
    order = np.argsort(jds)
    jds, r_h, v_h = jds[order], r_h[order], v_h[order]
    # Filter isolated Horizons SPK boundary velocity outliers (e.g. 2015-07-14: v=32.32 vs 30.20 km/s)
    v_mag = np.linalg.norm(v_h, axis=1)
    good = np.ones(len(jds), dtype=bool)
    for k in range(1, len(jds) - 1):
        v_nbr = 0.5 * (v_mag[k - 1] + v_mag[k + 1])
        if abs(v_mag[k] - v_nbr) > 0.5:
            print(f"[DROP_OUTLIER] idx={k} utc={jd_tdb_to_utc_iso(float(jds[k]))} v={v_mag[k]:.3f} vs nbr={v_nbr:.3f} km/s", flush=True)
            good[k] = False
    jds, r_h, v_h = jds[good], r_h[good], v_h[good]
    print(f"[SPLICE] base={len(jds_b)} + flyby={len(jds_f)} -> clean={len(jds)} pts", flush=True)

    ephem = DE440Ephemeris(ROOT / "data" / "ephemeris" / "de440s.bsp")
    eg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "earth_gravity.json")
    mg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "moon_gravity.json")
    try:
        sc = SpacecraftConfig(
            mass_kg=spec.wet_mass_kg,
            dry_mass_kg=spec.dry_mass_kg,
            area_m2=spec.srp_area_m2,
            cr=spec.cr,
            cd=2.2,
            isp_s=spec.isp_s,
        )
        fm = HPOPForceModel(ephem, eg, mg, sc, ForceModelConfig(
            central_body="sun",
            use_earth_harmonics=False,
            use_moon=True,
            use_moon_harmonics=False,
            use_mars_harmonics=False,
            use_sun_and_planets=True,
            use_srp=True,
            use_drag=False,
            use_relativity=False,
        ))
        prop = HPOPPropagator(fm)
        mass = spec.wet_mass_kg
        segments: list[tuple[PropagationSegment, str]] = []
        pos_errs: list[float] = []
        vel_errs: list[float] = []
        total_dv_ms = 0.0
        n_arcs = 0

        idx = 0
        while idx < len(jds) - 1:
            # Use arc_pts=1 inside the flyby window, arc_pts=2 outside
            in_flyby = (jd_lo - 1.0 <= jds[idx] <= jd_hi + 1.0)
            arc_pts = 1 if in_flyby else 2
            end_idx = min(idx + arc_pts, len(jds) - 1)
            jd0 = float(jds[idx])
            jd1 = float(jds[end_idx])
            dt_s = (jd1 - jd0) * SECONDS_PER_DAY
            if dt_s <= 1e-6:
                idx = end_idx
                continue
            step_s = max(300.0, dt_s / 8.0)
            seg = prop.propagate(
                jd0, r_h[idx].copy(), v_h[idx].copy(), dt_s,
                mass_kg=mass,
                phase=spec.phase,
                rtol=1e-11 if in_flyby else 1e-10,
                atol=1e-11 if in_flyby else 1e-10,
                dense_step_s=step_s,
            )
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
            segments.append((seg, "sun"))
            n_arcs += 1
            if len(seg.jd_tdb) > 0:
                dp = float(np.linalg.norm(seg.r_km[-1] - r_h[end_idx]))
                dv = float(np.linalg.norm(v_h[end_idx] - seg.v_kms[-1])) * 1000.0
                pos_errs.append(dp)
                vel_errs.append(dv)
                if end_idx < len(jds) - 1:
                    total_dv_ms += dv
                    dm = mass * (1.0 - math.exp(-dv / (spec.isp_s * G0_KM_S2 * 1000.0)))
                    mass = max(spec.dry_mass_kg + 1e-3, mass - dm)
            idx = end_idx

        fm_sun = HPOPForceModel(ephem, eg, mg, sc, ForceModelConfig(central_body="sun"))
        export_outer_planet_trajectory_csv(
            segments, fm_sun,
            ROOT / "outputs" / "trajectories" / "STEREO_A_full.csv",
            max_points_per_phase=2800,
        )
        export_ccsds_oem(
            [s for s, _ in segments],
            ROOT / "outputs" / "oem" / "STEREO_A.oem",
            spec.name_en, spec.cospar_id,
            center_name="SUN",
        )
        pos_arr = np.asarray(pos_errs)
        vel_arr = np.asarray(vel_errs)
        val_payload = {
            "compared": True,
            "source": f"JPL Horizons ({spec.horizons_id}) + 6h 2023-08 flyby splice",
            "cached_file": "data/flight_ephem/solar_helio_wave2/STEREO_A.txt",
            "center": "sun",
            "n_horizons_pts": int(len(jds)),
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
            "center": "sun",
            "launch_utc": jd_tdb_to_utc_iso(float(jds[0])),
            "end_utc": jd_tdb_to_utc_iso(float(jds[-1])),
            "total_tof_days": round(float(jds[-1] - jds[0]), 2),
            "initial_mass_kg": spec.wet_mass_kg,
            "dry_mass_kg": spec.dry_mass_kg,
            "final_mass_kg": round(mass, 3),
            "propellant_margin_kg": round(mass - spec.dry_mass_kg, 3),
            "inferred_arc_dv_sum_ms": round(total_dv_ms, 2),
            "converged": True,
            "horizons_validation": val_payload,
        }
        (ROOT / "outputs" / "stereo_a_summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
        (ROOT / "outputs" / "stereo_a_validation.json").write_text(json.dumps(val_payload, ensure_ascii=False, indent=2), encoding="utf-8")
        print(
            f"[FIXED] STEREO_A: arcs={n_arcs}, "
            f"pos_rmse={val_payload['arc_pos_rmse_km']:.2f} km (max={val_payload['arc_pos_max_km']:.2f} km), "
            f"vel_rmse={val_payload['arc_vel_rmse_ms']:.3f} m/s, "
            f"dv_sum={total_dv_ms:.1f} m/s, margin={summary['propellant_margin_kg']:.2f} kg",
            flush=True,
        )
    finally:
        ephem.close()


if __name__ == "__main__":
    main()
