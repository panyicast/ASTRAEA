#!/usr/bin/env python3
"""Download and validate Danuri (KPLO, NAIF -155) real flight ephemeris from JPL Horizons."""
from __future__ import annotations

import argparse
import csv
import json
import math
import pathlib
import sys
import urllib.parse
import urllib.request
from typing import Any

import numpy as np

REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
HPOP_ROOT = REPO_ROOT / "hpop"
sys.path.insert(0, str(HPOP_ROOT / "src"))

from lunar_hpop.constants import R_MOON

CACHE_DIR = HPOP_ROOT / "data" / "flight_ephem" / "danuri"
OUT_JSON = HPOP_ROOT / "outputs" / "danuri_validation.json"
TRAJ_CSV = HPOP_ROOT / "outputs" / "trajectories" / "DANURI_full.csv"

HORIZONS_URL = "https://ssd.jpl.nasa.gov/api/horizons.api"

# Verified Horizons -155 coverage: 2022-08-04 23:19 TDB to 2027-07-01 21:27 TDB
SEGMENTS = [
    ("blt_early_geo", "@399", "2022-08-05 00:00", "2022-08-10 00:00", "1h"),
    ("blt_cruise_geo", "@399", "2022-08-05 00:00", "2022-12-16 12:00", "6h"),
    ("loi_selenocentric", "@301", "2022-12-16 00:00", "2022-12-28 00:00", "1h"),
    ("loi_geocentric", "@399", "2022-12-16 00:00", "2023-01-05 00:00", "2h"),
    ("science_selenocentric", "@301", "2022-12-28 00:00", "2023-01-05 00:00", "2h"),
]


def query_horizons_vectors(
    command: str,
    center: str,
    start_time: str,
    stop_time: str,
    step_size: str,
) -> str:
    params = {
        "format": "text",
        "COMMAND": f"'{command}'",
        "OBJ_DATA": "'NO'",
        "MAKE_EPHEM": "'YES'",
        "EPHEM_TYPE": "'VECTORS'",
        "CENTER": f"'{center}'",
        "REF_PLANE": "'FRAME'",
        "REF_SYSTEM": "'ICRF'",
        "VEC_CORR": "'NONE'",
        "OUT_UNITS": "'KM-S'",
        "CSV_FORMAT": "'YES'",
        "VEC_TABLE": "'2'",
        "START_TIME": f"'{start_time}'",
        "STOP_TIME": f"'{stop_time}'",
        "STEP_SIZE": f"'{step_size}'",
    }
    url = HORIZONS_URL + "?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(
        url,
        headers={"User-Agent": "ASTRAEA-HPOP/1.0 (Spacecraft Trajectory Validation)"},
    )
    with urllib.request.urlopen(req, timeout=60) as resp:
        return resp.read().decode("utf-8", errors="replace")


def parse_horizons_csv(text: str) -> list[tuple[float, np.ndarray, np.ndarray]]:
    lines = text.splitlines()
    in_data = False
    rows: list[tuple[float, np.ndarray, np.ndarray]] = []
    for line in lines:
        s = line.strip()
        if s == "$$SOE":
            in_data = True
            continue
        if s == "$$EOE":
            break
        if not in_data or not s:
            continue
        parts = [p.strip() for p in s.split(",")]
        if len(parts) < 8:
            continue
        jd = float(parts[0])
        r = np.array([float(parts[2]), float(parts[3]), float(parts[4])], dtype=float)
        v = np.array([float(parts[5]), float(parts[6]), float(parts[7])], dtype=float)
        rows.append((jd, r, v))
    return rows


def download_all(force: bool = False) -> None:
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    for name, center, t0, t1, step in SEGMENTS:
        out_path = CACHE_DIR / f"{name}.txt"
        if out_path.exists() and not force:
            rows = parse_horizons_csv(out_path.read_text(encoding="utf-8"))
            print(f"  [CACHED] {name}: {len(rows)} pts")
            continue
        print(f"  [FETCH]  {name} ({center}, {t0} -> {t1}, step={step}) ...")
        txt = query_horizons_vectors("-155", center, t0, t1, step)
        rows = parse_horizons_csv(txt)
        if not rows:
            raise RuntimeError(f"No $$SOE data returned for {name}:\n{txt[:600]}")
        out_path.write_text(txt, encoding="utf-8")
        print(f"           saved {len(rows)} pts -> {out_path.name}")


def inspect_ephem() -> None:
    """Print key Horizons -155 milestones (initial state, apogee, LOI-1/2/4, 100 km polar orbit)."""
    blt_rows = parse_horizons_csv((CACHE_DIR / "blt_cruise_geo.txt").read_text(encoding="utf-8"))
    r_norms = [float(np.linalg.norm(r)) for _, r, _ in blt_rows]
    i_apo = int(np.argmax(r_norms))
    jd0, r0, v0 = blt_rows[0]
    jd_apo, r_apo, v_apo = blt_rows[i_apo]
    print(f"BLT start JD={jd0:.6f} r={np.linalg.norm(r0):.1f} km v={np.linalg.norm(v0):.4f} km/s")
    print(f"BLT apogee JD={jd_apo:.6f} r={r_norms[i_apo]:,.1f} km ({r_norms[i_apo]/1e6:.3f}M km)")

    loi_rows = parse_horizons_csv((CACHE_DIR / "loi_selenocentric.txt").read_text(encoding="utf-8"))
    # Print daily min/max selenocentric altitude
    by_day: dict[int, list[float]] = {}
    for jd, r, v in loi_rows:
        d = int(math.floor(jd - 2459929.5))
        by_day.setdefault(d, []).append(float(np.linalg.norm(r)) - R_MOON)
    print("Selenocentric altitude range by day from 2022-12-16 00:00:")
    for d in sorted(by_day):
        vals = by_day[d]
        print(f"  day +{d:2d}: min={min(vals):8.1f} km, max={max(vals):9.1f} km")


def validate_trajectory() -> dict[str, Any]:
    if not TRAJ_CSV.exists():
        raise FileNotFoundError(f"Missing HPOP trajectory: {TRAJ_CSV}")
    h_jd, h_r, h_v = [], [], []
    with TRAJ_CSV.open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            h_jd.append(float(row["jd_tdb"]))
            h_r.append([float(row["x_eme2000_km"]), float(row["y_eme2000_km"]), float(row["z_eme2000_km"])])
            h_v.append([float(row["vx_eme2000_kms"]), float(row["vy_eme2000_kms"]), float(row["vz_eme2000_kms"])])
    h_jd_arr = np.asarray(h_jd, dtype=float)
    h_r_arr = np.asarray(h_r, dtype=float)
    h_v_arr = np.asarray(h_v, dtype=float)

    def compare_geo(seg_name: str, t_min: float | None = None, t_max: float | None = None) -> dict[str, Any]:
        ref_rows = parse_horizons_csv((CACHE_DIR / f"{seg_name}.txt").read_text(encoding="utf-8"))
        pos_errs, rel_errs, vel_errs = [], [], []
        for jd, r_ref, v_ref in ref_rows:
            if jd < h_jd_arr[0] or jd > h_jd_arr[-1]:
                continue
            if t_min is not None and jd < t_min:
                continue
            if t_max is not None and jd > t_max:
                continue
            r_h = np.array([np.interp(jd, h_jd_arr, h_r_arr[:, k]) for k in range(3)])
            v_h = np.array([np.interp(jd, h_jd_arr, h_v_arr[:, k]) for k in range(3)])
            dp = float(np.linalg.norm(r_h - r_ref))
            dv = float(np.linalg.norm(v_h - v_ref)) * 1000.0
            rn = float(np.linalg.norm(r_ref))
            pos_errs.append(dp)
            rel_errs.append(100.0 * dp / max(rn, 1.0))
            vel_errs.append(dv)
        pe = np.asarray(pos_errs, dtype=float)
        re = np.asarray(rel_errs, dtype=float)
        ve = np.asarray(vel_errs, dtype=float)
        return {
            "overlap_points": int(len(pe)),
            "pos_rmse_km": round(float(np.sqrt(np.mean(pe**2))), 2) if len(pe) else 0.0,
            "pos_median_km": round(float(np.median(pe)), 2) if len(pe) else 0.0,
            "pos_max_km": round(float(np.max(pe)), 2) if len(pe) else 0.0,
            "pos_rel_median_pct": round(float(np.median(re)), 4) if len(re) else 0.0,
            "vel_rmse_ms": round(float(np.sqrt(np.mean(ve**2))), 2) if len(ve) else 0.0,
        }

    blt_stats = compare_geo("blt_cruise_geo")
    loi_stats = compare_geo("loi_geocentric")

    result = {
        "DANURI": {
            "source": "NASA/JPL Horizons (-155, KPLO / Danuri Reconstructed Ephemeris)",
            "source_url": "https://ssd.jpl.nasa.gov/horizons/",
            "blt_transfer_comparison": blt_stats,
            "lunar_orbit_comparison": loi_stats,
        }
    }
    OUT_JSON.write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(result, ensure_ascii=False, indent=2))
    return result


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--download", action="store_true")
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--inspect", action="store_true")
    ap.add_argument("--validate", action="store_true")
    args = ap.parse_args()
    if args.download or args.force:
        download_all(force=args.force)
    if args.inspect:
        inspect_ephem()
    if args.validate:
        validate_trajectory()


if __name__ == "__main__":
    main()
