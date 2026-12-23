"""Download and validate Voyager 1 & Voyager 2 against JPL Horizons (-31, -32).

Real flight ephemeris sources:
  - VOYAGER_1: JPL Horizons -31 (NASA/JPL Reconstructed + Jacobson 2022 DE440 Refit)
  - VOYAGER_2: JPL Horizons -32 (NASA/JPL Reconstructed + Jacobson 2022 DE440 Refit)
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any

import numpy as np

HPOP_DIR = Path(__file__).resolve().parents[1]
if str(HPOP_DIR / "src") not in sys.path:
    sys.path.insert(0, str(HPOP_DIR / "src"))

from lunar_hpop.constants import AU_KM, R_JUPITER, R_NEPTUNE, R_SATURN, R_URANUS

EPHEM_BASE = HPOP_DIR / "data" / "flight_ephem"
TRAJ_DIR = HPOP_DIR / "outputs" / "trajectories"

VOYAGER_JOBS: dict[str, dict[str, Any]] = {
    "VOYAGER_1": {
        "scid": "-31",
        "dir": "voyager_1",
        "source": "NASA/JPL Horizons (-31, Voyager 1 Reconstructed + Jacobson 2022 DE440 Refit)",
        "jobs": [
            ("horizons_earth_dep_1h.txt", "500@399", "1977-09-05 14:30", "1977-09-08 14:30", "1h"),
            ("horizons_helio_1977_1982_2d.txt", "500@10", "1977-09-06 00:00", "1982-01-01 00:00", "2d"),
            ("horizons_helio_1982_2026_15d.txt", "500@10", "1982-01-01 00:00", "2026-12-19 00:00", "15d"),
            ("horizons_jupiter_flyby_1h.txt", "500@5", "1979-03-01 00:00", "1979-03-10 00:00", "1h"),
            ("horizons_saturn_flyby_1h.txt", "500@6", "1980-11-08 00:00", "1980-11-17 00:00", "1h"),
        ],
    },
    "VOYAGER_2": {
        "scid": "-32",
        "dir": "voyager_2",
        "source": "NASA/JPL Horizons (-32, Voyager 2 Reconstructed + Jacobson 2022 DE440 Refit)",
        "jobs": [
            ("horizons_earth_dep_1h.txt", "500@399", "1977-08-20 16:00", "1977-08-23 16:00", "1h"),
            ("horizons_helio_1977_1990_2d.txt", "500@10", "1977-08-21 00:00", "1990-01-01 00:00", "2d"),
            ("horizons_helio_1990_2026_15d.txt", "500@10", "1990-01-01 00:00", "2026-12-19 00:00", "15d"),
            ("horizons_jupiter_flyby_1h.txt", "500@5", "1979-07-05 00:00", "1979-07-14 00:00", "1h"),
            ("horizons_saturn_flyby_1h.txt", "500@6", "1981-08-21 00:00", "1981-08-30 00:00", "1h"),
            ("horizons_uranus_flyby_1h.txt", "500@7", "1986-01-20 00:00", "1986-01-29 00:00", "1h"),
            ("horizons_neptune_flyby_1h.txt", "500@8", "1989-08-21 00:00", "1989-08-30 00:00", "1h"),
        ],
    },
}


def download_mission(mid: str, refresh: bool = False) -> None:
    cfg = VOYAGER_JOBS[mid]
    ref_dir = EPHEM_BASE / cfg["dir"]
    ref_dir.mkdir(parents=True, exist_ok=True)
    for name, center, start, stop, step in cfg["jobs"]:
        dst = ref_dir / name
        if dst.exists() and not refresh and "$$SOE" in dst.read_text(encoding="utf-8", errors="ignore"):
            print(f"  [cached] {dst.relative_to(HPOP_DIR)}")
            continue
        params = {
            "format": "text",
            "COMMAND": f"'{cfg['scid']}'",
            "OBJ_DATA": "'NO'",
            "MAKE_EPHEM": "'YES'",
            "EPHEM_TYPE": "'VECTORS'",
            "CENTER": f"'{center}'",
            "START_TIME": f"'{start}'",
            "STOP_TIME": f"'{stop}'",
            "STEP_SIZE": f"'{step}'",
            "OUT_UNITS": "'KM-S'",
            "REF_PLANE": "'FRAME'",
            "REF_SYSTEM": "'ICRF'",
            "VEC_TABLE": "'2'",
            "CSV_FORMAT": "'YES'",
        }
        url = "https://ssd.jpl.nasa.gov/api/horizons.api?" + urllib.parse.urlencode(params)
        req = urllib.request.Request(url, headers={"User-Agent": "ASTRAEA-HPOP-Validator/1.0"})
        txt = urllib.request.urlopen(req, timeout=45).read().decode("utf-8", "replace")
        dst.write_text(txt, encoding="utf-8")
        print(f"  [downloaded] {dst.relative_to(HPOP_DIR)} ({len(txt)} bytes, SOE={'$$SOE' in txt})")


def parse_horizons_vectors(path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (jd_tdb, r_km[N,3], v_kms[N,3]) from a Horizons CSV vector table."""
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


def load_hpop_csv(path: Path) -> dict[str, np.ndarray]:
    jds, rh, vh = [], [], []
    with path.open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            jds.append(float(row["jd_tdb"]))
            rh.append([float(row["x_helio_km"]), float(row["y_helio_km"]), float(row["z_helio_km"])])
            vh.append([float(row["vx_helio_kms"]), float(row["vy_helio_kms"]), float(row["vz_helio_kms"])])
    return {
        "jd": np.array(jds, dtype=float),
        "r_helio": np.array(rh, dtype=float),
        "v_helio": np.array(vh, dtype=float),
    }


def compare_helio(hpop: dict[str, np.ndarray], ref_jds: np.ndarray, ref_r: np.ndarray, ref_v: np.ndarray) -> dict[str, Any]:
    jd_min = max(float(hpop["jd"][0]), float(ref_jds[0]))
    jd_max = min(float(hpop["jd"][-1]), float(ref_jds[-1]))
    mask = (ref_jds >= jd_min) & (ref_jds <= jd_max)
    if int(np.sum(mask)) < 3:
        return {"overlap_points": 0}
    tq = ref_jds[mask]
    rq = ref_r[mask]
    vq = ref_v[mask]
    r_interp = np.column_stack([np.interp(tq, hpop["jd"], hpop["r_helio"][:, k]) for k in range(3)])
    v_interp = np.column_stack([np.interp(tq, hpop["jd"], hpop["v_helio"][:, k]) for k in range(3)])
    dr = np.linalg.norm(r_interp - rq, axis=1)
    dv = np.linalg.norm(v_interp - vq, axis=1) * 1000.0  # m/s
    r_mag = np.linalg.norm(rq, axis=1)
    rel_pct = dr / np.maximum(1.0, r_mag) * 100.0
    return {
        "overlap_points": int(len(tq)),
        "pos_rmse_km": round(float(np.sqrt(np.mean(dr**2))), 1),
        "pos_median_km": round(float(np.median(dr)), 1),
        "pos_max_km": round(float(np.max(dr)), 1),
        "pos_rmse_au": round(float(np.sqrt(np.mean(dr**2)) / AU_KM), 5),
        "pos_rel_median_pct": round(float(np.median(rel_pct)), 4),
        "vel_rmse_ms": round(float(np.sqrt(np.mean(dv**2))), 2),
        "vel_max_ms": round(float(np.max(dv)), 2),
        "final_dist_hpop_au": round(float(np.linalg.norm(r_interp[-1]) / AU_KM), 3),
        "final_dist_ref_au": round(float(np.linalg.norm(rq[-1]) / AU_KM), 3),
    }


def validate_mission(mid: str) -> dict[str, Any]:
    cfg = VOYAGER_JOBS[mid]
    ref_dir = EPHEM_BASE / cfg["dir"]
    csv_path = TRAJ_DIR / f"{mid}_full.csv"
    if not csv_path.exists():
        print(f"  [skip] {csv_path} not found yet")
        return {"status": "missing_hpop_csv"}
    hpop = load_hpop_csv(csv_path)
    j1, r1, v1 = parse_horizons_vectors(ref_dir / cfg["jobs"][1][0])
    j2, r2, v2 = parse_horizons_vectors(ref_dir / cfg["jobs"][2][0])
    res_planetary = compare_helio(hpop, j1, r1, v1)
    res_interstellar = compare_helio(hpop, j2, r2, v2)
    j_all = np.concatenate([j1, j2[1:]])
    r_all = np.vstack([r1, r2[1:]])
    v_all = np.vstack([v1, v2[1:]])
    res_full = compare_helio(hpop, j_all, r_all, v_all)
    out = {
        "mission_id": mid,
        "source": cfg["source"],
        "planetary_tour": res_planetary,
        "interstellar_cruise": res_interstellar,
        "full_mission": res_full,
    }
    print(f"  [{mid}] Planetary RMSE: {res_planetary.get('pos_rmse_km')} km ({res_planetary.get('pos_rel_median_pct')}%), "
          f"Interstellar RMSE: {res_interstellar.get('pos_rmse_km')} km ({res_interstellar.get('pos_rel_median_pct')}%), "
          f"2026 dist: HPOP {res_interstellar.get('final_dist_hpop_au')} AU vs Horizons {res_interstellar.get('final_dist_ref_au')} AU")
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--refresh", action="store_true")
    parser.add_argument("--validate", action="store_true")
    args = parser.parse_args()
    if not args.download and not args.validate:
        args.download = True
        args.validate = True
    results = {}
    for mid in ("VOYAGER_1", "VOYAGER_2"):
        print(f"=== {mid} ===")
        if args.download:
            download_mission(mid, refresh=args.refresh)
        if args.validate:
            results[mid] = validate_mission(mid)
    if args.validate:
        out_json = HPOP_DIR / "outputs" / "voyager_validation.json"
        out_json.parent.mkdir(parents=True, exist_ok=True)
        out_json.write_text(json.dumps(results, indent=2, ensure_ascii=False), encoding="utf-8")
        print(f"Saved validation report to {out_json}")


if __name__ == "__main__":
    main()
