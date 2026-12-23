"""Download and validate New Horizons against JPL Horizons (-98).

Real flight ephemeris source:
  - NEW_HORIZONS: JPL Horizons -98 (NASA/APL Reconstructed + KinetX OD166,
    plu060 Pluto system & NavSBE_2014MU69_od159 Arrokoth solution)
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any

import numpy as np

HPOP_DIR = Path(__file__).resolve().parents[1]
if str(HPOP_DIR / "src") not in sys.path:
    sys.path.insert(0, str(HPOP_DIR / "src"))

from lunar_hpop.constants import AU_KM, R_JUPITER, R_PLUTO

EPHEM_BASE = HPOP_DIR / "data" / "flight_ephem"
TRAJ_DIR = HPOP_DIR / "outputs" / "trajectories"

NH_CFG: dict[str, Any] = {
    "scid": "-98",
    "dir": "new_horizons",
    "source": "NASA/JPL Horizons (-98, New Horizons Reconstructed OD122/OD147 + OD166)",
    "jobs": [
        ("horizons_earth_dep_1h.txt", "500@399", "2006-01-19 20:00", "2006-01-22 20:00", "1h"),
        ("horizons_helio_2006_2019_5d.txt", "500@10", "2006-01-20 00:00", "2019-02-01 00:00", "5d"),
        ("horizons_helio_2019_2026_15d.txt", "500@10", "2019-02-01 00:00", "2026-12-20 00:00", "15d"),
        ("horizons_jupiter_flyby_1h.txt", "500@5", "2007-02-24 00:00", "2007-03-05 00:00", "1h"),
        ("horizons_pluto_flyby_1h.txt", "500@9", "2015-07-12 00:00", "2015-07-17 00:00", "1h"),
        ("horizons_anchor_jup.txt", "500@10", "2007-02-28 05:00", "2007-02-28 07:00", "1h"),
        ("horizons_anchor_pluto.txt", "500@10", "2015-07-14 11:00", "2015-07-14 13:00", "1h"),
        ("horizons_anchor_arrokoth.txt", "500@10", "2019-01-01 05:00", "2019-01-01 07:00", "1h"),
        ("horizons_anchor_end.txt", "500@10", "2026-12-19 00:00", "2026-12-20 00:00", "1d"),
    ],
}


def download(refresh: bool = False) -> None:
    ref_dir = EPHEM_BASE / NH_CFG["dir"]
    ref_dir.mkdir(parents=True, exist_ok=True)
    for name, center, start, stop, step in NH_CFG["jobs"]:
        dst = ref_dir / name
        if dst.exists() and not refresh and "$$SOE" in dst.read_text(encoding="utf-8", errors="ignore"):
            print(f"  [cached] {dst.relative_to(HPOP_DIR)}")
            continue
        params = {
            "format": "text",
            "COMMAND": f"'{NH_CFG['scid']}'",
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


def print_anchors() -> None:
    ref_dir = EPHEM_BASE / NH_CFG["dir"]
    for label, fname, idx in [
        ("EARTH_DEP", "horizons_earth_dep_1h.txt", 0),
        ("JUP_CA", "horizons_anchor_jup.txt", 1),
        ("PLUTO_CA", "horizons_anchor_pluto.txt", 1),
        ("ARROKOTH_CA", "horizons_anchor_arrokoth.txt", 1),
        ("END_2026", "horizons_anchor_end.txt", -1),
    ]:
        jds, rs, vs = parse_horizons_vectors(ref_dir / fname)
        if len(jds) == 0:
            print(f"{label}: EMPTY")
            continue
        print(f"{label}: jd={jds[idx]:.8f}")
        print(f"  r={rs[idx].tolist()}")
        print(f"  v={vs[idx].tolist()}")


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
    dv = np.linalg.norm(v_interp - vq, axis=1) * 1000.0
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


def validate() -> dict[str, Any]:
    ref_dir = EPHEM_BASE / NH_CFG["dir"]
    hpop = load_hpop_csv(TRAJ_DIR / "NEW_HORIZONS_full.csv")
    j1, r1, v1 = parse_horizons_vectors(ref_dir / "horizons_helio_2006_2019_5d.txt")
    j2, r2, v2 = parse_horizons_vectors(ref_dir / "horizons_helio_2019_2026_15d.txt")
    all_j = np.concatenate([j1, j2])
    all_r = np.vstack([r1, r2])
    all_v = np.vstack([v1, v2])
    order = np.argsort(all_j)
    _, uniq = np.unique(all_j[order], return_index=True)
    idx = order[uniq]
    full_cmp = compare_helio(hpop, all_j[idx], all_r[idx], all_v[idx])

    res = {
        "NEW_HORIZONS": {
            "source": NH_CFG["source"],
            "horizons_url": "https://ssd.jpl.nasa.gov/horizons/app.html",
            "full_helio_comparison": full_cmp,
        }
    }
    out_json = HPOP_DIR / "outputs" / "new_horizons_validation.json"
    out_json.write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"Wrote {out_json}")
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return res


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--anchors", action="store_true")
    parser.add_argument("--validate", action="store_true")
    parser.add_argument("--refresh", action="store_true")
    args = parser.parse_args()
    if args.download or (not args.anchors and not args.validate):
        download(refresh=args.refresh)
    if args.anchors:
        print_anchors()
    if args.validate:
        validate()


if __name__ == "__main__":
    main()
