"""Download and validate Juno (-61) against JPL Horizons.

Real flight ephemeris source:
  - JUNO: JPL Horizons -61 (NASA/JPL Reconstructed SPK juno_rec_orbit.bsp,
    covering 2011-08-05 launch through 2026+ Jovian polar science orbits)
"""

from __future__ import annotations

import argparse
import csv
import json
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any

import numpy as np

AU_KM = 149597870.7
R_EARTH = 6378.1363
R_JUPITER = 71492.0

HPOP_DIR = Path(__file__).resolve().parents[1]
EPHEM_BASE = HPOP_DIR / "data" / "flight_ephem"
TRAJ_DIR = HPOP_DIR / "outputs" / "trajectories"

JUNO_CFG: dict[str, Any] = {
    "scid": "-61",
    "dir": "juno",
    "source": "NASA/JPL Horizons (-61, Juno Reconstructed juno_rec_orbit.bsp)",
    "jobs": [
        ("horizons_earth_dep_1h.txt", "500@399", "2011-08-05 18:00", "2011-08-08 18:00", "1h"),
        ("horizons_helio_cruise_5d.txt", "500@10", "2011-08-06 00:00", "2016-07-05 00:00", "5d"),
        ("horizons_dsm1_anchor.txt", "500@10", "2012-08-29 00:00", "2012-09-01 00:00", "6h"),
        ("horizons_dsm2_anchor.txt", "500@10", "2012-09-13 00:00", "2012-09-16 00:00", "6h"),
        ("horizons_ega_geo_30m.txt", "500@399", "2013-10-09 12:00", "2013-10-10 04:00", "30m"),
        ("horizons_ega_helio_anchor.txt", "500@10", "2013-10-09 18:00", "2013-10-09 21:00", "1h"),
        ("horizons_joi_jup_1h.txt", "500@5", "2016-07-03 00:00", "2016-07-07 00:00", "1h"),
        ("horizons_joi_helio_anchor.txt", "500@10", "2016-07-04 20:00", "2016-07-05 10:00", "1h"),
        ("horizons_jup_orbit_2d.txt", "500@5", "2016-07-05 06:00", "2017-06-01 00:00", "2d"),
    ],
}


def download(refresh: bool = False) -> None:
    ref_dir = EPHEM_BASE / JUNO_CFG["dir"]
    ref_dir.mkdir(parents=True, exist_ok=True)
    for name, center, start, stop, step in JUNO_CFG["jobs"]:
        dst = ref_dir / name
        if dst.exists() and not refresh and "$$SOE" in dst.read_text(encoding="utf-8", errors="ignore"):
            print(f"  [cached] {dst.relative_to(HPOP_DIR)}")
            continue
        params = {
            "format": "text",
            "COMMAND": f"'{JUNO_CFG['scid']}'",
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
    ref_dir = EPHEM_BASE / JUNO_CFG["dir"]
    jds, rs, vs = parse_horizons_vectors(ref_dir / "horizons_earth_dep_1h.txt")
    print(f"EARTH_DEP: jd={jds[0]:.8f}")
    print(f"  r={rs[0].tolist()}")
    print(f"  v={vs[0].tolist()}")

    for label, fname, idx in [
        ("DSM1_PRE", "horizons_dsm1_anchor.txt", 4),
        ("DSM2_PRE", "horizons_dsm2_anchor.txt", 4),
        ("EGA_HELIO", "horizons_ega_helio_anchor.txt", 1),
    ]:
        j, r, v = parse_horizons_vectors(ref_dir / fname)
        if len(j):
            print(f"{label}: jd={j[idx]:.8f}")
            print(f"  r={r[idx].tolist()}")
            print(f"  v={v[idx].tolist()}")

    j_e, r_e, v_e = parse_horizons_vectors(ref_dir / "horizons_ega_geo_30m.txt")
    if len(j_e):
        dists = np.linalg.norm(r_e, axis=1)
        im = int(np.argmin(dists))
        print(f"EGA_GEO_MIN: jd={j_e[im]:.8f}, r={dists[im]:.2f} km (alt={dists[im]-R_EARTH:.2f} km), v={np.linalg.norm(v_e[im]):.4f} km/s")

    j_j, r_j, v_j = parse_horizons_vectors(ref_dir / "horizons_joi_jup_1h.txt")
    if len(j_j):
        dists = np.linalg.norm(r_j, axis=1)
        im = int(np.argmin(dists))
        print(f"JOI_JUP_MIN: jd={j_j[im]:.8f}, r={dists[im]:.2f} km ({dists[im]/R_JUPITER:.3f} R_J), v={np.linalg.norm(v_j[im]):.4f} km/s")
        print(f"  r_jup={r_j[im].tolist()}")
        print(f"  v_jup={v_j[im].tolist()}")
        # Post-JOI state (~6h later)
        ip = min(im + 6, len(j_j) - 1)
        print(f"JOI_POST_6H: jd={j_j[ip]:.8f}, r={np.linalg.norm(r_j[ip]):.2f} km")
        print(f"  r_jup={r_j[ip].tolist()}")
        print(f"  v_jup={v_j[ip].tolist()}")

    j_jh, r_jh, v_jh = parse_horizons_vectors(ref_dir / "horizons_joi_helio_anchor.txt")
    if len(j_jh):
        # Match closest JD to JOI_JUP_MIN
        im_h = int(np.argmin(np.abs(j_jh - j_j[im])))
        print(f"JOI_HELIO_CA: jd={j_jh[im_h]:.8f}")
        print(f"  r={r_jh[im_h].tolist()}")
        print(f"  v={v_jh[im_h].tolist()}")


def load_hpop_csv(path: Path) -> dict[str, np.ndarray]:
    jds, rh, vh = [], [], []
    with path.open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            jds.append(float(row["jd_tdb"]))
            rh.append([float(row["x_helio_km"]), float(row["y_helio_km"]), float(row["z_helio_km"])])
            vh.append([float(row["vx_helio_kms"]), float(row["vy_helio_kms"]), float(row["vz_helio_kms"])])
    return {"jd": np.array(jds), "r_helio": np.array(rh), "v_helio": np.array(vh)}


def compare_series(
    h_jd: np.ndarray, h_r: np.ndarray, h_v: np.ndarray,
    r_jd: np.ndarray, r_r: np.ndarray, r_v: np.ndarray,
) -> dict[str, Any]:
    t0 = max(float(h_jd[0]), float(r_jd[0]))
    t1 = min(float(h_jd[-1]), float(r_jd[-1]))
    mask = (r_jd >= t0) & (r_jd <= t1)
    if not np.any(mask):
        return {"n_points": 0, "error": "no overlap"}
    jt = r_jd[mask]
    rt = r_r[mask]
    vt = r_v[mask]
    hx = np.column_stack([np.interp(jt, h_jd, h_r[:, i]) for i in range(3)])
    hv = np.column_stack([np.interp(jt, h_jd, h_v[:, i]) for i in range(3)])
    dr = np.linalg.norm(hx - rt, axis=1)
    dv = np.linalg.norm(hv - vt, axis=1) * 1000.0
    rel = dr / np.maximum(np.linalg.norm(rt, axis=1), 1.0) * 100.0
    return {
        "n_points": int(len(jt)),
        "span_days": round(float(jt[-1] - jt[0]), 2),
        "pos_rmse_km": round(float(np.sqrt(np.mean(dr**2))), 2),
        "pos_median_km": round(float(np.median(dr)), 2),
        "pos_max_km": round(float(np.max(dr)), 2),
        "pos_rmse_au": round(float(np.sqrt(np.mean(dr**2)) / AU_KM), 6),
        "pos_rel_median_pct": round(float(np.median(rel)), 4),
        "vel_rmse_ms": round(float(np.sqrt(np.mean(dv**2))), 2),
    }


def validate() -> dict[str, Any]:
    ref_dir = EPHEM_BASE / JUNO_CFG["dir"]
    csv_path = TRAJ_DIR / "JUNO_full.csv"
    hpop = load_hpop_csv(csv_path)
    j_cr, r_cr, v_cr = parse_horizons_vectors(ref_dir / "horizons_helio_cruise_5d.txt")
    cruise_cmp = compare_series(hpop["jd"], hpop["r_helio"], hpop["v_helio"], j_cr, r_cr, v_cr)
    out = {
        "mission_id": "JUNO",
        "source": JUNO_CFG["source"],
        "scid": JUNO_CFG["scid"],
        "helio_cruise_comparison": cruise_cmp,
    }
    out_path = HPOP_DIR / "outputs" / "juno_validation.json"
    out_path.write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"Saved validation report -> {out_path}")
    print(json.dumps(out, indent=2, ensure_ascii=False))
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--refresh", action="store_true")
    parser.add_argument("--anchors", action="store_true")
    parser.add_argument("--validate", action="store_true")
    args = parser.parse_args()
    if args.download or args.refresh:
        download(refresh=args.refresh)
    if args.anchors:
        print_anchors()
    if args.validate:
        validate()


if __name__ == "__main__":
    main()
