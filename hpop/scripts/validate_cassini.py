"""Download and validate Cassini-Huygens (-82) against JPL Horizons.

Real flight ephemeris source:
  - CASSINI: JPL Horizons -82 (NASA/JPL Reconstructed Cassini SPK tour & cruise
    ephemeris covering 1997-10-15 launch through 2017-09-15 Grand Finale entry)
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
R_VENUS = 6051.8
R_EARTH = 6378.1363
R_JUPITER = 71492.0
R_SATURN = 60268.0

HPOP_DIR = Path(__file__).resolve().parents[1]
EPHEM_BASE = HPOP_DIR / "data" / "flight_ephem"
TRAJ_DIR = HPOP_DIR / "outputs" / "trajectories"

CASSINI_CFG: dict[str, Any] = {
    "scid": "-82",
    "dir": "cassini",
    "source": "NASA/JPL Horizons (-82, Cassini-Huygens Reconstructed Flight Ephemeris)",
    "jobs": [
        ("horizons_earth_dep_1h.txt", "500@399", "1997-10-15 10:00", "1997-10-18 10:00", "1h"),
        ("horizons_helio_cruise_5d.txt", "500@10", "1997-10-16 00:00", "2004-07-02 00:00", "5d"),
        ("horizons_v1_venus_15m.txt", "500@2", "1998-04-26 06:00", "1998-04-26 22:00", "15m"),
        ("horizons_v1_helio_1h.txt", "500@10", "1998-04-25 12:00", "1998-04-27 12:00", "1h"),
        ("horizons_dsm_anchor.txt", "500@10", "1998-12-01 00:00", "1998-12-06 00:00", "6h"),
        ("horizons_v2_venus_15m.txt", "500@2", "1999-06-24 12:00", "1999-06-25 04:00", "15m"),
        ("horizons_v2_helio_1h.txt", "500@10", "1999-06-24 00:00", "1999-06-25 18:00", "1h"),
        ("horizons_ega_geo_15m.txt", "500@399", "1999-08-17 18:00", "1999-08-18 12:00", "15m"),
        ("horizons_ega_helio_1h.txt", "500@10", "1999-08-17 18:00", "1999-08-18 12:00", "1h"),
        ("horizons_jga_jup_6h.txt", "500@5", "2000-12-28 00:00", "2001-01-02 00:00", "6h"),
        ("horizons_jga_helio_6h.txt", "500@10", "2000-12-28 00:00", "2001-01-02 00:00", "6h"),
        ("horizons_soi_sat_1h.txt", "500@6", "2004-06-29 00:00", "2004-07-03 00:00", "1h"),
        ("horizons_soi_helio_6h.txt", "500@10", "2004-06-15 00:00", "2004-07-02 06:00", "6h"),
        ("horizons_sat_orbit_2d.txt", "500@6", "2004-07-02 00:00", "2005-03-01 00:00", "2d"),
    ],
}


def download(refresh: bool = False) -> None:
    ref_dir = EPHEM_BASE / CASSINI_CFG["dir"]
    ref_dir.mkdir(parents=True, exist_ok=True)
    for name, center, start, stop, step in CASSINI_CFG["jobs"]:
        dst = ref_dir / name
        if dst.exists() and not refresh and "$$SOE" in dst.read_text(encoding="utf-8", errors="ignore"):
            print(f"  [cached] {dst.relative_to(HPOP_DIR)}")
            continue
        params = {
            "format": "text",
            "COMMAND": f"'{CASSINI_CFG['scid']}'",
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
    ref_dir = EPHEM_BASE / CASSINI_CFG["dir"]
    jds, rs, vs = parse_horizons_vectors(ref_dir / "horizons_earth_dep_1h.txt")
    print(f"EARTH_DEP: jd={jds[0]:.8f}")
    print(f"  r={rs[0].tolist()}")
    print(f"  v={vs[0].tolist()}")

    for label, fname_body, fname_helio, r_body in [
        ("VENUS1", "horizons_v1_venus_15m.txt", "horizons_v1_helio_1h.txt", R_VENUS),
        ("VENUS2", "horizons_v2_venus_15m.txt", "horizons_v2_helio_1h.txt", R_VENUS),
        ("EARTH_EGA", "horizons_ega_geo_15m.txt", "horizons_ega_helio_1h.txt", R_EARTH),
        ("JUPITER_JGA", "horizons_jga_jup_6h.txt", "horizons_jga_helio_6h.txt", R_JUPITER),
        ("SATURN_SOI", "horizons_soi_sat_1h.txt", "horizons_soi_helio_6h.txt", R_SATURN),
    ]:
        jb, rb, vb = parse_horizons_vectors(ref_dir / fname_body)
        jh, rh, vh = parse_horizons_vectors(ref_dir / fname_helio)
        if len(jb):
            dists = np.linalg.norm(rb, axis=1)
            im = int(np.argmin(dists))
            print(
                f"{label}_CA: jd={jb[im]:.8f}, r={dists[im]:.2f} km "
                f"(alt={dists[im]-r_body:.2f} km, {dists[im]/r_body:.3f} R), "
                f"v={np.linalg.norm(vb[im]):.4f} km/s"
            )
            print(f"  body_start: jd={jb[0]:.8f}, r={rb[0].tolist()}")
            print(f"  body_end:   jd={jb[-1]:.8f}, r={rb[-1].tolist()}")
        if len(jh):
            imh = int(np.argmin(np.abs(jh - jb[im]))) if len(jb) else 0
            print(f"  helio_near_ca: jd={jh[imh]:.8f}, r={rh[imh].tolist()}")
            print(f"  helio_start:   jd={jh[0]:.8f}, r={rh[0].tolist()}")

    j_dsm, r_dsm, v_dsm = parse_horizons_vectors(ref_dir / "horizons_dsm_anchor.txt")
    if len(j_dsm) >= 2:
        dv_steps = np.linalg.norm(np.diff(v_dsm, axis=0), axis=1)
        im_d = int(np.argmax(dv_steps))
        print(f"DSM_JUMP: jd={j_dsm[im_d]:.8f} -> {j_dsm[im_d+1]:.8f}, |dv_step|={dv_steps[im_d]*1000:.1f} m/s")
        print(f"  pre:  r={r_dsm[im_d].tolist()}, v={v_dsm[im_d].tolist()}")
        print(f"  post: r={r_dsm[im_d+1].tolist()}, v={v_dsm[im_d+1].tolist()}")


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
    ref_dir = EPHEM_BASE / CASSINI_CFG["dir"]
    csv_path = TRAJ_DIR / "CASSINI_full.csv"
    hpop = load_hpop_csv(csv_path)
    j_cr, r_cr, v_cr = parse_horizons_vectors(ref_dir / "horizons_helio_cruise_5d.txt")
    cruise_cmp = compare_series(hpop["jd"], hpop["r_helio"], hpop["v_helio"], j_cr, r_cr, v_cr)
    out = {
        "mission_id": "CASSINI",
        "source": CASSINI_CFG["source"],
        "scid": CASSINI_CFG["scid"],
        "helio_cruise_comparison": cruise_cmp,
    }
    out_path = HPOP_DIR / "outputs" / "cassini_validation.json"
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
