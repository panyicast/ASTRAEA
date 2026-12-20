"""Probe, download, and validate ESA/JAXA BepiColombo (-121 MPO) against JPL Horizons.

Real flight ephemeris sources checked:
  - -121: BepiColombo MPO (Mercury Planetary Orbiter)
  - -652: BepiColombo MTM (Mercury Transfer Module)
  - -68:  BepiColombo MMO (Mio / Mercury Magnetospheric Orbiter)
"""

from __future__ import annotations

import argparse
import csv
import json
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any

import numpy as np

AU_KM = 149597870.7
R_MERCURY = 2439.7
R_VENUS = 6051.8
R_EARTH = 6378.1363

HPOP_DIR = Path(__file__).resolve().parents[1]
EPHEM_DIR = HPOP_DIR / "data" / "flight_ephem" / "bepicolombo"
TRAJ_DIR = HPOP_DIR / "outputs" / "trajectories"

BEPI_SCID = "-121"
BEPI_SOURCE = (
    "ESA SPICE Service Operational SPK (bc_mpo_fcp_00257_20181020_20270411_v01.bsp, "
    "SKD v434_20261219_003; JPL Horizons -121 unreachable/502 during fetch)"
)

# Initial job list (updated after probing exact Horizons coverage if needed)
DEFAULT_JOBS: list[tuple[str, str, str, str, str]] = [
    ("horizons_earth_dep_1h.txt", "500@399", "2018-10-20 03:00", "2018-10-23 03:00", "1h"),
    ("horizons_helio_cruise_3d.txt", "500@10", "2018-10-21 00:00", "2026-11-25 00:00", "3d"),
    ("horizons_ega_earth_15m.txt", "500@399", "2020-04-09 18:00", "2020-04-10 18:00", "15m"),
    ("horizons_v1ga_venus_15m.txt", "500@299", "2020-10-14 18:00", "2020-10-15 18:00", "15m"),
    ("horizons_v2ga_venus_15m.txt", "500@299", "2021-08-10 04:00", "2021-08-11 04:00", "15m"),
    ("horizons_m1ga_mercury_15m.txt", "500@199", "2021-10-01 12:00", "2021-10-02 12:00", "15m"),
    ("horizons_m2ga_mercury_15m.txt", "500@199", "2022-06-22 22:00", "2022-06-23 22:00", "15m"),
    ("horizons_m3ga_mercury_15m.txt", "500@199", "2023-06-19 08:00", "2023-06-20 08:00", "15m"),
    ("horizons_m4ga_mercury_15m.txt", "500@199", "2024-09-04 10:00", "2024-09-05 10:00", "15m"),
    ("horizons_m5ga_mercury_15m.txt", "500@199", "2024-12-01 02:00", "2024-12-02 02:00", "15m"),
    ("horizons_m6ga_mercury_15m.txt", "500@199", "2025-01-07 18:00", "2025-01-08 18:00", "15m"),
    ("horizons_merc_arr_1h.txt", "500@199", "2026-10-25 00:00", "2026-11-25 00:00", "1h"),
]

FLYBY_META: list[tuple[str, str, float]] = [
    ("EGA_EARTH", "horizons_ega_earth_15m.txt", R_EARTH),
    ("V1GA_VENUS", "horizons_v1ga_venus_15m.txt", R_VENUS),
    ("V2GA_VENUS", "horizons_v2ga_venus_15m.txt", R_VENUS),
    ("M1GA_MERCURY", "horizons_m1ga_mercury_15m.txt", R_MERCURY),
    ("M2GA_MERCURY", "horizons_m2ga_mercury_15m.txt", R_MERCURY),
    ("M3GA_MERCURY", "horizons_m3ga_mercury_15m.txt", R_MERCURY),
    ("M4GA_MERCURY", "horizons_m4ga_mercury_15m.txt", R_MERCURY),
    ("M5GA_MERCURY", "horizons_m5ga_mercury_15m.txt", R_MERCURY),
    ("M6GA_MERCURY", "horizons_m6ga_mercury_15m.txt", R_MERCURY),
]


def _horizons_get(params: dict[str, str], timeout: int = 60, retries: int = 3) -> str:
    url = "https://ssd.jpl.nasa.gov/api/horizons.api?" + urllib.parse.urlencode(params)
    last_err: Exception | None = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "ASTRAEA-HPOP-Validator/1.0"})
            return urllib.request.urlopen(req, timeout=timeout).read().decode("utf-8", "replace")
        except urllib.error.HTTPError as exc:
            body = exc.read().decode("utf-8", "replace")[:200]
            last_err = exc
            if attempt < retries:
                wait_s = 2.0 * attempt
                print(f"    [retry {attempt}/{retries}] HTTP {exc.code}: {body!r} (sleeping {wait_s:.0f}s)", flush=True)
                time.sleep(wait_s)
        except (urllib.error.URLError, TimeoutError) as exc:
            last_err = exc
            if attempt < retries:
                wait_s = 2.0 * attempt
                print(f"    [retry {attempt}/{retries}] {exc} (sleeping {wait_s:.0f}s)", flush=True)
                time.sleep(wait_s)
    assert last_err is not None
    raise last_err


def probe() -> None:
    EPHEM_DIR.mkdir(parents=True, exist_ok=True)
    for scid in ("-121", "-652", "-68"):
        print(f"\n=== PROBING HORIZONS {scid} ===", flush=True)
        txt = _horizons_get({
            "format": "text",
            "COMMAND": f"'{scid}'",
            "OBJ_DATA": "'YES'",
            "MAKE_EPHEM": "'NO'",
        })
        dst = EPHEM_DIR / f"probe_{scid.replace('-', 'm')}.txt"
        dst.write_text(txt, encoding="utf-8")
        lines = txt.splitlines()
        for line in lines:
            if any(k in line for k in ("Target body name", "Trajectory", "Start time", "Stop time", "2018-", "2019-", "2020-", "2021-", "2022-", "2023-", "2024-", "2025-", "2026-", "2027-", "SPK", "ERROR", "No matches", "Cannot find", "Coverage")):
                print(line[:140])


def download(refresh: bool = False) -> None:
    EPHEM_DIR.mkdir(parents=True, exist_ok=True)
    for name, center, start, stop, step in DEFAULT_JOBS:
        dst = EPHEM_DIR / name
        if dst.exists() and not refresh and "$$SOE" in dst.read_text(encoding="utf-8", errors="ignore"):
            print(f"  [cached] {dst.relative_to(HPOP_DIR)}")
            continue
        params = {
            "format": "text",
            "COMMAND": f"'{BEPI_SCID}'",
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
        txt = _horizons_get(params, timeout=90)
        dst.write_text(txt, encoding="utf-8")
        has_soe = "$$SOE" in txt
        print(f"  [downloaded] {dst.relative_to(HPOP_DIR)} ({len(txt)} bytes, SOE={has_soe})")
        if not has_soe:
            for ln in txt.splitlines():
                if ln.strip():
                    print("    ", ln[:120])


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


def parse_horizons_with_cal(path: Path) -> tuple[np.ndarray, list[str], np.ndarray, np.ndarray]:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    in_data = False
    jds, cals, rs, vs = [], [], [], []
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
        cals.append(parts[1])
        rs.append([float(parts[2]), float(parts[3]), float(parts[4])])
        vs.append([float(parts[5]), float(parts[6]), float(parts[7])])
    return np.array(jds, dtype=float), cals, np.array(rs, dtype=float), np.array(vs, dtype=float)


def print_anchors() -> None:
    jd_d, cal_d, r_d, v_d = parse_horizons_with_cal(EPHEM_DIR / "horizons_earth_dep_1h.txt")
    if len(jd_d):
        print(f"EARTH_DEP: start={cal_d[0]} (jd={jd_d[0]:.8f}) end={cal_d[-1]} r0_mag={np.linalg.norm(r_d[0]):.1f} km")
    jd_c, cal_c, r_c, v_c = parse_horizons_with_cal(EPHEM_DIR / "horizons_helio_cruise_3d.txt")
    if len(jd_c):
        print(f"HELIO_CRUISE: n={len(jd_c)} start={cal_c[0]} end={cal_c[-1]}")
        # Check for large discontinuities in 3d cruise
        dr = np.linalg.norm(np.diff(r_c, axis=0), axis=1)
        dv = np.linalg.norm(np.diff(v_c, axis=0), axis=1)
        bad_idx = np.where((dr > 3e7) | (dv > 15.0))[0]
        if len(bad_idx):
            print(f"  LARGE JUMPS in cruise: {len(bad_idx)}")
            for bi in bad_idx[:10]:
                print(f"    {cal_c[bi]} -> {cal_c[bi+1]}: dr={dr[bi]:.0f} km, dv={dv[bi]:.2f} km/s")
    for label, fname, r_body in FLYBY_META:
        p = EPHEM_DIR / fname
        if not p.exists():
            continue
        jb, cb, rb, vb = parse_horizons_with_cal(p)
        if len(jb):
            dists = np.linalg.norm(rb, axis=1)
            im = int(np.argmin(dists))
            print(
                f"{label}_CA: {cb[im]} (jd={jb[im]:.6f}), r={dists[im]:.2f} km, "
                f"alt={dists[im]-r_body:.2f} km, v={np.linalg.norm(vb[im]):.4f} km/s | "
                f"span={cb[0]} .. {cb[-1]}"
            )
    p_arr = EPHEM_DIR / "horizons_merc_arr_1h.txt"
    if p_arr.exists():
        ja, ca, ra, va = parse_horizons_with_cal(p_arr)
        if len(ja):
            dists = np.linalg.norm(ra, axis=1)
            im = int(np.argmin(dists))
            print(
                f"MERC_ARR: n={len(ja)} start={ca[0]} end={ca[-1]} | "
                f"min_r={dists[im]:.2f} km (alt={dists[im]-R_MERCURY:.2f} km) at {ca[im]}, "
                f"v={np.linalg.norm(va[im]):.4f} km/s"
            )


def load_hpop_csv(path: Path) -> dict[str, np.ndarray]:
    jds, rh, vh, rt, vt = [], [], [], [], []
    with path.open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            jds.append(float(row["jd_tdb"]))
            rh.append([float(row["x_helio_km"]), float(row["y_helio_km"]), float(row["z_helio_km"])])
            vh.append([float(row["vx_helio_kms"]), float(row["vy_helio_kms"]), float(row["vz_helio_kms"])])
            rt.append([float(row["x_target_km"]), float(row["y_target_km"]), float(row["z_target_km"])])
            vt.append([float(row["vx_target_kms"]), float(row["vy_target_kms"]), float(row["vz_target_kms"])])
    return {
        "jd": np.array(jds),
        "r_helio": np.array(rh),
        "v_helio": np.array(vh),
        "r_merc": np.array(rt),
        "v_merc": np.array(vt),
    }


def compare_series(
    h_jd: np.ndarray, h_r: np.ndarray, h_v: np.ndarray,
    r_jd: np.ndarray, r_r: np.ndarray, r_v: np.ndarray,
) -> dict[str, Any]:
    t0 = max(float(h_jd[0]), float(r_jd[0]))
    t1 = min(float(h_jd[-1]), float(r_jd[-1]))
    mask = (r_jd >= t0) & (r_jd <= t1)
    if not np.any(mask):
        return {"n_points": 0, "error": "no overlap"}
    jt, rt, vt = r_jd[mask], r_r[mask], r_v[mask]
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
        "vel_max_ms": round(float(np.max(dv)), 2),
    }


def validate() -> dict[str, Any]:
    hpop = load_hpop_csv(TRAJ_DIR / "BEPICOLOMBO_full.csv")
    j_cr, r_cr, v_cr = parse_horizons_vectors(EPHEM_DIR / "horizons_helio_cruise_3d.txt")
    cruise_cmp = compare_series(hpop["jd"], hpop["r_helio"], hpop["v_helio"], j_cr, r_cr, v_cr)

    summary_path = HPOP_DIR / "outputs" / "bepicolombo_summary.json"
    summary_flybys: dict[str, Any] = {}
    if summary_path.exists():
        summary_flybys = json.loads(summary_path.read_text(encoding="utf-8")).get("flybys", {})

    key_map = {
        "EGA_EARTH": "ega_earth",
        "V1GA_VENUS": "v1ga_venus",
        "V2GA_VENUS": "v2ga_venus",
        "M1GA_MERCURY": "m1ga_mercury",
        "M2GA_MERCURY": "m2ga_mercury",
        "M3GA_MERCURY": "m3ga_mercury",
        "M4GA_MERCURY": "m4ga_mercury",
        "M5GA_MERCURY": "m5ga_mercury",
        "M6GA_MERCURY": "m6ga_mercury",
    }

    flyby_cmp: dict[str, Any] = {}
    for label, fname, r_body in FLYBY_META:
        p = EPHEM_DIR / fname
        if not p.exists():
            continue
        jb, cb, rb, vb = parse_horizons_with_cal(p)
        if not len(jb):
            continue
        dists = np.linalg.norm(rb, axis=1)
        im = int(np.argmin(dists))
        ref_alt = float(dists[im] - r_body)
        ref_v = float(np.linalg.norm(vb[im]))
        skey = key_map[label]
        h_fb = summary_flybys.get(skey, {})
        entry: dict[str, Any] = {
            "ref_ca_cal": cb[im],
            "ref_ca_jd": round(float(jb[im]), 6),
            "ref_alt_km": round(ref_alt, 2),
            "ref_v_rel_kms": round(ref_v, 3),
        }
        if h_fb:
            entry["hpop_ca_utc"] = h_fb.get("ca_utc")
            entry["hpop_alt_km"] = h_fb.get("alt_km")
            entry["hpop_v_rel_kms"] = h_fb.get("v_rel_kms")
            entry["alt_err_km"] = round(float(h_fb["alt_km"]) - ref_alt, 2)
            entry["v_rel_err_kms"] = round(float(h_fb["v_rel_kms"]) - ref_v, 3)
        flyby_cmp[skey] = entry

    merc_arr_cmp: dict[str, Any] | None = None
    p_arr = EPHEM_DIR / "horizons_merc_arr_1h.txt"
    if p_arr.exists():
        ja, ra, va = parse_horizons_vectors(p_arr)
        if len(ja):
            merc_arr_cmp = compare_series(hpop["jd"], hpop["r_merc"], hpop["v_merc"], ja, ra, va)

    out = {
        "mission_id": "BEPICOLOMBO",
        "source": BEPI_SOURCE,
        "scid": BEPI_SCID,
        "helio_cruise_comparison": cruise_cmp,
        "mercury_arrival_comparison": merc_arr_cmp,
        "flyby_comparisons": flyby_cmp,
    }
    out_path = HPOP_DIR / "outputs" / "bepicolombo_validation.json"
    out_path.write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"Saved validation report -> {out_path}")
    print(json.dumps(out, indent=2, ensure_ascii=False))
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--probe", action="store_true")
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--refresh", action="store_true")
    parser.add_argument("--anchors", action="store_true")
    parser.add_argument("--validate", action="store_true")
    args = parser.parse_args()
    if args.probe:
        probe()
    if args.download or args.refresh:
        download(refresh=args.refresh)
    if args.anchors:
        print_anchors()
    if args.validate:
        validate()


if __name__ == "__main__":
    main()
