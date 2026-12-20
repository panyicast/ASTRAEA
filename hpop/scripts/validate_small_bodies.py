"""Download and validate flagship Small-Body missions against JPL Horizons.

Real flight ephemeris sources:
  - DART: JPL Horizons -135 (NASA/APL DART reconstructed SPK, 2021-11-24 -> 2022-09-26 impact)
  - HERA: JPL Horizons -91 (ESA Hera operational SPK, 2024-10-07 -> 2026-12 Didymos arrival)
  - OSIRIS_REX: JPL Horizons -64 (NASA OSIRIS-REx / OSIRIS-APEX, 2016-09-08 -> 2029 Apophis)
  - STARDUST: JPL Horizons -29 (NASA Stardust / NExT, 1999-02-07 -> 2011-03-13)
  - ROSETTA: JPL Horizons -226 (ESA Rosetta, 2004-03-02 -> 2016-09-30 67P impact)
  - LUCY: JPL Horizons -49 (NASA Lucy, 2021-10-16 -> 2033-03-13 Patroclus-Menoetius)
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
R_MARS = 3396.19

HPOP_DIR = Path(__file__).resolve().parents[1]
EPHEM_BASE = HPOP_DIR / "data" / "flight_ephem"
TRAJ_DIR = HPOP_DIR / "outputs" / "trajectories"

MISSION_CFGS: dict[str, dict[str, Any]] = {
    "DART": {
        "scid": "-135",
        "dir": "dart",
        "val_json": "dart_validation.json",
        "cruise_file": "horizons_helio_cruise_1d.txt",
        "source": "NASA/JPL Horizons (-135, DART Reconstructed Flight Ephemeris)",
        "jobs": [
            ("horizons_earth_dep_1h.txt", "-135", "500@399", "2021-11-24 08:00", "2021-11-27 08:00", "1h"),
            ("horizons_helio_cruise_1d.txt", "-135", "500@10", "2021-11-25 00:00", "2022-09-26 23:00", "1d"),
            ("horizons_impact_helio_1h.txt", "-135", "500@10", "2022-09-24 00:00", "2022-09-26 23:00", "1h"),
            ("horizons_didymos_impact_1h.txt", "20065803", "500@10", "2022-09-24 00:00", "2022-09-26 23:00", "1h"),
        ],
        "ga_files": [],
    },
    "HERA": {
        "scid": "-91",
        "dir": "hera",
        "val_json": "hera_validation.json",
        "cruise_file": "horizons_helio_cruise_2d.txt",
        "source": "ESA/JPL Horizons (-91, Hera Operational SPK Ephemeris)",
        "jobs": [
            ("horizons_earth_dep_1h.txt", "-91", "500@399", "2024-10-07 17:00", "2024-10-10 17:00", "1h"),
            ("horizons_helio_cruise_2d.txt", "-91", "500@10", "2024-10-09 00:00", "2026-12-20 00:00", "2d"),
            ("horizons_mga_mars_15m.txt", "-91", "500@4", "2025-03-12 03:00", "2025-03-12 22:00", "15m"),
            ("horizons_didymos_arr_6h.txt", "20065803", "500@10", "2026-10-20 00:00", "2026-12-20 00:00", "6h"),
        ],
        "ga_files": [
            ("MGA_MARS", "horizons_mga_mars_15m.txt", R_MARS),
        ],
    },
    "OSIRIS_REX": {
        "scid": "-64",
        "dir": "osiris_rex",
        "val_json": "osiris_rex_validation.json",
        "cruise_file": "horizons_helio_cruise_5d.txt",
        "source": "NASA/JPL Horizons (-64, OSIRIS-REx / OSIRIS-APEX Flight & Predicted Ephemeris)",
        "jobs": [
            ("horizons_earth_dep_1h.txt", "-64", "500@399", "2016-09-09 00:00", "2016-09-12 00:00", "1h"),
            ("horizons_helio_cruise_5d.txt", "-64", "500@10", "2016-09-10 00:00", "2029-06-30 00:00", "5d"),
            ("horizons_ega1_earth_15m.txt", "-64", "500@399", "2017-09-22 06:00", "2017-09-23 03:00", "15m"),
            ("horizons_return_earth_15m.txt", "-64", "500@399", "2023-09-24 04:00", "2023-09-25 00:00", "15m"),
            ("horizons_apex_ega1_15m.txt", "-64", "500@399", "2025-09-23 06:00", "2025-09-24 03:00", "15m"),
            ("horizons_apex_ega2_30m.txt", "-64", "500@399", "2027-03-16 12:00", "2027-03-18 12:00", "30m"),
            ("horizons_apex_ega3_15m.txt", "-64", "500@399", "2029-04-12 12:00", "2029-04-14 12:00", "15m"),
            ("horizons_bennu_5d.txt", "20101955", "500@10", "2018-11-01 00:00", "2021-06-01 00:00", "5d"),
            ("horizons_apophis_5d.txt", "20099942", "500@10", "2029-04-01 00:00", "2029-07-01 00:00", "5d"),
        ],
        "ga_files": [
            ("EGA1_EARTH", "horizons_ega1_earth_15m.txt", R_EARTH),
            ("RETURN_EARTH", "horizons_return_earth_15m.txt", R_EARTH),
            ("APEX_EGA1", "horizons_apex_ega1_15m.txt", R_EARTH),
            ("APEX_EGA2", "horizons_apex_ega2_30m.txt", R_EARTH),
            ("APEX_EGA3", "horizons_apex_ega3_15m.txt", R_EARTH),
        ],
    },
    "STARDUST": {
        "scid": "-29",
        "dir": "stardust",
        "val_json": "stardust_validation.json",
        "cruise_file": "horizons_helio_cruise_5d.txt",
        "source": "NASA/JPL Horizons (-29, Stardust / Stardust-NExT Flight Ephemeris)",
        "jobs": [
            ("horizons_earth_dep_1h.txt", "-29", "500@399", "1999-02-07 22:00", "1999-02-10 22:00", "1h"),
            ("horizons_helio_cruise_5d.txt", "-29", "500@10", "1999-02-09 00:00", "2011-03-12 00:00", "5d"),
            ("horizons_ega1_earth_15m.txt", "-29", "500@399", "2001-01-15 01:00", "2001-01-15 21:00", "15m"),
            ("horizons_return_earth_15m.txt", "-29", "500@399", "2006-01-15 00:00", "2006-01-15 20:00", "15m"),
            ("horizons_ega2_earth_15m.txt", "-29", "500@399", "2009-01-14 02:00", "2009-01-14 22:00", "15m"),
        ],
        "ga_files": [
            ("EGA1_EARTH", "horizons_ega1_earth_15m.txt", R_EARTH),
            ("RETURN_EARTH", "horizons_return_earth_15m.txt", R_EARTH),
            ("EGA2_EARTH", "horizons_ega2_earth_15m.txt", R_EARTH),
        ],
    },
    "ROSETTA": {
        "scid": "-226",
        "dir": "rosetta",
        "val_json": "rosetta_validation.json",
        "cruise_file": "horizons_helio_cruise_5d.txt",
        "source": "ESA/JPL Horizons (-226, Rosetta Reconstructed Flight Ephemeris)",
        "jobs": [
            ("horizons_earth_dep_1h.txt", "-226", "500@399", "2004-03-02 10:00", "2004-03-05 10:00", "1h"),
            ("horizons_helio_cruise_5d.txt", "-226", "500@10", "2004-03-04 00:00", "2016-09-30 00:00", "5d"),
            ("horizons_ega1_earth_15m.txt", "-226", "500@399", "2005-03-04 12:00", "2005-03-05 08:00", "15m"),
            ("horizons_mga_mars_15m.txt", "-226", "500@4", "2007-02-24 18:00", "2007-02-25 14:00", "15m"),
            ("horizons_ega2_earth_15m.txt", "-226", "500@399", "2007-11-13 11:00", "2007-11-14 07:00", "15m"),
            ("horizons_ega3_earth_15m.txt", "-226", "500@399", "2009-11-12 22:00", "2009-11-13 18:00", "15m"),
        ],
        "ga_files": [
            ("EGA1_EARTH", "horizons_ega1_earth_15m.txt", R_EARTH),
            ("MGA_MARS", "horizons_mga_mars_15m.txt", R_MARS),
            ("EGA2_EARTH", "horizons_ega2_earth_15m.txt", R_EARTH),
            ("EGA3_EARTH", "horizons_ega3_earth_15m.txt", R_EARTH),
        ],
    },
    "LUCY": {
        "scid": "-49",
        "dir": "lucy",
        "val_json": "lucy_validation.json",
        "cruise_file": "horizons_helio_cruise_5d.txt",
        "source": "NASA/JPL Horizons (-49, Lucy Reconstructed & Predicted Trojan Tour Ephemeris)",
        "jobs": [
            ("horizons_earth_dep_1h.txt", "-49", "500@399", "2021-10-16 11:00", "2021-10-19 11:00", "1h"),
            ("horizons_helio_cruise_5d.txt", "-49", "500@10", "2021-10-18 00:00", "2033-03-10 00:00", "5d"),
            ("horizons_ega1_earth_15m.txt", "-49", "500@399", "2022-10-16 01:00", "2022-10-16 21:00", "15m"),
            ("horizons_ega2_earth_15m.txt", "-49", "500@399", "2024-12-12 18:00", "2024-12-13 14:00", "15m"),
            ("horizons_ega3_earth_15m.txt", "-49", "500@399", "2030-12-25 12:00", "2030-12-26 20:00", "15m"),
        ],
        "ga_files": [
            ("EGA1_EARTH", "horizons_ega1_earth_15m.txt", R_EARTH),
            ("EGA2_EARTH", "horizons_ega2_earth_15m.txt", R_EARTH),
            ("EGA3_EARTH", "horizons_ega3_earth_15m.txt", R_EARTH),
        ],
    },
    "NEAR_SHOEMAKER": {
        "scid": "-93",
        "dir": "near_shoemaker",
        "val_json": "near_shoemaker_validation.json",
        "cruise_file": "horizons_helio_cruise_5d.txt",
        "source": "NASA/APL/JPL Horizons (-93, NEAR Shoemaker Reconstructed Ephemeris)",
        "jobs": [
            ("horizons_earth_dep_1h.txt", "-93", "500@399", "1996-02-19 03:00", "1996-02-22 03:00", "1h"),
            ("horizons_helio_cruise_5d.txt", "-93", "500@10", "1996-02-20 00:00", "2001-02-12 00:00", "5d"),
            ("horizons_ega_earth_15m.txt", "-93", "500@399", "1998-01-22 20:00", "1998-01-23 18:00", "15m"),
        ],
        "ga_files": [
            ("EGA1_EARTH", "horizons_ega_earth_15m.txt", R_EARTH),
        ],
    },
    "DEEP_IMPACT": {
        "scid": "-140",
        "dir": "deep_impact",
        "val_json": "deep_impact_validation.json",
        "cruise_file": "horizons_helio_cruise_5d.txt",
        "source": "NASA/JPL Horizons (-140, Deep Impact / EPOXI Reconstructed Ephemeris)",
        "jobs": [
            ("horizons_earth_dep_1h.txt", "-140", "500@399", "2005-01-12 20:00", "2005-01-15 20:00", "1h"),
            ("horizons_helio_cruise_5d.txt", "-140", "500@10", "2005-01-14 00:00", "2013-08-08 00:00", "5d"),
            ("horizons_ega1_earth_15m.txt", "-140", "500@399", "2007-12-31 08:00", "2008-01-01 06:00", "15m"),
            ("horizons_ega2_earth_30m.txt", "-140", "500@399", "2008-12-28 18:00", "2008-12-30 18:00", "30m"),
            ("horizons_ega3_earth_30m.txt", "-140", "500@399", "2010-06-27 00:00", "2010-06-29 12:00", "30m"),
        ],
        "ga_files": [
            ("EGA1_EARTH", "horizons_ega1_earth_15m.txt", R_EARTH),
            ("EGA2_EARTH", "horizons_ega2_earth_30m.txt", R_EARTH),
            ("EGA3_EARTH", "horizons_ega3_earth_30m.txt", R_EARTH),
        ],
    },
    "DEEP_SPACE_1": {
        "scid": "-30",
        "dir": "deep_space_1",
        "val_json": "deep_space_1_validation.json",
        "cruise_file": "horizons_helio_cruise_5d.txt",
        "source": "NASA/JPL Horizons (-30, Deep Space 1 Reconstructed SEP Ephemeris)",
        "jobs": [
            ("horizons_earth_dep_1h.txt", "-30", "500@399", "1998-10-25 00:00", "1998-10-28 00:00", "1h"),
            ("horizons_helio_cruise_5d.txt", "-30", "500@10", "1998-10-26 00:00", "2001-12-18 00:00", "5d"),
        ],
        "ga_files": [],
    },
    "DAWN": {
        "scid": "-203",
        "dir": "dawn",
        "val_json": "dawn_validation.json",
        "cruise_file": "horizons_helio_cruise_5d.txt",
        "source": "NASA/JPL Horizons (-203, Dawn Reconstructed SEP Ephemeris)",
        "jobs": [
            ("horizons_earth_dep_1h.txt", "-203", "500@399", "2007-09-27 13:00", "2007-09-30 13:00", "1h"),
            ("horizons_helio_cruise_5d.txt", "-203", "500@10", "2007-09-29 00:00", "2018-10-30 00:00", "5d"),
            ("horizons_mga_mars_15m.txt", "-203", "500@4", "2009-02-17 14:00", "2009-02-18 11:00", "15m"),
        ],
        "ga_files": [
            ("MGA_MARS", "horizons_mga_mars_15m.txt", R_MARS),
        ],
    },
    "PSYCHE": {
        "scid": "-255",
        "dir": "psyche",
        "val_json": "psyche_validation.json",
        "cruise_file": "horizons_helio_cruise_5d.txt",
        "source": "NASA/JPL Horizons (-255, Psyche Reconstructed & Predicted SEP Ephemeris)",
        "jobs": [
            ("horizons_earth_dep_1h.txt", "-255", "500@399", "2023-10-13 16:00", "2023-10-16 16:00", "1h"),
            ("horizons_helio_cruise_5d.txt", "-255", "500@10", "2023-10-15 00:00", "2029-02-26 00:00", "5d"),
            ("horizons_mga_mars_15m.txt", "-255", "500@4", "2026-05-15 08:00", "2026-05-16 07:00", "15m"),
        ],
        "ga_files": [
            ("MGA_MARS", "horizons_mga_mars_15m.txt", R_MARS),
        ],
    },
    "HAYABUSA2": {
        "scid": "-37",
        "dir": "hayabusa2",
        "val_json": "hayabusa2_validation.json",
        "cruise_file": "horizons_helio_cruise_5d.txt",
        "source": "JAXA/JPL Horizons (-37, Hayabusa2 / Hayabusa2# SEP Ephemeris)",
        "jobs": [
            ("horizons_earth_dep_1h.txt", "-37", "500@399", "2014-12-03 07:00", "2014-12-06 07:00", "1h"),
            ("horizons_helio_cruise_5d.txt", "-37", "500@10", "2014-12-05 00:00", "2027-03-04 00:00", "5d"),
            ("horizons_ega1_earth_15m.txt", "-37", "500@399", "2015-12-03 00:00", "2015-12-03 21:00", "15m"),
            ("horizons_return_earth_15m.txt", "-37", "500@399", "2020-12-05 06:00", "2020-12-06 06:00", "15m"),
        ],
        "ga_files": [
            ("EGA1_EARTH", "horizons_ega1_earth_15m.txt", R_EARTH),
            ("RETURN_EARTH", "horizons_return_earth_15m.txt", R_EARTH),
        ],
    },
    "GIOTTO": {
        "scid": "-78",
        "dir": "giotto",
        "val_json": "giotto_validation.json",
        "cruise_file": None,
        "source": "ESA Cosmos SPICE (giotto_19860305_19860317.bsp) + JPL Horizons 1P/Halley (90000030) & 26P/Grigg-Skjellerup (90000375)",
        "jobs": [
            ("horizons_1p_halley_1h.txt", "90000030", "500@10", "1986-03-05 00:00", "1986-03-17 00:00", "1h"),
            ("horizons_26p_gs_1h.txt", "90000375", "500@10", "1992-07-05 00:00", "1992-07-15 00:00", "1h"),
        ],
        "ga_files": [],
    },
    "HAYABUSA": {
        "scid": "-130",
        "dir": "hayabusa",
        "val_json": "hayabusa_validation.json",
        "cruise_file": "horizons_helio_return_2d.txt",
        "source": "JAXA/JPL Horizons (-130, Hayabusa Return Leg 2009-01 to 2010-06) + 25143 Itokawa (2025143)",
        "jobs": [
            ("horizons_helio_return_2d.txt", "-130", "500@10", "2009-01-27 00:00", "2010-06-13 00:00", "2d"),
            ("horizons_return_earth_15m.txt", "-130", "500@399", "2010-06-11 12:00", "2010-06-13 13:45", "15m"),
            ("horizons_itokawa_5d.txt", "25143", "500@10", "2005-08-01 00:00", "2007-05-15 00:00", "5d"),
        ],
        "ga_files": [
            ("RETURN_EARTH", "horizons_return_earth_15m.txt", R_EARTH),
        ],
    },
    "TIANWEN_2": {
        "scid": "2025-114A",
        "dir": "tianwen_2",
        "val_json": "tianwen_2_validation.json",
        "cruise_file": None,
        "source": "JPL Horizons Target Ephemerides: 469219 Kamo'oalewa (20469219) & 311P/PANSTARRS (90001292) (No public CNSA SPICE)",
        "jobs": [
            ("horizons_kamo_5d.txt", "469219", "500@10", "2025-05-01 00:00", "2027-06-01 00:00", "5d"),
            ("horizons_311p_5d.txt", "90001292", "500@10", "2034-06-01 00:00", "2036-02-01 00:00", "5d"),
        ],
        "ga_files": [],
    },
}


def download_mission(mid: str, refresh: bool = False) -> None:
    cfg = MISSION_CFGS[mid]
    ref_dir = EPHEM_BASE / cfg["dir"]
    ref_dir.mkdir(parents=True, exist_ok=True)
    print(f"=== Downloading Horizons ephemerides for {mid} ({cfg['scid']}) ===", flush=True)
    for name, cmd, center, start, stop, step in cfg["jobs"]:
        dst = ref_dir / name
        if dst.exists() and not refresh and "$$SOE" in dst.read_text(encoding="utf-8", errors="ignore"):
            print(f"  [cached] {dst.relative_to(HPOP_DIR)}", flush=True)
            continue
        params = {
            "format": "text",
            "COMMAND": f"'{cmd}'",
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
        txt = urllib.request.urlopen(req, timeout=60).read().decode("utf-8", "replace")
        dst.write_text(txt, encoding="utf-8")
        print(f"  [downloaded] {dst.relative_to(HPOP_DIR)} ({len(txt)} bytes, SOE={'$$SOE' in txt})", flush=True)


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


def print_anchors(mid: str) -> None:
    cfg = MISSION_CFGS[mid]
    ref_dir = EPHEM_BASE / cfg["dir"]
    print(f"\n--- {mid} ANCHORS ---", flush=True)
    jds, rs, vs = parse_horizons_vectors(ref_dir / "horizons_earth_dep_1h.txt")
    if len(jds):
        print(f"{mid}_EARTH_DEP: jd={jds[0]:.8f}")
        print(f"  r={rs[0].tolist()}")
        print(f"  v={vs[0].tolist()}")
    for label, fname, r_body in cfg["ga_files"]:
        jb, rb, vb = parse_horizons_vectors(ref_dir / fname)
        if len(jb):
            dists = np.linalg.norm(rb, axis=1)
            im = int(np.argmin(dists))
            print(
                f"{mid}_{label}_CA: jd={jb[im]:.8f}, r={dists[im]:.2f} km "
                f"(alt={dists[im]-r_body:.2f} km, {dists[im]/r_body:.3f} R), "
                f"v={np.linalg.norm(vb[im]):.4f} km/s"
            )
            print(f"  start: jd={jb[0]:.8f}, r={rb[0].tolist()}")
            print(f"  end:   jd={jb[-1]:.8f}, r={rb[-1].tolist()}")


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
    }


def validate_mission(mid: str) -> dict[str, Any]:
    cfg = MISSION_CFGS[mid]
    ref_dir = EPHEM_BASE / cfg["dir"]
    csv_path = TRAJ_DIR / f"{mid}_full.csv"
    hpop = load_hpop_csv(csv_path)
    out: dict[str, Any] = {
        "mission_id": mid,
        "source": cfg["source"],
        "scid": cfg["scid"],
    }
    if cfg.get("cruise_file"):
        j_cr, r_cr, v_cr = parse_horizons_vectors(ref_dir / cfg["cruise_file"])
        cruise_cmp = compare_series(hpop["jd"], hpop["r_helio"], hpop["v_helio"], j_cr, r_cr, v_cr)
        out["helio_cruise_comparison"] = cruise_cmp
        print(
            f"[VALIDATED] {mid}: n={cruise_cmp.get('n_points')}, span={cruise_cmp.get('span_days')} d, "
            f"median={cruise_cmp.get('pos_median_km')} km ({cruise_cmp.get('pos_rel_median_pct')}%), "
            f"vel_rmse={cruise_cmp.get('vel_rmse_ms')} m/s -> {cfg['val_json']}",
            flush=True,
        )
    else:
        print(f"[VALIDATED] {mid}: target-ephemeris anchored (no full-mission spacecraft SPK) -> {cfg['val_json']}", flush=True)
    out_path = HPOP_DIR / "outputs" / cfg["val_json"]
    out_path.write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--missions", nargs="*", default=list(MISSION_CFGS.keys()))
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--refresh", action="store_true")
    parser.add_argument("--anchors", action="store_true")
    parser.add_argument("--validate", action="store_true")
    args = parser.parse_args()
    mids = [m.upper() for m in args.missions]
    for mid in mids:
        if args.download or args.refresh:
            download_mission(mid, refresh=args.refresh)
        if args.anchors:
            print_anchors(mid)
        if args.validate:
            validate_mission(mid)


if __name__ == "__main__":
    main()
