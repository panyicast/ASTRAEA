"""Download and validate Mars missions (MAVEN, Hope, Mars Express, MOM) against JPL Horizons.

Real flight ephemeris sources:
  - MAVEN:        JPL Horizons -202 (NASA/NAIF official reconstructed SPK)
  - HOPE:         JPL Horizons -62  (MBRSC/JPL Emirates Mars Mission SPK)
  - MARS_EXPRESS: JPL Horizons -41  (ESA SPICE ORHM/ORMM reconstructed SPK)
  - MOM:          JPL Horizons -3   (ISRO/DSN/JPL reconstructed SPK)
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any

import numpy as np

from lunar_hpop.constants import AU_KM, GM_EARTH as MU_EARTH, GM_MARS as MU_MARS, R_MARS

HPOP_DIR = Path(__file__).resolve().parents[1]
EPHEM_BASE = HPOP_DIR / "data" / "flight_ephem"
TRAJ_DIR = HPOP_DIR / "outputs" / "trajectories"

MISSION_JOBS: dict[str, dict[str, Any]] = {
    "MAVEN": {
        "scid": "-202",
        "dir": "maven",
        "source": "NASA/JPL Horizons (-202, MAVEN Official Reconstructed SPK)",
        "jobs": [
            ("horizons_earth_dep_1h.txt", "500@399", "2013-11-18 20:00", "2013-11-22 00:00", "1h"),
            ("horizons_helio_cruise_12h.txt", "500@10", "2013-11-19 00:00", "2014-09-22 00:00", "12h"),
            ("horizons_mars_arr_1h.txt", "500@499", "2014-09-18 00:00", "2014-09-25 00:00", "1h"),
            ("horizons_mars_science_1h.txt", "500@499", "2014-11-16 00:00", "2014-11-26 00:00", "1h"),
        ],
    },
    "HOPE": {
        "scid": "-62",
        "dir": "hope",
        "source": "NASA/JPL Horizons (-62, Emirates Mars Mission Hope)",
        "jobs": [
            ("horizons_earth_dep_1h.txt", "500@399", "2020-07-20 00:00", "2020-07-23 00:00", "1h"),
            ("horizons_helio_cruise_12h.txt", "500@10", "2020-07-20 00:00", "2021-02-09 12:00", "12h"),
            ("horizons_mars_arr_1h.txt", "500@499", "2021-02-06 00:00", "2021-02-12 00:00", "1h"),
        ],
    },
    "MARS_EXPRESS": {
        "scid": "-41",
        "dir": "mars_express",
        "source": "ESA SPICE / JPL Horizons (-41, Mars Express ORHM/ORMM)",
        "jobs": [
            ("horizons_earth_dep_1h.txt", "500@399", "2003-06-02 20:00", "2003-06-06 00:00", "1h"),
            ("horizons_helio_cruise_12h.txt", "500@10", "2003-06-03 00:00", "2003-12-25 00:00", "12h"),
            ("horizons_mars_arr_1h.txt", "500@499", "2003-12-22 19:00", "2003-12-29 00:00", "1h"),
            ("horizons_mars_science_1h.txt", "500@499", "2004-05-12 00:00", "2004-05-16 00:00", "1h"),
        ],
    },
    "MOM": {
        "scid": "-3",
        "dir": "mom",
        "source": "ISRO / DSN / JPL Horizons (-3, Mars Orbiter Mission Mangalyaan)",
        "jobs": [
            ("horizons_earth_dep_1h.txt", "500@399", "2013-12-01 00:00", "2013-12-04 00:00", "1h"),
            ("horizons_helio_cruise_12h.txt", "500@10", "2013-12-01 00:00", "2014-09-24 00:00", "12h"),
            ("horizons_mars_arr_1h.txt", "500@499", "2014-09-20 00:00", "2014-09-28 00:00", "1h"),
        ],
    },
    "MRO": {
        "scid": "-74",
        "dir": "mro",
        "source": "NASA/JPL Horizons (-74, Mars Reconnaissance Orbiter Reconstructed SPK)",
        "jobs": [
            ("horizons_earth_dep_1h.txt", "500@399", "2005-08-12 13:00", "2005-08-15 12:00", "1h"),
            ("horizons_helio_cruise_12h.txt", "500@10", "2005-08-13 00:00", "2006-03-10 20:00", "12h"),
            ("horizons_mars_arr_1h.txt", "500@499", "2006-03-08 00:00", "2006-03-14 00:00", "1h"),
            ("horizons_mars_science_1h.txt", "500@499", "2006-11-10 00:00", "2006-11-12 00:00", "1h"),
        ],
    },
    "MARS_ODYSSEY": {
        "scid": "-53",
        "dir": "mars_odyssey",
        "source": "NASA/JPL Horizons (-53, 2001 Mars Odyssey Reconstructed SPK)",
        "jobs": [
            ("horizons_earth_dep_1h.txt", "500@399", "2001-04-07 16:00", "2001-04-10 12:00", "1h"),
            ("horizons_helio_cruise_12h.txt", "500@10", "2001-04-08 00:00", "2001-10-24 00:00", "12h"),
            ("horizons_mars_arr_1h.txt", "500@499", "2001-10-21 00:00", "2001-10-26 00:00", "1h"),
            ("horizons_mars_science_1h.txt", "500@499", "2002-02-15 00:00", "2002-02-17 00:00", "1h"),
        ],
    },
    "EXOMARS_TGO": {
        "scid": "-143",
        "dir": "exomars_tgo",
        "source": "ESA SPICE / JPL Horizons (-143, ExoMars Trace Gas Orbiter)",
        "jobs": [
            ("horizons_earth_dep_1h.txt", "500@399", "2016-03-14 21:00", "2016-03-17 12:00", "1h"),
            ("horizons_helio_cruise_12h.txt", "500@10", "2016-03-15 00:00", "2016-10-19 10:00", "12h"),
            ("horizons_mars_arr_1h.txt", "500@499", "2016-10-16 00:00", "2016-10-24 00:00", "1h"),
            ("horizons_mars_science_1h.txt", "500@499", "2018-04-25 00:00", "2018-04-27 00:00", "1h"),
        ],
    },
    "MARS_2020": {
        "scid": "-168",
        "dir": "mars_2020",
        "source": "NASA/JPL Horizons (-168, Mars 2020 Perseverance Reconstructed SPK)",
        "jobs": [
            ("horizons_earth_dep_1h.txt", "500@399", "2020-07-30 13:00", "2020-08-02 12:00", "1h"),
            ("horizons_helio_cruise_12h.txt", "500@10", "2020-07-31 00:00", "2021-02-18 18:00", "12h"),
            ("horizons_mars_arr_1h.txt", "500@499", "2021-02-16 00:00", "2021-02-18 20:00", "1h"),
        ],
    },
}


def download_mission(mid: str, refresh: bool = False) -> None:
    cfg = MISSION_JOBS[mid]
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
        txt = urllib.request.urlopen(req, timeout=30).read().decode("utf-8", "replace")
        dst.write_text(txt, encoding="utf-8")
        print(f"  [downloaded] {dst.relative_to(HPOP_DIR)} ({len(txt)} bytes, SOE={'$$SOE' in txt})")


def parse_horizons_vectors(path: Path) -> tuple[np.ndarray, list[str], np.ndarray, np.ndarray]:
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    if "$$SOE" not in lines or "$$EOE" not in lines:
        return np.array([]), [], np.empty((0, 3)), np.empty((0, 3))
    i0 = lines.index("$$SOE") + 1
    i1 = lines.index("$$EOE")
    jds, cal, pos, vel = [], [], [], []
    for line in lines[i0:i1]:
        parts = [p.strip() for p in line.split(",")]
        if len(parts) < 8:
            continue
        jds.append(float(parts[0]))
        cal.append(parts[1])
        pos.append([float(parts[2]), float(parts[3]), float(parts[4])])
        vel.append([float(parts[5]), float(parts[6]), float(parts[7])])
    return np.array(jds), cal, np.array(pos), np.array(vel)


def rv_to_elements(r: np.ndarray, v: np.ndarray, mu: float) -> dict[str, float]:
    rmag = float(np.linalg.norm(r))
    vmag = float(np.linalg.norm(v))
    h = np.cross(r, v)
    hmag = float(np.linalg.norm(h))
    inc = math.degrees(math.acos(max(-1.0, min(1.0, h[2] / hmag)))) if hmag > 0 else 0.0
    evec = np.cross(v, h) / mu - r / rmag
    ecc = float(np.linalg.norm(evec))
    energy = 0.5 * vmag * vmag - mu / rmag
    a = -mu / (2.0 * energy) if abs(energy) > 1e-12 else float("inf")
    c3 = 2.0 * energy
    vinf = math.sqrt(max(0.0, c3))
    out: dict[str, float] = {
        "r_km": rmag,
        "v_kms": vmag,
        "a_km": a,
        "e": ecc,
        "inc_deg": inc,
        "c3_km2s2": c3,
        "vinf_kms": vinf,
    }
    if a > 0 and ecc < 1.0:
        out["hp_km"] = a * (1.0 - ecc) - R_MARS
        out["ha_km"] = a * (1.0 + ecc) - R_MARS
        out["period_h"] = 2.0 * math.pi * math.sqrt((a ** 3) / mu) / 3600.0
    else:
        rp = a * (1.0 - ecc) if math.isfinite(a) else rmag
        out["hp_km"] = rp - R_MARS
    return out


def compute_outgoing_vinf(r_eci: np.ndarray, v_eci: np.ndarray, mu: float = MU_EARTH) -> np.ndarray:
    rmag = float(np.linalg.norm(r_eci))
    vmag = float(np.linalg.norm(v_eci))
    c3 = vmag * vmag - 2.0 * mu / rmag
    vinf = math.sqrt(max(0.0, c3))
    h = np.cross(r_eci, v_eci)
    hmag = float(np.linalg.norm(h))
    evec = np.cross(v_eci, h) / mu - r_eci / rmag
    ecc = float(np.linalg.norm(evec))
    p_hat = evec / ecc
    q_hat = np.cross(h / hmag, p_hat)
    cos_nu_inf = -1.0 / ecc
    sin_nu_inf = math.sqrt(max(0.0, 1.0 - cos_nu_inf * cos_nu_inf))
    s_hat = cos_nu_inf * p_hat + sin_nu_inf * q_hat
    return vinf * s_hat


def inspect_mission(mid: str) -> None:
    cfg = MISSION_JOBS[mid]
    ref_dir = EPHEM_BASE / cfg["dir"]
    print(f"\n================ {mid} (Horizons {cfg['scid']}) ================")
    jd_dep, cal_dep, r_dep, v_dep = parse_horizons_vectors(ref_dir / "horizons_earth_dep_1h.txt")
    if len(jd_dep):
        idx = min(24, len(jd_dep) - 1)
        coe = rv_to_elements(r_dep[idx], v_dep[idx], MU_EARTH)
        vinf_v = compute_outgoing_vinf(r_dep[idx], v_dep[idx], MU_EARTH)
        print(f"  Earth dep @ {cal_dep[idx]}: r={coe['r_km']:.1f} km, C3={coe['c3_km2s2']:.4f}, "
              f"v_inf={coe['vinf_kms']:.5f} km/s, inc={coe['inc_deg']:.2f} deg")
        print(f"  Outgoing v_inf_vec = [{vinf_v[0]:.6f}, {vinf_v[1]:.6f}, {vinf_v[2]:.6f}]")
    else:
        print("  [WARN] No Earth departure ephemeris in Horizons.")

    jd_arr, cal_arr, r_arr, v_arr = parse_horizons_vectors(ref_dir / "horizons_mars_arr_1h.txt")
    if len(jd_arr):
        coe_app = rv_to_elements(r_arr[min(24, len(jd_arr) - 1)], v_arr[min(24, len(jd_arr) - 1)], MU_MARS)
        coe_cap = rv_to_elements(r_arr[-1], v_arr[-1], MU_MARS)
        rmag = np.linalg.norm(r_arr, axis=1)
        i_min = int(np.argmin(rmag))
        print(f"  Mars approach @ {cal_arr[min(24, len(jd_arr)-1)]}: v_inf={coe_app['vinf_kms']:.4f} km/s, inc_MCI={coe_app['inc_deg']:.2f} deg")
        print(f"  Mars min r (1h) @ {cal_arr[i_min]}: r={rmag[i_min]:.1f} km (h={rmag[i_min]-R_MARS:.1f} km)")
        print(f"  Mars post-MOI @ {cal_arr[-1]}: hp={coe_cap.get('hp_km', 0):.1f} km, ha={coe_cap.get('ha_km', 0):.1f} km, "
              f"inc_MCI={coe_cap['inc_deg']:.2f} deg, T={coe_cap.get('period_h', 0):.2f} h")
    else:
        print("  [WARN] No Mars arrival ephemeris in Horizons.")

    sci_path = ref_dir / "horizons_mars_science_1h.txt"
    if sci_path.exists():
        jd_sci, cal_sci, r_sci, v_sci = parse_horizons_vectors(sci_path)
        if len(jd_sci):
            coe_sci = rv_to_elements(r_sci[len(r_sci) // 2], v_sci[len(v_sci) // 2], MU_MARS)
            print(f"  Mars science @ {cal_sci[len(r_sci)//2]}: hp={coe_sci.get('hp_km', 0):.1f} km, ha={coe_sci.get('ha_km', 0):.1f} km, "
                  f"inc_MCI={coe_sci['inc_deg']:.2f} deg, T={coe_sci.get('period_h', 0):.2f} h")


def load_hpop_csv(path: Path) -> dict[str, Any]:
    jds, phases = [], []
    r_earth, v_earth = [], []
    r_helio, v_helio = [], []
    r_mars, v_mars = [], []
    with path.open("r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            jds.append(float(row["jd_tdb"]))
            phases.append(row["phase"])
            r_earth.append([float(row["x_eme2000_km"]), float(row["y_eme2000_km"]), float(row["z_eme2000_km"])])
            v_earth.append([float(row["vx_eme2000_kms"]), float(row["vy_eme2000_kms"]), float(row["vz_eme2000_kms"])])
            r_helio.append([float(row["x_helio_km"]), float(row["y_helio_km"]), float(row["z_helio_km"])])
            v_helio.append([float(row["vx_helio_kms"]), float(row["vy_helio_kms"]), float(row["vz_helio_kms"])])
            r_mars.append([float(row["x_mci_km"]), float(row["y_mci_km"]), float(row["z_mci_km"])])
            v_mars.append([float(row["vx_mci_kms"]), float(row["vy_mci_kms"]), float(row["vz_mci_kms"])])
    return {
        "jd": np.array(jds),
        "phase": phases,
        "r_earth": np.array(r_earth),
        "v_earth": np.array(v_earth),
        "r_helio": np.array(r_helio),
        "v_helio": np.array(v_helio),
        "r_mars": np.array(r_mars),
        "v_mars": np.array(v_mars),
    }


def interp_vec(jd_src: np.ndarray, vec_src: np.ndarray, jd_q: np.ndarray) -> np.ndarray:
    out = np.zeros((len(jd_q), 3), dtype=float)
    for k in range(3):
        out[:, k] = np.interp(jd_q, jd_src, vec_src[:, k])
    return out


def validate_mission(mid: str) -> dict[str, Any] | None:
    csv_path = TRAJ_DIR / f"{mid}_full.csv"
    if not csv_path.exists():
        print(f"  [SKIP] {csv_path} not generated yet.")
        return None
    cfg = MISSION_JOBS[mid]
    ref_dir = EPHEM_BASE / cfg["dir"]
    hpop = load_hpop_csv(csv_path)

    jd_cr, cal_cr, r_cr_ref, v_cr_ref = parse_horizons_vectors(ref_dir / "horizons_helio_cruise_12h.txt")
    if not len(jd_cr):
        print(f"  [SKIP] No heliocentric reference for {mid}.")
        return None
    mask = (jd_cr >= hpop["jd"][0] + 0.5) & (jd_cr <= hpop["jd"][-1] - 0.5)
    jd_q = jd_cr[mask]
    r_q_ref = r_cr_ref[mask]
    v_q_ref = v_cr_ref[mask]
    r_q_h = interp_vec(hpop["jd"], hpop["r_helio"], jd_q)
    v_q_h = interp_vec(hpop["jd"], hpop["v_helio"], jd_q)
    dr = np.linalg.norm(r_q_h - r_q_ref, axis=1)
    dv = np.linalg.norm(v_q_h - v_q_ref, axis=1) * 1000.0

    pos_rmse = float(np.sqrt(np.mean(dr ** 2)))
    pos_med = float(np.median(dr))
    pos_max = float(np.max(dr))
    vel_rmse = float(np.sqrt(np.mean(dv ** 2)))
    vel_med = float(np.median(dv))
    vel_max = float(np.max(dv))

    print(f"\n  [VALIDATE {mid}] Cruise overlap ({len(jd_q)} pts): "
          f"pos RMSE={pos_rmse/1e6:.4f} Mkm ({pos_rmse/AU_KM*100:.4f}% AU), med={pos_med/1e6:.4f} Mkm, max={pos_max/1e6:.4f} Mkm | "
          f"vel RMSE={vel_rmse:.1f} m/s, med={vel_med:.1f} m/s")
    metrics = {
        "mission_id": mid,
        "source": cfg["source"],
        "url": "https://ssd.jpl.nasa.gov/horizons/",
        "overlap_epochs": int(len(jd_q)),
        "cruise_pos_rmse_km": round(pos_rmse, 1),
        "cruise_pos_median_km": round(pos_med, 1),
        "cruise_pos_max_km": round(pos_max, 1),
        "cruise_vel_rmse_ms": round(vel_rmse, 2),
        "cruise_vel_median_ms": round(vel_med, 2),
        "cruise_vel_max_ms": round(vel_max, 2),
    }
    (ref_dir / "validation_metrics.json").write_text(
        json.dumps(metrics, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    return metrics


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--missions", nargs="*", default=list(MISSION_JOBS.keys()))
    parser.add_argument("--refresh", action="store_true")
    parser.add_argument("--download-only", action="store_true")
    args = parser.parse_args()
    for mid in args.missions:
        if mid not in MISSION_JOBS:
            continue
        print(f"Downloading {mid}...")
        download_mission(mid, refresh=args.refresh)
        inspect_mission(mid)
        if not args.download_only:
            validate_mission(mid)


if __name__ == "__main__":
    main()
