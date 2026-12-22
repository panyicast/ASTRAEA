"""Download and validate MAVEN HPOP reconstruction against real NASA/JPL flight ephemeris.

Data source:
  NASA/JPL Horizons (-202, MAVEN): Official JPL/NAIF reconstructed flight trajectory
  covering Earth departure (2013-11-18), interplanetary cruise, Mars Orbit Insertion
  (2014-09-22), Period Reduction Maneuvers (PRMs), and science orbit (150 x 6,200 km).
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
REF_DIR = HPOP_DIR / "data" / "flight_ephem" / "maven"
TRAJ_CSV = HPOP_DIR / "outputs" / "trajectories" / "MAVEN_full.csv"
SUMMARY_JSON = HPOP_DIR / "outputs" / "mars_summary.json"

HORIZONS_JOBS = [
    ("horizons_earth_dep_1h.txt", "500@399", "2013-11-18 20:00", "2013-11-22 00:00", "1h"),
    ("horizons_helio_cruise_12h.txt", "500@10", "2013-11-19 00:00", "2014-09-22 00:00", "12h"),
    ("horizons_mars_arr_1h.txt", "500@499", "2014-09-18 00:00", "2014-09-25 00:00", "1h"),
    ("horizons_mars_science_1h.txt", "500@499", "2014-11-16 00:00", "2014-11-26 00:00", "1h"),
]


def download_all(refresh: bool = False) -> None:
    REF_DIR.mkdir(parents=True, exist_ok=True)
    for name, center, start, stop, step in HORIZONS_JOBS:
        dst = REF_DIR / name
        if dst.exists() and not refresh and "$$SOE" in dst.read_text(encoding="utf-8", errors="ignore"):
            print(f"[cached] {dst.relative_to(HPOP_DIR)}")
            continue
        params = {
            "format": "text",
            "COMMAND": "'-202'",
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
        print(f"[downloaded] {dst.relative_to(HPOP_DIR)} ({len(txt)} bytes, SOE={'$$SOE' in txt})")


def parse_horizons_vectors(path: Path) -> tuple[np.ndarray, list[str], np.ndarray, np.ndarray]:
    lines = path.read_text(encoding="utf-8").splitlines()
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
    """Compute exact two-body hyperbolic outgoing asymptote v_inf vector from (r, v)."""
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


def inspect_reference() -> None:
    print("=== MAVEN JPL HORIZONS (-202) REFERENCE INSPECTION ===")
    jd_dep, cal_dep, r_dep, v_dep = parse_horizons_vectors(REF_DIR / "horizons_earth_dep_1h.txt")
    # Inspect departure asymptote at ~+24h
    idx = min(24, len(jd_dep) - 1)
    coe_dep = rv_to_elements(r_dep[idx], v_dep[idx], MU_EARTH)
    vinf_vec = compute_outgoing_vinf(r_dep[idx], v_dep[idx], MU_EARTH)
    print(f"Earth dep @ {cal_dep[idx]}: r={coe_dep['r_km']:.1f} km, C3={coe_dep['c3_km2s2']:.4f} km2/s2, "
          f"v_inf={coe_dep['vinf_kms']:.5f} km/s, inc={coe_dep['inc_deg']:.2f} deg")
    print(f"Outgoing v_inf_vec (ICRF km/s) = [{vinf_vec[0]:.6f}, {vinf_vec[1]:.6f}, {vinf_vec[2]:.6f}]")

    jd_arr, cal_arr, r_arr, v_arr = parse_horizons_vectors(REF_DIR / "horizons_mars_arr_1h.txt")
    rmag = np.linalg.norm(r_arr, axis=1)
    i_min = int(np.argmin(rmag))
    coe_app = rv_to_elements(r_arr[24], v_arr[24], MU_MARS)
    coe_cap = rv_to_elements(r_arr[-1], v_arr[-1], MU_MARS)
    print(f"Mars approach @ {cal_arr[24]}: v_inf={coe_app['vinf_kms']:.4f} km/s, inc={coe_app['inc_deg']:.2f} deg")
    print(f"Mars closest approach (1h grid) @ {cal_arr[i_min]}: r={rmag[i_min]:.1f} km (h={rmag[i_min]-R_MARS:.1f} km)")
    print(f"Mars capture orbit @ {cal_arr[-1]}: hp={coe_cap.get('hp_km', 0):.1f} km, ha={coe_cap.get('ha_km', 0):.1f} km, "
          f"i={coe_cap['inc_deg']:.2f} deg, T={coe_cap.get('period_h', 0):.2f} h")

    jd_sci, cal_sci, r_sci, v_sci = parse_horizons_vectors(REF_DIR / "horizons_mars_science_1h.txt")
    coe_sci = rv_to_elements(r_sci[len(r_sci) // 2], v_sci[len(v_sci) // 2], MU_MARS)
    print(f"Mars science orbit @ {cal_sci[len(r_sci)//2]}: hp={coe_sci.get('hp_km', 0):.1f} km, ha={coe_sci.get('ha_km', 0):.1f} km, "
          f"i={coe_sci['inc_deg']:.2f} deg, T={coe_sci.get('period_h', 0):.2f} h")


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
            r_earth.append([float(row["x_earth_km"]), float(row["y_earth_km"]), float(row["z_earth_km"])])
            v_earth.append([float(row["vx_earth_kms"]), float(row["vy_earth_kms"]), float(row["vz_earth_kms"])])
            r_helio.append([float(row["x_helio_km"]), float(row["y_helio_km"]), float(row["z_helio_km"])])
            v_helio.append([float(row["vx_helio_kms"]), float(row["vy_helio_kms"]), float(row["vz_helio_kms"])])
            r_mars.append([float(row["x_mars_km"]), float(row["y_mars_km"]), float(row["z_mars_km"])])
            v_mars.append([float(row["vx_mars_kms"]), float(row["vy_mars_kms"]), float(row["vz_mars_kms"])])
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


def validate_hpop() -> dict[str, Any]:
    hpop = load_hpop_csv(TRAJ_CSV)
    # 1. Earth departure
    jd_dep, cal_dep, r_dep_ref, v_dep_ref = parse_horizons_vectors(REF_DIR / "horizons_earth_dep_1h.txt")
    r_dep_h = interp_vec(hpop["jd"], hpop["r_earth"], jd_dep)
    v_dep_h = interp_vec(hpop["jd"], hpop["v_earth"], jd_dep)
    idx_2d = min(48, len(jd_dep) - 1)
    coe_ref_dep = rv_to_elements(r_dep_ref[idx_2d], v_dep_ref[idx_2d], MU_EARTH)
    coe_h_dep = rv_to_elements(r_dep_h[idx_2d], v_dep_h[idx_2d], MU_EARTH)
    u_ref = v_dep_ref[idx_2d] / np.linalg.norm(v_dep_ref[idx_2d])
    u_h = v_dep_h[idx_2d] / np.linalg.norm(v_dep_h[idx_2d])
    dep_ang_deg = math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(u_ref, u_h))))))

    print(f"\n=== 1. EARTH DEPARTURE (Horizons -202 vs HPOP @ {cal_dep[idx_2d]}) ===")
    print(f"Ref  C3 = {coe_ref_dep['c3_km2s2']:.3f} km2/s2, v_inf = {coe_ref_dep['vinf_kms']:.4f} km/s")
    print(f"HPOP C3 = {coe_h_dep['c3_km2s2']:.3f} km2/s2, v_inf = {coe_h_dep['vinf_kms']:.4f} km/s")
    print(f"Asymptote direction diff = {dep_ang_deg:.3f} deg")

    # 2. Heliocentric cruise
    jd_cr, cal_cr, r_cr_ref, v_cr_ref = parse_horizons_vectors(REF_DIR / "horizons_helio_cruise_12h.txt")
    r_cr_h = interp_vec(hpop["jd"], hpop["r_helio"], jd_cr)
    v_cr_h = interp_vec(hpop["jd"], hpop["v_helio"], jd_cr)
    dr = np.linalg.norm(r_cr_h - r_cr_ref, axis=1)
    dv = np.linalg.norm(v_cr_h - v_cr_ref, axis=1) * 1000.0
    pos_rmse_km = float(np.sqrt(np.mean(dr ** 2)))
    pos_med_km = float(np.median(dr))
    pos_max_km = float(np.max(dr))
    vel_rmse_ms = float(np.sqrt(np.mean(dv ** 2)))
    vel_med_ms = float(np.median(dv))
    vel_max_ms = float(np.max(dv))

    print("\n=== 2. HELIOCENTRIC CRUISE (Horizons -202 vs HPOP, 12h grid) ===")
    print(f"Span: {cal_cr[0]} -> {cal_cr[-1]} ({len(jd_cr)} epochs)")
    print(f"Pos: RMSE={pos_rmse_km/1e6:.4f} Mkm ({pos_rmse_km/AU_KM*100:.4f}% AU), "
          f"median={pos_med_km/1e6:.4f} Mkm, max={pos_max_km/1e6:.4f} Mkm")
    print(f"Vel: RMSE={vel_rmse_ms:.2f} m/s, median={vel_med_ms:.2f} m/s, max={vel_max_ms:.2f} m/s")

    # 3. Mars approach & arrival
    jd_arr, cal_arr, r_arr_ref, v_arr_ref = parse_horizons_vectors(REF_DIR / "horizons_mars_arr_1h.txt")
    r_arr_h = interp_vec(hpop["jd"], hpop["r_mars"], jd_arr)
    v_arr_h = interp_vec(hpop["jd"], hpop["v_mars"], jd_arr)
    idx_app = 48
    coe_ref_app = rv_to_elements(r_arr_ref[idx_app], v_arr_ref[idx_app], MU_MARS)
    coe_h_app = rv_to_elements(r_arr_h[idx_app], v_arr_h[idx_app], MU_MARS)
    u_rm = v_arr_ref[idx_app] / np.linalg.norm(v_arr_ref[idx_app])
    u_hm = v_arr_h[idx_app] / np.linalg.norm(v_arr_h[idx_app])
    arr_ang_deg = math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(u_rm, u_hm))))))

    print(f"\n=== 3. MARS APPROACH (Horizons -202 vs HPOP @ {cal_arr[idx_app]}) ===")
    print(f"Ref  v_inf = {coe_ref_app['vinf_kms']:.4f} km/s | HPOP v_inf = {coe_h_app['vinf_kms']:.4f} km/s | dir diff = {arr_ang_deg:.3f} deg")

    return {
        "source": "NASA/JPL Horizons (-202, MAVEN Official Reconstructed SPK)",
        "url": "https://ssd.jpl.nasa.gov/horizons/",
        "overlap_utc": f"{cal_cr[0]} -> {cal_cr[-1]}",
        "cruise_pos_rmse_km": round(pos_rmse_km, 1),
        "cruise_pos_median_km": round(pos_med_km, 1),
        "cruise_pos_max_km": round(pos_max_km, 1),
        "cruise_vel_rmse_ms": round(vel_rmse_ms, 2),
        "cruise_vel_median_ms": round(vel_med_ms, 2),
        "cruise_vel_max_ms": round(vel_max_ms, 2),
        "dep_c3_ref": round(coe_ref_dep["c3_km2s2"], 3),
        "dep_c3_hpop": round(coe_h_dep["c3_km2s2"], 3),
        "dep_dir_diff_deg": round(dep_ang_deg, 3),
        "arr_vinf_ref": round(coe_ref_app["vinf_kms"], 4),
        "arr_vinf_hpop": round(coe_h_app["vinf_kms"], 4),
        "arr_dir_diff_deg": round(arr_ang_deg, 3),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--refresh", action="store_true")
    parser.add_argument("--download-only", action="store_true")
    args = parser.parse_args()
    download_all(refresh=args.refresh)
    inspect_reference()
    if not args.download_only and TRAJ_CSV.exists():
        metrics = validate_hpop()
        out_json = REF_DIR / "validation_metrics.json"
        out_json.write_text(json.dumps(metrics, indent=2, ensure_ascii=False), encoding="utf-8")
        print(f"\nSaved {out_json.relative_to(HPOP_DIR)}")


if __name__ == "__main__":
    main()
