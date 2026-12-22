"""Download and validate Tianwen-1 HPOP reconstruction against real flight data.

Data sources:
1. NASA/JPL Horizons (-9901491): Volunteer optical + radio orbit determination
   covering Earth departure through Mars arrival (2020-07-23 to 2021-02-10).
2. AMSAT-DL / Daniel Estevez (github.com/daniestevez/jupyter_notebooks/Tianwen/orbit):
   Decoded on-board X-band telemetry state vectors (cruise + Mars orbit phases).
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any

import numpy as np

from lunar_hpop.constants import AU_KM, GM_EARTH as MU_EARTH, GM_MARS as MU_MARS, R_MARS

HPOP_DIR = Path(__file__).resolve().parents[1]
REF_DIR = HPOP_DIR / "data" / "flight_ephem" / "tianwen1"
AMSAT_DIR = REF_DIR / "amsat_dl"
TRAJ_CSV = HPOP_DIR / "outputs" / "trajectories" / "TIANWEN_1_full.csv"
SUMMARY_JSON = HPOP_DIR / "outputs" / "mars_summary.json"

HORIZONS_JOBS = [
    ("horizons_helio_cruise_6h.txt", "500@10", "2020-07-23 12:00", "2021-02-10 12:00", "6h"),
    ("horizons_earth_dep_1h.txt", "500@399", "2020-07-23 12:00", "2020-07-26 00:00", "1h"),
    ("horizons_mars_arr_1h.txt", "500@499", "2021-02-05 00:00", "2021-02-10 12:00", "1h"),
]

AMSAT_SCRIPTS = [
    "dsm.script",
    "tcm4.script",
    "plane_change.script",
    "phasing_orbit.script",
    "tianwen1_edl.script",
    "comms_orbit.script",
    "remote_sensing_orbit_change.script",
]


def download_all(refresh: bool = False) -> None:
    REF_DIR.mkdir(parents=True, exist_ok=True)
    AMSAT_DIR.mkdir(parents=True, exist_ok=True)

    for name, center, start, stop, step in HORIZONS_JOBS:
        dst = REF_DIR / name
        if dst.exists() and not refresh and "$$SOE" in dst.read_text(encoding="utf-8", errors="ignore"):
            print(f"[cached] {dst.relative_to(HPOP_DIR)}")
            continue
        params = {
            "format": "text",
            "COMMAND": "'-9901491'",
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
        txt = urllib.request.urlopen(req, timeout=25).read().decode("utf-8", "replace")
        dst.write_text(txt, encoding="utf-8")
        print(f"[downloaded] {dst.relative_to(HPOP_DIR)} ({len(txt)} bytes, SOE={'$$SOE' in txt})")

    base = "https://raw.githubusercontent.com/daniestevez/jupyter_notebooks/master/Tianwen/orbit/"
    for fn in AMSAT_SCRIPTS:
        dst = AMSAT_DIR / fn
        if dst.exists() and not refresh and dst.stat().st_size > 100:
            print(f"[cached] {dst.relative_to(HPOP_DIR)}")
            continue
        req = urllib.request.Request(base + fn, headers={"User-Agent": "ASTRAEA-HPOP-Validator/1.0"})
        txt = urllib.request.urlopen(req, timeout=20).read().decode("utf-8", "replace")
        dst.write_text(txt, encoding="utf-8")
        print(f"[downloaded] {dst.relative_to(HPOP_DIR)} ({len(txt)} bytes)")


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


def rv_to_elements(r: np.ndarray, v: np.ndarray, mu: float) -> dict[str, float]:
    rmag = float(np.linalg.norm(r))
    vmag = float(np.linalg.norm(v))
    h = np.cross(r, v)
    hmag = float(np.linalg.norm(h))
    inc_deg = math.degrees(math.acos(max(-1.0, min(1.0, h[2] / hmag)))) if hmag > 0 else 0.0
    e_vec = np.cross(v, h) / mu - r / rmag
    ecc = float(np.linalg.norm(e_vec))
    energy = 0.5 * vmag * vmag - mu / rmag
    a = -mu / (2.0 * energy) if abs(energy) > 1e-12 else float("inf")
    rp = a * (1.0 - ecc) if math.isfinite(a) else float("nan")
    ra = a * (1.0 + ecc) if (math.isfinite(a) and ecc < 1.0) else float("inf")
    period_h = (2.0 * math.pi * math.sqrt(a**3 / mu) / 3600.0) if (a > 0 and ecc < 1.0) else float("inf")
    return {
        "a_km": a,
        "e": ecc,
        "inc_deg": inc_deg,
        "rp_km": rp,
        "ra_km": ra,
        "hp_km": rp - R_MARS,
        "ha_km": ra - R_MARS if math.isfinite(ra) else float("inf"),
        "period_h": period_h,
        "c3_km2s2": 2.0 * energy,
        "vinf_kms": math.sqrt(max(0.0, 2.0 * energy)),
    }


def parse_gmat_spacecrafts(path: Path) -> list[dict[str, Any]]:
    txt = path.read_text(encoding="utf-8", errors="ignore")
    sc_names = re.findall(r"Create Spacecraft\s+(\w+)\s*;", txt)
    results = []
    for name in sc_names:
        pat = re.compile(rf"(?:^|\n)\s*(?:GMAT\s+)?{re.escape(name)}\.(\w+)\s*=\s*([^;\r\n]+)")
        props = {m.group(1): m.group(2).strip().strip("'") for m in pat.finditer(txt)}
        if not props:
            continue
        entry: dict[str, Any] = {
            "file": path.name,
            "name": name,
            "epoch": props.get("Epoch", ""),
            "coord": props.get("CoordinateSystem", ""),
            "state_type": props.get("DisplayStateType", ""),
        }
        if all(k in props for k in ("X", "Y", "Z", "VX", "VY", "VZ")):
            r = np.array([float(props["X"]), float(props["Y"]), float(props["Z"])])
            v = np.array([float(props["VX"]), float(props["VY"]), float(props["VZ"])])
            entry["r"] = r
            entry["v"] = v
            if "Mars" in entry["coord"]:
                entry["mars_coe"] = rv_to_elements(r, v, MU_MARS)
        results.append(entry)
    return results


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--refresh", action="store_true")
    args = parser.parse_args()

    download_all(refresh=args.refresh)
    hpop = load_hpop_csv(TRAJ_CSV)

    # 1. Earth departure comparison (C3, v_inf, asymptote direction)
    jd_dep, cal_dep, r_dep_ref, v_dep_ref = parse_horizons_vectors(REF_DIR / "horizons_earth_dep_1h.txt")
    r_dep_hpop = interp_vec(hpop["jd"], hpop["r_earth"], jd_dep)
    v_dep_hpop = interp_vec(hpop["jd"], hpop["v_earth"], jd_dep)

    idx_2d = min(len(jd_dep) - 1, 48)  # ~2 days after 2020-07-23 12:00
    coe_ref_dep = rv_to_elements(r_dep_ref[idx_2d], v_dep_ref[idx_2d], MU_EARTH)
    coe_hpop_dep = rv_to_elements(r_dep_hpop[idx_2d], v_dep_hpop[idx_2d], MU_EARTH)
    u_ref = v_dep_ref[idx_2d] / np.linalg.norm(v_dep_ref[idx_2d])
    u_hpop = v_dep_hpop[idx_2d] / np.linalg.norm(v_dep_hpop[idx_2d])
    dep_ang_deg = math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(u_ref, u_hpop))))))

    print("\n=== 1. EARTH DEPARTURE (Horizons -9901491 vs HPOP @ " + cal_dep[idx_2d] + ") ===")
    print(f"Ref  C3 = {coe_ref_dep['c3_km2s2']:.3f} km2/s2, v_inf = {coe_ref_dep['vinf_kms']:.4f} km/s, r = {np.linalg.norm(r_dep_ref[idx_2d]):.0f} km")
    print(f"HPOP C3 = {coe_hpop_dep['c3_km2s2']:.3f} km2/s2, v_inf = {coe_hpop_dep['vinf_kms']:.4f} km/s, r = {np.linalg.norm(r_dep_hpop[idx_2d]):.0f} km")
    print(f"Asymptote direction angle diff = {dep_ang_deg:.2f} deg")
    print(f"Position diff @ +2.5d = {np.linalg.norm(r_dep_hpop[idx_2d] - r_dep_ref[idx_2d]):.0f} km, Velocity diff = {np.linalg.norm(v_dep_hpop[idx_2d] - v_dep_ref[idx_2d])*1000:.1f} m/s")

    # 2. Heliocentric cruise comparison
    jd_cr, cal_cr, r_cr_ref, v_cr_ref = parse_horizons_vectors(REF_DIR / "horizons_helio_cruise_6h.txt")
    r_cr_hpop = interp_vec(hpop["jd"], hpop["r_helio"], jd_cr)
    v_cr_hpop = interp_vec(hpop["jd"], hpop["v_helio"], jd_cr)
    dr = np.linalg.norm(r_cr_hpop - r_cr_ref, axis=1)
    dv = np.linalg.norm(v_cr_hpop - v_cr_ref, axis=1) * 1000.0  # m/s

    # DSM date ~ 2020-10-09 15:00 -> JD ~ 2459132.125
    jd_dsm = 2459132.125
    pre_mask = (jd_cr >= jd_cr[0] + 1.0) & (jd_cr <= jd_dsm - 1.0)
    post_mask = (jd_cr >= jd_dsm + 1.0) & (jd_cr <= jd_cr[-1] - 1.0)

    print("\n=== 2. HELIOCENTRIC CRUISE (Horizons -9901491 vs HPOP, 6h grid) ===")
    print(f"Span: {cal_cr[0]} -> {cal_cr[-1]} ({len(jd_cr)} epochs)")
    print(f"Pre-DSM  (Jul 24 - Oct 08): pos median={np.median(dr[pre_mask])/1e6:.3f} Mkm ({np.median(dr[pre_mask])/AU_KM*100:.3f}% AU), max={np.max(dr[pre_mask])/1e6:.3f} Mkm | vel median={np.median(dv[pre_mask]):.1f} m/s, max={np.max(dv[pre_mask]):.1f} m/s")
    print(f"Post-DSM (Oct 10 - Feb 09): pos median={np.median(dr[post_mask])/1e6:.3f} Mkm ({np.median(dr[post_mask])/AU_KM*100:.3f}% AU), max={np.max(dr[post_mask])/1e6:.3f} Mkm | vel median={np.median(dv[post_mask]):.1f} m/s, max={np.max(dv[post_mask]):.1f} m/s")

    # Detect DSM delta-v jump in Horizons (6h step velocity jump minus gravity)
    dsm_idx = int(np.argmin(np.abs(jd_cr - jd_dsm)))
    # Check daily jumps around Oct 8-11
    print("\n--- Velocity continuity around DSM (2020-10-09) ---")
    for k in range(max(1, dsm_idx - 4), min(len(jd_cr) - 1, dsm_idx + 5)):
        # Remove approximate solar gravity over 6h: a_sun = -mu_sun * r / |r|^3
        mu_sun = 1.32712440018e11
        dt = (jd_cr[k] - jd_cr[k - 1]) * 86400.0
        r_mid = 0.5 * (r_cr_ref[k] + r_cr_ref[k - 1])
        a_sun = -mu_sun * r_mid / (np.linalg.norm(r_mid) ** 3)
        dv_non_grav_ref = np.linalg.norm((v_cr_ref[k] - v_cr_ref[k - 1]) - a_sun * dt) * 1000.0
        r_mid_h = 0.5 * (r_cr_hpop[k] + r_cr_hpop[k - 1])
        a_sun_h = -mu_sun * r_mid_h / (np.linalg.norm(r_mid_h) ** 3)
        dv_non_grav_hpop = np.linalg.norm((v_cr_hpop[k] - v_cr_hpop[k - 1]) - a_sun_h * dt) * 1000.0
        if dv_non_grav_ref > 5.0 or dv_non_grav_hpop > 5.0:
            print(f"  {cal_cr[k-1]} -> {cal_cr[k]}: Horizons non-grav dV={dv_non_grav_ref:.1f} m/s | HPOP non-grav dV={dv_non_grav_hpop:.1f} m/s")

    # 3. Mars arrival comparison
    jd_arr, cal_arr, r_arr_ref, v_arr_ref = parse_horizons_vectors(REF_DIR / "horizons_mars_arr_1h.txt")
    r_arr_hpop = interp_vec(hpop["jd"], hpop["r_mars"], jd_arr)
    v_arr_hpop = interp_vec(hpop["jd"], hpop["v_mars"], jd_arr)
    rmag_ref = np.linalg.norm(r_arr_ref, axis=1)
    rmag_hpop = np.linalg.norm(r_arr_hpop, axis=1)
    i_ca_ref = int(np.argmin(rmag_ref))
    i_ca_hpop = int(np.argmin(rmag_hpop))
    # Approach v_inf at 2021-02-07 00:00 (~3.5 days before MOI)
    idx_app = 48
    coe_ref_app = rv_to_elements(r_arr_ref[idx_app], v_arr_ref[idx_app], MU_MARS)
    coe_hpop_app = rv_to_elements(r_arr_hpop[idx_app], v_arr_hpop[idx_app], MU_MARS)
    u_ref_m = v_arr_ref[idx_app] / np.linalg.norm(v_arr_ref[idx_app])
    u_hpop_m = v_arr_hpop[idx_app] / np.linalg.norm(v_arr_hpop[idx_app])
    arr_ang_deg = math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(u_ref_m, u_hpop_m))))))

    print("\n=== 3. MARS APPROACH & ARRIVAL (Horizons -9901491 vs HPOP) ===")
    print(f"Approach @ {cal_arr[idx_app]}:")
    print(f"  Ref  v_inf = {coe_ref_app['vinf_kms']:.4f} km/s, r_mars = {rmag_ref[idx_app]:.0f} km")
    print(f"  HPOP v_inf = {coe_hpop_app['vinf_kms']:.4f} km/s, r_mars = {rmag_hpop[idx_app]:.0f} km")
    print(f"  Approach velocity direction diff = {arr_ang_deg:.2f} deg")
    print(f"Closest approach (1h grid): Ref @ {cal_arr[i_ca_ref]} (r={rmag_ref[i_ca_ref]:.1f} km, h={rmag_ref[i_ca_ref]-R_MARS:.1f} km)")
    print(f"                            HPOP @ {cal_arr[i_ca_hpop]} (r={rmag_hpop[i_ca_hpop]:.1f} km, h={rmag_hpop[i_ca_hpop]-R_MARS:.1f} km)")

    # 4. Post-MOI AMSAT-DL decoded telemetry state vectors
    print("\n=== 4. AMSAT-DL / ESTEVEZ DECODED ON-BOARD STATE VECTORS (POST-MOI & CRUISE) ===")
    for fn in AMSAT_SCRIPTS:
        p = AMSAT_DIR / fn
        if not p.exists():
            continue
        scs = parse_gmat_spacecrafts(p)
        for sc in scs:
            line = f"[{sc['file']}] {sc['name']} | Epoch={sc['epoch']} | Coord={sc['coord']}"
            if "mars_coe" in sc:
                c = sc["mars_coe"]
                line += f" | hp={c['hp_km']:.1f} km, ha={c['ha_km']:.1f} km, i={c['inc_deg']:.2f} deg, T={c['period_h']:.2f} h"
            print(" ", line)

    # 5. HPOP Mars orbit phase summary
    print("\n=== 5. HPOP RECONSTRUCTED MARS ORBIT PHASES ===")
    mars_phases = [
        "mars_capture_orbit",
        "mars_polar_capture_orbit",
        "mars_parking_orbit",
        "orbiter_safe_orbit",
        "mars_relay_orbit",
        "mars_remote_sensing_orbit",
    ]
    for ph in mars_phases:
        idxs = [i for i, p in enumerate(hpop["phase"]) if p == ph]
        if not idxs:
            continue
        mid = idxs[len(idxs) // 2]
        c = rv_to_elements(hpop["r_mars"][mid], hpop["v_mars"][mid], MU_MARS)
        print(f"  {ph:28s} | hp={c['hp_km']:.1f} km, ha={c['ha_km']:.1f} km, i={c['inc_deg']:.2f} deg, T={c['period_h']:.2f} h")


if __name__ == "__main__":
    main()
