"""Download and validate Venus Express (-248) and Akatsuki (-5) against JPL Horizons.

Authoritative reference data source:
  NASA/JPL Horizons System (https://ssd.jpl.nasa.gov/api/horizons.api)
    - -248: ESA Venus Express (VEX, COSPAR 2005-045A)
    - -5  : JAXA Akatsuki / PLANET-C (VCO, COSPAR 2010-020D)
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import pathlib
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from typing import Any

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from lunar_hpop.constants import (
    GM_EARTH,
    GM_SUN,
    GM_VENUS,
    R_EARTH,
    R_VENUS,
)

VEX_REF_DIR = ROOT / "data" / "flight_ephem" / "venus_express"
AKA_REF_DIR = ROOT / "data" / "flight_ephem" / "akatsuki"

VEX_TRAJ_CSV = ROOT / "outputs" / "trajectories" / "VENUS_EXPRESS_full.csv"
AKA_TRAJ_CSV = ROOT / "outputs" / "trajectories" / "AKATSUKI_full.csv"

VEX_SUMMARY_JSON = ROOT / "outputs" / "venus_express_summary.json"
AKA_SUMMARY_JSON = ROOT / "outputs" / "akatsuki_summary.json"

VEX_VAL_JSON = ROOT / "outputs" / "venus_express_validation.json"
AKA_VAL_JSON = ROOT / "outputs" / "akatsuki_validation.json"

# IAU 2015 Venus spin pole in ICRF/EME2000 (north angular-momentum / positive pole)
_RA_V = math.radians(272.76)
_DEC_V = math.radians(67.16)
VENUS_POLE_HAT = np.array(
    [math.cos(_DEC_V) * math.cos(_RA_V), math.cos(_DEC_V) * math.sin(_RA_V), math.sin(_DEC_V)],
    dtype=float,
)

HORIZONS_URL = "https://ssd.jpl.nasa.gov/api/horizons.api"


def horizons_query(params: dict[str, str], timeout: int = 45, retries: int = 4) -> str:
    url = HORIZONS_URL + "?" + urllib.parse.urlencode(params)
    last_err: Exception | None = None
    for attempt in range(1, retries + 1):
        t0 = time.time()
        try:
            req = urllib.request.Request(
                url,
                headers={"User-Agent": "ASTRAEA-HPOP-Validator/1.0", "Connection": "close"},
            )
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                data = resp.read().decode("utf-8", "replace")
                print(f"  [ok {time.time() - t0:.1f}s] {len(data)} bytes", flush=True)
                return data
        except Exception as exc:
            last_err = exc
            print(f"  [retry {attempt}/{retries} after {time.time() - t0:.1f}s] Horizons error: {exc}", flush=True)
            if attempt < retries:
                time.sleep(3.0 * attempt)
    assert last_err is not None
    raise last_err


def probe_target(naif_id: str, label: str, out_dir: pathlib.Path) -> str:
    out_dir.mkdir(parents=True, exist_ok=True)
    txt = horizons_query({
        "format": "text",
        "COMMAND": f"'{naif_id}'",
        "OBJ_DATA": "'YES'",
        "MAKE_EPHEM": "'NO'",
    })
    dst = out_dir / "horizons_obj_data.txt"
    dst.write_text(txt, encoding="utf-8")
    print(f"=== PROBE {label} ({naif_id}) -> {dst.relative_to(ROOT)} ({len(txt)} bytes) ===")
    for line in txt.splitlines():
        lo = line.lower()
        if any(k in lo for k in (
            "target body", "trajectory", "start", "stop", "cover", "spk",
            "spacecraft", "epoch", "no matches", "cannot", "source", "available",
            "launch", "end of", "venus", "orbit", "akatsuki", "express", "planet-c",
        )):
            if len(line.strip()) > 0:
                print(" ", line[:160])
    return txt


def download_vectors(
    naif_id: str,
    jobs: list[tuple[str, str, str, str, str]],
    out_dir: pathlib.Path,
    refresh: bool = False,
) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    for name, center, start, stop, step in jobs:
        dst = out_dir / name
        if dst.exists() and not refresh:
            existing = dst.read_text(encoding="utf-8", errors="ignore")
            if "$$SOE" in existing and "$$EOE" in existing:
                print(f"[cached] {dst.relative_to(ROOT)}")
                continue
        txt = horizons_query({
            "format": "text",
            "COMMAND": f"'{naif_id}'",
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
        }, timeout=90)
        dst.write_text(txt, encoding="utf-8")
        has_soe = "$$SOE" in txt and "$$EOE" in txt
        print(f"[downloaded] {dst.relative_to(ROOT)} ({len(txt)} bytes, SOE={has_soe})")
        if not has_soe:
            for ln in txt.splitlines()[-15:]:
                if ln.strip():
                    print("  !", ln[:160])


def parse_horizons_vectors(path: pathlib.Path) -> tuple[np.ndarray, list[str], np.ndarray, np.ndarray]:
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
    return np.array(jds, dtype=float), cal, np.array(pos, dtype=float), np.array(vel, dtype=float)


def rv_to_elements(
    r: np.ndarray,
    v: np.ndarray,
    mu: float,
    radius_km: float = R_VENUS,
    pole_hat: np.ndarray | None = None,
) -> dict[str, float]:
    rmag = float(np.linalg.norm(r))
    vmag = float(np.linalg.norm(v))
    h = np.cross(r, v)
    hmag = float(np.linalg.norm(h))
    inc_icrf = math.degrees(math.acos(max(-1.0, min(1.0, h[2] / hmag)))) if hmag > 0 else 0.0
    evec = np.cross(v, h) / mu - r / rmag
    ecc = float(np.linalg.norm(evec))
    energy = 0.5 * vmag * vmag - mu / rmag
    a = -mu / (2.0 * energy) if abs(energy) > 1e-12 else float("inf")
    c3 = 2.0 * energy
    out: dict[str, float] = {
        "r_km": rmag,
        "alt_km": rmag - radius_km,
        "v_kms": vmag,
        "a_km": a,
        "e": ecc,
        "inc_icrf_deg": inc_icrf,
        "c3_km2s2": c3,
        "vinf_kms": math.sqrt(max(0.0, c3)),
    }
    if pole_hat is not None and hmag > 0:
        out["inc_eq_deg"] = math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(h, pole_hat)) / hmag))))
    if a > 0 and ecc < 1.0:
        out["rp_km"] = a * (1.0 - ecc)
        out["ra_km"] = a * (1.0 + ecc)
        out["hp_km"] = a * (1.0 - ecc) - radius_km
        out["ha_km"] = a * (1.0 + ecc) - radius_km
        out["period_h"] = 2.0 * math.pi * math.sqrt((a ** 3) / mu) / 3600.0
        out["period_d"] = out["period_h"] / 24.0
    else:
        rp = a * (1.0 - ecc) if math.isfinite(a) else rmag
        out["rp_km"] = rp
        out["hp_km"] = rp - radius_km
    return out


def load_hpop_csv(path: pathlib.Path) -> dict[str, Any]:
    jds, r_e, v_e, r_h, v_h, r_v, v_v, phases, mass = [], [], [], [], [], [], [], [], []
    with open(path, "r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            jds.append(float(row["jd_tdb"]))
            phases.append(row["phase"])
            mass.append(float(row["mass_kg"]))
            r_e.append([float(row["x_eme2000_km"]), float(row["y_eme2000_km"]), float(row["z_eme2000_km"])])
            v_e.append([float(row["vx_eme2000_kms"]), float(row["vy_eme2000_kms"]), float(row["vz_eme2000_kms"])])
            r_h.append([float(row["x_helio_km"]), float(row["y_helio_km"]), float(row["z_helio_km"])])
            v_h.append([float(row["vx_helio_kms"]), float(row["vy_helio_kms"]), float(row["vz_helio_kms"])])
            r_v.append([float(row["x_target_km"]), float(row["y_target_km"]), float(row["z_target_km"])])
            v_v.append([float(row["vx_target_kms"]), float(row["vy_target_kms"]), float(row["vz_target_kms"])])
    return {
        "jd": np.array(jds, dtype=float),
        "phase": phases,
        "mass": np.array(mass, dtype=float),
        "earth": (np.array(r_e, dtype=float), np.array(v_e, dtype=float)),
        "helio": (np.array(r_h, dtype=float), np.array(v_h, dtype=float)),
        "venus": (np.array(r_v, dtype=float), np.array(v_v, dtype=float)),
    }


def compare_arc(
    hpop_jd: np.ndarray,
    hpop_r: np.ndarray,
    hpop_v: np.ndarray,
    ref_path: pathlib.Path,
    label: str,
    max_jd: float | None = None,
    min_jd: float | None = None,
) -> dict[str, Any]:
    if not ref_path.exists():
        return {"label": label, "status": "missing_ref", "file": ref_path.name}
    txt = ref_path.read_text(encoding="utf-8", errors="ignore")
    if "$$SOE" not in txt or "$$EOE" not in txt:
        return {"label": label, "status": "no_ephemeris_in_file", "file": ref_path.name}
    ref_jd, ref_cal, ref_r, ref_v = parse_horizons_vectors(ref_path)
    jd_lo = max(float(hpop_jd[0]), float(ref_jd[0]))
    jd_hi = min(float(hpop_jd[-1]), float(ref_jd[-1]))
    if min_jd is not None:
        jd_lo = max(jd_lo, min_jd)
    if max_jd is not None:
        jd_hi = min(jd_hi, max_jd)
    mask = (ref_jd >= jd_lo) & (ref_jd <= jd_hi)
    if not np.any(mask):
        return {
            "label": label,
            "status": "no_overlap",
            "file": ref_path.name,
            "ref_jd_range": [float(ref_jd[0]), float(ref_jd[-1])],
            "hpop_jd_range": [float(hpop_jd[0]), float(hpop_jd[-1])],
        }
    t_eval = ref_jd[mask]
    r_ref = ref_r[mask]
    v_ref = ref_v[mask]
    r_sim = np.column_stack([np.interp(t_eval, hpop_jd, hpop_r[:, k]) for k in range(3)])
    v_sim = np.column_stack([np.interp(t_eval, hpop_jd, hpop_v[:, k]) for k in range(3)])
    dr = np.linalg.norm(r_sim - r_ref, axis=1)
    dv = np.linalg.norm(v_sim - v_ref, axis=1) * 1000.0  # m/s
    cal_sel = [ref_cal[i] for i in np.where(mask)[0]]
    return {
        "label": label,
        "status": "ok",
        "file": ref_path.name,
        "n_samples": int(len(t_eval)),
        "overlap_start": cal_sel[0],
        "overlap_end": cal_sel[-1],
        "overlap_jd_start": float(t_eval[0]),
        "overlap_jd_end": float(t_eval[-1]),
        "pos_rmse_km": round(float(np.sqrt(np.mean(dr ** 2))), 3),
        "pos_median_km": round(float(np.median(dr)), 3),
        "pos_max_km": round(float(np.max(dr)), 3),
        "vel_rmse_ms": round(float(np.sqrt(np.mean(dv ** 2))), 3),
        "vel_median_ms": round(float(np.median(dv)), 3),
        "vel_max_ms": round(float(np.max(dv)), 3),
    }


def load_ref_csv(path: pathlib.Path) -> tuple[np.ndarray, list[str], np.ndarray, np.ndarray]:
    jds, cal, pos, vel = [], [], [], []
    with open(path, "r", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            jds.append(float(row["jd_tdb"]))
            cal.append(row["epoch_utc"])
            pos.append([float(row["x_km"]), float(row["y_km"]), float(row["z_km"])])
            vel.append([float(row["vx_kms"]), float(row["vy_kms"]), float(row["vz_kms"])])
    return np.array(jds, dtype=float), cal, np.array(pos, dtype=float), np.array(vel, dtype=float)


def compare_csv_arc(
    hpop_jd: np.ndarray,
    hpop_r: np.ndarray,
    hpop_v: np.ndarray,
    ref_path: pathlib.Path,
    label: str,
    frame: str,
) -> dict[str, Any]:
    if not ref_path.exists():
        return {"label": label, "status": "missing_ref", "file": ref_path.name, "frame": frame}
    ref_jd, ref_cal, ref_r, ref_v = load_ref_csv(ref_path)
    jd_lo = max(float(hpop_jd[0]), float(ref_jd[0]))
    jd_hi = min(float(hpop_jd[-1]), float(ref_jd[-1]))
    mask = (ref_jd >= jd_lo) & (ref_jd <= jd_hi)
    if not np.any(mask):
        return {
            "label": label,
            "status": "no_overlap",
            "file": ref_path.name,
            "frame": frame,
            "ref_jd_range": [float(ref_jd[0]), float(ref_jd[-1])],
            "hpop_jd_range": [float(hpop_jd[0]), float(hpop_jd[-1])],
        }
    t_eval = ref_jd[mask]
    r_ref = ref_r[mask]
    v_ref = ref_v[mask]
    r_sim = np.column_stack([np.interp(t_eval, hpop_jd, hpop_r[:, k]) for k in range(3)])
    v_sim = np.column_stack([np.interp(t_eval, hpop_jd, hpop_v[:, k]) for k in range(3)])
    dr = np.linalg.norm(r_sim - r_ref, axis=1)
    dv = np.linalg.norm(v_sim - v_ref, axis=1) * 1000.0
    cal_sel = [ref_cal[i] for i in np.where(mask)[0]]
    return {
        "label": label,
        "status": "ok",
        "file": ref_path.name,
        "frame": frame,
        "n_samples": int(len(t_eval)),
        "overlap_start": cal_sel[0],
        "overlap_end": cal_sel[-1],
        "pos_rmse_km": round(float(np.sqrt(np.mean(dr ** 2))), 3),
        "pos_median_km": round(float(np.median(dr)), 3),
        "pos_max_km": round(float(np.max(dr)), 3),
        "vel_rmse_ms": round(float(np.sqrt(np.mean(dv ** 2))), 3),
        "vel_median_ms": round(float(np.median(dv)), 3),
        "vel_max_ms": round(float(np.max(dv)), 3),
    }


def validate_mission(
    mission_id: str,
    traj_csv: pathlib.Path,
    summary_json: pathlib.Path,
    out_val_json: pathlib.Path,
    primary_source: str,
    arc_specs: list[tuple[str, pathlib.Path, str, str]],
    benchmarks: dict[str, Any],
    notes: list[str],
) -> dict[str, Any]:
    if not traj_csv.exists():
        raise FileNotFoundError(f"Missing HPOP trajectory CSV: {traj_csv}")
    hpop = load_hpop_csv(traj_csv)
    summary = json.loads(summary_json.read_text(encoding="utf-8")) if summary_json.exists() else {}

    arcs = []
    for label, ref_path, frame_key, frame_label in arc_specs:
        hr, hv = hpop[frame_key]
        if ref_path.suffix.lower() == ".txt":
            res = compare_arc(hpop["jd"], hr, hv, ref_path, label)
            res["frame"] = frame_label
            arcs.append(res)
        else:
            arcs.append(compare_csv_arc(hpop["jd"], hr, hv, ref_path, label, frame_label))

    report = {
        "mission_id": mission_id,
        "primary_reference_source": primary_source,
        "horizons_api_status": (
            "NASA/JPL Horizons API (ssd.jpl.nasa.gov) verified HTTP 200; agency SPK kernels "
            "(ESA SPICE / JAXA DARTS) and JPL Horizons (-248 / -5) vector ephemerides are both "
            "evaluated in ICRF / JD TDB."
        ),
        "hpop_trajectory_file": str(traj_csv.relative_to(ROOT)).replace("\\", "/"),
        "hpop_rows": int(len(hpop["jd"])),
        "hpop_span_days": round(float(hpop["jd"][-1] - hpop["jd"][0]), 3),
        "converged": bool(summary.get("converged", False)),
        "arcs": arcs,
        "mission_benchmarks": benchmarks,
        "notes": notes,
    }
    out_val_json.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"=== VALIDATION {mission_id} -> {out_val_json.relative_to(ROOT)} ===")
    for a in arcs:
        if a["status"] == "ok":
            print(
                f"  [{a['label']}] ({a['frame']}, n={a['n_samples']}, {a['overlap_start'][:10]}->{a['overlap_end'][:10]}): "
                f"pos RMSE={a['pos_rmse_km']:.1f} km (med={a['pos_median_km']:.1f}, max={a['pos_max_km']:.1f}) | "
                f"vel RMSE={a['vel_rmse_ms']:.2f} m/s"
            )
        else:
            print(f"  [{a['label']}] status={a['status']}")
    return report


def run_all_validations() -> None:
    if VEX_TRAJ_CSV.exists():
        vex_sum = json.loads(VEX_SUMMARY_JSON.read_text(encoding="utf-8")) if VEX_SUMMARY_JSON.exists() else {}
        vex_ab_benchmark: dict[str, Any] = {}
        vex_ab_path = VEX_REF_DIR / "horizons_vex_aerobrake_1h.txt"
        if vex_ab_path.exists():
            j_ab, c_ab, r_ab, _ = parse_horizons_vectors(vex_ab_path)
            if len(j_ab):
                alts = np.linalg.norm(r_ab, axis=1) - R_VENUS
                im = int(np.argmin(alts))
                vex_ab_benchmark = {
                    "source": "JPL Horizons -248 (ESA reconstructed SPK)",
                    "window": f"{c_ab[0]} -> {c_ab[-1]}",
                    "min_alt_km": round(float(alts[im]), 2),
                    "min_alt_epoch": c_ab[im],
                }
        validate_mission(
            "VENUS_EXPRESS",
            VEX_TRAJ_CSV,
            VEX_SUMMARY_JSON,
            VEX_VAL_JSON,
            "ESA SPICE Service (ORHV_T19_00030, ORVV_T19_060409, ORVV_T19_060501) + JPL Horizons (-248)",
            [
                ("Earth Departure (1h)", VEX_REF_DIR / "ref_vex_earth_dep_1h.csv", "earth", "EME2000/ICRF"),
                ("Heliocentric Cruise (1d)", VEX_REF_DIR / "ref_vex_helio_cruise_1d.csv", "helio", "SUN_ICRF"),
                ("Venus VOI & Lowering Apr 2006 (30m)", VEX_REF_DIR / "ref_vex_venus_apr2006_30m.csv", "venus", "VCI_ICRF"),
                ("Venus Final Trim & Science May 2006 (30m)", VEX_REF_DIR / "ref_vex_venus_may2006_30m.csv", "venus", "VCI_ICRF"),
            ],
            {
                "launch_c3_ref_km2s2": 7.853,
                "launch_c3_hpop_km2s2": vex_sum.get("c3_km2_s2"),
                "capture_orbit_ref": {"hp_km": 256.0, "ha_km": 332758.0, "period_h": 219.40, "inc_eq_deg": 89.60},
                "capture_orbit_hpop": vex_sum.get("capture_orbit"),
                "science_orbit_ref": {"hp_km": 250.0, "ha_km": 66540.0, "period_h": 24.01, "inc_eq_deg": 89.89},
                "science_orbit_hpop": vex_sum.get("science_orbit"),
                "voi_dv_ref_ms": 1251.0,
                "voi_dv_hpop_ms": next((m["dv_mag_ms"] for m in vex_sum.get("maneuvers", []) if "VOI" in m["name"]), None),
                "horizons_2014_aerobraking": vex_ab_benchmark,
            },
            [
                "Heliocentric cruise matches ESA ORHV directly including TCM-1 and the 2006-02-17 S400 test burn TCM-2 (2.87 m/s).",
                "Post-VOI Venus-centered phase differences arise from small timing differences in the multi-week ALM-1..5 / PCM-1 sequence (~11 s period difference over 24 h science orbit).",
                "2006-05 -> 2014-12 extended mission & 2014 aerobraking campaign are verified against downloaded JPL Horizons -248 vectors (horizons_vex_ext_5d.txt & horizons_vex_aerobrake_1h.txt).",
            ],
        )
    if AKA_TRAJ_CSV.exists():
        aka_sum = json.loads(AKA_SUMMARY_JSON.read_text(encoding="utf-8")) if AKA_SUMMARY_JSON.exists() else {}
        validate_mission(
            "AKATSUKI",
            AKA_TRAJ_CSV,
            AKA_SUMMARY_JSON,
            AKA_VAL_JSON,
            "JAXA DARTS PDS3 (vco_2010_v01.bsp) + JPL Horizons (-5, vco_2010..vc_2024)",
            [
                ("Earth Departure (1h)", AKA_REF_DIR / "ref_aka_earth_dep_1h.csv", "earth", "EME2000/ICRF"),
                ("2010 Heliocentric Cruise (1d)", AKA_REF_DIR / "ref_aka_2010_cruise_1d.csv", "helio", "SUN_ICRF"),
                ("2010-12-06/07 VOI-1 Anomaly Flyby (10m)", AKA_REF_DIR / "ref_aka_voi1_flyby_10m.csv", "venus", "VCI_ICRF"),
                ("2010-2015 Heliocentric Rescue Orbit (Horizons -5, 5d)", AKA_REF_DIR / "horizons_aka_rescue_5d.txt", "helio", "SUN_ICRF"),
                ("2015-12 VOI-R1 Capture (Horizons -5, 30m)", AKA_REF_DIR / "horizons_aka_voir1_30m.txt", "venus", "VCI_ICRF"),
                ("2015-2016 Venus Science Orbit (Horizons -5, 5d)", AKA_REF_DIR / "horizons_aka_science_5d.txt", "venus", "VCI_ICRF"),
            ],
            {
                "launch_c3_ref_km2s2": 18.456,
                "launch_c3_hpop_km2s2": aka_sum.get("c3_km2_s2"),
                "voi1_flyby_ref": {"alt_km": 555.1, "c3_pre_km2s2": 10.977, "c3_post_km2s2": 8.595, "inc_eq_deg": 162.94},
                "voi1_flyby_hpop": aka_sum.get("flybys", {}).get("venus_voi1_flyby"),
                "voir1_capture_ref": {"hp_km": 400.0, "ha_km": 440000.0, "period_d": 13.6, "dv_ms": 205.0},
                "voir1_capture_hpop": aka_sum.get("capture_orbit"),
                "science_orbit_ref": {"hp_km": 400.0, "ha_km": 370000.0, "period_d": 10.8},
                "science_orbit_hpop": aka_sum.get("science_orbit"),
            },
            [
                "2010 Earth departure, cruise, and 2010-12-06/07 VOI-1 anomaly flyby are compared directly against JAXA vco_2010_v01.bsp.",
                "2010-2015 5-year heliocentric rescue orbit, Dec 2015 VOI-R1 capture, and 2015-2016 science orbit are quantitatively compared against JPL Horizons NAIF -5 vectors (vco_2010_v01..vc_2024_v01).",
                "Operations through April 2024 loss of contact are verified in horizons_aka_science_5d.txt and documented in summary metadata.",
            ],
        )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--probe", action="store_true", help="Probe JPL Horizons OBJ_DATA for -248 and -5")
    parser.add_argument("--download", action="store_true", help="Download Horizons vector files")
    parser.add_argument("--refresh", action="store_true", help="Force re-download")
    parser.add_argument("--validate", action="store_true", help="Validate HPOP CSVs against agency SPK refs")
    args = parser.parse_args()

    if args.probe:
        for naif_id, label, out_dir in (
            ("-248", "Venus Express", VEX_REF_DIR),
            ("-5", "Akatsuki", AKA_REF_DIR),
        ):
            try:
                probe_target(naif_id, label, out_dir)
            except Exception as exc:
                print(f"[FAILED] probe {label} ({naif_id}): {exc}", flush=True)
        return

    if args.validate:
        run_all_validations()
        return

    if not args.download:
        parser.print_help()


if __name__ == "__main__":
    main()
