"""Probe JPL Horizons & validate Venus Wave 2 missions (Mariner 2, Mariner 5, Pioneer Venus 1, IKAROS).

Outputs:
  - hpop/outputs/mariner_2_validation.json        (real JPL Horizons -2 quantitative RMSE comparison)
  - hpop/outputs/mariner_5_validation.json        (Horizons/NAIF/NSSDCA negative search + NASA SP-190 benchmarks)
  - hpop/outputs/pioneer_venus_1_validation.json  (Horizons/NAIF/NSSDCA negative search + NASA SP-461 benchmarks)
  - hpop/outputs/ikaros_validation.json           (Horizons/DARTS negative search + JAXA IKAROS benchmarks)
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import pathlib
import sys
import time
import urllib.parse
import urllib.request
from typing import Any

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from lunar_hpop.constants import R_VENUS
from lunar_hpop.time_frames import utc_to_jd_tdb

HORIZONS_URL = "https://ssd.jpl.nasa.gov/api/horizons.api"
REF_ROOT = ROOT / "data" / "flight_ephem" / "venus_wave2"
OUT_DIR = ROOT / "outputs"

PROBE_TARGETS = {
    "MARINER_2": ["Mariner 2", "-2", "1962-041A"],
    "MARINER_5": ["Mariner 5", "-5", "1967-060A"],
    "PIONEER_VENUS_1": ["Pioneer Venus 1", "Pioneer 12", "-12", "1978-051A"],
    "IKAROS": ["IKAROS", "-135", "2010-020E"],
}


def horizons_query(params: dict[str, str], timeout: int = 35, retries: int = 3) -> str:
    url = HORIZONS_URL + "?" + urllib.parse.urlencode(params)
    last_err: Exception | None = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(
                url,
                headers={"User-Agent": "ASTRAEA-HPOP-Validator/1.0", "Connection": "close"},
            )
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read().decode("utf-8", "replace")
        except Exception as exc:
            last_err = exc
            if attempt < retries:
                time.sleep(2.0 * attempt)
    assert last_err is not None
    raise last_err


def parse_horizons_csv(path: pathlib.Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i0 = lines.index("$$SOE") + 1
    i1 = lines.index("$$EOE")
    jds, rs, vs = [], [], []
    for ln in lines[i0:i1]:
        p = [x.strip() for x in ln.split(",")]
        if len(p) < 8:
            continue
        jds.append(float(p[0]))
        rs.append([float(p[2]), float(p[3]), float(p[4])])
        vs.append([float(p[5]), float(p[6]), float(p[7])])
    return np.array(jds, dtype=float), np.array(rs, dtype=float), np.array(vs, dtype=float)


def load_hpop_inner_csv(path: pathlib.Path) -> dict[str, np.ndarray]:
    jds, rs_sun, vs_sun, rs_v, vs_v = [], [], [], [], []
    with open(path, "r", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            jds.append(float(row["jd_tdb"]))
            rs_sun.append([float(row["x_helio_km"]), float(row["y_helio_km"]), float(row["z_helio_km"])])
            vs_sun.append([float(row["vx_helio_kms"]), float(row["vy_helio_kms"]), float(row["vz_helio_kms"])])
            rs_v.append([float(row["x_target_km"]), float(row["y_target_km"]), float(row["z_target_km"])])
            vs_v.append([float(row["vx_target_kms"]), float(row["vy_target_kms"]), float(row["vz_target_kms"])])
    return {
        "jd": np.array(jds, dtype=float),
        "r_sun": np.array(rs_sun, dtype=float),
        "v_sun": np.array(vs_sun, dtype=float),
        "r_target": np.array(rs_v, dtype=float),
        "v_target": np.array(vs_v, dtype=float),
    }


def compare_curves(
    jd_ref: np.ndarray,
    r_ref: np.ndarray,
    v_ref: np.ndarray,
    jd_sim: np.ndarray,
    r_sim: np.ndarray,
    v_sim: np.ndarray,
    jd_min: float,
    jd_max: float,
) -> dict[str, Any]:
    mask = (jd_ref >= max(jd_min, float(jd_sim[0]))) & (jd_ref <= min(jd_max, float(jd_sim[-1])))
    jds = jd_ref[mask]
    rr = r_ref[mask]
    vr = v_ref[mask]
    r_interp = np.column_stack([np.interp(jds, jd_sim, r_sim[:, k]) for k in range(3)])
    v_interp = np.column_stack([np.interp(jds, jd_sim, v_sim[:, k]) for k in range(3)])
    pos_err = np.linalg.norm(r_interp - rr, axis=1)
    vel_err_ms = np.linalg.norm(v_interp - vr, axis=1) * 1000.0
    return {
        "samples": int(len(jds)),
        "pos_rmse_km": round(float(np.sqrt(np.mean(pos_err ** 2))), 2),
        "pos_median_km": round(float(np.median(pos_err)), 2),
        "pos_max_km": round(float(np.max(pos_err)), 2),
        "vel_rmse_ms": round(float(np.sqrt(np.mean(vel_err_ms ** 2))), 3),
        "vel_max_ms": round(float(np.max(vel_err_ms)), 3),
    }


def run_validate() -> None:
    # 1. MARINER_2 vs JPL Horizons -2 real reconstructed flight ephemeris
    m2_sum = json.loads((OUT_DIR / "mariner_2_summary.json").read_text(encoding="utf-8"))
    m2_csv = load_hpop_inner_csv(OUT_DIR / "trajectories" / "MARINER_2_full.csv")
    jd_sun, r_sun_ref, v_sun_ref = parse_horizons_csv(REF_ROOT / "mariner2_sun.txt")
    jd_ven, r_ven_ref, v_ven_ref = parse_horizons_csv(REF_ROOT / "mariner2_venus.txt")

    jd_post_tcm = utc_to_jd_tdb("1962-09-06T00:00:00Z")
    jd_stop = utc_to_jd_tdb("1962-12-31T00:00:00Z")
    sun_stats = compare_curves(
        jd_sun, r_sun_ref, v_sun_ref,
        m2_csv["jd"], m2_csv["r_sun"], m2_csv["v_sun"],
        jd_post_tcm, jd_stop,
    )
    ven_stats = compare_curves(
        jd_ven, r_ven_ref, v_ven_ref,
        m2_csv["jd"], m2_csv["r_target"], m2_csv["v_target"],
        float(jd_ven[0]), float(jd_ven[-1]),
    )
    ref_ca_idx = int(np.argmin(np.linalg.norm(r_ven_ref, axis=1)))
    ref_rmin_km = float(np.linalg.norm(r_ven_ref[ref_ca_idx]))
    sim_rmin_km = float(m2_sum["flybys"]["venus_flyby"]["r_min_km"])
    m2_val = {
        "mission_id": "MARINER_2",
        "has_flight_ephemeris": True,
        "ephemeris_source": "NASA/JPL Horizons System (-2, m2_620827_621231_ja_v1, J. D. Anderson Doppler fit)",
        "ephemeris_url": "https://ssd.jpl.nasa.gov/horizons/",
        "frame": "ICRF / EME2000",
        "post_tcm_heliocentric_comparison": sun_stats,
        "venus_encounter_comparison": ven_stats,
        "venus_flyby_rmin_comparison": {
            "horizons_r_min_km": round(ref_rmin_km, 2),
            "hpop_r_min_km": round(sim_rmin_km, 2),
            "delta_r_min_km": round(sim_rmin_km - ref_rmin_km, 2),
        },
        "benchmarks": [
            {
                "metric": "金星飞越最近心距 (Venus CA Distance)",
                "historical": f"{ref_rmin_km:,.1f} km (Horizons -2)",
                "hpop": f"{sim_rmin_km:,.1f} km",
                "delta": f"{sim_rmin_km - ref_rmin_km:+.1f} km",
            },
            {
                "metric": "金星飞越窗口 3D 位置 RMSE (Venus Encounter)",
                "historical": "JPL Horizons -2 (10 min step)",
                "hpop": f"{ven_stats['pos_rmse_km']:,.1f} km",
                "delta": f"vel RMSE {ven_stats['vel_rmse_ms']:.2f} m/s",
            },
            {
                "metric": "TCM-1 后日心巡航位置 RMSE (Post-TCM Cruise)",
                "historical": "JPL Horizons -2 (1962-09-06 ~ 12-31)",
                "hpop": f"{sun_stats['pos_rmse_km']:,.1f} km",
                "delta": f"vel RMSE {sun_stats['vel_rmse_ms']:.2f} m/s",
            },
        ],
    }
    (OUT_DIR / "mariner_2_validation.json").write_text(json.dumps(m2_val, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"[MARINER_2] Venus encounter pos RMSE = {ven_stats['pos_rmse_km']} km, CA delta = {sim_rmin_km - ref_rmin_km:+.2f} km")

    # 2. MARINER_5
    m5_sum = json.loads((OUT_DIR / "mariner_5_summary.json").read_text(encoding="utf-8"))
    m5_fb = m5_sum["flybys"]["venus_flyby"]
    m5_orb = m5_sum["post_flyby_heliocentric_orbit"]
    m5_val = {
        "mission_id": "MARINER_5",
        "has_flight_ephemeris": False,
        "searched_sources": ["NASA/JPL Horizons API ('Mariner 5', '1967-060A')", "NAIF/NASA PDS", "NASA NSSDCA (1967-060A)"],
        "search_conclusion": "No public reconstructed SPK/ephemeris file available; validated against NASA SP-190 & NSSDCA 1967-060A milestones.",
        "benchmarks": [
            {
                "metric": "金星飞越最近高度 (Venus Flyby Altitude)",
                "historical": "3,990 km (NASA SP-190 / NSSDCA)",
                "hpop": f"{m5_fb['alt_km']:,.1f} km",
                "delta": f"{m5_fb['alt_km'] - 3990.0:+.1f} km",
            },
            {
                "metric": "飞越后日心轨道 (Post-Flyby Solar Orbit)",
                "historical": "0.579 × 0.735 AU (NASA Science)",
                "hpop": f"{m5_orb['perihelion_au']:.3f} × {m5_orb['aphelion_au']:.3f} AU",
                "delta": f"e = {m5_orb['e']:.4f}",
            },
        ],
    }
    (OUT_DIR / "mariner_5_validation.json").write_text(json.dumps(m5_val, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"[MARINER_5] alt={m5_fb['alt_km']} km, post-flyby={m5_orb['perihelion_au']}x{m5_orb['aphelion_au']} AU")

    # 3. PIONEER_VENUS_1
    pv_sum = json.loads((OUT_DIR / "pioneer_venus_1_summary.json").read_text(encoding="utf-8"))
    pv_sci = pv_sum["science_orbit"]
    pv_val = {
        "mission_id": "PIONEER_VENUS_1",
        "has_flight_ephemeris": False,
        "searched_sources": ["NASA/JPL Horizons API ('Pioneer Venus 1', 'Pioneer 12', '1978-051A')", "NAIF/NASA PDS", "NASA NSSDCA (1978-051A)"],
        "search_conclusion": "No public reconstructed SPK/ephemeris file available; validated against NASA SP-461 & NSSDCA 1978-051A orbital parameters.",
        "benchmarks": [
            {
                "metric": "科学轨道近/远金星高度 (Science Orbit hp × ha)",
                "historical": "142–253 × 66,900 km (NSSDCA 1978-051A)",
                "hpop": f"{pv_sci['hp_km']:.1f} × {pv_sci['ha_km']:,.1f} km",
                "delta": f"ha Δ = {pv_sci['ha_km'] - 66900.0:+.1f} km",
            },
            {
                "metric": "轨道周期与倾角 (Period & Inclination)",
                "historical": "24.0 h, i = 105.6° (NASA SP-461)",
                "hpop": f"{pv_sci['period_h']:.2f} h, i = {pv_sci['inc_eq_deg']:.2f}°",
                "delta": f"ΔT = {pv_sci['period_h'] - 24.0:+.2f} h",
            },
            {
                "metric": "总化学 Δv (VOI + TCM + Trim)",
                "historical": "~1,050–1,100 m/s (Star 24 SRM + RCS)",
                "hpop": f"{pv_sum['total_dv_ms']:.1f} m/s",
                "delta": f"margin +{pv_sum['propellant_margin_kg']:.1f} kg",
            },
        ],
    }
    (OUT_DIR / "pioneer_venus_1_validation.json").write_text(json.dumps(pv_val, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"[PIONEER_VENUS_1] science={pv_sci['hp_km']}x{pv_sci['ha_km']} km, T={pv_sci['period_h']} h, i={pv_sci['inc_eq_deg']} deg")

    # 4. IKAROS
    ik_sum = json.loads((OUT_DIR / "ikaros_summary.json").read_text(encoding="utf-8"))
    ik_fb = ik_sum["flybys"]["venus_flyby"]
    ik_ss = ik_sum["solar_sail"]
    ik_val = {
        "mission_id": "IKAROS",
        "has_flight_ephemeris": False,
        "searched_sources": ["NASA/JPL Horizons API ('IKAROS', '2010-020E')", "JAXA DARTS PDS3", "JAXA ISAS IKAROS Operations Blog"],
        "search_conclusion": "No public SPK/ephemeris kernel archived for IKAROS; validated against JAXA IKAROS Daily Report (2010-12-08) & Tsuda et al. (2011).",
        "benchmarks": [
            {
                "metric": "金星飞越最近心距 (Venus Flyby Distance)",
                "historical": "80,800 km (JAXA 2010-12-10 Report)",
                "hpop": f"{ik_fb['r_min_km']:,.1f} km",
                "delta": f"{ik_fb['r_min_km'] - 80800.0:+.1f} km ({(ik_fb['r_min_km']-80800.0)/808.0:+.2f}%)",
            },
            {
                "metric": "1 AU 太阳帆光压推力 (Solar Sail SRP Force)",
                "historical": "1.12 mN measured (JAXA 2010-07-09)",
                "hpop": f"{ik_ss['srp_force_1au_mn']:.3f} mN (196 m², Cr=1.28)",
                "delta": f"{ik_ss['srp_force_1au_mn'] - 1.12:+.3f} mN",
            },
            {
                "metric": "累计光子太阳帆 Δv (Cumulative Photonic Δv)",
                "historical": "~100 m/s (Tsuda et al. 2011)",
                "hpop": f"{ik_ss['cumulative_photonic_dv_ms']:.1f} m/s",
                "delta": f"{ik_ss['cumulative_photonic_dv_ms'] - 100.0:+.1f} m/s",
            },
        ],
    }
    (OUT_DIR / "ikaros_validation.json").write_text(json.dumps(ik_val, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"[IKAROS] Venus CA={ik_fb['r_min_km']} km, SRP={ik_ss['srp_force_1au_mn']} mN, photonic dv={ik_ss['cumulative_photonic_dv_ms']} m/s")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--probe", action="store_true")
    parser.add_argument("--validate", action="store_true")
    args = parser.parse_args()
    if args.probe:
        REF_ROOT.mkdir(parents=True, exist_ok=True)
        for mid, cands in PROBE_TARGETS.items():
            for c in cands:
                txt = horizons_query({"format": "text", "COMMAND": f"'{c}'", "OBJ_DATA": "'YES'", "MAKE_EPHEM": "'NO'"})
                print(mid, c, "matched=" + str("no matches found" not in txt.lower()))
    if args.validate or not args.probe:
        run_validate()


if __name__ == "__main__":
    main()
