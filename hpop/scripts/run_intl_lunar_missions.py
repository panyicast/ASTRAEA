#!/usr/bin/env python3
"""Run full-lifecycle HPOP orbital reconstruction for ARTEMIS P1/P2 & International Lunar Missions:
  1. ARTEMIS P1 / P2 (THEMIS-B/C, 2007-004B/C) — NASA L2/L1 Lissajous + Equatorial Lunar Orbits
  2. Hiten (MUSES-A & Hagoromo, 1990-007A) — Japan ISAS WSB Ballistic Capture + Impact
  3. Kaguya (SELENE + Okina & Ouna, 2007-039A) — Japan JAXA 100 km Polar + 2 Subsatellites + Impact
  4. Chandrayaan-3 (2023-098A) — India ISRO South-Pole Soft Landing + Propulsion Module Return
  5. SLIM (2023-137D) — Japan JAXA WSB Transfer + Pinpoint Soft Landing
  6. SMART-1 (2003-043C) — Europe ESA 68 mN Hall-Thruster SEP Spiral + Polar Orbit + Impact

Exports standardized 21-column CSV trajectories, CCSDS OEM v2.0 ephemerides,
4-panel engineering summary figures, and JSON/Markdown verification reports.
"""
from __future__ import annotations

import json
import sys
import time
import traceback
from pathlib import Path

HPOP_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = HPOP_ROOT / "src"
for p in (SRC_DIR, Path(__file__).resolve().parent):
    if p.exists() and str(p) not in sys.path:
        sys.path.insert(0, str(p))

from lunar_hpop.ephemeris import DE440Ephemeris
from lunar_hpop.gravity import SphericalHarmonicsGravity
from lunar_hpop.intl_lunar_missions import (
    run_artemis_p1_p2_mission,
    run_chandrayaan3_mission,
    run_hiten_mission,
    run_kaguya_mission,
    run_slim_mission,
    run_smart1_mission,
)
from lunar_hpop.propagator import export_ccsds_oem
from run_us_lunar_missions import _flatten_segments, _plot_mission, _write_csv


def main() -> None:
    data_dir = HPOP_ROOT / "data"
    out_dir = HPOP_ROOT / "outputs"
    traj_dir = out_dir / "trajectories"
    fig_dir = out_dir / "figures"
    log_path = out_dir / "intl_run_v2.log"
    out_dir.mkdir(parents=True, exist_ok=True)
    log_lines: list[str] = []

    def log(msg: str) -> None:
        print(msg, flush=True)
        log_lines.append(msg)
        log_path.write_text("\n".join(log_lines) + "\n", encoding="utf-8")

    log("Starting 6 international & ARTEMIS lunar missions...")
    ephem = DE440Ephemeris(data_dir / "ephemeris" / "de440s.bsp")
    earth_grav = SphericalHarmonicsGravity.from_json(data_dir / "gravity" / "earth_gravity.json")
    moon_grav = SphericalHarmonicsGravity.from_json(data_dir / "gravity" / "moon_gravity.json")

    runners = [
        ("ARTEMIS_P1", run_artemis_p1_p2_mission),
        ("HITEN", run_hiten_mission),
        ("KAGUYA", run_kaguya_mission),
        ("CHANDRAYAAN_3", run_chandrayaan3_mission),
        ("SLIM", run_slim_mission),
        ("SMART_1", run_smart1_mission),
    ]
    canonical_order = [m for m, _ in runners]
    only = set(sys.argv[1:])
    if only:
        runners = [(m, f) for (m, f) in runners if m in only]

    summary_path = out_dir / "intl_lunar_summary.json"
    existing_by_id: dict[str, dict] = {}
    if summary_path.exists():
        try:
            for item in json.loads(summary_path.read_text(encoding="utf-8")):
                if isinstance(item, dict) and item.get("mission_id"):
                    existing_by_id[item["mission_id"]] = item
        except (json.JSONDecodeError, OSError) as exc:
            log(f"[WARN] Could not load existing {summary_path.name}: {exc}")

    failures: list[str] = []
    for mid, fn in runners:
        t0 = time.time()
        log(f"Running {mid} ...")
        try:
            res = fn(ephem, earth_grav, moon_grav)
            dt = time.time() - t0
            log(
                f"[{mid}] converged={res.converged} ({dt:.1f}s) | "
                f"dv={res.summary['spacecraft_dv_ms']:.1f} m/s | "
                f"final_mass={res.summary['final_mass_kg']} / {res.summary['dry_mass_kg']} kg | "
                f"summary={json.dumps(res.summary, ensure_ascii=False)}"
            )

            if res.converged:
                rows = _flatten_segments(res.segments, ephem)
                _write_csv(traj_dir / f"{mid}_full.csv", rows)
                export_ccsds_oem(res.segments, traj_dir / f"{mid}_full.oem", res.name_en, res.object_id)

                for br in res.branches:
                    b_rows = _flatten_segments(br.segments, ephem)
                    _write_csv(traj_dir / f"{mid}__{br.branch_id}.csv", b_rows)

                _plot_mission(res, ephem, fig_dir / f"{mid}_full.png")
            else:
                log(f"[{mid}] SKIPPING CSV/OEM/PNG export because converged=False")

            summary_entry = dict(res.summary)
            summary_entry["object_id"] = res.object_id
            summary_entry["runtime_s"] = round(dt, 2)
            summary_entry["maneuvers"] = [
                {
                    "name": m.name,
                    "engine_name": m.engine_name,
                    "thrust_n": round(m.thrust_n, 4),
                    "isp_s": round(m.isp_s, 1),
                    "ignition_utc": m.ignition_utc,
                    "cutoff_utc": m.cutoff_utc,
                    "burn_duration_s": round(m.burn_duration_s, 2),
                    "dv_mag_ms": round(m.dv_mag_ms, 2),
                    "gravity_loss_ms": round(float(getattr(m, "gravity_loss_ms", 0.0)), 2),
                    "propellant_used_kg": round(m.mass_before_kg - m.mass_after_kg, 2),
                    "mass_before_kg": round(m.mass_before_kg, 2),
                    "mass_after_kg": round(m.mass_after_kg, 2),
                }
                for m in res.maneuvers
            ]
            existing_by_id[mid] = summary_entry

            if not res.converged or res.summary["final_mass_kg"] <= res.summary["dry_mass_kg"]:
                failures.append(mid)
        except Exception:
            dt = time.time() - t0
            log(f"[{mid}] EXCEPTION after {dt:.1f}s:\n{traceback.format_exc()}")
            failures.append(mid)

    all_summaries = [existing_by_id[m] for m in canonical_order if m in existing_by_id]
    md_lines = [
        "# ARTEMIS P1/P2 & International Lunar Missions HPOP Reconstruction Summary",
        "",
        "Unified Force Model: JPL DE440s + Earth EGM96 8×8 + Moon LP165P 8×8 + Sun/Venus/Mars/Jupiter/Saturn + Dual-Cone SRP + US76 Drag + 1PN Relativity (`DOP853`, 7D Finite Burn).",
        "",
        "| Mission | Object ID | Launch UTC | Total ΔV (m/s) | Propellant (kg) | Final / Dry Mass (kg) | Converged |",
        "| :--- | :--- | :--- | ---: | ---: | ---: | :---: |",
    ]
    for s in all_summaries:
        md_lines.append(
            f"| {s.get('name_en', s['mission_id'])} | `{s.get('object_id', '')}` | {s.get('launch_utc', '')} | "
            f"{s['spacecraft_dv_ms']:.2f} | {s['propellant_used_kg']:.2f} | "
            f"{s['final_mass_kg']:.2f} / {s['dry_mass_kg']:.1f} | "
            f"{'PASS' if s.get('converged') else 'FAIL'} |"
        )

    summary_path.write_text(
        json.dumps(all_summaries, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    (out_dir / "intl_lunar_summary.md").write_text("\n".join(md_lines) + "\n", encoding="utf-8")
    if failures:
        log(f"DONE WITH FAILURES: {failures}")
        sys.exit(1)
    else:
        log("ALL 6 INTERNATIONAL & ARTEMIS LUNAR MISSIONS CONVERGED AND EXPORTED SUCCESSFULLY.")


if __name__ == "__main__":
    main()
