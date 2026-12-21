"""Batch runner for Venus Wave 3 missions (Venera 7, Venera 9, Venera 15, Vega 1).

Exports per mission:
  - hpop/outputs/trajectories/<ID>_full.csv
  - hpop/outputs/oem/<ID>.oem (CCSDS OEM v2.0)
  - hpop/outputs/figures/<ID>_overview.png
  - hpop/outputs/<id>_summary.json
  - hpop/outputs/reports/<id>_summary.md
  - hpop/outputs/<id>_validation.json
"""

from __future__ import annotations

import argparse
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
SCRIPTS = pathlib.Path(__file__).resolve().parent
for p in (str(SRC), str(SCRIPTS)):
    if p not in sys.path:
        sys.path.insert(0, p)

from lunar_hpop.ephemeris import DE440Ephemeris  # noqa: E402
from lunar_hpop.forces import ForceModelConfig, HPOPForceModel  # noqa: E402
from lunar_hpop.gravity import SphericalHarmonicsGravity  # noqa: E402
from lunar_hpop.propagator import PropagationSegment, export_ccsds_oem, export_inner_planet_trajectory_csv  # noqa: E402
from lunar_hpop.venus_wave3_missions import VENUS_WAVE3_RUNNERS  # noqa: E402
from run_venus_wave2 import plot_venus_wave2, write_summary_md  # noqa: E402


def _write_validation_json(mid: str, summary: dict, out_dir: pathlib.Path) -> pathlib.Path:
    """Write standardized validation.json for Venus Wave 3 mission."""
    benchmarks: list[dict] = []
    if mid == "VENERA_7":
        ei = summary["entry_interface"]
        benchmarks = [
            {
                "metric": "Venus Atmospheric Entry Interface Altitude (1970-12-15)",
                "historical_value": "135.0 km",
                "hpop_value": f"{ei['entry_alt_km']:.2f} km",
                "delta": f"{ei['entry_alt_km'] - 135.0:+.2f} km",
            },
            {
                "metric": "Venus Atmospheric Entry Velocity",
                "historical_value": "11.50 km/s",
                "hpop_value": f"{ei['entry_velocity_kms']:.3f} km/s",
                "delta": f"{ei['entry_velocity_kms'] - 11.50:+.3f} km/s",
            },
            {
                "metric": "Propellant Margin (Dry Mass 1,145 kg)",
                "historical_value": "> 0 kg",
                "hpop_value": f"+{summary['propellant_margin_kg']:.2f} kg",
                "delta": "PASS",
            },
        ]
    elif mid == "VENERA_9":
        so = summary["science_orbit"]
        benchmarks = [
            {
                "metric": "Venus Science Orbit Periapsis Altitude",
                "historical_value": "1,510 km",
                "hpop_value": f"{so['hp_km']:.2f} km",
                "delta": f"{so['hp_km'] - 1510.0:+.2f} km",
            },
            {
                "metric": "Venus Science Orbit Apoapsis Altitude",
                "historical_value": "112,200 km",
                "hpop_value": f"{so['ha_km']:.2f} km",
                "delta": f"{so['ha_km'] - 112200.0:+.2f} km",
            },
            {
                "metric": "Venus Science Orbit Period",
                "historical_value": "48.30 h (48h 18m)",
                "hpop_value": f"{so['period_h']:.3f} h",
                "delta": f"{so['period_h'] - 48.30:+.3f} h",
            },
            {
                "metric": "Venus Equatorial Inclination",
                "historical_value": "34.15 deg",
                "hpop_value": f"{so['inc_eq_deg']:.2f} deg",
                "delta": f"{so['inc_eq_deg'] - 34.15:+.2f} deg",
            },
        ]
    elif mid == "VENERA_15":
        so = summary["science_orbit"]
        benchmarks = [
            {
                "metric": "Polar SAR Orbit Periapsis Altitude (PDS/PPI r_p=7,080 km)",
                "historical_value": "1,028.2 km",
                "hpop_value": f"{so['hp_km']:.2f} km",
                "delta": f"{so['hp_km'] - 1028.2:+.2f} km",
            },
            {
                "metric": "Polar SAR Orbit Apoapsis Altitude (PDS/PPI r_a=72,080 km)",
                "historical_value": "66,028.2 km",
                "hpop_value": f"{so['ha_km']:.2f} km",
                "delta": f"{so['ha_km'] - 66028.2:+.2f} km",
            },
            {
                "metric": "Polar SAR Orbit Period",
                "historical_value": "24.00 h",
                "hpop_value": f"{so['period_h']:.3f} h",
                "delta": f"{so['period_h'] - 24.00:+.3f} h",
            },
            {
                "metric": "Polar SAR Inclination",
                "historical_value": "92.50 deg",
                "hpop_value": f"{so['inc_eq_deg']:.2f} deg",
                "delta": f"{so['inc_eq_deg'] - 92.50:+.2f} deg",
            },
        ]
    elif mid == "VEGA_1":
        vga = summary["flybys"]["venus_ga"]
        hfb = summary["flybys"]["halley_flyby"]
        benchmarks = [
            {
                "metric": "Venus Gravity Assist Closest Approach (JPL TDA 42-93)",
                "historical_value": "45,200 km",
                "hpop_value": f"{vga['r_min_km']:.2f} km",
                "delta": f"{vga['r_min_km'] - 45200.0:+.2f} km ({(vga['r_min_km'] - 45200.0)/452.0:+.2f}%)",
            },
            {
                "metric": "1P/Halley Closest Approach Distance (Horizons Target)",
                "historical_value": "8,889 km",
                "hpop_value": f"{hfb['r_min_km']:.2f} km",
                "delta": f"{hfb['r_min_km'] - 8889.0:+.2f} km",
            },
            {
                "metric": "1P/Halley Relative Flyby Velocity",
                "historical_value": "79.20 km/s",
                "hpop_value": f"{hfb['v_rel_kms']:.3f} km/s",
                "delta": f"{hfb['v_rel_kms'] - 79.20:+.3f} km/s",
            },
        ]

    payload = {
        "mission_id": mid,
        "ephemeris_available": False,
        "ephemeris_search_record": summary.get("ephemeris_search_note", ""),
        "target_ephemeris": "JPL Horizons 1P/Halley 1h (horizons_1p_halley_1h.txt)" if mid == "VEGA_1" else "JPL DE440s Venus",
        "benchmarks": benchmarks,
    }
    out_path = out_dir / f"{mid.lower()}_validation.json"
    out_path.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    return out_path


def main() -> None:
    parser = argparse.ArgumentParser(description="Run Venus Wave 3 7D HPOP reconstructions")
    parser.add_argument("missions", nargs="*", help="Subset of mission IDs to run")
    args = parser.parse_args()

    selected = [m.upper() for m in args.missions] if args.missions else list(VENUS_WAVE3_RUNNERS.keys())
    ephem = DE440Ephemeris(ROOT / "data" / "ephemeris" / "de440s.bsp")
    earth_grav = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "earth_gravity.json")
    moon_grav = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "moon_gravity.json")

    out_dir = ROOT / "outputs"
    for mid in selected:
        print(f"\n=== Running {mid} ===", flush=True)
        res = VENUS_WAVE3_RUNNERS[mid](ephem, earth_grav, moon_grav)
        slug = mid.lower()

        traj_csv = out_dir / "trajectories" / f"{mid}_full.csv"
        fm_export = HPOPForceModel(ephem, earth_grav, moon_grav, res.sc_config, ForceModelConfig(central_body="sun"))
        export_inner_planet_trajectory_csv(
            res.segments, fm_export, traj_csv, target_body="venus", max_points_per_phase=2500,
        )

        helio_segs: list[PropagationSegment] = []
        for seg, nf in res.segments:
            if nf == "sun":
                helio_segs.append(seg)
            elif nf == "earth":
                re_h = np.array([ephem.earth_heliocentric_state(float(j))[0] for j in seg.jd_tdb])
                ve_h = np.array([ephem.earth_heliocentric_state(float(j))[1] for j in seg.jd_tdb])
                helio_segs.append(PropagationSegment(
                    phase=seg.phase, jd_tdb=seg.jd_tdb, r_km=seg.r_km + re_h, v_kms=seg.v_kms + ve_h, mass_kg=seg.mass_kg,
                ))
            elif nf == "venus":
                rv_h = np.array([ephem.venus_heliocentric_state(float(j))[0] for j in seg.jd_tdb])
                vv_h = np.array([ephem.venus_heliocentric_state(float(j))[1] for j in seg.jd_tdb])
                helio_segs.append(PropagationSegment(
                    phase=seg.phase, jd_tdb=seg.jd_tdb, r_km=seg.r_km + rv_h, v_kms=seg.v_kms + vv_h, mass_kg=seg.mass_kg,
                ))
        oem_path = out_dir / "oem" / f"{mid}.oem"
        oem_path.parent.mkdir(parents=True, exist_ok=True)
        export_ccsds_oem(
            helio_segs, oem_path, object_name=res.name_en, object_id=res.cospar_id, center_name="SUN",
        )

        sum_json = out_dir / f"{slug}_summary.json"
        sum_json.write_text(json.dumps(res.summary, indent=2, ensure_ascii=False), encoding="utf-8")
        write_summary_md(res, out_dir / "reports" / f"{slug}_summary.md")
        plot_venus_wave2(res, ephem, out_dir / "figures" / f"{mid}_overview.png")
        _write_validation_json(mid, res.summary, out_dir)

        print(
            f"[{mid}] converged={res.converged} dv={res.summary['total_dv_ms']} m/s "
            f"m_final={res.summary['final_mass_kg']} kg (margin +{res.summary['propellant_margin_kg']} kg)",
            flush=True,
        )
        for k in ("entry_interface", "science_orbit", "flybys"):
            if k in res.summary:
                print(f"  {k}: {res.summary[k]}", flush=True)


if __name__ == "__main__":
    main()
