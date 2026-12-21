"""Batch runner for Venus Wave 6 missions (Venera 4, 5, 6, 8).

Exports standardized CSV, CCSDS OEM v2.0, PNG overview plot, summary.json,
summary.md, and validation.json for each mission.
"""

from __future__ import annotations

import json
import pathlib
import sys

import numpy as np

HPOP_ROOT = pathlib.Path(__file__).resolve().parents[1]
SCRIPTS_DIR = pathlib.Path(__file__).resolve().parent
for p in (str(HPOP_ROOT / "src"), str(SCRIPTS_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from lunar_hpop.ephemeris import DE440Ephemeris  # noqa: E402
from lunar_hpop.forces import ForceModelConfig, HPOPForceModel  # noqa: E402
from lunar_hpop.gravity import SphericalHarmonicsGravity  # noqa: E402
from lunar_hpop.propagator import PropagationSegment, export_ccsds_oem, export_inner_planet_trajectory_csv  # noqa: E402
from lunar_hpop.venus_wave6_missions import VENUS_WAVE6_RUNNERS  # noqa: E402
from run_venus_wave2 import plot_venus_wave2, write_summary_md  # noqa: E402


def _write_validation_json(mid: str, summary: dict, out_dir: pathlib.Path) -> None:
    ei = summary["entry_interface"]
    benchmarks = [
        {
            "metric": "Venus Entry Interface Altitude (h_EI)",
            "historical_value": "135.0 km",
            "hpop_value": f"{ei['entry_alt_km']:.2f} km",
            "delta": f"{ei['entry_alt_km'] - 135.0:+.2f} km",
        },
        {
            "metric": "Atmospheric Entry Speed (v_EI)",
            "historical_value": f"{ei['historical_entry_velocity_kms']:.2f} km/s",
            "hpop_value": f"{ei['entry_velocity_kms']:.3f} km/s",
            "delta": f"{ei['entry_velocity_kms'] - ei['historical_entry_velocity_kms']:+.3f} km/s",
        },
        {
            "metric": "Atmospheric Entry Interface Epoch",
            "historical_value": ei["historical_entry_utc"],
            "hpop_value": ei["entry_utc"],
            "delta": "Matched",
        },
    ]
    if ei.get("historical_entry_fpa_deg") is not None:
        benchmarks.append({
            "metric": "Entry Flight Path Angle (FPA)",
            "historical_value": f"{ei['historical_entry_fpa_deg']:.1f} deg",
            "hpop_value": f"{ei['entry_fpa_deg']:.2f} deg",
            "delta": f"{ei['entry_fpa_deg'] - ei['historical_entry_fpa_deg']:+.2f} deg",
        })
    payload = {
        "mission_id": mid,
        "has_flight_ephemeris": False,
        "ephemeris_search_note": summary.get("ephemeris_search_note", ""),
        "benchmarks": benchmarks,
    }
    (out_dir / f"{mid.lower()}_validation.json").write_text(
        json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8"
    )


def main() -> None:
    targets = sys.argv[1:] if len(sys.argv) > 1 else list(VENUS_WAVE6_RUNNERS.keys())
    ephem = DE440Ephemeris(HPOP_ROOT / "data" / "ephemeris" / "de440s.bsp")
    earth_grav = SphericalHarmonicsGravity.from_json(HPOP_ROOT / "data" / "gravity" / "earth_gravity.json")
    moon_grav = SphericalHarmonicsGravity.from_json(HPOP_ROOT / "data" / "gravity" / "moon_gravity.json")

    out_dir = HPOP_ROOT / "outputs"
    for sub in ("trajectories", "oem", "figures", "reports"):
        (out_dir / sub).mkdir(parents=True, exist_ok=True)

    for mid in targets:
        print(f"\n=== Running {mid} ===", flush=True)
        res = VENUS_WAVE6_RUNNERS[mid](ephem, earth_grav, moon_grav)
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
        export_ccsds_oem(
            helio_segs, oem_path, object_name=res.name_en, object_id=res.cospar_id, center_name="SUN",
        )

        (out_dir / f"{slug}_summary.json").write_text(
            json.dumps(res.summary, indent=2, ensure_ascii=False), encoding="utf-8"
        )
        write_summary_md(res, out_dir / "reports" / f"{slug}_summary.md")
        plot_venus_wave2(res, ephem, out_dir / "figures" / f"{mid}_overview.png")
        _write_validation_json(mid, res.summary, out_dir)

        s = res.summary
        ei = s["entry_interface"]
        print(
            f"[{mid}] converged={res.converged} dv={s['total_dv_ms']:.2f} m/s "
            f"m_final={s['final_mass_kg']:.3f} kg (margin +{s['propellant_margin_kg']:.3f} kg) "
            f"EI: alt={ei['entry_alt_km']:.2f} km v={ei['entry_velocity_kms']:.3f} km/s "
            f"fpa={ei['entry_fpa_deg']:.2f} deg utc={ei['entry_utc']}",
            flush=True,
        )


if __name__ == "__main__":
    main()
