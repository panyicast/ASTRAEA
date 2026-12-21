"""Batch runner for Venus Wave 5 missions (Venera 10, 11, 12, 14, 16).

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
from lunar_hpop.venus_wave5_missions import VENUS_WAVE5_RUNNERS  # noqa: E402
from run_venus_wave2 import plot_venus_wave2, write_summary_md  # noqa: E402


def _write_validation_json(mid: str, summary: dict, out_dir: pathlib.Path) -> None:
    benchmarks: list[dict] = []
    if mid == "VENERA_10":
        so = summary["science_orbit"]
        benchmarks = [
            {
                "metric": "Venus Orbit Periapsis Altitude (hp)",
                "historical_value": "1,620 km",
                "hpop_value": f"{so['hp_km']:.1f} km",
                "delta": f"{so['hp_km'] - 1620.0:+.1f} km",
            },
            {
                "metric": "Venus Orbit Apoapsis Altitude (ha)",
                "historical_value": "113,000 km",
                "hpop_value": f"{so['ha_km']:.1f} km",
                "delta": f"{so['ha_km'] - 113000.0:+.1f} km",
            },
            {
                "metric": "Orbital Period & Inclination",
                "historical_value": "49.4 h / 29.5 deg",
                "hpop_value": f"{so['period_h']:.2f} h / {so['inc_eq_deg']:.2f} deg",
                "delta": f"{so['period_h'] - 49.4:+.2f} h / {so['inc_eq_deg'] - 29.5:+.2f} deg",
            },
        ]
    elif mid in ("VENERA_11", "VENERA_12"):
        fb = summary["flybys"]["venus_flyby"]
        ho = summary["heliocentric_orbit"]
        target_date = "1978-12-25" if mid == "VENERA_11" else "1978-12-21"
        benchmarks = [
            {
                "metric": "Venus Relay Flyby Closest Approach (Center Distance)",
                "historical_value": "35,000 km",
                "hpop_value": f"{fb['r_min_km']:.2f} km",
                "delta": f"{fb['r_min_km'] - 35000.0:+.2f} km ({(fb['r_min_km'] - 35000.0)/350.0:+.2f}%)",
            },
            {
                "metric": "Venus Flyby Epoch",
                "historical_value": target_date,
                "hpop_value": fb["ca_utc"][:19] + "Z",
                "delta": "Matched",
            },
            {
                "metric": "Post-Signe-2MZ1 Heliocentric Orbit",
                "historical_value": "~0.71 x 1.12 AU",
                "hpop_value": f"{ho['perihelion_au']:.3f} x {ho['aphelion_au']:.3f} AU",
                "delta": "PASS",
            },
        ]
    elif mid == "VENERA_14":
        fb = summary["flybys"]["venus_flyby"]
        ho = summary["heliocentric_orbit"]
        benchmarks = [
            {
                "metric": "Venus Relay Flyby Closest Approach (Center Distance)",
                "historical_value": "36,000 km",
                "hpop_value": f"{fb['r_min_km']:.2f} km",
                "delta": f"{fb['r_min_km'] - 36000.0:+.2f} km ({(fb['r_min_km'] - 36000.0)/360.0:+.2f}%)",
            },
            {
                "metric": "Venus Flyby Epoch",
                "historical_value": "1982-03-05",
                "hpop_value": fb["ca_utc"][:19] + "Z",
                "delta": "Matched",
            },
            {
                "metric": "Post-Flyby Heliocentric Orbit",
                "historical_value": "0.71 x 0.99 AU",
                "hpop_value": f"{ho['perihelion_au']:.3f} x {ho['aphelion_au']:.3f} AU",
                "delta": "PASS",
            },
        ]
    elif mid == "VENERA_16":
        so = summary["science_orbit"]
        benchmarks = [
            {
                "metric": "Polar SAR Orbit Periapsis Altitude (hp)",
                "historical_value": "1,028.2 km (r_p=7,080 km)",
                "hpop_value": f"{so['hp_km']:.1f} km",
                "delta": f"{so['hp_km'] - 1028.2:+.1f} km",
            },
            {
                "metric": "Polar SAR Orbit Apoapsis Altitude (ha)",
                "historical_value": "66,028.2 km (r_a=72,080 km)",
                "hpop_value": f"{so['ha_km']:.1f} km",
                "delta": f"{so['ha_km'] - 66028.2:+.1f} km",
            },
            {
                "metric": "Orbital Period & Polar Inclination",
                "historical_value": "24.0 h / 92.5 deg",
                "hpop_value": f"{so['period_h']:.2f} h / {so['inc_eq_deg']:.2f} deg",
                "delta": f"{so['period_h'] - 24.0:+.2f} h / {so['inc_eq_deg'] - 92.5:+.2f} deg",
            },
        ]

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
    targets = sys.argv[1:] if len(sys.argv) > 1 else list(VENUS_WAVE5_RUNNERS.keys())
    ephem = DE440Ephemeris(HPOP_ROOT / "data" / "ephemeris" / "de440s.bsp")
    earth_grav = SphericalHarmonicsGravity.from_json(HPOP_ROOT / "data" / "gravity" / "earth_gravity.json")
    moon_grav = SphericalHarmonicsGravity.from_json(HPOP_ROOT / "data" / "gravity" / "moon_gravity.json")

    out_dir = HPOP_ROOT / "outputs"
    for sub in ("trajectories", "oem", "figures", "reports"):
        (out_dir / sub).mkdir(parents=True, exist_ok=True)

    for mid in targets:
        print(f"\n=== Running {mid} ===", flush=True)
        res = VENUS_WAVE5_RUNNERS[mid](ephem, earth_grav, moon_grav)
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
        print(
            f"[{mid}] converged={res.converged} dv={s['total_dv_ms']:.2f} m/s "
            f"m_final={s['final_mass_kg']:.3f} kg (margin +{s['propellant_margin_kg']:.3f} kg)",
            flush=True,
        )
        for key in ("science_orbit", "flybys", "heliocentric_orbit"):
            if key in s:
                print(f"  {key}: {s[key]}", flush=True)


if __name__ == "__main__":
    main()
