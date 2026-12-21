"""Run Pioneer 10 & Pioneer 11 outer-planet HPOP reconstructions and export CSV/OEM/PNG/JSON/MD."""

from __future__ import annotations

import argparse
import json
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))
if str(ROOT / "scripts") not in sys.path:
    sys.path.insert(0, str(ROOT / "scripts"))

from lunar_hpop.ephemeris import DE440Ephemeris
from lunar_hpop.forces import ForceModelConfig, HPOPForceModel
from lunar_hpop.gravity import SphericalHarmonicsGravity
from lunar_hpop.pioneer_missions import PIONEER_MISSION_RUNNERS
from lunar_hpop.propagator import export_ccsds_oem, export_outer_planet_trajectory_csv, transform_segments_to_frame
from run_voyager_missions import plot_voyager_mission


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--missions", nargs="*", default=["PIONEER_10", "PIONEER_11"])
    args = parser.parse_args()

    ephem = DE440Ephemeris(ROOT / "data" / "ephemeris" / "de440s.bsp")
    eg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "earth_gravity.json")
    mg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "moon_gravity.json")

    summaries: dict[str, dict] = {}
    for mid in args.missions:
        print(f"=== [{mid}] Starting Outer-Planet HPOP reconstruction ===", flush=True)
        res = PIONEER_MISSION_RUNNERS[mid](ephem, eg, mg)
        s = res.summary
        print(
            f"[DONE] {mid}: C3={s['c3_km2_s2']} km2/s2, Total dV={s['total_dv_ms']} m/s, "
            f"Final Mass={s['final_mass_kg']} kg (margin {s['propellant_margin_kg']} kg), "
            f"2026 Dist={s['final_dist_au']} AU ({s['final_speed_kms']} km/s), End Err={s['endpoint_err_km']} km",
            flush=True,
        )
        for p_name, p_info in s["flybys"].items():
            print(
                f"       Flyby {p_name.title()}: CA={p_info['ca_utc']}, "
                f"r_min={p_info['r_min_km']} km ({p_info['r_min_radii']} R), v_rel={p_info['v_rel_kms']} km/s"
            )

        fm_ref = HPOPForceModel(ephem, eg, mg, res.sc_config, ForceModelConfig(central_body="sun"))
        traj_csv = ROOT / "outputs" / "trajectories" / f"{mid}_full.csv"
        export_outer_planet_trajectory_csv(res.segments, fm_ref, traj_csv, max_points_per_phase=1800)

        sun_segs = transform_segments_to_frame(res.segments, ephem, target_frame="sun")
        oem_path = ROOT / "outputs" / "oem" / f"{mid}.oem"
        export_ccsds_oem(sun_segs, oem_path, res.name_en, s["cospar_id"], center_name="SUN")

        png_path = ROOT / "outputs" / "figures" / f"{mid}_overview.png"
        plot_voyager_mission(res, ephem, png_path)
        summaries[mid] = s

    out_json = ROOT / "outputs" / "pioneer_summary.json"
    out_json.write_text(json.dumps(summaries, indent=2, ensure_ascii=False), encoding="utf-8")

    md_lines = ["# Pioneer 10 & Pioneer 11 HPOP Reconstruction Summary\n"]
    for mid, s in summaries.items():
        md_lines.append(f"## {s['name_en']} ({s['name_cn']}, {s['cospar_id']})\n")
        md_lines.append(f"- Launch: `{s['launch_utc']}` → End: `{s['end_utc']}`")
        md_lines.append(f"- Earth Departure $C_3$: `{s['c3_km2_s2']} km²/s²`")
        md_lines.append(f"- Total TCM $\\Delta v$: `{s['total_dv_ms']} m/s`, Final Mass: `{s['final_mass_kg']} kg` (Dry: `{s['dry_mass_kg']} kg`)")
        md_lines.append(f"- 2026 Heliocentric Distance: `{s['final_dist_au']} AU` at `{s['final_speed_kms']} km/s` (Horizons endpoint err: `{s['endpoint_err_km']} km`)")
        for p_name, p_info in s["flybys"].items():
            md_lines.append(f"- **{p_name.title()} Flyby**: `{p_info['ca_utc']}`, `r_min = {p_info['r_min_km']} km` (`{p_info['r_min_radii']} R`), `v_rel = {p_info['v_rel_kms']} km/s`")
        md_lines.append("")
    out_md = ROOT / "outputs" / "reports" / "pioneer_summary.md"
    out_md.parent.mkdir(parents=True, exist_ok=True)
    out_md.write_text("\n".join(md_lines), encoding="utf-8")
    print(f"Wrote {out_json} and {out_md}")
    ephem.close()


if __name__ == "__main__":
    main()
