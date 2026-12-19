"""Run LRO & LCROSS full-lifecycle HPOP reconstructions and export standardized outputs."""

from __future__ import annotations

import argparse
import json
import pathlib
import sys
import time

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from lunar_hpop.ephemeris import DE440Ephemeris
from lunar_hpop.forces import ForceModelConfig, HPOPForceModel
from lunar_hpop.gravity import SphericalHarmonicsGravity
from lunar_hpop.lro_lcross_missions import (
    plot_lro_lcross_mission,
    run_lcross_mission,
    run_lro_mission,
)
from lunar_hpop.propagator import export_ccsds_oem, export_trajectory_csv, maneuver_to_dict


def main() -> None:
    parser = argparse.ArgumentParser(description="Run LRO & LCROSS full-lifecycle HPOP reconstructions.")
    parser.add_argument("--only", type=str, default=None, help="Comma-separated mission_ids to run (e.g., LRO)")
    args = parser.parse_args()
    only_tokens = {tok.strip().upper() for tok in args.only.split(",") if tok.strip()} if args.only else set()

    t0 = time.perf_counter()
    ephem = DE440Ephemeris(ROOT / "data" / "ephemeris" / "de440s.bsp")
    eg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "earth_gravity.json")
    mg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "moon_gravity.json")

    out_traj = ROOT / "outputs" / "trajectories"
    out_fig = ROOT / "outputs" / "figures"
    out_traj.mkdir(parents=True, exist_ok=True)
    out_fig.mkdir(parents=True, exist_ok=True)

    results = []
    for label, runner in [
        ("LRO", run_lro_mission),
        ("LCROSS", run_lcross_mission),
    ]:
        if only_tokens and label.upper() not in only_tokens:
            continue
        print(f"\n=== Running {label} full-lifecycle HPOP reconstruction ===", flush=True)
        t_m = time.perf_counter()
        res = runner(ephem, eg, mg)
        dt_m = time.perf_counter() - t_m

        fm = HPOPForceModel(ephem, eg, mg, res.sc_config, ForceModelConfig(earth_degree=8, moon_degree=8))
        mid = res.mission_id
        csv_path = out_traj / f"{mid}_full.csv"
        oem_path = out_traj / f"{mid}_full.oem"
        fig_path = out_fig / f"{mid}_full.png"

        export_trajectory_csv(res.segments, fm, csv_path, max_points_per_phase=1200)
        export_ccsds_oem(res.segments, oem_path, res.mission_id, res.object_id)
        plot_lro_lcross_mission(res, ephem, fig_path)

        # Export any companion spacecraft branches (e.g., LCROSS Centaur Impactor)
        for br in res.branches:
            fm_br = HPOPForceModel(ephem, eg, mg, br.sc_config, ForceModelConfig(earth_degree=8, moon_degree=8))
            br_csv = out_traj / f"{mid}__{br.branch_id}.csv"
            export_trajectory_csv(br.segments, fm_br, br_csv, max_points_per_phase=240)

        item = dict(res.summary)
        item["maneuvers"] = [maneuver_to_dict(m) for m in res.maneuvers]
        results.append(item)
        print(f"=== {label} finished in {dt_m:.1f}s | converged={res.converged} ===", flush=True)
        print(json.dumps(res.summary, indent=2, ensure_ascii=False), flush=True)

    sum_json = ROOT / "outputs" / "lro_lcross_summary.json"
    sum_md = ROOT / "outputs" / "lro_lcross_summary.md"
    if only_tokens and sum_json.exists():
        existing = json.loads(sum_json.read_text(encoding="utf-8"))
        by_id = {e["mission_id"]: e for e in results}
        merged = [by_id.get(item["mission_id"], item) for item in existing]
        existing_ids = {item["mission_id"] for item in existing}
        for e in results:
            if e["mission_id"] not in existing_ids:
                merged.append(e)
        results = merged
    sum_json.write_text(json.dumps(results, indent=2, ensure_ascii=False), encoding="utf-8")

    md_lines = [
        "# LRO & LCROSS 全生命周期统一 HPOP 轨道重构报告",
        "",
    ]
    for item in results:
        md_lines.append(f"## {item['mission_id']} — {item['name_cn']} ({item['name_en']})")
        md_lines.append(f"- **发射 UTC**：`{item['launch_utc']}`")
        md_lines.append(f"- **仿真总飞行时间**：`{item['total_tof_days']:.3f} d`")
        if item["mission_id"] == "LRO":
            md_lines.append(
                f"- **近月捕获 LOI-1**：`{item['loi1_utc']}`（有限推力点火 `{item['loi1_burn_s']:.1f} s`）"
            )
            md_lines.append(
                f"- **准冻结调试轨**：`{item['comm_hp_km']:.1f} × {item['comm_ha_km']:.1f} km`（倾角 `{item['comm_inc_deg']:.2f}°`）"
            )
            md_lines.append(
                f"- **极轨科学测绘轨**：`{item['map_hp_km']:.1f} × {item['map_ha_km']:.1f} km`（倾角 `{item['map_inc_deg']:.2f}°`，周期 `{item['map_period_min']:.1f} min`）"
            )
        else:
            md_lines.append(
                f"- **月球借力飞越**：`{item['swingby_utc']}`（近月高度 `{item['swingby_alt_km']:.1f} km`）→ 进入高倾角 LGALRO（倾角 `{item['lgalro_inc_deg']:.2f}°`，周期 `{item['lgalro_period_days']:.2f} d`，最大地心距 `{item['max_earth_dist_km']:,.1f} km`）"
            )
            md_lines.append(
                f"- **凯布斯南极撞击**：半人马座末级 `{item['centaur_impact_utc']}`（高度 `{item['centaur_impact_alt_km']:.2f} km`，纬度 `{item['centaur_impact_lat_deg']:.2f}°`，速度 `{item['centaur_impact_speed_kms']:.3f} km/s`）；牧羊犬号 `{item['ssc_impact_utc']}`（滞后 `{item['impact_lag_min']:.2f} min`，纬度 `{item['ssc_impact_lat_deg']:.2f}°`）"
            )
        md_lines.append(
            f"- **星上总 $\\Delta v$**：`{item['spacecraft_dv_ms']:.2f} m/s`（耗油 `{item['propellant_used_kg']:.2f} kg`，末质量 `{item['final_mass_kg']:.2f} kg` / 干重 `{item['dry_mass_kg']:.1f} kg`）"
        )
        md_lines.append(f"- **状态**：**{'PASS' if item['converged'] else 'CHECK'}**")
        md_lines.append("")
        md_lines.append("### 7D 变质量有限推力机动序列")
        for m in item["maneuvers"]:
            md_lines.append(
                f"- **{m['name']}** | `{m['engine_name']}` | `{m['ignition_utc']}` → `{m['cutoff_utc']}` "
                f"(**{m['burn_duration_s']:.1f} s**) | $\\Delta v = {m['dv_mag_ms']:.2f}\\text{{ m/s}}$ | 耗油 `{m['propellant_used_kg']:.2f} kg`"
            )
        md_lines.append("")

    sum_md.write_text("\n".join(md_lines), encoding="utf-8")
    print(f"\nAll LRO/LCROSS reconstructions finished in {time.perf_counter() - t0:.1f}s.", flush=True)


if __name__ == "__main__":
    main()
