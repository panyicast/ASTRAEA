"""Run CAPSTONE full-process HPOP reconstruction (BLT + 9:2 Southern L2 NRHO)."""

from __future__ import annotations

import json
import pathlib
import sys
import time

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from lunar_hpop.capstone_mission import plot_capstone_mission, run_capstone_mission
from lunar_hpop.ephemeris import DE440Ephemeris
from lunar_hpop.forces import ForceModelConfig, HPOPForceModel
from lunar_hpop.gravity import SphericalHarmonicsGravity
from lunar_hpop.propagator import export_ccsds_oem, export_trajectory_csv, maneuver_to_dict


def main() -> None:
    t0 = time.perf_counter()
    ephem = DE440Ephemeris(ROOT / "data" / "ephemeris" / "de440s.bsp")
    eg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "earth_gravity.json")
    mg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "moon_gravity.json")

    print("Running CAPSTONE full-process HPOP reconstruction...", flush=True)
    res = run_capstone_mission(ephem, eg, mg)
    dt = time.perf_counter() - t0

    out_traj = ROOT / "outputs" / "trajectories"
    out_fig = ROOT / "outputs" / "figures"
    out_traj.mkdir(parents=True, exist_ok=True)
    out_fig.mkdir(parents=True, exist_ok=True)

    fm = HPOPForceModel(ephem, eg, mg, res.sc_config, ForceModelConfig())
    csv_path = out_traj / "CAPSTONE_full.csv"
    oem_path = out_traj / "CAPSTONE_full.oem"
    fig_path = out_fig / "CAPSTONE_full.png"
    sum_json = ROOT / "outputs" / "capstone_summary.json"
    sum_md = ROOT / "outputs" / "capstone_summary.md"

    export_trajectory_csv(res.segments, fm, csv_path, max_points_per_phase=300)
    export_ccsds_oem(res.segments, oem_path, res.mission_id, res.object_id)
    plot_capstone_mission(res, ephem, fig_path)

    out_summary = dict(res.summary)
    out_summary["maneuvers"] = [maneuver_to_dict(m) for m in res.maneuvers]
    sum_json.write_text(json.dumps(out_summary, indent=2, ensure_ascii=False), encoding="utf-8")

    s = res.summary
    md_lines = [
        "# CAPSTONE 全过程统一 HPOP 轨道重构报告",
        "",
        "## 一、关键轨道参数与任务指标",
        f"- **发射 UTC**：`{s['launch_utc']}`（Rocket Lab Electron / 新西兰马希亚半岛 LC-1B）",
        f"- **TLI 分离 UTC**：`{s['tli_utc']}`（$C_3 = {s['tli_c3_km2_s2']:.4f}\\text{{ km}}^2/\\text{{s}}^2$）",
        f"- **弱稳定边界 (BLT) 远地点**：`{s['blt_apogee_km']:,.1f} km`（`{s['blt_apogee_utc']}`）",
        f"- **转移飞行时间**：`{s['blt_tof_days']:.3f} d`",
        f"- **NRHO 入轨 (NIM) UTC**：`{s['nim_utc']}`（到达位置偏差 `{s['nim_pos_err_km']:.3f} km`）",
        f"- **9:2 南 L2 NRHO 几何**：近月点 `{s['nrho_hp_km']:.1f} km`（月球北极上方）× 远月点 `{s['nrho_ha_km']:,.1f} km`（月球南极上方），周期 `{s['nrho_period_days']:.4f} d`",
        f"- **航天器总 $\\Delta v$**：`{s['spacecraft_dv_ms']:.2f} m/s`（耗散推进剂 `{s['propellant_used_kg']:.3f} kg`，末质量 `{s['final_mass_kg']:.3f} kg`）",
        f"- **状态**：**{'PASS' if res.converged else 'CHECK'}**",
        "",
        "## 二、7D 变质量有限推力机动序列",
    ]
    for m in res.maneuvers:
        md_lines.append(
            f"- **{m.name}** | `{m.engine_name}` | `{m.ignition_utc}` → `{m.cutoff_utc}` "
            f"(**{m.burn_duration_s:.1f} s**) | $\\Delta v = {m.dv_mag_ms:.2f}\\text{{ m/s}}$ | 耗油 `{m.propellant_used_kg:.3f} kg`"
        )
    sum_md.write_text("\n".join(md_lines), encoding="utf-8")

    print(
        f"Done in {dt:.1f}s | converged={res.converged} | "
        f"BLT apogee={s['blt_apogee_km']/1e6:.3f}M km | "
        f"NRHO={s['nrho_hp_km']:.1f}x{s['nrho_ha_km']:.1f} km | "
        f"SC dV={s['spacecraft_dv_ms']:.2f} m/s | prop={s['propellant_used_kg']:.3f} kg",
        flush=True,
    )


if __name__ == "__main__":
    main()
