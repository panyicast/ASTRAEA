"""Run Chang'e-5 full-lifecycle HPOP reconstruction (Primary + Sun-Earth L1 + DRO Extended)."""

from __future__ import annotations

import json
import pathlib
import sys
import time

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from lunar_hpop.ce5_full_mission import plot_ce5_full_mission, run_ce5_full_mission
from lunar_hpop.ephemeris import DE440Ephemeris
from lunar_hpop.forces import ForceModelConfig, HPOPForceModel
from lunar_hpop.gravity import SphericalHarmonicsGravity
from lunar_hpop.propagator import export_ccsds_oem, export_trajectory_csv, maneuver_to_dict


def main() -> None:
    t0 = time.perf_counter()
    ephem = DE440Ephemeris(ROOT / "data" / "ephemeris" / "de440s.bsp")
    eg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "earth_gravity.json")
    mg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "moon_gravity.json")

    print("Running Chang'e-5 full-lifecycle HPOP reconstruction...", flush=True)
    res = run_ce5_full_mission(ephem, eg, mg)
    dt = time.perf_counter() - t0

    out_traj = ROOT / "outputs" / "trajectories"
    out_fig = ROOT / "outputs" / "figures"
    out_traj.mkdir(parents=True, exist_ok=True)
    out_fig.mkdir(parents=True, exist_ok=True)

    fm = HPOPForceModel(ephem, eg, mg, res.sc_config, ForceModelConfig())
    csv_path = out_traj / "07_CE5_full.csv"
    oem_path = out_traj / "07_CE5_full.oem"
    fig_path = out_fig / "07_CE5_full.png"

    export_trajectory_csv(res.segments, fm, csv_path)
    export_ccsds_oem(res.segments, oem_path, "07_CE5_FULL", res.object_id)
    plot_ce5_full_mission(res, ephem, fig_path)

    sum_json = ROOT / "outputs" / "ce5_full_summary.json"
    sum_md = ROOT / "outputs" / "ce5_full_summary.md"
    out_summary = dict(res.summary)
    out_summary["maneuvers"] = [maneuver_to_dict(m) for m in res.maneuvers]
    sum_json.write_text(json.dumps(out_summary, ensure_ascii=False, indent=2), encoding="utf-8")

    s = res.summary
    lines = [
        "# 嫦娥五号全任务周期统一 HPOP 轨道重构报告（主任务采样返回 + 日地 L1 + DRO 拓展）",
        "",
        "## 一、关键轨道参数与任务指标",
        f"- **发射 UTC**：`{s['launch_utc']}` → **结束 UTC**：`{s['end_utc']}`（总计 `{s['total_tof_days']:.1f} d`）",
        f"- **轨返分离节点**：`{s['returner_sep_utc']}`（地心高度 `{s['returner_sep_alt_km']:.1f} km`）",
        f"- **日地 L1 周期轨地心距**：`{s['sel1_min_r_km']:,.1f}` – `{s['sel1_max_r_km']:,.1f} km`（驻留 `135 d`）",
        f"- **地月 DRO 拓展轨月心距**：`{s['dro_min_r_moon_km']:,.1f}` – `{s['dro_max_r_moon_km']:,.1f} km`（稳定绕飞 `30 d`）",
        f"- **累计机动总 $\\Delta v$**：`{s['total_dv_ms']:.2f} m/s`（共 `{s['maneuver_count']}` 次机动）",
        f"- **状态**：**{'PASS' if s['converged'] else 'CHECK'}**",
        "",
        "## 二、7D 变质量有限推力机动序列",
    ]
    for m in res.maneuvers:
        prop_kg = max(0.0, m.mass_before_kg - m.mass_after_kg)
        lines.append(
            f"- **{m.name}** | `{m.engine_name}` | `{m.ignition_utc}` → `{m.cutoff_utc}` "
            f"(**{m.burn_duration_s:.1f} s**) | $\\Delta v = {m.dv_mag_ms:.2f}\\text{{ m/s}}$ | 耗油 `{prop_kg:.2f} kg`"
        )
    sum_md.write_text("\n".join(lines), encoding="utf-8")

    print(
        f"Done in {dt:.1f}s | converged={s['converged']} | TOF={s['total_tof_days']:.1f} d | "
        f"SEL1={s['sel1_min_r_km']/1e6:.2f}-{s['sel1_max_r_km']/1e6:.2f}M km | "
        f"DRO={s['dro_min_r_moon_km']/1e3:.1f}-{s['dro_max_r_moon_km']/1e3:.1f}k km | "
        f"Total dV={s['total_dv_ms']:.1f} m/s",
        flush=True,
    )
    ephem.close()


if __name__ == "__main__":
    main()
