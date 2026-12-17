"""Run unified HPOP transfer orbit reproductions for all 10 launched Chinese lunar missions."""

from __future__ import annotations

import argparse
import json
import pathlib
import time

from lunar_hpop.ephemeris import DE440Ephemeris
from lunar_hpop.gravity import SphericalHarmonicsGravity
from lunar_hpop.missions import ALL_MISSION_RUNNERS, MissionResult
from lunar_hpop.plotting import plot_mission, plot_overview
from lunar_hpop.propagator import export_ccsds_oem, export_trajectory_csv

ROOT = pathlib.Path(__file__).resolve().parents[1]
TRAJ_DIR = ROOT / "outputs" / "trajectories"
FIG_DIR = ROOT / "outputs" / "figures"
SUMMARY_JSON = ROOT / "outputs" / "mission_summary.json"
SUMMARY_MD = ROOT / "outputs" / "mission_summary.md"


def write_summary_md(results: list[MissionResult]) -> None:
    lines = [
        "# 中国已发射探月航天器统一 HPOP 转移轨道复现报告",
        "",
        "## 一、统一高精度轨道动力学模型（HPOP）配置",
        "- **星历源**：JPL `de440s.bsp`（地心 EME2000/ICRF 坐标系，包含地球 399、月球 301、太阳 10、金星、火星、木星、土星）",
        "- **非球形引力场**：地球 EGM96 $8\\times 8$ + 月球 LP165P/GRAIL $8\\times 8$（无极点奇异 Pines 笛卡尔球谐算法）",
        "- **力学摄动**：地球中心引力及球谐 + 月球中心/非球形/间接项 + 太阳/四大行星三体引力 + 太阳光压（地球/月球双锥形本影/半影）+ 地球高层大气阻力（分段指数模型，$h < 1000\\text{ km}$）+ 地球 1PN 广义相对论修正",
        "- **数值积分器**：`scipy.integrate.solve_ivp` 自适应 8 阶 Dormand-Prince (`DOP853`, 终段输出精度 `rtol=1e-11, atol=1e-11`)，脉冲机动按齐奥尔科夫斯基公式实时更新质量",
        "",
        "## 二、10 次任务转移与工作轨道复现总表",
        "",
        "| 任务编号 | 航天器 | 初始/干重 (kg) | 主发动机 / $I_{sp}$ | 消耗推进剂 (kg) | 航天器 $\\Delta v$ (m/s) | 关键事件时刻（历史 vs 复现） | 关键入轨/目标参数 | 状态 |",
        "| --- | --- | :---: | --- | :---: | :---: | --- | --- | :---: |",
    ]

    for r in results:
        s = r.summary
        status = "PASS" if r.converged else "CHECK"
        if r.mission_id == "04_CE5T1":
            time_str = f"发射 `{r.launch_utc}` → 返回 `{s['earth_return_utc']}` (偏差 {s['return_epoch_offset_h']:+.2f} h)"
            key_str = (
                f"飞越近月点 {s['lunar_flyby_alt_km']} km, "
                f"再入近地点 {s['earth_return_perigee_alt_km']} km, TOF={s['total_tof_days']} d"
            )
        elif r.mission_id == "05_Queqiao":
            time_str = f"发射 `{r.launch_utc}` → 借力 `{s['lunar_swingby_utc']}` → HOI `{s['hoi_utc']}`"
            key_str = (
                f"近月借力 {s['swingby_perilune_alt_km']} km ({s['swingby_burn_s']}s), "
                f"L2 Halo $A_z$={s['halo_az_max_km']} km, $x/d_{{EM}} \\in$ {s['halo_x_ratio_range']}"
            )
        elif r.mission_id == "08_DRO_AB":
            time_str = f"发射 `{r.launch_utc}` → RB1 偏差 {s['rb1_epoch_offset_h']:+.2f} h → 入DRO `{s['dro_insertion_utc']}`"
            key_str = (
                f"初始异常 {s['initial_stranded_orbit_km']} km, "
                f"DRO 距月 {s['dro_moon_dist_range_km']} km (28 d)"
            )
        else:
            time_str = f"TLI `{s['tli_epoch_utc']}` → LOI-1 `{s['lunar_arrival_utc']}` (偏差 {s['loi1_epoch_offset_h']:+.2f} h)"
            key_str = (
                f"环月 {s['final_hp_moon_km']}×{s['final_ha_moon_km']} km, "
                f"$i_M$={s['final_inc_moon_deg']}°, $e$={s['final_e_moon']}, $T$={s['final_period_h']} h"
            )
        lines.append(
            f"| `{r.mission_id}` | {r.name_cn} | {s['initial_mass_kg']:.0f}/{s['dry_mass_kg']:.0f} | "
            f"{s['engine_name']} ({s['isp_s']:.0f} s) | {s['propellant_used_kg']:.1f} | "
            f"{s['spacecraft_dv_ms']:.1f} | {time_str} | {key_str} | **{status}** |"
        )

    lines.extend(["", "## 三、分任务有限推力点火策略与输出文件", ""])
    for r in results:
        lines.append(f"### {r.mission_id} — {r.name_cn} ({r.name_en})")
        lines.append(
            f"- **航天器参数**：初始质量 `{r.sc_config.mass_kg:.1f} kg`，干重 `{r.sc_config.dry_mass_kg:.1f} kg`，"
            f"主发动机 `{r.sc_config.engine_name}`（$F = {r.sc_config.main_thrust_n:.0f}\\text{{ N}}$，$I_{{sp}} = {r.sc_config.isp_s:.0f}\\text{{ s}}$）"
        )
        lines.append(
            f"- **轨迹文件**：[CSV](./trajectories/{r.mission_id}_transfer.csv) | "
            f"[CCSDS OEM v2.0](./trajectories/{r.mission_id}_transfer.oem) | "
            f"[轨迹图](./figures/{r.mission_id}_transfer.png)"
        )
        lines.append("- **实际点火序列（7D 变质量有限推力积分）**：")
        for m in r.maneuvers:
            if m.thrust_n > 0:
                lines.append(
                    f"  - **{m.name}** | 发动机: `{m.engine_name}` ($F={m.thrust_n:.0f}\\text{{ N}}, I_{{sp}}={m.isp_s:.0f}\\text{{ s}}$) | "
                    f"姿态律: `{m.attitude_law}` | 点火 `{m.ignition_utc}` → 关机 `{m.cutoff_utc}` "
                    f"（时长 **{m.burn_duration_s:.1f} s / {m.burn_duration_s/60.0:.2f} min**）| "
                    f"$\\Delta v = {m.dv_mag_ms:.2f}\\text{{ m/s}}$（重力损失 `{m.gravity_loss_ms:.2f} m/s`）| "
                    f"耗油 `{m.propellant_used_kg:.2f} kg`（`{m.mass_before_kg:.1f}` → `{m.mass_after_kg:.1f} kg`）"
                )
            else:
                lines.append(
                    f"  - **{m.name}** | `{m.epoch_utc}` | 运载入轨分离 $\\Delta v = {m.dv_mag_ms:.2f}\\text{{ m/s}}$"
                )
        lines.append("")

    SUMMARY_MD.parent.mkdir(parents=True, exist_ok=True)
    SUMMARY_MD.write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description="Run unified HPOP lunar transfer reproductions.")
    parser.add_argument("--only", type=str, default=None, help="Comma-separated mission_ids to run (e.g., 06_CE4,03_CE3)")
    args = parser.parse_args()
    only_tokens = [tok.strip().lower() for tok in args.only.split(",") if tok.strip()] if args.only else []

    ephem = DE440Ephemeris(ROOT / "data" / "ephemeris" / "de440s.bsp")
    eg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "earth_gravity.json")
    mg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "moon_gravity.json")
    TRAJ_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    results: list[MissionResult] = []
    summaries = []
    t_all = time.perf_counter()

    try:
        for runner in ALL_MISSION_RUNNERS:
            if only_tokens:
                key_map = {
                    "run_ce1": "01_ce1",
                    "run_ce2": "02_ce2",
                    "run_ce3": "03_ce3",
                    "run_ce5t1": "04_ce5t1",
                    "run_queqiao": "05_queqiao",
                    "run_ce4": "06_ce4",
                    "run_ce5": "07_ce5",
                    "run_dro_ab": "08_dro_ab",
                    "run_queqiao2": "09_queqiao2",
                    "run_ce6": "10_ce6",
                }
                rid = key_map.get(runner.__name__, "")
                if not any(tok == rid or tok in runner.__name__.lower() for tok in only_tokens):
                    continue
            print(f"-> Starting {runner.__name__} ...", flush=True)
            t0 = time.perf_counter()
            res = runner(ephem, eg, mg)
            dt = time.perf_counter() - t0
            results.append(res)
            entry = {
                **res.summary,
                "maneuvers": [
                    {
                        "name": m.name,
                        "epoch_utc": m.epoch_utc,
                        "ignition_utc": m.ignition_utc,
                        "cutoff_utc": m.cutoff_utc,
                        "burn_duration_s": round(m.burn_duration_s, 2),
                        "engine_name": m.engine_name,
                        "thrust_n": m.thrust_n,
                        "isp_s": m.isp_s,
                        "attitude_law": m.attitude_law,
                        "dv_mag_ms": round(m.dv_mag_ms, 3),
                        "gravity_loss_ms": round(m.gravity_loss_ms, 3),
                        "propellant_used_kg": round(m.propellant_used_kg, 3),
                        "mass_after_kg": round(m.mass_after_kg, 2),
                    }
                    for m in res.maneuvers
                ],
            }
            if res.data_cutoff_note:
                entry["data_cutoff_note"] = res.data_cutoff_note
            if res.branches:
                entry["branches"] = [
                    {
                        "branch_id": b.branch_id,
                        "name_cn": b.name_cn,
                        "name_en": b.name_en,
                        "parent_branch_id": b.parent_branch_id,
                        "split_utc": b.split_utc,
                        "summary": b.summary,
                    }
                    for b in res.branches
                ]
            summaries.append(entry)
            csv_path = TRAJ_DIR / f"{res.mission_id}_transfer.csv"
            oem_path = TRAJ_DIR / f"{res.mission_id}_transfer.oem"
            fig_path = FIG_DIR / f"{res.mission_id}_transfer.png"
            class _FmProxy:
                def __init__(self, e):
                    self.ephem = e
            export_trajectory_csv(res.segments, _FmProxy(ephem), csv_path, max_points_per_phase=2500)
            for b in res.branches:
                b_csv = TRAJ_DIR / f"{res.mission_id}__{b.branch_id}.csv"
                export_trajectory_csv(b.segments, _FmProxy(ephem), b_csv, max_points_per_phase=2500)
            export_ccsds_oem(res.segments, oem_path, res.name_en, res.object_id)
            plot_mission(res, ephem, fig_path)
            print(
                f"[{'PASS' if res.converged else 'WARN'}] {res.mission_id} ({dt:.1f}s) | "
                f"dv={res.summary['total_dv_ms']:.1f} m/s | {res.summary}",
                flush=True,
            )

        if not only_tokens:
            plot_overview(results, ephem, FIG_DIR / "00_all_10_missions_overview.png")
            SUMMARY_JSON.write_text(json.dumps(summaries, ensure_ascii=False, indent=2), encoding="utf-8")
            write_summary_md(results)
        elif SUMMARY_JSON.exists():
            existing = json.loads(SUMMARY_JSON.read_text(encoding="utf-8"))
            by_id = {e["mission_id"]: e for e in summaries}
            merged = [by_id.get(item["mission_id"], item) for item in existing]
            existing_ids = {item["mission_id"] for item in existing}
            for e in summaries:
                if e["mission_id"] not in existing_ids:
                    merged.append(e)
            SUMMARY_JSON.write_text(json.dumps(merged, ensure_ascii=False, indent=2), encoding="utf-8")
        n_ok = sum(1 for r in results if r.converged)
        print(f"\nCompleted {len(results)} missions in {time.perf_counter() - t_all:.1f}s. Converged: {n_ok}/{len(results)}")
    finally:
        ephem.close()


if __name__ == "__main__":
    main()
