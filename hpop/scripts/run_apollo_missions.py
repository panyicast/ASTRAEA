"""Run unified HPOP full-process trajectory reconstructions for all 9 Apollo crewed lunar missions."""

from __future__ import annotations

import argparse
import json
import pathlib
import time

from lunar_hpop.apollo_missions import APOLLO_SPECS, run_apollo_mission
from lunar_hpop.ephemeris import DE440Ephemeris
from lunar_hpop.gravity import SphericalHarmonicsGravity
from lunar_hpop.missions import MissionResult
from lunar_hpop.plotting import plot_mission
from lunar_hpop.propagator import export_ccsds_oem, export_trajectory_csv, maneuver_to_dict

ROOT = pathlib.Path(__file__).resolve().parents[1]
TRAJ_DIR = ROOT / "outputs" / "apollo_trajectories"
FIG_DIR = ROOT / "outputs" / "apollo_figures"
SUMMARY_JSON = ROOT / "outputs" / "apollo_summary.json"
SUMMARY_MD = ROOT / "outputs" / "apollo_summary.md"


def write_apollo_summary_md(results: list[MissionResult]) -> None:
    lines = [
        "# 阿波罗载人登月任务全过程统一 HPOP 轨道重构报告",
        "",
        "## 一、统一高精度轨道动力学模型（HPOP）与真实历史数据源",
        "- **星历源**：JPL `de440s.bsp`（地心 EME2000/ICRF 坐标系，覆盖 1849–2150 年，原生支持 1968–1972 年阿波罗历元）",
        "- **非球形引力场**：地球 EGM96 $8\\times 8$ + 月球 LP165P/GRAIL $8\\times 8$（无极点奇异 Pines 笛卡尔球谐）",
        "- **力学摄动**：地球/月球中心与球谐引力、太阳/金/火/木/土三体引力、双锥形本影/半影太阳光压、高层大气阻力（$h < 1000\\text{ km}$）、地球 1PN 广义相对论修正",
        "- **积分与有限推力**：`DOP853`（终段 `rtol=1e-10/1e-11`），7D 变质量有限推力积分（S-IVB J-2、SPS AJ10-137、Apollo 13 TRW LMDE）",
        "- **真实任务参数来源**：NASA SP-2000-4029 *Apollo by the Numbers*",
        "",
        "## 二、9 次阿波罗载人探月任务全过程重构总表",
        "",
        "| 任务 | 发射 UTC | 环月近/远月点 (km) | 再入高度 (km) | 再入速度 / 历史 (km/s) | 再入航迹角 / 历史 (°) | 总 $\\Delta v$ (m/s) | 航天器 $\\Delta v$ (m/s) | 推进剂 (kg) | 状态 |",
        "| --- | --- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    for r in results:
        s = r.summary
        status = "PASS" if r.converged else "CHECK"
        lunar_str = (
            f"飞越 {s['final_hp_moon_km']:.1f} km (PC+2)"
            if r.mission_id == "APOLLO_13"
            else f"{s['final_hp_moon_km']:.1f}×{s['final_ha_moon_km']:.1f}"
        )
        lines.append(
            f"| `{r.mission_id}` ({r.name_cn}) | `{r.launch_utc}` | {lunar_str} | "
            f"{s['ei_alt_km']:.2f} | {s['ei_speed_kms']:.3f} / {s['ei_speed_hist_kms']:.3f} | "
            f"{s['ei_fpa_deg']:.2f} / {s['ei_fpa_hist_deg']:.2f} | "
            f"{s['total_dv_ms']:.1f} | {s['spacecraft_dv_ms']:.1f} | {s['propellant_used_kg']:.1f} | **{status}** |"
        )

    lines.extend(["", "## 三、分任务机动序列与输出文件", ""])
    for r in results:
        s = r.summary
        lines.append(f"### {r.mission_id} — {r.name_cn} ({r.name_en})")
        lines.append(
            f"- **质量剖面**：TLI 初始 `{s['s4b_tli_mass_kg']:.1f} kg` → LOI 前 `{s['csm_lm_loi_mass_kg']:.1f} kg` → "
            f"TEI/PC+2 前 `{s['csm_tei_mass_kg']:.1f} kg` → 再入指令舱 `{s['cm_entry_mass_kg']:.1f} kg`"
        )
        lines.append(
            f"- **轨迹文件**：[CSV](./apollo_trajectories/{r.mission_id}_full.csv) | "
            f"[CCSDS OEM v2.0](./apollo_trajectories/{r.mission_id}_full.oem) | "
            f"[轨迹图](./apollo_figures/{r.mission_id}_full.png)"
        )
        lines.append("- **7D 有限推力点火序列**：")
        for m in r.maneuvers:
            lines.append(
                f"  - **{m.name}** | `{m.engine_name}` ($F={m.thrust_n:.0f}\\text{{ N}}, I_{{sp}}={m.isp_s:.1f}\\text{{ s}}$) | "
                f"`{m.ignition_utc}` → `{m.cutoff_utc}` (**{m.burn_duration_s:.1f} s**) | "
                f"$\\Delta v = {m.dv_mag_ms:.2f}\\text{{ m/s}}$（重力损失 `{m.gravity_loss_ms:.2f} m/s`）| "
                f"耗油 `{m.propellant_used_kg:.1f} kg`"
            )
        lines.append("")

    SUMMARY_MD.parent.mkdir(parents=True, exist_ok=True)
    SUMMARY_MD.write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description="Run Apollo crewed lunar mission HPOP reconstructions.")
    parser.add_argument("--only", type=str, default=None, help="Run a single mission (e.g., APOLLO_11)")
    args = parser.parse_args()

    ephem = DE440Ephemeris(ROOT / "data" / "ephemeris" / "de440s.bsp")
    eg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "earth_gravity.json")
    mg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "moon_gravity.json")
    TRAJ_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    specs = [s for s in APOLLO_SPECS if args.only is None or s.mission_id == args.only]
    if not specs:
        raise ValueError(f"Unknown mission_id: {args.only}")

    results: list[MissionResult] = []
    t_all = time.perf_counter()
    for spec in specs:
        t0 = time.perf_counter()
        print(f"Running {spec.mission_id} ({spec.name_en}) ...", flush=True)
        res = run_apollo_mission(spec, ephem, eg, mg)
        dt = time.perf_counter() - t0
        results.append(res)

        csv_path = TRAJ_DIR / f"{res.mission_id}_full.csv"
        oem_path = TRAJ_DIR / f"{res.mission_id}_full.oem"
        fig_path = FIG_DIR / f"{res.mission_id}_full.png"
        export_trajectory_csv(res.segments, ephem_fm_dummy := None, csv_path) if False else None
        # Note: export_trajectory_csv expects HPOPForceModel; create lightweight reference via SpacecraftConfig
        from lunar_hpop.forces import ForceModelConfig, HPOPForceModel
        fm = HPOPForceModel(ephem, eg, mg, res.sc_config, ForceModelConfig())
        export_trajectory_csv(res.segments, fm, csv_path)
        for b in res.branches:
            b_csv = TRAJ_DIR / f"{res.mission_id}__{b.branch_id}.csv"
            export_trajectory_csv(b.segments, fm, b_csv, max_points_per_phase=2500)
        export_ccsds_oem(res.segments, oem_path, res.mission_id, res.object_id)
        plot_mission(res, ephem, fig_path)

        s = res.summary
        print(
            f"  Done in {dt:.1f}s | converged={res.converged} | "
            f"EI alt={s['ei_alt_km']:.2f} km, v={s['ei_speed_kms']:.3f} km/s, FPA={s['ei_fpa_deg']:.2f} deg | "
            f"Lunar={s['final_hp_moon_km']:.1f}x{s['final_ha_moon_km']:.1f} km | "
            f"dV={s['total_dv_ms']:.1f} m/s",
            flush=True,
        )

    def _entry_for(r: MissionResult) -> dict:
        entry = dict(r.summary, maneuvers=[maneuver_to_dict(m) for m in r.maneuvers])
        if r.branches:
            entry["branches"] = [
                {
                    "branch_id": b.branch_id,
                    "name_cn": b.name_cn,
                    "name_en": b.name_en,
                    "parent_branch_id": b.parent_branch_id,
                    "split_utc": b.split_utc,
                    "summary": b.summary,
                }
                for b in r.branches
            ]
        return entry

    if args.only is None:
        SUMMARY_JSON.parent.mkdir(parents=True, exist_ok=True)
        out_list = [_entry_for(r) for r in results]
        SUMMARY_JSON.write_text(
            json.dumps(out_list, indent=2, ensure_ascii=False),
            encoding="utf-8",
        )
        write_apollo_summary_md(results)
        print(f"All {len(results)} Apollo missions finished in {time.perf_counter() - t_all:.1f}s.", flush=True)
    elif SUMMARY_JSON.exists() and results:
        existing = json.loads(SUMMARY_JSON.read_text(encoding="utf-8"))
        updated_map = {r.mission_id: _entry_for(r) for r in results}
        new_list = [updated_map.get(item.get("mission_id"), item) for item in existing]
        SUMMARY_JSON.write_text(json.dumps(new_list, indent=2, ensure_ascii=False), encoding="utf-8")
        print(f"Updated {list(updated_map.keys())} in {SUMMARY_JSON.name}.", flush=True)


if __name__ == "__main__":
    main()
