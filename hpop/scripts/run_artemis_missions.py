"""Run Artemis I & Artemis II full-lifecycle HPOP reconstructions and export standardized outputs."""

from __future__ import annotations

import json
import pathlib
import sys
import time

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
venv_sp = ROOT / ".venv" / "Lib" / "site-packages"
if venv_sp.exists():
    sys.path.insert(1, str(venv_sp))

from lunar_hpop.artemis_missions import (
    plot_artemis_mission,
    run_artemis1_mission,
    run_artemis2_mission,
)
from lunar_hpop.ephemeris import DE440Ephemeris
from lunar_hpop.forces import ForceModelConfig, HPOPForceModel
from lunar_hpop.gravity import SphericalHarmonicsGravity
from lunar_hpop.propagator import export_ccsds_oem, export_trajectory_csv, maneuver_to_dict


def main() -> None:
    log_path = ROOT / "outputs" / "artemis_run.log"
    log_path.parent.mkdir(parents=True, exist_ok=True)
    log_file = log_path.open("w", encoding="utf-8")

    class _Tee:
        def __init__(self, *streams):
            self._streams = streams
        def write(self, data):
            for s in self._streams:
                s.write(data)
        def flush(self):
            for s in self._streams:
                s.flush()

    sys.stdout = _Tee(sys.__stdout__, log_file)
    sys.stderr = _Tee(sys.__stderr__, log_file)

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
        ("Artemis I", run_artemis1_mission),
        ("Artemis II", run_artemis2_mission),
    ]:
        print(f"\n=== Running {label} full-lifecycle HPOP reconstruction ===", flush=True)
        t_m = time.perf_counter()
        res = runner(ephem, eg, mg)
        dt_m = time.perf_counter() - t_m

        fm = HPOPForceModel(ephem, eg, mg, res.sc_config, ForceModelConfig())
        mid = res.mission_id
        csv_path = out_traj / f"{mid}_full.csv"
        oem_path = out_traj / f"{mid}_full.oem"
        fig_path = out_fig / f"{mid}_full.png"

        export_trajectory_csv(res.segments, fm, csv_path, max_points_per_phase=360)
        export_ccsds_oem(res.segments, oem_path, res.mission_id, res.object_id)
        plot_artemis_mission(res, ephem, fig_path)

        item = dict(res.summary)
        item["maneuvers"] = [maneuver_to_dict(m) for m in res.maneuvers]
        results.append(item)
        print(f"=== {label} finished in {dt_m:.1f}s | converged={res.converged} ===", flush=True)

    sum_json = ROOT / "outputs" / "artemis_summary.json"
    sum_md = ROOT / "outputs" / "artemis_summary.md"
    sum_json.write_text(json.dumps(results, indent=2, ensure_ascii=False), encoding="utf-8")

    md_lines = [
        "# Artemis I / II 全生命周期统一 HPOP 轨道重构报告",
        "",
    ]
    for item in results:
        md_lines.append(f"## {item['mission_id']} — {item['name_cn']} ({item['name_en']})")
        md_lines.append(f"- **发射 UTC**：`{item['launch_utc']}`")
        md_lines.append(f"- **总飞行时间**：`{item['total_tof_days']:.3f} d`")
        if item["mission_id"] == "ARTEMIS_1":
            md_lines.append(
                f"- **近月飞越**：OPF `{item['opf_alt_km']:.2f} km` (`{item['opf_utc']}`)，"
                f"RPF `{item['rpf_alt_km']:.2f} km` (`{item['rpf_utc']}`)"
            )
            md_lines.append(
                f"- **月球 DRO**：月心距 `{item['dro_min_r_moon_km']:,.1f}–{item['dro_max_r_moon_km']:,.1f} km`，"
                f"最大地心距 `{item['max_earth_dist_km']:,.1f} km`"
            )
        else:
            md_lines.append(
                f"- **高地球停泊轨 (HEO) 远地点**：`{item['heo_apogee_km']:,.1f} km`"
            )
            md_lines.append(
                f"- **月背自由返回飞越**：`{item['flyby_alt_km']:,.1f} km` (`{item['flyby_utc']}`)，"
                f"最大地心距 `{item['max_earth_dist_km']:,.1f} km`"
            )
        md_lines.append(
            f"- **再入界面 (EI)**：`{item['ei_utc']}`（高度 `{item['ei_alt_km']:.2f} km`，"
            f"速度 `{item['ei_speed_kms']:.3f} km/s`，航迹角 `{item['ei_fpa_deg']:.2f}°`，历元偏差 `{item['ei_epoch_offset_h']:+.2f} h`）"
        )
        md_lines.append(
            f"- **Orion 星上总 $\\Delta v$**：`{item['spacecraft_dv_ms']:.2f} m/s`（耗油 `{item['propellant_used_kg']:.2f} kg`，末质量 `{item['final_mass_kg']:.2f} kg`）"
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
    print(f"\nAll Artemis reconstructions finished in {time.perf_counter() - t0:.1f}s.", flush=True)


if __name__ == "__main__":
    main()
