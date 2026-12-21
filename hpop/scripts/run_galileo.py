"""Run Galileo outer-planet HPOP reconstruction and export CSV/OEM/PNG/JSON/MD."""

from __future__ import annotations

import json
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from lunar_hpop.constants import AU_KM, R_JUPITER
from lunar_hpop.ephemeris import DE440Ephemeris
from lunar_hpop.forces import ForceModelConfig, HPOPForceModel
from lunar_hpop.galileo_mission import run_galileo_mission
from lunar_hpop.gravity import SphericalHarmonicsGravity
from lunar_hpop.propagator import export_ccsds_oem, export_outer_planet_trajectory_csv, transform_segments_to_frame
from lunar_hpop.voyager_missions import OuterPlanetMissionResult


def plot_galileo(res: OuterPlanetMissionResult, ephem: DE440Ephemeris, out_png: pathlib.Path) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.5, 6.4), facecolor="#0b1020")
    for ax in (ax1, ax2):
        ax.set_facecolor("#0d1529")
        ax.tick_params(colors="#cbd5e1")
        for sp in ax.spines.values():
            sp.set_color("#334155")

    jd_base = float(res.segments[0][0].jd_tdb[0])
    for label, fn, period_d, col in [
        ("Venus (0.72 AU)", ephem.venus_heliocentric_state, 224.7, "#fde047"),
        ("Earth (1.0 AU)", ephem.earth_heliocentric_state, 365.25, "#38bdf8"),
        ("Mars (1.52 AU)", ephem.mars_heliocentric_state, 687.0, "#f97316"),
        ("Jupiter (5.2 AU)", ephem.jupiter_heliocentric_state, 4332.6, "#f59e0b"),
    ]:
        jds = np.linspace(jd_base, jd_base + period_d, 200)
        pts = np.array([fn(float(j))[0] / AU_KM for j in jds])
        ax1.plot(pts[:, 0], pts[:, 1], "--", color=col, lw=0.9, alpha=0.55, label=label)

    ax1.scatter([0], [0], s=100, color="#fbbf24", zorder=10, label="Sun")
    for seg, nf in res.segments:
        if nf != "sun":
            continue
        stride = max(1, len(seg.jd_tdb) // 300)
        pts = seg.r_km[::stride] / AU_KM
        col = "#f43f5e" if ("burn" in seg.phase or "tcm" in seg.phase) else (
            "#22d3ee" if "jupiter_capture" in seg.phase else "#a78bfa"
        )
        ax1.plot(pts[:, 0], pts[:, 1], color=col, lw=1.4)

    ax1.set_aspect("equal")
    ax1.set_xlim(-6.0, 6.0)
    ax1.set_ylim(-6.0, 6.0)
    ax1.set_title("Galileo VEEGA Transfer to Jupiter (Heliocentric XY, AU)", color="#f8fafc")
    ax1.set_xlabel("X (AU)", color="#cbd5e1")
    ax1.set_ylabel("Y (AU)", color="#cbd5e1")
    ax1.legend(loc="upper right", facecolor="#0f172a", edgecolor="#334155", labelcolor="#e2e8f0", fontsize=8)
    ax1.grid(True, color="#1e293b", alpha=0.5)

    for seg, nf in res.segments:
        if nf != "sun" or ("jupiter_capture" not in seg.phase and "joi" not in seg.phase and "prm" not in seg.phase):
            continue
        rj = np.array([ephem.jupiter_heliocentric_state(float(j))[0] for j in seg.jd_tdb])
        rel = (seg.r_km - rj) / R_JUPITER
        col = "#f43f5e" if ("joi" in seg.phase or "prm" in seg.phase) else "#38bdf8"
        ax2.plot(rel[:, 0], rel[:, 1], color=col, lw=1.3)
    jup_circle = plt.Circle((0, 0), 1.0, color="#f59e0b", zorder=10)
    ax2.add_patch(jup_circle)
    ax2.set_aspect("equal")
    ax2.set_title("Galileo 200-Day Jupiter Capture Orbit & PRM (X-Y, R_J)", color="#f8fafc")
    ax2.set_xlabel("X_Jup (R_J)", color="#cbd5e1")
    ax2.set_ylabel("Y_Jup (R_J)", color="#cbd5e1")
    ax2.grid(True, color="#1e293b", alpha=0.5)

    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(out_png, dpi=150, facecolor=fig.get_facecolor())
    plt.close(fig)


def main() -> None:
    ephem = DE440Ephemeris(ROOT / "data" / "ephemeris" / "de440s.bsp")
    eg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "earth_gravity.json")
    mg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "moon_gravity.json")

    print("=== [GALILEO] Starting Outer-Planet HPOP reconstruction ===", flush=True)
    res = run_galileo_mission(ephem, eg, mg)
    s = res.summary
    print(
        f"[DONE] GALILEO: C3={s['c3_km2_s2']} km2/s2, JOI={s['joi_dv_ms']} m/s (T={s['joi_period_days']} d), "
        f"PRM={s['prm_dv_ms']} m/s (rp={s['prm_perijove_rj']} R_J), "
        f"Total dV={s['total_dv_ms']} m/s, Final Mass={s['final_mass_kg']} kg (margin {s['propellant_margin_kg']} kg)",
        flush=True,
    )
    for k, v in s["flybys"].items():
        print(f"       Encounter {k}: CA={v['ca_utc']}, r_min={v['r_min_km']} km ({v['r_min_radii']} R), v_rel={v['v_rel_kms']} km/s")

    fm_ref = HPOPForceModel(ephem, eg, mg, res.sc_config, ForceModelConfig(central_body="sun"))
    traj_csv = ROOT / "outputs" / "trajectories" / "GALILEO_full.csv"
    export_outer_planet_trajectory_csv(res.segments, fm_ref, traj_csv, max_points_per_phase=1800)

    sun_segs = transform_segments_to_frame(res.segments, ephem, target_frame="sun")
    oem_path = ROOT / "outputs" / "oem" / "GALILEO.oem"
    export_ccsds_oem(sun_segs, oem_path, res.name_en, s["cospar_id"], center_name="SUN")

    png_path = ROOT / "outputs" / "figures" / "GALILEO_overview.png"
    plot_galileo(res, ephem, png_path)

    out_json = ROOT / "outputs" / "galileo_summary.json"
    out_json.write_text(json.dumps(s, ensure_ascii=False, indent=2), encoding="utf-8")

    rep_md = ROOT / "outputs" / "reports" / "galileo_summary.md"
    rep_md.parent.mkdir(parents=True, exist_ok=True)
    lines = [
        "# 伽利略号 (Galileo) 外行星高精度轨道动力学重构摘要",
        "",
        f"- **COSPAR ID**: `{s['cospar_id']}` | **发射 UTC**: `{s['launch_utc']}` | **覆盖至**: `{s['end_utc']}`",
        f"- **发射能量 C3**: `{s['c3_km2_s2']} km²/s²` | **总仿真时长**: `{s['total_tof_days']} 天`",
        f"- **推进剂与质量**: 发射 `{s['initial_mass_kg']} kg`（1995-07-13 释放大气探测器 `339 kg`）→ 末段 `{s['final_mass_kg']} kg`（干重 `{s['dry_mass_kg']} kg`，余量 `{s['propellant_margin_kg']} kg`）",
        f"- **关键机动**: JOI `{s['joi_dv_ms']} m/s`（捕获周期 `{s['joi_period_days']} 天`）+ PRM `{s['prm_dv_ms']} m/s`（近木点抬升至 `{s['prm_perijove_rj']} R_J`）",
        f"- **总 Δv**: `{s['total_dv_ms']} m/s` | **收敛**: `{s['converged']}`",
        "",
        "## 机动序列",
        "| 机动 | 点火 UTC | 时长 (s) | Δv (m/s) | 耗油 (kg) |",
        "| --- | --- | ---: | ---: | ---: |",
    ]
    for m in s["maneuvers"]:
        lines.append(
            f"| {m['name']} | {m['ignition_utc']} | {m['burn_duration_s']:.1f} | "
            f"{m['dv_mag_ms']:.2f} | {m['propellant_used_kg']:.2f} |"
        )
    rep_md.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Exported: {traj_csv.name}, {oem_path.name}, {png_path.name}, {out_json.name}", flush=True)


if __name__ == "__main__":
    main()
