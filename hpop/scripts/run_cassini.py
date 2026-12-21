"""Run Cassini-Huygens outer-planet HPOP reconstruction and export CSV/OEM/PNG/JSON/MD."""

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

from lunar_hpop.cassini_mission import run_cassini_mission
from lunar_hpop.constants import AU_KM, R_SATURN
from lunar_hpop.ephemeris import DE440Ephemeris
from lunar_hpop.forces import ForceModelConfig, HPOPForceModel
from lunar_hpop.gravity import SphericalHarmonicsGravity
from lunar_hpop.propagator import export_ccsds_oem, export_outer_planet_trajectory_csv, transform_segments_to_frame
from lunar_hpop.voyager_missions import OuterPlanetMissionResult


def plot_cassini(res: OuterPlanetMissionResult, ephem: DE440Ephemeris, out_png: pathlib.Path) -> None:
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
        ("Jupiter (5.2 AU)", ephem.jupiter_heliocentric_state, 4332.6, "#f59e0b"),
        ("Saturn (9.5 AU)", ephem.saturn_heliocentric_state, 10759.2, "#eab308"),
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
            "#22d3ee" if "saturn_capture" in seg.phase else "#a78bfa"
        )
        ax1.plot(pts[:, 0], pts[:, 1], color=col, lw=1.4)

    ax1.set_aspect("equal")
    ax1.set_xlim(-10.5, 10.5)
    ax1.set_ylim(-10.5, 10.5)
    ax1.set_title("Cassini-Huygens VVEJGA Transfer to Saturn (Heliocentric XY, AU)", color="#f8fafc")
    ax1.set_xlabel("X (AU)", color="#cbd5e1")
    ax1.set_ylabel("Y (AU)", color="#cbd5e1")
    ax1.legend(loc="upper right", facecolor="#0f172a", edgecolor="#334155", labelcolor="#e2e8f0", fontsize=8)
    ax1.grid(True, color="#1e293b", alpha=0.5)

    # Panel 2: Saturn-centric capture orbits (XY in R_S)
    for seg, nf in res.segments:
        if nf != "sun" or ("saturn_capture" not in seg.phase and "soi" not in seg.phase):
            continue
        rs = np.array([ephem.saturn_heliocentric_state(float(j))[0] for j in seg.jd_tdb])
        rel = (seg.r_km - rs) / R_SATURN
        col = "#f43f5e" if "soi" in seg.phase else "#38bdf8"
        ax2.plot(rel[:, 0], rel[:, 1], color=col, lw=1.2)
    sat_circle = plt.Circle((0, 0), 1.0, color="#eab308", zorder=10)
    ax2.add_patch(sat_circle)
    ax2.set_aspect("equal")
    ax2.set_title("Cassini 117-Day Saturn Capture Orbits (X-Y, R_S)", color="#f8fafc")
    ax2.set_xlabel("X_Sat (R_S)", color="#cbd5e1")
    ax2.set_ylabel("Y_Sat (R_S)", color="#cbd5e1")
    ax2.grid(True, color="#1e293b", alpha=0.5)

    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(out_png, dpi=150, facecolor=fig.get_facecolor())
    plt.close(fig)


def main() -> None:
    ephem = DE440Ephemeris(ROOT / "data" / "ephemeris" / "de440s.bsp")
    eg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "earth_gravity.json")
    mg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "moon_gravity.json")

    print("=== [CASSINI] Starting Outer-Planet HPOP reconstruction ===", flush=True)
    res = run_cassini_mission(ephem, eg, mg)
    s = res.summary
    print(
        f"[DONE] CASSINI: C3={s['c3_km2_s2']} km2/s2, DSM={s['dsm_dv_ms']} m/s, "
        f"SOI={s['soi_dv_ms']} m/s (T={s['soi_period_days']} d, i={s['soi_inclination_deg']} deg), "
        f"Total dV={s['total_dv_ms']} m/s, Final Mass={s['final_mass_kg']} kg (margin {s['propellant_margin_kg']} kg)",
        flush=True,
    )
    for k, v in s["flybys"].items():
        print(f"       Encounter {k}: CA={v['ca_utc']}, r_min={v['r_min_km']} km ({v['r_min_radii']} R), v_rel={v['v_rel_kms']} km/s")

    fm_ref = HPOPForceModel(ephem, eg, mg, res.sc_config, ForceModelConfig(central_body="sun"))
    traj_csv = ROOT / "outputs" / "trajectories" / "CASSINI_full.csv"
    export_outer_planet_trajectory_csv(res.segments, fm_ref, traj_csv, max_points_per_phase=1800)

    sun_segs = transform_segments_to_frame(res.segments, ephem, target_frame="sun")
    oem_path = ROOT / "outputs" / "oem" / "CASSINI.oem"
    export_ccsds_oem(sun_segs, oem_path, res.name_en, s["cospar_id"], center_name="SUN")

    png_path = ROOT / "outputs" / "figures" / "CASSINI_overview.png"
    plot_cassini(res, ephem, png_path)

    out_json = ROOT / "outputs" / "cassini_summary.json"
    out_json.write_text(json.dumps(s, ensure_ascii=False, indent=2), encoding="utf-8")

    rep_md = ROOT / "outputs" / "reports" / "cassini_summary.md"
    rep_md.parent.mkdir(parents=True, exist_ok=True)
    lines = [
        "# 卡西尼-惠更斯号 (Cassini-Huygens) 外行星高精度轨道动力学重构摘要",
        "",
        f"- **COSPAR ID**: `{s['cospar_id']}` | **发射 UTC**: `{s['launch_utc']}` | **覆盖至**: `{s['end_utc']}`",
        f"- **发射能量 C3**: `{s['c3_km2_s2']} km²/s²` | **总仿真时长**: `{s['total_tof_days']} 天`",
        f"- **推进剂与质量**: 初始 `{s['initial_mass_kg']} kg` → 末段 `{s['final_mass_kg']} kg`（干重 `{s['dry_mass_kg']} kg`，余量 `{s['propellant_margin_kg']} kg`）",
        f"- **关键机动**: Aphelion DSM `{s['dsm_dv_ms']} m/s` + SOI `{s['soi_dv_ms']} m/s` → 捕获周期 `{s['soi_period_days']} 天`，倾角 `{s['soi_inclination_deg']}°`",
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
