"""Run ESA/JAXA BepiColombo full-lifecycle 7D SEP + Mercury capture HPOP reconstruction."""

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

from lunar_hpop.bepicolombo_mission import run_bepicolombo_mission
from lunar_hpop.constants import AU_KM, R_MERCURY
from lunar_hpop.ephemeris import DE440Ephemeris
from lunar_hpop.forces import ForceModelConfig, HPOPForceModel
from lunar_hpop.gravity import SphericalHarmonicsGravity
from lunar_hpop.propagator import export_ccsds_oem, export_inner_planet_trajectory_csv, transform_segments_to_frame
from lunar_hpop.voyager_missions import OuterPlanetMissionResult


def plot_bepicolombo(
    res: OuterPlanetMissionResult,
    ephem: DE440Ephemeris,
    out_png: pathlib.Path,
) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.5, 6.8), facecolor="#0b1020")
    for ax in (ax1, ax2):
        ax.set_facecolor("#0d1529")
        ax.tick_params(colors="#cbd5e1")
        for sp in ax.spines.values():
            sp.set_color("#334155")

    jd_base = float(res.segments[0][0].jd_tdb[0])
    # Left panel: Heliocentric XY inner solar system
    for label, fn, period_d, col in (
        ("Mercury (0.39 AU)", ephem.mercury_heliocentric_state, 87.97, "#94a3b8"),
        ("Venus (0.72 AU)", ephem.venus_heliocentric_state, 224.70, "#fbbf24"),
        ("Earth (1.00 AU)", ephem.earth_heliocentric_state, 365.25, "#38bdf8"),
    ):
        jds = np.linspace(jd_base, jd_base + period_d, 220)
        pts = np.array([fn(float(j))[0] / AU_KM for j in jds])
        ax1.plot(pts[:, 0], pts[:, 1], "--", color=col, lw=0.95, alpha=0.6, label=label)

    ax1.scatter([0], [0], s=110, color="#fde047", zorder=10, label="Sun")

    has_sep_lbl = False
    has_coast_lbl = False
    has_ga_lbl = False
    for seg, nf in res.segments:
        if nf == "sun":
            stride = max(1, len(seg.jd_tdb) // 350)
            pts = seg.r_km[::stride] / AU_KM
            ph = seg.phase.lower()
            if "sep" in ph and "coast" not in ph:
                lbl = "SEP Thrust Arc" if not has_sep_lbl else None
                has_sep_lbl = True
                ax1.plot(pts[:, 0], pts[:, 1], color="#f43f5e", lw=1.15, alpha=0.88, label=lbl)
            elif "ga" in ph or "tcm" in ph:
                lbl = "GA / Trim" if not has_ga_lbl else None
                has_ga_lbl = True
                ax1.plot(pts[:, 0], pts[:, 1], color="#34d399", lw=1.35, alpha=0.95, label=lbl)
            else:
                lbl = "Coast" if not has_coast_lbl else None
                has_coast_lbl = True
                ax1.plot(pts[:, 0], pts[:, 1], color="#22d3ee", lw=1.05, alpha=0.85, label=lbl)

    ax1.set_aspect("equal")
    ax1.set_xlim(-1.2, 1.2)
    ax1.set_ylim(-1.2, 1.2)
    ax1.set_title("BepiColombo — Heliocentric Cruise & 9 GAs (XY, AU)", color="#f8fafc")
    ax1.set_xlabel("X (AU)", color="#cbd5e1")
    ax1.set_ylabel("Y (AU)", color="#cbd5e1")
    ax1.legend(loc="upper right", facecolor="#0f172a", edgecolor="#334155", labelcolor="#e2e8f0", fontsize=8)
    ax1.grid(True, color="#1e293b", alpha=0.5)

    # Right panel: Mercury-centered arrival & capture orbit
    theta = np.linspace(0, 2 * np.pi, 180)
    ax2.fill(R_MERCURY * np.cos(theta), R_MERCURY * np.sin(theta), color="#64748b", alpha=0.85, label="Mercury")
    merc_segs = [(s, nf) for s, nf in res.segments if nf == "mercury" and "capture" in s.phase or (nf == "mercury" and "moi" in s.phase) or (nf == "mercury" and "arr" in s.phase)]
    if not merc_segs:
        merc_segs = [(s, nf) for s, nf in res.segments if nf == "mercury"]
    max_merc_r = R_MERCURY * 10.0
    for seg, _ in merc_segs:
        ph = seg.phase.lower()
        col = "#f43f5e" if "moi" in ph or "burn" in ph else ("#38bdf8" if "capture" in ph or "orbit" in ph else "#a78bfa")
        stride = max(1, len(seg.jd_tdb) // 600)
        pts = seg.r_km[::stride]
        ax2.plot(pts[:, 0], pts[:, 1], color=col, lw=1.15, alpha=0.9, label=seg.phase)
        if "capture" in ph or "orbit" in ph or "moi" in ph:
            max_merc_r = max(max_merc_r, float(np.max(np.linalg.norm(pts[:, :2], axis=1))))

    lim2 = min(max_merc_r * 1.15, 250000.0)
    ax2.set_aspect("equal")
    ax2.set_xlim(-lim2, lim2)
    ax2.set_ylim(-lim2, lim2)
    ax2.set_title("BepiColombo — Mercury Arrival & Capture Orbit (MeCI XY, km)", color="#f8fafc")
    ax2.set_xlabel("X MeCI (km)", color="#cbd5e1")
    ax2.set_ylabel("Y MeCI (km)", color="#cbd5e1")
    handles, labels = ax2.get_legend_handles_labels()
    uniq = dict(zip(labels, handles))
    ax2.legend(uniq.values(), uniq.keys(), loc="upper right", facecolor="#0f172a", edgecolor="#334155", labelcolor="#e2e8f0", fontsize=7.5)
    ax2.grid(True, color="#1e293b", alpha=0.5)

    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(out_png, dpi=150, facecolor=fig.get_facecolor())
    plt.close(fig)


def main() -> None:
    ephem = DE440Ephemeris(ROOT / "data" / "ephemeris" / "de440s.bsp")
    eg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "earth_gravity.json")
    mg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "moon_gravity.json")

    print("\n=== [BEPICOLOMBO] Starting 7D SEP + Mercury Capture HPOP reconstruction ===", flush=True)
    res = run_bepicolombo_mission(ephem, eg, mg)
    s = res.summary
    print(
        f"[DONE] BEPICOLOMBO: C3={s['c3_km2_s2']} km2/s2, TOF={s['total_tof_days']} d, "
        f"Total dV={s['total_dv_ms']} m/s, Final Mass={s['final_mass_kg']} kg "
        f"(margin {s['propellant_margin_kg']} kg), converged={s['converged']}",
        flush=True,
    )

    fm_ref = HPOPForceModel(ephem, eg, mg, res.sc_config, ForceModelConfig(central_body="mercury"))
    traj_csv = ROOT / "outputs" / "trajectories" / "BEPICOLOMBO_full.csv"
    export_inner_planet_trajectory_csv(
        res.segments, fm_ref, traj_csv, target_body="mercury", max_points_per_phase=None,
    )
    print(f"Saved trajectory CSV -> {traj_csv}", flush=True)

    sun_segs = transform_segments_to_frame(res.segments, ephem, target_frame="sun")
    oem_path = ROOT / "outputs" / "oem" / "BEPICOLOMBO.oem"
    export_ccsds_oem(sun_segs, oem_path, res.name_en, s["cospar_id"], center_name="SUN")
    print(f"Saved CCSDS OEM -> {oem_path}", flush=True)

    png_path = ROOT / "outputs" / "figures" / "BEPICOLOMBO_overview.png"
    plot_bepicolombo(res, ephem, png_path)
    print(f"Saved overview figure -> {png_path}", flush=True)

    out_json = ROOT / "outputs" / "bepicolombo_summary.json"
    out_json.write_text(json.dumps(s, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"Saved summary JSON -> {out_json}", flush=True)

    rep_md = ROOT / "outputs" / "reports" / "bepicolombo_summary.md"
    rep_md.parent.mkdir(parents=True, exist_ok=True)
    lines = [
        f"# {res.name_cn} ({res.name_en}) 高精度轨道动力学重构摘要",
        "",
        f"- **COSPAR ID**: `{s['cospar_id']}` | **发射 UTC**: `{s['launch_utc']}` | **覆盖至**: `{s['end_utc']}`",
        f"- **发射能量 C3**: `{s['c3_km2_s2']} km²/s²` | **总仿真时长**: `{s['total_tof_days']} 天`",
        f"- **推进剂与质量**: 初始 `{s['initial_mass_kg']} kg` → 末段 `{s['final_mass_kg']} kg`（干重 `{s['dry_mass_kg']} kg`，余量 `{s['propellant_margin_kg']} kg`）",
        f"- **总 Δv**: `{s['total_dv_ms']} m/s` | **收敛**: `{s['converged']}`",
        f"- **参考轨道数据来源**: {s.get('ephemeris_source', 'ESA SPICE Service')}",
        "",
        "## 九次引力弹弓飞越 (Gravity Assists)",
        "| 飞越 | CA UTC | 最近距离 (km) | 高度 (km) | 相对速度 (km/s) |",
        "| --- | --- | ---: | ---: | ---: |",
    ]
    for k, fb in s.get("flybys", {}).items():
        lines.append(
            f"| `{k}` | {fb.get('ca_utc', '')} | {fb.get('r_min_km', '')} | "
            f"{fb.get('alt_km', '')} | {fb.get('v_rel_kms', '')} |"
        )
    lines.extend([
        "",
        "## 机动序列 (7D 变质量有限推力)",
        "| 机动 | 点火 UTC | 时长 (s) | Δv (m/s) | 耗油 (kg) |",
        "| --- | --- | ---: | ---: | ---: |",
    ])
    for m in s["maneuvers"]:
        lines.append(
            f"| {m['name']} | {m['ignition_utc']} | {m['burn_duration_s']:.1f} | "
            f"{m['dv_mag_ms']:.2f} | {m['propellant_used_kg']:.2f} |"
        )
    rep_md.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Saved summary Markdown -> {rep_md}", flush=True)


if __name__ == "__main__":
    main()
