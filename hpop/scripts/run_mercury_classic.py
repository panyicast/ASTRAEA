"""Run Mercury Classic & Orbiter HPOP reconstructions and export CSV/OEM/PNG/JSON/MD."""

from __future__ import annotations

import argparse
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

from lunar_hpop.constants import AU_KM, R_MERCURY
from lunar_hpop.ephemeris import DE440Ephemeris
from lunar_hpop.forces import ForceModelConfig, HPOPForceModel
from lunar_hpop.gravity import SphericalHarmonicsGravity
from lunar_hpop.mercury_classic_missions import MERCURY_CLASSIC_RUNNERS
from lunar_hpop.propagator import export_ccsds_oem, export_inner_planet_trajectory_csv, transform_segments_to_frame
from lunar_hpop.voyager_missions import OuterPlanetMissionResult


def plot_mercury_mission(res: OuterPlanetMissionResult, ephem: DE440Ephemeris, out_png: pathlib.Path) -> None:
    merc_segs = [(seg, nf) for seg, nf in res.segments if nf == "mercury"]
    if merc_segs:
        fig, (ax, ax_m) = plt.subplots(1, 2, figsize=(15.0, 7.2), facecolor="#0b1020")
    else:
        fig, ax = plt.subplots(1, 1, figsize=(8.5, 8.0), facecolor="#0b1020")
        ax_m = None

    for a in (ax, ax_m):
        if a is None:
            continue
        a.set_facecolor("#0d1529")
        a.tick_params(colors="#cbd5e1")
        for sp in a.spines.values():
            sp.set_color("#334155")
        a.grid(True, color="#1e293b", alpha=0.5)

    jd_base = float(res.segments[0][0].jd_tdb[0])
    for label, fn, period_d, col in (
        ("Mercury (0.39 AU)", ephem.mercury_heliocentric_state, 87.97, "#a8a29e"),
        ("Venus (0.72 AU)", ephem.venus_heliocentric_state, 224.70, "#f59e0b"),
        ("Earth (1.00 AU)", ephem.earth_heliocentric_state, 365.25, "#38bdf8"),
    ):
        jds = np.linspace(jd_base, jd_base + period_d, 200)
        pts = np.array([fn(float(j))[0] / AU_KM for j in jds])
        ax.plot(pts[:, 0], pts[:, 1], "--", color=col, lw=0.9, alpha=0.55, label=label)

    ax.scatter([0], [0], s=100, color="#fbbf24", zorder=10, label="Sun")
    for seg, nf in res.segments:
        if nf != "sun":
            continue
        stride = max(1, len(seg.jd_tdb) // 350)
        pts = seg.r_km[::stride] / AU_KM
        col = "#f43f5e" if "burn" in seg.phase.lower() else "#22d3ee"
        ax.plot(pts[:, 0], pts[:, 1], color=col, lw=1.25)

    ax.set_aspect("equal")
    ax.set_xlim(-1.2, 1.2)
    ax.set_ylim(-1.2, 1.2)
    ax.set_title(f"{res.name_en} ({res.mission_id}) — Heliocentric Trajectory (XY, AU)", color="#f8fafc")
    ax.set_xlabel("X (AU)", color="#cbd5e1")
    ax.set_ylabel("Y (AU)", color="#cbd5e1")
    ax.legend(loc="upper right", facecolor="#0f172a", edgecolor="#334155", labelcolor="#e2e8f0", fontsize=8)

    if ax_m is not None:
        th = np.linspace(0, 2.0 * np.pi, 200)
        ax_m.fill(R_MERCURY * np.cos(th), R_MERCURY * np.sin(th), color="#94a3b8", alpha=0.85, label="Mercury")
        for seg, nf in merc_segs:
            pts = seg.r_km
            if "burn" in seg.phase.lower():
                col = "#f43f5e"
            elif "8h" in seg.phase.lower():
                col = "#a78bfa"
            elif "12h" in seg.phase.lower():
                col = "#34d399"
            else:
                col = "#38bdf8"
            ax_m.plot(pts[:, 0], pts[:, 2], color=col, lw=1.1, alpha=0.9)
        ax_m.set_aspect("equal")
        ax_m.set_title(f"{res.name_en} — Mercury Polar Orbits (MeCI XZ, km)", color="#f8fafc")
        ax_m.set_xlabel("X_MeCI (km)", color="#cbd5e1")
        ax_m.set_ylabel("Z_MeCI (km)", color="#cbd5e1")
        ax_m.legend(loc="upper right", facecolor="#0f172a", edgecolor="#334155", labelcolor="#e2e8f0", fontsize=8)

    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(out_png, dpi=150, facecolor=fig.get_facecolor())
    plt.close(fig)


def run_one(mid: str, ephem: DE440Ephemeris, eg: SphericalHarmonicsGravity, mg: SphericalHarmonicsGravity) -> dict:
    runner = MERCURY_CLASSIC_RUNNERS[mid]
    print(f"\n=== [{mid}] Starting Mercury HPOP reconstruction ===", flush=True)
    res = runner(ephem, eg, mg)
    s = res.summary
    print(
        f"[DONE] {mid}: C3={s['c3_km2_s2']} km2/s2, TOF={s['total_tof_days']} d, "
        f"Total dV={s['total_dv_ms']} m/s, Final Mass={s['final_mass_kg']} kg "
        f"(margin {s['propellant_margin_kg']} kg), converged={s['converged']}",
        flush=True,
    )

    fm_ref = HPOPForceModel(ephem, eg, mg, res.sc_config, ForceModelConfig(central_body="mercury"))
    traj_csv = ROOT / "outputs" / "trajectories" / f"{mid}_full.csv"
    export_inner_planet_trajectory_csv(
        res.segments, fm_ref, traj_csv, target_body="mercury", max_points_per_phase=2500
    )

    # Export CCSDS OEM in unified SUN frame preserving all Earth/Sun/Mercury arcs
    sun_segs = transform_segments_to_frame(res.segments, ephem, target_frame="sun")
    oem_path = ROOT / "outputs" / "oem" / f"{mid}.oem"
    export_ccsds_oem(sun_segs, oem_path, res.name_en, s["cospar_id"], center_name="SUN")

    png_path = ROOT / "outputs" / "figures" / f"{mid}_overview.png"
    plot_mercury_mission(res, ephem, png_path)

    slug = mid.lower()
    out_json = ROOT / "outputs" / f"{slug}_summary.json"
    out_json.write_text(json.dumps(s, ensure_ascii=False, indent=2), encoding="utf-8")

    rep_md = ROOT / "outputs" / "reports" / f"{slug}_summary.md"
    rep_md.parent.mkdir(parents=True, exist_ok=True)
    lines = [
        f"# {res.name_cn} ({res.name_en}) 水星探测高精度轨道动力学重构摘要",
        "",
        f"- **COSPAR ID**: `{s['cospar_id']}` | **发射 UTC**: `{s['launch_utc']}` | **覆盖至**: `{s['end_utc']}`",
        f"- **发射能量 C3**: `{s['c3_km2_s2']} km²/s²` | **总仿真时长**: `{s['total_tof_days']} 天`",
        f"- **推进剂与质量**: 初始 `{s['initial_mass_kg']} kg` → 末段 `{s['final_mass_kg']} kg`（干重 `{s['dry_mass_kg']} kg`，余量 `{s['propellant_margin_kg']} kg`）",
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
    lines.extend([
        "",
        "## 行星借力飞越对比",
        "| 飞越 | 目标时刻 UTC | 目标高度 (km) | HPOP 时刻 UTC | HPOP 高度 (km) |",
        "| --- | --- | ---: | --- | ---: |",
    ])
    for fb in s["flybys"]:
        lines.append(
            f"| {fb['label']} | {fb['target_utc']} | {fb['target_alt_km']:.1f} | "
            f"{fb.get('ca_utc', '')} | {fb.get('alt_min_km', 0.0):.1f} |"
        )
    rep_md.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return s


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--missions", nargs="*", default=list(MERCURY_CLASSIC_RUNNERS.keys()))
    args = parser.parse_args()
    mids = [m.upper() for m in args.missions]

    ephem = DE440Ephemeris(ROOT / "data" / "ephemeris" / "de440s.bsp")
    eg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "earth_gravity.json")
    mg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "moon_gravity.json")

    for mid in mids:
        run_one(mid, ephem, eg, mg)


if __name__ == "__main__":
    main()
