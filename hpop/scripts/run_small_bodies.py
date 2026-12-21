"""Run flagship Small-Body HPOP reconstructions and export CSV/OEM/PNG/JSON/MD."""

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

from lunar_hpop.constants import AU_KM
from lunar_hpop.ephemeris import DE440Ephemeris
from lunar_hpop.forces import ForceModelConfig, HPOPForceModel
from lunar_hpop.gravity import SphericalHarmonicsGravity
from lunar_hpop.propagator import export_ccsds_oem, export_outer_planet_trajectory_csv, transform_segments_to_frame
from lunar_hpop.small_body_missions import SMALL_BODY_RUNNERS
from lunar_hpop.voyager_missions import OuterPlanetMissionResult


def plot_small_body(res: OuterPlanetMissionResult, ephem: DE440Ephemeris, out_png: pathlib.Path) -> None:
    fig, ax = plt.subplots(1, 1, figsize=(8.5, 8.0), facecolor="#0b1020")
    ax.set_facecolor("#0d1529")
    ax.tick_params(colors="#cbd5e1")
    for sp in ax.spines.values():
        sp.set_color("#334155")

    jd_base = float(res.segments[0][0].jd_tdb[0])
    max_r_au = 1.6
    for seg, nf in res.segments:
        if nf == "sun":
            r_au = float(np.max(np.linalg.norm(seg.r_km, axis=1))) / AU_KM
            max_r_au = max(max_r_au, r_au)

    planets = [
        ("Earth (1.0 AU)", ephem.earth_heliocentric_state, 365.25, "#38bdf8"),
        ("Mars (1.52 AU)", ephem.mars_heliocentric_state, 687.0, "#f97316"),
    ]
    if max_r_au > 2.6:
        planets.append(("Jupiter (5.2 AU)", ephem.jupiter_heliocentric_state, 4332.6, "#f59e0b"))

    for label, fn, period_d, col in planets:
        jds = np.linspace(jd_base, jd_base + period_d, 200)
        pts = np.array([fn(float(j))[0] / AU_KM for j in jds])
        ax.plot(pts[:, 0], pts[:, 1], "--", color=col, lw=0.9, alpha=0.55, label=label)

    ax.scatter([0], [0], s=95, color="#fbbf24", zorder=10, label="Sun")
    for seg, nf in res.segments:
        if nf != "sun":
            continue
        stride = max(1, len(seg.jd_tdb) // 300)
        pts = seg.r_km[::stride] / AU_KM
        col = "#f43f5e" if ("dsm" in seg.phase or "tcm" in seg.phase or "brm" in seg.phase or "ocm" in seg.phase) else "#22d3ee"
        ax.plot(pts[:, 0], pts[:, 1], color=col, lw=1.35)

    lim = max_r_au * 1.15
    ax.set_aspect("equal")
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_title(f"{res.name_en} ({res.mission_id}) — Heliocentric Trajectory (XY, AU)", color="#f8fafc")
    ax.set_xlabel("X (AU)", color="#cbd5e1")
    ax.set_ylabel("Y (AU)", color="#cbd5e1")
    ax.legend(loc="upper right", facecolor="#0f172a", edgecolor="#334155", labelcolor="#e2e8f0", fontsize=8)
    ax.grid(True, color="#1e293b", alpha=0.5)

    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(out_png, dpi=150, facecolor=fig.get_facecolor())
    plt.close(fig)


def run_one(mid: str, ephem: DE440Ephemeris, eg: SphericalHarmonicsGravity, mg: SphericalHarmonicsGravity) -> dict:
    runner = SMALL_BODY_RUNNERS[mid]
    print(f"\n=== [{mid}] Starting Small-Body HPOP reconstruction ===", flush=True)
    res = runner(ephem, eg, mg)
    s = res.summary
    print(
        f"[DONE] {mid}: C3={s['c3_km2_s2']} km2/s2, TOF={s['total_tof_days']} d, "
        f"Total dV={s['total_dv_ms']} m/s, Final Mass={s['final_mass_kg']} kg "
        f"(margin {s['propellant_margin_kg']} kg), converged={s['converged']}",
        flush=True,
    )

    fm_ref = HPOPForceModel(ephem, eg, mg, res.sc_config, ForceModelConfig(central_body="sun"))
    traj_csv = ROOT / "outputs" / "trajectories" / f"{mid}_full.csv"
    export_outer_planet_trajectory_csv(res.segments, fm_ref, traj_csv, max_points_per_phase=1800)

    sun_segs = transform_segments_to_frame(res.segments, ephem, target_frame="sun")
    oem_path = ROOT / "outputs" / "oem" / f"{mid}.oem"
    export_ccsds_oem(sun_segs, oem_path, res.name_en, s["cospar_id"], center_name="SUN")

    png_path = ROOT / "outputs" / "figures" / f"{mid}_overview.png"
    plot_small_body(res, ephem, png_path)

    slug = mid.lower()
    out_json = ROOT / "outputs" / f"{slug}_summary.json"
    out_json.write_text(json.dumps(s, ensure_ascii=False, indent=2), encoding="utf-8")

    rep_md = ROOT / "outputs" / "reports" / f"{slug}_summary.md"
    rep_md.parent.mkdir(parents=True, exist_ok=True)
    lines = [
        f"# {res.name_cn} ({res.name_en}) 小天体探测高精度轨道动力学重构摘要",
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
    rep_md.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return s


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--missions", nargs="*", default=list(SMALL_BODY_RUNNERS.keys()))
    args = parser.parse_args()
    mids = [m.upper() for m in args.missions]

    ephem = DE440Ephemeris(ROOT / "data" / "ephemeris" / "de440s.bsp")
    eg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "earth_gravity.json")
    mg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "moon_gravity.json")

    for mid in mids:
        run_one(mid, ephem, eg, mg)


if __name__ == "__main__":
    main()
