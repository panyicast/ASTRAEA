"""Run Mars exploration mission reconstructions, export CSV/OEM/PNG/JSON/MD reports."""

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

from lunar_hpop.constants import AU_KM, R_MARS
from lunar_hpop.ephemeris import DE440Ephemeris
from lunar_hpop.forces import ForceModelConfig, HPOPForceModel
from lunar_hpop.gravity import SphericalHarmonicsGravity
from lunar_hpop.mars_missions import MarsMissionResult, run_tianwen1_mission
from lunar_hpop.propagator import export_ccsds_oem, export_mars_trajectory_csv


def plot_mars_mission(res: MarsMissionResult, ephem: DE440Ephemeris, out_png: pathlib.Path) -> None:
    """Generate 2-panel verification figure: (1) Heliocentric transfer, (2) Mars-centered orbits."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15, 6.8), facecolor="#0b1020")
    for ax in (ax1, ax2):
        ax.set_facecolor("#0d1529")
        ax.tick_params(colors="#cbd5e1")
        for sp in ax.spines.values():
            sp.set_color("#334155")

    # Panel 1: Heliocentric XY (AU)
    jds_all = np.concatenate([seg.jd_tdb for seg, _ in res.segments])
    jd_grid = np.linspace(float(jds_all[0]), float(jds_all[-1]), 300)
    e_xy = np.array([ephem.earth_heliocentric_state(float(j))[0][:2] / AU_KM for j in jd_grid])
    m_xy = np.array([ephem.mars_heliocentric_state(float(j))[0][:2] / AU_KM for j in jd_grid])
    ax1.plot(e_xy[:, 0], e_xy[:, 1], "--", color="#38bdf8", lw=1.1, alpha=0.65, label="Earth Orbit")
    ax1.plot(m_xy[:, 0], m_xy[:, 1], "--", color="#f97316", lw=1.1, alpha=0.65, label="Mars Orbit")
    ax1.scatter([0], [0], s=140, color="#fbbf24", zorder=10, label="Sun")
    ax1.scatter([e_xy[0, 0]], [e_xy[0, 1]], s=45, color="#38bdf8", zorder=9)
    ax1.scatter([m_xy[-1, 0]], [m_xy[-1, 1]], s=45, color="#f97316", zorder=9)

    colors_h = {"earth_departure": "#38bdf8", "interplanetary_cruise_pre_dsm": "#60a5fa", "finite_burn_dsm": "#f43f5e", "interplanetary_cruise_post_dsm": "#a78bfa", "mars_approach": "#34d399"}
    for seg, nf in res.segments:
        if nf == "mars":
            continue
        pts = []
        for jd_v, r_v in zip(seg.jd_tdb[::max(1, len(seg.jd_tdb)//200)], seg.r_km[::max(1, len(seg.jd_tdb)//200)]):
            if nf == "earth":
                rh = r_v + ephem.earth_heliocentric_state(float(jd_v))[0]
            else:
                rh = r_v
            pts.append(rh[:2] / AU_KM)
        arr = np.asarray(pts)
        col = colors_h.get(seg.phase, "#e2e8f0")
        ax1.plot(arr[:, 0], arr[:, 1], color=col, lw=1.8 if "burn" not in seg.phase else 3.0)

    ax1.set_aspect("equal")
    ax1.set_title(f"{res.name_en} — Heliocentric Transfer (ICRF XY)", color="#f8fafc", fontsize=12)
    ax1.set_xlabel("X (AU)", color="#cbd5e1")
    ax1.set_ylabel("Y (AU)", color="#cbd5e1")
    ax1.legend(loc="upper right", facecolor="#0f172a", edgecolor="#334155", labelcolor="#e2e8f0", fontsize=8.5)
    ax1.grid(True, color="#1e293b", alpha=0.5)

    # Panel 2: Mars-Centered XZ (Polar view, km)
    mars_circle = plt.Circle((0, 0), R_MARS / 1000.0, color="#ea580c", alpha=0.9, zorder=10, label="Mars")
    ax2.add_patch(mars_circle)
    m_colors = {
        "mars_approach": "#38bdf8",
        "finite_burn_moi": "#f43f5e",
        "mars_capture_orbit": "#fbbf24",
        "finite_burn_plane_change": "#ef4444",
        "mars_polar_capture_orbit": "#a78bfa",
        "mars_parking_orbit": "#34d399",
        "mars_relay_orbit": "#22d3ee",
        "mars_remote_sensing_orbit": "#f472b6",
    }
    plotted_labels: set[str] = set()
    for seg, nf in res.segments:
        if nf != "mars":
            continue
        step = max(1, len(seg.jd_tdb) // 600)
        pts = seg.r_km[::step] / 1000.0
        col = m_colors.get(seg.phase, "#94a3b8")
        lbl = seg.phase if seg.phase not in plotted_labels and seg.phase in m_colors else None
        if lbl:
            plotted_labels.add(lbl)
        ax2.plot(pts[:, 0], pts[:, 2], color=col, lw=1.1, alpha=0.85, label=lbl)

    ax2.set_aspect("equal")
    ax2.set_xlim(-120, 120)
    ax2.set_ylim(-120, 120)
    ax2.set_title("Mars-Centered ICRF (XZ Polar Projection, ×1000 km)", color="#f8fafc", fontsize=12)
    ax2.set_xlabel("X_MCI (×1000 km)", color="#cbd5e1")
    ax2.set_ylabel("Z_MCI (×1000 km)", color="#cbd5e1")
    ax2.legend(loc="upper right", facecolor="#0f172a", edgecolor="#334155", labelcolor="#e2e8f0", fontsize=7.5)
    ax2.grid(True, color="#1e293b", alpha=0.5)

    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(out_png, dpi=150, facecolor=fig.get_facecolor())
    plt.close(fig)


def main() -> None:
    ephem = DE440Ephemeris(ROOT / "data" / "ephemeris" / "de440s.bsp")
    eg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "earth_gravity.json")
    mg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "moon_gravity.json")
    mars_g = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "mars_gravity.json")

    try:
        print("Running Tianwen-1 (天问一号) full-lifecycle Mars HPOP reconstruction...")
        res = run_tianwen1_mission(ephem, eg, mg, mars_g)
        s = res.summary
        print(
            f"[DONE] {res.mission_id}: C3={s['c3_km2_s2']} km2/s2, DSM={s['dsm_burn_s']}s ({s['dsm_dv_ms']} m/s), "
            f"MOI={s['moi_burn_s']}s ({s['moi_dv_ms']} m/s), Total dV={s['total_dv_ms']} m/s, "
            f"Final Orbiter Mass={s['final_orbiter_mass_kg']} kg (margin {s['propellant_margin_kg']} kg)"
        )

        fm_ref = HPOPForceModel(ephem, eg, mg, res.sc_config, ForceModelConfig(central_body="sun"), mars_gravity=mars_g)
        traj_csv = ROOT / "outputs" / "trajectories" / f"{res.mission_id}_full.csv"
        export_mars_trajectory_csv(res.segments, fm_ref, traj_csv, max_points_per_phase=2500)
        print(f"Exported {traj_csv}")

        # Export child branches (e.g. lander_zhurong)
        for b in res.branches:
            b_csv = ROOT / "outputs" / "trajectories" / f"{res.mission_id}__{b['branch_id']}.csv"
            export_mars_trajectory_csv(b["segments"], fm_ref, b_csv, max_points_per_phase=1200)
            print(f"Exported branch {b_csv}")

        # Export CCSDS OEM (Mars-centered phases)
        mars_only_segs = [seg for seg, nf in res.segments if nf == "mars"]
        oem_path = ROOT / "outputs" / "oem" / f"{res.mission_id}.oem"
        export_ccsds_oem(mars_only_segs, oem_path, res.name_en, "2020-049A", center_name="MARS")
        print(f"Exported {oem_path}")

        # Plot overview figure
        png_path = ROOT / "outputs" / "figures" / f"{res.mission_id}_overview.png"
        plot_mars_mission(res, ephem, png_path)
        print(f"Exported {png_path}")

        # Save JSON summary (list schema matching other missions for webui/build_data.py) & Markdown report
        rep_dir = ROOT / "outputs" / "reports"
        rep_dir.mkdir(parents=True, exist_ok=True)
        branch_meta = [{k: v for k, v in b.items() if k != "segments"} for b in res.branches]
        out_list = [{**s, "branches": branch_meta}]
        (ROOT / "outputs" / "mars_summary.json").write_text(
            json.dumps(out_list, indent=2, ensure_ascii=False), encoding="utf-8"
        )

        md_lines = [
            "# Mars Exploration Missions — HPOP Reconstruction Summary\n",
            f"## {res.name_cn} (`{res.mission_id}`)\n",
            f"- **Launch UTC**: `{s['launch_utc']}` | **MOI UTC**: `{s['arrival_utc']}`",
            f"- **Departure C3**: `{s['c3_km2_s2']} km²/s²` | **Arrival v∞**: `{s['v_inf_arrival_kms']} km/s`",
            f"- **Total Δv**: `{s['total_dv_ms']} m/s` | **Propellant Used**: `{s['total_propellant_kg']} kg` | **Final Orbiter Mass**: `{s['final_orbiter_mass_kg']} kg` (Margin: `{s['propellant_margin_kg']} kg`)\n",
            "| Metric | Historical | Reconstructed | Delta |",
            "| --- | --- | --- | --- |",
        ]
        for bm in s["benchmarks"]:
            md_lines.append(f"| {bm['metric_cn']} ({bm['metric_en']}) | {bm['historical']} | {bm['reconstructed']} | {bm['error']} |")
        (rep_dir / "mars_summary.md").write_text("\n".join(md_lines) + "\n", encoding="utf-8")
        print(f"Exported {ROOT / 'outputs' / 'mars_summary.json'} & {rep_dir / 'mars_summary.md'}")
    finally:
        ephem.close()


if __name__ == "__main__":
    main()
