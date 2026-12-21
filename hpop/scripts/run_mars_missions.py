"""Run Mars exploration mission reconstructions, export CSV/OEM/PNG/JSON/MD reports."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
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
from lunar_hpop.mars_missions import MARS_MISSION_RUNNERS, MarsMissionResult
from lunar_hpop.propagator import export_ccsds_oem, export_mars_trajectory_csv, transform_segments_to_frame


def plot_mars_mission(res: MarsMissionResult, ephem: DE440Ephemeris, out_png: pathlib.Path) -> None:
    """Generate 2-panel verification figure: (1) Heliocentric transfer, (2) Mars-centered orbits."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15, 6.8), facecolor="#0b1020")
    for ax in (ax1, ax2):
        ax.set_facecolor("#0d1529")
        ax.tick_params(colors="#cbd5e1")
        for sp in ax.spines.values():
            sp.set_color("#334155")

    jds_all = np.concatenate([seg.jd_tdb for seg, _ in res.segments])
    jd_grid = np.linspace(float(jds_all[0]), float(jds_all[-1]), 300)
    e_xy = np.array([ephem.earth_heliocentric_state(float(j))[0][:2] / AU_KM for j in jd_grid])
    m_xy = np.array([ephem.mars_heliocentric_state(float(j))[0][:2] / AU_KM for j in jd_grid])
    ax1.plot(e_xy[:, 0], e_xy[:, 1], "--", color="#38bdf8", lw=1.1, alpha=0.65, label="Earth Orbit")
    ax1.plot(m_xy[:, 0], m_xy[:, 1], "--", color="#f97316", lw=1.1, alpha=0.65, label="Mars Orbit")
    ax1.scatter([0], [0], s=140, color="#fbbf24", zorder=10, label="Sun")
    ax1.scatter([e_xy[0, 0]], [e_xy[0, 1]], s=45, color="#38bdf8", zorder=9)
    ax1.scatter([m_xy[-1, 0]], [m_xy[-1, 1]], s=45, color="#f97316", zorder=9)

    colors_h = {
        "earth_departure": "#38bdf8",
        "interplanetary_cruise_pre_dsm": "#60a5fa",
        "finite_burn_dsm": "#f43f5e",
        "interplanetary_cruise_post_dsm": "#a78bfa",
        "mars_approach": "#34d399",
    }
    for seg, nf in res.segments:
        if nf == "mars":
            continue
        pts = []
        stride = max(1, len(seg.jd_tdb) // 200)
        for jd_v, r_v in zip(seg.jd_tdb[::stride], seg.r_km[::stride]):
            rh = r_v + ephem.earth_heliocentric_state(float(jd_v))[0] if nf == "earth" else r_v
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

    mars_circle = plt.Circle((0, 0), R_MARS / 1000.0, color="#ea580c", alpha=0.9, zorder=10, label="Mars")
    ax2.add_patch(mars_circle)
    m_colors = {
        "mars_approach": "#38bdf8",
        "finite_burn_moi": "#f43f5e",
        "mars_capture_orbit": "#fbbf24",
        "finite_burn_plane_change": "#ef4444",
        "mars_polar_capture_orbit": "#a78bfa",
        "mars_transition_orbit": "#60a5fa",
        "mars_parking_orbit": "#34d399",
        "mars_relay_orbit": "#22d3ee",
        "mars_remote_sensing_orbit": "#f472b6",
        "mars_science_orbit": "#34d399",
    }
    plotted_labels: set[str] = set()
    max_r = 25.0
    for seg, nf in res.segments:
        if nf != "mars":
            continue
        step = max(1, len(seg.jd_tdb) // 600)
        pts = seg.r_km[::step] / 1000.0
        col = m_colors.get(seg.phase, "#94a3b8")
        lbl = seg.phase if seg.phase not in plotted_labels and seg.phase in m_colors else None
        if lbl:
            plotted_labels.add(lbl)
        if "approach" not in seg.phase:
            max_r = max(max_r, float(np.max(np.abs(pts[:, [0, 2]]))) * 1.12)
        ax2.plot(pts[:, 0], pts[:, 2], color=col, lw=1.1, alpha=0.85, label=lbl)

    lim = min(max(max_r, 30.0), 130.0)
    ax2.set_aspect("equal")
    ax2.set_xlim(-lim, lim)
    ax2.set_ylim(-lim, lim)
    ax2.set_title("Mars-Centered ICRF (XZ Polar Projection, ×1000 km)", color="#f8fafc", fontsize=12)
    ax2.set_xlabel("X_MCI (×1000 km)", color="#cbd5e1")
    ax2.set_ylabel("Z_MCI (×1000 km)", color="#cbd5e1")
    ax2.legend(loc="upper right", facecolor="#0f172a", edgecolor="#334155", labelcolor="#e2e8f0", fontsize=7.5)
    ax2.grid(True, color="#1e293b", alpha=0.5)

    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(out_png, dpi=150, facecolor=fig.get_facecolor())
    plt.close(fig)


def _run_one_mission_worker(mid: str) -> tuple[str, dict]:
    """Run a single Mars mission reconstruction in an isolated process and export CSV/OEM/PNG."""
    ephem = DE440Ephemeris(ROOT / "data" / "ephemeris" / "de440s.bsp")
    eg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "earth_gravity.json")
    mg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "moon_gravity.json")
    mars_g = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "mars_gravity.json")
    try:
        print(f"=== [{mid}] Starting Mars HPOP reconstruction ===", flush=True)
        res = MARS_MISSION_RUNNERS[mid](ephem, eg, mg, mars_g)
        s = res.summary
        moi_s = s.get("moi_burn_s", 0.0)
        moi_dv = s.get("moi_dv_ms", 0.0)
        f_mass = s.get("final_orbiter_mass_kg", s.get("final_mass_kg", 0.0))
        print(
            f"[DONE] {res.mission_id}: C3={s['c3_km2_s2']} km2/s2, "
            f"MOI={moi_s}s ({moi_dv} m/s), Total dV={s['total_dv_ms']} m/s, "
            f"Final Mass={f_mass} kg (margin {s['propellant_margin_kg']} kg)",
            flush=True,
        )
        fm_ref = HPOPForceModel(ephem, eg, mg, res.sc_config, ForceModelConfig(central_body="sun"), mars_gravity=mars_g)
        traj_csv = ROOT / "outputs" / "trajectories" / f"{res.mission_id}_full.csv"
        export_mars_trajectory_csv(res.segments, fm_ref, traj_csv, max_points_per_phase=2500)
        for b in res.branches:
            b_csv = ROOT / "outputs" / "trajectories" / f"{res.mission_id}__{b['branch_id']}.csv"
            export_mars_trajectory_csv(b["segments"], fm_ref, b_csv, max_points_per_phase=1200)
        mars_all_segs = transform_segments_to_frame(res.segments, ephem, target_frame="mars")
        oem_path = ROOT / "outputs" / "oem" / f"{res.mission_id}.oem"
        export_ccsds_oem(mars_all_segs, oem_path, res.name_en, s.get("cospar_id", "2020-049A"), center_name="MARS")
        png_path = ROOT / "outputs" / "figures" / f"{res.mission_id}_overview.png"
        plot_mars_mission(res, ephem, png_path)
        branch_meta = [{k: v for k, v in b.items() if k != "segments"} for b in res.branches]
        return mid, {**s, "branches": branch_meta}
    finally:
        ephem.close()


def main() -> None:
    parser = argparse.ArgumentParser(description="Run Mars mission HPOP reconstructions.")
    parser.add_argument("--missions", nargs="*", default=None, help="Subset of mission IDs to run.")
    parser.add_argument("--workers", type=int, default=4, help="Parallel worker processes (default: 4).")
    args = parser.parse_args()
    selected = [m.upper() for m in args.missions] if args.missions else list(MARS_MISSION_RUNNERS.keys())
    selected = [m for m in selected if m in MARS_MISSION_RUNNERS]

    sum_path = ROOT / "outputs" / "mars_summary.json"
    existing_map: dict[str, dict] = {}
    if sum_path.exists():
        for entry in json.loads(sum_path.read_text(encoding="utf-8")):
            existing_map[entry["mission_id"]] = entry

    if len(selected) == 1 or args.workers <= 1:
        for mid in selected:
            k, payload = _run_one_mission_worker(mid)
            existing_map[k] = payload
    else:
        with ProcessPoolExecutor(max_workers=min(args.workers, len(selected))) as pool:
            futs = {pool.submit(_run_one_mission_worker, mid): mid for mid in selected}
            for fut in as_completed(futs):
                k, payload = fut.result()
                existing_map[k] = payload

    ordered_list = [existing_map[k] for k in MARS_MISSION_RUNNERS if k in existing_map]
    sum_path.write_text(json.dumps(ordered_list, indent=2, ensure_ascii=False), encoding="utf-8")

    rep_dir = ROOT / "outputs" / "reports"
    rep_dir.mkdir(parents=True, exist_ok=True)
    md_lines = ["# Mars Exploration Missions — HPOP Reconstruction Summary\n"]
    for s in ordered_list:
        md_lines.extend([
            f"## {s['name_cn']} (`{s['mission_id']}`)\n",
            f"- **Launch UTC**: `{s['launch_utc']}` | **MOI UTC**: `{s['arrival_utc']}`",
            f"- **Departure C3**: `{s['c3_km2_s2']} km²/s²` | **Arrival v∞**: `{s['v_inf_arrival_kms']} km/s`",
            f"- **Total Δv**: `{s['total_dv_ms']} m/s` | **Propellant Used**: `{s['total_propellant_kg']} kg` | **Final Orbiter Mass**: `{s['final_orbiter_mass_kg']} kg` (Margin: `{s['propellant_margin_kg']} kg`)\n",
            "| Metric | Historical | Reconstructed | Delta |",
            "| --- | --- | --- | --- |",
        ])
        for bm in s.get("benchmarks", []):
            md_lines.append(f"| {bm['metric_cn']} ({bm['metric_en']}) | {bm['historical']} | {bm['reconstructed']} | {bm['error']} |")
        md_lines.append("")
    (rep_dir / "mars_summary.md").write_text("\n".join(md_lines) + "\n", encoding="utf-8")
    print(f"\nUpdated {sum_path} ({len(ordered_list)} Mars missions) & {rep_dir / 'mars_summary.md'}")


if __name__ == "__main__":
    main()
