"""Run Venus mission reconstructions (Venus Express & Akatsuki) and export CSV/OEM/PNG/JSON/MD."""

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

from lunar_hpop.constants import AU_KM, R_VENUS
from lunar_hpop.ephemeris import DE440Ephemeris
from lunar_hpop.forces import ForceModelConfig, HPOPForceModel
from lunar_hpop.gravity import SphericalHarmonicsGravity
from lunar_hpop.propagator import (
    PropagationSegment,
    export_ccsds_oem,
    export_inner_planet_trajectory_csv,
)
from lunar_hpop.venus_missions import VENUS_MISSION_RUNNERS, VenusMissionResult


def plot_venus_mission(res: VenusMissionResult, ephem: DE440Ephemeris, out_png: pathlib.Path) -> None:
    """Generate 2-panel dark aerospace verification figure: Heliocentric + Venus-centered."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.5, 6.8), facecolor="#0b1020")
    for ax in (ax1, ax2):
        ax.set_facecolor("#0d1529")
        ax.tick_params(colors="#cbd5e1")
        for sp in ax.spines.values():
            sp.set_color("#334155")

    jds_all = np.concatenate([seg.jd_tdb for seg, _ in res.segments])
    jd_grid = np.linspace(float(jds_all[0]), float(jds_all[-1]), 400)
    e_xy = np.array([ephem.earth_heliocentric_state(float(j))[0][:2] / AU_KM for j in jd_grid])
    v_xy = np.array([ephem.venus_heliocentric_state(float(j))[0][:2] / AU_KM for j in jd_grid])
    ax1.plot(e_xy[:, 0], e_xy[:, 1], "--", color="#38bdf8", lw=1.0, alpha=0.55, label="Earth Orbit")
    ax1.plot(v_xy[:, 0], v_xy[:, 1], "--", color="#f59e0b", lw=1.0, alpha=0.65, label="Venus Orbit")
    ax1.scatter([0], [0], s=140, color="#fbbf24", zorder=10, label="Sun")

    plotted_h: set[str] = set()
    for seg, nf in res.segments:
        if nf == "venus":
            continue
        stride = max(1, len(seg.jd_tdb) // 250)
        pts = []
        for jd_v, r_v in zip(seg.jd_tdb[::stride], seg.r_km[::stride]):
            if nf == "earth":
                rh = r_v + ephem.earth_heliocentric_state(float(jd_v))[0]
            else:
                rh = r_v
            pts.append(rh[:2] / AU_KM)
        arr = np.asarray(pts)
        is_burn = "burn" in seg.phase
        col = "#f43f5e" if is_burn else ("#a78bfa" if "rescue" in seg.phase else "#34d399")
        lbl = None
        key = "Burn" if is_burn else ("Rescue Orbit" if "rescue" in seg.phase else "Cruise")
        if key not in plotted_h:
            lbl = key
            plotted_h.add(key)
        ax1.plot(arr[:, 0], arr[:, 1], color=col, lw=2.6 if is_burn else 1.4, alpha=0.9, label=lbl)

    ax1.set_aspect("equal")
    ax1.set_title(f"{res.name_en} — Heliocentric Transfer (ICRF XY)", color="#f8fafc", fontsize=12)
    ax1.set_xlabel("X (AU)", color="#cbd5e1")
    ax1.set_ylabel("Y (AU)", color="#cbd5e1")
    ax1.legend(loc="upper right", facecolor="#0f172a", edgecolor="#334155", labelcolor="#e2e8f0", fontsize=8)
    ax1.grid(True, color="#1e293b", alpha=0.5)

    # Panel 2: Venus-centered projection (XZ for polar VEX, XY for equatorial Akatsuki)
    use_xz = res.mission_id == "VENUS_EXPRESS"
    i_x, i_y = (0, 2) if use_xz else (0, 1)
    plane_label = "XZ Polar" if use_xz else "XY Equatorial"

    venus_circle = plt.Circle((0, 0), R_VENUS / 1000.0, color="#f59e0b", alpha=0.9, zorder=10, label="Venus")
    ax2.add_patch(venus_circle)

    max_r = 80.0
    plotted_v: set[str] = set()
    for seg, nf in res.segments:
        if nf != "venus":
            continue
        stride = max(1, len(seg.jd_tdb) // 800)
        pts = seg.r_km[::stride] / 1000.0
        p = seg.phase
        if "burn" in p:
            col, lbl_k, lw = "#f43f5e", "Finite Burn", 2.4
        elif "science" in p:
            col, lbl_k, lw = "#34d399", "Science Orbit", 1.3
        elif "capture" in p:
            col, lbl_k, lw = "#fbbf24", "Capture Orbit", 1.1
        elif "approach" in p or "flyby" in p:
            col, lbl_k, lw = "#38bdf8", "Approach / Flyby", 1.2
        else:
            col, lbl_k, lw = "#a78bfa", "Lowering / Trim", 1.0
        lbl = lbl_k if lbl_k not in plotted_v else None
        if lbl:
            plotted_v.add(lbl_k)
        if "approach" not in p and "flyby" not in p and "science" in p:
            max_r = max(max_r, float(np.max(np.abs(pts[:, [i_x, i_y]]))) * 1.18)
        elif "capture" in p and not use_xz:
            max_r = max(max_r, float(np.max(np.abs(pts[:, [i_x, i_y]]))) * 1.1)
        ax2.plot(pts[:, i_x], pts[:, i_y], color=col, lw=lw, alpha=0.88, label=lbl)

    lim = min(max(max_r, 85.0), 480.0 if not use_xz else 140.0)
    ax2.set_aspect("equal")
    ax2.set_xlim(-lim, lim)
    ax2.set_ylim(-lim, lim)
    ax2.set_title(f"Venus-Centered ICRF ({plane_label}, ×1000 km)", color="#f8fafc", fontsize=12)
    ax2.set_xlabel("X_VCI (×1000 km)", color="#cbd5e1")
    ax2.set_ylabel(("Z_VCI" if use_xz else "Y_VCI") + " (×1000 km)", color="#cbd5e1")
    ax2.legend(loc="upper right", facecolor="#0f172a", edgecolor="#334155", labelcolor="#e2e8f0", fontsize=8)
    ax2.grid(True, color="#1e293b", alpha=0.5)

    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(out_png, dpi=150, facecolor=fig.get_facecolor())
    plt.close(fig)


def write_markdown_report(summary: dict, out_md: pathlib.Path) -> None:
    out_md.parent.mkdir(parents=True, exist_ok=True)
    lines = [
        f"# {summary['name_cn']} / {summary['name_en']}",
        "",
        f"- **Mission ID**: `{summary['mission_id']}` (COSPAR `{summary['cospar_id']}`)",
        f"- **Agency**: {summary.get('agency', 'N/A')}",
        f"- **Launch UTC**: `{summary['launch_utc']}`",
        f"- **Simulated End UTC**: `{summary['end_utc']}`",
        f"- **Extended Mission End**: `{summary.get('extended_mission_end_utc', 'N/A')}`",
        f"- **Launch C3**: `{summary['c3_km2_s2']:.3f} km²/s²`",
        f"- **Total TOF**: `{summary['total_tof_days']:.2f} days`",
        f"- **Total Δv**: `{summary['total_dv_ms']:.2f} m/s`",
        f"- **Mass**: `{summary['initial_mass_kg']:.2f} kg` → `{summary['final_mass_kg']:.2f} kg` (dry `{summary['dry_mass_kg']:.2f} kg`, margin `{summary['propellant_margin_kg']:.2f} kg`)",
        f"- **Converged**: `{summary['converged']}`",
        "",
        "## Historical Note",
        "",
        summary.get("mission_history_note", ""),
        "",
        "## Maneuvers",
        "",
        "| # | Maneuver | Ignition UTC | Duration (s) | Δv (m/s) | Thrust (N) | Isp (s) | Prop Used (kg) | Mass After (kg) | Frame |",
        "| - | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |",
    ]
    for i, m in enumerate(summary["maneuvers"], start=1):
        lines.append(
            f"| {i} | {m['name']} | `{m['ignition_utc']}` | {m['burn_duration_s']:.1f} | "
            f"{m['dv_mag_ms']:.2f} | {m['thrust_n']:.1f} | {m['isp_s']:.1f} | "
            f"{m['propellant_used_kg']:.2f} | {m['mass_after_kg']:.2f} | `{m['frame']}` |"
        )
    if summary.get("capture_orbit"):
        co = summary["capture_orbit"]
        lines += [
            "",
            "## Capture Orbit",
            f"- `hp = {co['hp_km']:.1f} km`, `ha = {co['ha_km']:.1f} km`, `T = {co['period_h']:.2f} h`, `i_eq = {co['inc_eq_deg']:.2f}°`",
        ]
    if summary.get("science_orbit"):
        so = summary["science_orbit"]
        lines += [
            "",
            "## Science Orbit",
            f"- `hp = {so['hp_km']:.1f} km`, `ha = {so['ha_km']:.1f} km`, `T = {so['period_h']:.2f} h`, `i_eq = {so['inc_eq_deg']:.2f}°`",
        ]
    if summary.get("references"):
        lines += ["", "## References", ""]
        for ref in summary["references"]:
            lines.append(f"- {ref}")
    out_md.write_text("\n".join(lines) + "\n", encoding="utf-8")


def run_one(mid: str) -> dict:
    ephem = DE440Ephemeris(ROOT / "data" / "ephemeris" / "de440s.bsp")
    eg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "earth_gravity.json")
    mg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "moon_gravity.json")
    try:
        runner = VENUS_MISSION_RUNNERS[mid]
        res = runner(ephem, eg, mg)

        # Export inner-planet CSV
        csv_path = ROOT / "outputs" / "trajectories" / f"{mid}_full.csv"
        fm_export = HPOPForceModel(ephem, eg, mg, res.sc_config, ForceModelConfig(central_body="sun"))
        export_inner_planet_trajectory_csv(
            res.segments, fm_export, csv_path, target_body="venus", max_points_per_phase=2500,
        )

        # Export heliocentric CCSDS OEM v2.0
        helio_segs: list[PropagationSegment] = []
        for seg, nf in res.segments:
            if nf == "sun":
                helio_segs.append(seg)
            elif nf == "earth":
                re_h = np.array([ephem.earth_heliocentric_state(float(j))[0] for j in seg.jd_tdb])
                ve_h = np.array([ephem.earth_heliocentric_state(float(j))[1] for j in seg.jd_tdb])
                helio_segs.append(PropagationSegment(
                    phase=seg.phase, jd_tdb=seg.jd_tdb, r_km=seg.r_km + re_h, v_kms=seg.v_kms + ve_h, mass_kg=seg.mass_kg,
                ))
            elif nf == "venus":
                rv_h = np.array([ephem.venus_heliocentric_state(float(j))[0] for j in seg.jd_tdb])
                vv_h = np.array([ephem.venus_heliocentric_state(float(j))[1] for j in seg.jd_tdb])
                helio_segs.append(PropagationSegment(
                    phase=seg.phase, jd_tdb=seg.jd_tdb, r_km=seg.r_km + rv_h, v_kms=seg.v_kms + vv_h, mass_kg=seg.mass_kg,
                ))
        oem_path = ROOT / "outputs" / "oem" / f"{mid}.oem"
        export_ccsds_oem(helio_segs, oem_path, object_name=res.name_en, object_id=res.cospar_id, center_name="SUN")

        # Export PNG overview
        png_path = ROOT / "outputs" / "figures" / f"{mid}_overview.png"
        plot_venus_mission(res, ephem, png_path)

        # Export summary JSON & MD
        slug = mid.lower()
        json_path = ROOT / "outputs" / f"{slug}_summary.json"
        md_path = ROOT / "outputs" / "reports" / f"{slug}_summary.md"
        json_path.write_text(json.dumps(res.summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        write_markdown_report(res.summary, md_path)

        print(
            f"[{mid}] converged={res.converged} dv={res.summary['total_dv_ms']:.2f} m/s "
            f"m_end={res.summary['final_mass_kg']:.2f} kg margin={res.summary['propellant_margin_kg']:.2f} kg "
            f"sci={res.summary.get('science_orbit')}",
            flush=True,
        )
        return res.summary
    finally:
        ephem.close()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--missions", nargs="*", default=list(VENUS_MISSION_RUNNERS.keys()))
    args = parser.parse_args()
    for mid in args.missions:
        key = mid.upper()
        if key not in VENUS_MISSION_RUNNERS:
            print(f"[SKIP] Unknown mission: {mid}", flush=True)
            continue
        run_one(key)


if __name__ == "__main__":
    main()
