"""Run Venus Wave 2 mission reconstructions (Mariner 2, Mariner 5, Pioneer Venus 1, IKAROS)
and export CSV, CCSDS OEM v2.0, PNG overview figures, summary JSON & Markdown reports.
"""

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
from lunar_hpop.propagator import PropagationSegment, export_ccsds_oem, export_inner_planet_trajectory_csv
from lunar_hpop.venus_missions import VenusMissionResult
from lunar_hpop.venus_wave2_missions import VENUS_WAVE2_RUNNERS


def plot_venus_wave2(res: VenusMissionResult, ephem: DE440Ephemeris, out_png: pathlib.Path) -> None:
    """2-panel dark aerospace verification figure: Heliocentric ICRF + Venus-centered ICRF."""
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
        stride = max(1, len(seg.jd_tdb) // 300)
        pts = []
        for jd_v, r_v in zip(seg.jd_tdb[::stride], seg.r_km[::stride]):
            rh = r_v + ephem.earth_heliocentric_state(float(jd_v))[0] if nf == "earth" else r_v
            pts.append(rh[:2] / AU_KM)
        arr = np.asarray(pts)
        is_burn = "burn" in seg.phase
        is_sail = "sail" in seg.phase
        col = "#f43f5e" if is_burn else ("#facc15" if is_sail else "#34d399")
        key = "Burn" if is_burn else ("Solar Sail Cruise" if is_sail else "Cruise")
        lbl = key if key not in plotted_h else None
        if lbl:
            plotted_h.add(key)
        ax1.plot(arr[:, 0], arr[:, 1], color=col, lw=2.6 if is_burn else 1.5, alpha=0.9, label=lbl)

    ax1.set_aspect("equal")
    ax1.set_title(f"{res.name_en} — Heliocentric Transfer (ICRF XY)", color="#f8fafc", fontsize=12)
    ax1.set_xlabel("X (AU)", color="#cbd5e1")
    ax1.set_ylabel("Y (AU)", color="#cbd5e1")
    ax1.legend(loc="upper right", facecolor="#0f172a", edgecolor="#334155", labelcolor="#e2e8f0", fontsize=8)
    ax1.grid(True, color="#1e293b", alpha=0.5)

    use_xz = res.mission_id == "PIONEER_VENUS_1"
    i_x, i_y = (0, 2) if use_xz else (0, 1)
    plane_label = "XZ Polar" if use_xz else "XY Equatorial"

    venus_circle = plt.Circle((0, 0), R_VENUS / 1000.0, color="#f59e0b", alpha=0.9, zorder=10, label="Venus")
    ax2.add_patch(venus_circle)

    max_r = 45.0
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
        else:
            col, lbl_k, lw = "#38bdf8", "Flyby / Approach", 1.4
        lbl = lbl_k if lbl_k not in plotted_v else None
        if lbl:
            plotted_v.add(lbl_k)
        if "science" in p or "capture" in p:
            max_r = max(max_r, float(np.max(np.abs(pts[:, [i_x, i_y]]))) * 1.18)
        else:
            r_min_k = float(np.min(np.linalg.norm(pts, axis=1)))
            max_r = max(max_r, min(200.0, max(45.0, r_min_k * 3.5)))
        ax2.plot(pts[:, i_x], pts[:, i_y], color=col, lw=lw, alpha=0.9, label=lbl)

    lim = min(max(max_r, 40.0), 180.0)
    ax2.set_aspect("equal")
    ax2.set_xlim(-lim, lim)
    ax2.set_ylim(-lim, lim)
    ax2.set_title(f"Venus-Centered ICRF ({plane_label}, ×1000 km)", color="#f8fafc", fontsize=12)
    ax2.set_xlabel("X_VCI (×1000 km)", color="#cbd5e1")
    ax2.set_ylabel(("Z_VCI" if use_xz else "Y_VCI") + " (×1000 km)", color="#cbd5e1")
    ax2.legend(loc="upper right", facecolor="#0f172a", edgecolor="#334155", labelcolor="#e2e8f0", fontsize=8)
    ax2.grid(True, color="#1e293b", alpha=0.5)

    fig.tight_layout()
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=150, facecolor=fig.get_facecolor())
    plt.close(fig)


def write_summary_md(res: VenusMissionResult, out_md: pathlib.Path) -> None:
    s = res.summary
    lines = [
        f"# {res.name_cn}",
        "",
        f"- **Mission ID**: `{res.mission_id}` | **COSPAR**: `{res.cospar_id}` | **Agency**: {s.get('agency', '')}",
        f"- **Window (UTC)**: `{res.launch_utc}` -> `{res.end_utc}` ({s.get('total_tof_days')} days)",
        f"- **Mass Profile**: {s['initial_mass_kg']} kg wet -> {s['final_mass_kg']} kg final (dry {s['dry_mass_kg']} kg, margin +{s['propellant_margin_kg']} kg)",
        f"- **Launch C3**: {s['c3_km2_s2']} km²/s² | **Total Chemical Δv**: {s['total_dv_ms']} m/s | **Converged**: `{res.converged}`",
    ]
    if "solar_sail" in s:
        ss = s["solar_sail"]
        lines.append(
            f"- **Solar Sail**: {ss['sail_area_m2']} m² (Cr={ss['reflectivity_cr']}), "
            f"1 AU SRP thrust = {ss['srp_force_1au_mn']} mN, cumulative photonic Δv = {ss['cumulative_photonic_dv_ms']} m/s"
        )
    if "flybys" in s:
        for fk, fv in s["flybys"].items():
            lines.append(
                f"- **Flyby (`{fk}`)**: `{fv['ca_utc']}`, r_min = {fv['r_min_km']} km "
                f"(alt {fv['alt_km']} km, {fv['r_min_radii']} R_V), v_rel = {fv['v_rel_kms']} km/s"
            )
    if "science_orbit" in s:
        so = s["science_orbit"]
        lines.append(
            f"- **Science Orbit**: {so['hp_km']} × {so['ha_km']} km, T = {so['period_h']} h, i_eq = {so['inc_eq_deg']}°"
        )
    lines += ["", "## Maneuvers", "", "| Name | Engine | Start UTC | Dur (s) | Δv (m/s) | Prop (kg) |", "|---|---|---|---:|---:|---:|"]
    for m in s.get("maneuvers", []):
        eng = m.get("engine_name") or m.get("engine", "")
        t_start = m.get("ignition_utc") or m.get("epoch_utc", "")
        lines.append(
            f"| {m['name']} | {eng} | `{t_start}` | {m.get('burn_duration_s', 0.0):.1f} | "
            f"{m.get('dv_mag_ms', 0.0):.2f} | {m.get('propellant_used_kg', 0.0):.3f} |"
        )
    lines += ["", "## Mission Notes", "", s.get("mission_history_note", "")]
    if s.get("ephemeris_search_note"):
        lines += ["", "## Ephemeris Search Record", "", s["ephemeris_search_note"]]
    lines += ["", "## References", ""]
    for ref in s.get("references", []):
        lines.append(f"- {ref}")
    out_md.parent.mkdir(parents=True, exist_ok=True)
    out_md.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("missions", nargs="*", help="Subset of mission IDs to run")
    args = parser.parse_args()

    selected = [m.upper() for m in args.missions] if args.missions else list(VENUS_WAVE2_RUNNERS.keys())
    ephem = DE440Ephemeris(ROOT / "data" / "ephemeris" / "de440s.bsp")
    earth_grav = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "earth_gravity.json")
    moon_grav = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "moon_gravity.json")

    out_dir = ROOT / "outputs"
    for mid in selected:
        print(f"\n=== Running {mid} ===", flush=True)
        res = VENUS_WAVE2_RUNNERS[mid](ephem, earth_grav, moon_grav)
        slug = mid.lower()

        traj_csv = out_dir / "trajectories" / f"{mid}_full.csv"
        fm_export = HPOPForceModel(ephem, earth_grav, moon_grav, res.sc_config, ForceModelConfig(central_body="sun"))
        export_inner_planet_trajectory_csv(
            res.segments, fm_export, traj_csv, target_body="venus", max_points_per_phase=2500,
        )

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
        oem_path = out_dir / "oem" / f"{mid}.oem"
        oem_path.parent.mkdir(parents=True, exist_ok=True)
        export_ccsds_oem(
            helio_segs,
            oem_path,
            object_name=res.name_en,
            object_id=res.cospar_id,
            center_name="SUN",
        )

        sum_json = out_dir / f"{slug}_summary.json"
        sum_json.write_text(json.dumps(res.summary, indent=2, ensure_ascii=False), encoding="utf-8")
        write_summary_md(res, out_dir / "reports" / f"{slug}_summary.md")
        plot_venus_wave2(res, ephem, out_dir / "figures" / f"{mid}_overview.png")

        print(
            f"[{mid}] converged={res.converged} dv={res.summary['total_dv_ms']} m/s "
            f"m_final={res.summary['final_mass_kg']} kg (margin +{res.summary['propellant_margin_kg']} kg)",
            flush=True,
        )
        if "flybys" in res.summary:
            print(f"  flybys: {res.summary['flybys']}", flush=True)
        if "science_orbit" in res.summary:
            print(f"  science_orbit: {res.summary['science_orbit']}", flush=True)
        if "solar_sail" in res.summary:
            print(f"  solar_sail: {res.summary['solar_sail']}", flush=True)


if __name__ == "__main__":
    main()
