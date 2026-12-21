"""Run New Horizons outer-planet / Kuiper Belt HPOP reconstruction and export CSV/OEM/PNG/JSON/MD."""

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

from lunar_hpop.constants import AU_KM
from lunar_hpop.ephemeris import DE440Ephemeris
from lunar_hpop.forces import ForceModelConfig, HPOPForceModel
from lunar_hpop.gravity import SphericalHarmonicsGravity
from lunar_hpop.new_horizons_mission import run_new_horizons_mission
from lunar_hpop.propagator import export_ccsds_oem, export_outer_planet_trajectory_csv, transform_segments_to_frame
from lunar_hpop.voyager_missions import OuterPlanetMissionResult


def plot_new_horizons(res: OuterPlanetMissionResult, ephem: DE440Ephemeris, out_png: pathlib.Path) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15, 6.8), facecolor="#0b1020")
    for ax in (ax1, ax2):
        ax.set_facecolor("#0d1529")
        ax.tick_params(colors="#cbd5e1")
        for sp in ax.spines.values():
            sp.set_color("#334155")

    jd_base = float(res.segments[0][0].jd_tdb[0])
    planet_specs = [
        ("Jupiter (5.2 AU)", ephem.jupiter_heliocentric_state, 4332.6, "#f59e0b"),
        ("Saturn (9.5 AU)", ephem.saturn_heliocentric_state, 10759.2, "#eab308"),
        ("Uranus (19.2 AU)", ephem.uranus_heliocentric_state, 30687.2, "#22d3ee"),
        ("Neptune (30.1 AU)", ephem.neptune_heliocentric_state, 60190.0, "#3b82f6"),
    ]
    for label, fn, period_d, col in planet_specs:
        jds = np.linspace(jd_base, jd_base + min(period_d, 35000.0), 220)
        pts = np.array([fn(float(j))[0] / AU_KM for j in jds])
        ax1.plot(pts[:, 0], pts[:, 1], "--", color=col, lw=0.9, alpha=0.55, label=label)
        ax2.plot(pts[:, 0], pts[:, 2], "--", color=col, lw=0.8, alpha=0.4)

    ax1.scatter([0], [0], s=110, color="#fbbf24", zorder=10, label="Sun")
    ax2.scatter([0], [0], s=110, color="#fbbf24", zorder=10, label="Sun")

    phase_colors = {
        "earth_departure": "#38bdf8",
        "cruise_to_jupiter": "#60a5fa",
        "jupiter_flyby": "#f59e0b",
        "cruise_to_pluto": "#a78bfa",
        "pluto_flyby": "#fbbf24",
        "cruise_to_arrokoth": "#34d399",
        "arrokoth_flyby": "#22d3ee",
        "kuiper_belt_cruise": "#f472b6",
    }
    for seg, nf in res.segments:
        if nf != "sun":
            continue
        stride = max(1, len(seg.jd_tdb) // 300)
        pts = seg.r_km[::stride] / AU_KM
        col = phase_colors.get(seg.phase, "#f43f5e" if "tcm" in seg.phase else "#e2e8f0")
        lw = 2.0 if "flyby" in seg.phase else 1.6
        ax1.plot(pts[:, 0], pts[:, 1], color=col, lw=lw)
        ax2.plot(pts[:, 0], pts[:, 2], color=col, lw=lw)

    ax1.set_aspect("equal")
    ax1.set_xlim(-70, 70)
    ax1.set_ylim(-70, 70)
    ax1.set_title("New Horizons — Jupiter, Pluto & Arrokoth Tour (Heliocentric XY, AU)", color="#f8fafc", fontsize=11.5)
    ax1.set_xlabel("X (AU)", color="#cbd5e1")
    ax1.set_ylabel("Y (AU)", color="#cbd5e1")
    ax1.legend(loc="upper right", facecolor="#0f172a", edgecolor="#334155", labelcolor="#e2e8f0", fontsize=8)
    ax1.grid(True, color="#1e293b", alpha=0.5)

    ax2.set_aspect("equal")
    ax2.set_title("New Horizons — Full Kuiper Belt Escape (Heliocentric XZ, AU)", color="#f8fafc", fontsize=11.5)
    ax2.set_xlabel("X (AU)", color="#cbd5e1")
    ax2.set_ylabel("Z (AU)", color="#cbd5e1")
    ax2.grid(True, color="#1e293b", alpha=0.5)

    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(out_png, dpi=150, facecolor=fig.get_facecolor())
    plt.close(fig)


def main() -> None:
    ephem = DE440Ephemeris(ROOT / "data" / "ephemeris" / "de440s.bsp")
    eg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "earth_gravity.json")
    mg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "moon_gravity.json")

    print("=== [NEW_HORIZONS] Starting Outer-Planet HPOP reconstruction ===", flush=True)
    res = run_new_horizons_mission(ephem, eg, mg)
    s = res.summary
    print(
        f"[DONE] NEW_HORIZONS: C3={s['c3_km2_s2']} km2/s2, Total dV={s['total_dv_ms']} m/s, "
        f"Final Mass={s['final_mass_kg']} kg (margin {s['propellant_margin_kg']} kg), "
        f"2026 Dist={s['final_dist_au']} AU ({s['final_speed_kms']} km/s), End Err={s['endpoint_err_km']} km",
        flush=True,
    )
    for p_name, p_info in s["flybys"].items():
        print(f"       Flyby {p_name.title()}: CA={p_info['ca_utc']}, r_min={p_info['r_min_km']} km ({p_info['r_min_radii']} R), v_rel={p_info['v_rel_kms']} km/s")

    fm_ref = HPOPForceModel(ephem, eg, mg, res.sc_config, ForceModelConfig(central_body="sun"))
    traj_csv = ROOT / "outputs" / "trajectories" / "NEW_HORIZONS_full.csv"
    export_outer_planet_trajectory_csv(res.segments, fm_ref, traj_csv, max_points_per_phase=1800)

    sun_segs = transform_segments_to_frame(res.segments, ephem, target_frame="sun")
    oem_path = ROOT / "outputs" / "oem" / "NEW_HORIZONS.oem"
    export_ccsds_oem(sun_segs, oem_path, res.name_en, s["cospar_id"], center_name="SUN")

    png_path = ROOT / "outputs" / "figures" / "NEW_HORIZONS_overview.png"
    plot_new_horizons(res, ephem, png_path)

    out_json = ROOT / "outputs" / "new_horizons_summary.json"
    out_json.write_text(json.dumps({"NEW_HORIZONS": s}, indent=2, ensure_ascii=False), encoding="utf-8")

    md_lines = [
        "# New Horizons HPOP Reconstruction Summary\n",
        f"## {s['name_en']} ({s['name_cn']}, {s['cospar_id']})\n",
        f"- Launch: `{s['launch_utc']}` → End: `{s['end_utc']}`",
        f"- Earth Departure $C_3$: `{s['c3_km2_s2']} km²/s²`",
        f"- Total TCM $\\Delta v$: `{s['total_dv_ms']} m/s`, Final Mass: `{s['final_mass_kg']} kg` (Dry: `{s['dry_mass_kg']} kg`)",
        f"- 2026 Heliocentric Distance: `{s['final_dist_au']} AU` at `{s['final_speed_kms']} km/s` (Horizons endpoint err: `{s['endpoint_err_km']} km`)",
    ]
    for p_name, p_info in s["flybys"].items():
        md_lines.append(f"- **{p_name.title()} Flyby**: `{p_info['ca_utc']}`, `r_min = {p_info['r_min_km']} km` (`{p_info['r_min_radii']} R`), `v_rel = {p_info['v_rel_kms']} km/s`")
    out_md = ROOT / "outputs" / "reports" / "new_horizons_summary.md"
    out_md.parent.mkdir(parents=True, exist_ok=True)
    out_md.write_text("\n".join(md_lines) + "\n", encoding="utf-8")
    print(f"Wrote {out_json} and {out_md}")
    ephem.close()


if __name__ == "__main__":
    main()
