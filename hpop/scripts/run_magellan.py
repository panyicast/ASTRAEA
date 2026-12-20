"""Run Magellan (1989-033B) inner-planet HPOP reconstruction and export CSV/OEM/PNG/JSON/MD."""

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

from lunar_hpop.constants import AU_KM, R_VENUS
from lunar_hpop.ephemeris import DE440Ephemeris
from lunar_hpop.forces import ForceModelConfig, HPOPForceModel
from lunar_hpop.gravity import SphericalHarmonicsGravity
from lunar_hpop.magellan_mission import InnerPlanetMissionResult, run_magellan_mission
from lunar_hpop.propagator import export_ccsds_oem, export_inner_planet_trajectory_csv


def plot_magellan(res: InnerPlanetMissionResult, ephem: DE440Ephemeris, out_png: pathlib.Path) -> None:
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(18.5, 5.8), facecolor="#0b1020")
    for ax in (ax1, ax2, ax3):
        ax.set_facecolor("#0d1529")
        ax.tick_params(colors="#cbd5e1")
        for sp in ax.spines.values():
            sp.set_color("#334155")

    # Panel 1: Heliocentric 1.5-rev Type IV transfer (XY, AU)
    jd_base = float(res.segments[0][0].jd_tdb[0])
    for label, fn, period_d, col in [
        ("Mercury (0.39 AU)", ephem.mercury_heliocentric_state, 87.97, "#94a3b8"),
        ("Venus (0.72 AU)", ephem.venus_heliocentric_state, 224.70, "#fcd34d"),
        ("Earth (1.00 AU)", ephem.earth_heliocentric_state, 365.25, "#38bdf8"),
    ]:
        jds = np.linspace(jd_base, jd_base + period_d, 200)
        pts = np.array([fn(float(j))[0] / AU_KM for j in jds])
        ax1.plot(pts[:, 0], pts[:, 1], "--", color=col, lw=0.9, alpha=0.55, label=label)
    ax1.scatter([0], [0], s=110, color="#fbbf24", zorder=10, label="Sun")

    for seg, nf in res.segments:
        if nf != "sun":
            continue
        stride = max(1, len(seg.jd_tdb) // 400)
        pts = seg.r_km[::stride] / AU_KM
        col = "#f43f5e" if "burn" in seg.phase else "#fbbf24"
        ax1.plot(pts[:, 0], pts[:, 1], color=col, lw=1.45)

    ax1.set_aspect("equal")
    ax1.set_xlim(-1.25, 1.25)
    ax1.set_ylim(-1.25, 1.25)
    ax1.set_title("Magellan 1.5-Rev Type IV Transfer (Helio XY, AU)", color="#f8fafc", fontsize=11)
    ax1.set_xlabel("X (AU)", color="#cbd5e1")
    ax1.set_ylabel("Y (AU)", color="#cbd5e1")
    ax1.legend(loc="upper right", facecolor="#0f172a", edgecolor="#334155", labelcolor="#e2e8f0", fontsize=8)
    ax1.grid(True, color="#1e293b", alpha=0.55)

    # Panel 2: Venus-centered polar mapping -> aerobraking spiral -> science orbit (X-Z, R_V)
    phase_colors = {
        "venus_approach": "#64748b",
        "finite_burn_voi": "#f43f5e",
        "venus_mapping_orbit": "#38bdf8",
        "finite_burn_peri_lower": "#fb923c",
        "venus_aerobraking_entry": "#facc15",
        "venus_aerobraking": "#f97316",
        "finite_burn_ab_exit": "#fb7185",
        "venus_science_orbit": "#34d399",
    }
    for seg, nf in res.segments:
        if nf != "venus":
            continue
        pts = seg.r_km / R_VENUS
        col = phase_colors.get(seg.phase, "#94a3b8")
        lw = 1.5 if "burn" in seg.phase else (0.9 if seg.phase == "venus_aerobraking" else 1.1)
        ax2.plot(pts[:, 0], pts[:, 2], color=col, lw=lw, alpha=0.88)

    venus_circle = plt.Circle((0, 0), 1.0, color="#eab308", zorder=10, label="Venus (6051.8 km)")
    ax2.add_patch(venus_circle)
    ax2.set_aspect("equal")
    ax2.set_xlim(-3.2, 3.2)
    ax2.set_ylim(-3.2, 3.2)
    ax2.set_title("Venus Polar Mapping & Aerobraking Spiral (VCI X-Z)", color="#f8fafc", fontsize=11)
    ax2.set_xlabel("X_VCI (R_Venus)", color="#cbd5e1")
    ax2.set_ylabel("Z_VCI (R_Venus)", color="#cbd5e1")
    ax2.grid(True, color="#1e293b", alpha=0.55)

    # Panel 3: Venus surface altitude evolution across orbital phase (hours since VOI)
    jd_voi = res.segments[0][0].jd_tdb[0]
    for seg, nf in res.segments:
        if nf == "venus" and "voi" in seg.phase:
            jd_voi = float(seg.jd_tdb[0])
            break
    for seg, nf in res.segments:
        if nf != "venus" or seg.phase == "venus_approach":
            continue
        t_hr = (seg.jd_tdb - jd_voi) * 24.0
        alt_km = np.linalg.norm(seg.r_km, axis=1) - R_VENUS
        col = phase_colors.get(seg.phase, "#94a3b8")
        ax3.plot(t_hr, alt_km, color=col, lw=1.05, label=seg.phase if seg.phase in ("venus_mapping_orbit", "venus_aerobraking", "venus_science_orbit") else None)
    ax3.axhline(140.0, color="#f43f5e", ls=":", lw=0.9, label="Aerobraking ceiling (~140 km)")
    ax3.set_title("Venus Altitude Profile (VOI → Aerobraking → Science)", color="#f8fafc", fontsize=11)
    ax3.set_xlabel("Time Since VOI (hours)", color="#cbd5e1")
    ax3.set_ylabel("Altitude Above Venus (km)", color="#cbd5e1")
    ax3.set_ylim(0, 9200)
    ax3.legend(loc="upper right", facecolor="#0f172a", edgecolor="#334155", labelcolor="#e2e8f0", fontsize=7.5)
    ax3.grid(True, color="#1e293b", alpha=0.55)

    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(out_png, dpi=150, facecolor=fig.get_facecolor())
    plt.close(fig)


def write_markdown_report(s: dict, out_md: pathlib.Path) -> None:
    lines = [
        f"# {s['name_cn']} ({s['mission_id']}) — HPOP 全生命周期轨道重构摘要",
        "",
        f"- **COSPAR ID**: `{s['cospar_id']}`",
        f"- **发射时间 (STS-30/IUS)**: `{s['launch_utc']}`",
        f"- **VOI 历元**: `{s['voi_utc']}`",
        f"- **重构终历元**: `{s['end_utc']}`",
        f"- **收斂状态**: `{'PASS' if s['converged'] else 'FAIL'}`",
        f"- **发射 C3**: `{s['c3_km2_s2']} km²/s²` (Lambert 初值 `{s['c3_lambert_km2_s2']} km²/s²`)",
        f"- **金星到达 v∞**: `{s['v_inf_arrival_kms']} km/s`",
        f"- **VOI 近金高度 / 倾角**: `{s['voi_hp_km']} km / {s['voi_inc_deg']}°`",
        f"- **VOI 点火时长 / Δv**: `{s['voi_burn_s']} s / {s['voi_dv_ms']} m/s`",
        f"- **初始测绘轨 (Mapping)**: `{s['mapping_orbit']['hp_km']} × {s['mapping_orbit']['ha_km']} km` (`i={s['mapping_orbit']['inc_deg']}°`, `T={s['mapping_orbit']['period_hr']} h`)",
        f"- **大气刹车 (Aerobraking)**: 零推进剂压缩等效 `Δv_drag={s['aerobraking']['modeled_drag_dv_ms']} m/s` (代表 {s['aerobraking']['historical_passes']} 圈, `{s['aerobraking']['historical_window_utc']}`)",
        f"- **圆化重力测绘轨 (Science)**: `{s['science_orbit']['hp_km']} × {s['science_orbit']['ha_km']} km` (`i={s['science_orbit']['inc_deg']}°`, `T={s['science_orbit']['period_min']} min`)",
        f"- **总机动 Δv / 消耗推进剂**: `{s['total_dv_ms']} m/s / {s['total_propellant_kg']} kg`",
        f"- **质量剖面**: `{s['initial_mass_kg']} kg` → (抛 Star 48B 壳体 `{s['srm_casing_jettison_kg']} kg`) → 末段 `{s['final_mass_kg']} kg` (干重 `{s['dry_mass_kg']} kg`, 余量 `+{s['propellant_margin_kg']} kg`)",
        "",
        "## 有限推力轨道机动序列",
        "",
        "| # | 机动名称 | 发动机 | 点火 UTC | 时长 (s) | Δv (m/s) | 重力损失 (m/s) | 耗油 (kg) |",
        "|---|----------|--------|----------|----------|----------|----------------|-----------|",
    ]
    for i, m in enumerate(s["maneuvers"], 1):
        lines.append(
            f"| {i} | {m['name']} | {m['engine_name']} | `{m['ignition_utc']}` | "
            f"{m['burn_duration_s']} | {m['dv_mag_ms']} | {m['gravity_loss_ms']} | {m['propellant_used_kg']} |"
        )
    lines += [
        "",
        "## 工程假设与数据源说明",
        "",
        f"- `area_m2`: {s['assumptions']['area_m2']}",
        f"- `cr`: {s['assumptions']['cr']}",
        f"- `cd`: {s['assumptions']['cd']}",
        f"- `srm_casing_jettison`: {s['assumptions']['srm_casing_jettison']}",
        f"- `aerobraking`: {s['assumptions']['aerobraking_compression']}",
        "",
        "## 参考文献",
        "",
    ]
    for ref in s["references"]:
        lines.append(f"- {ref}")
    out_md.parent.mkdir(parents=True, exist_ok=True)
    out_md.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    ephem = DE440Ephemeris(ROOT / "data" / "ephemeris" / "de440s.bsp")
    eg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "earth_gravity.json")
    mg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "moon_gravity.json")

    print("=== [MAGELLAN] Starting Inner-Planet HPOP reconstruction ===", flush=True)
    res = run_magellan_mission(ephem, eg, mg)
    s = res.summary
    print(
        f"[DONE] MAGELLAN: C3={s['c3_km2_s2']} km2/s2, "
        f"VOI={s['voi_dv_ms']} m/s ({s['voi_burn_s']} s, hp={s['voi_hp_km']} km, i={s['voi_inc_deg']} deg), "
        f"Map={s['mapping_orbit']['hp_km']}x{s['mapping_orbit']['ha_km']} km ({s['mapping_orbit']['period_hr']} h), "
        f"AB_drag={s['aerobraking']['modeled_drag_dv_ms']} m/s, "
        f"Sci={s['science_orbit']['hp_km']}x{s['science_orbit']['ha_km']} km ({s['science_orbit']['period_min']} min), "
        f"Final={s['final_mass_kg']} kg (margin {s['propellant_margin_kg']} kg)",
        flush=True,
    )

    fm_ref = HPOPForceModel(ephem, eg, mg, res.sc_config, ForceModelConfig(central_body="venus"))
    traj_csv = ROOT / "outputs" / "trajectories" / "MAGELLAN_full.csv"
    export_inner_planet_trajectory_csv(
        res.segments, fm_ref, traj_csv, target_body="venus", max_points_per_phase=2500
    )

    # Export CCSDS OEM v2.0 in Venus-centered frame for orbital phase (or Sun-centered cruise)
    # Include the full heliocentric trajectory projected cleanly as Sun-centered for OEM continuity
    sun_segs = []
    from lunar_hpop.propagator import PropagationSegment
    for seg, nf in res.segments:
        if nf == "sun":
            sun_segs.append(seg)
        elif nf == "earth":
            r_list, v_list = [], []
            for j, r, v in zip(seg.jd_tdb, seg.r_km, seg.v_kms):
                re_h, ve_h = ephem.earth_heliocentric_state(float(j))
                r_list.append(r + re_h)
                v_list.append(v + ve_h)
            sun_segs.append(PropagationSegment(
                phase=seg.phase, jd_tdb=seg.jd_tdb,
                r_km=np.asarray(r_list), v_kms=np.asarray(v_list), mass_kg=seg.mass_kg,
            ))
        elif nf == "venus":
            r_list, v_list = [], []
            for j, r, v in zip(seg.jd_tdb, seg.r_km, seg.v_kms):
                rv_h, vv_h = ephem.venus_heliocentric_state(float(j))
                r_list.append(r + rv_h)
                v_list.append(v + vv_h)
            sun_segs.append(PropagationSegment(
                phase=seg.phase, jd_tdb=seg.jd_tdb,
                r_km=np.asarray(r_list), v_kms=np.asarray(v_list), mass_kg=seg.mass_kg,
            ))

    oem_path = ROOT / "outputs" / "oem" / "MAGELLAN.oem"
    export_ccsds_oem(sun_segs, oem_path, res.name_en, s["cospar_id"], center_name="SUN")

    png_path = ROOT / "outputs" / "figures" / "MAGELLAN_overview.png"
    plot_magellan(res, ephem, png_path)

    out_json = ROOT / "outputs" / "magellan_summary.json"
    out_json.write_text(json.dumps(s, ensure_ascii=False, indent=2), encoding="utf-8")

    rep_md = ROOT / "outputs" / "reports" / "magellan_summary.md"
    write_markdown_report(s, rep_md)
    print(f"[EXPORTED] {traj_csv}, {oem_path}, {png_path}, {out_json}, {rep_md}", flush=True)


if __name__ == "__main__":
    main()
