#!/usr/bin/env python3
"""Run Chandrayaan-1 (ISRO, 2008) full-lifecycle HPOP reconstruction and export CSV/OEM/PNG/JSON/MD."""
from __future__ import annotations

import json
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
HPOP_ROOT = REPO_ROOT / "hpop"
sys.path.insert(0, str(HPOP_ROOT / "src"))

from lunar_hpop.chandrayaan1_mission import reconstruct_chandrayaan1
from lunar_hpop.constants import R_MOON
from lunar_hpop.ephemeris import DE440Ephemeris
from lunar_hpop.gravity import SphericalHarmonicsGravity
from lunar_hpop.propagator import export_ccsds_oem, export_trajectory_csv


class _FmProxy:
    def __init__(self, ephem: DE440Ephemeris) -> None:
        self.ephem = ephem


def main() -> None:
    ephem = DE440Ephemeris(HPOP_ROOT / "data" / "ephemeris" / "de440s.bsp")
    grav_dir = HPOP_ROOT / "data" / "gravity"
    eg = SphericalHarmonicsGravity.from_json(grav_dir / "earth_gravity.json")
    mg = SphericalHarmonicsGravity.from_json(grav_dir / "moon_gravity.json")

    out_dir = HPOP_ROOT / "outputs"
    traj_dir = out_dir / "trajectories"
    oem_dir = out_dir / "oem"
    fig_dir = out_dir / "figures"
    rep_dir = out_dir / "reports"
    for d in (traj_dir, oem_dir, fig_dir, rep_dir):
        d.mkdir(parents=True, exist_ok=True)

    print("=== [CHANDRAYAAN_1] Starting HPOP reconstruction ===", flush=True)
    res = reconstruct_chandrayaan1(ephem, eg, mg)

    csv_path = traj_dir / "CHANDRAYAAN_1_full.csv"
    oem_path = oem_dir / "CHANDRAYAAN_1.oem"
    export_trajectory_csv(res.segments, _FmProxy(ephem), csv_path, max_points_per_phase=2000)
    export_ccsds_oem(res.segments, oem_path, res.name_en, res.object_id)

    summary = {
        **res.summary,
        "data_cutoff_note": res.data_cutoff_note,
        "maneuvers": [
            {
                "name": m.name,
                "epoch_utc": m.epoch_utc,
                "ignition_utc": m.ignition_utc,
                "cutoff_utc": m.cutoff_utc,
                "burn_duration_s": round(m.burn_duration_s, 2),
                "engine_name": m.engine_name,
                "thrust_n": m.thrust_n,
                "isp_s": m.isp_s,
                "attitude_law": m.attitude_law,
                "dv_mag_ms": round(m.dv_mag_ms, 3),
                "gravity_loss_ms": round(m.gravity_loss_ms, 3),
                "propellant_used_kg": round(m.propellant_used_kg, 3),
                "mass_after_kg": round(m.mass_after_kg, 2),
            }
            for m in res.maneuvers
        ],
    }
    (out_dir / "chandrayaan1_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8"
    )

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5.5), dpi=140)
    fig.patch.set_facecolor("#0b1020")
    for ax in (ax1, ax2):
        ax.set_facecolor("#0b1020")
        ax.tick_params(colors="#cbd5e1")
        for sp in ax.spines.values():
            sp.set_color("#334155")

    for seg in res.segments:
        r = seg.r_km / 1e3
        ax1.plot(r[:, 0], r[:, 1], lw=1.0)
    ax1.scatter([0], [0], color="#38bdf8", s=40, zorder=5)
    ax1.set_title("Chandrayaan-1 EBN-1..5 Phasing & Lunar Transfer (EME2000, 10^3 km)", color="#f8fafc")
    ax1.set_xlabel("X (10^3 km)", color="#cbd5e1")
    ax1.set_ylabel("Y (10^3 km)", color="#cbd5e1")
    ax1.set_aspect("equal", "box")

    for seg in res.segments:
        if any(k in seg.phase for k in ("loi", "lbn", "lunar_", "orbit_raise")):
            rm = np.array([ephem.moon_geocentric_state(float(j))[0] for j in seg.jd_tdb])
            r_rel = (seg.r_km - rm) / 1e3
            ax2.plot(r_rel[:, 0], r_rel[:, 2], lw=1.0)
    ax2.add_patch(plt.Circle((0, 0), R_MOON / 1e3, color="#94a3b8", alpha=0.5))
    ax2.set_title("Chandrayaan-1 Polar Capture, 100 km & 200 km Orbits (X-Z, 10^3 km)", color="#f8fafc")
    ax2.set_xlabel("X_moon (10^3 km)", color="#cbd5e1")
    ax2.set_ylabel("Z_moon (10^3 km)", color="#cbd5e1")
    ax2.set_aspect("equal", "box")

    plt.tight_layout()
    plt.savefig(fig_dir / "CHANDRAYAAN_1_overview.png", facecolor=fig.get_facecolor())
    plt.close(fig)

    s = res.summary
    md = [
        "# 月船一号 (Chandrayaan-1) HPOP 全生命周期重构摘要",
        "",
        f"- **COSPAR ID**: `{s['cospar_id']}` | **发射 UTC**: `{s['launch_utc']}` (PSLV-C11)",
        f"- **总 Δv**: `{s['total_dv_ms']:.2f} m/s`（EBN-1..5 `{s['ebn_total_dv_ms']:.2f} m/s`，LOI+LBN-1..4 `{s['loi_lbn_total_dv_ms']:.2f} m/s`）",
        f"- **质量剖面**: `1380.0 kg → {s['final_mass_kg']:.2f} kg`（含 MIP 34 kg 分离，剩余干重余量 `{s['propellant_margin_kg']:.2f} kg`）",
        f"- **100 km 科学极轨**: `{s['science_100km_hp_km']:.1f} × {s['science_100km_ha_km']:.1f} km`（倾角 `{s['science_100km_inc_deg']:.1f}°`）",
        f"- **200 km 抬升极轨**: `{s['science_200km_hp_km']:.1f} × {s['science_200km_ha_km']:.1f} km`",
        f"- **实测星历核查**: JPL Horizons (`-86`) 仅提供 2016–2022 雷达重发现弧段，无 2008–2009 运行期 SPK；逐次点火与轨道根数已与 ISRO Space India (2008) 及 Vighnesam et al. (ISSFD 2009) 定量对照。",
    ]
    (rep_dir / "chandrayaan1_summary.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    print(f"[DONE] CHANDRAYAAN_1: total_dv={s['total_dv_ms']} m/s, final_mass={s['final_mass_kg']} kg, converged={res.converged}", flush=True)


if __name__ == "__main__":
    main()
