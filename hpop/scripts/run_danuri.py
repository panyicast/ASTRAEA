#!/usr/bin/env python3
"""Run Danuri (KPLO) full-lifecycle HPOP reconstruction and export CSV, OEM, summary & plot."""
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

from lunar_hpop.constants import R_MOON
from lunar_hpop.danuri_mission import reconstruct_danuri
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

    try:
        res = reconstruct_danuri(ephem, eg, mg)

        csv_path = traj_dir / "DANURI_full.csv"
        oem_path = oem_dir / "DANURI.oem"
        export_trajectory_csv(res.segments, _FmProxy(ephem), csv_path, max_points_per_phase=2500)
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
        (out_dir / "danuri_summary.json").write_text(
            json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8"
        )

        # Overview figure (Geocentric BLT + Selenocentric LOI)
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5.5), dpi=140)
        fig.patch.set_facecolor("#0b1020")
        for ax in (ax1, ax2):
            ax.set_facecolor("#0b1020")
            ax.tick_params(colors="#cbd5e1")
            for sp in ax.spines.values():
                sp.set_color("#334155")

        for seg in res.segments:
            r = seg.r_km / 1e6
            ax1.plot(r[:, 0], r[:, 1], lw=1.2, label=seg.phase)
        ax1.scatter([0], [0], color="#38bdf8", s=40, zorder=5)
        ax1.set_title("Danuri (KPLO) BLT / WSB Transfer (EME2000, M km)", color="#f8fafc")
        ax1.set_xlabel("X (M km)", color="#cbd5e1")
        ax1.set_ylabel("Y (M km)", color="#cbd5e1")
        ax1.set_aspect("equal", "box")

        for seg in res.segments:
            if "lunar" in seg.phase or "loi" in seg.phase:
                rm = np.array([ephem.moon_geocentric_state(float(j))[0] for j in seg.jd_tdb])
                r_rel = (seg.r_km - rm) / 1e3
                ax2.plot(r_rel[:, 0], r_rel[:, 2], lw=1.0, label=seg.phase)
        moon_circle = plt.Circle((0, 0), R_MOON / 1e3, color="#94a3b8", alpha=0.5)
        ax2.add_patch(moon_circle)
        ax2.set_title("Danuri Selenocentric Polar Capture & 100 km Orbit (X-Z, 10^3 km)", color="#f8fafc")
        ax2.set_xlabel("X_moon (10^3 km)", color="#cbd5e1")
        ax2.set_ylabel("Z_moon (10^3 km)", color="#cbd5e1")
        ax2.set_aspect("equal", "box")
        ax2.legend(fontsize=7, facecolor="#111827", labelcolor="#e2e8f0", loc="upper right")

        plt.tight_layout()
        plt.savefig(fig_dir / "DANURI_overview.png", facecolor=fig.get_facecolor())
        plt.close(fig)

        s = res.summary
        md = [
            "# Danuri (KPLO / 韩国赏月号) HPOP 全生命周期重构摘要",
            "",
            f"- **发射时间 (UTC)**: `{res.launch_utc}` (Falcon 9 F9-169)",
            f"- **仿真时长**: `{s['total_tof_days']:.2f} 天` | **收敛状态**: `{res.converged}`",
            f"- **总 Δv**: `{s['total_dv_ms']:.2f} m/s` (3 次 LOI 合计 `{s['loi_total_dv_ms']:.2f} m/s`)",
            f"- **质量剖面**: `678.00 kg → {s['final_mass_kg']:.2f} kg` (推进剂消耗 `{s['propellant_used_kg']:.2f} kg`，余量 `{s['propellant_margin_kg']:.2f} kg`)",
            f"- **BLT 远地点**: `{s['blt_apogee_km']:,.1f} km` (日地 L1 WSB)",
            f"- **最终极轨科学轨**: `{s['loi4']['hp_km']} × {s['loi4']['ha_km']} km`, 倾角 `{s['loi4']['inc_deg']}°`, 周期 `{s['loi4']['period_h']*60:.1f} min`",
        ]
        (rep_dir / "danuri_summary.md").write_text("\n".join(md) + "\n", encoding="utf-8")
        print(f"\n[DONE] DANURI exported -> {csv_path}")
        print(json.dumps(summary, ensure_ascii=False, indent=2))
    finally:
        ephem.close()


if __name__ == "__main__":
    main()
