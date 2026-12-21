#!/usr/bin/env python3
"""Run full-lifecycle HPOP orbital reconstruction for P0 US Lunar Missions:
  1. Clementine (DSPSE, 1994-004A)
  2. Lunar Prospector (1998-001A)
  3. GRAIL (Ebb 2011-046A & Flow 2011-046B)
  4. LADEE (2013-047A)

Exports standardized 21-column CSV trajectories (compatible with webui/build_data.py),
CCSDS OEM v2.0 ephemerides, 4-panel engineering summary figures,
and JSON/Markdown verification reports.
"""
from __future__ import annotations

import csv
import json
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterable

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HPOP_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = HPOP_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from lunar_hpop.constants import R_EARTH, R_MOON
from lunar_hpop.ephemeris import DE440Ephemeris
from lunar_hpop.gravity import SphericalHarmonicsGravity
from lunar_hpop.missions import MissionResult
from lunar_hpop.propagator import PropagationSegment
from lunar_hpop.time_frames import jd_tdb_to_utc_iso
from lunar_hpop.us_lunar_missions import (
    run_clementine_mission,
    run_grail_mission,
    run_ladee_mission,
    run_lunar_prospector_mission,
)


def _flatten_segments(segments: Iterable[PropagationSegment], ephem: DE440Ephemeris) -> list[dict]:
    rows: list[dict] = []
    last_jd = -1e18
    for seg in segments:
        n = len(seg.jd_tdb)
        for i in range(n):
            jd = float(seg.jd_tdb[i])
            if jd <= last_jd + 1e-10:
                continue
            last_jd = jd
            r = seg.r_km[i]
            v = seg.v_kms[i]
            m = float(seg.mass_kg[i])
            rm, vm = ephem.moon_geocentric_state(jd)
            rl = r - rm
            vl = v - vm
            re_dist = float(np.linalg.norm(r))
            rm_dist = float(np.linalg.norm(rl))

            # Earth-Moon rotating (synodic) frame centered at Earth
            rm_norm = float(np.linalg.norm(rm))
            x_hat = rm / rm_norm if rm_norm > 0 else np.array([1.0, 0.0, 0.0])
            h_vec = np.cross(rm, vm)
            h_norm = float(np.linalg.norm(h_vec))
            z_hat = h_vec / h_norm if h_norm > 0 else np.array([0.0, 0.0, 1.0])
            y_hat = np.cross(z_hat, x_hat)
            r_syn = np.array([float(np.dot(r, x_hat)), float(np.dot(r, y_hat)), float(np.dot(r, z_hat))])

            rows.append({
                "epoch_utc": jd_tdb_to_utc_iso(jd),
                "jd_tdb": f"{jd:.8f}",
                "phase": seg.phase,
                "mass_kg": f"{m:.4f}",
                "x_eme2000_km": f"{r[0]:.6f}",
                "y_eme2000_km": f"{r[1]:.6f}",
                "z_eme2000_km": f"{r[2]:.6f}",
                "vx_eme2000_kms": f"{v[0]:.8f}",
                "vy_eme2000_kms": f"{v[1]:.8f}",
                "vz_eme2000_kms": f"{v[2]:.8f}",
                "x_lci_km": f"{rl[0]:.6f}",
                "y_lci_km": f"{rl[1]:.6f}",
                "z_lci_km": f"{rl[2]:.6f}",
                "vx_lci_kms": f"{vl[0]:.8f}",
                "vy_lci_kms": f"{vl[1]:.8f}",
                "vz_lci_kms": f"{vl[2]:.8f}",
                "x_synodic_km": f"{r_syn[0]:.6f}",
                "y_synodic_km": f"{r_syn[1]:.6f}",
                "z_synodic_km": f"{r_syn[2]:.6f}",
                "r_earth_km": f"{re_dist:.4f}",
                "r_moon_km": f"{rm_dist:.4f}",
            })
    return rows


def _write_csv(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "epoch_utc", "jd_tdb", "phase", "mass_kg",
        "x_eme2000_km", "y_eme2000_km", "z_eme2000_km",
        "vx_eme2000_kms", "vy_eme2000_kms", "vz_eme2000_kms",
        "x_lci_km", "y_lci_km", "z_lci_km",
        "vx_lci_kms", "vy_lci_kms", "vz_lci_kms",
        "x_synodic_km", "y_synodic_km", "z_synodic_km",
        "r_earth_km", "r_moon_km",
    ]
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(rows)


def _write_oem(path: Path, object_name: str, object_id: str, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    now_iso = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    t_start = rows[0]["epoch_utc"].rstrip("Z")
    t_stop = rows[-1]["epoch_utc"].rstrip("Z")
    with path.open("w", encoding="utf-8") as f:
        f.write("CCSDS_OEM_VERS = 2.0\n")
        f.write(f"CREATION_DATE  = {now_iso}\n")
        f.write("ORIGINATOR     = LUNAR_HPOP\n\n")
        f.write("META_START\n")
        f.write(f"OBJECT_NAME    = {object_name}\n")
        f.write(f"OBJECT_ID      = {object_id}\n")
        f.write("CENTER_NAME    = EARTH\n")
        f.write("REF_FRAME      = EME2000\n")
        f.write("TIME_SYSTEM    = UTC\n")
        f.write(f"START_TIME     = {t_start}\n")
        f.write(f"STOP_TIME      = {t_stop}\n")
        f.write("INTERPOLATION  = HERMITE\n")
        f.write("INTERPOLATION_DEGREE = 7\n")
        f.write("META_STOP\n\n")
        for row in rows:
            t = row["epoch_utc"].rstrip("Z")
            f.write(
                f"{t} {row['x_eme2000_km']} {row['y_eme2000_km']} {row['z_eme2000_km']} "
                f"{row['vx_eme2000_kms']} {row['vy_eme2000_kms']} {row['vz_eme2000_kms']}\n"
            )


def _plot_mission(res: MissionResult, ephem: DE440Ephemeris, out_png: Path) -> None:
    out_png.parent.mkdir(parents=True, exist_ok=True)
    jd_all = np.concatenate([s.jd_tdb for s in res.segments])
    r_all = np.vstack([s.r_km for s in res.segments])
    m_all = np.concatenate([s.mass_kg for s in res.segments])
    t_days = jd_all - jd_all[0]

    rm_all = np.array([ephem.moon_geocentric_state(float(jd))[0] for jd in jd_all])
    r_lci = r_all - rm_all
    alt_moon = np.linalg.norm(r_lci, axis=1) - R_MOON

    fig, axes = plt.subplots(2, 2, figsize=(13, 9.5), dpi=160)
    fig.patch.set_facecolor("#0b1020")
    for ax in axes.flat:
        ax.set_facecolor("#11192e")
        ax.tick_params(colors="#cbd5e1", labelsize=9)
        for sp in ax.spines.values():
            sp.set_color("#334155")
        ax.grid(True, color="#1e293b", linestyle="--", alpha=0.6)

    ax = axes[0, 0]
    ax.plot(r_all[:, 0] / 1e3, r_all[:, 1] / 1e3, color="#38bdf8", lw=1.1, label=res.name_en)
    if res.branches:
        for br in res.branches:
            rb = np.vstack([s.r_km for s in br.segments])
            ax.plot(rb[:, 0] / 1e3, rb[:, 1] / 1e3, color=br.color or "#f59e0b", lw=0.9, alpha=0.85, label=br.name_en)
    ax.plot(rm_all[:, 0] / 1e3, rm_all[:, 1] / 1e3, color="#94a3b8", lw=0.7, ls=":", label="Moon Orbit")
    ax.scatter([0], [0], color="#22c55e", s=45, zorder=5, label="Earth")
    ax.set_title("Geocentric Transfer (EME2000 X-Y)", color="#f8fafc", fontsize=11, fontweight="bold")
    ax.set_xlabel("X (×10³ km)", color="#cbd5e1")
    ax.set_ylabel("Y (×10³ km)", color="#cbd5e1")
    ax.set_aspect("equal", adjustable="datalim")
    ax.legend(facecolor="#0f172a", edgecolor="#334155", labelcolor="#e2e8f0", fontsize=8)

    ax = axes[0, 1]
    lunar_mask = alt_moon < 12000.0
    if np.any(lunar_mask):
        ax.plot(r_lci[lunar_mask, 0], r_lci[lunar_mask, 2], color="#38bdf8", lw=0.9, label="Primary LCI")
    if res.branches:
        for br in res.branches:
            jdb = np.concatenate([s.jd_tdb for s in br.segments])
            rb = np.vstack([s.r_km for s in br.segments])
            rmb = np.array([ephem.moon_geocentric_state(float(jd))[0] for jd in jdb])
            rlb = rb - rmb
            mb = (np.linalg.norm(rlb, axis=1) - R_MOON) < 12000.0
            if np.any(mb):
                ax.plot(rlb[mb, 0], rlb[mb, 2], color=br.color or "#f59e0b", lw=0.75, alpha=0.8, label=br.name_en)
    moon_circle = plt.Circle((0, 0), R_MOON, color="#94a3b8", alpha=0.35, label="Moon (R=1737.4 km)")
    ax.add_patch(moon_circle)
    ax.set_title("Selenocentric Capture & Science Orbits (LCI X-Z)", color="#f8fafc", fontsize=11, fontweight="bold")
    ax.set_xlabel("X_LCI (km)", color="#cbd5e1")
    ax.set_ylabel("Z_LCI (km)", color="#cbd5e1")
    ax.set_aspect("equal", adjustable="datalim")
    ax.legend(facecolor="#0f172a", edgecolor="#334155", labelcolor="#e2e8f0", fontsize=8)

    ax = axes[1, 0]
    ax.plot(t_days, np.maximum(alt_moon, 0.1), color="#a78bfa", lw=1.1)
    ax.set_yscale("log")
    ax.set_title("Lunar Altitude Profile", color="#f8fafc", fontsize=11, fontweight="bold")
    ax.set_xlabel("Mission Elapsed Time (days)", color="#cbd5e1")
    ax.set_ylabel("Altitude above Moon (km, log)", color="#cbd5e1")

    ax = axes[1, 1]
    ax.plot(t_days, m_all, color="#34d399", lw=1.4, label="Propellant + Bus Mass")
    ax.axhline(res.sc_config.dry_mass_kg, color="#f87171", ls="--", lw=1.2, label=f"Dry Mass ({res.sc_config.dry_mass_kg:.1f} kg)")
    ax.set_title("7D Variable-Mass Propellant Consumption", color="#f8fafc", fontsize=11, fontweight="bold")
    ax.set_xlabel("Mission Elapsed Time (days)", color="#cbd5e1")
    ax.set_ylabel("Spacecraft Mass (kg)", color="#cbd5e1")
    ax.legend(facecolor="#0f172a", edgecolor="#334155", labelcolor="#e2e8f0", fontsize=8)

    fig.suptitle(
        f"{res.name_en} ({res.object_id}) — Full-Lifecycle HPOP Reconstruction (DE440s + 8×8 Gravity)",
        color="#f8fafc", fontsize=13, fontweight="bold", y=0.98,
    )
    plt.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(out_png, dpi=160, facecolor=fig.get_facecolor())
    plt.close(fig)


def main() -> None:
    data_dir = HPOP_ROOT / "data"
    out_dir = HPOP_ROOT / "outputs"
    traj_dir = out_dir / "trajectories"
    fig_dir = out_dir / "figures"

    ephem = DE440Ephemeris(data_dir / "ephemeris" / "de440s.bsp")
    earth_grav = SphericalHarmonicsGravity.from_json(data_dir / "gravity" / "earth_gravity.json")
    moon_grav = SphericalHarmonicsGravity.from_json(data_dir / "gravity" / "moon_gravity.json")

    runners = [
        ("CLEMENTINE", run_clementine_mission),
        ("LUNAR_PROSPECTOR", run_lunar_prospector_mission),
        ("GRAIL", run_grail_mission),
        ("LADEE", run_ladee_mission),
    ]

    all_summaries: list[dict] = []
    md_lines = [
        "# US Lunar Missions HPOP Reconstruction Summary",
        "",
        "Unified Force Model: JPL DE440s + Earth EGM96 8×8 + Moon LP165P 8×8 + Sun/Venus/Mars/Jupiter/Saturn + Dual-Cone SRP + US76 Drag + 1PN Relativity (`DOP853`, 7D Finite Burn).",
        "",
        "| Mission | Object ID | Launch UTC | Total ΔV (m/s) | Propellant (kg) | Final / Dry Mass (kg) | Converged |",
        "| :--- | :--- | :--- | ---: | ---: | ---: | :---: |",
    ]

    for mid, fn in runners:
        t0 = time.time()
        res = fn(ephem, earth_grav, moon_grav)
        dt = time.time() - t0
        print(f"[{mid}] converged={res.converged} ({dt:.1f}s) | final_mass={res.summary['final_mass_kg']} / {res.summary['dry_mass_kg']} kg")

        rows = _flatten_segments(res.segments, ephem)
        _write_csv(traj_dir / f"{mid}_full.csv", rows)
        _write_oem(traj_dir / f"{mid}_full.oem", res.name_en, res.object_id, rows)

        for br in res.branches:
            b_rows = _flatten_segments(br.segments, ephem)
            _write_csv(traj_dir / f"{mid}__{br.branch_id}.csv", b_rows)

        _plot_mission(res, ephem, fig_dir / f"{mid}_full.png")

        summary_entry = dict(res.summary)
        summary_entry["object_id"] = res.object_id
        summary_entry["runtime_s"] = round(dt, 2)
        summary_entry["maneuvers"] = [
            {
                "name": m.name,
                "engine_name": m.engine_name,
                "thrust_n": round(m.thrust_n, 2),
                "isp_s": round(m.isp_s, 1),
                "ignition_utc": m.ignition_utc,
                "cutoff_utc": m.cutoff_utc,
                "burn_duration_s": round(m.burn_duration_s, 2),
                "dv_mag_ms": round(m.dv_mag_ms, 2),
                "gravity_loss_ms": round(float(getattr(m, "gravity_loss_ms", 0.0)), 2),
                "propellant_used_kg": round(m.mass_before_kg - m.mass_after_kg, 2),
                "mass_before_kg": round(m.mass_before_kg, 2),
                "mass_after_kg": round(m.mass_after_kg, 2),
            }
            for m in res.maneuvers
        ]
        all_summaries.append(summary_entry)

        md_lines.append(
            f"| {res.name_en} | `{res.object_id}` | {res.launch_utc} | "
            f"{res.summary['spacecraft_dv_ms']:.2f} | {res.summary['propellant_used_kg']:.2f} | "
            f"{res.summary['final_mass_kg']:.2f} / {res.summary['dry_mass_kg']:.1f} | "
            f"{'PASS' if res.converged else 'FAIL'} |"
        )

        assert res.converged, f"{mid} failed convergence check: {res.summary}"
        assert res.summary["final_mass_kg"] > res.summary["dry_mass_kg"], f"{mid} mass violated dry floor!"

    (out_dir / "us_lunar_summary.json").write_text(
        json.dumps(all_summaries, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    (out_dir / "us_lunar_summary.md").write_text("\n".join(md_lines) + "\n", encoding="utf-8")
    print("\nALL 4 US LUNAR MISSIONS CONVERGED AND EXPORTED SUCCESSFULLY.")


if __name__ == "__main__":
    main()
