"""Scientific trajectory visualization for single missions and 10-mission overview."""

from __future__ import annotations

import pathlib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .constants import R_EARTH, R_MOON
from .ephemeris import DE440Ephemeris
from .missions import MissionResult
from .time_frames import eme2000_to_synodic

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

PHASE_COLORS = {
    "phasing_16h": "#7f8c8d",
    "phasing_24h": "#95a5a6",
    "phasing_48h": "#6c7a89",
    "anomalous_stranded_orbit": "#e74c3c",
    "rescue_phasing_orbit": "#e67e22",
    "dro_transfer_leg": "#2980b9",
    "translunar_pre_tcm": "#2980b9",
    "translunar_transfer": "#1f77b4",
    "free_return_figure8": "#8e44ad",
    "moon_to_L2_transfer": "#16a085",
    "L2_Halo_orbit": "#d35400",
    "lunar_DRO_orbit": "#27ae60",
    "lunar_capture_1": "#e67e22",
    "lunar_capture_2": "#f39c12",
    "operational_lunar_orbit": "#c0392b",
    "pre_descent_coast": "#c0392b",
    "descent_prep_orbit": "#8e44ad",
}


def _collect_arrays(res: MissionResult, ephem: DE440Ephemeris):
    r_eme, r_syn, r_lci, phases = [], [], [], []
    r_moon_eme = []
    for seg in res.segments:
        for i in range(len(seg.jd_tdb)):
            jd = float(seg.jd_tdb[i])
            r = seg.r_km[i]
            rm, vm = ephem.moon_geocentric_state(jd)
            r_eme.append(r)
            r_moon_eme.append(rm)
            r_lci.append(r - rm)
            r_syn.append(eme2000_to_synodic(r, rm, vm, center="earth"))
            phases.append(seg.phase)
    return (
        np.asarray(r_eme),
        np.asarray(r_syn),
        np.asarray(r_lci),
        np.asarray(r_moon_eme),
        phases,
    )


def plot_mission(res: MissionResult, ephem: DE440Ephemeris, out_path: str | pathlib.Path) -> None:
    """Create 3-panel mission transfer & operational orbit figure."""
    r_eme, r_syn, r_lci, r_moon_eme, phases = _collect_arrays(res, ephem)
    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.4), dpi=180)
    fig.patch.set_facecolor("white")

    # Helper to plot segmented colored curve (highlighting finite_burn phases)
    def plot_seg(ax, x_arr, y_arr, show_legend=False):
        seen = set()
        start = 0
        while start < len(phases):
            ph = phases[start]
            end = start + 1
            while end < len(phases) and phases[end] == ph:
                end += 1
            sl = slice(max(0, start - 1), end)
            is_burn = ph.startswith("finite_burn")
            color = "#ff1744" if is_burn else PHASE_COLORS.get(ph, "#34495e")
            lw = 2.6 if is_burn else 1.4
            lbl_name = "Finite-Thrust Burn" if is_burn else ph.replace("_", " ")
            lbl = lbl_name if (show_legend and lbl_name not in seen) else None
            seen.add(lbl_name)
            ax.plot(x_arr[sl], y_arr[sl], color=color, linewidth=lw, label=lbl, zorder=4 if is_burn else 2)
            start = end

    # Panel 1: Geocentric EME2000 XY
    ax1 = axes[0]
    plot_seg(ax1, r_eme[:, 0] / 1e4, r_eme[:, 1] / 1e4, show_legend=True)
    ax1.plot(r_moon_eme[:, 0] / 1e4, r_moon_eme[:, 1] / 1e4, "--", color="#7f8c8d", linewidth=1.0, label="Moon orbit")
    ax1.scatter([0], [0], color="#2c3e50", s=55, zorder=5, label="Earth")
    ax1.scatter([r_moon_eme[-1, 0] / 1e4], [r_moon_eme[-1, 1] / 1e4], color="#95a5a6", s=40, zorder=5)
    ax1.set_title("Geocentric EME2000 (X-Y)", fontsize=11, fontweight="bold")
    ax1.set_xlabel("X (10$^4$ km)")
    ax1.set_ylabel("Y (10$^4$ km)")
    ax1.set_aspect("equal", adjustable="datalim")
    ax1.grid(True, linestyle=":", alpha=0.5)
    ax1.legend(loc="best", fontsize=7.5, framealpha=0.88)

    # Panel 2: Earth-Moon Synodic (Rotating) X-Y
    ax2 = axes[1]
    plot_seg(ax2, r_syn[:, 0] / 1e4, r_syn[:, 1] / 1e4)
    d_moon_mean = float(np.mean(np.linalg.norm(r_moon_eme, axis=1))) / 1e4
    ax2.scatter([0], [0], color="#2c3e50", s=55, zorder=5, label="Earth")
    ax2.scatter([d_moon_mean], [0], color="#7f8c8d", s=45, zorder=5, label="Moon")
    if res.mission_id == "05_Queqiao":
        ax2.scatter([d_moon_mean * 1.1678], [0], marker="x", color="#d35400", s=50, label="EM L2")
    ax2.set_title("Earth-Moon Rotating (Synodic X-Y)", fontsize=11, fontweight="bold")
    ax2.set_xlabel("X$_{syn}$ (10$^4$ km)")
    ax2.set_ylabel("Y$_{syn}$ (10$^4$ km)")
    ax2.set_aspect("equal", adjustable="datalim")
    ax2.grid(True, linestyle=":", alpha=0.5)
    ax2.legend(loc="best", fontsize=7.5, framealpha=0.88)

    # Panel 3: Mission-specific close-up
    ax3 = axes[2]
    if res.mission_id == "04_CE5T1":
        # Close-up of Earth return & Moon flyby in Synodic X-Z
        plot_seg(ax3, r_syn[:, 0] / 1e4, r_syn[:, 2] / 1e4)
        ax3.scatter([0], [0], color="#2c3e50", s=55, label="Earth")
        ax3.scatter([d_moon_mean], [0], color="#7f8c8d", s=45, label="Moon")
        ax3.set_title("Earth-Moon Rotating (X-Z)", fontsize=11, fontweight="bold")
        ax3.set_xlabel("X$_{syn}$ (10$^4$ km)")
        ax3.set_ylabel("Z$_{syn}$ (10$^4$ km)")
    elif res.mission_id == "05_Queqiao":
        # L2 Halo Synodic X-Z view
        mask = np.array([p in ("moon_to_L2_transfer", "L2_Halo_orbit") for p in phases])
        ax3.plot(r_syn[mask, 0] / 1e4, r_syn[mask, 2] / 1e4, color="#d35400", linewidth=1.4, label="Halo / Transfer")
        ax3.scatter([d_moon_mean], [0], color="#7f8c8d", s=45, label="Moon")
        ax3.scatter([d_moon_mean * 1.1678], [0], marker="x", color="#c0392b", s=55, label="EM L2")
        ax3.set_title("EM L2 Southern Halo (Synodic X-Z)", fontsize=11, fontweight="bold")
        ax3.set_xlabel("X$_{syn}$ (10$^4$ km)")
        ax3.set_ylabel("Z$_{syn}$ (10$^4$ km)")
    elif res.mission_id == "08_DRO_AB":
        mask = np.array([p in ("dro_transfer_leg", "lunar_DRO_orbit") for p in phases])
        ax3.plot((r_syn[mask, 0] - d_moon_mean * 1e4) / 1e4, r_syn[mask, 1] / 1e4, color="#27ae60", linewidth=1.4, label="DRO (28 d)")
        ax3.scatter([0], [0], color="#7f8c8d", s=50, label="Moon")
        ax3.set_title("Moon-Centered Synodic DRO (28 d)", fontsize=11, fontweight="bold")
        ax3.set_xlabel("X - d$_{EM}$ (10$^4$ km)")
        ax3.set_ylabel("Y$_{syn}$ (10$^4$ km)")
    else:
        # Selenocentric LCI X-Z (clearly displays polar/prograde/retrograde/ELFO South Pole apolune!)
        mask = np.array([np.linalg.norm(r_lci[i]) < 35000.0 for i in range(len(r_lci))])
        if np.any(mask):
            ax3.plot(r_lci[mask, 0], r_lci[mask, 2], color="#c0392b", linewidth=1.2, label="Lunar Capture / Work")
        burn_mask = mask & np.array([p.startswith("finite_burn") for p in phases])
        if np.any(burn_mask):
            ax3.scatter(r_lci[burn_mask, 0], r_lci[burn_mask, 2], color="#ff1744", s=8, zorder=5, label="Finite-Burn Arc")
        theta = np.linspace(0, 2 * np.pi, 180)
        ax3.fill(R_MOON * np.cos(theta), R_MOON * np.sin(theta), color="#bdc3c7", label="Moon (R=1737.4 km)")
        ax3.set_title("Selenocentric LCI (X-Z)", fontsize=11, fontweight="bold")
        ax3.set_xlabel("X$_{LCI}$ (km)")
        ax3.set_ylabel("Z$_{LCI}$ (km)")

    ax3.set_aspect("equal", adjustable="datalim")
    ax3.grid(True, linestyle=":", alpha=0.5)
    ax3.legend(loc="best", fontsize=7.5, framealpha=0.88)

    dv_tot = res.summary.get("total_dv_ms", 0.0)
    fig.suptitle(
        f"{res.mission_id} | {res.name_cn} ({res.name_en}) — Launch: {res.launch_utc} | Total Δv = {dv_tot:.1f} m/s",
        fontsize=12.5,
        fontweight="bold",
        y=0.99,
    )
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    p = pathlib.Path(out_path)
    p.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(p, dpi=180)
    plt.close(fig)


def plot_overview(results: list[MissionResult], ephem: DE440Ephemeris, out_path: str | pathlib.Path) -> None:
    """Create 2x5 overview grid comparing all 10 reproduced transfer orbits in Synodic X-Y."""
    fig, axes = plt.subplots(2, 5, figsize=(20, 8.6), dpi=180)
    fig.patch.set_facecolor("white")

    for ax, res in zip(axes.flat, results):
        _, r_syn, _, r_moon_eme, phases = _collect_arrays(res, ephem)
        d_m = float(np.mean(np.linalg.norm(r_moon_eme, axis=1))) / 1e4
        start = 0
        while start < len(phases):
            ph = phases[start]
            end = start + 1
            while end < len(phases) and phases[end] == ph:
                end += 1
            sl = slice(max(0, start - 1), end)
            ax.plot(
                r_syn[sl, 0] / 1e4,
                r_syn[sl, 1] / 1e4,
                color="#ff1744" if ph.startswith("finite_burn") else PHASE_COLORS.get(ph, "#2c3e50"),
                linewidth=2.1 if ph.startswith("finite_burn") else 1.15,
            )
            start = end

        ax.scatter([0], [0], color="#2c3e50", s=32, zorder=5)
        ax.scatter([d_m], [0], color="#7f8c8d", s=26, zorder=5)
        status = "OK" if res.converged else "WARN"
        dv = res.summary.get("total_dv_ms", 0.0)
        ax.set_title(f"{res.mission_id}: {res.name_cn}\nΔv={dv:.0f} m/s [{status}]", fontsize=9.5, fontweight="bold")
        ax.set_xlabel("X$_{syn}$ (10$^4$ km)", fontsize=8)
        ax.set_ylabel("Y$_{syn}$ (10$^4$ km)", fontsize=8)
        ax.tick_params(labelsize=7.5)
        ax.set_aspect("equal", adjustable="datalim")
        ax.grid(True, linestyle=":", alpha=0.45)

    fig.suptitle(
        "Unified HPOP (JPL DE440s + 8×8 Earth/Moon + N-Body + SRP + Drag + 1PN) — All 10 Chinese Lunar Transfer Orbits",
        fontsize=13,
        fontweight="bold",
        y=0.985,
    )
    plt.tight_layout(rect=[0, 0, 1, 0.945])
    p = pathlib.Path(out_path)
    p.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(p, dpi=180)
    plt.close(fig)
