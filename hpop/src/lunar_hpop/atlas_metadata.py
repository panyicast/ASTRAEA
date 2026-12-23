"""Mission facts and metric definitions shared by reconstruction and web exporters."""
from __future__ import annotations

from datetime import datetime
from functools import lru_cache
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]


@lru_cache(maxsize=1)
def launch_registry():
    return json.loads((ROOT / "hpop" / "data" / "horizons_launch_epochs.json").read_text("utf-8"))


def wave_dates(mid, start, end):
    """Never substitute an ephemeris endpoint for a historical launch event."""
    entry = launch_registry()[mid]
    return {"launch_utc": entry["launch_utc"], "launch_source": entry["source"],
            "trajectory_start_utc": start, "trajectory_end_utc": end}


def china_metrics(package, ledger):
    """Primary propulsive ledger; multi-branch figures are never obtained by summing durations."""
    burns = ledger["maneuvers"]
    primary = package["trajectory"]
    branches = [b["trajectory"] for b in package.get("branches", []) if b.get("trajectory")]
    primary_start, primary_end = primary["utc"][0], primary["utc"][-1]
    start = min(t["utc"][0] for t in [primary, *branches])
    end = max(t["utc"][-1] for t in [primary, *branches])
    days = lambda a, b: round((datetime.fromisoformat(b.replace("Z", "+00:00")) -
                                datetime.fromisoformat(a.replace("Z", "+00:00"))).total_seconds()/86400, 4)
    carrier = sum(b["dv_mag_ms"] for b in burns if b.get("attitude_law") == "CARRIER_INJECTION")
    own = sum(b["dv_mag_ms"] for b in burns if b.get("attitude_law") != "CARRIER_INJECTION")
    propellant = sum(b["propellant_used_kg"] for b in burns)
    m = package["metrics"]
    residual = m["mass_initial_kg"] - m["mass_final_kg"] - propellant
    # The reported mass drop may include stage changes; do not claim an independently measured separation.
    m.update(metric_scope="primary_trajectory", tof_days=days(primary_start, primary_end),
             total_dv_ms=round(own+carrier, 1), spacecraft_dv_ms=round(own, 1),
             carrier_dv_ms=round(carrier, 1), propellant_used_kg=round(propellant, 1),
             net_nonpropulsive_mass_change_kg=round(residual, 1))
    package.update(trajectory_start_utc=primary_start, trajectory_end_utc=primary_end)
    m["all_branch_coverage"] = {"start_utc": start, "end_utc": end, "span_days": days(start,end)}
    if package["mission_id"] == "04_CE5T1":
        # The published mission totals include the extended service-module branch, unlike the primary burns.
        m["mission_with_extension"] = {k: ledger[k] for k in
                                       ("total_dv_ms","spacecraft_dv_ms","propellant_used_kg","total_mission_days")}
    return m



def horizons_report(summary, previous=""):
    """Replace generated facts but retain any additional notes in the document."""
    s = summary
    v = s["horizons_validation"]
    q = chr(96)
    facts = {
        "批次": f'{q}{s["batch"]}{q} | **COSPAR ID**: {q}{s["cospar_id"]}{q} | **Horizons ID**: {q}{s["horizons_id"]}{q}',
        "发射时间": f'{q}{s["launch_utc"]}{q}（{s["launch_source"]}）',
        "覆盖时间窗": f'{q}{s["trajectory_start_utc"]}{q} → {q}{s["trajectory_end_utc"]}{q} ({q}{s["total_tof_days"]:.2f}{q} 天)',
        "中心体": f'{q}{s["center"]}{q} | **分段弧数**: {q}{v["n_arcs"]}{q} | **质量**: {q}{s["initial_mass_kg"]} kg{q} → {q}{s["final_mass_kg"]:.2f} kg{q} (干重 {q}{s["dry_mass_kg"]} kg{q})',
        "弧段终端误差 vs JPL Horizons": f'POS RMSE {q}{v["arc_pos_rmse_km"]} km{q} (max {q}{v["arc_pos_max_km"]} km{q}), VEL RMSE {q}{v["arc_vel_rmse_ms"]} m/s{q} (max {q}{v["arc_vel_max_ms"]} m/s{q})',
    }
    lines = previous.splitlines() if previous else [f'# {s["name_cn"]} ({s["name_en"]}) HPOP 轨道重构与 Horizons 实测对比', ""]
    for label, value in facts.items():
        prefix = f"- **{label}**: "
        row = next((i for i,line in enumerate(lines) if line.startswith(prefix)), None)
        if row is not None:
            lines[row] = prefix + value
        elif label == "发射时间":
            row = next((i for i,line in enumerate(lines) if line.startswith("- **覆盖时间窗")), len(lines))
            lines.insert(row, prefix + value)
        else:
            lines.append(prefix + value)
    return "\n".join(lines) + "\n"

