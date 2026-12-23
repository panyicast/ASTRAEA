"""Refresh published mission facts from existing ledgers and samples, never re-integrate trajectories.

Usage: python webui/sync_mission_metadata.py [--check].  Safe to repeat.  Missing input is an error.
"""
from pathlib import Path
import argparse
import json
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "hpop" / "src"))
from lunar_hpop.atlas_metadata import china_metrics, horizons_report, launch_registry, wave_dates
from lunar_hpop.time_frames import utc_to_jd_tdb


def read(p):
    return json.loads(p.read_text(encoding="utf-8"))


def ledger_burns(ledger):
    out = []
    for raw in ledger["maneuvers"]:
        b = dict(raw)
        b["jd"] = b.get("jd_tdb") or round(float(utc_to_jd_tdb(b["ignition_utc"])), 7)
        if "mass_before_kg" not in b and "mass_after_kg" in b:
            b["mass_before_kg"] = round(b["mass_after_kg"] + b["propellant_used_kg"], 2)
        out.append(b)
    return out


def sync(check=False):
    changed = []
    out = ROOT / "hpop" / "outputs"
    data = ROOT / "webui" / "data"
    def update(path, before, after, compact=False):
        if before == after: return
        changed.append(str(path.relative_to(ROOT)))
        if not check:
            if path.read_text(encoding="utf-8") != before:
                raise RuntimeError(f"Concurrent change: {path}")
            path.write_text(after, encoding="utf-8", newline="")
    def save(path, old, new, compact=False):
        if old == new: return
        before = path.read_text("utf-8")
        if json.loads(before) != old: raise RuntimeError(f"Concurrent change: {path}")
        after = json.dumps(new, ensure_ascii=False, **({"separators":(",",":")} if compact else {"indent":2}))
        update(path, before, after)
    from copy import deepcopy
    all_path = out / "mission_summary.json"
    old_ledgers = read(all_path)
    ledgers = deepcopy(old_ledgers)
    by_id = {s["mission_id"]: s for s in ledgers}
    ce6 = by_id["10_CE6"]
    ce6["propellant_used_kg"] = round(sum(b["propellant_used_kg"] for b in ce6["maneuvers"]), 2)
    save(all_path, old_ledgers, ledgers)
    by_id["07_CE5"] = read(out / "ce5_full_summary.json")
    path = data / "catalog.json"
    old_catalog = read(path)
    catalog = deepcopy(old_catalog)
    cats = {m["mission_id"]: m for m in catalog["missions"]}
    for mid in sorted(set(launch_registry()) | set(by_id) | {"ARTEMIS_1","ARTEMIS_2","LRO","LCROSS","CAPSTONE"}):
        if mid not in cats:
            if mid in {"ARTEMIS_2","LCROSS"}: continue
            raise ValueError(f"Missing catalog mission: {mid}")
        file = data / "missions" / (mid + ".json")
        old = read(file)
        # Copy only changed subtrees; trajectory arrays are read-only here.
        pkg = dict(old)
        cat = cats[mid]
        if mid in launch_registry():
            start, end = (pkg["trajectory"]["utc"][i] for i in (0,-1))
            epochs = wave_dates(mid,start,end)
            summary_file = out / (mid.lower() + "_summary.json")
            original_summary = read(summary_file)
            summary = dict(original_summary)
            summary.update(epochs, end_utc=end)
            save(summary_file, original_summary, summary)
            report = out / "reports" / (mid.lower() + "_summary.md")
            before = report.read_text("utf-8")
            update(report, before, horizons_report(summary, before))
            year = int(epochs["launch_utc"][:4])
            old_year = pkg.get("year")
            pkg.update(epochs,year=year)
            cat.update(epochs,year=year)
            if old_year != year:
                pkg["description_cn"] = pkg.get("description_cn","").replace(
                    "，" + str(old_year) + "）：基于 DE440s", "，" + str(year) + "）：基于 DE440s", 1)
        if mid in by_id:
            ledger = by_id[mid]
            pkg["metrics"] = dict(old["metrics"])
            pkg["maneuvers"] = ledger_burns(ledger)
            m = china_metrics(pkg, ledger)
            pkg["converged"] = bool(ledger["converged"])
            cat.update({k:m[k] for k in ("total_dv_ms","spacecraft_dv_ms","carrier_dv_ms","tof_days","metric_scope")})
            cat.update(converged=pkg["converged"], all_branch_span_days=m["all_branch_coverage"]["span_days"])
        if mid in {"ARTEMIS_1","ARTEMIS_2","LRO","LCROSS","CAPSTONE"}:
            for k in ("total_dv_ms","spacecraft_dv_ms"): cat[k] = pkg["metrics"][k]
        save(file,old,pkg,True)
    save(path,old_catalog,catalog)
    print(f"{len(changed)} metadata files {'need updating' if check else 'updated'}")
    return changed


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check",action="store_true")
    args = ap.parse_args()
    changed = sync(args.check)
    if args.check and changed: sys.exit(1)

