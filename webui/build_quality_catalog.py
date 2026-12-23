"""Build the public, per-mission evidence index from repository artifacts; no network.
Use --check in CI or after a trajectory/data rebuild.
"""
from __future__ import annotations
import argparse
from collections import Counter
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def read(p):
    return json.loads(p.read_bytes())


def coverage(traj):
    """First/last actual samples, never launch time, event dates, or mission duration."""
    jd, utc = traj.get("jd", []), traj.get("utc", [])
    if not jd or len(jd) != len(utc) or not all(map(math.isfinite, jd)) or any(
        x > y for x, y in zip(jd, jd[1:])
    ) or not utc[0] or not utc[-1]:
        raise ValueError("missing/misaligned/unordered trajectory epochs")
    return {"start_utc": utc[0], "end_utc": utc[-1], "start_jd": jd[0],
            "end_jd": jd[-1], "n_samples": len(jd)}


def no_comparison(d):
    return any(d.get(k) is False for k in (
        "compared", "has_flight_ephemeris", "public_ephemeris_available", "ephemeris_available"
    ))


def num(v):
    return type(v) in (int, float) and math.isfinite(v) and v >= 0


def legacy_arcs(node, name="reported"):
    if isinstance(node, list):
        for i, sub in enumerate(node):
            yield from legacy_arcs(sub, f"{name}.{i}")
    if not isinstance(node, dict) or no_comparison(node):
        return
    for prefix in ("", "arc_", "cruise_"):
        pk, vk = prefix+"pos_rmse_km", prefix+"vel_rmse_ms"
        if num(node.get(pk)) and num(node.get(vk)):
            a = {"arc": node.get("label", name), "status": "reported",
                 "pos_rmse_km": node[pk], "vel_rmse_ms": node[vk]}
            for dest, keys in (("n_samples", ("n_samples","overlap_points","n_points","samples")),
                               ("center", ("center",)), ("frame", ("frame",)),
                               ("sample_start_utc", ("overlap_start",)), ("sample_end_utc", ("overlap_end",))):
                for k in keys:
                    if node.get(k) is not None:
                        a[dest] = node[k]
                        break
            yield a
            break
    for k, v in node.items():
        if isinstance(v, (list, dict)):
            yield from legacy_arcs(v, str(k) if name == "reported" else f"{name}.{k}")


def reports_index(root, ids, recomputed):
    out = {}
    reports = root/"hpop/outputs"
    for p in sorted(reports.glob("*_validation.json")):
        data = read(p)
        matches = [(k, data[k]) for k in data if k in ids and isinstance(data[k], dict)]
        if not matches:
            mid = data.get("mission_id") or p.name[:-len("_validation.json")].upper()
            if mid in ids:
                matches = [(mid, data)]
        for mid, d in matches:
            if mid in out:
                raise ValueError(f"ambiguous legacy report for {mid}")
            path = p.relative_to(root).as_posix()
            arcs = list(legacy_arcs(d))
            target_only = mid == "TIANWEN_2" and "target ephemerides" in str(d.get("source","")).lower()
            if target_only:
                arcs = []
            state = "legacy_rmse" if arcs else ("target_only" if target_only else
                    "explicit_no_comparison" if no_comparison(d) else "report_without_rmse")
            out[mid] = {"grade": "B" if arcs else "C", "state": state,
                        "report": path, "arcs": arcs,
                        "source": d.get("primary_reference_source") or d.get("ephemeris_source") or d.get("source"),
                        "reference_relation": ("same_series_arc_endpoints" if arcs and num(d.get("arc_pos_rmse_km"))
                            and d.get("n_arcs") and d.get("n_horizons_pts") else "not_established"),
                        "reference_role": "destination_only" if target_only else (
                        "spacecraft_fragment" if arcs and mid == "CONTOUR" and d.get("source") == "horizons_contour_a.txt" else
                        "as_reported_not_reverified" if arcs else "not_established")}
    for p in sorted(recomputed.glob("*.json")):
        d = read(p)
        mid = d["mission_id"]
        if mid not in ids or p.stem != mid or d.get("reference_role") != "spacecraft":
            raise ValueError(f"unknown or non-spacecraft report: {p.name}")
        fields = ("arc","status","reason","target","center","frame","expected_center_id",
                  "n_samples","sample_start_jd_tdb","sample_end_jd_tdb","pos_rmse_km","vel_rmse_ms")
        arcs = [{k:a[k] for k in fields if k in a} for a in d["arcs"]]
        ok = [a for a in arcs if a["status"] == "compared"]
        if bool(ok) != d["compared"] or any(
            a["n_samples"] < 2 or not all(num(a[k]) for k in (
                "sample_start_jd_tdb","sample_end_jd_tdb","pos_rmse_km","vel_rmse_ms"))
            or a["sample_start_jd_tdb"] > a["sample_end_jd_tdb"] for a in ok):
            raise ValueError(f"invalid comparison: {p.name}")
        out[mid] = {"grade":"A" if ok else "C","state":"recomputed_partial" if ok else "no_overlap",
                    "reference_role":"spacecraft","report":f"hpop/outputs/quality_validation/{p.name}",
                    "source":d["provenance"],"arcs":arcs}
    return out


def build(root, recomputed=None):
    data = root/"webui/data"
    ids = [m["mission_id"] for m in read(data/"catalog.json")["missions"]]
    if len(set(ids)) != len(ids):
        raise ValueError("duplicate mission in catalog")
    reports = reports_index(root, set(ids), recomputed or root/"hpop/outputs/quality_validation")
    missions = {}
    for mid in sorted(ids):
        m = read(data/"missions"/(mid+".json"))
        if m["mission_id"] != mid:
            raise ValueError(mid)
        ev = reports.get(mid, {"grade":"D", "state":"unmapped",
                        "reference_role":"not_established","report":None,"source":None,"arcs":[]})
        missions[mid] = {**ev, "primary":coverage(m["trajectory"]),
            "branches":{b["branch_id"]:coverage(b["trajectory"]) for b in (m.get("branches") or [])
                        if not b.get("is_primary") and b.get("trajectory")},
            "web_references":len(m.get("references") or []), "web_benchmarks":len(m.get("benchmarks") or [])}
    return {"schema_version":1, "grade_counts":dict(sorted(Counter(x["grade"] for x in missions.values()).items())),
            "states":dict(sorted(Counter(x["state"] for x in missions.values()).items())), "missions":missions}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", type=Path, default=ROOT)
    ap.add_argument("--reports-dir", type=Path, help="override only the recomputed report directory")
    ap.add_argument("--out", type=Path)
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    out = args.out or args.root/"webui/data/quality_catalog.json"
    obj = build(args.root.resolve(), args.reports_dir)
    content = json.dumps(obj,ensure_ascii=False,allow_nan=False,indent=2)+"\n"
    if args.check:
        if not out.exists() or out.read_text(encoding="utf-8") != content:
            raise SystemExit("Stale quality catalog. Run python webui/build_quality_catalog.py")
    else:
        out.write_bytes(content.encode("utf-8"))
    print(f'{len(obj["missions"])} missions; {obj["grade_counts"]}; {obj["states"]}')


if __name__ == "__main__":
    main()
