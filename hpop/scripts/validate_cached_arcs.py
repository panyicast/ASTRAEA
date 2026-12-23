"""Reproduce documented, partial-arc comparisons from cached spacecraft data (no network).
Usage: python hpop/scripts/validate_cached_arcs.py [--missions TIANWEN_1 GIOTTO]
Requires NumPy; Giotto additionally requires SpiceyPy and its bundled CSPICE.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import re
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
J2000 = 2451545.0
SECONDS = 86400.0
# IDs must match the file header. No fall-through from a comet/planet to a spacecraft.
MARS = {
    "TIANWEN_1": ("tianwen1", -9901491), "MAVEN": ("maven", -202),
    "HOPE": ("hope", -62), "MARS_EXPRESS": ("mars_express", -41),
    "MOM": ("mom", -3), "MRO": ("mro", -74), "MARS_ODYSSEY": ("mars_odyssey", -53),
    "EXOMARS_TGO": ("exomars_tgo", -143), "MARS_2020": ("mars_2020", -168),
}
CENTERS = {399: "eme2000", 10: "helio", 499: "mci"}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rel(path, root):
    return path.relative_to(root).as_posix()


def parse_horizons(path, expected_id, expected_center):
    """Accept only geometrical spacecraft vectors with explicit identity, origin and units."""
    text = path.read_text(encoding="utf-8")
    if "$$SOE" not in text or "$$EOE" not in text:
        raise ValueError("no_vector_table")
    h, tail = text.split("$$SOE", 1)
    def field(k):
        m = re.search(r"^" + k + r"\s*:\s*(.+)$", h, flags=re.MULTILINE)
        return m.group(1).strip() if m else ""
    target, center = field("Target body name"), field("Center body name")
    if f"({expected_id})" not in target or "(spacecraft)" not in target.lower():
        raise ValueError("wrong_target")
    if f"({expected_center})" not in center:
        raise ValueError("wrong_center")
    if not (field("Output units") == "KM-S" and field("Reference frame") == "ICRF"
            and field("Output type").upper().startswith("GEOMETRIC") and "JDTDB" in h
            and field("Center-site name") == "BODY CENTER"):
        raise ValueError("incompatible_frame_units_or_timescale")
    rows = []
    for line in tail.split("$$EOE", 1)[0].splitlines():
        if line.strip():
            cells = next(csv.reader([line]))
            if len(cells) < 8:
                raise ValueError("malformed_vector")
            rows.append([float(cells[0]), *(float(x) for x in cells[2:8])])
    arr = np.asarray(rows, dtype=float)
    if len(arr) < 2 or not np.isfinite(arr).all() or not (np.diff(arr[:, 0]) > 0).all():
        raise ValueError("invalid_reference_series")
    return arr, {"target": target, "center": center, "frame": "ICRF", "time_scale": "JD TDB",
                 "units": "km, km/s", "corrections": "geometric"}


def model_table(path, prefix):
    columns = ["jd_tdb", *(f"{a}_{prefix}_km" for a in "xyz"),
               *(f"v{a}_{prefix}_kms" for a in "xyz")]
    with path.open(encoding="utf-8-sig", newline="") as fp:
        reader = csv.DictReader(fp)
        if not set(columns + ["phase"]).issubset(reader.fieldnames or ()):
            raise ValueError("model_frame_missing")
        data, phases = [], []
        for row in reader:
            data.append([float(row[k]) for k in columns])
            phases.append(row["phase"])
    a = np.asarray(data, dtype=float)
    if len(a) < 2 or not np.isfinite(a).all() or (np.diff(a[:, 0]) < 0).any():
        raise ValueError("invalid_model_series")
    return a, np.asarray(phases)


def summarize(jd, delta):
    r = np.linalg.norm(delta[:, :3], axis=1)
    v = np.linalg.norm(delta[:, 3:], axis=1) * 1000
    return {"n_samples": len(jd), "sample_start_jd_tdb": round(float(jd[0]), 9),
            "sample_end_jd_tdb": round(float(jd[-1]), 9),
            "pos_rmse_km": round(float(np.sqrt(np.mean(r*r))), 6),
            "pos_max_km": round(float(r.max()), 6),
            "vel_rmse_ms": round(float(np.sqrt(np.mean(v*v))), 6),
            "vel_max_ms": round(float(v.max()), 6)}


def compare(model, phases, ref, max_gap_days=1.0):
    """Evaluate only exact or valid brackets; never extrapolate or bridge distinct phases."""
    j, sample_jd, residual = model[:, 0], [], []
    skip = {"outside": 0, "ambiguous_epoch": 0, "phase_boundary": 0, "long_gap": 0}
    for row in ref:
        x = row[0]
        if x < j[0] or x > j[-1]:
            skip["outside"] += 1
            continue
        hi = int(np.searchsorted(j, x))
        if j[hi] == x:
            if hi + 1 < len(j) and j[hi+1] == x:
                skip["ambiguous_epoch"] += 1
                continue
            state = model[hi, 1:]
        else:
            lo = hi - 1
            if phases[lo] != phases[hi]:
                skip["phase_boundary"] += 1
                continue
            gap = j[hi] - j[lo]
            if gap > max_gap_days:
                skip["long_gap"] += 1
                continue
            u = (x-j[lo])/gap
            state = model[lo, 1:]*(1-u) + model[hi, 1:]*u
        sample_jd.append(x)
        residual.append(state-row[1:])
    info = {"reference_samples": len(ref), "excluded": skip,
            "max_interpolation_gap_days": max_gap_days}
    if len(residual) < 2:
        return {**info, "status": "insufficient_overlap", "n_samples": len(residual)}
    return {**info, "status": "compared", **summarize(sample_jd, np.asarray(residual))}


def mars_arcs(root, mid, path):
    folder, scid = MARS[mid]
    cache = root/"hpop/data/flight_ephem"/folder
    results = []
    for f in sorted(cache.glob("horizons_*.txt")):
        if "earth_dep" in f.name:
            center = 399
        elif "mars_arr" in f.name or "mars_science" in f.name:
            center = 499
        elif "helio_cruise" in f.name:
            center = 10
        else:
            continue
        row = {"arc": f.stem, "input": rel(f, root), "sha256": digest(f),
               "expected_target_id": scid, "expected_center_id": center}
        try:
            ref, meta = parse_horizons(f, scid, center)
            a, phases = model_table(path, CENTERS[center])
            row.update(meta)
            row.update(compare(a, phases, ref))
        except ValueError as exc:
            row.update(status="not_compared", reason=str(exc))
        results.append(row)
    if not results:
        raise FileNotFoundError(f"No cached matching Horizons input under {cache}")
    return results


def giotto_arcs(root, path):
    import spiceypy as spice
    f = root/"hpop/data/flight_ephem/giotto/giotto_19860305_19860317.bsp"
    a, _ = model_table(path, "helio")
    # Evaluate SPICE at native HPOP epochs, avoiding interpolation of the HPOP results.
    # Use UTC calendar strings nowhere in this calculation; both ET and JD are TDB.
    cov = spice.spkcov(str(f), -78)
    arcs = []
    spice.furnsh(str(f))
    try:
        for n in range(spice.wncard(cov)):
            start_et, end_et = spice.wnfetd(cov, n)
            et = (a[:, 0] - J2000) * SECONDS
            mask = (et >= start_et) & (et <= end_et)
            # A duplicate epoch at a discontinuity is not a unique spacecraft state.
            dup = np.unique(a[1:, 0][np.diff(a[:, 0]) == 0])
            chosen = a[mask & ~np.isin(a[:, 0], dup)]
            row = {"arc": "halley_encounter_" + str(n+1), "input": rel(f, root),
                   "sha256": digest(f), "reference_bound_jd_tdb": [start_et/SECONDS+J2000, end_et/SECONDS+J2000],
                   "target": "Giotto (-78)", "center": "Sun (10)", "frame": "J2000",
                   "kernel_frame_handling": "CSPICE spkgeo transforms native SPK frames to J2000",
                   "time_scale": "JD TDB", "units": "km, km/s", "corrections": "geometric",
                   "sample_weighting": "native irregular model epochs, equal weight per epoch"}
            if len(chosen) < 2:
                row.update(status="insufficient_overlap", n_samples=len(chosen))
            else:
                ref = np.array([spice.spkgeo(-78, (j-J2000)*SECONDS, "J2000", 10)[0] for j in chosen[:, 0]])
                row.update(status="compared", **summarize(chosen[:, 0], chosen[:, 1:]-ref))
            arcs.append(row)
    finally:
        spice.unload(str(f))
    return arcs


def report(root, mid):
    path = root/"hpop/outputs/trajectories"/(mid+"_full.csv")
    arcs = giotto_arcs(root, path) if mid == "GIOTTO" else mars_arcs(root, mid, path)
    return {"schema_version": 1, "mission_id": mid,
            "method": "spacecraft SPK at model epochs" if mid == "GIOTTO" else "linear interpolation of model states at Horizons reference epochs",
            "model": {"path": rel(path, root), "sha256": digest(path)}, "reference_role": "spacecraft",
            "provenance": ("ESA archived spacecraft SPK" if mid == "GIOTTO" else
                           "JPL Horizons; target solution marked unofficial, not an official CNSA reconstruction"
                           if mid == "TIANWEN_1" else "JPL Horizons spacecraft vectors; solution name retained per arc"),
            "comparison_scope": "listed samples only; no claim of independent holdout or whole-flight accuracy",
            "acceptance_threshold": None, "precision_pass": None,
            "compared": any(x["status"] == "compared" for x in arcs),
            "arcs": arcs, "reproduce": "python hpop/scripts/validate_cached_arcs.py --missions "+mid}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", type=Path, default=ROOT)
    ap.add_argument("--out-dir", type=Path)
    ap.add_argument("--missions", nargs="+", choices=sorted([*MARS, "GIOTTO"]), default=sorted([*MARS, "GIOTTO"]))
    args = ap.parse_args()
    # CSPICE on Windows cannot reliably open UTF-8 absolute paths such as 月球探测.
    # For this CLI process, pass ASCII repository-relative kernel names to CSPICE.
    dest = (args.out_dir or args.root/"hpop/outputs/quality_validation").resolve()
    os.chdir(args.root.resolve())
    generated = [report(Path("."), mid) for mid in args.missions]
    dest.mkdir(parents=True, exist_ok=True)
    for d in generated:
        fp = dest/(d["mission_id"]+".json")
        fp.write_text(json.dumps(d, ensure_ascii=False, indent=2, allow_nan=False)+"\n", encoding="utf-8")
        print(d["mission_id"], [(x["arc"], x["status"], x.get("n_samples", 0)) for x in d["arcs"]])


if __name__ == "__main__":
    main()

