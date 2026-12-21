#!/usr/bin/env python3
"""Standalone trajectory CSV auditor for HPOP spacecraft reconstructions.

Checks:
  1. Required columns present and non-empty rows.
  2. Zero NaN/Inf values in numeric columns.
  3. Strictly monotonic increasing jd_tdb (catches finite-burn splice overlaps).
  4. Mass sanity (mass_kg > 0, optional --dry-mass lower bound, unexpected mass increases).
  5. Sub-surface penetration (Earth R=6378.137 km, Moon R=1737.4 km, plus optional
     interplanetary columns Venus R=6051.8 km, Mars R=3396.19 km, Mercury R=2439.7 km,
     Jupiter R=71492.0 km, Saturn R=60268.0 km, Uranus R=25559.0 km, Neptune R=24764.0 km,
     and Sun R=695700.0 km; 5 km tolerance, 25 km terminal impact/entry grace).
  6. Sampling / LLO aliasing (dt > 0.35 * T_local for close non-surface arcs).
  7. Position continuity (|dr| > max(50.0, 2.5 * v_max * dt_s)).

Usage:
  python audit_trajectory.py <csv_or_dir> [...] [--dry-mass KG] [--strict] [--json]
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import pathlib
import sys
from typing import Any

import numpy as np

GM_EARTH = 398600.4418
GM_MOON = 4902.800066
R_EARTH = 6378.137
R_MOON = 1737.4
R_VENUS = 6051.8
R_MARS = 3396.19
R_MERCURY = 2439.7
R_JUPITER = 71492.0
R_SATURN = 60268.0
R_URANUS = 25559.0
R_NEPTUNE = 24764.0
R_SUN = 695700.0
SECONDS_PER_DAY = 86400.0

OPTIONAL_PLANET_COLS: list[tuple[str, str, float]] = [
    ("r_venus_km", "Venus", R_VENUS),
    ("r_mars_km", "Mars", R_MARS),
    ("r_mercury_km", "Mercury", R_MERCURY),
    ("r_jupiter_km", "Jupiter", R_JUPITER),
    ("r_saturn_km", "Saturn", R_SATURN),
    ("r_uranus_km", "Uranus", R_URANUS),
    ("r_neptune_km", "Neptune", R_NEPTUNE),
    ("r_sun_km", "Sun", R_SUN),
]

REQUIRED_COLS = [
    "epoch_utc",
    "jd_tdb",
    "phase",
    "mass_kg",
    "x_eme2000_km",
    "y_eme2000_km",
    "z_eme2000_km",
    "vx_eme2000_kms",
    "vy_eme2000_kms",
    "vz_eme2000_kms",
    "r_earth_km",
    "r_moon_km",
]

NUMERIC_COLS = [c for c in REQUIRED_COLS if c not in ("epoch_utc", "phase")]

SURFACE_KEYWORDS = ("surface", "sampling", "stay", "landed", "descent", "ascent", "touchdown")
MASS_GAIN_KEYWORDS = ("dock", "rendezvous", "rejoin", "mate", "capture_sample", "sample_transfer")
IMPACT_KEYWORDS = ("impact", "reentry", "entry", "landing", "touchdown", "crash", "splashdown", "ei")


def _has_keyword(phase: str, keywords: tuple[str, ...]) -> bool:
    p = phase.lower()
    return any(k in p for k in keywords)


def audit_csv(csv_path: pathlib.Path, dry_mass_kg: float | None = None) -> dict[str, Any]:
    errors: list[str] = []
    warnings: list[str] = []

    with csv_path.open("r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        fieldnames = reader.fieldnames or []
        missing = [c for c in REQUIRED_COLS if c not in fieldnames]
        if missing:
            return {
                "file": str(csv_path),
                "status": "FAIL",
                "rows": 0,
                "errors": [f"Missing required columns: {', '.join(missing)}"],
                "warnings": [],
            }
        raw_rows = list(reader)

    n = len(raw_rows)
    if n == 0:
        return {
            "file": str(csv_path),
            "status": "FAIL",
            "rows": 0,
            "errors": ["CSV contains zero data rows"],
            "warnings": [],
        }

    present_planet_cols = [item for item in OPTIONAL_PLANET_COLS if item[0] in fieldnames]
    active_numeric_cols = NUMERIC_COLS + [col for col, _, _ in present_planet_cols]

    phases = [r["phase"] for r in raw_rows]
    cols: dict[str, np.ndarray] = {}
    nan_issues: list[str] = []
    for c in active_numeric_cols:
        vals = np.empty(n, dtype=float)
        bad_idx: list[int] = []
        for i, r in enumerate(raw_rows):
            try:
                v = float(r[c])
            except (TypeError, ValueError):
                v = math.nan
            if not math.isfinite(v):
                bad_idx.append(i)
            vals[i] = v
        cols[c] = vals
        if bad_idx:
            sample = bad_idx[:5]
            nan_issues.append(f"{c}: {len(bad_idx)} non-finite values (first rows: {sample})")
    if nan_issues:
        errors.append("Non-finite values detected: " + "; ".join(nan_issues))
        return {
            "file": str(csv_path),
            "status": "FAIL",
            "rows": n,
            "errors": errors,
            "warnings": warnings,
        }

    jd = cols["jd_tdb"]
    mass = cols["mass_kg"]
    r_eme = np.column_stack((cols["x_eme2000_km"], cols["y_eme2000_km"], cols["z_eme2000_km"]))
    v_eme = np.column_stack((cols["vx_eme2000_kms"], cols["vy_eme2000_kms"], cols["vz_eme2000_kms"]))
    r_earth = cols["r_earth_km"]
    r_moon = cols["r_moon_km"]

    # 3. Monotonic timestamps
    dt_s = np.diff(jd) * SECONDS_PER_DAY
    bad_dt = np.where(dt_s <= 0.0)[0]
    if len(bad_dt) > 0:
        examples = [f"row {int(i)}->{int(i+1)} (dt={dt_s[i]:.3f}s, {phases[i]}->{phases[i+1]})" for i in bad_dt[:5]]
        errors.append(f"Non-monotonic jd_tdb at {len(bad_dt)} step(s): " + ", ".join(examples))

    # 4. Mass sanity
    if float(np.min(mass)) <= 0.0:
        idx_bad = int(np.argmin(mass))
        errors.append(f"Non-positive mass_kg={mass[idx_bad]:.3f} at row {idx_bad} ({phases[idx_bad]})")

    if dry_mass_kg is not None and float(np.min(mass)) < dry_mass_kg - 0.5:
        idx_min = int(np.argmin(mass))
        errors.append(
            f"Mass dropped below dry_mass ({dry_mass_kg:.2f} kg): min={mass[idx_min]:.3f} kg at row {idx_min} ({phases[idx_min]})"
        )

    dm = np.diff(mass)
    gain_idx = np.where(dm > 0.05)[0]
    unexpected_gains = []
    for i in gain_idx:
        if not (_has_keyword(phases[i], MASS_GAIN_KEYWORDS) or _has_keyword(phases[i + 1], MASS_GAIN_KEYWORDS)):
            unexpected_gains.append(f"row {int(i)}->{int(i+1)} (+{dm[i]:.2f} kg, {phases[i]}->{phases[i+1]})")
    if unexpected_gains:
        warnings.append(
            f"Unexpected mass increase at {len(unexpected_gains)} step(s): " + ", ".join(unexpected_gains[:5])
        )

    # 5. Sub-surface penetration (5 km tolerance; allow terminal impact/landing sample if close)
    earth_pen = np.where(r_earth < R_EARTH - 5.0)[0]
    if len(earth_pen) > 0:
        bad_e = [
            int(i) for i in earth_pen
            if not (i == n - 1 and _has_keyword(phases[i], IMPACT_KEYWORDS) and r_earth[i] >= R_EARTH - 25.0)
        ]
        if bad_e:
            examples = [f"row {i} (r={r_earth[i]:.2f} km, {phases[i]})" for i in bad_e[:5]]
            errors.append(f"Earth sub-surface penetration at {len(bad_e)} row(s): " + ", ".join(examples))

    moon_pen = np.where(r_moon < R_MOON - 5.0)[0]
    if len(moon_pen) > 0:
        bad_m = [
            int(i) for i in moon_pen
            if not (i == n - 1 and _has_keyword(phases[i], IMPACT_KEYWORDS) and r_moon[i] >= R_MOON - 25.0)
        ]
        if bad_m:
            examples = [f"row {i} (r={r_moon[i]:.2f} km, {phases[i]})" for i in bad_m[:5]]
            errors.append(f"Moon sub-surface penetration at {len(bad_m)} row(s): " + ", ".join(examples))

    min_r_planets: dict[str, float] = {}
    for col_name, body_name, r_body in present_planet_cols:
        r_body_arr = cols[col_name]
        min_r_planets[body_name.lower()] = round(float(np.min(r_body_arr)), 2)
        body_pen = np.where(r_body_arr < r_body - 5.0)[0]
        if len(body_pen) > 0:
            bad_b = [
                int(i) for i in body_pen
                if not (i == n - 1 and _has_keyword(phases[i], IMPACT_KEYWORDS) and r_body_arr[i] >= r_body - 25.0)
            ]
            if bad_b:
                examples = [f"row {i} (r={r_body_arr[i]:.2f} km, {phases[i]})" for i in bad_b[:5]]
                errors.append(f"{body_name} sub-surface penetration at {len(bad_b)} row(s): " + ", ".join(examples))

    # 6. Sampling / LLO aliasing & 7. Position continuity
    alias_count = 0
    alias_examples: list[str] = []
    jump_count = 0
    jump_examples: list[str] = []
    v_mag = np.linalg.norm(v_eme, axis=1)
    dr_mag = np.linalg.norm(np.diff(r_eme, axis=0), axis=1)

    for i in range(n - 1):
        step_s = float(dt_s[i])
        if step_s <= 0.0:
            continue
        p0, p1 = phases[i], phases[i + 1]
        is_surface = _has_keyword(p0, SURFACE_KEYWORDS) or _has_keyword(p1, SURFACE_KEYWORDS)

        # Continuity check
        v_hi = max(float(v_mag[i]), float(v_mag[i + 1]), 1.0)
        jump_limit = max(50.0, 2.5 * v_hi * step_s)
        if dr_mag[i] > jump_limit:
            jump_count += 1
            if len(jump_examples) < 5:
                jump_examples.append(
                    f"row {i}->{i+1} (|dr|={dr_mag[i]:.1f} km > {jump_limit:.1f} km, dt={step_s:.1f}s, {p0}->{p1})"
                )

        # Aliasing check for tight orbital arcs (non-surface)
        if not is_surface:
            rm_min = min(float(r_moon[i]), float(r_moon[i + 1]))
            re_min = min(float(r_earth[i]), float(r_earth[i + 1]))
            if rm_min < 12000.0:
                t_local = 2.0 * math.pi * math.sqrt((max(rm_min, R_MOON) ** 3) / GM_MOON)
                if step_s > 0.35 * t_local:
                    alias_count += 1
                    if len(alias_examples) < 5:
                        alias_examples.append(
                            f"row {i}->{i+1} (Moon r={rm_min:.0f}km, dt={step_s:.0f}s > 0.35*T={0.35*t_local:.0f}s, {p0})"
                        )
            elif re_min < 20000.0:
                t_local = 2.0 * math.pi * math.sqrt((max(re_min, R_EARTH) ** 3) / GM_EARTH)
                if step_s > 0.35 * t_local:
                    alias_count += 1
                    if len(alias_examples) < 5:
                        alias_examples.append(
                            f"row {i}->{i+1} (Earth r={re_min:.0f}km, dt={step_s:.0f}s > 0.35*T={0.35*t_local:.0f}s, {p0})"
                        )

    if alias_count > 0:
        warnings.append(
            f"Close-orbit sampling aliasing at {alias_count} interval(s) (risk of WebUI RK4 spikes): "
            + ", ".join(alias_examples)
        )
    if jump_count > 0:
        warnings.append(
            f"Large position jump at {jump_count} interval(s): " + ", ".join(jump_examples)
        )

    status = "FAIL" if errors else ("WARN" if warnings else "PASS")
    return {
        "file": str(csv_path),
        "status": status,
        "rows": n,
        "duration_days": round(float(jd[-1] - jd[0]), 3),
        "mass_range_kg": [round(float(np.min(mass)), 2), round(float(np.max(mass)), 2)],
        "min_r_earth_km": round(float(np.min(r_earth)), 2),
        "min_r_moon_km": round(float(np.min(r_moon)), 2),
        **({"min_r_planets_km": min_r_planets} if min_r_planets else {}),
        "errors": errors,
        "warnings": warnings,
    }


def _expand_targets(targets: list[str]) -> list[pathlib.Path]:
    files: list[pathlib.Path] = []
    for t in targets:
        p = pathlib.Path(t)
        if p.is_dir():
            files.extend(sorted(p.glob("*.csv")))
        elif p.exists():
            files.append(p)
        else:
            files.append(p)
    return files


def main() -> int:
    parser = argparse.ArgumentParser(description="Audit spacecraft trajectory CSV files.")
    parser.add_argument("targets", nargs="+", help="CSV file(s) or directory containing CSV files.")
    parser.add_argument("--dry-mass", type=float, default=None, help="Optional spacecraft dry mass lower bound (kg).")
    parser.add_argument("--strict", action="store_true", help="Treat WARN as non-zero exit code.")
    parser.add_argument("--json", action="store_true", help="Emit JSON report instead of text table.")
    args = parser.parse_args()

    files = _expand_targets(args.targets)
    results: list[dict[str, Any]] = []
    for f in files:
        if not f.exists():
            results.append({
                "file": str(f),
                "status": "FAIL",
                "rows": 0,
                "errors": [f"File not found: {f}"],
                "warnings": [],
            })
        else:
            results.append(audit_csv(f, dry_mass_kg=args.dry_mass))

    if args.json:
        print(json.dumps(results, indent=2, ensure_ascii=False))
    else:
        for res in results:
            name = pathlib.Path(res["file"]).name
            dur = f"{res['duration_days']:.2f}d" if "duration_days" in res else "-"
            mr = f"{res['mass_range_kg'][0]:.1f}..{res['mass_range_kg'][1]:.1f}kg" if "mass_range_kg" in res else "-"
            print(f"[{res['status']:4s}] {name:30s} rows={res['rows']:6d} span={dur:>9s} mass={mr}")
            for err in res["errors"]:
                print(f"       ERROR: {err}")
            for warn in res["warnings"]:
                print(f"       WARN : {warn}")

    has_fail = any(r["status"] == "FAIL" for r in results)
    has_warn = any(r["status"] == "WARN" for r in results)
    if has_fail or (args.strict and has_warn):
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
