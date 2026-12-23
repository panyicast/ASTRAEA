"""Run Small-Body Wave 5 (final 7 missions) HPOP reconstructions and export CSV/OEM/PNG/JSON/MD."""

from __future__ import annotations

import json
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from lunar_hpop.ephemeris import DE440Ephemeris
from lunar_hpop.forces import ForceModelConfig, HPOPForceModel
from lunar_hpop.gravity import SphericalHarmonicsGravity
from lunar_hpop.propagator import export_ccsds_oem, export_outer_planet_trajectory_csv, transform_segments_to_frame
from lunar_hpop.small_body_wave5 import SMALL_BODY_WAVE5_RUNNERS
from run_small_bodies import plot_small_body


def main() -> None:
    only = set(sys.argv[1:])
    ephem = DE440Ephemeris(ROOT / "data" / "ephemeris" / "de440s.bsp")
    eg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "earth_gravity.json")
    mg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "moon_gravity.json")

    for mid, runner in SMALL_BODY_WAVE5_RUNNERS.items():
        if only and mid not in only:
            continue
        print(f"\n=== [{mid}] Running Small-Body Wave 5 HPOP ===", flush=True)
        res = runner(ephem, eg, mg)
        s = res.summary
        print(
            f"[DONE] {mid}: TOF={s['total_tof_days']} d, dV={s['total_dv_ms']} m/s, "
            f"m_final={s['final_mass_kg']} kg (margin {s['propellant_margin_kg']} kg), "
            f"converged={s['converged']}",
            flush=True,
        )
        if "flybys" in s and s["flybys"]:
            print("  flybys:", s["flybys"], flush=True)
        if "horizons_validation" in s:
            print("  horizons_validation:", s["horizons_validation"], flush=True)

        fm_ref = HPOPForceModel(ephem, eg, mg, res.sc_config, ForceModelConfig(central_body="sun"))
        traj_csv = ROOT / "outputs" / "trajectories" / f"{mid}_full.csv"
        export_outer_planet_trajectory_csv(res.segments, fm_ref, traj_csv, max_points_per_phase=1800)

        sun_segs = transform_segments_to_frame(res.segments, ephem, target_frame="sun")
        oem_path = ROOT / "outputs" / "oem" / f"{mid}.oem"
        export_ccsds_oem(sun_segs, oem_path, res.name_en, s["cospar_id"], center_name="SUN")

        png_path = ROOT / "outputs" / "figures" / f"{mid}_overview.png"
        plot_small_body(res, ephem, png_path)

        slug = mid.lower()
        (ROOT / "outputs" / f"{slug}_summary.json").write_text(
            json.dumps(s, ensure_ascii=False, indent=2), encoding="utf-8"
        )
        val_payload = s.get("horizons_validation") or {"compared": False, "note": s.get("note", "")}
        (ROOT / "outputs" / f"{slug}_validation.json").write_text(
            json.dumps(val_payload, ensure_ascii=False, indent=2), encoding="utf-8"
        )

        rep_md = ROOT / "outputs" / "reports" / f"{slug}_summary.md"
        rep_md.parent.mkdir(parents=True, exist_ok=True)
        lines = [
            f"# {res.name_cn} ({res.name_en}) 小天体探测高精度轨道动力学重构摘要",
            "",
            f"- **COSPAR ID**: `{s['cospar_id']}` | **发射 UTC**: `{s['launch_utc']}` | **覆盖至**: `{s['end_utc']}`",
            f"- **总仿真时长**: `{s['total_tof_days']} 天` | **总 Δv**: `{s['total_dv_ms']} m/s` | **收敛**: `{s['converged']}`",
            f"- **质量剖面**: 初始 `{s['initial_mass_kg']} kg` → 末段 `{s['final_mass_kg']} kg`（干重 `{s['dry_mass_kg']} kg`）",
        ]
        if s.get("note"):
            lines.append(f"- **说明**: {s['note']}")
        rep_md.write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
