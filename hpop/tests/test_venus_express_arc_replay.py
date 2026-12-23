"""Offline cross-checks of the published variant (numerical regressions, not mission acceptance)."""
import csv
import hashlib
import json
import os
from pathlib import Path
import sys

import numpy as np
from scipy.interpolate import CubicHermiteSpline


ROOT = Path(os.environ.get("VEX_CHECKOUT", str(Path(__file__).resolve().parents[2])))
OUT = Path(os.environ.get("VEX_RESULTS", str(ROOT)))
WEB = OUT / "webui/data/model_variants"
REF = ROOT / "hpop/data/flight_ephem/venus_express"
sys.path[:0] = [str(ROOT/"hpop/src"),str(REF)]
from lunar_hpop.time_frames import utc_to_jd_tdb
try:
    from spk_reader import SimpleSPKReader
except ModuleNotFoundError:
    SimpleSPKReader = None
import unittest


def reports():
    man = json.loads((WEB/"VENUS_EXPRESS.json").read_text(encoding="utf8"))
    summ = json.loads((OUT/man["variants"][0]["summary_path"]).read_text(encoding="utf8"))
    assert man["mission_id"] == summ["mission_id"] == "VENUS_EXPRESS"
    return man,summ


def check_reference_identity_and_provenance():
    if SimpleSPKReader is None:
        raise unittest.SkipTest("Optional local Venus Express spk_reader/SPK kernels missing")
    _,s = reports()
    for path,sha in s["inputs_sha256"].items():
        q = ROOT / path
        if not q.is_file():
            raise unittest.SkipTest(f"Optional local Venus Express input missing: {path}")
        assert hashlib.sha256(q.read_bytes()).hexdigest() == sha
    for name in ("ORVV_T19_060409211524_00039.BSP","ORVV_T19_060501000000_00048.BSP"):
        with SimpleSPKReader(REF/name) as spk:
            segment,=spk.segments_info()
            assert [segment[k] for k in ("target","center","frame","type")] == [-248,299,1,19]
    assert len(s["significant_reference_splices"]) > 0
    assert s["frozen_out_of_range_extension"]["n"]==336 and s["frozen_out_of_range_extension"]["baseline"] is None
    assert utc_to_jd_tdb(s["frozen_out_of_range_extension"]["start_utc"]) > max(utc_to_jd_tdb(a["end_utc"]) for a in s["arcs"])
    diagnostics=[a for a in s["arcs"] if a["role"]=="diagnostic_only_not_selected"]
    assert {a["id"] for a in diagnostics}=={"arrival_lowering","trim_orbits"}
    assert "arrival_lowering" not in {v["id"] for v in reports()[0]["variants"]}
    assert any(x["utc"].startswith("2006-04-11T08:00:41") and x["km"]>3 for x in s["significant_reference_splices"])


def check_summary_matches_csv_reference_and_legacy():
    if SimpleSPKReader is None:
        raise unittest.SkipTest("Optional local Venus Express spk_reader/SPK kernels missing")
    for name in ("ORVV_T19_060409211524_00039.BSP","ORVV_T19_060501000000_00048.BSP"):
        if not (REF/name).is_file():
            raise unittest.SkipTest(f"Optional local Venus Express SPK missing: {name}")
    man,summ=reports();by_id={a["id"]:a for a in summ["arcs"]}
    with (ROOT/"hpop/outputs/trajectories/VENUS_EXPRESS_full.csv").open(encoding="utf8") as f:
        data=list(csv.DictReader(f))
    ts,ix=np.unique([float(q["jd_tdb"]) for q in data],return_index=True)
    xyz=np.array([[float(q[f"{x}_target_km"]) for x in "xyz"] for q in data])[ix]
    vel=np.array([[float(q[f"v{x}_target_kms"]) for x in "xyz"] for q in data])[ix]
    t0=ts[0];legacy=CubicHermiteSpline((ts-t0)*86400,xyz,vel)
    for v in man["variants"]:
        a=by_id[v["id"]];p=WEB/Path(v["trajectory_url"]).name
        raw=p.read_bytes()
        assert (
            hashlib.sha256(raw).hexdigest()==a["trajectory_sha256"]
            or hashlib.sha256(raw.replace(b"\r\n",b"\n").replace(b"\n",b"\r\n")).hexdigest()==a["trajectory_sha256"]
        )
        with p.open(encoding="utf8") as f: rows=list(csv.DictReader(f))
        t=np.array([float(q["jd_tdb"]) for q in rows])
        assert np.all(np.diff(t)>0)
        assert a["state_initializations"]==1 and a["midarc_state_resets"]==0
        assert a["mass_nonincreasing"] and a["above_dry_mass"]
        mask=np.array([bool(int(q["outside_calibration"])) for q in rows])
        assert not mask[0] and v["holdout_n"] == int(mask.sum())
        # Printed UTC labels have millisecond resolution. No included epoch is
        # strictly inside any calibration interval, including endpoints.
        for ev in a["events"]:
            lo=utc_to_jd_tdb(ev["calibration_start_utc"]);hi=utc_to_jd_tdb(ev["calibration_end_utc"])
            assert not np.any(mask&(t>lo+1e-7)&(t<hi-1e-7))
        for ref_key,key in [("position_error_km","pos_rmse_km"),("velocity_error_ms","vel_rmse_ms"),("baseline_position_error_km","baseline_pos_rmse_km"),("baseline_velocity_error_ms","baseline_vel_rmse_ms")]:
            x=np.array([float(q[ref_key]) for q in rows])[mask]
            assert np.isclose(v[key],np.sqrt(np.mean(x*x)),rtol=2e-12)
        for i in np.linspace(0,len(rows)-1,10,dtype=int):
            q=rows[i];jd=t[i]
            name="ORVV_T19_060409211524_00039.BSP" if jd<2453856.1639489005 else "ORVV_T19_060501000000_00048.BSP"
            with SimpleSPKReader(REF/name) as spk:
                r,dv,_=spk.state_at_jd(jd,-248)
            pos=[float(q[f"{x}_vci_km"]) for x in "xyz"];vel=[float(q[f"v{x}_vci_kms"]) for x in "xyz"]
            assert abs(float(q["position_error_km"])-np.linalg.norm(pos-r))<.002
            assert abs(float(q["velocity_error_ms"])-1000*np.linalg.norm(vel-dv))<.002
            assert abs(float(q["baseline_position_error_km"])-np.linalg.norm(legacy((jd-t0)*86400)-r))<.002
            assert abs(float(q["baseline_velocity_error_ms"])-1000*np.linalg.norm(legacy((jd-t0)*86400,1)-dv))<.002


def check_final_orbit_and_quality_claim_do_not_confuse_coast_and_arrival():
    m,s=reports()
    a=next(a for a in s["arcs"] if a["id"]=="commissioning_coast")
    q=a["global_score"]
    assert q["n"]==373 and not a["events"]
    assert q["pos_rmse_km"]<q["baseline_pos_rmse_km"]
    assert q["vel_rmse_ms"]<q["baseline_vel_rmse_ms"]
    assert a["initial_mass_kg"]==a["final_mass_kg"]
    assert len(a["periapsides"])==len(a["reference_apsides"]["peri"])==8
    assert len(a["post_May7_complete_periapsis_periods_h"])==7
    assert a["post_May7_all_computed_periapsides_in_250_to_400_km"]==all(250<=p["altitude_km"]<=400 for p in a["periapsides"])
    assert 248<a["reference_apsides"]["peri"][0]["altitude_km"]<251 # published first operational periapsis ~249 km

# Expose the same checks to the repository's stdlib unittest suite.
class TestVenusExpressArcReplay(unittest.TestCase):
    test_kernel_identity=staticmethod(check_reference_identity_and_provenance)
    test_same_epoch_errors=staticmethod(check_summary_matches_csv_reference_and_legacy)
    test_commissioning=staticmethod(check_final_orbit_and_quality_claim_do_not_confuse_coast_and_arrival)

if __name__=="__main__":unittest.main()

