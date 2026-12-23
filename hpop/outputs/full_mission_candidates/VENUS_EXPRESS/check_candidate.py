"""Offline integrity/continuity checks for the one HPOP increment; no ORVM required.
Optional independent recomputation: reconstruct.py propagate, then validate with ORVM.
"""
import csv,json,sys,unittest
from pathlib import Path
import numpy as np
from reconstruct import DAY,sha
P=Path(__file__).resolve().parent

class VEXContinuous(unittest.TestCase):
    def setUp(self):
        self.d=json.loads((P/"dynamics.json").read_text(encoding="utf8"))
        self.c=json.loads((P/"calibration.json").read_text(encoding="utf8"))
        self.r=json.loads((P/"validation.json").read_text(encoding="utf8"))
    def test_is_partial_physical_model(self):
        self.assertFalse(self.d["accepted_primary"]);self.assertFalse(self.r["complete_dynamics"])
        self.assertEqual(self.d["state_resets_forward"],0);self.assertEqual(self.d["initializations_forward"],1)
        self.assertEqual(self.d["reference_state_anchor_count"],1)
        self.assertEqual(self.r["source_hash"],self.c["spk_audit"]["sha256"])
        self.assertEqual([e["id"] for e in self.c["calibrated_events"]],["ALM-3","ALM-4","ALM-5","PCM-B"])
        self.assertEqual(self.c["spk_audit"]["tracking_end_day"],"2014-12-04")
        self.assertLess(self.c["spk_audit"]["tracking_end_day"],self.c["spk_audit"]["last_carrier_day"])
    def test_state_monotonic_mass_and_grid(self):
        path=P/self.r["verified_model_file"];self.assertEqual(sha(path),self.d["output_sha256"])
        with path.open(encoding="utf8") as f: rows=list(csv.DictReader(f))
        self.assertEqual(len(rows),self.d["rows"])
        times=np.array([float(q["et_tdb_s"]) for q in rows]);m=np.array([float(q["mass_kg"]) for q in rows])
        self.assertTrue(np.all(np.diff(times)>0));self.assertLessEqual(np.diff(times).max(),600.001)
        self.assertGreater(m.min(),self.d["mass_floor_kg"]);self.assertTrue(np.all(np.diff(m)<=1e-8))
        self.assertEqual(times[0],self.c["start_et"]);self.assertEqual(times[-1],self.c["end_et"])
        self.assertTrue(np.max(np.abs(m[times>=self.c["anchor_et"]]-m[-1]))<1e-8)
        # Guard against accidentally feeding the stored anchor into the forward run.
        self.assertGreaterEqual(self.d["anchor_roundtrip_pos_m"],0.)
        for k in ("x_vci_km","y_vci_km","z_vci_km","vx_vci_kms","vy_vci_kms","vz_vci_kms"):
            self.assertTrue(np.isfinite(np.array([float(r[k]) for r in rows])).all())
    def test_holdout_and_real_orbits(self):
        self.assertLess(self.r["all_outside_calibration_epochs"]["n"],self.d["rows"])
        self.assertGreater(self.r["last_14_days_unfitted"]["n"],2000)
        self.assertEqual(self.r["physical"]["peri"]["model_count"],self.r["physical"]["peri"]["reference_count"])
        self.assertEqual(self.r["physical"]["apo"]["model_count"],self.r["physical"]["apo"]["reference_count"])
        self.assertEqual(self.r["physical"]["peri"]["model_count"],103)
        self.assertLess(self.r["same_epoch_legacy_overlap"]["candidate"]["pos_rmse_km"],self.r["same_epoch_legacy_overlap"]["baseline"]["pos_rmse_km"])
        self.assertGreater(self.r["next_unclassified_acceleration"]["utc"],self.d["end_utc"])
    def test_scientific_scope(self):
        self.assertTrue(self.d["span_days"]>115 and self.d["span_days"]<116)
        self.assertEqual(self.c["spk_audit"]["segments"][0]["center"],399)
        self.assertEqual(self.c["spk_audit"]["segments"][1]["center"],10)
        self.assertTrue(all(s["target"]==-248 for s in self.c["spk_audit"]["segments"]))
        self.assertTrue(all(s["frame"]==1 for s in self.c["spk_audit"]["segments"]))
        self.assertTrue(self.r["coverage"]["end"]<self.c["spk_audit"]["last_carrier_day"])

if __name__=="__main__":unittest.main()

