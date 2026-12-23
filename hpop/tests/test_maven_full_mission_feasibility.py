"""Archival MAVEN lifecycle QA: validated source coverage must never be promoted to a physical ephemeris."""
import csv,json,math,unittest,datetime as dt
from pathlib import Path
R=Path(__file__).resolve().parents[2];OUT=R/"hpop/outputs/full_mission_candidates/MAVEN"
def obj(n):return json.loads((OUT/n).read_bytes())
def rows(n):
 with (OUT/n).open(encoding="utf-8",newline="") as f:return list(csv.DictReader(f))
class LifecycleEvidence(unittest.TestCase):
 def test_full_NAV_coverage_is_only_reference(self):
    r=obj("reference_coverage.json");self.assertEqual(r["ordered_kernel_count"],47);self.assertEqual(r["naif_spacecraft"],-202)
    self.assertEqual(r["gaps"],[]);self.assertEqual(len(r["coverage_union_utc"]),1)
    self.assertTrue(r["coverage_union_utc"][0][0]<r["confirmed_separation_utc"]<r["coverage_union_utc"][0][1])
    self.assertTrue(r["coverage_union_utc"][0][1].startswith(r["official_last_contact_date"]))
    self.assertTrue(all("rec" in x["file"] and len(x["sha256"])==64 for x in r["sources"]))
    self.assertIn("REFERENCE ONLY",r["role"])
    ss=rows("reference_switches.csv");self.assertEqual(len(ss),r["all_OD_boundaries"]["count"])
    self.assertAlmostEqual(max(float(x["archival_position_jump_km"]) for x in ss),r["all_OD_boundaries"]["max_position_km"])
 def test_actual_maneuver_corroboration(self):
    op=obj("operations_force_inputs.json");q=obj("sept26_dynamics_check.json")
    self.assertEqual(op["paired_cruise_dump_count"],67);self.assertEqual(op["resolved_cruise_dump_count"],50)
    self.assertEqual(sum("ACS_MODE_SEL_THR" in r["discussion"] for r in op["sept26_logged_effort"]),2)
    self.assertTrue(.32<q["event_input"]["dv"]<.40)
    a,b=[q["reverse_pre_feature_diagnostic"][k] for k in ("omitted","included")];self.assertEqual((a["n"],b["n"]),(35,35));self.assertLess(b["velocity_rmse_ms"],a["velocity_rmse_ms"])
 def test_source_mass_and_end_are_not_imagined(self):
    d=obj("operations_source_manifest.json");s=next(r for r in d["historical_engineering_inputs"] if r["file"]=="maven_orb_updated_nodups.sff")
    self.assertEqual(s["reconstructed_rows"],743446);self.assertEqual(s["nonzero_dmass_records"],0);self.assertEqual(s["other_records"],0)
    self.assertTrue(s["latest_accumulation_end_ET"].startswith("2025-12-04"))
 def test_final_anomaly_not_explained_by_OD_file_or_derived_mass(self):
    q=obj("terminal_dynamics_check.json");self.assertGreater(q["actual_final_small_forces_record"]["kernel_minus_last_record_s"],86400)
    for r in q["runs"]:
        self.assertLess(r["metrics"]["prior_to_final_kernel"]["position_rmse_km"],1)
        self.assertGreater(r["metrics"]["final_reconstruction"]["position_rmse_km"],30)
        self.assertGreater(r["separate_final_OD_seed_control"]["holdout"]["position_rmse_km"],30)
 def test_real_cruise_initial_value_integration_not_reference_sampling(self):
    q=obj("continuous_operational_trial.json");z=rows("diagnostics/continuous_operational_trial_samples.csv");self.assertTrue(q["no_state_resets"]);self.assertFalse(q["full_lifecycle_accepted"]);self.assertTrue(q["moi_capture_achieved"])
    self.assertEqual(q["resolved_cruise_dump_count"],50);self.assertTrue(q["initial_position_fixed_to_NAV"]);self.assertTrue(z[0]["epoch_utc"].startswith("2013-11-18T19:20:45") or z[0]["epoch_utc"].startswith("2013-11-18T19:20:44.999"))
    self.assertEqual({x["center"] for x in z},{"10","499"});self.assertTrue(all(float(x["mass_kg"])>809 for x in z))
    self.assertTrue(all(float(a["et_seconds_from_2014sep18_tdb"])<float(b["et_seconds_from_2014sep18_tdb"]) and float(b["mass_kg"])<=float(a["mass_kg"])+1e-5 for a,b in zip(z,z[1:])))
    self.assertIn("NAV_correlated_DeltaV_mode_20140926",[b["name"] for b in q["burns_calibrated_locally"]]);self.assertGreater(q["metrics"]["science"]["position_rmse_km"],3)
if __name__=="__main__":unittest.main()

