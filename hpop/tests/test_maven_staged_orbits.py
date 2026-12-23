"""MAVEN archived stage contracts; stdlib, no downloads, no repeated fitting."""
import csv,json,math,unittest
from pathlib import Path
R=Path(__file__).resolve().parents[2]
OUT=R/"hpop/outputs/maven_staged_orbits"
def js(p):return json.loads(p.read_bytes())
def rows(p):
    with p.open(encoding="utf-8",newline="") as f:return list(csv.DictReader(f))
class HistoricalStages(unittest.TestCase):
    def test_model_epoch_frame_contract_and_vector_metrics(self):
        for kind in ("PRM","SCI"):
            d=js(OUT/kind/"summary.json");z=rows(OUT/kind/"hourly.csv");q=[r for r in z if int(r["outside_calibration"])]
            self.assertEqual(len(q),d["holdout"]["n"]);self.assertEqual([z[0]["epoch_utc"],z[-1]["epoch_utc"]],d["served_hourly_scope_utc"])
            self.assertTrue(d["scoring"]["no_per_sample_state_snap"]);self.assertFalse(d["scoring"]["independent_tracking"])
            self.assertTrue(all(float(y["jd_tdb"])>float(x["jd_tdb"]) for x,y in zip(z,z[1:])))
            self.assertIn("-202",d["frame"]);self.assertIn("499",d["frame"])
            self.assertIsNone(d["absolute_RMSE_acceptance"])
            for f,k in [("position_error_km","position_rmse_km"),("velocity_error_ms","velocity_rmse_ms")]:
                self.assertAlmostEqual(math.sqrt(sum(float(r[f])**2 for r in q)/len(q)),d["holdout"][k],places=6)
            self.assertGreater(d["min_peri_height_km"],0)
            mass=[float(r["mass_kg"]) for r in z];self.assertGreater(min(mass),d["dry_mass_guard_kg"])
            self.assertTrue(all(y<=x+1e-6 for x,y in zip(mass,mass[1:])))
    def test_maneuvers_events_and_separate_reference(self):
        a,b=[js(OUT/k/"summary.json") for k in ("PRM","SCI")]
        self.assertEqual([x["name"] for x in a["burns"]],["PRM1","PRM2"])
        for sim,actual in zip(a["burns"],(455,79.2)):self.assertAlmostEqual(sim["dv"],actual,delta=.5)
        for q in (a,b):self.assertEqual(q["events"]["matched_unique_count"],q["events"]["nav_peri_count"])
        self.assertEqual(b["burns"][0]["name"],"OTM272");self.assertIn("equivalent",b["burns"][0]["representation"])
        self.assertEqual(b["events"]["science_envelopes"]["in_period_envelope"],b["events"]["science_envelopes"]["elapsed_periods"])
        self.assertEqual(b["events"]["science_envelopes"]["in_incl_envelope"],b["events"]["science_envelopes"]["peri_count"])
        self.assertAlmostEqual(b["events"]["OTM272_peri_lowering_km"]["nav"],-19.92,places=2)
        self.assertGreater(b["operations_comparison"]["out_of_3km_count"],0);self.assertFalse(b["operations_comparison"]["formal_acceptance"])
        self.assertIsNone(b["same_epochs_legacy"]);self.assertEqual(a["same_epochs_legacy"]["n"],a["holdout"]["n"])
        self.assertTrue(max(b["effective_drag_training"]["training_utc"])<b["scoring"]["heldout_first_last_utc"][0])
    def test_existing_web_variant_and_new_data_are_all_present(self):
        v=js(R/"webui/data/model_variants/MAVEN.json")["variants"];z={r["id"]:r for r in v}
        self.assertEqual(len(v),len(z));self.assertIn("historical_arrival_7d",z)
        for k in ("PRM","SCI"):
            x=z["historical_"+k.lower()+"_orbit_stage"];d=js(R/x["summary_path"])
            self.assertEqual((R/"webui"/x["trajectory_url"]).read_bytes(),(OUT/k/"hourly.csv").read_bytes())
            self.assertEqual(x["holdout_n"],d["holdout"]["n"]);self.assertEqual((x["start_utc"],x["end_utc"]),tuple(d["served_hourly_scope_utc"]))
    def test_continuity_trials_not_acceptable_splices(self):
        a=js(OUT/"PRM"/"joined_trial.json");b=js(OUT/"COMMISSION"/"continuity_trial.json")
        self.assertTrue(a["zero_state_jump"]);self.assertTrue(b["zero_state_jump_at_oct4"])
        self.assertEqual([x["name"] for x in b["burns"]],["PLM2","PLM3"])
        self.assertEqual(b["cancelled"],["PRM3","PLM4"]);self.assertGreater(b["nov16_error_vs_nav"]["position_km"],100)
        self.assertGreater(js(OUT/"PRM"/"summary.json")["discontinuity_if_spliced_to_arrival"]["position_km"],100)
    def test_blind_9p5_days_no_state_reset_or_overclaim(self):
        f=OUT/"SCI";d=js(f/"blind_9p5d_check.json");z=rows(f/"blind_9p5d_residuals.csv");fresh=[q for q in z if int(q["unseen_beyond_cached_science"])]
        self.assertEqual(len(z),228);self.assertEqual(d["duration_days"],9.5);self.assertGreater(len(fresh),0)
        self.assertEqual(len(fresh),d["after_previous_validation_end"]["n"]);self.assertIn("NO reseed",d["source_state"])
        self.assertAlmostEqual(math.sqrt(sum(float(q["position_km"])**2 for q in fresh)/len(fresh)),d["after_previous_validation_end"]["position_rmse_km"],places=7)
        self.assertEqual([u<=v for u,v in zip(d["max_absolute_differences_vs_NAV"],d["direct_flight_prediction_budget_values"])],d["all_228_sampled_epochs_inside_each_budget"])
if __name__=="__main__":unittest.main()

