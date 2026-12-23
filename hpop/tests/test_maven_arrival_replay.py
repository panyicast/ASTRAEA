"""MAVEN-only output contract; uses small published artifacts without network/SPICE."""
import csv
import json
import math
import unittest
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/"hpop/outputs/maven_arrival_replay"

class MavenReplayDataTest(unittest.TestCase):
    def setUp(self):
        self.doc=json.loads((OUT/"summary.json").read_bytes())
        with (OUT/"hourly.csv").open(encoding="utf-8",newline="") as f:self.rows=list(csv.DictReader(f))
    def test_bounds_units_and_holdout(self):
        self.assertEqual(len(self.rows),169)
        self.assertTrue(all(float(a["jd_tdb"])<float(b["jd_tdb"]) for a,b in zip(self.rows,self.rows[1:])))
        q=[r for r in self.rows if int(r["outside_calibration"])]
        m=self.doc["metrics"][self.doc["primary_variant"]]["out_of_calibration_epochs"]
        self.assertEqual(len(q),m["n"])
        self.assertLess(len(q),len(self.rows))
        for key,column in [("position_rmse_km","position_error_km"),("velocity_rmse_ms","velocity_error_ms")]:
            self.assertAlmostEqual(math.sqrt(sum(float(r[column])**2 for r in q)/len(q)),m[key],places=7)
    def test_historical_limits_not_absolute_rmse(self):
        gates=self.doc["flight_event_requirements"]["checks"]
        self.assertEqual(len(gates),3)
        for g in gates:self.assertTrue(g["min"]<=g["value"]<=g["max"])
        self.assertIsNone(self.doc["acceptance_threshold"]["trajectory_rmse"])
        self.assertFalse(self.doc["canonical_primary_replaced"])
        self.assertEqual([b["name"] for b in self.doc["effective_burns"]],["MOI","PLM1"])
    def test_mass_and_mars_center(self):
        masses=[float(r["mass_kg"]) for r in self.rows]
        self.assertTrue(all(b<=a+.000001 for a,b in zip(masses,masses[1:])))
        self.assertTrue(min(masses)>self.doc["constraints"]["dry_mass_kg"])
        for r in self.rows:self.assertGreater(math.sqrt(sum(float(r[k+"_mci_km"])**2 for k in "xyz")),3376.2)
    def test_public_artifacts(self):
        v=json.loads((ROOT/"webui/data/model_variants/MAVEN.json").read_bytes())["variants"][0]
        self.assertEqual((ROOT/"webui"/v["trajectory_url"]).read_bytes(),(OUT/"hourly.csv").read_bytes())
        self.assertEqual(v["holdout_n"],self.doc["validation_partition"]["held_out_count"]
                         if "held_out_count" in self.doc["validation_partition"] else sum(int(r["outside_calibration"]) for r in self.rows))
        self.assertTrue((ROOT/v["summary_path"]).is_file())
        self.assertEqual(v["start_utc"],self.rows[0]["epoch_utc"])
        self.assertEqual(v["end_utc"],self.rows[-1]["epoch_utc"])

if __name__=="__main__":unittest.main()
