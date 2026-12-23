"""Regression tests against published mission packages (no network or propagation)."""
import json
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[2]
def read(relative): return json.loads((ROOT/relative).read_text("utf-8"))
def mission(mid): return read("webui/data/missions/"+mid+".json")


class MetadataTests(unittest.TestCase):
    def test_wave_launch_and_coverage(self):
        facts_path = ROOT / "hpop/data/horizons_launch_epochs.json"
        if not facts_path.is_file():
            self.skipTest("Optional local hpop/data/horizons_launch_epochs.json missing")
        facts = read("hpop/data/horizons_launch_epochs.json")
        cat = {m["mission_id"]:m for m in read("webui/data/catalog.json")["missions"]}
        self.assertEqual(40,len(facts))
        for mid,fact in facts.items():
            with self.subTest(mission=mid):
                p = mission(mid)
                s = read("hpop/outputs/"+mid.lower()+"_summary.json")
                source_path = ROOT / fact["source"]
                if source_path.is_file():
                    self.assertIn(fact["launch_utc"], source_path.read_text("utf-8"))
                for item in (s,p,cat[mid]):
                    self.assertEqual(item["launch_utc"],fact["launch_utc"])
                    self.assertEqual(item["trajectory_start_utc"],p["trajectory"]["utc"][0])
                    self.assertEqual(item["trajectory_end_utc"],p["trajectory"]["utc"][-1])
                self.assertEqual(p["year"],int(fact["launch_utc"][:4]))
        self.assertEqual(1965,cat["PIONEER_6"]["year"])
        self.assertNotEqual(cat["JWST"]["launch_utc"][:10],cat["JWST"]["trajectory_start_utc"][:10])

    def test_primary_ledger_and_split_mass(self):
        sources = read("hpop/outputs/mission_summary.json")
        for s in sources:
            mid=s["mission_id"]
            if mid=="07_CE5":s=read("hpop/outputs/ce5_full_summary.json")
            p=mission(mid); m=p["metrics"]; burns=s["maneuvers"]
            with self.subTest(mission=mid):
                self.assertEqual(m["metric_scope"],"primary_trajectory")
                self.assertEqual(len(burns),len(p["maneuvers"]))
                self.assertAlmostEqual(m["total_dv_ms"],sum(b["dv_mag_ms"] for b in burns), delta=0.051)
                self.assertAlmostEqual(m["propellant_used_kg"],sum(b["propellant_used_kg"] for b in burns), delta=0.051)
                self.assertAlmostEqual(m["spacecraft_dv_ms"]+m["carrier_dv_ms"],m["total_dv_ms"],delta=0.101)
                self.assertAlmostEqual(m["mass_initial_kg"]-m["mass_final_kg"],m["propellant_used_kg"]+m["net_nonpropulsive_mass_change_kg"],delta=0.101)
                self.assertGreaterEqual(m["all_branch_coverage"]["span_days"],m["tof_days"])
        ce5t=mission("04_CE5T1")["metrics"]
        self.assertEqual(0,ce5t["spacecraft_dv_ms"])
        self.assertGreater(ce5t["mission_with_extension"]["spacecraft_dv_ms"],3000)
        self.assertAlmostEqual(ce5t["all_branch_coverage"]["span_days"],93.256,places=2)
        self.assertAlmostEqual(ce5t["tof_days"],8.237,places=2)
        ce6=next(s for s in sources if s["mission_id"]=="10_CE6")
        self.assertAlmostEqual(ce6["propellant_used_kg"],3099.96,places=2)

    def test_all_catalog_delta_v(self):
        rows=read("webui/data/catalog.json")["missions"]
        for c in rows:
            with self.subTest(mission=c["mission_id"]):
                m=mission(c["mission_id"])["metrics"]
                if c.get("total_dv_ms") is not None and m.get("total_dv_ms") is not None:
                    self.assertAlmostEqual(c["total_dv_ms"],m["total_dv_ms"],delta=0.101)
                if "spacecraft_dv_ms" in c:
                    self.assertEqual(c["spacecraft_dv_ms"],m["spacecraft_dv_ms"])


if __name__ == "__main__":
    unittest.main()

