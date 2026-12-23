"""Local regression tests for evidence classification, interval masking, guards and units."""
import json
from pathlib import Path
import tempfile
import unittest
import sys

import numpy as np
ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT/"webui"), str(ROOT/"hpop/scripts")]
from build_quality_catalog import coverage, legacy_arcs, reports_index
from validate_cached_arcs import compare, parse_horizons


def make_rows(times, xyzv=None):
    return np.array([[x, *(xyzv or [0]*6)] for x in times], dtype=float)


class QualityEvidenceTest(unittest.TestCase):
    def test_interpolation_no_extrapolation_phase_crossing_gap_or_ambiguous_epoch(self):
        model = make_rows([0, 0, 1, 2, 4], [1, 0, 0, 0.002, 0, 0])
        out = compare(model, ["a","a","a","b","b"], make_rows([-1,0,.5,1,1.5,3,4,5]))
        self.assertEqual(out["excluded"], {"outside":2, "ambiguous_epoch":1, "phase_boundary":1, "long_gap":1})
        self.assertEqual((out["n_samples"],out["sample_start_jd_tdb"],out["sample_end_jd_tdb"]), (3,.5,4))
        self.assertEqual(out["pos_rmse_km"], 1)
        self.assertEqual(out["vel_rmse_ms"], 2)
        single = compare(model, ["a"]*5, make_rows([-3,-2,1]))
        self.assertEqual(single["status"], "insufficient_overlap")
        self.assertNotIn("pos_rmse_km", single)

    def test_reject_destination_wrong_center_and_frame(self):
        text = ("Target body name: Test (spacecraft) (-5)\nCenter body name: Earth (399)\n"
            "Center-site name: BODY CENTER\nOutput units: KM-S\nReference frame: ICRF\n"
            "Output type: GEOMETRIC cartesian states\nJDTDB\n$$SOE\n"
            "1,x,1,2,3,4,5,6\n2,x,1,2,3,4,5,6\n$$EOE\n")
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)/"reference.txt"
            p.write_text(text,encoding="utf-8")
            self.assertEqual(parse_horizons(p,-5,399)[0].shape,(2,7))
            for bad, error in [(text.replace("Test (spacecraft) (-5)","Comet (190)"),"wrong_target"),
                (text.replace("Earth (399)","Sun (10)"),"wrong_center"),
                (text.replace("ICRF","B1950"),"incompatible_frame_units_or_timescale")]:
                p.write_text(bad,encoding="utf-8")
                with self.assertRaisesRegex(ValueError,error):
                    parse_horizons(p,-5,399)

    def test_actual_primary_and_branch_epochs(self):
        self.assertEqual(coverage({"jd":[1,2],"utc":["a","b"]})["start_utc"], "a")
        self.assertEqual(coverage({"jd":[2,3],"utc":["b","c"]})["end_utc"], "c")
        for t in ({"jd":[2,1],"utc":["x","y"]},{"jd":[1],"utc":[]}):
            with self.assertRaises(ValueError):
                coverage(t)

    def test_numeric_report_not_a_pass_and_unavailable_not_numeric(self):
        arcs = list(legacy_arcs({"arcs":[{"label":"one","pos_rmse_km":0.0,"vel_rmse_ms":3}]}))
        self.assertEqual(len(arcs),1)
        self.assertEqual(arcs[0]["status"],"reported")
        for d in ({"compared":False,"pos_rmse_km":2,"vel_rmse_ms":3},
                  {"pos_rmse_km":True,"vel_rmse_ms":3},
                  {"pos_rmse_km":1,"vel_rmse_ms":float("nan")}):
            self.assertFalse(list(legacy_arcs(d)))

    def test_group_mapping_and_target_only(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            base=root/"hpop/outputs"
            base.mkdir(parents=True)
            (base/"group_validation.json").write_text(json.dumps({
                "M":{"source":"old report","pos_rmse_km":1,"vel_rmse_ms":2},
                "N":{"compared":False}}))
            (base/"tianwen_2_validation.json").write_text(json.dumps({
                "source":"Target Ephemerides: comet & asteroid","pos_rmse_km":2,"vel_rmse_ms":4}))
            rs=reports_index(root,{"M","N","TIANWEN_2","X"},base/"fresh")
            self.assertEqual(rs["M"]["grade"],"B")
            self.assertEqual(rs["N"]["state"],"explicit_no_comparison")
            self.assertEqual(rs["TIANWEN_2"]["state"],"target_only")
            self.assertFalse(rs["TIANWEN_2"]["arcs"])
            self.assertNotIn("X",rs)


if __name__=="__main__":
    unittest.main()

