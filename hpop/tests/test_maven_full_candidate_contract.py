"""One physical MAVEN artifact, explicitly rejected, with reproducible whole-phase failure evidence."""
import csv,hashlib,json,math,unittest
from pathlib import Path
OUT=Path(__file__).resolve().parents[2]/"hpop/outputs/full_mission_candidates/MAVEN"
def _matches_sha256(path, expected):
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() == expected:
        return True
    # Windows-generated CSVs are stored with LF in Git index (core.autocrlf)
    # while archived provenance records the original CRLF bytes.
    crlf = raw.replace(b"\r\n", b"\n").replace(b"\n", b"\r\n")
    return hashlib.sha256(crlf).hexdigest() == expected
class CandidateContract(unittest.TestCase):
 def test_one_sun_centered_model_rejected_not_public(self):
    q=json.loads((OUT/"assessment.json").read_bytes())
    self.assertIs(q["full_life_accepted"],False);self.assertIsNone(q["accepted_canonical_dataset"]);self.assertFalse(q["public_data_changed"])
    p=OUT/q["candidate_file"];self.assertTrue(_matches_sha256(p,q["candidate_sha256"]))
    with p.open(encoding="utf-8",newline="") as f:z=list(csv.DictReader(f))
    self.assertEqual(len(z),q["rows"]);self.assertEqual(len(z),4650)
    self.assertEqual([z[0]["utc"],z[-1]["utc"]],q["model_range_utc"]);self.assertEqual({x["origin_naif_id"] for x in z},{"10"})
    self.assertEqual({x["frame"] for x in z},{"J2000"});self.assertTrue(all(math.isfinite(float(x[k])) for x in z for k in ("x_km","y_km","z_km","vx_km_s","vy_km_s","vz_km_s","mass_kg")))
    self.assertGreater(q["unmodeled_days_before_final_reconstructed_state"],4000)
 def test_final_position_sensitivity_rejected_and_science_failure_is_physical(self):
    q=json.loads((OUT/"assessment.json").read_bytes());s=q["sensitivity"];v=s["attempted_updates"]
    self.assertEqual(len(v),1);self.assertGreater(v[0]["after_km"],v[0]["before_km"])
    self.assertTrue(all(_matches_sha256(p,s["retained_identical_native_data_sha256"]) for p in (OUT/"diagnostics").glob("*_samples.csv")))
    sc=q["physics_sanity_checks"];per=sc["coarse_sampled_periapsis"];self.assertEqual(per["n_local_minima"],8)
    self.assertGreater(min(per["consecutive_minima_separations_hours"]),per["science_orbit_period_criterion_h"][1])
    mm=sc["mass_holdout"];self.assertTrue(mm["candidate_minus_reference_median_kg"] < -25);self.assertEqual(len(mm["reference_per_orbit_kg"]),4)
if __name__=="__main__":unittest.main()

