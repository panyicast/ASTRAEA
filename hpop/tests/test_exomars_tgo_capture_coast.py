"""Independent audit of the archived ExoMars TGO product and common sample selection."""
import csv, hashlib, io, json, os, unittest
from pathlib import Path
import numpy as np
R=Path(os.environ.get("ASTRAEA_TGO_REFERENCE_ROOT",Path(__file__).resolve().parents[2]))
O=Path(os.environ.get("ASTRAEA_TGO_PRODUCT_ROOT",R))
class TGO(unittest.TestCase):
    def setUp(self):
        self.s=json.loads((O/'hpop/outputs/exomars_tgo_capture_coast/summary.json').read_text('utf8'))
        self.v=json.loads((O/'webui/data/model_variants/EXOMARS_TGO.json').read_text('utf8'))['variants'][0]
        with (O/'webui'/self.v['trajectory_url']).open(encoding='utf8') as f: self.a=list(csv.DictReader(f))
    def test_same_samples_units_reference_and_scores(self):
        p=R/'hpop/data/flight_ephem/exomars_tgo/horizons_mars_arr_1h.txt'
        if not p.exists():self.skipTest('Optional local Horizons material missing')
        header,data=p.read_text('utf8').split('$$SOE');self.assertIn('ExoMars16 TGO (spacecraft) (-143)',header);self.assertIn('Mars (499)',header)
        ref={float(x[0]):np.array(x[2:8],float) for x in csv.reader(io.StringIO(data.split('$$EOE')[0].strip()))}
        cols=['x_mci_km','y_mci_km','z_mci_km','vx_mci_kms','vy_mci_kms','vz_mci_kms']
        a=self.a;j=np.array([float(x['jd_tdb']) for x in a]); y=np.array([[float(x[c]) for c in cols] for x in a])
        self.assertTrue(np.all(np.diff(j)>0));self.assertTrue(np.array_equal(y[0],ref[j[0]]));self.assertFalse(int(a[0]['outside_calibration']))
        mask=np.array([bool(int(x['paired_legacy_holdout'])) for x in a]); self.assertEqual(int(mask.sum()),self.v['holdout_n']);self.assertFalse(mask[0])
        tru=np.vstack([ref[t] for t in j[mask]])
        with (R/'hpop/outputs/trajectories/EXOMARS_TGO_full.csv').open(encoding='utf8') as f: base=list(csv.DictReader(f))
        tbase=np.array([float(x['jd_tdb']) for x in base]); ybase=np.array([[float(x[c]) for c in cols] for x in base]);phase=[x['phase'] for x in base]
        common=[]
        for idx,t in enumerate(j[1:],1):
            q=tbase.searchsorted(t); okay=(tbase[q]==t or (phase[q]==phase[q-1] and tbase[q]-tbase[q-1]<=1))
            self.assertEqual(mask[idx],okay)
            if okay:common.append([np.interp(t,tbase,v) for v in ybase.T])
        for b,prefix in ((y[mask],''),(np.array(common),'baseline_')):
            diff=b-tru;rp=np.sqrt(np.mean(np.sum(diff[:,:3]**2,axis=1)));rv=1000*np.sqrt(np.mean(np.sum(diff[:,3:]**2,axis=1)))
            self.assertAlmostEqual(rp,self.v[prefix+'pos_rmse_km'],places=6);self.assertAlmostEqual(rv,self.v[prefix+'vel_rmse_ms'],places=6)
        self.assertEqual(self.s['full_legacy_recheck']['n'],190)
        self.assertAlmostEqual(self.s['full_legacy_recheck']['pos_rmse_km'],58778.145339,places=5)
        self.assertAlmostEqual(self.s['full_legacy_recheck']['vel_rmse_ms'],671.308411,places=5)
    def test_integrity_geometry_and_numerics(self):
        s=self.s
        for p,sha in s['hashes'].items():
            q=R/p
            if not q.exists(): self.skipTest('Optional source inputs missing')
            with q.open('rb') as f:self.assertEqual(sha,hashlib.file_digest(f,'sha256').hexdigest())
        self.assertEqual(self.v['start_utc'],self.a[0]['epoch_utc']);self.assertEqual(self.v['end_utc'],self.a[-1]['epoch_utc'])
        g=s['geometry'];self.assertLess(g['first_apoapsis_utc'],g['periapsis_utc']);self.assertLess(g['periapsis_utc'],s['end_utc']);self.assertGreater(g['second_apoapsis_utc'],s['end_utc'])
        ext=s['supplemental_newer_epochs_only'];extra=O/ext['source_file']
        self.assertTrue(extra.is_file())
        with extra.open('rb') as ff:self.assertEqual(ext['raw_sha256'],hashlib.file_digest(ff,'sha256').hexdigest())
        self.assertGreater(ext['start_utc'],s['end_utc']);self.assertGreater(ext['score']['n'],150)
        self.assertLess(abs(g['model_minus_navigation_period_seconds']),60.) # consistency with independent export; not official tolerance
        self.assertTrue(g['first_periapsis_in_described_band'])
        self.assertTrue(g['closed_bound']);self.assertGreater(g['periapsis_radial_ellipsoid_altitude_km'],0)
        self.assertEqual(s['physical_audit']['actual_aerobraking_start_utc_date'],'2017-03-15')
        self.assertLess(s['physical_audit']['numerical_refinement_max_km'],.01);self.assertLess(s['physical_audit']['numerical_refinement_max_ms'],.005) # integration stability, not ESA tolerances
if __name__=='__main__':unittest.main()
