"""Check MESSENGER published coast products without trusting the optimizer's stored scores.
Set ASTRAEA_MESSENGER_REFERENCE_ROOT / ASTRAEA_MESSENGER_PRODUCT_ROOT to validate a staging run.
"""
import csv
import hashlib
import json
import os
from pathlib import Path
import unittest

import numpy as np

R=Path(os.environ.get('ASTRAEA_MESSENGER_REFERENCE_ROOT',Path(__file__).resolve().parents[2]))
O=Path(os.environ.get('ASTRAEA_MESSENGER_PRODUCT_ROOT',R))
U=O/'webui/data/model_variants'
S=O/'hpop/outputs/messenger_phase_coasts/summary.json'
H=R/'hpop/data/flight_ephem/messenger'
class MessengerCoastProductTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rep=json.loads(S.read_text('utf8'))
        cls.variants={v['id']:v for v in json.loads((U/'MESSENGER.json').read_text('utf8'))['variants']}
    def test_sources_and_legacy_reproducibility(self):
        for q,sha in self.rep['hashes'].items():
            src=R/q
            if not src.is_file(): self.skipTest('Archived inputs optional: '+q)
            with src.open('rb') as file: self.assertEqual(hashlib.file_digest(file,'sha256').hexdigest(),sha)
        for file,ref in [('horizons_helio_cruise_3d.txt',(806,32891266.93,5782.64)),('horizons_merc_moi_15m.txt',(433,20037.95,2061.31))]:
            s=self.rep['full_legacy_recheck'][file]
            self.assertEqual(s['n'],ref[0])
            self.assertAlmostEqual(s['pos_rmse_km'],ref[1],places=2)
            self.assertAlmostEqual(s['vel_rmse_ms'],ref[2],places=2)
    def test_no_implicit_reseeds_and_holdout_rmse_from_export(self):
        self.assertEqual(set(self.variants),{'post_moi','tcm3_to_tcm5'})
        for name,v in self.variants.items():
            with self.subTest(name=name):
                path=U/Path(v['trajectory_url']).name
                with path.open(encoding='utf8') as stream: rows=list(csv.DictReader(stream))
                flags=np.array([int(x['outside_calibration']) for x in rows],bool)
                self.assertFalse(flags[0]); self.assertTrue(np.all(np.diff(flags.astype(int))>=0)); self.assertEqual(sum(flags),v['holdout_n'])
                a=np.array([float(x['jd_tdb']) for x in rows]);self.assertTrue(np.all(np.diff(a)>0))
                self.assertTrue(all(x['phase']==name for x in rows))
                self.assertEqual(rows[0]['epoch_utc'],v['start_utc']); self.assertEqual(rows[-1]['epoch_utc'],v['end_utc'])
                tag,f=('meci','horizons_merc_moi_15m.txt') if name=='post_moi' else ('helio','horizons_helio_cruise_3d.txt')
                p=H/f
                if not p.exists(): self.skipTest('Optional Horizons exports required')
                header,block=p.read_text('utf8').split('$$SOE')
                self.assertIn('MESSENGER (spacecraft) (-236)',header)
                self.assertIn('Mercury (199)' if tag=='meci' else 'Sun (10)',header)
                refs={float(x[0]):np.array(x[2:8],float) for x in csv.reader(block.split('$$EOE')[0].strip().splitlines())}
                xyz=[i+'_'+tag+'_km' for i in 'xyz']+['v'+i+'_'+tag+'_kms' for i in 'xyz']
                pred=np.array([[float(row[x]) for x in xyz] for row in rows]);tru=np.vstack([refs[t] for t in a])
                self.assertTrue(np.array_equal(tru[0],pred[0]))
                err=pred[flags]-tru[flags]
                self.assertAlmostEqual(np.sqrt(np.mean(np.sum(err[:,:3]**2,axis=1))),v['pos_rmse_km'],places=7)
                self.assertAlmostEqual(1000*np.sqrt(np.mean(np.sum(err[:,3:]**2,axis=1))),v['vel_rmse_ms'],places=7)
                self.assertTrue(np.all(np.linalg.norm(err[:,:3],axis=1)>0))
                s=self.rep['arcs'][name];self.assertTrue(s['physical_checks']['positive_mass']);self.assertTrue(s['physical_checks']['no_crossing_central_body_at_nodes'])
                self.assertLess(s['numerical_refinement']['max_position_delta_km'],.005) # numerical stability check, not a flight requirement
                self.assertLess(s['numerical_refinement']['max_velocity_delta_ms'],.001)
        chk=self.rep['arcs']['post_moi']['historical_orbit_checks'];self.assertEqual(len(chk['within_range']),4);self.assertTrue(all(chk['within_range'].values()))
if __name__=='__main__': unittest.main()

