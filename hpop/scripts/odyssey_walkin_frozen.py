"""Post-freeze, new cadence and phase for final continuous walk-in solution. No fitting."""
import argparse,hashlib,json,urllib.request
from pathlib import Path
import numpy as np
from fetch_odyssey_postcapture import CACHE,horizon
from build_odyssey_postcapture import ROOT,DAY,eval_csv,hread,met,jwrite,digest
def main(out,cache,fetch):
 p=out/'MARS_ODYSSEY_walkin.csv';sm=json.loads((out/'MARS_ODYSSEY_walkin_summary.json').read_text('utf8'));assert digest(p)==sm['model_csv_sha256']
 b=cache/'walkin_frozen_37m.txt';url=horizon('2001-10-26 00:19','2001-11-07 17:55','37 m')
 if not b.exists() and fetch:
  raw=urllib.request.urlopen(url,timeout=55).read();assert b'$$SOE' in raw and b'Odyssey_merged' in raw;b.write_bytes(raw)
 q=hread(b);n0=len(q)
 for c in sm['force_calibration']:
  l,h=c['calibration_jd_interval'];q=q[(q[:,0]<l)|(q[:,0]>h)]
 for key in ('walkin_test','walkin_late_test'):
  observed=hread(cache/(key+'.txt'))[:,0]
  q=q[np.array([min(abs(observed-x))*DAY>1 for x in q[:,0]])]
 model=met(eval_csv(p,q));orig=ROOT/'hpop/outputs/trajectories/MARS_ODYSSEY_full.csv'
 import csv
 with orig.open(newline='') as f:rr=list(csv.DictReader(f))
 js=np.array([float(r['jd_tdb']) for r in rr]);ph=np.array([r['phase'] for r in rr]);i=np.searchsorted(js,q[:,0]);ok=(i>0)&(i<len(js));i=np.clip(i,1,len(js)-1);ok&=ph[i-1]==ph[i];v=q[ok]
 stats={'new_grid':url,'generated_n':n0,'unseen_n':len(q),'frozen_sha256':digest(p),'new_reference_sha256':digest(b),'same_solution_not_independent_DSN':True,'all':model,'legacy_overlap_new':met(eval_csv(p,v)),'legacy_overlap_old':met(eval_csv(orig,v)),'phase_training_windows_and_all_old_diagnostic_grid_coincidences_removed':True}
 jwrite(out/'MARS_ODYSSEY_walkin_frozen.json',stats);print(stats)
if __name__=='__main__':
 a=argparse.ArgumentParser(description=__doc__);a.add_argument('--out',type=Path,required=True);a.add_argument('--cache',type=Path,default=CACHE);a.add_argument('--fetch',action='store_true');v=a.parse_args();main(v.out,v.cache,v.fetch)

