"""Compare a separately generated set of 326 model windows against the frozen CSV; do not overwrite it."""
import argparse,csv,json,hashlib
from pathlib import Path
import numpy as np
from build_odyssey_postcapture import digest,jwrite
def main(canonical,repeat):
 name='MARS_ODYSSEY_pass_windows.csv';sm='MARS_ODYSSEY_pass_windows_summary.json';chk=json.loads((repeat/sm).read_text('utf8'))
 def ss(p):
  with p.open(newline='',encoding='utf8') as f:rr=list(csv.DictReader(f))
  return [(r['orbit_independent_arc'],r['jd_tdb']) for r in rr],np.array([[float(r[k]) for k in ['x_mci_km','y_mci_km','z_mci_km','vx_mci_kms','vy_mci_kms','vz_mci_kms']] for r in rr])
 i,x=ss(canonical/name);ii,y=ss(repeat/name);assert i==ii and len(x)==2282
 z=y-x;a=np.linalg.norm(z[:,:3],axis=1);b=1000*np.linalg.norm(z[:,3:],axis=1)
 jwrite(canonical/'MARS_ODYSSEY_pass_event_crosscheck.json',{'frozen_csv_sha256':digest(canonical/name),'separate_csv_sha256':digest(repeat/name),'distinct_replay_pos_rms_km':float(np.mean(a*a)**.5),'distinct_replay_pos_max_km':float(a.max()),'distinct_replay_vel_rms_ms':float(np.mean(b*b)**.5),'distinct_replay_vel_max_ms':float(b.max()),'note':'Separate execution, four vs three workers. Initial conditions/forces unchanged; interpolation-cache histories lead to small numerical differences. Frozen artifact not overwritten. Exact event minima evaluated from integration dense output, not sampled CSV.','event_comparisons':chk['event_comparisons'],'signed_y_impulses_sum_ms':chk['total_summed_measured_y_impulse_ms'],'events':{n:{k:v[k] for k in ['model_minus_archived_peri_height_km','model_minus_archived_peri_seconds']} for n,v in chk['passes'].items()}})
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('--canonical',type=Path,required=True);a.add_argument('--repeat',type=Path,required=True);v=a.parse_args();main(v.canonical,v.repeat)

