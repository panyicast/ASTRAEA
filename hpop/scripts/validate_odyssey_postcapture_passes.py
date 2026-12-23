"""Validate every available Odyssey measured drag-pass window as separate initial-value problems.
One Horizons state 20 min BEFORE each periapsis initializes both HPOP/replay and HPOP/no-drag.
No post-initial spacecraft state is used as a force calibration. This is not one continuous track.
"""
import argparse,concurrent.futures,csv,json,multiprocessing,sys
from pathlib import Path
import numpy as np
from build_odyssey_postcapture import ROOT,CACHE,DAY,DRY,accfile,rawacc,fm_new,hread,met,solve,states,jwrite,digest,jd_tdb_to_utc_iso,alt,orbs
from scipy.optimize import minimize_scalar
E=None
def worker(root):
 global E,F
 E,F=fm_new(root)
def grids(cache,kind):
 d=cache/'passes';labels=json.loads((d/(kind+'_epochs.json')).read_text())
 q=np.vstack([hread(p) for p in sorted(d.glob(kind+'_*.txt'))]);ls=np.array(labels)
 if len(q)!=len(ls) or np.max(np.abs(q[:,0]-ls[:,2]))>1e-8:raise ValueError('reference label mismatch')
 return {int(n):q[ls[:,0]==n] for n in np.unique(ls[:,0])}
def work(args):
 n,cache,zz,q,mass,window,nav_alt=args;z=zz[0];j=z[0];x=np.r_[z[1:],mass]
 try:e,c=rawacc(accfile(cache,n),j)
 except (FileNotFoundError,ValueError) as exc:return (n,{'skip':str(exc)},[])
 if not (0<e[0]<e[1]<window):return (n,{'skip':'raw arc not contained in declared local window'},[])
 target=(q[:,0]-j)*DAY
 s0=solve(j,x,window,[],F);s=solve(j,x,window,[e],F);y=states(s,target);baseline=states(s0,target);dr=y[:,:6]-q[:,1:];d0=baseline[:,:6]-q[:,1:]
 # Do not connect arcs in output. Compact independent modeled MCI state rows at local epochs.
 rows=[[n,jd_tdb_to_utc_iso(u[0]),f'{u[0]:.11f}',*map(float,a)] for u,a in zip(q,y)]
 minimum=minimize_scalar(lambda t:np.linalg.norm(states(s,[t])[0][:3]),bounds=(1020,1380),method='bounded')
 tt=float(minimum.x);hh=alt(j+tt/DAY,states(s,[tt])[0])
 return (n,{'model':met(dr),'control':met(d0),'source':c,'max_initial_resets_per_local_arc':0,'model_minus_archived_peri_height_km':hh-nav_alt,'model_minus_archived_peri_seconds':tt-1200},rows)
def main(cache,out,workers):
 seed=grids(cache,'seed');test=grids(cache,'test');assert seed.keys()==test.keys();mass=float((cache/'SC_DATA.TAB').read_text().splitlines()[-1].split()[-1]);win=3000.
 nav=orbs(cache)
 with concurrent.futures.ProcessPoolExecutor(max_workers=workers,initializer=worker,initargs=(ROOT,)) as pool:
  res=list(pool.map(work,[(n,cache,seed[n],test[n],mass,win,nav[n][2]) for n in sorted(seed)],chunksize=5))
 out.mkdir(exist_ok=True,parents=True)
 with (out/'MARS_ODYSSEY_pass_windows.csv').open('w',newline='',encoding='utf8') as f:
  w=csv.writer(f);w.writerow(['orbit_independent_arc','epoch_utc','jd_tdb','x_mci_km','y_mci_km','z_mci_km','vx_mci_kms','vy_mci_kms','vz_mci_kms','conditional_mass_kg'])
  for _,_,rows in res:w.writerows(rows)
 successful=[r[1] for r in res if 'model'in r[1]]
 def agg(k,m):
  den=sum(r[k]['n'] for r in successful);return sum(r[k][m]**2*r[k]['n'] for r in successful)**.5/den**.5
 result={'scope':'Separate pre-registered seed -1200 s to +1800 s at PDS orbital periapsis; 7 independent holdout epochs per complete measured pass. No stitching, steering or per-pass state/force fit after seed. Failed telemetry data omitted and enumerated. No metric outside these windows. CSV contains modeled states, not the validation states.','data_set':'ODY-M-ACCEL-2-ACCELDATA-V2.0 (1 s Y acceleration, bias estimated separately per pass); JPL Horizons -53 / Mars (499), geometric ICRF TDB','mass_basis':'456.0 kg PDS aerobraking calibration average, not instantaneous telemetry','documented_missing':[1,2,3,4,5,6,7,8,9,327],'complete_n':len(successful),'unusable':{n:w['skip'] for n,w,_ in res if 'skip' in w},'holdout_n':7*len(successful),'window_duration_min':50,'results':{key:{m:agg(key,m) for m in ['pos_rmse_km','vel_rmse_ms']} for key in ['model','control']},'passes':{n:w for n,w,_ in res},'postfit':False}
 hw=np.array([s['model_minus_archived_peri_height_km'] for s in successful]);tw=np.array([s['model_minus_archived_peri_seconds'] for s in successful]);result['event_comparisons']={'jointly_inside_1p5km_225s':int(np.sum((abs(hw)<=1.5)&(abs(tw)<=225))),'max_abs_altitude_km':float(max(abs(hw))),'max_abs_time_s':float(max(abs(tw))),'interpretation':'Deterministic replay comparison against archived NAIF orbit events, not the operational forecasting requirement: archive peri times also scheduled the local seed and sensor timing carries information.'};result['total_summed_measured_y_impulse_ms']=float(sum(r['source']['signed_drag_integral_ms'] for r in successful))
 jwrite(out/'MARS_ODYSSEY_pass_windows_summary.json',result);print({k:result[k] for k in ['complete_n','unusable','holdout_n','results','event_comparisons']},flush=True)
if __name__=='__main__':
 multiprocessing.freeze_support();a=argparse.ArgumentParser(description=__doc__);a.add_argument('--cache',type=Path,default=CACHE);a.add_argument('--out',type=Path,required=True);a.add_argument('--workers',type=int,default=3);v=a.parse_args();main(v.cache,v.out,v.workers)

