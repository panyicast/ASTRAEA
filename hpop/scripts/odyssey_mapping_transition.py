"""Continuous Jan 11 exit -> formal mapping (all five JPL-documented finite burns).
Independent window seed: not concatenated to the earlier November replay. Thrust magnitudes
and directions inferred from coarse navigation intervals, real durations imposed. Same inertial
state and mass throughout; no invented AMD events. Sparse official-event validation.
"""
import argparse,json
from pathlib import Path
import numpy as np
from build_odyssey_postcapture import ROOT,CACHE,DAY,fm_new,solve,states,hread,export,jwrite,jd_tdb_to_utc_iso,utc_to_jd_tdb,met
from build_odyssey_postcapture import burn_measure,rawacc,accfile,eval_csv,alt,mars_rotation_matrix,digest
from odyssey_science_gravity import install
from odyssey_science_21day import m_rtn
def main(cache,out):
 out.mkdir(exist_ok=True,parents=True);ep,fm=fm_new(ROOT);g=install(fm,cache,65);init=hread(cache/'exit_init.txt')[0];j=init[0];x=np.r_[init[1:],456.];stop=(utc_to_jd_tdb('2002-02-19T17:14:32Z')-j)*DAY
 e,acc=rawacc(accfile(cache,336),j);ev=[e];cal=[]
 for k,fn,ut,width,pub in [('exit','exit_burn','2002-01-11T08:18:00Z',1300,20),('jan15','jan15_train','2002-01-15T16:00:00Z',59000,56),('jan17','jan17_train','2002-01-17T22:00:00Z',3000,27),('jan28','jan28_train','2002-01-28T16:00:00Z',59000,1),('jan30','jan30_train','2002-01-30T20:14:00Z',2700,2)]:
  z=hread(cache/(fn+'.txt'));s,m=burn_measure(z,utc_to_jd_tdb(ut),j,x[6],fm,width,k);m['historical_value_ms']=pub;m['burn']=k;ev.append(s);cal.append(m)
 print('FIVE BURNS',[(c['burn'],c['start_model_utc'],c['effective_dv_ms']) for c in cal],flush=True)
 model=solve(j,x,stop,ev,fm);p=out/'MARS_ODYSSEY_transition.csv';export(model,j,p,ep)
 q=hread(cache/'transition_test.txt');q=q[q[:,0]<=j+stop/DAY]
 for c in cal:
  a,b=c['calibration_jd_interval'];q=q[(q[:,0]<a)|(q[:,0]>b)]
 d=eval_csv(p,q);ts=(q[:,0]-j)*DAY;y=states(model,ts);sv={}
 for k,c in enumerate(cal):
  burn=ev[k+1];t1=burn[1];grid=t1+np.arange(300,8000,45);xs=states(model,grid);ags=[alt(j+t/DAY,s) for t,s in zip(grid,xs)]
  mat=mars_rotation_matrix(j+(t1+300)/DAY);hh=np.cross(mat@xs[0,:3],mat@xs[0,3:6])
  sv[c['burn']]={'first_two_hour_ellipsoid_alt_min_max_km':[min(ags),max(ags)],'inclination_marseq_deg':float(np.degrees(np.arccos(hh[2]/np.linalg.norm(hh))))}
 rec={'start_utc':jd_tdb_to_utc_iso(j),'end_utc':jd_tdb_to_utc_iso(j+stop/DAY),'source_csv_sha256':digest(p),'gravity':g,'force_records':cal,'atmosphere':acc,'start_mass_kg':x[6],'end_mass_kg':model[-1][3].y[6,-1],'same_state_mass_through_all_5':True,'control_source':'no original after 2001-10-29','model_heldout':met(d),'components':m_rtn(d,q[:,1:]),'post_event_orbits':sv,'note':'January transition navigation reconstruction. Time-integrated physical candidate, not a retrospective precision orbit determination. Full screened burn-day windows excluded from validation; no daily attitude-control mass telemetry.'}
 jwrite(out/'MARS_ODYSSEY_transition_summary.json',rec);print(rec['model_heldout'],rec['post_event_orbits'],flush=True);ep.close()
if __name__=='__main__':
 a=argparse.ArgumentParser(description=__doc__);a.add_argument('--cache',type=Path,default=CACHE);a.add_argument('--out',type=Path,required=True);v=a.parse_args();main(v.cache,v.out)

