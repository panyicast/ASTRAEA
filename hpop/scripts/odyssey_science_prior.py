"""Forecast a 21-day historical mapping window with a single bounded tangential residual
estimated ONLY from the immediately preceding seven days. Compare to 65x65 free coasting.
The fitted net acceleration cannot identify drag or wheel-unload contributions separately.
"""
import argparse,json
from pathlib import Path
import numpy as np
from build_odyssey_postcapture import ROOT,CACHE,DAY,fm_new,solve,states,hread,export,jwrite,jd_tdb_to_utc_iso,GM_MARS,digest
from odyssey_science_gravity import install
from odyssey_science_21day import evaluate
class Emp:
 def __init__(self,fm,a): self.base=fm;self.a=a
 def acceleration(self,j,r,v,mass_kg):
  return self.base.acceleration(j,r,v,mass_kg=mass_kg)+self.a*(v/np.linalg.norm(v))/1000
def run(cache,out,case):
 ep,fm=fm_new(ROOT);g=install(fm,cache,65);pre=hread(cache/('science_prior.txt' if case=='feb' else 'science_blind_prior.txt'));z=hread(cache/('mapping_init.txt' if case=='feb' else 'science_blind_init.txt'))[0]
 assert np.max(pre[:,0])<=z[0]+1e-8 and z[0]-pre[0,0]>=6.99
 en=lambda r,v:np.dot(v,v)/2-GM_MARS/np.linalg.norm(r)
 samples=[]
 for q0,q1 in zip(pre[:-1],pre[1:]):
  t=(q1[0]-q0[0])*DAY;sp=solve(q0[0],np.r_[q0[1:],456.],t,[],fm)
  yy=sp[-1][3].y[:,-1];n=61;vavg=np.mean(np.linalg.norm(states(sp,np.linspace(0,t,n))[:,3:6],axis=1))
  res=1000*(en(q1[1:4],q1[4:7])-en(yy[:3],yy[3:6]))/(t*vavg)
  samples.append(float(res))
 # Fixed pre-test robust estimator; 0.12 micrometre/s² explicitly an engineering cap,
 # about twice the documented upper mean daily AMD contribution, allowing for other unresolved forces.
 at=float(np.clip(np.median(samples),-1.2e-7,1.2e-7))
 print('historical prior',case,at,np.mean(samples),flush=True)
 j=z[0];x=np.r_[z[1:],456.];stop=21*DAY;emp=Emp(fm,at);s=solve(j,x,stop,[],emp)
 out.mkdir(exist_ok=True,parents=True);p=out/f'MARS_ODYSSEY_science21_{case}_prior.csv';export(s,j,p,ep)
 q=hread(cache/('science21_test.txt' if case=='feb' else 'science_blind_test.txt'))
 stats={'case':case,'start_utc':jd_tdb_to_utc_iso(j),'end_utc':jd_tdb_to_utc_iso(j+21),'csv_sha256':digest(p),'gravity':g,'source_prior_interval_utc':[jd_tdb_to_utc_iso(pre[0,0]),jd_tdb_to_utc_iso(pre[-1,0])],'prior_subarcs':len(samples),'signed_tangential_acc_ms2':at,'training_specific_acc_samples_ms2':samples,'coast_mass_assumption':'456 kg, archival aerobraking mean; approximate mapping SRP area/mass','direct_daily_unloads_available_here':False,'test_after_build':True,'groups':evaluate(s,j,q,stop),'note':'One prior NAV state per 6h turn; segment endpoint energy differences estimate past mean non-gravitational along-velocity acceleration. No test state used to estimate coefficients or correct the 21d forecast.'}
 if case=='mar':
  b=solve(j,x,stop,[],fm);stats['same_initial_no_empirical']=evaluate(b,j,q,stop)
 gates=stats['groups']['all']['rtn'];cross=stats['groups']['equator_crossings'];stats['prediction_gate']={k:gates[k]['max_abs_km']<=v for k,v in [('downtrack',20),('crosstrack',10),('radial',10)]}|{'equator_time':cross['within_6s']==cross['ref_count']}
 jwrite(out/f'MARS_ODYSSEY_science21_{case}_prior_summary.json',stats);print(case,stats['prediction_gate'],gates,cross,flush=True);ep.close()
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',type=Path,required=True);p.add_argument('--cache',type=Path,default=CACHE);p.add_argument('--case',choices=['feb','mar'],required=True);a=p.parse_args();run(a.cache,a.out,a.case)

