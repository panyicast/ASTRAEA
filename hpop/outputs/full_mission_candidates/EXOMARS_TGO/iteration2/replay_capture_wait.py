"""Fit only four engineering parameters for the real MOI to sparse states over one revolution.
No OD-state parameter, no correction at the ESA product seam, no state resets.
"""
from capture_core import *
from functools import lru_cache
import time
P=argparse.ArgumentParser();P.add_argument('--refit',action='store_true');P.add_argument('--out',type=Path,default=HERE);args=P.parse_args();O=args.out.resolve();O.mkdir(exist_ok=True,parents=True)
# One orbit of navigation, then forward validation on all uncalibrated epochs. Full revolution prevents
# a small insertion energy bias being hidden by an apparently good fit to only hours of postcutoff data.
mi=np.array([225,285,480]); wi=np.array([6,18,33])
tt=np.r_[t[mi],tw[wi]];yy=np.vstack([y[mi],yw[wi]]); assert np.all(np.diff(tt)>0)
# Minute-granularity postflight ESA public ignition/cutoff. No tuning outside delivered clock.
et0=(jutc('2016-10-19T13:05:00Z')-base)*DAY; offsets=[et0-nom0,0.]
# Characteristic times reflect duration of each arc, not invented observational standard deviations.
def param(q):return np.r_[q,offsets]
def cost(q):
 zz=run(param(q),tt[-1]+.05,degree=12)(tt);e=zz[:,:6]-yy
 # Inburn OD crosses a documented discontinuity; it is not a precise absolute-state observation.
 # Equal epoch weighting after scale by each arc's time scale. No covariance is claimed.
 w=np.array([.08,.08,.5,1,1,1]);tau=np.array([600,600,1800,3600,3600,3600])
 return (np.c_[e[:,:3],tau[:,None]*e[:,3:]]*w[:,None]).ravel()
@lru_cache(maxsize=100)
def cached(key):return cost(np.array(key))
def fun(q):return cached(tuple(q))
st=np.array([.05,.00008,.00001,.00001])
def jac(q):return np.stack([(fun(q+np.eye(4)[i]*st[i])-fun(q))/st[i] for i in range(4)],axis=1)
if args.refit or not (HERE/'parameters.json').exists():
 tic=time.perf_counter()
 q=least_squares(fun,[2900.,0.,0.,0.],jac=jac,bounds=([2400,-.35,-.04,-.04],[3755,.35,.04,.04]),x_scale=[200,.12,.01,.01],max_nfev=42,ftol=1e-7,xtol=1e-7,verbose=2)
 v=q.x;print('done in',time.perf_counter()-tic,'s',v,flush=True)
 (O/'parameters.json').write_text(json.dumps(dict(mass_slope_ycant_zcant=v.tolist(),ignition_offset_s=offsets[0],cutoff_offset_s=0,fit_minute_indices=mi.tolist(),fit_waiting_indices=wi.tolist(),cost=float(q.cost),nfev=q.nfev),indent=2))
else:v=np.array(json.loads((HERE/'parameters.json').read_text())['mass_slope_ycant_zcant'])
if __name__=='__main__':
 back=np.array(json.loads((si/'fit_params.json').read_text())['parameters'])
 knots=np.r_[t,tw];newfun=run(param(v),tw[-1]+.05);oldfun=run(back,tw[-1]+.05)
 def compare(mask):
  ix=np.flatnonzero(mask);z=np.vstack([y,yw])[ix];ttt=knots[ix]
  return dict(n=int(len(ix)),from_utc=utc(base+ttt[0]/DAY),through_utc=utc(base+ttt[-1]/DAY),before=score(oldfun(ttt),z),after=score(newfun(ttt),z))
 idx=np.arange(len(knots)); minute=(idx<len(t))&~np.isin(idx,np.r_[0,mi,[200,225,255,285,315,360,480]])
 pred=(idx>len(t)+wi[-1]);untouched=knots> (jutc('2017-01-01T00:00:00Z')-base)*DAY
 z=dict(parameters=param(v).tolist(),in_burn_and_short_holdout=compare(minute),unseen_forward=compare(pred),last_17days=compare(untouched),mass_at_cutoff_kg=float(newfun([tw[0]])[0,6]),jd0=base)
 (O/'capture_wait_comparison.json').write_text(json.dumps(z,indent=2));print(json.dumps(z,indent=2),flush=True)
