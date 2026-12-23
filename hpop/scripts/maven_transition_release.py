"""Refine MAVEN's 3 release velocity components only; no source states inserted during propagation."""
import csv,os,sys
import numpy as np
from scipy.optimize import least_squares
import maven_transition_inputs as z
import maven_continuous_lifecycle as lc
from maven_full_nav_fetch import OUT
s=z.st;m=z.m
def train(cruise,origin,earth,first):
 os.chdir(m.ROOT);f=s.Dynamics();p=z.RAW
 q0=np.array(z.json.loads((OUT/"continuous_operational_trial.json").read_bytes())["separation_reference_velocity_adjustment_ms"])
 def departure(q):
    sim=cruise(q)
    state=sim(0).copy();state[:6]-=origin(0)
    return state
 cache=p/"release_map.npz"
 if cache.exists():
    c=np.load(cache);J=c["J"];y0=c["y0"];assert np.array_equal(c["q0"],q0)
 else:
    # Symmetric sensitivity at a resolvable launch-velocity scale; huge crossing sensitivity
    # made the earlier 0.000015 m/s forward difference too noisy to trust.
    y0=departure(q0);h=.001;J=np.column_stack([(departure(q0+e*h)[:6]-departure(q0-e*h)[:6])/(2*h) for e in np.eye(3)])
    np.savez(cache,J=J,y0=y0,q0=q0);print("release map",np.linalg.svd(J[:3],compute_uv=False),flush=True)
 ev,source=z.models(f,y0[6]);z.dump(p/"burns.json",source)
 # Target one off-grid pre-MOI position; no post-insertion observations enter this release fit.
 cal=m.ANCHOR-120.; tar=m.nav(cal);no_precal=departure(q0)
 def pos(y):return z.propagate(f,0,y,(),cal)[0][:6]
 def at(y,dq):
    y=y.copy();y[:6]+=J@dq;return y
 q=q0.copy();yy=no_precal;trace=[]
 for k in range(4):
    pre=pos(yy);err=pre[:3]-tar[:3]; print("step",k,"calpos",m.norm(err),flush=True)
    if m.norm(err)<.12:break
    # Solve the smooth differential subproblem then re-integrate the TRUE cruise state.
    h=.00002
    D=np.column_stack([(pos(at(yy,e*h))[:3]-pos(at(yy,-e*h))[:3])/(2*h) for e in np.eye(3)])
    step=np.linalg.lstsq(D,-err,rcond=1e-9)[0]
    if np.max(abs(step))>.02:step*=.02/np.max(abs(step))
    best=None; trials=[]
    for scale in (1.,.3,.1):
        qq=q+scale*step
        if np.max(abs(qq))>.5:continue
        ct=departure(qq);new=m.norm(pos(ct)[:3]-tar[:3]);trials.append([scale,new])
        if best is None or new<best[0]:best=(new,qq,ct)
        if new<m.norm(err)*.5:break
    trace.append({"before_km":m.norm(err),"move_ms":step,"trials":trials})
    if best is None or best[0]>=m.norm(err):break
    q,yy=best[1],best[2]
 # Only the actual release integration, or the older retained release if the trial worsens, proceeds.
 hpos=pos(yy);print("retained preMOI km/m/s",m.norm(hpos[:3]-tar[:3]),1000*m.norm(hpos[3:]-tar[3:]),flush=True)
 np.savez(p/"retained_release.npz",q=q,q0=q0,y=yy,first=first,origin=origin(0))
 z.dump(p/"release_fit.json",{"single_sparse_training_utc":m.utc(cal),"fixed_separation_position":True,"source_adjusted_only_at_release":True,"q0_ms":q0,"q_ms":q,"trace":trace,"recomputed_true_cruise":True,"position_error_km":m.norm(hpos[:3]-tar[:3]),"velocity_error_ms":1000*m.norm(hpos[3:]-tar[3:]),"no_state_reset":True})
 # Save integrated cruise samples in native units; no reconstructed spacecraft points exported.
 sim=cruise(q)
 with (p/"cruise.csv").open("w",newline="") as out:
    w=csv.writer(out);w.writerow(["t","x","y","z","vx","vy","vz","mass"])
    for t in np.r_[first,np.arange(first+21600,0,21600)]:w.writerow([t,*sim(t)])
 from maven_replay_extension_trial import cache_input
 mt={}
 for fi,ctr in [("horizons_earth_dep_1h.txt","earth"),("horizons_helio_cruise_12h.txt","sun")]:
    tt,ref=cache_input(m.REF.parent/fi);d=np.array([sim(t)[:6]-(earth(t) if ctr=="earth" else 0)-r for t,r in zip(tt,ref) if first<t<0]);mt[ctr]=m.metrics(np.linalg.norm(d[:,:3],axis=1),1000*np.linalg.norm(d[:,3:],axis=1),np.ones(len(d),bool))
 z.dump(p/"cruise_holdout.json",mt)
if __name__=="__main__":lc.run(cruise_hook=train)

