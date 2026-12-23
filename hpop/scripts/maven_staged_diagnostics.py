"""MAVEN stage continuity/ablation and training-only drag sensitivity; no default trajectory changes."""
import argparse,json,os
from pathlib import Path
import numpy as np
import maven_staged_orbits as s
m=s.m
def write(p,o):
    p.parent.mkdir(exist_ok=True,parents=True)
    p.write_text(json.dumps(o,ensure_ascii=False,indent=2,allow_nan=False)+"\n",encoding="utf-8")
def fit_drag(acc):
    # Only pre-held-out off-grid states. Fit single real positive drag loading (effective Cd*A*rho).
    # Bounded using accelerometer density uncertainty; the degeneracy with area is unresolved.
    anchor=s.sec("2014-11-17T17:13:00Z");epochs=[s.sec(t) for t in ["2014-11-16T01:22:00Z","2014-11-16T11:22:00Z","2014-11-16T21:22:00Z","2014-11-17T07:22:00Z"]]
    y=np.r_[m.nav(anchor),acc["mass_kg"]];obs=np.stack([m.nav(t)[:3] for t in epochs])
    def resid(scale):
        a={**acc,"rho180_kg_m3":scale*acc["rho180_kg_m3"]};fm=s.Dynamics(a)
        sim=s.leg(fm,anchor,min(epochs),y).sol
        return (np.stack([sim(t)[:3] for t in epochs])-obs).flatten()
    x0=resid(1.);lo=.8;hi=1.2;delta=(resid(hi)-resid(lo))/(hi-lo)
    raw=1-float(np.dot(x0,delta)/np.dot(delta,delta));x=float(np.clip(raw,lo,hi));z=resid(x)
    obj={"estimated_scale":x,"unconstrained_scale":raw,"source":"Fit 1 positive constant effective drag multiplier; bounds exploratory, not a covariance for area.","training_utc":[m.utc(t) for t in epochs],"initial_position_rms3d_km":float(np.sqrt(np.mean(x0.reshape(-1,3)**2)*3)),"fitted_position_rms3d_km":float(np.sqrt(np.mean(z.reshape(-1,3)**2)*3))}
    return x,obj
def trial(kind,which,out):
    acc=s.atmos_fit()
    if which=="drag":
        x,obj=fit_drag(acc)
        write(out/kind/"training_drag_fit.json",obj)
        acc={**acc,"rho180_kg_m3":x*acc["rho180_kg_m3"]}
        ss=s.solve_stage(kind,acc,advanced=True)
    else:
        ss=s.solve_stage(kind,acc,advanced=which!="lowdegree",joined=which=="joined")
        obj={}
    obj.update({"name":which,"kind":kind,"metrics":ss["metrics"],"anchor_utc":m.utc(ss["anchor"])})
    if which=="joined":
        obj["zero_state_jump"]=True
        obj["peri_count"]=sum(q["type"]=="peri" for q in s.orbit_events(ss["sim"],ss["lo"],ss["hi"]))
    write(out/kind/(which+"_trial.json"),obj); print(which,kind,obj,flush=True)
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("stage",choices=["PRM","SCI"]);ap.add_argument("trial",choices=["joined","lowdegree","drag","unscaled"]);ap.add_argument("--out",type=Path,default=s.OUT);a=ap.parse_args()
    os.chdir(m.ROOT);s.inputs(False);trial(a.stage,a.trial,a.out)

