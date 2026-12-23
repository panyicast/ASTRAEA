"""Continuity feasibility test for MAVEN's legacy full CSV span, not an operational trajectory.
Run after maven_arrival_replay.py from repo root. Writes diagnostics, no re-seeding / overwrites.
"""
import csv, io, json, sys, math, os, argparse
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
import maven_arrival_replay as m
from lunar_hpop.forces import HPOPForceModel,ForceModelConfig
from lunar_hpop.constants import R_EARTH,R_MARS

def sec(utc): return (m.utc_to_jd_tdb(utc)-m.D0)*m.S
def cache_input(p):
    h,data=p.read_text(encoding="utf-8").split("$$SOE",1); assert "MAVEN (spacecraft) (-202)" in h
    r=list(csv.reader(io.StringIO(data.split("$$EOE",1)[0].strip())))
    return np.array([(float(x[0])-m.D0)*m.S for x in r]),np.array([[float(v) for v in x[2:8]] for x in r])
def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument("--out",type=Path,default=m.ROOT/"hpop/outputs/maven_arrival_replay/extension_trial.json")
    args=ap.parse_args();p=args.out.resolve();os.chdir(m.ROOT);m.get_inputs(False);fm=m.force()
    fm.ephem.preload_helio_window(m.D0-310,m.D0+20,dt_days=.1)
    hel=HPOPForceModel(fm.ephem,fm.earth_grav,fm.moon_grav,fm.sc,ForceModelConfig(
        central_body="sun",use_srp=True,use_sun_and_planets=True,use_relativity=True),mars_gravity=fm.mars_grav)
    aa=m.profile(fm,(4*24+1.5)*3600,(4*24+2.35)*3600,2,m.M0,"MOI")
    bb=m.profile(fm,(6*24+6.4)*3600,(6*24+6.65)*3600,1,aa["mass_end"],"PLM1")
    arc=m.propagate(fm,[aa,bb],6)
    trajectory=list(csv.DictReader(m.RECON.open(encoding="utf-8")))
    first=(float(trajectory[0]["jd_tdb"])-m.D0)*m.S; last=(float(trajectory[-1]["jd_tdb"])-m.D0)*m.S
    # Only retrospective dynamics probes; no state correction when switching centers.
    def helio_origin(t):
        return np.r_[*fm.ephem.mars_heliocentric_state(m.jd(t))]
    def earth_origin(t):
        return np.r_[*fm.ephem.earth_heliocentric_state(m.jd(t))]
    def leg(f,t0,t1,y0,acc=None,max_step=9000.,center="sun"):
        def rhs(t,y):
            a=f.acceleration(m.jd(t),y[:3],y[3:6],y[6]);dm=0.
            if acc:
                thrust=acc(t);a=a+thrust/y[6]*.001;dm=-m.norm(thrust)/(m.G0*m.ISP)
            return np.r_[y[3:6],a,dm]
        def surface(t,y):
            return m.norm(y[:3]-earth_origin(t)[:3])-R_EARTH if center=="sun" else m.norm(y[:3])-3376.2
        surface.terminal=True
        sol=solve_ivp(rhs,(t0,t1),y0,method="DOP853",rtol=5e-11,atol=1e-10,max_step=max_step,dense_output=True,events=surface)
        if not sol.success or len(sol.t_events[0]):raise RuntimeError(f"reached surface/integration failure at {m.utc(sol.t[-1])}")
        return sol
    def helios(t): return m.spice.spkgeo(-202,t+m.ORIGIN,"J2000",10)[0]
    tcm_meta=[]; legs=[]
    y=arc(0)[0].copy(); y[:6]+=helio_origin(0); tcur=0.
    for name,start,stop in (("TCM2","2014-02-26T18:00:00Z","2014-02-26T18:00:19Z"),
                            ("TCM1","2013-12-03T17:59:57Z","2013-12-03T18:00:35Z")):
        left,right=sec(start),sec(stop);t=np.arange(left,right+.01,1)
        # Integrated burn-specific inertial thrust; never fit free-flight states.
        nav_mid=helios((left+right)/2);g=hel.acceleration(m.jd((left+right)/2),nav_mid[:3],nav_mid[3:],y[6])
        dv=helios(right+.5)[3:]-helios(left-.5)[3:]-g*(right-left+1)
        sol=leg(hel,tcur,right,y);legs.append((right,tcur,sol.sol));y=sol.y[:,-1]
        dm=y[6]*np.expm1(m.norm(dv)*1000/(m.G0*m.ISP));F=dv/m.norm(dv)*dm*m.G0*m.ISP/(right-left)
        sol=leg(hel,right,left,y,lambda t:F,2.);legs.append((left,right,sol.sol));y=sol.y[:,-1];tcur=left
        tcm_meta.append({"name":name,"start":start,"end":stop,"arc_derived_dv_ms":m.norm(dv)*1000})
    failure=None
    try:
        sol=leg(hel,tcur,first,y);legs.append((first,tcur,sol.sol))
    except RuntimeError as exc:failure=str(exc)
    def get_forward(t):
        if t>=0:
            y=arc(t)[0].copy();y[:6]+=helio_origin(t);return y[:6]
        for lo,hi,fun in legs:
            if lo<=t<=hi: return fun(t)[:6]
        return None
    stats={}
    for name,center in (("horizons_earth_dep_1h.txt","earth"),("horizons_helio_cruise_12h.txt","sun")):
        ts,ref=cache_input(m.REF.parent/name);err=[]
        for t,r in zip(ts,ref):
            if t<first or t>m.END:continue
            y=get_forward(t)
            if y is not None:err.append(y-r-(earth_origin(t) if center=="earth" else 0))
        if err:
            err=np.array(err);stats[center]=m.metrics(np.linalg.norm(err[:,:3],axis=1),np.linalg.norm(err[:,3:],axis=1)*1000,np.ones(len(err),bool))
    # Real period reductions: first one orbit later than planned; second on Oct 2.
    cur=m.END;y=arc(cur)[0].copy();forward=[];burnmeta=[];bad=None
    for name,date in (("PRM1","2014-09-27T21:37:00Z"),("PRM2","2014-10-02T21:30:00Z")):
        tp=sec(date)
        burn=m.profile(fm,tp-1800,tp+1800,2,y[6],name);burnmeta.append({k:burn[k] for k in ["name","start","end","dv"]})
        try:
            sol=leg(fm,cur,burn["start"],y,max_step=700.,center="mars");forward.append((cur,burn["start"],sol.sol));y=sol.y[:,-1];cur=burn["start"]
            for left,right,coeff in burn["pieces"]:
                sol=leg(fm,left,right,y,lambda t:np.polynomial.legendre.legval(2*(t-left)/(right-left)-1,coeff[6]),max_step=40.,center="mars")
                forward.append((left,right,sol.sol));y=sol.y[:,-1];cur=right
        except RuntimeError as exc:bad=str(exc);break
    if not bad:
        try:
            sol=leg(fm,cur,last,y,max_step=400.,center="mars");forward.append((cur,last,sol.sol))
        except RuntimeError as exc:bad=str(exc)
    def forward_eval(t):
        for lo,hi,fun in forward:
            if lo<=t<=hi:return fun(t)
        return None
    err=[];h=np.arange(m.END+3600,last,3600);mask_ok=[]
    for t in h:
        pred=forward_eval(t)
        if pred is not None:
            residual=pred[:6]-m.nav(t);err.append(residual)
            mask_ok.append(not any(a["start"]-2<t<a["end"]+2 for a in burnmeta))
    if err:
        a=np.array(err);stats["extended_mars_orbit_vs_OD_hourly"]=m.metrics(np.linalg.norm(a[:,:3],axis=1),1000*np.linalg.norm(a[:,3:],axis=1),np.array(mask_ok))
    obj={"mode":"continuous_extension_feasibility_trial_NOT_canonical","legacy_primary_span_utc":[trajectory[0]["epoch_utc"],trajectory[-1]["epoch_utc"]],
      "backward_cruise_failure":failure,"forward_mars_failure":bad,"metrics":stats,"cruise_burns":tcm_meta,
      "post_arrival_burns":burnmeta,"limitations":["No state resets; compare any candidate to published controls before promoting it.","Outside seven-day arrival, NAV and Horizons may share OD inputs; not independent flight measurement."]}
    p.write_bytes((json.dumps(obj,indent=2)+"\n").encode()); print(json.dumps(obj,indent=2))
if __name__=="__main__":main()
