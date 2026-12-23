"""Bounded MAVEN-only historical cross-arc fit; no state resets, no overwrite of accepted replay.
Science diagnostic, not the primary visualization. Run after maven_arrival_replay.py using its environment.
"""
import csv,json,math,os
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import lsq_linear
import maven_arrival_replay as m
from lunar_hpop.forces import HPOPForceModel,ForceModelConfig
from lunar_hpop.constants import R_EARTH
from maven_replay_extension_trial import sec,cache_input

def run():
    os.chdir(m.ROOT);m.get_inputs(False); f=m.force(); f.ephem.preload_helio_window(m.D0-312,m.D0+20,.1)
    hel=HPOPForceModel(f.ephem,f.earth_grav,f.moon_grav,f.sc,ForceModelConfig(central_body="sun",use_srp=True,use_sun_and_planets=True,use_relativity=True),mars_gravity=f.mars_grav)
    def mars_sun(t):return np.r_[*f.ephem.mars_heliocentric_state(m.jd(t))]
    def sc_sun(t):return m.spice.spkgeo(-202,t+m.ORIGIN,"J2000",10)[0]
    def earth_sun(t):return np.r_[*f.ephem.earth_heliocentric_state(m.jd(t))]
    def integrate(force,t0,t1,y,stepsize,fn=None,body="sun"):
        def rhs(t,y):
            ac=force.acceleration(m.jd(t),y[:3],y[3:6],y[6]);dm=0.
            if fn is not None:
                th=fn(t);ac=ac+th/y[6]*.001;dm=-m.norm(th)/(m.G0*m.ISP)
            return np.r_[y[3:6],ac,dm]
        def lower(t,y):return m.norm(y[:3]-earth_sun(t)[:3])-R_EARTH if body=="sun" else m.norm(y[:3])-3376.2
        lower.terminal=True
        result=solve_ivp(rhs,(t0,t1),y,rtol=2e-11,atol=1e-10,method="DOP853",max_step=stepsize,dense_output=True,events=lower)
        return result
    cr=list(csv.DictReader(m.RECON.open(encoding="utf-8")));first=sec(cr[0]["epoch_utc"]);last=sec(cr[-1]["epoch_utc"])
    y0=np.r_[sc_sun(first),float(cr[0]["mass_kg"])]
    records=[("TCM1","2013-12-03T17:59:57Z","2013-12-03T18:00:35Z",4.842),
            ("TCM2","2014-02-26T18:00:00Z","2014-02-26T18:00:19Z",.671)]
    burns=[];quant_boxes=[];mass=y0[6]
    for name,a,b,dv_ms in records:
        lo,hi=sec(a),sec(b);s=sc_sun((hi+lo)/2);g=hel.acceleration(m.jd((hi+lo)/2),s[:3],s[3:],mass)
        d=sc_sun(hi+.5)[3:]-sc_sun(lo-.5)[3:]-g*(hi-lo+1)
        u=d/m.norm(d);v=np.cross(u,[0,0,1]);v/=m.norm(v);w=np.cross(u,v)
        dm=mass*(-np.expm1(-dv_ms/(m.G0*m.ISP)));T=dm*m.G0*m.ISP/(hi-lo);mass-=dm
        # Published elapsed edges are rounded to seconds. Bound direction changes only
        # by what is seen in the archived SPK when both edges vary by half a second;
        # this is a sensitivity bracket, NOT a published spacecraft attitude covariance.
        directions=[]
        for dl in (-.5,0.,.5):
            for dr in (-.5,0.,.5):
                d2=sc_sun(hi+.5+dr)[3:]-sc_sun(lo-.5+dl)[3:]-g*(hi-lo+1+dr-dl)
                u2=d2/m.norm(d2)
                directions.append([np.arctan2(np.dot(u2,v),np.dot(u2,u)),np.arctan2(np.dot(u2,w),np.dot(u2,u))])
        arr=np.array(directions);quant_boxes.extend([(arr[:,j].min(),arr[:,j].max()) for j in range(2)])
        burns.append((lo,hi,T,u,v,w))
    # Three off-grid position/velocity epochs, outside both validation arcs.
    cal_utc=["2013-12-10T12:15:00Z","2014-05-12T12:15:00Z","2014-09-17T12:15:00Z"]
    cal=[sec(x) for x in cal_utc];weight=np.array([1,1,1,43200,43200,43200])
    target=np.hstack([sc_sun(t)*weight for t in cal])
    once=integrate(hel,first,burns[0][0],y0,3600.)
    if not once.success or len(once.t_events[0]):raise RuntimeError("invalid initial Earth-departure leg")
    def cruise(q):
        legs=[(first,burns[0][0],once.sol)];last_t=burns[0][0];y=once.y[:,-1].copy()
        for i,(lo,hi,T,u,v,w) in enumerate(burns):
            if lo>last_t:
                co=integrate(hel,last_t,lo,y,86400.)
                legs.append((last_t,lo,co.sol));y=co.y[:,-1]
            direction=u+np.tan(q[i*2])*v+np.tan(q[i*2+1])*w;direction/=m.norm(direction)
            seg=integrate(hel,lo,hi,y,2.,lambda t:T*direction)
            legs.append((lo,hi,seg.sol));y=seg.y[:,-1];last_t=hi
        co=integrate(hel,last_t,0.,y,86400.);legs.append((last_t,0.,co.sol))
        if not co.success or len(co.t_events[0]):raise RuntimeError("cruise terminated early")
        def sample(t):
            for lo,hi,fun in legs:
                if lo-1e-3<=t<=hi+1e-3:return fun(np.clip(t,lo,hi))
            raise ValueError(t)
        return sample
    q=np.zeros(4);boxes=np.array(quant_boxes);lower=boxes[:,0];upper=boxes[:,1];traces=[]
    # Orbit trim priors for the science phase do not apply to cruise TCMs.
    for iteration in range(2):
        def residual(q):
            sim=cruise(q);return np.hstack([sim(t)[:6]*weight for t in cal])-target
        y=residual(q);eps=.0003
        J=np.stack([(residual(q+eps*np.eye(4)[i])-y)/eps for i in range(4)],axis=1)
        corr=lsq_linear(J,-y,bounds=(lower-q-1e-12,upper-q+1e-12)).x
        qs=np.clip(q+corr,lower,upper);newres=residual(qs)
        traces.append({"iteration":iteration,"pre_weighted_pv_norm_km":float(np.linalg.norm(y)),"post_weighted_pv_norm_km":float(np.linalg.norm(newres)),
                       "singular_values_km_per_rad":np.linalg.svd(J,compute_uv=False).tolist(),"angular_parameters_deg":np.rad2deg(qs).tolist()})
        print(traces[-1],flush=True)
        if np.linalg.norm(newres)>=np.linalg.norm(y):break
        q=qs
    sim=cruise(q)
    tr=[("earth",m.REF.parent/"horizons_earth_dep_1h.txt"),("sun",m.REF.parent/"horizons_helio_cruise_12h.txt")]
    stats={};legs=[];status="completed";notes=[]
    for center,p in tr:
        tlist,ref=cache_input(p);rr=[]
        for t,y in zip(tlist,ref):
            if first<=t<=0:
                z=sim(t)[:6]-(earth_sun(t) if center=="earth" else 0);rr.append(z-y)
        if rr:
            rr=np.array(rr);stats[center]=m.metrics(np.linalg.norm(rr[:,:3],axis=1),1000*np.linalg.norm(rr[:,3:],axis=1),np.ones(len(rr),bool))
    state=sim(0.).copy();state[:6]-=mars_sun(0.); cur=0.;evs=[]; model_mass=state[6]
    for name,ref_t,span,step in [("MOI",sec("2014-09-22T01:55:00Z"),1650.,2.),
              ("PLM1",sec("2014-09-24T06:31:30Z"),450.,1.),
              ("PRM1",sec("2014-09-27T21:37:00Z"),1800.,2.),
              ("PRM2",sec("2014-10-02T21:30:00Z"),1800.,2.)]:
        ev=m.profile(f,ref_t-span,ref_t+span,step,model_mass,name);model_mass=ev["mass_end"];evs.append(ev)
    def append(force,lo,hi,state,stp,burn=None):
        r=integrate(force,lo,hi,state,stp,burn,"mars")
        legs.append((lo,r.t[-1],r.sol))
        if not r.success or len(r.t_events[0]):raise RuntimeError("Mars reference surface/integration guard at "+m.utc(r.t[-1]))
        return r.y[:,-1]
    try:
        for ev in evs:
            state=append(f,cur,ev["start"],state,800.)
            for lo,hi,c in ev["pieces"]:
                state=append(f,lo,hi,state,30.,lambda t:np.polynomial.legendre.legval(2*(t-lo)/(hi-lo)-1,c[6]))
            cur=ev["end"]
        state=append(f,cur,last,state,400.)
    except RuntimeError as ex:
        status=str(ex)
    def look(t):
        for lo,hi,fun in legs:
            if lo<=t<=hi:return fun(t)
        return None
    ts,rs=m.load_reference()
    for name,times,ref in [("arrival_18_to_25_sep",ts,rs),("heldout_25sep_to_4oct",np.arange(m.END+3600,last,3600),None)]:
        err=[]
        for i,t in enumerate(times):
            if any(e["start"]-2<=t<=e["end"]+2 for e in evs):continue
            y=look(t)
            if y is not None:err.append(y[:6]-(m.nav(t) if ref is None else ref[i]))
        if err:
            err=np.array(err);stats[name]=m.metrics(np.linalg.norm(err[:,:3],axis=1),1000*np.linalg.norm(err[:,3:],axis=1),np.ones(len(err),bool))
    gates=None
    if look(sec("2014-09-23T03:00:00Z")) is not None:
        te=sec("2014-09-23T03:00:00Z");ys=look(te)
        bound=(2/m.norm(ys[:3])-np.dot(ys[3:6],ys[3:6])/m.GM_MARS)>0
        gates={"state_after_MOI_bound":bool(bound)}
        if bound:
            el=m.elements(te,ys);gates.update(osculating_period_h=float(el["period_h"]),inclination_deg=float(el["inc_mars_equator_deg"]),
                within_30_40h=bool(30<=el["period_h"]<=40),within_73p5_76p5_deg=bool(73.5<=el["inc_mars_equator_deg"]<=76.5))
    out={"mode":"MAVEN-specific final constrained multi-epoch position+velocity fit; not primary",
         "calibration_epochs_utc":cal_utc,"velocity_weight_s":43200,"direction_box_deg_from_rounded_archive_windows":np.rad2deg(boxes).tolist(),"post_MOI_checks":gates,"continuity":"one forward 7D state. Algebraic Sun -> Mars inertial translation at Sep 18. No state replacement.",
         "training":["PDS reconstructed six-component separation state (epoch of first legacy CSV sample) fixed","Three documented PDS off-grid position+velocity states before Sep 18; no Sep 18–Oct 4 scoring states. Velocity converted using a fixed 12 h scale for the objective, not a measurement tolerance.",
          "Real TCM start/duration, flight-reconstructed magnitudes fixed at 4.842 and 0.671 m/s; only two orientation components per TCM varied within the envelope independently inferred from ±0.5s rounding of archive burn boundaries. No claimed historical pointing sigma.",
          "Four post-arrival PDS reconstructed finite-burn windows, including PRM1/2; exclude burn windows from residual counts."],
         "source_for_tcm_magnitudes":"https://drewryanjones.com/assets/conf_paper_2016_no1.pdf",
         "separation_utc":cr[0]["epoch_utc"],"separation_state_sun_icrf_km_kms":y0[:6].tolist(),"fit_trace":traces,"status":status,"metrics":stats,
         "whole_flight_accepted":False,"limitations":"Do not promote without matching arrival geometry, orbit counts, later held-out phases and flight-constrained slew. Diagnostics use related archival OD references, not raw DSN tracking."}
    dd=m.ROOT/"hpop/outputs/maven_arrival_replay/multitarget_trial.json";dd.write_bytes((json.dumps(out,indent=2)+"\n").encode());print("joint",status,stats,flush=True)
if __name__=="__main__":run()
