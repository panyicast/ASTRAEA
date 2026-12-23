"""MAVEN-only physical lifecycle feasibility: single Earth-separation state, empirical documented early outgassing, actual executed burns; no downstream state resets."""
import argparse,csv,json,os,sys,math,copy
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar
import maven_staged_orbits as st
from maven_staged_products import NAVPAPER
from maven_replay_extension_trial import cache_input,sec
from maven_full_nav_fetch import OUT
from lunar_hpop.forces import HPOPForceModel,ForceModelConfig
from lunar_hpop.constants import R_EARTH, R_MARS,F_MARS
m=st.m
def write(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False,default=lambda v:v.item())+"\n",encoding="utf-8")
def run(operational=True,critical=False,cruise_hook=None):
 os.chdir(m.ROOT);OUT.mkdir(parents=True,exist_ok=True);m.get_inputs(False);sp=m.spice; fm=m.force();fm.ephem.preload_helio_window(m.D0-312,m.D0+74,.1)
 hel=HPOPForceModel(fm.ephem,fm.earth_grav,fm.moon_grav,fm.sc,ForceModelConfig(central_body="sun",use_srp=True,use_sun_and_planets=True,use_relativity=True),mars_gravity=fm.mars_grav)
 obs=lambda t:sp.spkgeo(-202,float(t+m.ORIGIN),"J2000",10)[0]
 first=sec("2013-11-18T19:20:45Z");mass0=2454.0;split=0.;cal=sec("2014-09-17T13:22:00Z")
 origin=lambda t:np.r_[*fm.ephem.mars_heliocentric_state(m.jd(t))]
 earth=lambda t:np.r_[*fm.ephem.earth_heliocentric_state(m.jd(t))]
 def residual_a(t,force):
    # Sparse off-event acceleration from the differentiated spacecraft reference;
    # symmetric differencing and averaging modeled gravity reduce gravity-curvature bias.
    w=4.;d=(obs(t+w)[3:]-obs(t-w)[3:])/(2*w)
    aa=[]
    for tt in (t-w,t,t+w):
        z=obs(tt);aa.append(force.acceleration(m.jd(tt),z[:3],z[3:],mass0))
    return d-(aa[0]+4*aa[1]+aa[2])/6
 # One constant effective SRP scale from 6 *local* residuals during cruise.
 times=[sec(d+"T12:19:00Z") for d in ("2013-12-15","2014-01-15","2014-03-15","2014-05-15","2014-07-15","2014-08-15")]
 projections=[]
 for t in times:
    z=obs(t);a=hel.acceleration(m.jd(t),z[:3],z[3:],mass0);hel.cfg.use_srp=False
    rad=a-hel.acceleration(m.jd(t),z[:3],z[3:],mass0);hel.cfg.use_srp=True
    projections.append(1+np.dot(residual_a(t,hel),rad)/np.dot(rad,rad))
 srp=float(np.median(projections))
 if not .15<srp<2:raise RuntimeError("invalid coarse effective SRP calibration "+str(projections))
 hel.sc.cr*=srp
 # Fit three impulse components and a single positive exponential timescale only to the first
 # 10 days, matching the flight team's reported pre-TCM outgassing history (insignificant at 2 weeks).
 hr=np.array([6.33,12.33,18.33,24.33,36.33,48.33,72.33,96.33,144.33,192.33,240.33]);Y=np.stack([residual_a(first+x*3600,hel) for x in hr])
 def fit(tau):
    B=np.stack([np.exp(-hr/tau),np.ones(len(hr))],axis=1);coef=np.linalg.lstsq(B,Y,rcond=None)[0]
    return np.linalg.norm(B@coef-Y),coef
 tau=float(minimize_scalar(lambda t:fit(t)[0],bounds=(2,112),method="bounded").x);A=fit(tau)[1][0]
 # Fly effective engineering flight mass and Isp; plume release is tiny compared with propulsion
 # bookkeeping; no invented desaturation vector is inserted.
 m0=mass0;burn=[]
 for name,a,b,dv in [("TCM1","2013-12-03T17:59:57Z","2013-12-03T18:00:35Z",4.842),("TCM2","2014-02-26T18:00:00Z","2014-02-26T18:00:19Z",.671)]:
    lo,hi=sec(a),sec(b);mid=.5*(lo+hi);z=obs(mid);g=hel.acceleration(m.jd(mid),z[:3],z[3:],m0);v=obs(hi+.5)[3:]-obs(lo-.5)[3:]-(hi-lo+1)*g
    dm=m0*(-np.expm1(-dv/(m.G0*m.ISP)));F=dm*m.G0*m.ISP/(hi-lo)*v/m.norm(v);burn.append((name,lo,hi,F));m0-=dm
 if operational:
    ledger=json.loads((OUT/"operations_force_inputs.json").read_bytes())
    for e in ledger["cruise_events"]:
        if not e["resolved"]:continue
        lo,hi=e["t0"],e["t1"];dv=np.array(e["effective_net_delta_v_ms"]);amt=m.norm(dv)
        # Small net equivalent only: opposing nozzle impulse mass is not recovered from vector sum.
        estimated_mass=mass0-sum(mass0*(-np.expm1(-d/(m.G0*m.ISP))) for t,d in ((burn[0][1],4.842),(burn[1][1],.671)) if t<lo)
        F=estimated_mass*dv/(hi-lo);burn.append(("desat",lo,hi,F))
    burn.sort(key=lambda e:e[1])
 geo=HPOPForceModel(fm.ephem,fm.earth_grav,fm.moon_grav,hel.sc,ForceModelConfig(central_body="earth",use_srp=True,use_sun_and_planets=True,use_relativity=True),mars_gravity=fm.mars_grav)
 def cruise(q):
    y=np.r_[obs(first),mass0];y[3:6]+=np.array(q)/1000;parts=[];current=first
    def leg(a,b,y,th=None,geocentric=False):
        def fn(t,z):
            ac=(geo if geocentric else hel).acceleration(m.jd(t),z[:3],z[3:6],z[6]);ac+=A*np.exp(-(t-first)/(3600*tau));dm=0.
            if th is not None:ac+=th/z[6]*.001;dm=-m.norm(th)/(m.G0*m.ISP)
            return np.r_[z[3:6],ac,dm]
        r=solve_ivp(fn,(a,b),y,method="DOP853",rtol=2e-11,atol=1e-11,max_step=min(45.,(b-a)/3) if th is not None else 86400.,dense_output=True)
        if not r.success:raise RuntimeError(r.message)
        if geocentric:
            def hers(t):
                z=r.sol(t);z[:6]+=earth(t);return z
            parts.append((a,b,hers));ret=r.y[:,-1].copy();ret[:6]+=earth(b);return ret
        parts.append((a,b,r.sol));return r.y[:,-1]
    if operational:
        switch=first+8*3600.;y[:6]-=earth(first);y=leg(first,switch,y,geocentric=True);current=switch
    for name,lo,hi,F in burn:y=leg(current,lo,y);y=leg(lo,hi,y,F);current=hi
    leg(current,split,y)
    def at(t):
        for a,b,sol in parts:
            if a-.0003<=t<=b+.0003:return sol(np.clip(t,a,b))
        raise ValueError(t)
    return at
 if cruise_hook is not None:
    return cruise_hook(cruise,origin,earth,first)
 mdc=st.Dynamics() if critical else None
 if critical:cal=m.ANCHOR-120.
 def fitstate(sim):
    if not critical:return sim(cal)[:6],obs(cal)
    zc=sim(0.).copy();zc[:6]-=origin(0.)
    return st.leg(mdc,0.,cal,zc).y[:6,-1],m.nav(cal)
 q=np.zeros(3);hist=[];nom=cruise(q)
 if critical:
    with (OUT/"continuous_operational_trial.json").open(encoding="utf-8") as fp:q=np.array(json.load(fp)["separation_reference_velocity_adjustment_ms"])
 def vec(sim):
    yy,rr=fitstate(sim);return yy[:3]-rr[:3]
 for it in range(4):
    sim=nom if it==0 and not critical else cruise(q);r=vec(sim)
    if m.norm(r)<.005:break
    h=.000015 if critical else .001
    if it==0 or (it==2 and (not operational or critical)):J=np.stack([(vec(cruise(q+np.eye(3)[i]*h))-r)/h for i in range(3)],axis=1)
    dx=np.linalg.lstsq(J,-r,rcond=1e-10)[0]
    # Explicit safety bound for this diagnostic, NOT an accuracy threshold/covariance.
    qo=np.clip(q+dx,-.5,.5);rn=vec(cruise(qo));hist.append({"pass":it,"before_km":m.norm(r),"after_km":m.norm(rn),"delta_fit_release_velocity_ms":qo.tolist()});print("cruise fit",hist[-1],flush=True)
    if m.norm(rn)>=m.norm(r):break
    q=qo
 sim=cruise(q);z={"status":"unaccepted_lifecycle_trial","history":"NASA MAVEN only","physics":"DOP853 continuous seven components with Sun central gravity, n-body perturbations, Earth/Mars non-spherical gravity, SRP, 1PN, flight-constrained finite TCM; Mars stage 40x40 GMM2B, DE440s, drag and finite burns. No downstream navigation-state replacement.","mass_initial_kg":mass0,"separation_utc":m.utc(first),"separation_reference_velocity_adjustment_ms":q.tolist(),"calibrated_release_velocity_is_not_measured":True,"initial_position_fixed_to_NAV":True,"one_sparse_position_training_utc":m.utc(cal),"early_outgas_fit":{"training_utc":[m.utc(first+x*3600) for x in hr],"tau_hours":tau,"reference_fit_accel_km_s2":A.tolist(),"total_effective_delta_v_ms":m.norm(A)*tau*3600*1000,"units":"A is a single constant effective inertial vector times exp(-dt/tau). Not a measured physical outgassing history.","paper":NAVPAPER},"srp_fit":{"utc":[m.utc(t) for t in times],"projected_scales":projections,"median":srp},"fit_trace":hist,"no_state_resets":True,"archive_only_at_named_sources":True,"metrics":{},"full_lifecycle_accepted":False}
 def stat(res):
    d=np.array(res);return m.metrics(np.linalg.norm(d[:,:3],axis=1),np.linalg.norm(d[:,3:],axis=1)*1000,np.ones(len(d),bool))
 for base,center in [("horizons_earth_dep_1h.txt","earth"),("horizons_helio_cruise_12h.txt","sun")]:
    tt,rr=cache_input(m.REF.parent/base);inds=[i for i,t in enumerate(tt) if first<t<split and abs(t-cal)>2 and all(abs(t-ct)>2 for ct in times)]
    for mode,x in (("no_initial_velocity_fit",nom),("fitted_continuous",sim)):
        z["metrics"][center+"_"+mode]=stat([x(tt[i])[:6]-(earth(tt[i]) if center=="earth" else 0)-rr[i] for i in inds])
 z["comparison_at_reference_switch"]={"uncalibrated_miss_km":m.norm(vec(nom)),"calibrated_miss_km":m.norm(vec(sim)),"last_pre_MOI_epoch_utc":m.utc(cal),"calibrated_velocity_error_ms":m.norm(fitstate(sim)[0][3:]-fitstate(sim)[1][3:])*1000}
 y=sim(split).copy();y[:6]-=origin(split)
 # Improved Mars gravity and local executed force moments, propagated from cruise, never NAV states.
 # Only one allowed coordinate change; y is not snapped to the reconstructed Mars trajectory.
 md=st.Dynamics();md.base.ephem.preload_helio_window(m.D0-1,m.D0+74,.1)
 stages=[("MOI","2014-09-22T01:55:00Z",1650),("PLM1","2014-09-24T06:31:30Z",450),("PRM1","2014-09-27T21:37:00Z",1800),("PRM2","2014-10-02T21:30:00Z",1800),("PLM2","2014-10-05T21:12:00Z",500),("PLM3","2014-10-23T23:15:00Z",500),("OTM272","2014-11-19T01:29:00Z",900)]
 if operational:stages.insert(2,("SEP26_LOGGED_MODE","2014-09-26T10:46:52Z",8))
 parts=[];cur=split;burns=[];end=sec("2014-11-28T13:30:08Z");reason="reached requested diagnostic end"
 def advance(lo,hi,y,ev=None,tag="coast"):
    # Mars surface guard uses true ellipsoid; a crossing is a model failure, never actual mission end.
    def rhs(t,y):
        a=md.acceleration(m.jd(t),y[:3],y[3:6],y[6]);dm=0.
        if ev is not None:
            aa,bb,c=ev;th=np.polynomial.legendre.legval(2*(t-aa)/(bb-aa)-1,c);a+=th/y[6]*.001;dm=-m.norm(th)/(m.G0*m.ISP)
        return np.r_[y[3:6],a,dm]
    def surface(t,y):
        u=st.mars_rotation_matrix(m.jd(t))@y[:3];return (u[0]**2+u[1]**2)/R_MARS**2+u[2]**2/(R_MARS*(1-F_MARS))**2-1
    surface.terminal=True
    ss=solve_ivp(rhs,(lo,hi),y,method="DOP853",rtol=3e-11,atol=1e-10,dense_output=True,max_step=35 if ev else 1200,events=surface)
    parts.append((lo,float(ss.t[-1]),ss.sol,tag))
    if ss.t_events[0].size or not ss.success:raise RuntimeError("model reached surface or integration failed at "+m.utc(ss.t[-1]))
    return ss.y[:,-1]
 try:
    for name,event,half in stages:
        if name=="SEP26_LOGGED_MODE":
            from maven_sept26_dynamics_test import short
            b=short(md,y[6])
        else:b=st.fired(md,name,event,half,y[6])
        if name not in ("OTM272","PLM3"):
            # Distinct settle and main intervals have different masses. Handle them continuously.
            for j,(a,e,c) in enumerate(b["pieces"]):
                sub=dict(b,pieces=[(a,e,c)],mass_start=y[6] if j==0 else local_end)
                st.correction(md,sub);local_end=st.leg(md,a,e,np.r_[m.nav(a),sub["mass_start"]],(a,e,c[6])).y[6,-1]
        burns.append(b);y=advance(cur,b["start"],y)
        for a,e,c in b["pieces"]:y=advance(a,e,y,(a,e,c[6]),name)
        cur=b["end"]
    y=advance(cur,end,y)
 except RuntimeError as e:reason=str(e)
 def mart(t):
    for a,b,fn,tag in parts:
        if a-1e-6<=t<=b+1e-6:return fn(np.clip(t,a,b)),tag
    raise ValueError(t)
 final=parts[-1][1] if parts else split
 z["dynamical_end_utc"]=m.utc(final);z["end_reason"]=reason;z["burns_calibrated_locally"]=[st.burn_summary(b) for b in burns];z["moi_capture_achieved"]=None
 if final>sec("2014-09-22T03:01:00Z"):
    zz=mart(sec("2014-09-22T03:01:00Z"))[0];z["moi_capture_achieved"]=bool(.5*np.dot(zz[3:6],zz[3:6])-st.GM_MARS/m.norm(zz[:3])<0)
 for key,lo,hi,cad in [("arrival_week",0,m.END,3600),("period_reduction",m.END+3600,sec("2014-10-04T18:01:02Z"),3600),("commissioning",sec("2014-10-04T18:01:02Z"),sec("2014-11-15T23:58:52Z"),21600),("science",sec("2014-11-18T00:12:00Z"),end,3600)]:
    tt=[t for t in np.arange(lo,min(hi,final)+1e-4,cad) if not any(b["start"]-2<=t<=b["end"]+2 for b in burns)]
    if tt:z["metrics"][key]=stat([mart(t)[0][:6]-m.nav(t) for t in tt])
 if final>=m.END:
    try:z["capture_events"]=m.first_peri(lambda t:mart(t))
    except Exception as e:z["capture_events_unavailable"]=str(e)
 z["terminal_tail_not_claimed"]="No full-lifecycle propagation accepted. A surface crossing or a failed capture/orbit geometry is not an invitation to splice navigation states. The operational terminal anomaly has no identified force/attitude history here."
 z["calibrated_non_gravitational_history_warning"]="Actual desaturations, time-variable aerodynamics/attitude, mass history and last contact anomaly require further measured forces. No navigation sample may substitute for missing history."
 z["operational_inputs_included"]=bool(operational);z["resolved_cruise_dump_count"]=sum(b[0]=="desat" for b in burn)
 z["critical_pre_MOI_position_used"]=critical
 name="continuous_critical_trial" if critical else ("continuous_operational_trial" if operational else "continuous_trial")
 write(OUT/(name+".json"),z)
 # One diagnostic sample table, definitively NOT the public canonical trajectory.
 (OUT/"diagnostics").mkdir(exist_ok=True)
 with (OUT/"diagnostics"/(name+"_samples.csv")).open("w",encoding="utf-8",newline="") as f:
    w=csv.writer(f);w.writerow(["epoch_utc","et_seconds_from_2014sep18_tdb","center","dynamics_phase","x_km","y_km","z_km","vx_kms","vy_kms","vz_kms","mass_kg"])
    tcr=np.unique(np.r_[first,np.arange(first+21600,0,21600)])
    for t in tcr:w.writerow([m.utc(t),t,10,"cruise",*sim(t)])
    for t in np.unique(np.r_[np.arange(0,final,1800),final]):
        yy,tag=mart(t);w.writerow([m.utc(t),t,499,tag,*yy])
 print("end",z["dynamical_end_utc"],reason,"capture",z["moi_capture_achieved"],z["metrics"],flush=True)
if __name__=="__main__":run("--no-operations" not in sys.argv,"--critical" in sys.argv)

