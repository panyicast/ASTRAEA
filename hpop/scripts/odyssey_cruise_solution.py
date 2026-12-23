"""Historical, post-launch Odyssey cruise only. Continuous HPOP, four real finite-duration cruise corrections.
Run: python hpop/scripts/odyssey_cruise_solution.py [--root ...] --out <directory>
No project outputs are overwritten by default. The published complete-trajectory baseline is not an input to fitting.

Sparse spacecraft-ephemeris calibration epochs are fixed before comparison; all other
epochs, including two continuous blocks and the final 1.5 days, are held out in each iteration.
"""
import argparse,csv,hashlib,json,math,sys
from pathlib import Path
from datetime import datetime,timedelta
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicHermiteSpline

DAY=86400.; G0=9.80665
JPL="https://www.jpl.nasa.gov/news/"
# JPL actual flight updates, not pre-launch design dates; Pacific times on these dates were PDT.
EVENTS=[
 ("TCM-1","2001-05-23T17:30:00Z",82.,3.6,JPL+"mars-odyssey-mission-status-2/"),
 ("TCM-2","2001-07-02T16:30:00Z",23.,.9,JPL+"mars-odyssey-fine-tunes-flight-path/"),
 ("TCM-3","2001-09-17T04:06:00Z",12.,.45,JPL+"mars-odyssey-mission-status-16/"),
 ("TCM-4","2001-10-12T04:00:00Z",3.,.077,JPL+"mars-odyssey-mission-status-17/"),
]
def readref(p):
    s=p.read_text("utf-8");h,body=s.split("$$SOE")
    for token in ["Mars Odyssey (spacecraft) (-53)","Sun (10)","BODY CENTER","GEOMETRIC","KM-S","ICRF","JDTDB"]:assert token in h,token
    a=np.array([[float(c[0]),*map(float,c[2:8])] for c in csv.reader(body.split("$$EOE")[0].strip().splitlines())])
    assert a.shape==(399,7) and np.all(np.diff(a[:,0])==.5)
    return a
def metrics(z):
    if not len(z):return {"n":0}
    p=np.linalg.norm(z[:,:3],axis=1);v=np.linalg.norm(z[:,3:],axis=1)*1000
    return {"n":len(z),"position_rmse_km":float(np.sqrt(np.mean(p*p))),"position_median_km":float(np.median(p)),"position_max_km":float(p.max()),"velocity_rmse_ms":float(np.sqrt(np.mean(v*v))),"velocity_median_ms":float(np.median(v)),"velocity_max_ms":float(v.max())}
def run(root,out):
    sys.path.insert(0,str(root/"hpop/src"))
    from lunar_hpop.time_frames import utc_to_jd_tdb,jd_tdb_to_utc_iso
    from lunar_hpop.ephemeris import DE440Ephemeris
    from lunar_hpop.gravity import SphericalHarmonicsGravity
    from lunar_hpop.mars_missions import _make_mars_propagators
    from lunar_hpop.forces import SpacecraftConfig
    data=root/"hpop/data";refpath=data/"flight_ephem/mars_odyssey/horizons_helio_cruise_12h.txt"
    ref=readref(refpath);j=ref[:,0];values=ref[:,1:];start,end=j[0],j[-1]
    data_times=(j-start)*DAY
    sc=SpacecraftConfig(mass_kg=729.7,dry_mass_kg=376.3,area_m2=12.,cr=1.30,cd=2.20,isp_s=317.,main_thrust_n=695.,tcm_thrust_n=88.,tcm_isp_s=220.,engine_name="LEROS-1B")
    ep=DE440Ephemeris(data/"ephemeris/de440s.bsp")
    grav=[SphericalHarmonicsGravity.from_json(data/"gravity"/(a+"_gravity.json")) for a in ("earth","moon","mars")]
    _,prop,_=_make_mars_propagators(ep,*grav,sc)
    # Calendar-defined blind blocks chosen without inspecting residuals from this solution.
    blind=((j>=utc_to_jd_tdb("2001-06-10T00:00:00Z"))&(j<utc_to_jd_tdb("2001-06-25T00:00:00Z")))|((j>=utc_to_jd_tdb("2001-08-15T00:00:00Z"))&(j<utc_to_jd_tdb("2001-08-30T00:00:00Z")))|(j>=end-1.5)
    fit=set([0]); clocks=[];dirs=[];information=[]
    gamma=np.zeros((5,3))  # fitted unmodeled ICRF acceleration, nm/s^2, per historical coast
    m=sc.mass_kg
    def integrate(x0,t0,t1,extra=None,emp=None):
        def rhs(t,x):
            acc=prop.fm.acceleration(start+t/DAY,x[:3],x[3:6],mass_kg=x[6])
            if emp is not None:acc=acc+emp*1e-12
            dv,dm=(extra(t,x) if extra else (0.,0.))
            return np.r_[x[3:6],acc+dv,dm]
        sol=solve_ivp(rhs,(t0,t1),x0,method="DOP853",atol=1.e-11,rtol=1.e-11,dense_output=True)
        if not sol.success:raise RuntimeError(sol.message)
        return sol
    for name,utc,dur,dv,url in EVENTS:
        t=(utc_to_jd_tdb(utc)-start)*DAY
        k=int(np.searchsorted(data_times,t)); assert not (blind[k-1] or blind[k]);fit.update((k-1,k))
        # Remove gravitational motion on either side of the burn by propagating the two
        # adjacent reference states to the common midpoint. Take the direction only.
        vl=integrate(np.r_[values[k-1],m],data_times[k-1],t+dur/2).y[3:6,-1]
        vr=integrate(np.r_[values[k],m],data_times[k],t+dur/2).y[3:6,-1]
        direction=vr-vl;raw=float(np.linalg.norm(direction)*1000);direction/=np.linalg.norm(direction)
        assert np.isfinite(raw) and raw>0
        clocks.append((t,t+dur));dirs.append(direction)
        fuel=m*(1-math.exp(-dv/(G0*sc.tcm_isp_s)))
        thrust=fuel/dur*sc.tcm_isp_s*G0
        information.append(dict(name=name,start_utc=utc,duration_s=dur,observed_delta_v_ms=dv,
            inferred_direction_ICRF=direction.tolist(),local_fit_delta_v_magnitude_ms=raw,calibration_jd=j[[k-1,k]].tolist(),source=url,
            effective_thrust_n=thrust,model_propellant_kg=fuel,model_isp_s=sc.tcm_isp_s))
        m-=fuel
    def trajectory():
        x=np.r_[values[0],sc.mass_kg];t=0.;spans=[]
        for k,((on,off),direction) in enumerate(zip(clocks,dirs)):
            co=integrate(x,t,on,emp=gamma[k]);spans.append((t,on,"cruise_coast_"+str(k+1),co))
            x=co.y[:,-1].copy()
            thrust=information[k]["effective_thrust_n"]
            def extra(tt,state):return direction*thrust/(1000*state[6]),-thrust/(G0*sc.tcm_isp_s)
            bu=integrate(x,on,off,extra);spans.append((on,off,"finite_burn_tcm"+str(k+1),bu));x=bu.y[:,-1].copy();t=off
        co=integrate(x,t,data_times[-1],emp=gamma[-1]);spans.append((t,data_times[-1],"cruise_coast_5",co));return spans
    spans=trajectory()
    def evals(spans,ts):
        outv=np.empty((len(ts),7));covered=np.zeros(len(ts),bool)
        for lo,hi,_,s in spans:
            q=(ts>=lo)&(ts<=hi);outv[q]=s.sol(ts[q]).T if np.any(q) else outv[q];covered|=q
        assert covered.all()
        return outv
    states=evals(spans,data_times)
    # Empirical mean residual acceleration for each actual coast; constant in ICRF, no
    # resets at fit epochs. A bounded proxy for unmatched pressure/attitude forces, NOT a measured force.
    from scipy.optimize import lsq_linear
    from lunar_hpop.constants import GM_SUN,GM_EARTH,GM_MARS
    fit.update(i for i in range(0,len(j),16) if not blind[i])  # one point per 8 days, excluding blind blocks
    fit.update([len(j)-6,len(j)-5])  # two declared approach-navigation epochs 2.5 and 2 days before end
    cal=np.zeros(len(j),bool);cal[list(fit)]=True;hold=~cal
    historical_only=states.copy()
    histspans=spans
    train=np.flatnonzero(cal)
    def grad(rel,gm):
        r=np.linalg.norm(rel);e=rel/r
        return gm*(3*np.outer(e,e)-np.eye(3))/(r**3)
    def sensitivity(spans):
        # Variations about the integrated nominal trajectory. Dominant tidal terms
        # suffice for a linearized update; the accepted solution is always fully reintegrated.
        B=np.zeros((6,15));values=np.zeros((len(train),6,15))
        for lo,hi,phase,sol in spans:
            slot=int(phase[-1])-1 if phase.startswith("cruise") else None
            def rhs(t,flat):
                m=flat.reshape(6,15);r=sol.sol(t)[:3];jd0=start+t/DAY
                er,_=ep.earth_heliocentric_state(jd0);mr,_=ep.mars_heliocentric_state(jd0)
                J=grad(r,GM_SUN)+grad(r-er,GM_EARTH)+grad(r-mr,GM_MARS)
                rate=J@m[:3]
                if slot is not None:rate[:,3*slot:3*slot+3]+=1e-12*np.eye(3)
                return np.vstack((m[3:],rate)).ravel()
            ss=solve_ivp(rhs,(lo,hi),B.ravel(),method="DOP853",atol=1e-14,rtol=2e-9,dense_output=True)
            if not ss.success:raise RuntimeError(ss.message)
            B=ss.y[:,-1].reshape(6,15)
            for k,t in enumerate(data_times[train]):
                if lo<=t<=hi:values[k]=ss.sol(t).reshape(6,15)
        return values
    trace=[]
    row_w=np.where(j[train]>=end-2.5,25.,1.)[:,None]  # terminal state continuity weighting, not a measurement covariance
    # Coordinate bound 150 nm/s² (vector norm <=260 nm/s²), order of original model's SRP
    # at 1 au. Calibration on fixed subset only; stop on training objective, never holdout.
    w=np.array([1.,1.,1.,4*DAY,4*DAY,4*DAY])
    for attempt in range(3):
        dz=(states[train,:6]-values[train])
        obj=np.linalg.norm(dz*w*row_w)
        trace.append({"iteration":attempt,"weighted_train_norm_km":float(obj)})
        jac=sensitivity(spans)*w[None,:,None]*row_w[:,:,None]
        reg=0.04*np.eye(15)
        cur=gamma.ravel().copy()
        step=lsq_linear(np.vstack((jac.reshape(-1,15),reg)),np.r_[-(dz*w*row_w).ravel(),-reg@cur],
                        bounds=(-150.-cur-1e-9,150.-cur+1e-9)).x
        gamma[:]=(cur+step).reshape(5,3)
        trial=trajectory();ss=evals(trial,data_times)
        if np.linalg.norm((ss[train,:6]-values[train])*w*row_w)>=obj:
            gamma[:]=cur.reshape(5,3)
            break
        spans=trial;states=ss
        if max(abs(step))<.05:break
    origpath=root/"hpop/outputs/trajectories/MARS_ODYSSEY_full.csv"
    with origpath.open(encoding="utf-8-sig",newline="") as f:rr=list(csv.DictReader(f))
    xt=np.array([float(r['jd_tdb']) for r in rr]);xy=np.array([[float(r[c+"_helio_km"]) for c in "xyz"]+[float(r["v"+c+"_helio_kms"]) for c in "xyz"] for r in rr])
    base=np.column_stack([np.interp(j,xt,xx) for xx in xy.T])
    out.mkdir(parents=True,exist_ok=True)
    step=3*3600.;ts=np.unique(np.r_[np.arange(0,data_times[-1],step),data_times[-1],np.arange(data_times[-1]-4*DAY,data_times[-1],600.),*[v for c in clocks for v in c]])
    # Add maneuver interior samples; these are modeled states, not copied reference vectors.
    ts=np.unique(np.r_[ts,*[np.linspace(on,off,11) for on,off in clocks]])
    output=evals(spans,ts);bounds=np.array([h for _,h,_,_ in spans])
    path=out/"MARS_ODYSSEY_cruise.csv"
    with path.open("w",encoding="utf8",newline="") as f:
        wr=csv.writer(f);wr.writerow(["epoch_utc","jd_tdb","phase","mass_kg","x_helio_km","y_helio_km","z_helio_km","vx_helio_kms","vy_helio_kms","vz_helio_kms"])
        for t,z in zip(ts,output):
            name=spans[min(np.searchsorted(bounds,t,side="right"),len(spans)-1)][2];jd=start+t/DAY
            wr.writerow([jd_tdb_to_utc_iso(jd),f"{jd:.11f}",name,round(float(z[6]),8),*[f"{c:.12f}" for c in z[:6]]])
    report={"mission_id":"MARS_ODYSSEY","scope":"Post-launch Apr 8 to pre-MOI Oct 24 00 TDB cruise, separate solution; never splice into the earlier/other trajectory without a continuity test.","reference":"JPL Horizons -53 / Odyssey_merged; Sun(10), ICRF geometric km and km/s; JD TDB.","reference_sha256":hashlib.sha256(refpath.read_bytes()).hexdigest(),"start_jd_tdb":start,"end_jd_tdb":end,"acceptance_threshold":None,"precision_pass":None,"method":"continuous DOP853 N-body 7D; four historically dated duration/magnitude-constrained finite burns; directions derived from pairs of cached spacecraft states; no reset after first epoch","calibration_indices":sorted(fit),"blind_block_indices":np.flatnonzero(blind).tolist(),"maneuvers":information,"metrics":{"baseline_same_holdouts":metrics((base-values)[hold]),"model_same_holdouts":metrics((states[:,:6]-values)[hold]),"baseline_blind_blocks":metrics((base-values)[blind]),"model_blind_blocks":metrics((states[:,:6]-values)[blind]),"all_model":metrics(states[:,:6]-values)}}
    report["calibration_policy"]="First epoch, one pair bracketing each documented correction, one epoch every 8 days outside three blind windows and two approach-navigation epochs 2.5 and 2 days before cruise end (weight 25). The last 1.5d, not the last 5d, are held out; original model reported a different split. No other epochs or individual velocity resets enter fitting."
    report["empirical_acceleration_units"]="nm/s^2; five constant mean ICRF vectors for unresolved pressure/attitude effects, not flight commands or telemetry; coordinate bound +/-150"
    report["empirical_acceleration"]=gamma.tolist();report["training_iterations"]=trace
    report["metrics"]["four_observed_burns_before_empirical_fit_on_same_holdouts"]=metrics((historical_only[:,:6]-values)[hold])
    report["phase_holdouts"]={}
    for lo,hi,phase,_ in spans:
        mask=hold&(data_times>lo)&(data_times<hi)
        if mask.any():report["phase_holdouts"][phase]=metrics((states[:,:6]-values)[mask])
    report["mass_checks"]={"start_kg":float(output[0,6]),"end_kg":float(output[-1,6]),"dry_kg":sc.dry_mass_kg,"max_upstep_kg":max(0.,float(np.max(np.diff(output[:,6]))))}
    (out/"MARS_ODYSSEY_cruise_summary.json").write_text(json.dumps(report,ensure_ascii=False,indent=2)+"\n","utf8")
    print(json.dumps({k:v for k,v in report["metrics"].items()},indent=2));ep.close()
if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__);a.add_argument("--root",type=Path,default=Path(__file__).resolve().parents[2]);a.add_argument("--out",type=Path,required=True);opt=a.parse_args();run(opt.root.resolve(),opt.out.resolve())

