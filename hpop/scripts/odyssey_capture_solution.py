"""Mars Odyssey: physically continuous cruise-to-capture reconstruction.
Requires the Odyssey cruise CSV produced by odyssey_cruise_solution.py.
Only a sparse postburn subset estimates a single inertially fixed finite-burn orientation.
No postburn state resets; signed velocity offset or time-shift is not a fit parameter.
"""
from pathlib import Path
import sys,csv,json,argparse,math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicHermiteSpline
from scipy.optimize import least_squares
D=86400.;g0=9.80665
def metrics(d):
    p=np.linalg.norm(d[:,:3],axis=1);v=1000*np.linalg.norm(d[:,3:],axis=1)
    return {"n":len(d),"position_rmse_km":float(np.mean(p**2)**.5),"position_median_km":float(np.median(p)),"position_max_km":float(np.max(p)),"velocity_rmse_ms":float(np.mean(v**2)**.5),"velocity_median_ms":float(np.median(v)),"velocity_max_ms":float(np.max(v))}
def run(root,out,cache):
    sys.path.insert(0,str(root/"hpop/src"))
    from lunar_hpop.time_frames import utc_to_jd_tdb,jd_tdb_to_utc_iso
    from lunar_hpop.ephemeris import DE440Ephemeris
    from lunar_hpop.gravity import SphericalHarmonicsGravity
    from lunar_hpop.mars_missions import _make_mars_propagators
    from lunar_hpop.forces import SpacecraftConfig
    from lunar_hpop.elements import rv_to_coe
    from lunar_hpop.constants import GM_MARS,R_MARS
    data=root/"hpop/data";rp=data/"flight_ephem/mars_odyssey/horizons_mars_arr_1h.txt"
    pre,body=rp.read_text("utf8").split("$$SOE")
    assert all(w in pre for w in ("Mars Odyssey (spacecraft) (-53)","Mars (499)","KM-S","GEOMETRIC","ICRF","JDTDB"))
    ref=np.array([[float(x[0]),*map(float,x[2:8])] for x in csv.reader(body.split("$$EOE")[0].strip().splitlines())]);assert len(ref)==121
    j=ref[:,0];qr=ref[:,1:];f0=out/"MARS_ODYSSEY_cruise.csv"
    with f0.open(newline="") as f:rr=list(csv.DictReader(f))
    tt=np.array([float(r["jd_tdb"]) for r in rr]);js=tt[-1]
    z=np.array([[float(r[c+"_helio_km"]) for c in "xyz"]+[float(r["v"+c+"_helio_kms"]) for c in "xyz"] for r in rr])
    interp=CubicHermiteSpline((tt-js)*D,z[:,:3],z[:,3:])
    m0=float(rr[-1]["mass_kg"])
    ep=DE440Ephemeris(data/"ephemeris/de440s.bsp");grav=[SphericalHarmonicsGravity.from_json(data/"gravity"/(n+"_gravity.json")) for n in ("earth","moon","mars")]
    sc=SpacecraftConfig(mass_kg=729.7,dry_mass_kg=376.3,area_m2=12.,cr=1.3,cd=2.2,isp_s=317.,main_thrust_n=695.,tcm_thrust_n=88.,tcm_isp_s=220.,engine_name="LEROS-1B")
    _,_,prop=_make_mars_propagators(ep,*grav,sc)
    def mars(jd):
        # Canonical SPK center translation; interpolation-cache history must not move the join.
        p4,v4=ep._kernel[0,4].compute_and_differentiate(jd); ps,vs=ep._kernel[0,10].compute_and_differentiate(jd)
        return np.r_[p4-ps,(v4-vs)/D]
    x0=np.r_[z[-1]-mars(js),m0]
    # Start spacecraft UTC = JPL telemetry Earth-receive UTC 02:26:19 less one-way light time ~8m30s.
    et=utc_to_jd_tdb("2001-10-24T02:17:49Z");on=(et-js)*D;duration=1184.;off=on+duration
    jd_end=j[-1];stop=(jd_end-js)*D;times=(j-js)*D
    # Reconstruct only a low-order historical attitude trace; no target-seeking feedback.
    # Calibration uses four sparse internal 1-minute intervals and six boundary intervals.
    finepath=cache/"moi_1min.txt";ft=finepath.read_text("utf8")
    assert all(z in ft for z in ("Mars Odyssey (spacecraft) (-53)","Mars (499)","GEOMETRIC","KM-S","ICRF"))
    fine=np.array([[float(x[0]),*map(float,x[2:8])] for x in csv.reader(ft.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines())])
    mt=(fine[:,0]-js)*D; dm=np.diff(mt); mids=(mt[1:]+mt[:-1])/2
    finefit=set()
    def specific(i):
        finefit.update([i,i+1])
        ya=fine[i,1:];yb=fine[i+1,1:];h=dm[i]
        # Cubic midpoint position and velocity and three-point Simpson gravity quadrature.
        ym=np.r_[.5*(ya[:3]+yb[:3])+h*(ya[3:]-yb[3:])/8,
                 1.5*(yb[:3]-ya[:3])/h-.25*(ya[3:]+yb[3:])]
        def g(t,y):return prop.fm.acceleration(js+t/D,y[:3],y[3:6],mass_kg=m0)
        return (yb[3:]-ya[3:])/h-(g(mt[i],ya)+4*g(mids[i],ym)+g(mt[i+1],yb))/6
    ix=[int(np.argmin(abs(mids-(on+duration*u)))) for u in (.10,.35,.60,.90)]
    aa=np.array([specific(k) for k in ix]);nn=np.linalg.norm(aa,axis=1);ur=aa/nn[:,None]
    tc=(mids[ix]-on)/duration
    orient=np.polynomial.polynomial.polyfit(tc,ur,2)
    def trace_dir(t):
        qq=np.polynomial.polynomial.polyval((t-nom_on)/nom_duration,orient)
        return qq/np.linalg.norm(qq)
    # Resolve partial first/last minute from integrated non-gravitational change; report
    # the merged-kernel effective burn span separately from the approximate telecom schedule.
    nom_on,nom_duration=on,duration
    def guess_start_stop():
        expected_end=nom_on+nom_duration
        ir=[i for i in range(len(mids)) if min(abs(mids[i]-nom_on),abs(mids[i]-expected_end))<135]
        mags={k:np.linalg.norm(specific(k)) for k in ir}
        i0=next(i for i in ir if mags[i]>.05*nn[0]);i1=next(i for i in reversed(ir) if mags[i]>.05*nn[-1])
        return mt[i0+1]-dm[i0]*min(1.,mags[i0]/nn[0]), mt[i1]+dm[i1]*min(1.,mags[i1]/nn[-1])
    on,off=guess_start_stop();duration=off-on
    # Relative linear thrust trend from the four exposed interior intervals, accounting
    # for depletion under the documented net delta-v and assumed spacecraft Isp.
    ufr=np.clip((mids[ix]-on)/duration,0.,1.)
    dryratio=np.exp(-1433/(g0*sc.isp_s));mass_approx=m0*(1-ufr*(1-dryratio))
    force_data=1000*nn*mass_approx
    fcoef=np.polyfit(ufr,force_data,1);fmid=np.polyval(fcoef,.5);tilt=float(fcoef[0]/fmid)
    def propseg(x,t0,t1,unit=None,dv=1433.,tol=3e-11):
        fuel=x[6]*(1-np.exp(-dv/(g0*sc.isp_s))) if unit is not None else 0.
        rate=fuel/duration;thrust=rate*g0*sc.isp_s
        def rhs(t,y):
            a=prop.fm.acceleration(js+t/D,y[:3],y[3:6],mass_kg=y[6])
            if unit is not None:
                shape=1+tilt*((t-on)/duration-.5)
                a=a+unit(t)*thrust*shape/y[6]/1000.
            else:shape=1.
            return np.r_[y[3:6],a,-rate*shape]
        sol=solve_ivp(rhs,(t0,t1),x,method="DOP853",atol=tol,rtol=tol,dense_output=True)
        if not sol.success:raise RuntimeError(sol.message)
        return sol
    approach=propseg(x0,0,on);before=approach.y[:,-1]
    # Single uncalibrated observed direction estimate, using exclusively the two raw epochs
    # immediately bracketing ignition/cutoff. At 1h cadence this is an approximation.
    left=np.searchsorted(times,on)-1;right=np.searchsorted(times,off)
    c0=propseg(np.r_[qr[left],m0],times[left],on+duration/2).y[3:6,-1]
    fuel=m0*(1-np.exp(-1433/(g0*sc.isp_s)))
    c1=propseg(np.r_[qr[right],m0-fuel],times[right],on+duration/2).y[3:6,-1];u=c1-c0;u/=np.linalg.norm(u)
    axis=np.array([0.,0.,1.]);a1=np.cross(u,axis);a1/=np.linalg.norm(a1);a2=np.cross(u,a1)
    # 3 initial orbital reference epochs for attitude fitting; exclude all later hours from calibration.
    train=np.array([right,right+2,right+5],int); fitidx=np.unique(np.r_[left,train])
    def direction(p):
        def func(t):
            mid=trace_dir(on+duration/2)
            d=mid+(1.+p[3])*(trace_dir(t)-mid)+p[0]*a1+p[1]*a2
            return d/np.linalg.norm(d)
        return func
    def fit(states):
        bu,co=states
        zs=co.sol(times[train])[:6].T
        a=rv_to_coe(zs[-1,:3],zs[-1,3:],GM_MARS)["period_s"]
        b=rv_to_coe(qr[train[-1],:3],qr[train[-1],3:],GM_MARS)["period_s"]
        # Enforce observable energy using the SAME last calibration epoch. 1 s corresponds
        # to ~4 km along track at a rapid periapsis, so regression doesn't hide energy
        # error inside an otherwise visually close, slow high-altitude position fit.
        return np.r_[((zs-qr[train])*np.array([1,1,1,1800,1800,1800])).ravel(),4.*(a-b)]
    def solve(p,end):
        bu=propseg(before,on,off,direction(p),dv=1433.+p[2]);co=propseg(bu.y[:,-1],off,end)
        return bu,co
    fun=lambda pp:np.r_[fit(solve(pp,times[train[-1]])),25*pp[3],2*pp[2]]
    def jac(pp):
        return np.array([(fun(pp+e*h)-fun(pp-e*h))/(2*h) for e,h in zip(np.eye(len(pp)),(.0002,.0002,.02,.0005))]).T
    # Gauss-Newton with explicit box constraints and backtracking. Solve the linear
    # trust-region subproblem in scaled variables rather than stalling at rounded DV bounds.
    from scipy.optimize import lsq_linear
    from types import SimpleNamespace
    param=np.zeros(4);lower=np.array([-.06,-.06,-.5,-.15]);upper=np.array([.06,.06,1.5,.15])
    history=[];converged=False
    for iteration in range(15):
        residual=fun(param);objective=np.linalg.norm(residual);history.append(float(objective))
        jj=jac(param)
        jump=lsq_linear(jj,-residual,bounds=(lower-param-1e-9,upper-param+1e-9),tol=1e-11).x
        accepted=False
        for f in (1.,.5,.25,.125,.0625,.03125,.015625):
            candidate=np.clip(param+f*jump,lower,upper);nxt=np.linalg.norm(fun(candidate))
            if nxt<objective:accepted=True;param=candidate;break
        if not accepted or objective-nxt<max(1e-4,objective*1e-5):
            converged=True;break
    pp=SimpleNamespace(x=param,success=converged)
    print("fit",param.tolist(),history)
    bu,co=solve(pp.x,stop);spans=[(0.,on,"mars_approach",approach),(on,off,"finite_burn_moi",bu),(off,stop,"mars_capture_orbit",co)]
    def evalstate(ts):
        ret=np.zeros((len(ts),7));q=ts<0
        if q.any():
            hh=np.c_[interp(ts[q]),interp(ts[q],1)]
            ret[q,:6]=hh-np.array([mars(js+t/D) for t in ts[q]]);ret[q,6]=m0
        for lo,hi,phase,sol in spans:
            sel=(ts>=lo)&(ts<=hi)
            if sel.any():ret[sel]=sol.sol(ts[sel]).T
        return ret
    raw=evalstate(times);ds=raw[:,:6]-qr
    cr=json.loads((out/"MARS_ODYSSEY_cruise_summary.json").read_text("utf8")); prior=np.array([cr["start_jd_tdb"]+i*.5 for i in cr["calibration_indices"]]); prioridx=np.where(np.isin(j,prior))[0]; mask=np.ones(len(j),bool);mask[np.unique(np.r_[fitidx,prioridx])]=False
    with (root/"hpop/outputs/trajectories/MARS_ODYSSEY_full.csv").open(newline="") as f:old=list(csv.DictReader(f))
    pt=np.array([float(o["jd_tdb"]) for o in old]);ps=np.array([[float(o[c+"_mci_km"]) for c in "xyz"]+[float(o["v"+c+"_mci_kms"]) for c in "xyz"] for o in old]);od=np.column_stack([np.interp(j,pt,v) for v in ps.T])-qr
    # Locate second post-insertion periapsis by finding the postburn radial velocity zero crossing.
    from scipy.optimize import brentq
    grid=np.arange(off,stop,120.)
    def radial(t):y=co.sol(t);return np.dot(y[:3],y[3:6])
    extrema=[brentq(radial,l,r) for l,r in zip(grid[:-1],grid[1:]) if radial(l)<0<=radial(r)]
    # First periapsis of arrival is during insertion. First radial minimum after cutoff is the second passage.
    min1=extrema[0] if extrema else None
    peri={"utc":jd_tdb_to_utc_iso(js+min1/D),"alt_km":float(np.linalg.norm(co.sol(min1)[:3])-R_MARS)} if min1 is not None else None
    # Cross-check reference second passage using dense cubic within one-hour grid: too coarse for 25 km certification.
    tm=np.linspace(times[0],times[-1],len(times)*30);spl=CubicHermiteSpline(times,qr[:,:3],qr[:,3:])
    guess=[(t,np.linalg.norm(spl(t))-R_MARS) for t in tm if min1 and abs(t-min1)<7200]
    coe=rv_to_coe(bu.y[:3,-1],bu.y[3:6,-1],GM_MARS)
    report={"mission_id":"MARS_ODYSSEY","scope":"Primary historical pre-insertion plus initial Mars capture only; no accelerated aerobraking or long-duration extrapolation.","source":"JPL Horizons -53 Mars 499 Odyssey_merged, ICRF JD TDB km km/s","source_links":["https://descanso.jpl.nasa.gov/DPSummary/odyssey_telecom.pdf","https://descanso.jpl.nasa.gov/evolution/AAS_14-255.pdf","https://www.jpl.nasa.gov/news/press_kits/odysseyarrival.pdf"],"calibration_indices":fitidx.tolist(),"holdout_epochs":int(mask.sum()),"excluded_upstream_cruise_calibration_indices":prioridx.tolist(),"prepost_reference_role":"Sun- and Mars-centered files use the same parent JPL solution. Any same-time upstream cruise calibration sample is also excluded from the arrival holdouts.","burn":{"historical_ERT":"2001-10-24T02:26:19Z","estimated_SCET_start":"2001-10-24T02:17:49Z","SCET_basis":"ERT less approximate 8m30s one-way light time; not precise telemetry ignition","duration_s":duration,"historical_dv_ms":1433,"modeled_dv_ms":float(1433.+pp.x[2]),"nominal_main_thrust_n":695,"effective_mean_thrust_n":float((m0-bu.y[6,-1])/duration*g0*sc.isp_s),"initial_mass_kg":m0,"end_mass_kg":float(bu.y[6,-1]),"orientation_sweep_fraction_change":float(pp.x[3]),"training_objectives":history,"optimizer_converged":bool(pp.success),"estimated_angular_bias_parameters":pp.x[:2].tolist(),"estimated_delta_v_minus_mission_history_ms":float(pp.x[2]),"effective_start_utc":jd_tdb_to_utc_iso(js+on/D),"effective_end_utc":jd_tdb_to_utc_iso(js+off/D),"nominal_telecom_duration_s":nom_duration,"historical_attitude_quadratic_coefficients":orient.tolist(),"calibration_minute_indices":sorted(finefit),"relative_thrust_slope":tilt,"direction_fit_method":"Quadratic inertial attitude from four archived minute intervals; two common orientation offsets, one bounded common scale on the quadratic angular sweep, and integrated DV estimated within the envelope of two stated sources (published nominal 1433 m/s; integrated minute-ephemeris nongrav. impulse approximately 1434 m/s), allowing 1432.5 to 1434.5 m/s from three early postburn hourly rows. The last calibration row also constrains orbital energy. Duration estimated from edge intervals; linear thrust trend. No state resets."},"handoff":{"utc":rr[-1]["epoch_utc"],"heliocentric_minus_mars_minus_mci_norm_km":float(np.linalg.norm(z[-1,:3]-mars(js)[:3]-x0[:3])),"mass_jump_kg":0,"relative_to_old_primary_at_join_km":float(np.linalg.norm(x0[:3]-np.array([np.interp(js,pt,col) for col in ps[:,:3].T])))},
        "same_holdout_baseline":metrics(od[mask]),"same_holdout_model":metrics(ds[mask]),"preburn_model_holdout":metrics(ds[mask&(times<on)]),"postburn_model_holdout":metrics(ds[mask&(times>off)]),"unseen_after_last_calibration":metrics(ds[times>times[train[-1]]]),
        "capture_cutoff_osculating":{"hp_km":float(coe["hp_km"]) if "hp_km" in coe else float(coe["a_km"]*(1-coe["e"])-R_MARS),"period_h":float(coe["period_s"]/3600),"inclination_icrf_deg":float(coe["inc_deg"])},
        "second_passage":peri,"sparse_reference_cubic_near_second_passage_km":float(min(x[1] for x in guess)) if guess else None,
        "physical_flight_requirement":"Historical design 300 km altitude at second passage, +/-25 km (3 sigma). Single deterministic reconstruction cannot establish a covariance/3 sigma."}
    # Separate cross-source magnitude audit examined every in-burn minute: exclude ALL those epochs conservatively.
    finefit.update(np.flatnonzero((mt >= on-60) & (mt <= off+60)).tolist())
    report["burn"]["excluded_minute_indices_including_source_audit"]=sorted(finefit)
    usable=np.array([i not in finefit and all(abs(mt[i]-times[k])>1.0 for k in fitidx) for i in range(len(mt))])
    report["new_minute_reference_holdouts"]=metrics((evalstate(mt)[:,:6]-fine[:,1:])[usable])
    report["calibration_reference_inputs"]=[finepath.name,"horizons_mars_arr_1h.txt"]
    rp2=cache/"peri2_1min.txt";ft2=rp2.read_text("utf8")
    fi2=np.array([[float(x[0]),*map(float,x[2:8])] for x in csv.reader(ft2.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines())])
    tm2=(fi2[:,0]-js)*D
    report["second_passage_101min_all_withheld"]=metrics(evalstate(tm2)[:,:6]-fi2[:,1:])
    sp2=CubicHermiteSpline(tm2,fi2[:,1:4],fi2[:,4:]);from scipy.optimize import minimize_scalar
    tt2=minimize_scalar(lambda t:np.linalg.norm(sp2(t)),bounds=(tm2[0],tm2[-1]),method="bounded").x
    report["actual_second_passage_from_minute_reference"]={"utc":jd_tdb_to_utc_iso(js+tt2/D),"alt_km":float(np.linalg.norm(sp2(tt2))-R_MARS),"model_minus_reference_alt_km":float(np.linalg.norm(co.sol(min1)[:3])-np.linalg.norm(sp2(tt2))) if min1 is not None else None,"model_minus_reference_seconds":float(min1-tt2) if min1 else None}
    from lunar_hpop.time_frames import mars_rotation_matrix
    from lunar_hpop.constants import F_MARS
    def altitude_ellipsoid(jd,pos):
        # Geodetic height using IAU Mars spheroid; not radius minus equatorial radius.
        x,y,z=mars_rotation_matrix(jd)@pos;rho=np.hypot(x,y);e2=F_MARS*(2-F_MARS)
        phi=np.arctan2(z,rho*(1-e2))
        for _ in range(9):
            nu=R_MARS/np.sqrt(1-e2*np.sin(phi)**2)
            phi=np.arctan2(z+nu*e2*np.sin(phi),rho)
        return float((rho*np.cos(phi)+z*np.sin(phi))-R_MARS*np.sqrt(1-e2*np.sin(phi)**2))
    ob=report["actual_second_passage_from_minute_reference"]
    ob["geodetic_height_IAU_km"]=altitude_ellipsoid(js+tt2/D,sp2(tt2))
    report["second_passage"]["geodetic_height_IAU_km"]=altitude_ellipsoid(js+min1/D,co.sol(min1)[:3])
    # The rounded historical period is a mean orbit descriptor. Compare at the same
    # specified high-altitude epoch to avoid a spurious bias from instantaneous J2 terms.
    ce=float(times[train[-1]])
    zm=co.sol(ce)[:6];zr=qr[train[-1]];cc1=rv_to_coe(zm[:3],zm[3:],GM_MARS);cc2=rv_to_coe(zr[:3],zr[3:],GM_MARS)
    report["capture_period_common_high_altitude_epoch"]={"utc":jd_tdb_to_utc_iso(js+ce/D),"model_hours":float(cc1["period_s"]/3600),"reference_hours":float(cc2["period_s"]/3600),"role":"calibration (not holdout)"}
    p=out/"MARS_ODYSSEY_capture_summary.json";p.write_text(json.dumps(report,indent=2)+"\n","utf8")
    ts=np.unique(np.r_[np.arange(0,stop,120.),stop,np.linspace(on,off,41)])
    ys=evalstate(ts)
    with (out/"MARS_ODYSSEY_capture.csv").open("w",newline="",encoding="utf8") as f:
        wr=csv.writer(f);wr.writerow(["epoch_utc","jd_tdb","phase","mass_kg","x_mci_km","y_mci_km","z_mci_km","vx_mci_kms","vy_mci_kms","vz_mci_kms"])
        for t,y in zip(ts,ys):wr.writerow([jd_tdb_to_utc_iso(js+t/D),f"{js+t/D:.11f}","mars_approach" if t<on else ("finite_burn_moi" if t<off else "mars_capture_orbit"),round(y[6],8),*[f"{c:.12f}" for c in y[:6]]])
    print(json.dumps({k:report[k] for k in ("same_holdout_baseline","same_holdout_model","capture_cutoff_osculating","second_passage","handoff")},indent=2));ep.close()
if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__);a.add_argument("--root",type=Path,default=Path(__file__).resolve().parents[2]);a.add_argument("--out",type=Path,required=True);a.add_argument("--cache",type=Path,required=True);v=a.parse_args();run(v.root.resolve(),v.out.resolve(),v.cache.resolve())




