"""Pioneer 11 Saturn flyby: one initial navigation state, continuous 7D integration.
Default is offline; run from any directory. --repo, --inputs and --out override paths
for isolated checks. This script does not modify original spacecraft trajectories.
"""
from pathlib import Path
import argparse,csv,json,hashlib,subprocess,sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicHermiteSpline,interp1d
from scipy.optimize import minimize_scalar

def sh(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def hj(p,ident,center):
    s=p.read_text(encoding="utf-8"); head=s.split("$$SOE")[0]
    assert f"({ident})" in next(x for x in head.splitlines() if x.startswith("Target body name"))
    assert f"({center})" in next(x for x in head.splitlines() if x.startswith("Center body name"))
    assert all(x in head for x in ("ICRF","GEOMETRIC cartesian states","KM-S","JDTDB"))
    return np.array([[float(x) for x in (a[0],*a[2:8])] for a in csv.reader(s.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines())])
def metrics(e):
    nr=np.linalg.norm(e[:,:3],axis=1); nv=np.linalg.norm(e[:,3:],axis=1)*1000
    return dict(n=len(nr),pos_rmse_km=float(np.sqrt(np.mean(nr**2))),vel_rmse_ms=float(np.sqrt(np.mean(nv**2))),max_position_km=float(max(nr)),max_velocity_ms=float(max(nv)))
def norm(x):return np.linalg.norm(x,axis=-1)
def main():
    pp=argparse.ArgumentParser(description=__doc__)
    pp.add_argument("--repo",type=Path,default=Path(__file__).resolve().parents[2]);pp.add_argument("--inputs",type=Path)
    pp.add_argument("--out",type=Path,help="isolated destination: summary.json, variant json and csv together")
    args=pp.parse_args(); r=args.repo.resolve();h=r/"hpop";f=h/"data/flight_ephem/pioneer_11";d=args.inputs or f/"sat336"
    out=args.out or h/"outputs/pioneer11_sat336_replay"; web=args.out or r/"webui/data/model_variants"
    out.mkdir(parents=True,exist_ok=True);web.mkdir(parents=True,exist_ok=True)
    sys.path.insert(0,str(h/"src"));from lunar_hpop.time_frames import jd_tdb_to_utc_iso as utc
    from lunar_hpop.ephemeris import DE440Ephemeris
    from lunar_hpop.constants import GM_SUN,GM_JUPITER,AU_KM
    A=2444106.;day=86400.
    refpath=d/"reference_sat336_15min.csv";bsp=d/"p11_sat336.bsp"
    assert sh(bsp)=="e7687cfd0bf04088cfd2e692cfe6330535e922555d6de9733cb1723ab55ed9d5"
    ref=np.loadtxt(refpath,delimiter=",",skiprows=1);t=ref[:,0]; ref=ref[:,1:]; assert len(t)==1489 and np.all(np.diff(t)==900) and t[0]==0 and t[-1]==15.5*day
    refold=f/"horizons_saturn_flyby_1h.txt"; old=hj(refold,-24,6)
    # Planet center, not the system barycenter; satellite GMs are not counted twice.
    ids=[699,*range(601,609)]; sources=[d/f"saturn_system_{i}.txt" for i in ids]
    v=[hj(p,i,6) for i,p in zip(ids,sources)]; tk=np.round((v[0][:,0]-A)*day,3)
    assert all(np.array_equal(o[:,0],v[0][:,0]) for o in v) and np.all(np.diff(tk)==3600) and tk[0]==0 and tk[-1]==t[-1]
    syst=np.stack([x[:,1:] for x in v],axis=1);eph=DE440Ephemeris(h/"data/ephemeris/de440s.bsp")
    # Perform DE440 position AND velocity extraction, then Hermite interpolation in seconds.
    k=eph._kernel
    def ks(i,j,jd):
        pos,rate=k[i,j].compute_and_differentiate(jd)
        return np.c_[pos.T,rate.T/day]
    jdk=A+tk/day; ssun=ks(0,10,jdk); s6=ks(0,6,jdk);jup=ks(0,5,jdk);emb=ks(0,3,jdk)
    earth=emb+ks(3,399,jdk); moon=emb+ks(3,301,jdk)
    center=s6+syst[:,0,:]
    def curve(z):
        return CubicHermiteSpline(tk,z[...,:3],z[...,3:],axis=0,extrapolate=False)
    sat6=curve(syst[:,0,:])
    pert=curve(np.concatenate([syst[:,1:,:]-syst[:,0:1,:],np.stack([ssun-center,jup-center],axis=1)],axis=1))
    solar=curve(center-ssun);geo=curve(center-earth);luna=curve(center-moon)
    # Jacobson et al. (2006), Tables 3 & 6, equatorial reference radius 60,330 km.
    gm=37931207.7;R=60330.;js=np.array([.01629071,-.0009358,.000086]);deg=np.array([2,4,6]);gm3=np.array([2.50349,7.21037,41.21353,73.11607,153.94175,8978.13710,.37049,120.51511,GM_SUN,GM_JUPITER])
    T=(A-2451545.)/36525;ra,dec=np.deg2rad([40.589-.036*T,83.537-.004*T]);p=np.array([np.cos(ra)*np.cos(dec),np.sin(ra)*np.cos(dec),np.sin(dec)])
    hpath=h/"outputs/trajectories/PIONEER_11_full.csv";aa=list(csv.DictReader(hpath.open(encoding="utf-8"))); tt=np.array([float(q["jd_tdb"]) for q in aa]);assert np.all(np.diff(tt)>0)
    keys=[q+"_helio_km" for q in "xyz"]+[q+"_helio_kms" for q in ("vx","vy","vz")]
    leg=interp1d(tt,np.array([[float(q[a]) for a in keys] for q in aa]),axis=0)
    mass=float(np.interp(A,tt,[float(q["mass_kg"]) for q in aa]));assert mass>223.
    def csstate(c,t):return np.concatenate([c(t),c.derivative()(t)],axis=-1)
    s0=ref[0]-csstate(sat6,0.)
    def integrate(use_zonals=True,maxstep=7200.,rtol=2e-11,gm=gm,js=js):
        def ff(t,y):
            rr=y[:3];dist=norm(rr); rh=rr/dist; accel=-gm/dist**2*rh
            if use_zonals:
                u=float(rh@p);u2=u*u;u4=u2*u2
                P=np.array([(3*u2-1)/2,(35*u4-30*u2+3)/8,(231*u4*u2-315*u4+105*u2-5)/16]);dp=np.array([3*u,(140*u2-60)*u/8,(1386*u4-1260*u2+210)*u/16])
                coef=gm/dist**2*js*(R/dist)**deg
                accel+=((coef*((deg+1)*P+u*dp)).sum()*rh-(coef*dp).sum()*p)
            rb=pert(t); delta=rb-rr
            accel+=(gm3[:,None]*(delta/norm(delta)[:,None]**3-rb/norm(rb)[:,None]**3)).sum(axis=0)
            sun_to=rr-rb[-2]; ds=norm(sun_to)
            accel+=4.56e-6*1.3*6/y[6]/1000*(AU_KM/ds)**2*sun_to/ds
            return np.r_[y[3:6],accel,0.]
        sol=solve_ivp(ff,[0,t[-1]],np.r_[s0,mass],rtol=rtol,atol=[1e-7]*3+[1e-12]*3+[1e-10],method="DOP853",dense_output=True,max_step=maxstep)
        assert sol.success;return sol.sol
    sol=integrate(); nozon=integrate(False);tight=integrate(True,3600.,2e-12)
    def seis(c,t1): return c(t1)[:6].T
    result=seis(sol,t); sat=csstate(sat6,t);hel=csstate(solar,t); ge=csstate(geo,t)
    # One-at-a-time published errors, not an absolute covariance: no covariance, tracking noise, or IC error distribution supplied.
    gravity_sensitivity={}
    for label,i,sigma in (("planet_GM",-1,1.1),("J2",0,0.27e-6),("J4",1,2.8e-6),("J6",2,10e-6)):
        ys=[]
        for sign in (-1,1):
            zjs=js.copy();mu=gm
            if i==-1:mu+=sign*sigma
            else:zjs[i]+=sign*sigma
            ys.append(seis(integrate(gm=mu,js=zjs),t))
        gravity_sensitivity[label]=dict(published_one_sigma=sigma,units="km^3/s^2" if i==-1 else "dimensionless",half_difference=metrics(((ys[1]-ys[0])*.5)[1:]))
    target=ref-sat;err=result-target;base=leg(A+t/day)-hel-target;noz=seis(nozon,t)-target
    all_r=metrics(err[1:]);all_b=metrics(base[1:]); all_a=metrics(noz[1:])
    # Independent ephemeris products (not independent measurements), overlap strictly, same time and origin.
    oldt=np.round((old[:,0]-A)*day,3);m=(oldt>=0)&(oldt<=t[-1]); ii=np.searchsorted(t,oldt[m]);assert np.max(abs(t[ii]-oldt[m]))<1e-3
    methoddiff=metrics(ref[ii]-old[m,1:])
    CA=float(t[np.argmin(norm(target[:,:3]))])
    def cm(c):
        v1=minimize_scalar(lambda z:norm(c(z)),bounds=(CA-3600,CA+3600),method="bounded",options={"xatol":.0005})
        return dict(utc=utc(A+v1.x/day),seconds=float(v1.x),radius_km=float(v1.fun))
    # Cubic Hermite interpolant of NAV STATES ONLY for event time (not the holdout samples).
    finepath=d/"reference_sat336_ca_10s.csv"; fine=np.loadtxt(finepath,delimiter=",",skiprows=1)
    ft=fine[:,0]; fz=fine[:,1:]-csstate(sat6,ft)
    tr=CubicHermiteSpline(ft,fz[:,:3],fz[:,3:],extrapolate=False)
    def tr_safe(x):
        if x<ft[0] or x>ft[-1]: return np.full(3,np.inf)
        return tr(x)
    ca_ref=cm(tr_safe); ca_new=cm(lambda x:sol(x)[:3])
    # Sensitivity to the original export cadence. The official before value uses matching legacy linear interpolation.
    state_keys=np.array([[float(q[a]) for a in keys] for q in aa]); tref=(tt-A)*day
    lh=CubicHermiteSpline(tref,state_keys[:,:3],state_keys[:,3:],axis=0)
    hermite_base=metrics((csstate(lh,t)-hel-target)[1:])
    steps=np.diff(tt)*24;over=(tt[:-1]<=A+t[-1]/day)&(tt[1:]>=A)
    assert np.all(np.isfinite(err)) and all_r["pos_rmse_km"]<all_a["pos_rmse_km"]<all_b["pos_rmse_km"] and all_r["vel_rmse_ms"]<all_a["vel_rmse_ms"]<all_b["vel_rmse_ms"]
    # Diagnose old entire-window metrics without assuming all epochs are measured; match original interpolator.
    global_stats={}
    for q in sorted(f.glob("horizons_helio_*.txt")):
        tmp=hj(q,-24,10);tmp=tmp[(tmp[:,0]>=tt[0])&(tmp[:,0]<=tt[-1])]
        global_stats[q.name]=metrics(leg(tmp[:,0])-tmp[:,1:])
    archived=json.loads((h/"outputs/pioneer_validation.json").read_text(encoding="utf-8"))["PIONEER_11"]
    for label,tag in [("planetary_tour","1973_1981"),("interstellar_cruise","1981_2026")]:
        rr=next(v for key,v in global_stats.items() if tag in key);oldm=archived[label]
        assert (rr["n"],round(rr["pos_rmse_km"],1),round(rr["vel_rmse_ms"],2))==(oldm["overlap_points"],oldm["pos_rmse_km"],oldm["vel_rmse_ms"]), "Legacy inputs/report no longer consistent; review baseline."
    dest=web/"PIONEER_11_saturn_sat336.csv"
    head=["epoch_utc","jd_tdb","phase","mass_kg"]+[q+"_eme2000_km" for q in "xyz"]+[q+"_eme2000_kms" for q in ("vx","vy","vz")]+keys+[q+"_saturn_km" for q in "xyz"]+[q+"_saturn_kms" for q in ("vx","vy","vz")]+["r_earth_km","r_moon_km","r_sun_km","r_saturn_km","outside_calibration","position_error_km","velocity_error_ms"]
    with dest.open("w",newline="",encoding="utf-8") as file:
        w=csv.writer(file); w.writerow(head)
        for i,si in enumerate(t):
            w.writerow([utc(A+si/day),A+si/day,"saturn_flyby",mass,*(result[i]+ge[i]),*(result[i]+hel[i]),*result[i],norm(result[i,:3]+ge[i,:3]),norm(result[i,:3]+luna(si)),norm(result[i,:3]+hel[i,:3]),norm(result[i,:3]),int(i>0),norm(err[i,:3]),1000*norm(err[i,3:])])
    auditpath=r/".agents/skills/spacecraft-trajectory-reconstruction/scripts/audit_trajectory.py"
    audit=subprocess.run([sys.executable,"-B",str(auditpath),str(dest),"--dry-mass","223","--strict","--json"],capture_output=True);assert audit.returncode==0,(audit.stdout,audit.stderr)
    auditj=json.loads(audit.stdout.decode("utf-8",errors="replace"))
    for row in (auditj if isinstance(auditj,list) else [auditj]):
        if "file" in row:row["file"]=dest.name
    info=dict(mission_id="PIONEER_11",reference="JPL NAIF p11_sat336.bsp: -24 wrt 6, J2000, geometric, km/s, input times TDB. 2010 Jacobson solution derived from spacecraft Doppler; NAV model DE421 + SAT336. Legacy merged Horizons has unknown regeneration pedigree; post-contact extrapolated states are not measurements.",start_utc=utc(A),end_utc=utc(A+t[-1]/day),spacecraft_reference_rows=len(t),calibration="One six-component SAT336 spacecraft state at first epoch only; no impulses, patch points, parameter fits or body-state substitution. Every subsequent native kernel evaluation held out, not independent tracking.",before=all_b,after=all_r,same_initial_state_without_saturn_zonals=all_a,solution_spread_legacy_horizons_vs_sat336=methoddiff,published_gravity_one_sigma_oat=gravity_sensitivity,numerical_sensitivity_tighter_steps=metrics((seis(tight,t)-result)[1:]),closest_approach=dict(replay=ca_new,SAT336_10s_Hermite=ca_ref,NAIF_published_UTC="1979-09-01T16:30:33.4Z",delta_time_s=ca_new["seconds"]-ca_ref["seconds"],delta_radius_km=ca_new["radius_km"]-ca_ref["radius_km"]),legacy_Hermite_interpolation_sensitivity=hermite_base,legacy_export_interval_hours=dict(min=float(min(steps[over])),median=float(np.median(steps[over])),max=float(max(steps[over]))),legacy_report_reproduction=global_stats, mass_kg_legacy_estimate=mass,earth_moon_frame="DE440s geocentric J2000; comparison in Saturn-center J2000; Saturn-center conversion uses SAT441L extracted geometric states. Geocentric/heliocentric export does not change fit.",force_model="7D Saturn-planet-centered DOP853; Jacobson 2006 J2/J4/J6, 8 satellite tides, solar and Jovian tides, inverse-square SRP. IAU Saturn pole evaluated at encounter start; A=6 m2, Cr=1.3 inherited engineering estimates. No undocumented thrust, actual attitude telemetry, eclipse/ring shadow, ring masses or fitted radiation/clock biases.",limits="Reconstruction agreement, not truth covariance. Legacy PN11 vs dedicated SAT336 spread and integrator convergence assess different uncertainties. Not stitched; no full mission improvement and no absolute acceptance threshold. Legacy export's cadence and linear interpolation affect before values; zonal ablation isolates force improvement at same initialization. All 15-minute samples belong to one solution and are correlated.",sources=["https://naif.jpl.nasa.gov/pub/naif/PIONEER11/kernels/spk/","https://doi.org/10.1086/508812","https://ssd.jpl.nasa.gov/sats/phys_par/","https://naif.jpl.nasa.gov/pub/naif/generic_kernels/pck/pck00011.tpc","https://ssd.jpl.nasa.gov/api/horizons.api?format=text&COMMAND=%27-24%27&MAKE_EPHEM=NO&OBJ_DATA=YES","https://science.nasa.gov/mission/pioneer-11/","https://doi.org/10.1103/PhysRevD.65.082004"],project_audit=auditj,input_sha256={p.name:sh(p) for p in [bsp,refpath,finepath,*sources,refold,hpath,h/"data/ephemeris/de440s.bsp"]},trajectory_sha256=sh(dest))
    for label,mask in [("inbound",(t>0)&(t<=CA-86400)),("near_CA",(abs(t-CA)<86400)),("outbound",(t>=CA+86400))]:
        info.setdefault("phase_holdouts",{})[label]={"before":metrics(base[mask]),"after":metrics(err[mask])}
    def dump(path,o):path.write_text(json.dumps(o,indent=2,ensure_ascii=False,allow_nan=False)+"\n",encoding="utf-8")
    dump(out/"summary.json",info)
    var=dict(id="saturn_flyby_sat336",title_zh="先驱者11号：土星飞越测轨重构",title_en="Pioneer 11 Saturn encounter: SAT336 historical replay",start_utc=info["start_utc"],end_utc=info["end_utc"],method_zh="仅用一个多普勒导航初始状态，连续传播土星非球形引力、八颗卫星、太阳和木星摄动与太阳光压。",method_en="One Doppler-derived navigation initial state; Saturn zonals, eight moons, Sun/Jupiter tides and SRP. No state resets.",holdout_n=all_r["n"],baseline_pos_rmse_km=all_b["pos_rmse_km"],pos_rmse_km=all_r["pos_rmse_km"],baseline_vel_rmse_ms=all_b["vel_rmse_ms"],vel_rmse_ms=all_r["vel_rmse_ms"],criteria_zh=f"相同留出时刻对照；最近点时刻相差 {abs(ca_new['seconds']-ca_ref['seconds']):.1f} 秒，半径相差 {abs(ca_new['radius_km']-ca_ref['radius_km']):.1f} 公里。",criteria_en="Same-epoch comparison; closest approach independently checked against the navigation solution.",limits_zh="仅覆盖土星近遇15.5天。导航核不等于独立测量；不更改后续巡航，不设绝对通过线。",limits_en="15.5-day Saturn encounter only. Held-out navigation states are not independent raw tracking. No claim for cruise/extrapolation or absolute acceptance.",summary_path="hpop/outputs/pioneer11_sat336_replay/summary.json",trajectory_url="data/model_variants/"+dest.name)
    dump(web/"PIONEER_11.json",dict(schema_version=1,mission_id="PIONEER_11",variants=[var]))
    print(json.dumps({k:info[k] for k in ["before","after","same_initial_state_without_saturn_zonals","closest_approach","numerical_sensitivity_tighter_steps","solution_spread_legacy_horizons_vs_sat336"]},indent=2));eph.close()
if __name__=="__main__": main()
