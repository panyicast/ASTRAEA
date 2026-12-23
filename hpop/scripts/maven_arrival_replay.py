"""MAVEN-only historical arrival replay, 18–25 Sep 2014 (not a full mission).
From repo root: python -B hpop/scripts/maven_arrival_replay.py [--fetch] [--out PATH]
Inputs: local Horizons hourly arrival comparison, DE440s, project gravity, four NAIF kernels.
Requires project dependencies plus SpiceyPy. No network access except explicit --fetch.
"""
from pathlib import Path
import argparse, csv, hashlib, io, json, math, os, sys, urllib.request
import numpy as np
import spiceypy as spice
from scipy.integrate import solve_ivp, cumulative_trapezoid, trapezoid
from scipy.optimize import brentq

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"hpop/src"))
from lunar_hpop.constants import GM_MARS, R_MARS
from lunar_hpop.ephemeris import DE440Ephemeris
from lunar_hpop.forces import SpacecraftConfig, ForceModelConfig, HPOPForceModel
from lunar_hpop.gravity import SphericalHarmonicsGravity
from lunar_hpop.time_frames import jd_tdb_to_utc_iso, mars_rotation_matrix, utc_to_jd_tdb

D0=2456918.5; S=86400.; ORIGIN=(D0-2451545.)*S; END=7*S
# Calibration epoch 2014-09-22 01:36 TDB: a single off-grid pre-execution OD state, before settling.
ANCHOR=(4*24+1.6)*3600; M0=2438.131; ISP=228.; G0=9.80665
CACHE=Path("hpop/data/flight_ephem/maven/naif_rec")
BASE="https://naif.jpl.nasa.gov/pub/naif/MAVEN/kernels/spk/"
NAMES=("mar097s.bsp","trj_c_131118-140923_rec_v1.bsp","maven_orb_rec_140922_150101_v1.bsp")
LAB=("trj_c_131118-140923_rec_v1.bsp.lbl","maven_orb_rec_140922_150101_v1.bsp.lbl","maven_orb_rec_140922_150101_v1.orb")
REF=Path("hpop/data/flight_ephem/maven/horizons_mars_arr_1h.txt")
RECON=Path("hpop/outputs/trajectories/MAVEN_full.csv")
def jd(t): return D0+t/S
def utc(t):return jd_tdb_to_utc_iso(float(jd(t)))
def nav(t):return spice.spkgeo(-202,float(t+ORIGIN),"J2000",499)[0]
def norm(x):return float(np.linalg.norm(x))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def get_inputs(fetch):
    CACHE.mkdir(parents=True,exist_ok=True)
    for name in (*NAMES,*LAB):
        p=CACHE/name
        if not p.exists():
            if not fetch:raise FileNotFoundError(f"Missing {p}; rerun with --fetch")
            with urllib.request.urlopen(BASE+name,timeout=120) as f:data=f.read()
            if name.endswith(".bsp") and not data.startswith(b"DAF/SPK"):raise ValueError(name)
            p.write_bytes(data)
    spice.furnsh("hpop/data/ephemeris/de440s.bsp")
    for n in NAMES:spice.furnsh(str(CACHE/n))
def force():
    ep=DE440Ephemeris("hpop/data/ephemeris/de440s.bsp")
    ep.preload_helio_window(D0-1,D0+8,dt_days=.1)
    grav=SphericalHarmonicsGravity.from_json
    cfg=ForceModelConfig(central_body="mars",mars_degree=8,adaptive_harmonics=True,use_mars_drag=True,
                         use_srp=True,use_sun_and_planets=True,use_relativity=False)
    sc=SpacecraftConfig(mass_kg=M0,dry_mass_kg=809.,area_m2=20.,cr=1.3,cd=2.2,isp_s=ISP)
    return HPOPForceModel(ep,grav("hpop/data/gravity/earth_gravity.json"),grav("hpop/data/gravity/moon_gravity.json"),
        sc,cfg,mars_gravity=grav("hpop/data/gravity/mars_gravity.json"))

def load_reference():
    raw=REF.read_text(encoding="utf-8")
    head,data=raw.split("$$SOE",1)
    import re
    def field(k):return re.search(r"^"+k+r"\s*:\s*(.*)$",head,re.M).group(1).strip()
    assert "MAVEN (spacecraft) (-202)" in field("Target body name") and "Mars (499)" in field("Center body name")
    assert field("Center-site name")=="BODY CENTER" and field("Reference frame")=="ICRF" and field("Output units")=="KM-S"
    assert "GEOMETRIC" in field("Output type") and "JDTDB" in head
    rows=list(csv.reader(io.StringIO(data.split("$$EOE",1)[0].strip())))
    return np.array([(float(r[0])-D0)*S for r in rows]),np.array([[float(x) for x in r[2:8]] for r in rows])

def profile(fm,start,end,step,mstart,name):
    # Infer *effective thrust* during two independently documented maneuvers only. No coast
    # state updates. This captures burn execution, not an accelerometer or independent truth.
    def acceleration(t):
        x=nav(t); vdot=(nav(t+.5)[3:]-nav(t-.5)[3:]); return vdot-fm.acceleration(jd(t),x[:3],x[3:],mstart)
    grid=np.arange(start,end+step/2,step)
    aa=np.array([acceleration(t) for t in grid])
    amplitude=np.linalg.norm(aa,axis=1)
    # The public MAVEN history describes a short settling burn before main ignition.
    # Use the effective acceleration steps in the *calibration* SPK, not scoring epochs.
    mask=amplitude>.000010
    if np.count_nonzero(mask)<2:raise ValueError("executed burn not found: "+name)
    def edge(i0,i1,threshold):
        return brentq(lambda t:norm(acceleration(t))-threshold,grid[i0],grid[i1],xtol=.005)
    ids=np.flatnonzero(mask);lo=edge(ids[0]-1,ids[0],.000010)-1;hi=edge(ids[-1],ids[-1]+1,.000010)+1
    bounds=[lo,hi]
    if name=="MOI":
        main=np.flatnonzero(amplitude>.00018)[0]
        bounds.insert(1,edge(main-1,main,.00018))
    pieces=[];m_init=mstart;dv_total=0.;thrust_int=0.
    for left,right in zip(bounds,bounds[1:]):
        # Cubic/finite-pitch shape inside each documented burn stage; no position knots.
        ts=np.linspace(left,right,int(np.ceil((right-left)/.5))+1)
        a=np.stack([acceleration(t) for t in ts]);u=2*(ts-left)/(right-left)-1
        dvs=cumulative_trapezoid(np.linalg.norm(a,axis=1)*1000,ts,initial=0.)
        mass=m_init*np.exp(-dvs/(G0*ISP)); thrust=a*mass[:,None]*1000.
        coeff={}
        for degree in (0,3,6):
            co=np.polynomial.legendre.legfit(u,thrust,degree)
            # Legendre projection of the first two moments exactly matches integrated
            # OD-inferred force and its time centroid, independent of archive sample cadence.
            co[0]=trapezoid(thrust,ts,axis=0)/(right-left)
            if degree>=1:co[1]=3*trapezoid(u[:,None]*thrust,ts,axis=0)/(right-left)
            coeff[degree]=co
        pieces.append((float(left),float(right),coeff))
        dv_total+=dvs[-1];thrust_int+=trapezoid(np.linalg.norm(thrust,axis=1),ts);m_init=mass[-1]
    return {"name":name,"start":float(lo),"end":float(hi),"pieces":pieces,"dv":float(dv_total),
            "mass_start":float(mstart),"mass_end":float(m_init),"mean_thrust_N":float(thrust_int/(hi-lo))}


def propagate(fm,burns,degree):
    state=np.r_[nav(ANCHOR),M0]
    def leg(t0,t1,y0,ev=None):
        def rhs(t,y):
            a=fm.acceleration(jd(t),y[:3],y[3:6],y[6]);dm=0.
            if ev is not None:
                u=2*(t-ev["start"])/(ev["end"]-ev["start"])-1
                thrust=np.polynomial.legendre.legval(u,ev["coeff"][degree])
                a=a+thrust/y[6]*.001; dm=-norm(thrust)/(G0*ISP)
            return np.r_[y[3:6],a,dm]
        result=solve_ivp(rhs,(t0,t1),y0,method="DOP853",rtol=3e-11,atol=1e-11,
                         max_step=60. if ev else 1800.,dense_output=True)
        if not result.success:raise RuntimeError(result.message)
        return result
    back=leg(ANCHOR,0.,state)
    intervals=[(0.,ANCHOR,back.sol,"mars_approach")]
    t0=ANCHOR;y0=state
    for i,ev in enumerate(burns):
        coast=leg(t0,ev["start"],y0)
        intervals.append((t0,ev["start"],coast.sol,"mars_approach" if i==0 else "mars_capture_orbit"))
        y0=coast.y[:,-1]
        for j,(left,right,coeff) in enumerate(ev["pieces"]):
            burn=leg(left,right,y0,{"start":left,"end":right,"coeff":coeff})
            intervals.append((left,right,burn.sol,"finite_burn_"+ev["name"].lower()+("_settle" if ev["name"]=="MOI" and j==0 else "")))
            y0=burn.y[:,-1]
        t0=ev["end"]
    fin=leg(t0,END,y0)
    intervals.append((t0,END,fin.sol,"mars_capture_after_plm1"))
    def sample(t):
        for s,e,sol,label in intervals:
            if s-1e-4<=t<=e+1e-4: return sol(np.clip(t,s,e)),label
        raise ValueError(t)
    return sample

def metrics(P,V,mask):
    p=P[mask];v=V[mask]
    return {"n":int(len(p)),"position_rmse_km":float(np.sqrt(np.mean(p*p))),"position_median_km":float(np.median(p)),
            "position_max_km":float(np.max(p)),"velocity_rmse_ms":float(np.sqrt(np.mean(v*v))),
            "velocity_median_ms":float(np.median(v)),"velocity_max_ms":float(np.max(v))}
def elements(t,y):
    r,v=y[:3],y[3:6];h=np.cross(r,v); ecc=norm(np.cross(v,h)/GM_MARS-r/norm(r))
    sma=1/(2/norm(r)-np.dot(v,v)/GM_MARS); pole=mars_rotation_matrix(jd(t))[2]
    return {"peri_radius_km":sma*(1-ecc),"apo_radius_km":sma*(1+ecc),
            "inc_mars_equator_deg":float(np.degrees(np.arccos(np.clip(np.dot(h,pole)/norm(h),-1,1)))),
            "period_h":2*np.pi*np.sqrt(sma**3/GM_MARS)/3600,"ecc":ecc}
def first_peri(sample):
    lo=5*S+12*3600;hi=5*S+14*3600
    def radial(t):
        y=sample(t)[0];return float(np.dot(y[:3],y[3:6]))
    t=brentq(radial,lo,hi);y=sample(t)[0]
    # Measured elapsed time, not a two-body osculating-period proxy. PLM1 occurs close
    # to the second apoapsis and its few-minute effect is retained in the integration.
    a1=brentq(radial,4*S+13*3600,5*S+1*3600);a2=brentq(radial,6*S+1*3600,6*S+13*3600)
    return {"utc":utc(t),"epoch":float(t),"apoapsis_to_apoapsis_period_h":float((a2-a1)/3600),"apoapsis_times_utc":[utc(a1),utc(a2)],"equatorial_radius_altitude_km":norm(y[:3])-R_MARS,
            "ellipsoidal_altitude_km":float(spice.nearpt(mars_rotation_matrix(jd(t))@y[:3],3396.19,3396.19,3376.2)[1]),**elements(t,y)}
def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument("--fetch",action="store_true")
    ap.add_argument("--out",type=Path);ap.add_argument("--publish-web",action="store_true");args=ap.parse_args()
    out=(args.out or ROOT/"hpop/outputs/maven_arrival_replay").resolve();out.mkdir(parents=True,exist_ok=True)
    os.chdir(ROOT)
    get_inputs(args.fetch);fm=force()
    moi=profile(fm,(4*24+1.5)*3600,(4*24+2.35)*3600,2,M0,"MOI")
    plm=profile(fm,(6*24+6.4)*3600,(6*24+6.65)*3600,1,moi["mass_end"],"PLM1")
    burns=[moi,plm]
    ts,truth=load_reference()
    hold=np.ones(len(ts),bool)
    for ev in burns:hold&=~((ts>=ev["start"]-2)&(ts<=ev["end"]+2))
    hold&=np.abs(ts-ANCHOR)>2
    masks={"all":np.ones(len(ts),bool),"out_of_calibration_epochs":hold,"after_moi":ts>moi["end"],"after_plm":ts>plm["end"]}
    src="hpop/outputs/quality_rechecks/MAVEN_arrival/per-hour.csv"
    with open(src,encoding="utf-8") as f:base=list(csv.DictReader(f))
    assert len(base)==len(ts) and all(abs((float(r["jd_tdb"])-D0)*S-t)<.001 for r,t in zip(base,ts))
    baseline={k:metrics(np.array([float(r["position_km"]) for r in base]),np.array([float(r["velocity_m_s"]) for r in base]),mask) for k,mask in masks.items()}
    stats={"baseline":baseline}; data={};events={}
    for degree in (0,3,6):
        sample=propagate(fm,burns,degree)
        keys=[sample(t) for t in ts];ys=np.stack([v[0] for v in keys]);D=ys[:,:6]-truth
        p=np.linalg.norm(D[:,:3],axis=1);v=np.linalg.norm(D[:,3:],axis=1)*1000.
        k=f"degree{degree}";stats[k]={name:metrics(p,v,mask) for name,mask in masks.items()}
        try: events[k]=first_peri(sample)
        except ValueError: events[k]=None
        data[k]=(ys,p,v,keys)
        print(k,stats[k]["out_of_calibration_epochs"],events[k],flush=True)
    # Final model family declared in advance: smooth sextic thrust for finite, pitched burns
    # (degree 0 and 3 shown as ablations). Do not select or tune on the held-out hours.
    final="degree6";ys,p,v,keys=data[final]
    with (out/"hourly.csv").open("w",encoding="utf-8",newline="") as f:
        w=csv.writer(f,lineterminator="\n");w.writerow(["jd_tdb","epoch_utc","phase","outside_calibration","x_mci_km","y_mci_km","z_mci_km",
            "vx_mci_kms","vy_mci_kms","vz_mci_kms","mass_kg","position_error_km","velocity_error_ms"])
        for i,t in enumerate(ts):w.writerow([jd(t),utc(t),keys[i][1],int(hold[i]),*ys[i],p[i],v[i]])
    dumped=[{**{k:v for k,v in e.items() if k!="pieces"},"start_utc":utc(e["start"]),"end_utc":utc(e["end"]),
               "effective_thrust_segments":[{"start_utc":utc(lo),"end_utc":utc(hi),"legendre_coefficients_N":{str(k):a.tolist() for k,a in cc.items()}} for lo,hi,cc in e["pieces"]]} for e in burns]
    obj={"schema_version":1,"mission":"MAVEN","variant":"bounded_historical_7d_arrival_replay","scope_utc":[utc(ts[0]),utc(ts[-1])],
        "anchor_utc":utc(ANCHOR),"initial_mass_kg_from_previous_model_not_telemetry":M0,
        "isp_s_nominal_from_existing_mission":ISP,"primary_variant":final,"effective_burns":dumped,"metrics":stats,
        "first_post_moi_periapsis":events,"raw_input_sha256":{p.as_posix():sha(p) for p in [REF,RECON,Path(src),Path("hpop/data/ephemeris/de440s.bsp"),
            Path("hpop/data/gravity/mars_gravity.json"),*(CACHE/n for n in (*NAMES,*LAB))]},
        "constraints":{"dry_mass_kg":809.,"min_sampled_mass_kg":float(np.min(ys[:,6])),"mass_nonincreasing":bool(np.all(np.diff(ys[:,6])<=1e-6)),
                       "min_sampled_mars_radius_km":float(np.linalg.norm(ys[:,:3],axis=1).min())},
        "acceptance_threshold":{"trajectory_rmse":None,"independent_full_flight_precision_pass":None},
        "limitations":["One off-grid navigated initial state; PDS OD-derived effective thrust fits in two published burn windows only, not measured force telemetry. No state resets.",
        "Scoring excludes all burn calibration epochs; remaining hours are time-held-out but not an independently determined orbit. Horizons and PDS may use related solutions.",
        "Initial mass and propulsion efficiency are inherited engineering estimates, not independently observed mass histories. Period/periapsis targets apply to MOI only.",
        "Do not splice this independently initialized window into the full-flight CSV without checking boundary state continuity."]}
    from maven_arrival_products import products
    products(ROOT,out,obj,args.publish_web)
    spice.kclear()
if __name__=="__main__": main()
