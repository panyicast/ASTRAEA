"""One continuous VEX HPOP dynamics increment. No spacecraft SPK in propagate().
Run from project root. Optional calibration/audit needs the pinned ORVM and SpiceyPy.
Do not substitute this partial data for a launch-to-end-of-mission trajectory.
"""
import argparse,csv,hashlib,json,sys,os
from contextlib import ExitStack
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

DAY=86400.
R=6051.8
G0=9.80665
NAME="VENUS_EXPRESS"
ORVM_HASH="6b422c694f96bd33c2104de04433c2853e2aacd3d07205f10c6ac490ab512dc9"
ORVM_URL="https://naif.jpl.nasa.gov/pub/naif/VEX/kernels/spk/ORVM_T19___________00001.BSP"
ESA_TABLE="https://sci.esa.int/documents/34571/36233/1567256615180-GroundWeb.pdf"
APO_BRACKET=("2006-04-24T03:00:00","2006-04-24T08:00:00")
ANCHOR="2006-05-07T00:00:00"
END="2006-08-18T00:00:00"
ORIGIN="2006-04-01T00:00:00"
CSV="trajectory_model.csv"

def sha(p):
    with Path(p).open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def dump(p,o):
    Path(p).write_text(json.dumps(o,indent=2,ensure_ascii=False,allow_nan=False)+"\n",encoding="utf8")
def load(p):
    return json.loads(Path(p).read_text(encoding="utf-8-sig"))
def paths(root):
    sys.path[:0]=[str(root/"hpop/src"),str(root/"hpop/scripts")]
def init_spice(root,raw):
    import spiceypy as sp
    if sha(raw)!=ORVM_HASH:raise ValueError("Unexpected spacecraft kernel SHA-256")
    # CSPICE under Windows/some locales cannot open non-ASCII resolved paths.
    # All checkout files are opened relative to the supplied root.
    os.chdir(root);sp.kclear()
    sp.furnsh("hpop/data/flight_ephem/maven/naif_rec/naif0012.tls")
    try: raw_arg=str(Path(raw).relative_to(root))
    except ValueError:raw_arg=str(raw)
    sp.furnsh(raw_arg)
    return sp
def contents(sp,raw):
    from jplephem.spk import SPK
    s=SPK.open(raw)
    try:
        comments=s.comments()
        for q in ("OD637/ODD4","2014/11/28","2014/12/04","2015/02/07","PREDICTION_START_TIME: 2014-12-08T11:29:46"):
            if q not in comments:raise ValueError("Unrecognized ORVM source notes: "+q)
        segs=[dict(target=v.target,center=v.center,frame=v.frame,type=v.data_type,start_et=v.start_second,end_et=v.end_second,start_utc=sp.et2utc(v.start_second,"ISOC",3)+"Z",end_utc=sp.et2utc(v.end_second,"ISOC",3)+"Z") for v in s.segments]
        if not all(v["target"]==-248 and v["frame"]==1 and v["type"]==19 for v in segs):raise ValueError("Bad target/frame/type")
        if any(a["end_et"]!=b["start_et"] for a,b in zip(segs,segs[1:])):raise ValueError("Unexplained SPK coverage gap")
        return dict(source_url=ORVM_URL,sha256=ORVM_HASH,segments=segs,span_has_descriptor_gaps=False,
             tracking_end_day="2014-12-04",terminal_note="Flight dynamics OD637/ODD4 uses 2-way Doppler to 28 Nov and 1-way Doppler through 4 Dec 2014; after last observations the arc is propagated. The metadata's approximate 8 Dec prediction-start label is its creation date, not proof of four further days of tracking. Feb 2015 kernel endpoint is not observed atmospheric entry.",agency_absolute_accuracy="N/A in ORVM comments; no arbitrary absolute RMSE threshold.",launch_utc="2005-11-09T03:33:34.454Z",separation_utc_approx="2005-11-09T05:10:04Z",launch_evidence="https://www.esa.int/About_Us/ESOC/Venus_Express_mission_operations_update",formal_end="2014-12-16",last_carrier_day="2015-01-19",terminal_contact_evidence="https://blogs.esa.int/rocketscience/2015/01/23/venus-express-the-last-shout/",entry_epoch_verified=False)
    finally:s.close()
def calibrate(root,raw,out,capture_stress=False):
    """Only the navigation anchor and local maneuver windows enter dynamics."""
    from replay_venus_express_arcs import Replay,EVENTS
    sp=init_spice(root,raw)
    with ExitStack() as stack:
        old=Replay(root,stack)
        t0=sp.str2et(ORIGIN); anchor_et=sp.str2et(ANCHOR); end_et=sp.str2et(END)
        def state(et):return sp.spkezr("-248",et,"J2000","NONE","299")[0]
        def radial(et):
            x=state(et);return np.dot(x[:3],x[3:])
        start_et=brentq(radial,*(sp.str2et(x) for x in APO_BRACKET))
        if capture_stress:start_et=sp.str2et("2006-04-10T00:00:00");end_et=sp.str2et("2006-05-08T00:00:00")
        m_end=float(np.interp((old.J(ANCHOR+"Z")-old.jd0)*DAY,old.lt,old.mass))
        m_anchor=m_end;table=[];specs=[]
        # Convert previously documented single-sided force estimates to the
        # mass level implied by the one commissioning anchor, working backward.
        for ev in reversed(EVENTS if capture_stress else EVENTS[4:]):
            _,dummy=old.bins(ev,1000.,20.)
            start_mass=1000.*m_end/dummy["ending_mass_kg"]
            bins,rep=old.bins(ev,start_mass,20.)
            # Prior calibration used TDB seconds past the first ORVV epoch.
            old_origin=(old.jd0-2451545.)*DAY
            for a,b,name,F,isp in bins:
                table.append([a+old_origin-t0,b+old_origin-t0,name,*F.tolist(),isp])
            specs.append(rep);m_end=start_mass
        table.sort(key=lambda r:r[0]);specs.reverse()
        if max(r[1] for r in table)>=anchor_et-t0:raise ValueError("unexpected postanchor calibration")
        sources=contents(sp,raw)
        p=out/"calibration.json"
        dump(p,dict(calibration_scope="One Venus-centered state at 7 May 00:00 from final ESA ORVM. Only documented manoeuvre windows in local ORVV used for finite thrust; no spacecraft states in force function.",origin_et=t0,anchor_et=anchor_et,start_et=start_et,end_et=end_et,anchor_state_mass=[*state(anchor_et),m_anchor],start_utc=sp.et2utc(start_et,"ISOC",6)+"Z",anchor_utc=ANCHOR+"Z",end_utc=sp.et2utc(end_et,"ISOC",3)+"Z",force_bins_format=["t1_s","t2_s","event","Fx_N","Fy_N","Fz_N","Isp_s"],force_bins=table,calibrated_events=specs,mass_origin="Legacy engineering mass at anchor, not telemetry. Four documented events only. No independent area or mass telemetry.",source_files={str(f.relative_to(root)).replace(chr(92),"/"):sha(f) for f in old.inputs[:3]},spk_audit=sources,source_maneuvers=ESA_TABLE))
    sp.kclear()
def force(root,stack,lo,hi):
    from lunar_hpop.ephemeris import DE440Ephemeris
    from lunar_hpop.forces import SpacecraftConfig,ForceModelConfig,HPOPForceModel
    from lunar_hpop.gravity import SphericalHarmonicsGravity
    g=root/"hpop/data/gravity/venus_gravity.json";d=root/"hpop/data/ephemeris/de440s.bsp"
    e=stack.enter_context(DE440Ephemeris(d));e.preload_helio_window(lo-1,hi+1,.05)
    return HPOPForceModel(e,None,None,SpacecraftConfig(area_m2=10.5,cr=1.35,cd=2.2,dry_mass_kg=666.),ForceModelConfig(central_body="venus",use_venus_drag=True,adaptive_harmonics=False),venus_gravity=SphericalHarmonicsGravity.from_json(g))
def solve(root,cfg,out,original_solver=False):
    """Reference-free forward trajectory after a backward initial-condition solve.
    No dynamical state replacement occurs at the interior navigation anchor.
    """
    from lunar_hpop.time_frames import jd_tdb_to_utc_iso as utc
    t0=cfg["origin_et"]; aa,st,en=[cfg[k]-t0 for k in ("anchor_et","start_et","end_et")]
    jd0=2451545.+t0/DAY
    bins=cfg["force_bins"];sched=[];left=st
    for a,b,name,x,y,z,isp in bins:
        if a>left:sched.append((left,a,"coast",None,0.))
        sched.append((a,b,name,np.array([x,y,z]),isp));left=b
    sched.append((left,aa,"coast",None,0.))
    grid=np.unique(np.r_[st,np.arange(np.ceil(st/600)*600,en,600),aa,en])
    states=np.full((len(grid),7),np.nan);phase=np.empty(len(grid),dtype=object)
    peris=[];apos=[];nfev=0
    def radial(t,y):return np.dot(y[:3],y[3:6])
    def surface(t,y):return np.linalg.norm(y[:3])-R
    surface.terminal=True
    with ExitStack() as stack:
        fm=force(root,stack,jd0+st/DAY,jd0+en/DAY)
        def integrate(a,b,name,F,isp,x0,record):
            nonlocal nfev
            def rhs(t,s):
                acc=fm.acceleration(jd0+t/DAY,s[:3],s[3:6],s[6])
                if F is None:return np.r_[s[3:6],acc,0.]
                return np.r_[s[3:6],acc+F/(s[6]*1000),-np.linalg.norm(F)/(G0*isp)]
            h=solve_ivp(rhs,(a,b),x0,method="DOP853",rtol=2e-11 if original_solver else 3e-13,atol=([2e-8]*3+[2e-12]*3+[2e-9] if original_solver else [2e-10]*3+[3e-14]*3+[2e-11]),max_step=1800. if original_solver else 900.,dense_output=record,events=(radial,surface))
            nfev+=h.nfev
            if not h.success or len(h.t_events[1]):raise RuntimeError("Physical/solver failure before requested endpoint")
            if record:
                hit=(grid>=a)&(grid<=b)
                if np.any(hit):states[hit]=h.sol(grid[hit]).T;phase[hit]=name
                for t,s in zip(h.t_events[0],h.y_events[0]):
                    radial_dd=np.dot(s[3:6],s[3:6])+np.dot(s[:3],rhs(t,s)[3:6])
                    ls=peris if radial_dd>0 else apos
                    if not ls or t-ls[-1]["t_s"]>1:
                        ls.append(dict(t_s=t,utc=utc(jd0+t/DAY),altitude_km=float(np.linalg.norm(s[:3])-R)))
            return h.y[:,-1]
        # The anchor is a boundary condition, NOT a state reset during forward propagation.
        y=np.array(cfg["anchor_state_mass"])
        for a,b,n,F,isp in reversed(sched):y=integrate(b,a,n,F,isp,y,False)
        derived_initial=y.copy()
        for a,b,n,F,isp in sched:y=integrate(a,b,n,F,isp,y,True)
        closure=y-np.array(cfg["anchor_state_mass"])
        y=integrate(aa,en,"coast",None,0.,y,True)
    if not np.isfinite(states).all() or states[:,6].min()<666 or (np.diff(states[:,6])>1e-8).any():raise ValueError("Invalid output mass or state")
    with (out/CSV).open("w",newline="",encoding="utf8") as f:
        w=csv.writer(f);w.writerow(["epoch_utc","et_tdb_s","phase","x_vci_km","y_vci_km","z_vci_km","vx_vci_kms","vy_vci_kms","vz_vci_kms","mass_kg"])
        for t,p,y in zip(grid,phase,states):w.writerow([utc(jd0+t/DAY),t+t0,p,*y])
    dump(out/"dynamics.json",dict(product_type="continuous_numerical_HPOP_partial",mission_id=NAME,accepted_primary=False,rows=len(grid),begin_utc=cfg["start_utc"],end_utc=cfg["end_utc"],span_days=(en-st)/DAY,output_cadence_s=600.,initial_state=derived_initial.tolist(),initializations_forward=1,state_resets_forward=0,reference_state_anchor_count=1,force_bins="Only documented pre-7-May maneuvers; same force history backward and forward. No SPK read by the model.",anchor_roundtrip_pos_m=float(np.linalg.norm(closure[:3])*1e3),anchor_roundtrip_vel_ms=float(np.linalg.norm(closure[3:6])*1e3),anchor_roundtrip_mass_kg=closure[-1],nfev=nfev,physical_mass_range_kg=[states[:,6].min(),states[:,6].max()],periapsides=peris,apoapsides=apos,force_model="DOP853. Venus-centered J2000 (target -248 about 299), geometric state, km and km/s, TDB seconds. Project MGNP180U 6x6 in IAU-fixed frame, DE440s third bodies, eclipse-aware SRP, Venus drag and 1PN. Signed finite thrust and variable mass. Gravity truncation, geometry of panels, small unmodeled wheel unloads and force telemetry remain limitations.",output_sha256=sha(out/CSV),gravity_sha256=sha(root/"hpop/data/gravity/venus_gravity.json"),de440s_sha256=sha(root/"hpop/data/ephemeris/de440s.bsp"),mass_floor_kg=666.))



def sample_model(out):
    with (out/CSV).open(encoding="utf8") as f:r=list(csv.DictReader(f))
    t=np.array([float(x["et_tdb_s"]) for x in r])
    y=np.array([[float(x[k]) for k in ["x_vci_km","y_vci_km","z_vci_km","vx_vci_kms","vy_vci_kms","vz_vci_kms","mass_kg"]] for x in r])
    if len(t)<2 or np.any(np.diff(t)<=0) or not np.isfinite(y).all():raise ValueError("Bad dynamics file")
    return t,y
def stats(err):
    r=np.linalg.norm(err[:,:3],axis=1);v=np.linalg.norm(err[:,3:6],axis=1)*1000
    return dict(n=len(r),pos_rmse_km=float(np.sqrt(np.mean(r*r))),pos_median_km=float(np.median(r)),pos_max_km=float(max(r)),vel_rmse_ms=float(np.sqrt(np.mean(v*v))),vel_median_ms=float(np.median(v)),vel_max_ms=float(max(v)))
def validate(root,raw,out):
    from scipy.interpolate import CubicHermiteSpline
    from lunar_hpop.ephemeris import DE440Ephemeris
    from jplephem.spk import SPK
    sp=init_spice(root,raw);cfg=load(out/"calibration.json");d=load(out/"dynamics.json")
    t,states=sample_model(out);anchor=cfg["anchor_et"];t0=cfg["origin_et"]
    ref=sp.spkezr("-248",t,"J2000","NONE","299")[0]
    diff=states[:,:6]-ref
    mask=np.ones(len(t),bool);mask[(np.abs(t-anchor)<.001)|(np.abs(t-cfg["start_et"])<.001)]=False
    for r in cfg["calibrated_events"]:
        lo=sp.str2et(r["calibration_start_utc"][:-1]);hi=sp.str2et(r["calibration_end_utc"][:-1])
        mask&=~((t>=lo-.01)&(t<=hi+.01))
    isolated=stats(diff[mask&(t>=t[-1]-14*DAY)])
    weeks={}
    for e in np.arange(t[0],t[-1],7*DAY):
        eligible=mask&(t>=e)&(t<e+7*DAY)
        if eligible.any():weeks[sp.et2utc(e,"ISOC",0)]=stats(diff[eligible])
    with (root/"hpop/outputs/trajectories/VENUS_EXPRESS_full.csv").open(encoding="utf8") as f:b=list(csv.DictReader(f))
    j,ix=np.unique([float(x["jd_tdb"]) for x in b],return_index=True)
    r=np.array([[float(x[a+"_target_km"]) for a in "xyz"] for x in b])[ix]
    v=np.array([[float(x["v"+a+"_target_kms"]) for a in "xyz"] for x in b])[ix]
    bt=(j-2451545.)*DAY;old=CubicHermiteSpline(bt,r,v,extrapolate=False)
    eligible=mask&(t>=bt[0])&(t<=bt[-1])
    be=np.c_[old(t[eligible]),old(t[eligible],1)]-ref[eligible]
    # Apsidal epochs by zero of r dot v for both trajectories, NOT sampled minima.
    rad=np.einsum("ij,ij->i",ref[:,:3],ref[:,3:]);edge=np.flatnonzero(rad[:-1]*rad[1:]<0)
    refperi=[];refapo=[]
    for i in edge:
        def fn(et):
            x=sp.spkezr("-248",et,"J2000","NONE","299")[0];return np.dot(x[:3],x[3:])
        ep=brentq(fn,t[i],t[i+1],xtol=.0001)
        x=sp.spkezr("-248",ep,"J2000","NONE","299")[0]
        (refperi if rad[i]<0 else refapo).append(dict(et=ep,utc=sp.et2utc(ep,"ISOC",3)+"Z",altitude_km=float(np.linalg.norm(x[:3])-R)))
    physical={}
    for name,rv,dv in (("peri",refperi,d["periapsides"]),("apo",refapo,d["apoapsides"])):
        rr=[q for q in rv if q["et"]>=anchor]
        md=[q for q in dv if q["t_s"]+t0>=anchor]
        physical[name]=dict(reference_count=len(rr),model_count=len(md),reference_alt_km=[min(x["altitude_km"] for x in rr),max(x["altitude_km"] for x in rr)],model_alt_km=[min(x["altitude_km"] for x in md),max(x["altitude_km"] for x in md)],reference_period_h_range=[min(np.diff([x["et"] for x in rr]))/3600,max(np.diff([x["et"] for x in rr]))/3600],model_period_h_range=[min(np.diff([x["t_s"] for x in md]))/3600,max(np.diff([x["t_s"] for x in md]))/3600],model_all_peri_in_thermal_band_250_400=all(250<=x["altitude_km"]<=400 for x in md) if name=="peri" else None)
    # Official tracking products overlap: check source-level differences on
    # a fixed 6 h grid. ORVV is not independent raw radiometric tracking.
    refdir=root/"hpop/data/flight_ephem/venus_express"
    overlaps={}
    for f in sorted(refdir.glob("ORVV_T19*.BSP")):
        src=SPK.open(f)
        try:seg=src.segments[0]; lo=max(t[0],seg.start_second+.1);hi=min(t[-1],seg.end_second-.1)
        finally:src.close()
        if lo>=hi:continue
        et=np.arange(lo,hi,6*3600.)
        v0=sp.spkezr("-248",et,"J2000","NONE","299")[0]
        key=str(f.relative_to(root)).replace(chr(92),"/");sp.furnsh(key)
        try:v1=sp.spkezr("-248",et,"J2000","NONE","299")[0]
        finally:sp.unload(key)
        overlaps[f.name]=stats(v1-v0)
    # Screen only for major unexplained acceleration; does NOT prove absence of
    # shorter/smaller maintenance or unloads. This threshold screens events;
    # it is not a model acceptance threshold.
    first=None
    for a in np.arange(anchor,sp.str2et("2006-08-19T00:00:00"),15*DAY):
        q=np.arange(a,min(a+15*DAY,sp.str2et("2006-08-19T00:00:00")),60.)
        l=sp.spkezr("-248",q-.5,"J2000","NONE","299")[0];h=sp.spkezr("-248",q+.5,"J2000","NONE","299")[0]
        rm=.5*(l[:,:3]+h[:,:3])
        residual=np.linalg.norm(h[:,3:]-l[:,3:]+324858.592*rm/np.linalg.norm(rm,axis=1)[:,None]**3,axis=1)*1000.
        hit=np.flatnonzero(residual>.003)
        if hit.size:
            first=dict(utc=sp.et2utc(q[hit[0]],"ISOC",3)+"Z",residual_ms2=float(residual[hit[0]]));break
    # DAF segment transitions expressed as spacecraft states in one heliocentric
    # frame using DE440s solely as origin translation. Native kernels are not joined by hand.
    sp.furnsh("hpop/data/ephemeris/de440s.bsp")
    joins=[]
    for a,b in zip(cfg["spk_audit"]["segments"][:-1],cfg["spk_audit"]["segments"][1:]):
        et=a["end_et"];l=sp.spkezr("-248",et-.1,"J2000","NONE","10")[0];h=sp.spkezr("-248",et+.1,"J2000","NONE","10")[0]
        dv=h[3:]-l[3:];dr=h[:3]-l[:3]-.1*(h[3:]+l[3:])
        joins.append(dict(utc=sp.et2utc(et,"ISOC",3)+"Z",left_center=a["center"],right_center=b["center"],first_order_closure_position_km=np.linalg.norm(dr),velocity_change_over_0p2s_ms=np.linalg.norm(dv)*1000))
    sp.kclear()
    report=dict(mission_id=NAME,status="partial_not_eligible_for_primary",complete_dynamics=False,interpretation="All trajectory rows are from one forward HPOP propagation. Anchor and real event profiles were the only trajectory calibration inputs. Held-out vectors are from the final ESA orbit product, not independent radio tracking. No numerical RMSE acceptance defined by ESA was found.",coverage=dict(begin=d["begin_utc"],end=d["end_utc"],days=d["span_days"],samples=d["rows"],tracked_source_last_day="2014-12-04",last_carrier_day="2015-01-19"),same_epoch_legacy_overlap=dict(baseline=stats(be),candidate=stats(diff[eligible])),all_outside_calibration_epochs=stats(diff[mask]),preanchor_retrodiction=stats(diff[mask&(t<anchor)]),postanchor_free_propagation=stats(diff[mask&(t>anchor)]),last_14_days_unfitted=isolated,weekly=weeks,physical=physical,source_overlap_ORVV_minus_final_ORVM=overlaps,source_transitions=joins,next_unclassified_acceleration=first,event_screen_note="60 s grid and 1 s central differences, gravity-subtracted acceleration >0.003 m/s^2 (not a quality threshold); threshold is not proof of zero omitted maneuvers. First unresolved signal after commissioning is not modeled or automatically interpreted as thrust.",exclusions=["Earth launch and launch vehicle arc before validated spacecraft ephemeris","Earlier cruise, capture and lowering not reconciled by this single accepted state/force sequence; prior continuous 35-day experiment worsened position residual","After August 2006: repeat orbit maintenance, attitude control, variable area, 2014 aerobraking and drag-history gaps; a spacecraft state is not a thrust execution log","No Doppler-constrained terminal states after 2014-12-04 found; intermittent Jan 2015 carrier is neither a 6D trajectory nor an atmospheric-entry observation"],verified_model_file=CSV,source=ORVM_URL,source_hash=ORVM_HASH)
    dump(out/"validation.json",report)
    print(json.dumps({"span_days":d["span_days"],"all":report["all_outside_calibration_epochs"],"last_14d":isolated},ensure_ascii=False))
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("action",choices=["calibrate","propagate","validate"]);p.add_argument("--root",type=Path,default=Path.cwd());p.add_argument("--raw-orvm",type=Path);p.add_argument("--capture-stress",action="store_true",help="calibrate rejected earlier capture diagnostic ONLY; use separate output directory");p.add_argument("--original-solver",action="store_true",help="reproduce earlier solver sensitivity test");p.add_argument("--out",type=Path,default=Path(__file__).resolve().parent);a=p.parse_args()
    root=a.root.resolve();out=a.out.resolve();out.mkdir(parents=True,exist_ok=True);paths(root)
    if a.action=="propagate":solve(root,load(out/"calibration.json"),out,a.original_solver)
    elif a.raw_orvm is None:p.error("calibrate/validate requires the hash-pinned source via --raw-orvm")
    elif a.action=="calibrate":calibrate(root,a.raw_orvm.resolve(),out,a.capture_stress)
    else:validate(root,a.raw_orvm.resolve(),out)
if __name__=="__main__":main()


