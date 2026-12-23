"""MAVEN historical stage fits: PRM1/2, and early science orbit/OTM. No global state snaps.
Run at repo root: python -B hpop/scripts/maven_staged_orbits.py [--fetch] [--publish-web]
Requires the MAVEN arrival replay dependencies and pyshtools (compiled SHTOOLS gravity).
"""
from pathlib import Path
import argparse,csv,hashlib,io,json,math,os,re,sys,urllib.request,xml.etree.ElementTree as ET
import numpy as np
import pyshtools
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import maven_arrival_replay as m
from maven_replay_extension_trial import sec
from lunar_hpop.constants import GM_MARS,R_MARS,F_MARS,OMEGA_MARS
from lunar_hpop.time_frames import mars_rotation_matrix
from lunar_hpop.forces import mars_atmosphere_density

OUT=m.ROOT/"hpop/outputs/maven_staged_orbits"
ACC=m.REF.parent/"accel_201411";GMFILE=m.CACHE/"GMM2B.cof"
GMSRC="https://raw.githubusercontent.com/nasa/GMAT/main/application/data/gravity/mars/GMM2B.cof"
ACCSRC="https://atmos.nmsu.edu/PDS/data/PDS4/MAVEN/acc_bundle/l3/2014/11/"
ACC_DOI="https://doi.org/10.17189/1518947"
ACCF=tuple(f"mvn_acc_l3_pro-acc-p{a:05d}_201411{b:02d}_v02_r01" for a,b in [(257,16),(258,16),(259,16),(260,16)])
SREF=m.REF.parent/"horizons_mars_science_1h.txt"
ORBS=m.CACHE/"maven_orb_rec_140922_150101_v1.orb"
KEYS=["x_mci_km","y_mci_km","z_mci_km","vx_mci_kms","vy_mci_kms","vz_mci_kms","mass_kg"]
PRE="PRM";SCI="SCI"
def fetchfile(p,url,fetch):
    if not p.exists():
        if not fetch:raise FileNotFoundError(f"{p}; use --fetch")
        p.parent.mkdir(parents=True,exist_ok=True)
        p.write_bytes(urllib.request.urlopen(url,timeout=60).read())
def inputs(fetch):
    m.get_inputs(fetch); fetchfile(GMFILE,GMSRC,fetch)
    assert m.sha(GMFILE)=="8e78242b421bce5d38dc21698e9ba4cf0b67205f38902b92c85f141caf971e6f"
    for key in ACCF:
        for ext in [".tab",".xml"]:fetchfile(ACC/(key+ext),ACCSRC+key+ext,fetch)

def atmos_fit():
    # Use only observed densities, altitudes and mass from four training periapses;
    # no later profile or per-orbit crossing epoch is used in propagation.
    allr=[];mass=[];provenance=[]
    for key in ACCF:
        xml=ET.parse(ACC/(key+".xml")).getroot(); fields=[a.findtext("{*}name") for a in xml.findall(".//{*}Field_Character")]
        assert fields[5:8]==["AREODETIC ALTITUDE","99-SEC DENSITY","SIGMA 99-SEC DENSITY"]
        vals=np.loadtxt(ACC/(key+".tab"));good=(vals[:,5]>=158)&(vals[:,5]<=215)&(vals[:,6]>2*vals[:,7])&(vals[:,6]>0)
        allr.append(vals[good][:,[5,6]]);mass.append(float(np.median(vals[:,10])))
        provenance.append({"file":key,"density_rows":int(sum(good)),"mass_kg":mass[-1]})
    v=np.concatenate(allr);bins=np.arange(155.,220.,2.)
    # Median per height bin, rather than overweight hundreds of correlated 99s samples.
    pairs=[(np.median(v[ix,0]),np.median(np.log(v[ix,1]*1e-9))) for a,b in zip(bins,bins[1:])
           if (ix:=(v[:,0]>=a)&(v[:,0]<b)).sum()>=3]
    xs,ys=np.array(pairs).T;slope,inter=np.polyfit(xs-180,ys,1)
    if not(-.2<slope<-.015) or not 800<np.median(mass)<1500:raise ValueError("nonphysical external ACC prior")
    return {"rho180_kg_m3":float(np.exp(inter)),"scale_height_km":float(-1/slope),
            "fit_height_bounds_km":[float(xs.min()),float(xs.max())],"mass_kg":float(np.median(mass)),
            "source_files":provenance}
class Dynamics:
    def __init__(self,acc=None,advanced=True):
        self.base=m.force(); self.base.ephem.preload_helio_window(m.D0-1,m.D0+72,.1);self.acc=acc;self.advanced=advanced
        if not advanced:return
        self.base.cfg.use_mars_harmonics=False
        self.base.cfg.use_mars_drag=False
        lines=GMFILE.read_text().splitlines(); header=next(x.split() for x in lines if x.startswith("POTFIELD"))
        self.mu=float(header[4]);self.r0=float(header[5]);assert int(header[1])==80 and float(header[6])==1.
        # Normalized GMAT COF records use fixed-width fields; signs can touch.
        self.co=np.zeros((2,41,41),order="F")
        for l in lines:
            if l.startswith("RECOEF"):
                ns=re.findall(r'[+-]?(?:\d+\.\d+(?:[eEdD][+-]?\d+)?|\d+)',l)
                n,k=map(int,ns[:2])
                if n<=40:self.co[0,n,k]=float(ns[2].replace("D","E"));self.co[1,n,k]=float(ns[3].replace("D","E")) if len(ns)>3 else 0
        assert abs(self.co[0,2,0]+.00087450547)<1e-8
    def acceleration(self,jd,r,v,mass):
        a=self.base.acceleration(jd,r,v,mass)
        if not self.advanced:return a
        mat=mars_rotation_matrix(jd);p=mat@r;rm=m.norm(p);u=p/rm;rho=np.hypot(u[0],u[1])
        lo=math.atan2(u[1],u[0]);la=math.atan2(u[2],rho)
        # This evaluator returns SI acceleration in radial/south/east components; C00=0
        # because the base already includes the monopole. Use the source's own GM and radius.
        g=pyshtools.gravmag.MakeGravGridPoint(self.co,self.mu,self.r0,rm*1000,math.degrees(la),math.degrees(lo),lmax=40)
        east=np.array([-math.sin(lo),math.cos(lo),0.]);south=np.array([u[2]*math.cos(lo),u[2]*math.sin(lo),-rho])
        a+=mat.T@(g[0]*u+g[1]*south+g[2]*east)*.001
        if rm<3800.:
            f=1-F_MARS
            rs=R_MARS*f/math.sqrt(f*f*(1-u[2]**2)+u[2]**2);h=rm-rs
            if h<310.:
                if self.acc is None:d=mars_atmosphere_density(h)
                else:
                    d=self.acc["rho180_kg_m3"]*math.exp(max(-20,min(8.,(180-h)/self.acc["scale_height_km"])))
                    # Smoothly taper an extrapolated tenuous tail to zero above 280 km.
                    if h>280:d*=(lambda w:w*w*(3-2*w))(max(0.,(310-h)/30.))
                va=v-np.cross(mat[2]*OMEGA_MARS,r)
                a-=.5*d*self.base.sc.cd*self.base.sc.area_m2/mass*(m.norm(va)*1000)*va
        return a

def ref_science():
    text=SREF.read_text(encoding="utf-8");head,data=text.split("$$SOE",1)
    for token in ("MAVEN (spacecraft) (-202)","Mars (499)","BODY CENTER","GEOMETRIC cartesian states","ICRF","JDTDB","KM-S"):assert token in head
    a=list(csv.reader(io.StringIO(data.split("$$EOE")[0].strip())))
    return np.array([(float(r[0])-m.D0)*m.S for r in a]),np.array([[float(s) for s in r[2:8]] for r in a])
def fired(fm,label,minute,half,mass):
    t=sec(minute)
    if label not in ("OTM272","PLM3"):return m.profile(fm,t-half,t+half,2 if half>300 else 1,mass,label)
    # The NAV kernel encodes this executed small OTM as a velocity step, not a
    # resolved 100-second thrust history. Do NOT treat numerical differentiation of
    # the step as telemetry. Retain the signed impulse; use an explicitly equivalent
    # finite-pulse realization using the mission's nominal six 22-N TCM engine set.
    ts=np.arange(t-half,t+half+1,1.)
    d=np.array([(m.nav(u+.5)[3:]-m.nav(u-.5)[3:])-fm.acceleration(m.jd(u),m.nav(u)[:3],m.nav(u)[3:],mass) for u in ts])
    idx=int(np.argmax(np.linalg.norm(d,axis=1)));te=float(ts[idx]);dt=40.
    y=m.nav(te);delta=(m.nav(te+dt)[3:]-m.nav(te-dt)[3:])-2*dt*fm.acceleration(m.jd(te),y[:3],y[3:],mass)
    dv=m.norm(delta)*1000
    nom=3.0 if label=="OTM272" else 2.7
    if not(abs(dv-nom)<.15 and np.dot(delta,y[3:])<0):raise ValueError("OTM identity/sign/magnitude not reproduced")
    thrust=132.;dm=mass*(-np.expm1(-dv/(m.G0*m.ISP)));duration=dm*m.G0*m.ISP/thrust
    lo=te-duration/2;hi=te+duration/2;c=np.zeros((7,3));c[0]=delta/m.norm(delta)*thrust
    return {"name":label,"start":lo,"end":hi,"pieces":[(lo,hi,{6:c})],"dv":dv,"mass_start":mass,"mass_end":mass-dm,"mean_thrust_N":thrust,
      "representation":"SPK velocity step; finite-pulse equivalent only, actual attitude/thrust/duration not resolved", "detected_nav_step_utc":m.utc(te),"equivalent_duration_s":duration,
      "published_nominal_delta_v_ms":-nom,"used_nominal_thrust_N":thrust}
def leg(fm,t0,t1,state,burn=None):
    def rhs(t,y):
        a=fm.acceleration(m.jd(t),y[:3],y[3:6],y[6]);dm=0.
        if burn is not None:
            lo,hi,c=burn;th=np.polynomial.legendre.legval(2*(t-lo)/(hi-lo)-1,c)
            a+=th/y[6]*.001;dm=-m.norm(th)/(m.G0*m.ISP)
        return np.r_[y[3:6],a,dm]
    def ground(t,y):return m.norm(y[:3])-R_MARS*(1-F_MARS)
    ground.terminal=True
    sol=solve_ivp(rhs,(t0,t1),state,method="DOP853",rtol=3e-11,atol=1e-10,dense_output=True,
                  max_step=35. if burn else 1800.,events=ground)
    if not sol.success or len(sol.t_events[0]):raise RuntimeError("surface/integration guard at "+m.utc(sol.t[-1]))
    return sol
def continuous(fm,lo,hi,anchor,state,burns):
    assert lo<=anchor<burns[0]["start"] and burns[-1]["end"]<hi
    parts=[];y=state.copy();cur=anchor
    if anchor>lo:parts.append((lo,anchor,leg(fm,anchor,lo,state).sol,"unpowered"))
    for ev in burns:
        r=leg(fm,cur,ev["start"],y);parts.append((cur,ev["start"],r.sol,"unpowered"));y=r.y[:,-1]
        for a,b,c in ev["pieces"]:
            r=leg(fm,a,b,y,(a,b,c[6]));parts.append((a,b,r.sol,ev["name"]));y=r.y[:,-1]
        cur=ev["end"]
    r=leg(fm,cur,hi,y);parts.append((cur,hi,r.sol,"unpowered"))
    def sample(t):
        for a,b,fn,name in parts:
            if a-.0001<=t<=b+.0001:return fn(np.clip(t,a,b)),name
        raise ValueError(t)
    return sample
def correction(fm,e):
    # Calibrate *only* the short executed burn against NAV states at its own two ends.
    # Six smooth force moments, no coast corrections and no translational-state resets.
    for j,(a,b,c) in enumerate(e["pieces"]):
        d=b-a;co=c[6].copy();m0=e["mass_start"];s=np.r_[m.nav(a),m0]
        initial=co.copy()
        for _ in range(3):
            pred=leg(fm,a,b,s,(a,b,co)).y[:,-1];err=m.nav(b)-pred[:6]
            mm=.5*(s[6]+pred[6])*1000.
            co[0]+=mm*err[3:]/d
            co[1]+=-6*mm*(err[:3]-.5*d*err[3:])/(d*d)
        if np.max(np.abs(co-initial))>0.08*e["mean_thrust_N"]:raise ValueError("effective force correction not supported: "+e["name"])
        c[6]=co
        pred=leg(fm,a,b,s,(a,b,co)).y[:,-1];diff=m.nav(b)-pred[:6]
        e.setdefault("local_checks",[]).append({"pos_km":m.norm(diff[:3]),"vel_ms":m.norm(diff[3:])*1000,
            "max_coefficient_change_N":float(np.abs(co-initial).max())})
    return e
def burn_summary(e):return {**{k:v for k,v in e.items() if k!="pieces"},"start_utc":m.utc(e["start"]),"end_utc":m.utc(e["end"])}
def orbit_events(f,t0,t1):
    # Root solve every peri/apo instead of inferring period from a single osculating state.
    g=np.arange(t0,t1,600.);g=np.r_[g,t1]; vv=[float(np.dot((y:=f(t)[0])[:3],y[3:6])) for t in g]
    out=[]
    for a,b,v,w in zip(g,g[1:],vv,vv[1:]):
        if v*w>=0:continue
        te=brentq(lambda t:float(np.dot((y:=f(t)[0])[:3],y[3:6])),a,b);y=f(te)[0];r=y[:3];h=np.cross(r,y[3:6]);mat=mars_rotation_matrix(m.jd(te))
        out.append({"type":"peri" if v<0 else "apo","t":te,"utc":m.utc(te),"ellipsoid_height_km":float(m.spice.nearpt(mat@r,R_MARS,R_MARS,R_MARS*(1-F_MARS))[1]),
                    "incl_deg":float(np.degrees(np.arccos(np.clip(np.dot(mat[2],h)/m.norm(h),-1.,1.))))})
    return out
def baseline(t):
    if not hasattr(baseline,"cache"):
        with m.RECON.open(encoding="utf-8") as fp:rows=list(csv.DictReader(fp))
        baseline.cache=(np.array([(float(x["jd_tdb"])-m.D0)*m.S for x in rows]),np.array([[float(x[k]) for k in KEYS[:6]] for x in rows]))
    ts,ys=baseline.cache
    if t<ts[0] or t>ts[-1]:return None
    return np.array([np.interp(t,ts,ys[:,i]) for i in range(6)])
def score(sim,ts,ref,burns,blockstart):
    vals=np.stack([sim(t)[0] for t in ts]);d=vals[:,:6]-ref;p=np.linalg.norm(d[:,:3],axis=1);v=np.linalg.norm(d[:,3:],axis=1)*1000
    mask=np.ones(len(ts),bool)
    for e in burns:mask&=~((ts>=e["start"]-2)&(ts<=e["end"]+2))
    # Start is explicitly later than all state/atmosphere training. Future burns are
    # local exogenous maneuver calibrations. Also score a complete uninterrupted coast.
    mask&=ts>=blockstart
    groups={"whole_span_all_epochs":np.ones(len(ts),bool),"heldout_time_blocks":mask,
            "final_unbroken_coast":mask&(ts>burns[-1]["end"]+2)}
    return {k:m.metrics(p,v,x) for k,x in groups.items() if x.sum()},vals,p,v,mask
def selected(ref_file,kind):
    if kind==PRE:
        lo=m.END;hi=sec("2014-10-04T18:01:02.142Z")
        ts=np.arange(lo,hi,3600.);return lo,hi,ts,np.stack([m.nav(t) for t in ts])
    ts,ref=ref_science();return ts[0],ts[-1],ts,ref

def solve_stage(kind,acc,advanced=True,joined=False,coast_fit=False):
    lo,hi,ts,ref=selected(None,kind)
    with (m.ROOT/"hpop/outputs/maven_arrival_replay/hourly.csv").open(encoding="utf-8") as fp:last=list(csv.DictReader(fp))[-1]
    fm=Dynamics(acc if kind==SCI else None,advanced=advanced)
    if kind==PRE:
        anchor=lo if joined else sec("2014-09-27T21:15:00Z");mass=float(last["mass_kg"])
        state=np.array([float(last[k]) for k in KEYS]) if joined else np.r_[m.nav(anchor),mass]
        pars=[("PRM1","2014-09-27T21:37:00Z",1800),("PRM2","2014-10-02T21:30:00Z",1800)]
        # An independent pre-PRM1 off-grid state is used for this alternative; local
        # burn profiles are fitted at their own times only. Withhold all unpowered
        # score epochs including both post-PRM1 and final post-PRM2 blocks.
        held=lo
    else:
        anchor=sec("2014-11-17T17:13:00Z");mass=acc["mass_kg"];state=np.r_[m.nav(anchor),mass]
        pars=[("OTM272","2014-11-19T01:29:00Z",900)];held=sec("2014-11-18T00:00:00Z")
    burns=[]
    for name,et,window in pars:
        ev=fired(fm,name,et,window,mass);mass=ev["mass_end"]
        if advanced and name!="OTM272":correction(fm,ev)
        burns.append(ev)
    sim=continuous(fm,lo,hi,anchor,state,burns)
    met,vals,p,v,hold=score(sim,ts,ref,burns,held)
    return dict(fm=fm,sim=sim,lo=lo,hi=hi,ts=ts,ref=ref,burns=burns,anchor=anchor,
                state=state,metrics=met,vals=vals,p=p,v=v,hold=hold)
def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument("--fetch",action="store_true");ap.add_argument("--publish-web",action="store_true")
    ap.add_argument("--stage",choices=("PRM","SCI","both"),default="both");ap.add_argument("--out",type=Path,default=OUT)
    args=ap.parse_args();out=args.out.resolve();out.mkdir(parents=True,exist_ok=True);os.chdir(m.ROOT);inputs(args.fetch);acc=atmos_fit()
    for kind in ([PRE,SCI] if args.stage=="both" else [args.stage]):
        print(kind,acc,flush=True)
        if kind==SCI:
            from maven_staged_diagnostics import fit_drag
            factor,drag_fit=fit_drag(acc)
            run_acc={**acc,"rho180_kg_m3":factor*acc["rho180_kg_m3"]}
        else:
            run_acc=acc;drag_fit=None
        trial=solve_stage(kind,run_acc,advanced=True)
        trial["drag_calibration"]=drag_fit
        s=trial
        print(kind,s["metrics"],[burn_summary(e) for e in s["burns"]],flush=True)
        events=orbit_events(s["sim"],s["lo"],s["hi"]); print("events",[(q["utc"],q["ellipsoid_height_km"],q["incl_deg"]) for q in events if q["type"]=="peri"][-3:],flush=True)
        # Products implemented in the companion report module, preserving legacy and
        # accepted arrival variants. Only explicitly requested publication mutates WebUI.
        from maven_staged_products import deliver
        deliver(kind,acc,s,events,out,args.publish_web)
if __name__=="__main__":main()
