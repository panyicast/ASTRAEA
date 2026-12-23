"""Reconstruct historical Venus-centered VEX arcs; see --help. No network needed."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import sys
from contextlib import ExitStack

import numpy as np
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicHermiteSpline

DAY = 86400.
RADIUS = 6051.8
G0 = 9.80665
ESA = "https://sci.esa.int/documents/34571/36233/1567256615180-GroundWeb.pdf"
NAIF = "https://naif.jpl.nasa.gov/pub/naif/VEX/kernels/spk/aareadme.txt"
KDIR = "https://spiftp.esac.esa.int/data/SPICE/VENUS-EXPRESS/kernels/spk/"
# Conservative fixed UTC calibration windows enclosing peaks in the SPK. These
# are NOT asserted command start/stop times. ESA SP-1295 Table 2 values in SI.
EVENTS = [
 ("VOI","04-11T07:07","04-11T08:02",1251.590,3163,319),
 ("PCM-A","04-15T18:25","04-15T18:35",5.806,504,290),
 ("ALM-1","04-20T08:04","04-20T08:15",200.300,529,319),
 ("ALM-2","04-23T16:54","04-23T17:02",105.320,343,319),
 ("ALM-3","04-26T22:00","04-26T22:14",9.165,670,290),
 ("ALM-4","04-30T00:42","04-30T00:54",8.035,603,290),
 ("ALM-5","05-03T01:20","05-03T01:26",1.952,233,290),
 ("PCM-B","05-06T13:25","05-06T13:32",3.101,301,290),
]
def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def dump(path,data):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False)+"\n",encoding="utf8")
def rms(x):
    return float(np.sqrt(np.mean(x*x)))
def utc(short):
    return "2006-"+short+":00Z"

class Replay:
    def __init__(self,root,stack):
        self.root=root
        h=root/"hpop"; data=h/"data"; self.refdir=data/"flight_ephem/venus_express"
        sys.path[:0]=[str(h/"src"),str(self.refdir)]
        from lunar_hpop.time_frames import utc_to_jd_tdb, jd_tdb_to_utc_iso
        from lunar_hpop.constants import GM_VENUS
        from lunar_hpop.venus_missions import VENUS_POLE_HAT
        from lunar_hpop.ephemeris import DE440Ephemeris
        from lunar_hpop.forces import SpacecraftConfig, ForceModelConfig,HPOPForceModel
        from lunar_hpop.gravity import SphericalHarmonicsGravity
        from spk_reader import SimpleSPKReader
        self.J,self.U,self.mu,self.pole=utc_to_jd_tdb,jd_tdb_to_utc_iso,GM_VENUS,VENUS_POLE_HAT
        self.inputs=[self.refdir/n for n in ("ORVV_T19_060409211524_00039.BSP","ORVV_T19_060501000000_00048.BSP")]
        self.ss=[stack.enter_context(SimpleSPKReader(f)) for f in self.inputs]
        self.meta=[s.segments_info()[0] for s in self.ss]
        for s,info in zip(self.ss,self.meta):
            if len(s.segments_info())!=1 or [info[k] for k in ("target","center","frame","type")]!=[-248,299,1,19]:
                raise ValueError("Not geometric VEX-from-Venus J2000 SPK Type 19")
        self.jd0=self.meta[0]["start_jd"]
        self.Ut=lambda t:self.U(self.jd0+t/DAY)
        self.T=lambda short:(self.J(utc(short))-self.jd0)*DAY
        legacy=h/"outputs/trajectories/VENUS_EXPRESS_full.csv"
        names=[f"{a}_target_km" for a in "xyz"]+[f"v{a}_target_kms" for a in "xyz"]
        with legacy.open(encoding="utf8") as f: rows=list(csv.DictReader(f))
        ts=np.array([(float(q["jd_tdb"])-self.jd0)*DAY for q in rows])
        state=np.array([[float(q[k]) for k in names] for q in rows])
        self.lt,idx=np.unique(ts,return_index=True)
        self.mass=np.array([float(r["mass_kg"]) for r in rows])[idx]
        self.legacy=CubicHermiteSpline(self.lt,state[idx,:3],state[idx,3:])
        self.old_burns={p:next(q["epoch_utc"] for q in rows if q["phase"]==p) for p in sorted({q["phase"] for q in rows if q["phase"].startswith("finite_burn")})}
        bsp=data/"ephemeris/de440s.bsp";grav=data/"gravity/venus_gravity.json"
        self.inputs.extend([legacy,bsp,grav])
        eph=stack.enter_context(DE440Ephemeris(bsp));eph.preload_helio_window(self.jd0-1,self.jd0+40,dt_days=.05)
        sc=SpacecraftConfig(area_m2=10.5,cr=1.35,cd=2.2,dry_mass_kg=666)
        cfg=ForceModelConfig(central_body="venus",use_venus_drag=True,adaptive_harmonics=False)
        self.fm=HPOPForceModel(eph,None,None,sc,cfg,venus_gravity=SphericalHarmonicsGravity.from_json(grav))
        self.rows=[]
        for tab in ("ref_vex_venus_apr2006_30m.csv","ref_vex_venus_may2006_30m.csv"):
            with (self.refdir/tab).open(encoding="utf8") as f:
                for q in csv.DictReader(f):
                    t=(float(q["jd_tdb"])-self.jd0)*DAY
                    if t>=0 and t<=self.lt[-1]:self.rows.append((t,tab))
            self.inputs.append(self.refdir/tab)
    def spk(self,t):
        jd=self.jd0+t/DAY
        i=int(jd>=self.meta[1]["start_jd"])
        if not self.meta[i]["start_jd"]-1e-10<=jd<=self.meta[i]["end_jd"]+1e-10:
            raise ValueError("out of SPK coverage")
        r,v,_=self.ss[i].state_at_jd(jd,-248)
        return np.r_[r,v]
    def accel(self,t,y,m):
        return self.fm.acceleration(self.jd0+t/DAY,y[:3],y[3:6],m)
    def bins(self,ev,mass,bin_width):
        name,b,e,dv,duration,isp=ev;a,z=self.T(b),self.T(e)
        # Split at kernel mini-segment boundaries as well as uniform <=bin_width.
        # Estimate effective inertial thrust from the SPK velocity increment
        # minus the Simpson-integrated modeled external acceleration. Apply
        # constant force over each finite interval; states remain continuous.
        s=self.ss[int(self.jd0+a/DAY>=self.meta[1]["start_jd"])]
        pts=(s._load_type19_index(0)[2]/DAY+2451545.-self.jd0)*DAY
        cuts=np.unique(np.r_[a,pts[(pts>a)&(pts<z)],z]); knots=[a]
        for p,q in zip(cuts[:-1],cuts[1:]):
            knots.extend(np.linspace(p,q,1+max(1,int(math.ceil((q-p)/bin_width))))[1:])
        m0=mass; rows=[];total=0.;peak=0.;first=None;last=None
        for a,z in zip(knots[:-1],knots[1:]):
            dt=z-a;mid=(a+z)/2
            # Never turn a stitched navigation-solution jump at a boundary into thrust.
            # Estimate each bin strictly from its own side of the boundary.
            eps=min(0.02,dt/20)
            lo,hi=a+eps,z-eps
            x,y,w=[self.spk(t) for t in (lo,mid,hi)]
            actual_dt=(self.jd0+hi/DAY-(self.jd0+lo/DAY))*DAY
            dv_vec=dt*((w[3:]-x[3:])/actual_dt-(self.accel(lo,x,mass)+4*self.accel(mid,y,mass)+self.accel(hi,w,mass))/6)
            mag=np.linalg.norm(dv_vec)*1000
            exhaust=isp*G0
            used=-mass*np.expm1(-mag/exhaust)
            thrust=used*exhaust/dt
            F=thrust*dv_vec/np.linalg.norm(dv_vec) if mag>0 else np.zeros(3)
            rows.append((a,z,name,F,isp));peak=max(peak,float(thrust));total+=mag;mass-=used
            if mag/dt>0.003:
                if first is None:first=a
                last=z
        return rows,dict(id=name,calibration_start_utc=self.Ut(knots[0]),calibration_end_utc=self.Ut(knots[-1]),source_dv_ms=dv,source_duration_s=duration,effective_dv_ms=float(total),equivalent_peak_thrust_N=peak,starting_mass_kg=m0,ending_mass_kg=mass,effective_isp_s=isp,first_active_bin_utc=self.Ut(first) if first else None,last_active_bin_utc=self.Ut(last) if last else None)

    def reference_features(self,start,end):
        aps={"peri":[],"apo":[]}
        def rad(t):
            y=self.spk(t);return np.dot(y[:3],y[3:])
        xx=np.r_[np.arange(start,end,1800.),end];rr=[rad(t) for t in xx]
        for a,b,r1,r2 in zip(xx[:-1],xx[1:],rr[:-1],rr[1:]):
            if r1*r2>=0:continue
            t=brentq(rad,a,b,xtol=.0002)
            r,v=np.split(self.spk(t),2);h=np.cross(r,v)
            aps["peri" if r1<0 else "apo"].append(dict(t=t,utc=self.Ut(t),altitude_km=float(np.linalg.norm(r)-RADIUS),inclination_deg=float(np.degrees(np.arccos(np.dot(h,self.pole)/np.linalg.norm(h))))))
        return aps
    def jumps(self,end):
        events=[]
        for k,s in enumerate(self.ss):
            times=(s._load_type19_index(0)[2]/DAY+2451545.-self.jd0)*DAY
            for t in times[1:-1]:
                if t>end:break
                h=.01;l=self.spk(t-h);r=self.spk(t+h)
                dp=float(np.linalg.norm(r[:3]-l[:3]-h*(l[3:]+r[3:])))
                dv=float(1000*np.linalg.norm(r[3:]-l[3:]-2*h*self.accel(t,l,1000)))
                if dp>.1 or dv>.2:
                    events.append(dict(utc=self.Ut(t),km=dp,ms=dv))
        return events
    def coast_extension(self):
        # Frozen commissioning solution: no further state or force calibration.
        # These new epochs have no legacy coverage: do not invent a baseline.
        start=self.T("05-07T00:00");edge=self.lt[-1]
        dates=edge+np.arange(1,337)*1800.
        m=np.interp(start,self.lt,self.mass);y=self.spk(start)
        def rhs(t,x):return np.r_[x[3:6],self.accel(t,x,m)]
        h=solve_ivp(rhs,(start,dates[-1]),y,method="DOP853",rtol=2e-11,atol=[2e-8]*3+[2e-12]*3,max_step=1800.,t_eval=dates)
        if not h.success:raise RuntimeError(h.message)
        ref=np.array([self.spk(t) for t in dates]);diff=h.y.T-ref
        dr=np.linalg.norm(diff[:,:3],axis=1);dv=np.linalg.norm(diff[:,3:],axis=1)*1000
        return dict(description="Frozen 7 May coast prior and forces extended forward without a new navigation anchor; 7 new days after the legacy trajectory stops. Same ESA orbit solution, new epochs, not independent tracking.",n=len(dates),start_utc=self.Ut(dates[0]),end_utc=self.Ut(dates[-1]),pos_rmse_km=rms(dr),vel_rmse_ms=rms(dv),pos_max_km=float(max(dr)),vel_max_ms=float(max(dv)),baseline=None)
    def run(self,key,start,end,out,events,bin_width):
        y0=np.r_[self.spk(start),np.interp(start,self.lt,self.mass)]
        grids=np.unique(np.r_[start,[t for t,_ in self.rows if start<t<=end],end]); labels=np.full(len(grids),"coast",dtype=object)
        states=np.full((len(grids),7),np.nan)
        used=[]; schedule=[]; cur=start;m=y0[-1]; calibration=np.zeros(len(grids),bool)
        for ev in events:
            bins,report=self.bins(ev,m,bin_width)
            schedule.append((cur,bins[0][0],"coast",None,None))
            schedule.extend(bins);cur=bins[-1][1];m=report["ending_mass_kg"];used.append(report)
            calibration|=(grids>=bins[0][0])&(grids<=cur)
        schedule.append((cur,end,"coast",None,None))
        y=y0.copy();peri=[];apo=[]
        def indicator(t,y):return np.dot(y[:3],y[3:6])
        def collect(t,x):
            r,v=x[:3],x[3:6]; h=np.cross(r,v)
            return dict(t=float(t),utc=self.Ut(t),altitude_km=float(np.linalg.norm(r)-RADIUS),inclination_deg=float(np.degrees(np.arccos(np.clip(np.dot(h,self.pole)/np.linalg.norm(h),-1,1)))))
        for a,z,name,F,isp in schedule:
            if z<=a:continue
            def rhs(t,x):
                acc=self.accel(t,x,x[6])
                if F is None:return np.r_[x[3:6],acc,0.]
                return np.r_[x[3:6],acc+F/(1000*x[6]),-np.linalg.norm(F)/(G0*isp)]
            h=solve_ivp(rhs,(a,z),y,method="DOP853",rtol=2e-11,atol=[2e-8]*3+[2e-12]*3+[2e-9],max_step=1800.,dense_output=True,events=indicator)
            if not h.success:raise RuntimeError(h.message)
            hit=(grids>=a)&(grids<=z)
            if np.any(hit): states[hit]=h.sol(grids[hit]).T;labels[hit]=name
            for t,x in zip(h.t_events[0],h.y_events[0]):
                radial2=np.dot(x[3:6],x[3:6])+np.dot(x[:3],rhs(t,x)[3:6])
                which=peri if radial2>0 else apo
                if not which or abs(which[-1]["t"]-t)>1:which.append(collect(t,x))
            y=h.y[:,-1]
        if not np.isfinite(states).all():raise ValueError("unpopulated trajectory")
        ref=np.array([self.spk(t) for t in grids]);old=np.c_[self.legacy(grids),self.legacy(grids,1)]
        pe=np.linalg.norm(states[:,:3]-ref[:,:3],axis=1);ve=np.linalg.norm(states[:,3:6]-ref[:,3:],axis=1)*1000
        po=np.linalg.norm(old[:,:3]-ref[:,:3],axis=1);vo=np.linalg.norm(old[:,3:]-ref[:,3:],axis=1)*1000
        mask=(~calibration)&(grids>start+0.001)
        def score(mask):
            return dict(n=int(mask.sum()),pos_rmse_km=rms(pe[mask]),vel_rmse_ms=rms(ve[mask]),baseline_pos_rmse_km=rms(po[mask]),baseline_vel_rmse_ms=rms(vo[mask]),pos_max_km=float(max(pe[mask])),vel_max_ms=float(max(ve[mask])))
        scores=score(mask);by_phase={}
        edges=[start]+[self.T(ev[2]) for ev in events]+[end]
        for i,(a,z) in enumerate(zip(edges[:-1],edges[1:])):
            ix=mask&(grids>a)&(grids<=z)
            if ix.any():by_phase[self.Ut(a)+" to "+self.Ut(z)]=score(ix)
        idxs=[p for p in peri if p["t"]>=self.T("05-07T00:00")]
        thermal=all(250<=p["altitude_km"]<=400 for p in idxs) if idxs else None
        periods=[(q["t"]-p["t"])/3600 for p,q in zip(idxs[:-1],idxs[1:])]
        s=dict(id=key,start_utc=self.Ut(start),end_utc=self.Ut(end),initial_mass_source="interpolated legacy mass, engineering assumption, not telemetry",
               state_initializations=1,midarc_state_resets=0,calibration="SPK initial state; effective event thrust histories only in the explicitly listed UTC windows. No coast fitting.",
               initial_mass_kg=y0[-1],final_mass_kg=y[-1],mass_nonincreasing=bool(np.all(np.diff(states[:,6])<1e-7)),above_dry_mass=bool(states[:,6].min()>666),
               global_score=scores,phase_scores=by_phase,periapsides=peri,apoapsides=apo,post_May7_complete_periapsis_periods_h=periods,post_May7_all_computed_periapsides_in_250_to_400_km=thermal,events=used,holdout_definition="All available reference-export epochs and terminal epoch outside inclusive maneuver calibration windows, except initial epoch. No state or thrust fitting on the coast epochs. Stage selection was exploratory; these are out-of-calibration epochs from the same navigation product, not independent orbit determination. Same dates, target, frame, and metrics for the frozen legacy trajectory (cubic Hermite) and current variant. Some phases are scored with an independent navigation-conditioned start; they are not spliced together.")
        fn="VENUS_EXPRESS_"+key+".csv";base="hpop/outputs/venus_express_arc_replay" if key in ("arrival_lowering","trim_orbits") else "webui/data/model_variants";p=out/base/fn;p.parent.mkdir(parents=True,exist_ok=True)
        with p.open("w",newline="",encoding="utf8") as f:
            w=csv.writer(f);w.writerow(["jd_tdb","epoch_utc","phase","outside_calibration","x_vci_km","y_vci_km","z_vci_km","vx_vci_kms","vy_vci_kms","vz_vci_kms","mass_kg","position_error_km","velocity_error_ms","baseline_position_error_km","baseline_velocity_error_ms"])
            for i,t in enumerate(grids):w.writerow([f"{self.jd0+t/DAY:.12f}",self.Ut(t),labels[i],int(mask[i]),*states[i],pe[i],ve[i],po[i],vo[i]])
        s["reference_apsides"]=self.reference_features(start,end)
        s["trajectory_sha256"]=digest(p)
        return s,fn

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--root",type=Path,default=Path(__file__).resolve().parents[2]);p.add_argument("--output-root",type=Path,help="optional independent output tree");args=p.parse_args()
    root=args.root.resolve();out=args.output_root or root
    summary_path="hpop/outputs/venus_express_arc_replay/summary.json"
    with ExitStack() as stack:
        run=Replay(root,stack);summ=[];variants=[]
        first_apo=run.reference_features(run.T("04-23T17:02"),run.T("04-24T17:00"))["apo"][0]["t"]
        jobs=[
            ("arrival_lowering",0.,run.lt[-1],EVENTS,"捕获、降轨至投运","Capture, lowering and commissioning"),
            ("arrival_voi",0.,run.T("04-12T00:00"),EVENTS[:1],"抵达与轨道捕获","Approach and orbit insertion"),
            ("capture_orbit",run.T("04-11T08:02"),run.T("04-20T08:04"),EVENTS[1:2],"捕获轨道与首次近金点控制","Capture orbit and first periapsis control"),
            ("major_lowering",run.T("04-20T08:04"),first_apo,EVENTS[2:4],"两次主发动机降轨","Two main-engine lowering maneuvers"),
            ("trim_orbits",run.T("04-23T17:02"),run.T("05-07T00:00"),EVENTS[4:],"后续四次调轨","Four final orbit adjustments"),
            ("final_adjustments",first_apo,run.T("05-07T00:00"),EVENTS[4:],"远金点起算的四次最终调轨","Four final adjustments from first post-lowering apoapsis"),
            ("commissioning_coast",run.T("05-07T00:00"),run.lt[-1],[],"最终轨道投运滑行","Final-orbit commissioning coast"),
        ]
        for key,a,b,events,zh,en in jobs:
            s,fn=run.run(key,a,b,out,events,20.)
            print(key,s["global_score"],[round(e["effective_dv_ms"],2) for e in s["events"]],flush=True)
            summ.append(s);score=s["global_score"]
            if key in ("arrival_lowering","trim_orbits"):
                s["role"]="diagnostic_only_not_selected"
                continue
            s["role"]="separately_initialized_stage"
            s["comparison_to_local_ESA_events"]=[{"id":e["id"],"effective_minus_published_dv_ms":e["effective_dv_ms"]-e["source_dv_ms"]} for e in s["events"]]
            post=[r for r in s["periapsides"] if r["t"]>=run.T("05-07T00:00")]
            physical_en=("Modeled periapsis heights after 7 May: %.2f–%.2f km; ESA operational thermal-design band 250–400 km. "%(min(p["altitude_km"] for p in post),max(p["altitude_km"] for p in post))) if post else ""
            physical_zh=("5 月 7 日后模型近金点 %.2f–%.2f km；ESA 热设计运行区间 250–400 km。"%(min(p["altitude_km"] for p in post),max(p["altitude_km"] for p in post))) if post else ""
            variants.append(dict(id=key,title_zh="金星快车 · "+zh,title_en="Venus Express · "+en,start_utc=s["start_utc"],end_utc=s["end_utc"],
                  method_zh="单个 ESA 导航初值，金星 6×6 引力、DE440s 第三体、光压、阻力、相对论；"+(f"{len(events)} 次 ESA 机动窗口内估计等效推力与推进剂消耗，滑行段不重置。" if events else "不加推力、不重置，不拟合后续历元。"),
                  method_en="One ESA navigation state, Venus 6×6 gravity, DE440s tides, SRP, drag, relativity; "+(f"{len(events)} window-local finite-thrust histories and variable mass; no coast resets." if events else "no thrust, no reset and no fitted future states."),
                  holdout_n=score["n"],**{k:score[k] for k in ("pos_rmse_km","vel_rmse_ms","baseline_pos_rmse_km","baseline_vel_rmse_ms")},
                  criteria_zh=physical_zh+(("第一圈略低于运行区间，导航参考同样如此；不判为全段达标。" if s["post_May7_all_computed_periapsides_in_250_to_400_km"] is False else "") if post else "阶段核对 ESA 点火日、速度增量及 SPK 拱点；非机构验收。"),
                  criteria_en=physical_en+(("First periapsis lies just below this band in both model and reference; not an all-pass." if s["post_May7_all_computed_periapsides_in_250_to_400_km"] is False else "") if post else "Checks against ESA burn dates and delta-V, and SPK apsides; not an agency certification."),
                  limits_zh="独立导航初值重建，非独立测轨；无全任务验收或自定 RMSE 合格线。"+("推力从机动窗口星历反演，并非遥测。" if events else "仅投运段，不能验证入轨与调轨。"),
                  limits_en="Navigation conditioned, not an independent tracking solution or a mission-wide pass; no arbitrary RMSE threshold. "+("Effective thrust from event-window orbit data, not telemetry." if events else "Commissioning only; cannot validate insertion or lowering."),
                  summary_path=summary_path,trajectory_url="data/model_variants/"+fn))
        dump(out/summary_path,dict(mission_id="VENUS_EXPRESS",kernel_source=KDIR,kernel_catalog=NAIF,kernel_source_note="ORVV reconstructed historical orbit products, not final end-of-mission ORVM; spacecraft target relative to Venus, no light-time or aberration.",kernel_segments=run.meta,output_frame="Venus mass center (299), inertial SPICE J2000 (frame 1), km and km/s; simulation TDB seconds; labels UTC.",esa_operations_source=ESA,esa_operations_reference="ESA SP-1295, Table 2 (executed manoeuvres, final orbit 24 h / 90 degrees, reported 249 x 66582 km) and section 3.5 (orbit period strategy, operational periapsis maintained within 250–400 km). These are not position/velocity RMSE thresholds; an early periapsis outside band is reported, not waived.",legacy_diagnosis="Legacy maneuver sequence lacks the 15 April periapsis-control maneuver and schedules lowering at successive modeled apsides, not historical times. Similar final osculating elements do not constrain phase. Compare first stored burn rows (not ignition) and calibrated intervals. Same-date legacy computed with cubic Hermite; the old arc-wide report uses linear interpolation.",significant_reference_splices=run.jumps(run.lt[-1]),splice_screen="0.02 s two-sided differences across kernel mini-segments, removing expected physical motion. Listing shows >0.1 km or >0.2 m/s, descriptive screen only; no splice is imposed as a change of simulated state/velocity. Thrust inferred from strictly interior bins only.",legacy_first_stored_burn_utc=run.old_burns,inputs_sha256={str(f.relative_to(root)).replace(chr(92),"/"):digest(f) for f in run.inputs},force_model="Existing HPOP, with the MGNP180U 6x6 coefficients explicitly supplied, IAU Venus rotation, DE440s, eclipse-aware radiation and project area/Cr/Cd with modeled mass. Small off-window attitude control forces, empirical accelerations, solar weather and variable area not identified; neglecting them can cause phase drift.",calibration_resolution="20 s max; also split on ORVV interpolation boundaries. Effective force vector from SPK velocity increment minus Simpson gravity/other external acceleration integral, converted to piecewise-constant N using assumed Isp and rocket equation. Coasts do not read spacecraft reference states. This is a navigation-product-conditioned replay, not measured thrust.",diagnostics="The unspliced full arrival_lowering run did not improve position accuracy: do not use it as the nominal product. The immediate post-ALM-2 seed is also documented, not promoted. An independently seeded variant at the first post-ALM-2 apoapsis avoids initializing at high curvature. The full set of published stages is not joined and their holdout counts overlap; no combined RMSE or pass is implied.",frozen_out_of_range_extension=run.coast_extension(),arcs=summ,reproduction="From checkout: hpop/.venv/Scripts/python.exe hpop/scripts/replay_venus_express_arcs.py"))
        dump(out/"webui/data/model_variants/VENUS_EXPRESS.json",dict(schema_version=1,mission_id="VENUS_EXPRESS",variants=variants))
if __name__=="__main__":main()
