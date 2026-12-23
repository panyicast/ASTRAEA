"""ExoMars TGO ONLY. Single forward integration through the historic MOI and waiting orbits.
This is research diagnostic output, not a full-mission trajectory. No state resets or sampling of the spacecraft
kernel as dynamics. --root ASTRAEA, --inputs frozen reference and spacecraft body axis; --out separate test tree.
"""
from pathlib import Path
import argparse,csv,hashlib,json,sys,subprocess
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares
from jplephem.spk import SPK
P=argparse.ArgumentParser();P.add_argument("--root",type=Path,required=True);P.add_argument("--inputs",type=Path,default=Path(__file__).parent/"inputs");P.add_argument("--out",type=Path,default=Path(__file__).parent);P.add_argument("--refit",action="store_true",help="repeat seven-point parameters estimation");arg=P.parse_args()
repo=arg.root.resolve();hp=repo/"hpop";si=arg.inputs.resolve();out=arg.out.resolve();out.mkdir(parents=True,exist_ok=True)
sys.path[:0]=[str(hp/"src"),str(hp/"scripts")];from exomars_tgo_capture_coast import read_ref,load_gravity,score,read_legacy
from lunar_hpop.gravity import SphericalHarmonicsGravity
from lunar_hpop.time_frames import utc_to_jd_tdb as jutc,jd_tdb_to_utc_iso as utc,mars_rotation_matrix as rot
from lunar_hpop.constants import AU_KM,GM_SUN,GM_EARTH,GM_MOON,GM_JUPITER,GM_VENUS,R_EARTH,R_MOON,R_MARS,R_SUN
DAY=86400.;n=np.linalg.norm
rf=si/"moi_ref_60s.txt";wf=si/"waiting_ref_3h.txt";axis=si/"moi_fd_axes_5s.csv";jm,y=read_ref(rf);jw,yw=read_ref(wf)
base=jm[0];end=(jw[-1]-base)*DAY;t=np.round((jm-base)*DAY,3);tw=np.round((jw-base)*DAY,3)
assert len(t)==601 and np.all(np.diff(t)==60) and np.all(tw>t[-1])
shared=hp/"data/flight_ephem/maven/naif_rec";gfile=shared/"GMM2B.cof";gt=load_gravity(gfile,SphericalHarmonicsGravity);de=hp/"data/ephemeris/de440s.bsp";mars=shared/"mar097s.bsp"
v=np.loadtxt(axis,delimiter=",",skiprows=1);ty=v[:,0]-(base-2451545.)*DAY;assert np.allclose(np.diff(ty),5,atol=1e-5) and len(ty)==1741
att=CubicSpline(ty,v[:,1:].reshape(-1,3,3),axis=0,extrapolate=False)
mu=np.array([GM_SUN,GM_EARTH,GM_MOON,GM_VENUS,GM_JUPITER,0.0007087,0.00009615])[:,None]
de440=SPK.open(str(de));mk=SPK.open(str(mars))
nodes=np.arange(-14400,end+18000,7200.);jd=base+nodes/DAY
def sg(k,i,j,jd):pos,vel=k[i,j].compute_and_differentiate(jd);return np.c_[pos[:3].T,vel[:3].T/DAY]
def msstate(jd):return sg(de440,0,4,jd)+sg(mk,4,499,jd)
marsb=msstate(jd);earthb=sg(de440,0,3,jd)+sg(de440,3,399,jd);moonb=sg(de440,0,3,jd)+sg(de440,3,301,jd);sunb=sg(de440,0,10,jd)
ext=[sunb,earthb,moonb,sg(de440,0,2,jd),sg(de440,0,5,jd)]
ep=CubicSpline(nodes,np.stack([a[:,:3]-marsb[:,:3] for a in ext],axis=1),axis=0)
fine=np.arange(-14400,end+15000,240.);jf=base+fine/DAY;off=mk[4,499].compute(jf)[:3];mo=CubicSpline(fine,np.stack([(mk[4,i].compute(jf)[:3]-off).T for i in (401,402)],axis=1),axis=0)
def illumination(r,s):
 rn=n(r);sd=n(s);ang=np.arccos(np.clip(r@s/rn/sd,-1,1));a=np.arcsin(R_SUN/sd);b=np.arcsin(min(1,R_MARS/rn))
 if ang>=a+b:return 1.
 if b>=ang+a:return 0.
 if a>=ang+b:return 1-(b/a)**2
 x=np.clip((ang**2+a*a-b*b)/(2*ang*a),-1,1);z=np.clip((ang**2+b*b-a*a)/(2*ang*b),-1,1)
 q=max(0.,(-ang+a+b)*(ang+a-b)*(ang-a+b)*(ang+a+b))
 return 1-(a*a*np.arccos(x)+b*b*np.arccos(z)-.5*np.sqrt(q))/(np.pi*a*a)
def gravity(s,Y,N):
 r=Y[:3];rn=n(r);a=-gt.gm*r/rn**3;bf=rot(base+s/DAY);a+=bf.T@gt.accel_perturbation(bf@r,degree_limit=N,adaptive=True)
 rb=np.vstack((ep(s),mo(s)));ds=rb-r
 a+=np.sum(mu*(ds/np.sum(ds*ds,1)[:,None]**1.5-rb/np.sum(rb*rb,1)[:,None]**1.5),axis=0)
 sol=r-rb[0];sd=n(sol); return a+illumination(r,sol)*4.56e-6*22*1.3/Y[6]/1000*AU_KM**2*sol/sd**3
# ESA engine 424 N; inherited engineering Isp 321 s, not measured. Actual mass/pressure telemetry is unavailable.
nom0=(jutc("2016-10-19T13:04:47Z")-base)*DAY;nom1=(jutc("2016-10-19T15:24:00Z")-base)*DAY
seed=y[0]
def run(par,stop,degree=12,maxstep=10800.,tight=False):
 actualm,slope,cy,cz,dt0,dt1=par; ti=nom0+dt0;to=nom1+dt1; vec=np.array([1.,cy,cz]);vec/=n(vec)
 assert ty[0]<=ti<to<=ty[-1]; parts=[]; now=np.r_[seed,actualm]; 
 for a,b,burn in [(0.,ti,False),(ti,to,True),(to,stop,False)]:
  if stop<=a:break
  b=min(b,stop)
  def ff(s,Y):
   acc=gravity(s,Y,degree);md=0.
   if burn:
    thrust=424*(1+slope*((s-ti)/(to-ti)-.5));mat=att(s);dire=mat@vec;dire/=n(dire);acc+=dire*thrust/Y[6]/1000;md=-thrust/(321*9.80665)
   return np.r_[Y[3:6],acc,md]
  sol=solve_ivp(ff,(a,b),now,method="DOP853",rtol=4e-12 if tight else 3e-11,atol=[3e-8]*3+[2e-12]*3+[1e-10],max_step=(min(240.,maxstep) if burn else maxstep),dense_output=True); assert sol.success,sol.message
  parts.append((a,b,sol.sol));now=sol.y[:,-1]
 def evaluate(times):
  q=np.atleast_1d(times);out=np.full((len(q),7),np.nan)
  for a,b,sol in parts:
   mask=(q>=a-0.0001)&(q<=b+0.0001)
   if mask.any():out[mask]=sol(np.clip(q[mask],a,b)).T
  assert np.isfinite(out).all();return out
 return evaluate
# Fit a single effective initial mass and thrust slope/cant/timing for the independently documented finite burn.
# Parameters shared through the WHOLE firing. No free kicks, per-epoch corrections or new events.
train=np.array([200,225,255,285,315,360,480]); assert len(np.unique(train))==7
# Weight pos and vel with a 600 s characteristic time; units comparable, not an acceptance threshold.
def residual(p):
 ans=run(p,t[train[-1]],degree=8)(t[train])[:,:6]-y[train]
 return np.c_[ans[:,:3],600*ans[:,3:]].ravel()
prior=np.array([3289.407,0.,0.,0.,0.,0.]);init=np.array([2820.,0.,0.,0.,0.,0.])
if (si/"fit_params.json").exists() and not arg.refit:
 p=np.array(json.loads((si/"fit_params.json").read_text())["parameters"]);mode="replay frozen sparse calibration"
else:
 # finite derivative with meaningful steps; default ~1e-8 s differences would numerically cancel at clock scale.
 st=np.array([.12,.0002,.00002,.00002,.14,.14])
 def jac(p):
  anchor=residual(p);return np.stack([(residual(p+st[i]*np.eye(6)[i])-anchor)/st[i] for i in range(6)],axis=1)
 fit=least_squares(residual,init,jac=jac,bounds=([2400,-.35,-.04,-.04,-30,-45],[3755,.35,.04,.04,30,45]),x_scale=[300,.1,.01,.01,15,15],max_nfev=13,ftol=3e-6,xtol=3e-6);p=fit.x;mode="seven sparse state pairs"
 print("fit",p,fit.cost,fit.nfev,flush=True)
(out/"fit_params.json").write_text(json.dumps({"parameters":list(p),"order":["initial_mass_kg_effective","linear_thrust_slope","body_cant_y_ratio","body_cant_z_ratio","ignition_offset_s","cutoff_offset_s"],"train_minutes_TDB_from_start":train.tolist()},indent=2)+"\n",encoding="utf-8")
mod=run(p,end+.01);new=mod(t);post=mod(tw)
short_convergence=score(run(p,t[-1]+.1,maxstep=120,tight=True)(t),new[:,:6])
# Control, not splicing: a separately initialized coast isolates the effect of the MOI boundary error.
# Use exactly the previously validated post-MOI seed at 16:00 TDB, not the end of any chosen holdout.
ix=360
assert utc(jm[ix])=="2016-10-19T15:58:51.817Z"
def ff_control(x,w):return np.r_[w[3:6],gravity(x,w,12),0.]
cn=solve_ivp(ff_control,(t[ix],end+.1),np.r_[y[ix],1909.246],method="DOP853",rtol=3e-11,atol=[3e-8]*3+[2e-12]*3+[1e-10],max_step=10800,dense_output=True);assert cn.success
control=cn.sol(tw).T
fp=np.loadtxt(si/"FPP008_holdout_geometry.csv",delimiter=",",skiprows=1)
assert len(fp)==len(jm)+len(jw) and np.allclose(fp[:,0],np.r_[jm,jw],rtol=0,atol=1.e-8)
narrow=np.loadtxt(si/"FPP008_join.csv",delimiter=",",skiprows=1)
ds=narrow[1,1:]-narrow[0,1:];dt=narrow[1,0]-narrow[0,0]
evidence=dict(source="FPP008, alternative ESA FD solution delivered 2017-01-21; coordinates -143 w.r.t. 499 J2000 using DE440s/MAR097s for origin conversion. Product not independent Doppler. Source switches Sun to Mars body center at 15:25:00.908 UTC. No correction fitted across this seam.",
position_join_km=float(n(ds[:3]-dt*(narrow[1,4:]+narrow[0,4:])*.5)),velocity_difference_ms=float(1000*n(ds[3:])),time_spacing_s=float(dt),FPP008_vs_Horizons_10h=score(fp[:len(jm),1:],y),FPP008_vs_Horizons_waiting=score(fp[len(jm):,1:],yw),continuous_model_vs_FPP008_waiting=score(post,fp[len(jm):,1:]))
nom=run(prior,t[-1]+.01)(t);hold=np.ones(len(t),bool);hold[np.r_[0,train]]=False
def stage(j1,j2):m=(jw>=jutc(j1))&(jw<jutc(j2));return score(post[m],yw[m]) if m.any() else {}
# Independent local physics validation using original post-MOI dataset (except calibration epochs) and later unseen dates.
cols=["epoch_utc","jd_tdb","phase","mass_kg"]+[a+"_eme2000_km" for a in "xyz"]+[a+"_eme2000_kms" for a in ("vx","vy","vz")]+[a+"_mci_km" for a in "xyz"]+[a+"_mci_kms" for a in ("vx","vy","vz")]+["r_earth_km","r_moon_km","r_mars_km","r_sun_km","calibration"]
jtail=np.arange(t[-1]+900,tw[-1]+1.,900.);jall=np.r_[jm,base+jtail/DAY]; tm=(jall-base)*DAY; YY=np.vstack([new,mod(jtail)]); mss=msstate(jall);es=sg(de440,0,3,jall)+sg(de440,3,399,jall);ls=sg(de440,0,3,jall)+sg(de440,3,301,jall);ss=sg(de440,0,10,jall)
traj=out/"DIAGNOSTIC_ONLY_moi_waiting.csv"
with traj.open("w",newline="",encoding="utf-8") as f:
 w=csv.writer(f);w.writerow(cols)
 for i,(j,Y) in enumerate(zip(jall,YY)):
  ge=Y[:6]+mss[i]-es[i];phase="mars_approach" if tm[i]<nom0+p[4] else ("finite_burn_moi" if tm[i]<nom1+p[5] else "mars_capture_orbit")
  w.writerow([utc(j),j,phase,Y[6],*ge,*Y[:6],n(ge[:3]),n(Y[:3]+mss[i,:3]-ls[i,:3]),n(Y[:3]),n(Y[:3]+mss[i,:3]-ss[i,:3]),int(i==0 or i in train)])
def sha(v):return hashlib.sha256(v.read_bytes()).hexdigest()
legacy=hp/"outputs/trajectories/EXOMARS_TGO_full.csv";ol,reason,_,oj,om,ab=read_legacy(legacy,jm);match=(reason=="")&hold
auditpath=repo/".agents/skills/spacecraft-trajectory-reconstruction/scripts/audit_trajectory.py"
a=subprocess.run([sys.executable,"-B",str(auditpath),str(traj),"--strict","--dry-mass","1270.3","--json"],capture_output=True);print("audit",a.returncode,flush=True)
aj=json.loads(a.stdout.decode("utf-8",errors="replace"))
for o in aj if isinstance(aj,list) else [aj]:
 if "file" in o:o["file"]=traj.name
R={"mission":"EXOMARS_TGO","full_life_accepted":False,"public_candidate":None,"scope_utc":[utc(base),utc(jw[-1])],"target":-143,"published_asof_measured_attitude":json.loads((si/"operations_asof.json").read_text()),"burn_step_convergence":short_convergence,"other_archive":evidence,"separately_seeded_post_cutoff_control_not_stitched":{"seed_utc":utc(jm[ix]),"mass_kg_engineering_estimate":1909.246,"score_all_waiting":score(control,yw),"score_before_November":score(control[jw<jutc("2016-11-01T00:00:00Z")],yw[jw<jutc("2016-11-01T00:00:00Z")]),"score_later":score(control[jw>=jutc("2016-11-01T00:00:00Z")],yw[jw>=jutc("2016-11-01T00:00:00Z")])},"center":499,"reference":"ExoMars16_merged spacecraft states, geometric Mars-center ICRF, JD TDB, km and km/s. Ref 2016 intervals traceable to ESA FSP_048_01; not independent ranging/Doppler.","fit_mode":mode,"seed":"First pre-MOI reference state only; thereafter continuous integration; no resets at ignition/cutoff nor any periapsis.","force":"Mars GMM2B through 12x12 with rotation, tidal Sun/third bodies/Phobos/Deimos and shadowed SRP. Burn = ESA operational planned CK body +X, nominal mean 424 N with linear pressure-profile surrogate, engine Isp 321 s assumed; effective mass/cant/edge times sparsely calibrated; mass loss physically integrated. Not as-flown telemetry.","calibration_indices":train.tolist(),"initial_mass_effective_kg":p[0],"initial_mass_old_model_kg":prior[0],"mass_after_burn_kg":new[-1,6],"propellant_used_kg":p[0]-new[-1,6],"fitted_ignition_utc":utc(base+(nom0+p[4])/DAY),"fitted_cutoff_utc":utc(base+(nom1+p[5])/DAY),"parameters":p.tolist(),"burn_impulse_delta_v_ms":321*9.80665*np.log(p[0]/new[-1,6]),"minute_nav_holdout":score(new[hold],y[hold]),"uncalibrated_nominal_on_same_holdout":score(nom[hold],y[hold]),"legacy_same_holdout":score(ol[match],y[match]),"candidate_same_legacy_holdout":score(new[match],y[match]),"post_burn_unseen_three_hour_epochs":score(post,yw),"first_seven_days_after_burn":stage("2016-10-19T16:00:00Z","2016-10-26T16:00:00Z"),"waiting_later":stage("2016-10-26T16:00:00Z","2017-01-19T00:00:00Z"),"sparse_fit_identifiability":"Both fitted timing offsets reached their engineering bounds; estimated mass differs from the legacy estimated inventory. Do not claim as-flown exact parameters or mass closure. Never widen edges to absorb a navigation source seam.","source_quality":"Actual radiometric covariance and maneuver tank/flow telemetry not verified. FCP is flight-dynamics operational pointing, not a measured CK; named measured CK tested has a gap for MOI. Nominal engineering bounds in calibration are not flight acceptance tolerances.","legacy_claimed_aerobraking_starts":ab,"project_strict_audit":aj,"hashes":{x.name:sha(x) for x in [rf,wf,axis,legacy,de,mars,gfile,traj,si/"FPP008_holdout_geometry.csv",si/"FPP008_join.csv"]},"blockers":["No continuous solution linking launch, both DSM operations, trims, EDM separation recoil and RCT ORM to this pre-MOI initial state.","In-burn calibration does not establish absolute tank mass or exact thrust law. Waiting orbit validation does not cover January inclination maneuvers.","No validated density, attitude, ballistic coefficient and executed periapsis control through the 952 atmospheric passages (2017-03-15 to 2018-02-20).","April 2018 onward maintenance and current operational end not validated. Active orbiter; future reference tails are not observations."]}
(out/"acceptance.json").write_text(json.dumps(R,ensure_ascii=False,indent=2,allow_nan=False)+"\n",encoding="utf-8")
print(json.dumps({x:R[x] for x in ["scope_utc","initial_mass_effective_kg","parameters","burn_impulse_delta_v_ms","minute_nav_holdout","uncalibrated_nominal_on_same_holdout","post_burn_unseen_three_hour_epochs","first_seven_days_after_burn","waiting_later"]},indent=2),flush=True)
