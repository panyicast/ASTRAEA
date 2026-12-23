"""Pioneer 11 end-to-end acceptance audit; no simulated ephemeris substitution.
Run with the project Python + separate optional SpiceyPy 8.0.0, from any directory.
Prints diagnostics; writes mission-specific, nonpublic outputs only.
"""
from pathlib import Path
import argparse,csv,hashlib,json,sys,subprocess
from datetime import datetime,timedelta,timezone
import numpy as np
from jplephem.spk import SPK
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicHermiteSpline
from scipy.optimize import minimize_scalar
import spiceypy as sp
P=argparse.ArgumentParser();P.add_argument("--repo",type=Path,required=True);P.add_argument("--original-kernel",type=Path,default=Path(__file__).parent/"inputs/p11-a.bsp");P.add_argument("--out",type=Path,default=Path(__file__).parent);arg=P.parse_args()
repo=arg.repo.resolve();out=arg.out;out.mkdir(parents=True,exist_ok=True);hp=repo/"hpop"; sys.path.insert(0,str(hp/"src"))
from lunar_hpop import constants as c
from lunar_hpop.time_frames import jd_tdb_to_utc_iso as utc,utc_to_jd_tdb
DAY=86400.;E=2451545.;kpath=arg.original_kernel; sp.furnsh(str(kpath.resolve()));k=SPK.open(str(kpath))
D=hp/"data/ephemeris/de440s.bsp";kd=SPK.open(str(D))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
assert sha(kpath)=="babbb7c028fa968f6cd99575f1f050fb3b93298319cc591e031db233146a54a9"
def jdate(et):return E+et/DAY
S=sorted([s for s in k.segments if s.target==-24],key=lambda s:s.start_second)
def z(et,center=10):return sp.spkgeo(-24,float(et),"J2000",center)[0]
def rms(a):
    d=np.linalg.norm(a[:,:3],axis=1);v=np.linalg.norm(a[:,3:],axis=1)*1000
    return dict(n=len(a),pos_rmse_km=float(np.sqrt(np.mean(d*d))),pos_max_km=float(max(d)),vel_rmse_ms=float(np.sqrt(np.mean(v*v))),vel_max_ms=float(max(v)))
segrows=[];bridges=[]
for s in S:segrows.append(dict(source=s.source.decode(),naif_object=s.target,naif_origin=s.center,source_frame=sp.frmnam(s.frame),start_utc=utc(s.start_jd),stop_utc=utc(s.end_jd),start_JDTDB=s.start_jd,end_JDTDB=s.end_jd))
for a,b in zip(S,S[1:]):
    t1=a.end_second-.05;t2=b.start_second+.05;x=z(t1);y=z(t2)
    bridges.append(dict(utc=utc(jdate(b.start_second)),source_from=a.source.decode(),source_to=b.source.decode(),positive_gap_ms=1000*(b.start_second-a.end_second),jump_km=float(np.linalg.norm(y[:3]-x[:3]-.5*(t2-t1)*(y[3:]+x[3:]))),difference_ms=float(1000*np.linalg.norm(y[3:]-x[3:]))))
def write_csv(name,rows):
    with (out/name).open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
write_csv("legacy_kernel_segments.csv",segrows);write_csv("legacy_kernel_seams.csv",bridges)
# Continuous model starts with prior integrated Saturn flyby result (not reinitialized from spacecraft ephemeris).
snapshot=repo/"webui/data/model_variants/PIONEER_11_saturn_sat336.csv";rows=list(csv.DictReader(snapshot.open(encoding="utf-8")));q=rows[-1]
basejd=float(q["jd_tdb"]);stopjd=utc_to_jd_tdb("1995-11-24T00:00:00Z");history0=float(rows[0]["jd_tdb"])
keys=[x+"_helio_km" for x in "xyz"]+[x+"_helio_kms" for x in ("vx","vy","vz")]
y0=np.r_[[float(q[n]) for n in keys],float(q["mass_kg"])]
def sg(i,j,jd):
    pos,vel=kd[i,j].compute_and_differentiate(jd);return np.concatenate([pos.T,vel.T/DAY],axis=-1)
sun=lambda jd:sg(0,10,jd)
earth=lambda jd:sg(0,3,jd)+sg(3,399,jd)-sun(jd)
tgrid=np.arange(-.5,stopjd-basejd+2.,.5)*DAY; jds=basejd+tgrid/DAY; ss=sun(jds);emb=sg(0,3,jds)
bods=[sg(0,i,jds)-ss for i in (1,2)]+[emb+sg(3,399,jds)-ss,emb+sg(3,301,jds)-ss]+[sg(0,i,jds)-ss for i in (4,5,6,7,8)]
gg=np.array([c.GM_MERCURY,c.GM_VENUS,c.GM_EARTH,c.GM_MOON,c.GM_MARS,c.GM_JUPITER,c.GM_SATURN,c.GM_URANUS,c.GM_NEPTUNE])
bmat=np.asarray(bods).transpose(1,0,2); planets=CubicHermiteSpline(tgrid,bmat[:,:,:3],bmat[:,:,3:],axis=0,extrapolate=False)
def n(v):return np.linalg.norm(v,axis=-1)
def ff(t,y):
    rr=y[:3];vv=y[3:6]; r=n(rr);rb=planets(t);dc=rb-rr
    aa=-c.GM_SUN*rr/r**3+(gg[:,None]*(dc/n(dc)[:,None]**3-rb/n(rb)[:,None]**3)).sum(axis=0)
    aa+=c.GM_SUN/(299792.458**2*r**3)*((4*c.GM_SUN/r-vv@vv)*rr+4*(rr@vv)*vv)
    aa+=4.56e-6*(6.*1.3/y[6])/1000*(c.AU_KM/r)**2*rr/r
    return np.r_[vv,aa,0.]
def propagate(maxd,tol):
    sol=solve_ivp(ff,(0,(stopjd-basejd)*DAY),y0,method="DOP853",rtol=tol,atol=[1e-6]*3+[1e-12]*3+[1e-9],dense_output=True,max_step=maxd*DAY);assert sol.success;return sol.sol
f=propagate(10,2e-11);ft=propagate(5,2e-12);assert np.array_equal(f(0.),y0)
def state(j):return f((j-basejd)*DAY)[:6].T
tracks=[];group={}
for title,lo,hi in [("SAT336 exit to end of PN11H",basejd+0.5,S[-3].start_jd-1e-5),("PN11I",min(s.start_jd for s in S if s.source==b"PN11I")+1e-5,max(s.end_jd for s in S if s.source==b"PN11I")-1e-5),("PN11J",S[-1].start_jd+1e-5,S[-1].end_jd-1e-5)]:
    jj=np.arange(lo,hi,5.);jj=np.unique(np.r_[jj,hi]); obs=np.array([z((j-E)*DAY) for j in jj]);model=state(jj);e=model-obs;group[title]=dict(utc_from=utc(jj[0]),utc_to=utc(jj[-1]),**rms(e))
    for j,err in zip(jj,e): tracks.append(dict(utc=utc(j),jd_tdb=j,reference=title,position_error_km=float(n(err[:3])),velocity_error_ms=float(n(err[3:])*1000)))
write_csv("continuous_cruise_holdouts.csv",tracks)
# Legacy mission physics cannot be silently used for the launch-to-Saturn interval.
oldpath=hp/"outputs/trajectories/PIONEER_11_full.csv";old=list(csv.DictReader(oldpath.open(encoding="utf-8")));oj=np.array([float(v["jd_tdb"]) for v in old]);oz=np.asarray([[float(v[x]) for x in keys] for v in old]);oldo=CubicHermiteSpline((oj-basejd)*DAY,oz[:,:3],oz[:,3:],axis=0)
def oldsix(j):tt=(j-basejd)*DAY;return np.r_[oldo(tt),oldo(tt,1)]
jc=utc_to_jd_tdb("1974-12-03T05:21:29.8Z")
def CA(ff,j0):
   x=minimize_scalar(lambda seconds:n(ff(j0+seconds/DAY)[:3]),bounds=(-14400,14400),method="bounded",options={"xatol":.001});return dict(utc=utc(j0+x.x/DAY),radius_body_km=float(x.fun),seconds_vs_NAIF_published=float(x.x))
scJ=lambda j:z((j-E)*DAY,599)
# Compare old HPOP and old archival spacecraft to Jupiter body 599, not barycenter 5.
def jbody(j):return sp.spkgeo(599,(j-E)*DAY,"J2000",10)[0]
jc_ref=CA(scJ,jc);jc_old=CA(lambda j:oldsix(j)-jbody(j),jc)
jo=jc+np.arange(-4*24.,4*24.+1.)/24; jres=rms(np.array([oldsix(j)-jbody(j)-scJ(j) for j in jo]))
# Independent product, not independent tracking: PDS planetocentric RANGE, same dates and centers.
pdsdir=kpath.resolve().parent; pdata=np.loadtxt(pdsdir/"p11trjjup.tab");jrange=[]
for row in pdata:
    dt=datetime(int(row[0]),1,1,tzinfo=timezone.utc)+timedelta(days=float(row[1])-1)
    j=utc_to_jd_tdb(dt.isoformat().replace("+00:00","Z"))
    if abs(j-jc)<=4.:
        jrange.append((float(n((oldsix(j)-jbody(j))[:3])-row[5]),float(n(scJ(j)[:3])-row[5])))
jrange=np.asarray(jrange)
pds_j=dict(n=len(jrange),legacy_HPOP_scalar_range_rmse_km=float(np.sqrt(np.mean(jrange[:,0]**2))),P11A_scalar_range_rmse_km=float(np.sqrt(np.mean(jrange[:,1]**2))),comment="P11-J-POS-6-FLYBY-TRAJ-V1.0, object -24 confirmed by observational label and date; PDS product p11trjjup.tab column PRANGE measures distance to planet center. Science geometry, not raw Doppler; common provenance possible.")
mismatch=oldsix(history0)-np.array([float(rows[0][kk]) for kk in keys]);by_legacy={}
for title in group:
    jj=np.array([q["jd_tdb"] for q in tracks if q["reference"]==title]);ob=np.array([z((j-E)*DAY) for j in jj])
    by_legacy[title]=rms(np.stack([oldsix(j) for j in jj])-ob)
def metricdate(date):
    j=utc_to_jd_tdb(date);m=state(j);return dict(date_utc=date,heliocentric_AU=float(n(m[:3])/c.AU_KM),geocentric_AU=float(n(m[:3]-earth(j)[:3])/c.AU_KM))
sep=utc_to_jd_tdb("1995-09-30T00:00:00Z");last=metricdate("1995-11-24T00:00:00Z")
tst=np.arange(basejd,stopjd,5.);tst=np.r_[tst,stopjd]
# Derived daily HPOP values are a diagnostic, not promoted and not a second independent variant for UI.
p1=state(tst);p2=ft((tst-basejd)*DAY)[:6].T;nr=rms(p1-p2)
merged=[]
for row in rows:merged.append(dict(epoch_utc=row["epoch_utc"],jd_tdb=row["jd_tdb"],phase="saturn_doppler_supported_replay",**{key:row[key] for key in keys},mass_kg=row["mass_kg"],precision_status="bounded_sat336_replay",source="integrated_saturn_7d"))
for j,y in zip(tst[1:],p1[1:]):
    merged.append(dict(epoch_utc=utc(j),jd_tdb=j,phase="continuous_outbound_cruise",**dict(zip(keys,y)),mass_kg=y0[6],precision_status=("historical_ephemeris_holdout_not_absolute" if j<=S[-1].end_jd else "unvalidated_propagation_not_high_precision"),source="continuous_heliocentric_7d"))
gkeys=[x+"_eme2000_km" for x in "xyz"]+[x+"_eme2000_kms" for x in ("vx","vy","vz")]
jrows=np.array([float(row["jd_tdb"]) for row in merged]);sun_ss=sun(jrows);emb_vec=sg(0,3,jrows);earth_h=emb_vec+sg(3,399,jrows)-sun_ss;moon_h=emb_vec+sg(3,301,jrows)-sun_ss; sat6=sg(0,6,jrows)-sun_ss
for i,row in enumerate(merged):
    hel=np.array([float(row[q]) for q in keys]);row.update(dict(zip(gkeys,hel-earth_h[i])))
    row.update(r_earth_km=float(n(hel[:3]-earth_h[i,:3])),r_moon_km=float(n(hel[:3]-moon_h[i,:3])),r_sun_km=float(n(hel[:3])),r_saturn_km=float(rows[i]["r_saturn_km"]) if i<len(rows) else float(n(hel[:3]-sat6[i,:3])))
filename="DIAGNOSTIC_ONLY_continuous_from_saturn.csv";write_csv(filename,merged)
auditpath=repo/".agents/skills/spacecraft-trajectory-reconstruction/scripts/audit_trajectory.py"
a=subprocess.run([sys.executable,"-B",str(auditpath),str(out/filename),"--strict","--dry-mass","223","--json"],capture_output=True);assert a.returncode==0,(a.stdout,a.stderr)
auditj=json.loads(a.stdout.decode("utf-8",errors="replace")); 
for v in auditj if isinstance(auditj,list) else [auditj]:
    if "file" in v:v["file"]=filename
assert np.all(np.diff([float(q["jd_tdb"]) for q in merged])>0)
R=dict(mission="PIONEER_11",full_life_accepted=False,public_candidate=None,reason="No uninterrupted measured navigation states or validated dynamics from launch through final engineering contact. Long post-Saturn propagation supplied explicitly as diagnosis, not full-flight solution.",endpoint_precision="NASA date only 1995-11-24; UTC midnight is an evaluation convention, NOT the time of final signal.",spk_actual_bounds=[segrows[0]["start_utc"],segrows[-1]["stop_utc"]],naif_target=-24,kernel_sha256=sha(kpath),source_start_high_precision=rows[0]["epoch_utc"],source_stop_high_precision=rows[-1]["epoch_utc"],saturn_navigation_replay=repo.joinpath("hpop/outputs/pioneer11_sat336_replay/summary.json").relative_to(repo).as_posix(),initial_to_replay_join=dict(jd=basejd,delta_position_km=float(n(f(0)[:3]-y0[:3])),delta_velocity_ms=float(n(f(0)[3:6]-y0[3:6])*1000)),model="Carried final integrated 7D state (not SPK reinitialization) from the validated Saturn flyby into heliocentric DE440s differential point-mass gravity: Mercury, Venus, Earth, Moon, Mars, Jupiter, Saturn, Uranus, Neptune; solar 1PN and 1/r2 SRP with inherited estimated area 6 m2 and Cr=1.3. Saturn system is modeled as a point mass beyond flyby boundary. No invented attitude correction impulses, thermal histories or state resets.",pre_saturn_legacy_to_validated_arc_mismatch=dict(utc=utc(history0),position_km=float(n(mismatch[:3])),velocity_ms=float(n(mismatch[3:])*1000)),legacy_kernel_seams=dict(total=len(bridges),source_changes=sum(a["source_from"]!=a["source_to"] for a in bridges),largest_position_km=max(a["jump_km"] for a in bridges)),cruise_holdouts_old_kernel=group,legacy_HPOP_same_cruise_holdouts=by_legacy,physical_csv_audit=auditj,Jupiter_PDS_scalar_check=pds_j,cruise_solver_tolerance_sensitivity=nr,doppler_end_date_coarse_check=metricdate("1990-10-01T00:00:00Z"),end_routine_operations_date_coarse_check=metricdate("1995-09-30T00:00:00Z"),last_signal_date_coarse_model=last,legacy_jupiter_validation=dict(reference_CA=jc_ref,legacy_CA=jc_old,legacy_vs_old_kernel_8days_hourly=jres,caveat="p11-a DE118 archival geometry; NAIF published CA also comes from this kernel. Not an independent tracking measurement."),files={q.name:sha(q) for q in [snapshot,oldpath,kpath,D,pdsdir/"p11trjjup.tab"]},scope="The preceding 1973-1979 phases were audited, not joined. The long extension is not independently measured after coherent Doppler failed, and pre-1990 archived spacecraft states have uncertain pedigree and large jumps. Historical distance checkpoints are scalar only. No extrapolation recast as truth.")
(out/"acceptance.json").write_text(json.dumps(R,indent=2,allow_nan=False)+"\n",encoding="utf-8");print(json.dumps({a:R[a] for a in ["legacy_HPOP_same_cruise_holdouts","Jupiter_PDS_scalar_check","legacy_jupiter_validation","cruise_solver_tolerance_sensitivity","doppler_end_date_coarse_check","end_routine_operations_date_coarse_check"]},indent=2))
