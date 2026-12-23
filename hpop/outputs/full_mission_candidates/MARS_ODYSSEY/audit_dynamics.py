"""One immutable physical solution, two adjoining diagnostic extensions. No SPK-export trajectory.

From repo root: python -B hpop/outputs/full_mission_candidates/MARS_ODYSSEY/audit_dynamics.py early|screen|forward
SPICE is called only for measurement/validation, never inside the propagator.
"""
import argparse,csv,json,os,sys
from pathlib import Path
import numpy as np
import spiceypy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar,brentq
OUT=Path(__file__).resolve().parent;ROOT=OUT.parents[3];os.chdir(ROOT)
sys.path[:0]=[str(ROOT/'hpop/scripts'),str(ROOT/'hpop/src')]
from build_odyssey_postcapture import (DAY,CACHE,seedcsv,orbs,accfile,rawacc,solve,states,alt,met,fm_new,burn_measure,scale_event,jwrite,utc_to_jd_tdb,jd_tdb_to_utc_iso,digest)
from odyssey_science_gravity import install
from lunar_hpop.ephemeris import DE440Ephemeris
from lunar_hpop.gravity import SphericalHarmonicsGravity
from lunar_hpop.forces import SpacecraftConfig
from lunar_hpop.mars_missions import _make_mars_propagators
DATA=ROOT/'hpop/data';D=DATA/'flight_ephem/mars_odyssey/full_mission'
REF=ROOT/'hpop/outputs/refinements/MARS_ODYSSEY';CR=REF/'MARS_ODYSSEY_reference_conditioned.csv';WI=REF/'postcapture/MARS_ODYSSEY_walkin.csv'
utc=jd_tdb_to_utc_iso
def load(name):
 p=D/name;sp.furnsh(os.fspath(p.relative_to(ROOT)));return p
def q(jd,body):
 return sp.spkgeo(-53,(jd-2451545.)*DAY,'J2000',body)[0]
def early():
 assert digest(CR)=='640c628de46d63126ee26393e07e2be124b42e413647e0decdb55e2cba49c6c8'
 p=load('m01_cruise.bsp')
 with CR.open(newline='') as f:r=next(csv.DictReader(f))
 jd=float(r['jd_tdb']);mass=float(r['mass_kg']);x=np.array([float(r[k+'_eme2000_'+('kms' if k.startswith('v') else 'km')]) for k in ('x','y','z','vx','vy','vz')])
 sc=SpacecraftConfig(mass_kg=mass,dry_mass_kg=376.3,area_m2=12.,cr=1.30,cd=2.20,isp_s=317.,main_thrust_n=695.,tcm_thrust_n=88.,tcm_isp_s=220.,engine_name='Mars Odyssey')
 ep=DE440Ephemeris(DATA/'ephemeris/de440s.bsp');grav=[SphericalHarmonicsGravity.from_json(DATA/'gravity'/(n+'_gravity.json')) for n in ('earth','moon','mars')]
 prop,_,_=_make_mars_propagators(ep,*grav,sc)
 gamma=np.array(json.loads((REF/'MARS_ODYSSEY_cruise_summary.json').read_text())['empirical_acceleration'][0])*1e-12
 def rhs(t,z):return np.r_[z[3:],prop.fm.acceleration(jd+t/DAY,z[:3],z[3:],mass_kg=mass)+gamma]
 # 31 and 33 minutes are separately documented rounded event times, not exact epochs.
 launch=utc_to_jd_tdb('2001-04-07T15:02:22Z');start=(launch-jd)*DAY+31*60
 def fly(a,b,z):
  s=solve_ivp(rhs,(a,b),z,method='DOP853',max_step=120,atol=1e-12,rtol=3e-12,dense_output=True);assert s.success;return s
 back=fly(0,start,x);forward=fly(start,0,back.y[:,-1]);end=forward.y[:,-1]-x
 with (OUT/'departure_physical_diagnostic.csv').open('w',newline='') as f:
  w=csv.writer(f);w.writerow(['jd_tdb','utc','x_earth_km','y_earth_km','z_earth_km','vx_kms','vy_kms','vz_kms','mass_kg'])
  for t in np.unique(np.r_[np.arange(start,0,60),0.]):w.writerow([f'{jd+t/DAY:.11f}',utc(jd+t/DAY),*forward.sol(t),mass])
 first,last=sp.wnfetd(sp.spkcov(str(p.relative_to(ROOT)),-53),0);tf=first-(jd-2451545.)*DAY
 # Only new temporal holdouts: neither original calibration epoch (t=0) nor its close neighborhood.
 tt=np.arange(tf+37,-60,263.);pred=forward.sol(tt).T;obs=np.array([q(jd+t/DAY,399) for t in tt]);block=pred-obs
 z={'method':'Earth-centred degree 8 spherical harmonics, DE440s n-body, SRP/relativity; reversibly integrate from first frozen 7D cruise state; no new tuning. Old cruise mean residual acceleration retained. Constant mass. All rows from forward DOP853.','assumed_separation_utc':utc(jd+start/DAY),'separation_time_qualification':'Rounded 31 vs 33 minutes post-launch; 850 nautical miles published (1574.2 km), geodetic/geocentric definition unspecified. No separated-spacecraft six-state before first NAV. Not an ascent model.','start_mass_kg':mass,'roundtrip_seam_km_ms':[float(np.linalg.norm(end[:3])),float(1000*np.linalg.norm(end[3:]))],'first_reference_utc':utc(2451545+first/DAY),'untracked_before_first_reference_s':tf-start,'last_utc':utc(jd),'holdout':met(block),'reference':'NASA NAIF m01_cruise.bsp, native Earth center 399 J2000 geometric ET, hash '+digest(p),'prior_cruise_sha256':digest(CR),'first_state_altitude_estimates':{}}
 for off in [0,120]:
  zz=forward.sol(start+off);z['first_state_altitude_estimates'][str(31+off//60)+'_minutes']={'utc':utc(jd+(start+off)/DAY),'geocentric_radius_minus_earth_equator_km':float(np.linalg.norm(zz[:3])-6378.137),'radius_minus_mean_earth_km':float(np.linalg.norm(zz[:3])-6371.0)}
 # Sensitivity test only. Propagate the actual first geocentric reference state backward with the same physical model as a SEPARATE diagnostic, not a reset/output state.
 direct=sp.spkgeo(-53,first,'J2000',399)[0];from_first=fly(tf,start,direct)
 test={}
 for tag,sol in [('frozen_cruise_backprop_forward',forward),('first_NAV_independent_initialization',from_first)]:
  crossing=brentq(lambda t:np.linalg.norm(sol.sol(t)[:3])-6378.137-850.*1.852,start,start+600.)
  test[tag]={'crossing_reported_850_nmi_radius_minus_equator_utc':utc(jd+crossing/DAY),'minutes_after_launch':(crossing-start)/60+31,'altitude_at_31_min_km':float(np.linalg.norm(sol.sol(start)[:3])-6378.137),'altitude_at_33_min_km':float(np.linalg.norm(sol.sol(start+120)[:3])-6378.137)}
 z['independent_initial_state_sensitivity']=test;z['altitude_interpretation']='Model and separate first-NAV backward trajectory both cross the operator-reported spherical altitude at a different time. This comparison cannot determine exact separation; do not adjust the mission clock to remove the discrepancy.'
 jwrite(OUT/'departure_audit.json',z);print(z,flush=True)
def ready_mars():
 load('m01_ab_v2.bsp');mp=next((DATA/'flight_ephem').rglob('mar097s.bsp'));sp.furnsh(str(mp.relative_to(ROOT)))
 ep,fm=fm_new(ROOT);gi=install(fm,degree=32)
 return fm,gi
def screen():
 fm,gi=ready_mars();epoch,x=seedcsv(WI);o=orbs(CACHE);results=[]
 for n in range(20,336):
  apo=o[n][1];p0=o[n][0];p1=o[n+1][0]
  # Fixed instrument-independent search window: mid-altitude apo region only. Demand all samples be in SAME source NAV segment.
  half=min(2700.,(p1-p0)*DAY*.12);t=np.arange(-half,half+1.,90.);z=np.array([[apo+v/DAY,*q(apo+v/DAY,499)] for v in t])
  et=(apo-2451545.)*DAY
  try:e,c=burn_measure(z,apo,epoch,x[6],fm,half+2,'abm')
  except ValueError:continue
  center=epoch+.5*(e[0]+e[1])/DAY
  ix=np.argmin(abs(z[:,0]-center));rows=z[max(0,ix-2):ix+3]
  tags=[tuple(sp.spksfs(-53,(jj-2451545.)*DAY,128)[1]) for jj in rows[:,0]]
  same=len(set(tags))==1
  u=q(center,499);tan=u[3:]/np.linalg.norm(u[3:]);proj=abs(np.dot(e[3][0],tan))/np.linalg.norm(e[3][0])
  # Most trims change periapsis, so predominantly tangential and distinguishable from slow acceleration.
  consistent=bool(same and c['effective_dv_ms']>=.18 and proj>.80 and c['peak_bin_dv_ms']/c['effective_dv_ms']>.27)
  results.append({'orbit':n,'accepted_signature':consistent,'tangential_fraction':float(proj),'same_source_segment_near_peak':same,**c})
 jwrite(OUT/'apo_signature_screen.json',{'epoch_jd_tdb':epoch,'gravity':gi,'count_consistent':sum(a['accepted_signature'] for a in results),'rules':'Screen only: archive dynamics residual near apo; does not authenticate an individual historical commanded ABM. Kept only coherent >0.18 m/s tangential signatures in one NAV solution, not the documented campaign count by construction.','rows':results})
 sel=[(a['orbit'],round(a['effective_dv_ms'],2)) for a in results if a['accepted_signature']];print(len(sel),sel,flush=True)
def forward(last,improved=False):
 from scipy.interpolate import CubicHermiteSpline
 fm,gi=ready_mars();epoch,x=seedcsv(WI);o=orbs(CACHE)
 sig={v['orbit']:v for v in json.loads((OUT/'apo_signature_screen.json').read_text())['rows'] if (v['accepted_signature'] if not improved else (v['same_source_segment_near_peak'] and v['effective_dv_ms']>=.09 and v['tangential_fraction']>=.97 and v['peak_bin_dv_ms']/v['effective_dv_ms']>.27))}
 now=0.;tot=[];logs=[];m0=x[6];condition=[];terminal={}
 for n in range(21,last+1):
  a=now;prev=x.copy();apo=o[n-1][1];tP=(o[n][0]-epoch)*DAY
  # A published atmosphere profile was sampled on actual spacecraft time. Do not force timed drag onto a physically unrelated pass.
  if n==327:terminal={'reason':'P327 has no archived accelerometer profile; separate physically justified density/energy estimate required','orbit':n};break
  ev,info=rawacc(accfile(CACHE,n),epoch);events=[];cal=[]
  if n-1 in sig:
   c=sig[n-1];dtc=c['modeled_effective_duration_s'];tc=(utc_to_jd_tdb(c['start_model_utc'])-epoch)*DAY
   if tc>a:events.append((tc,tc+dtc,'burn',(np.array(c['inertial_dv_ms']),dtc)));cal+=[c['calibration_jd_interval']]
  coaststep=solve(epoch+a/DAY,x,ev[0]-a,[(b-a,c-a,d,e) for b,c,d,e in events],fm);x_pre=coaststep[-1][3].y[:,-1]
  step_end=(o[n][1]-epoch)*DAY-min(3600.,.16*(o[n][1]-o[n][0])*DAY)
  def shoot(k):
   e=scale_event(ev,k);aa,bb,_,fn=e
   ss=solve(epoch+aa/DAY,x_pre,step_end-aa,[(0.,bb-aa,'drag',lambda t:fn(t+aa))],fm);return ss
  # Condition a single signed energy-loss amplitude per physical pass on one post-pass scalar (along-track),
  # with explicit magnitude cap; negative/nonphysical drag and per-state resets never allowed.
  tj=epoch+step_end/DAY;blind=improved and n%12 in (5,6);mag=info['signed_drag_integral_ms']
  if not blind:
   target=q(tj,499);kdir=target[3:]/np.linalg.norm(target[3:]);cal.append([tj-1/DAY,tj+1/DAY])
   def feasible(ss):
    y=ss[-1][3].y[:6,-1];along=np.dot(y[:3]-target[:3],kdir)
    if not improved:return along
    # Project first-order energy/period error into a future phase residual using this SAME sparse observation.
    # Avoid an oscillatory one-coordinate correction near apo. No future measured six-state enters here.
    gm=42828.375214;energy=lambda z:.5*np.dot(z[3:],z[3:])-gm/np.linalg.norm(z[:3]);E=energy(target)
    relT=-1.5*(energy(y)-E)/E;period=2*np.pi*np.sqrt((-gm/(2*E))**3/gm)
    return along-.70*period*np.linalg.norm(target[3:])*relT
   s0=shoot(1);r0=feasible(s0);s1=shoot(1.04);g=(feasible(s1)-r0)/.04
   cap=min(.5,.12+.09/max(mag,.05));k=np.clip(1-r0/g,1-cap,1+cap) if abs(g)>.001 else 1.
   ss=shoot(k);fit=float(feasible(ss))
  else:k=1.;ss=shoot(k);fit=None
  tim=ev[0]
  # Archive peri table is tested rather than imposed; objective is closest approach in the integrated trajectory around the actual event.
  f=lambda at:np.linalg.norm(states(ss,np.array([at-tim]))[0,:3]);popt=minimize_scalar(f,bounds=(max(tim,tP-850.),min(step_end,tP+850.)),method='bounded')
  tmin=popt.x;z=states(ss,np.array([tmin-tim]))[0];h=alt(epoch+tmin/DAY,z);err=h-o[n][2];dt=tmin-tP
  rawjoins=[(a+b,a+c,d,sl, a) for b,c,d,sl in coaststep]+[(tim+b,tim+c,d,sl,tim) for b,c,d,sl in ss]
  tot+=rawjoins;x=ss[-1][3].y[:,-1];now=step_end
  logs.append({'orbit':n,'predicted_peri_utc':utc(epoch+tmin/DAY),'end_jd_tdb':epoch+step_end/DAY,'height_error_km':err,'time_error_s':dt,'historical_gate_pass':bool(abs(err)<=1.5 and abs(dt)<=225),'drag_telemetry_ms':mag,'conditioned_scale':float(k),'fit_phase_metric_km':fit,'full_orbit_drag_calibration_withheld':blind,'mass_end_kg':float(x[6]),'ABM_signature_previous_apo':n-1 if n-1 in sig else None})
  condition+=cal;print(n,round(err,3),round(dt,2),round(k,4),flush=True)
  if (abs(err)>8. or abs(dt)>360.):terminal={'reason':'predeclared telemetry validity stop: predicted peri differs from actual profile event by >8 km (roughly scale height) or >360 s, not safe to project measured force farther','orbit':n};break
 # Freeze exported modeled states before independent measurement-time sampling. Private diagnostic only.
 key='post_walkin_' + ('energy_phase' if improved else 'physical');cp=OUT/(key+'_diagnostic.csv')
 with cp.open('w',newline='') as f:
  w=csv.writer(f);w.writerow(['jd_tdb','utc','x_mci_km','y_mci_km','z_mci_km','vx_kms','vy_kms','vz_kms','mass_kg'])
  for i,(aa,bb,typ,sl,offset) in enumerate(tot):
   for t in np.linspace(aa,bb,max(2,int(np.ceil((bb-aa)/(90. if typ=='coast' else 20.)))+1))[int(i>0):]:
    w.writerow([f'{epoch+t/DAY:.11f}',utc(epoch+t/DAY),*sl.sol(t-offset)])
 sha=digest(cp)
 # New untrained epochs on absolute full arcs, distinct from earlier sparse points/force-calibration windows.
 tt=np.arange(317.,now,1057.);ts=epoch+tt/DAY
 valid=np.ones(len(ts),bool)
 for low,hi in condition:valid&=(ts<low)|(ts>hi)
 tt=tt[valid];ts=ts[valid];rows=[];left=0
 for t,j in zip(tt,ts):
  while left<len(tot)-1 and t>tot[left][1]:left+=1
  a,b,_,s,ofs=tot[left];assert a-1e-6<=t<=b+1e-6
  rows.append(s.sol(t-ofs)[:6]-q(j,499))
 seam=np.max([np.linalg.norm(tot[i][3].y[:,-1]-tot[i+1][3].y[:,0]) for i in range(len(tot)-1)],initial=0.)
 z={'method':'continuous Mars-centered degree-32 GMM3, n-body/SRP/relativity; time-stamped PDS accelerometer drag, bounded one physical drag scale/observed pass; only coherent apo residuals admitted as possible trims; no translation/rotation/state resets.','degree':gi,'first_utc':utc(epoch),'last_utc':utc(epoch+now/DAY),'source_walkin_sha256':digest(WI),'model_csv_sha256':sha,'end_mass_kg':float(x[6]),'start_mass_kg':float(m0),'max_7d_internal_join_difference':float(seam),'calibration_window_count':len(condition),'holdout':met(np.array(rows)),'pass_logs':logs,'terminal':terminal,'complete':False}
 z['phase_estimator']='energy and along-track phase' if improved else 'along-track only'
 intervals=np.searchsorted([v['end_jd_tdb'] for v in logs],ts);blind=[logs[i]['full_orbit_drag_calibration_withheld'] for i in intervals]
 if any(blind):z['whole_drag_untrained_orbit_holdout']=met(np.array(rows)[blind])
 jwrite(OUT/(key+'_audit.json'),z);print('done',z['last_utc'],z['holdout'],terminal,flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('action',choices=['early','screen','forward','energy_phase']);p.add_argument('--last',type=int,default=336);a=p.parse_args()
 if a.action=='early':early()
 elif a.action=='screen':screen()
 else:forward(a.last,a.action=='energy_phase')
