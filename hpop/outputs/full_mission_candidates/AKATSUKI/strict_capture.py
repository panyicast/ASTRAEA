"""Strict pre-arrival-conditioned capture control: do not fit or initialize from capture navigation data."""
from pathlib import Path
import os,sys,csv,json,math
import numpy as np
import spiceypy as spice
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar
from archive_audit import ROOT,H,D,OUT,J,DAY,et,iso,dump,save
from lunar_hpop.constants import G0_KM_S2,R_VENUS
from lunar_hpop.forces import HPOPForceModel,ForceModelConfig,SpacecraftConfig
from lunar_hpop.gravity import SphericalHarmonicsGravity as SH
from lunar_hpop.ephemeris import DE440Ephemeris
from lunar_hpop.venus_missions import venus_orbital_elements
def norm(x):return float(np.linalg.norm(x))
def run(src,mode='design'):
 dv_by_mode={'design':198.,'executed_rounded_JPL':200.,'Doppler_efficiency_proxy':198.*1.027}
 target_dv=dv_by_mode[mode]
 summary=json.loads((src/'physical_candidate_summary.json').read_text(encoding='utf8'))
 with (src/'physical_candidate_trajectory.csv').open(encoding='utf8') as f:last=list(csv.DictReader(f))[-1]
 state=np.array([float(last[k]) for k in 'x_helio_km y_helio_km z_helio_km vx_helio_kms vy_helio_kms vz_helio_kms'.split()]);mass=float(last['mass_kg'])
 ep=DE440Ephemeris(H/'data/ephemeris/de440s.bsp')
 jd=lambda t:J+t/DAY
 start=(float(last['jd_tdb'])-J)*DAY;on=et('2015-12-06T23:51:29Z');off=on+1228
 stop=et('2015-12-20T12:00:00Z') # before next actual dated maneuver
 ep.preload_helio_window(jd(start)-1,jd(stop)+1,dt_days=.05)
 cfg=ForceModelConfig(central_body='venus',use_venus_drag=True,adaptive_harmonics=True)
 sc=SpacecraftConfig(mass_kg=mass,dry_mass_kg=320,area_m2=summary['calibration']['fitted_effective_area_m2'],cr=1.35,cd=2.2)
 grav=[SH.from_json(H/'data/gravity'/(n+'_gravity.json')) for n in ('earth','moon','venus')]
 fm=HPOPForceModel(ep,*grav[:2],sc,cfg,venus_gravity=grav[2])
 x=np.r_[state-np.concatenate(ep.venus_heliocentric_state(jd(start))),mass]; isp=summary['calibration']['effective_Isp_s']
 def arc(a,b,x,F):
  def rhs(dt,y):
   ac=fm.acceleration(jd(a+dt),y[:3],y[3:6],y[6]);return np.r_[y[3:6],ac+F/(1000*y[6]),-norm(F)/(1000*G0_KM_S2*isp)]
  def surf(t,y):return norm(y[:3])-R_VENUS
  surf.terminal=True;surf.direction=-1
  out=solve_ivp(rhs,(0,b-a),x,method='DOP853',rtol=2e-12,atol=1e-13,max_step=45 if norm(F) else 2000,events=surf,dense_output=True)
  if not out.success:raise RuntimeError(out.message)
  return out
 zero=np.zeros(3)
 prestep=arc(start,on,x,zero); phases=[('approach',start,prestep)]; force=None
 if not len(prestep.t_events[0]):
  ign=prestep.y[:,-1];mid=arc(on,(on+off)/2,ign,zero)
  if not len(mid.t_events[0]):
   m=mid.y[:,-1];rh=m[:3]/norm(m[:3]);vt=m[3:6]-np.dot(m[3:6],rh)*rh;un=-vt/norm(vt)
   # Design 198 m/s (JAXA ISAS), anti-transverse RTN (JAXA mission team historical plan,
   # Table 2, 0R/-198.5T/0N), flown 1,228 s per Nakamura et al. Fixed inertial vector,
   # no powered-arc spacecraft state as input. Not actual attitude telemetry.
   dm=mass*(-math.expm1(-target_dv/(1000*G0_KM_S2*isp)))
   force=dm*1000*G0_KM_S2*isp/(off-on)*un; post=arc(on,off,ign,force);phases.append(('VOI-R1',on,post))
   if not len(post.t_events[0]):phases.append(('coast_after_capture_attempt',off,arc(off,stop,post.y[:,-1],zero)))
 end=phases[-1][1]+phases[-1][2].t[-1]
 def ev(t):
  for name,a,part in phases:
   if a-.0002<=t<=a+part.t[-1]+.0002:return name,part.sol(t-a)
  raise ValueError(t)
 # All physical phases integrated before querying navigation. Compare end of phase and strictly
 # withheld half-hour samples; this is neither raw radio tracking nor training on the capture arc.
 def truth(t):return spice.spkgeo(-5,t,'J2000',299)[0]
 def diff(sol,ref):return norm(sol[:3]-ref[:3]),1000*norm(sol[3:6]-ref[3:6])
 ends=[]
 for name,a,sol in phases:
  t=a+sol.t[-1];y=sol.y[:,-1];rp,rv=diff(y,truth(t));e=venus_orbital_elements(y[:3],y[3:6]);ends.append(dict(phase=name,utc=iso(t),c3=e['c3_km2_s2'],hp_km=e['hp_km'],ha_km=e['ha_km'] if np.isfinite(e['ha_km']) else None,pos_error_km=rp,vel_error_ms=rv))
 cutoff=next((k for k in ends if k['phase']=='VOI-R1'),None)
 ts=np.arange(start+1800,min(et('2015-12-10T00:00:00Z'),end),1800)
 dp,dv=np.array([diff(ev(t)[1],truth(t)) for t in ts]).T
 stats=dict(n=len(ts),position_rmse_km=float(np.sqrt(np.mean(dp**2))),velocity_rmse_ms=float(np.sqrt(np.mean(dv**2))),position_max_km=float(max(dp)),velocity_max_ms=float(max(dv)))
 if end>=et('2015-12-15T00:00:00Z') and cutoff and cutoff['c3']<0:
  ar=minimize_scalar(lambda t:-norm(ev(t)[1][:3]),bounds=(et('2015-12-10T12:00:00Z'),et('2015-12-17T12:00:00Z')),method='bounded',options={'xatol':.03})
  aps=dict(model_apo_epoch=iso(ar.x),offset_s=float(ar.x-et('2015-12-13T19:09:19Z')),model_altitude_km=float(-ar.fun-R_VENUS))
 else:aps=None
 # Two uninterrupted early 12-month windows without a single fit state or maneuver.
 with (src/'physical_holdout_residuals.csv').open(encoding='utf8') as f:records=list(csv.DictReader(f))
 years=[]
 for lo,hi in [('2012-05-01','2013-05-01'),('2014-06-01','2015-06-01')]:
  rr=[r for r in records if lo<=r['epoch_utc'][:10]<hi]
  def rms(k):return float(np.sqrt(np.mean([float(r[k])**2 for r in rr])))
  years.append(dict(from_utc=lo,to_utc_exclusive=hi,n=len(rr),model_position_km=rms('pos_error_km'),model_velocity_ms=rms('vel_error_ms'),legacy_position_km=rms('legacy_pos_error_km'),legacy_velocity_ms=rms('legacy_vel_error_ms')))
 answer=dict(trajectory_source='DOP853 dynamics, no state reset. Only R/T/N nominal anti-transverse orientation, published delta-v design and actual duration supplied at capture.',calibration_at_capture=False,
       burn_magnitude_design_ms=198.,integrated_burn_dv_ms=target_dv,mode=mode,sources_execution=['https://www.isas.jaxa.jp/feature/special_issues/akatsuki/05.html','https://descanso.jpl.nasa.gov/evolution/AAS%2021-211.pdf'],mode_limits='198 m/s design: fully withheld capture; JPL reports magnitude rounded to 200 m/s. Doppler proxy: JAXA 102.7% effective at cutoff times 198 m/s design, not an exact 3-axis achieved impulse. Execution-aware runs use contemporaneous published scalar only, not navigation states or measured XYZ.',source_anti_transverse_direction='https://www.wakusei.jp/book/pp/2015/2015-2/2015-2-126.pdf',source_design='https://www.isas.jaxa.jp/feature/special_issues/akatsuki/01.html',actual_duration_source='https://doi.org/10.1186/s40623-016-0457-6',effective_thrust_vector_N=force.tolist() if force is not None else None,
       no_state_resets=True,terminal_utc=iso(end),hit_surface=bool(len(phases[-1][2].t_events[0])),bound_at_cutoff=bool(cutoff and cutoff['c3']<0),
       phase_ends=ends,four_day_navigation_holdout=stats,independent_spacecraft_measurement=False,archived_first_apoapsis_check=aps,early_full_year_holdouts=years,
       caution='Bound energy alone does not establish historical geometry, physical accuracy, or full mission. No 2010 transfer or post-trim science phases are certified.')
 if src.name=='early_and_approach' and mode in ('design','Doppler_efficiency_proxy') and cutoff and cutoff['c3']<0 and not answer['hit_surface']:
  with (src/'physical_candidate_trajectory.csv').open(encoding='utf8') as fi:
   rr=list(csv.DictReader(fi));cols=list(rr[0])
  knots=np.unique(np.r_[np.arange(start+600,on,600),on,np.arange(on+20,off,20),off,np.arange(off+600,min(stop,off+3*DAY),600),np.arange(off+3*DAY,stop,3600),stop])
  for t in knots:
   nm,y=ev(t);v=y[:6]+np.concatenate(ep.venus_heliocentric_state(jd(t)))
   rr.append(dict(zip(cols,[iso(t),jd(t),nm,*v,y[6],'DOP853_7D_not_navigation_sampling'])))
  assert np.all(np.diff([float(r['jd_tdb']) for r in rr])>0)
  savepath=src/('continuous_to_pretrim.csv' if mode=='design' else 'continuous_execution_proxy_to_pretrim.csv')
  with savepath.open('w',newline='',encoding='utf8') as f:
   w=csv.DictWriter(f,fieldnames=cols);w.writeheader();w.writerows(rr)
  answer['continuous_physical_csv']=savepath.name;answer['total_rows']=len(rr)
 dump(src/('strict_capture_validation.json' if mode=='design' else mode+'.json'),answer);print(src.name,json.dumps(answer),flush=True)
 ep.close()
if __name__=='__main__':
 os.chdir(ROOT)
 for fn in ('vco_de423_de430.bsp','vco_2015_v01.bsp'):spice.furnsh(str((D/fn).relative_to(ROOT)))
 if '--batch-only' not in sys.argv and '--execution-checks' not in sys.argv:run(OUT)
 batch=OUT/'design_trials'/'early_and_approach'
 if (batch/'physical_candidate_summary.json').is_file():
  for mode in (['executed_rounded_JPL','Doppler_efficiency_proxy'] if '--execution-checks' in sys.argv else ['design']):run(batch,mode)
 spice.kclear()

