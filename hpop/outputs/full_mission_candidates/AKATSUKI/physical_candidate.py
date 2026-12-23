"""Continuous physical Akatsuki solar rescue return candidate (not complete mission).
python -B hpop/outputs/full_mission_candidates/AKATSUKI/physical_candidate.py
No network. Requires SciPy/SpiceyPy/jplephem; metrics are 3D vector norms.
"""
from pathlib import Path
import os,sys,csv,json,math,io
import numpy as np
from scipy.integrate import solve_ivp, trapezoid
from scipy.optimize import least_squares
import spiceypy as sp
from archive_audit import ROOT,H,D,OUT,DAY,J,iso,et,dump,save
from lunar_hpop.ephemeris import DE440Ephemeris
from lunar_hpop.gravity import SphericalHarmonicsGravity as SH
from lunar_hpop.forces import HPOPForceModel, ForceModelConfig, SpacecraftConfig
from lunar_hpop.constants import G0_KM_S2,GM_EARTH,R_EARTH
os.chdir(ROOT)
# separation, coast date after Nov 2011 DV3; terminal before 2015 VOI-R1 (actual ignition 23:51:29 UTC).
T0=et('2011-11-22T00:00:00Z'); END=et('2015-12-06T00:00:00Z')-T0
BURNS=[('DV4-1','2015-07-17T04:00:00Z'),('DV4-2','2015-07-24T04:00:00Z'),('DV4-3','2015-07-31T04:00:00Z'),('TRM-R1','2015-09-11T02:30:00Z')]
legacy=json.loads((H/'outputs/akatsuki_summary.json').read_text(encoding='utf8'))
dv3=next(m for m in legacy['maneuvers'] if m['name'].startswith('DV3 (RCS'))
M0=dv3['mass_after_kg']; ISP=dv3['isp_s']; G0=1000*G0_KM_S2; DRY=legacy['dry_mass_kg']
def save(name,rows):
 with (OUT/name).open('w',encoding='utf8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def norms(x):return np.linalg.norm(x,axis=-1)
def stats(x,y):
 e=norms(x[:,:3]-y[:,:3]);v=1000*norms(x[:,3:6]-y[:,3:6])
 return dict(n=len(e),position_rmse_km=float(np.sqrt(np.mean(e**2))),velocity_rmse_ms=float(np.sqrt(np.mean(v**2))),
      position_p50_km=float(np.median(e)),position_max_km=float(max(e)),velocity_p50_ms=float(np.median(v)),velocity_max_ms=float(max(v)))
def nav_abs(t,ctr=10):return sp.spkgeo(-5,float(t),'J2000',ctr)[0]
def nav(t):return nav_abs(T0+t)
def main():
 for p in [D/'vco_de423_de430.bsp',*[D/f'vco_{y}_v01.bsp' for y in range(2010,2016)]]:sp.furnsh(str(p.relative_to(ROOT)))
 ep=DE440Ephemeris(H/'data/ephemeris/de440s.bsp'); ep.preload_helio_window((T0/DAY+J)-1,(T0+END)/DAY+J+1,dt_days=.25)
 eg=SH.from_json(H/'data/gravity/earth_gravity.json');lg=SH.from_json(H/'data/gravity/moon_gravity.json')
 sc=SpacecraftConfig(mass_kg=M0,dry_mass_kg=DRY,area_m2=8.,cr=1.35,cd=2.2,tcm_isp_s=ISP)
 cfg=ForceModelConfig(central_body='sun',use_sun_and_planets=True,use_srp=True,use_relativity=True,adaptive_harmonics=True)
 fm=HPOPForceModel(ep,eg,lg,sc,cfg)
 initial=nav(0);init7=np.r_[initial,M0]
 def solve(a,b,y,F=None,rtol=2e-11):
  F=np.zeros(3) if F is None else F;mdot=-norms(F)/(ISP*G0)
  def fun(t,x):
   h=fm.acceleration(J+(t+T0)/DAY,x[:3],x[3:6],x[6]);return np.r_[x[3:6],h+F/(1000*x[6]),mdot]
  s=solve_ivp(fun,(a,b),y,rtol=rtol,atol=np.array([1.e-7]*3+[1.e-13]*3+[1.e-10]),method='DOP853',max_step=2*DAY if not mdot else min(30.,(b-a)/4),dense_output=True)
  if not s.success:raise RuntimeError(s.message)
  return s.sol
 # Sparse fixed training grid: 5 states every 30 days. No post-training reference states are used
 # in fit. Only SRP effective area and one constant correction to initial velocity are estimated.
 train=np.array([30.,60.,90.,120.,150.])*DAY; target=np.array([nav(t) for t in train])
 def calibrated(p):
  sc.area_m2=8.*p[0];y=init7.copy();y[3:6]+=p[1:]*.001;return y
 def residual(p):
  x=calibrated(p);trial=solve(0,train[-1],x);diff=trial(train).T[:,:6]-target
  diff[:,3:]*=DAY
  return diff.ravel()
 # Differentiation steps are explicitly scaled (area multiplier, initial velocity m/s).
 def jac(p):
  out=[]
  for e in np.diag([.002,.002,.002,.002]):
   out.append((residual(p+e)-residual(p-e))/(2*max(e)))
  return np.column_stack(out)
 guess=np.array([1.,0.,0.,0.]);oldres=residual(guess);best=least_squares(residual,guess,jac=jac,
      bounds=([.25,-1.,-1.,-1.],[3.,1.,1.,1.]),max_nfev=12,ftol=1.e-5,xtol=1.e-6,gtol=1.e-5)
 if not best.success: raise RuntimeError(best.message)
 y=calibrated(best.x);sc.area_m2=8.*best.x[0]
 # Effective dv from flanking OD velocities minus integrated external accelerations; finite
 # equivalent thrust only inside four PDS-listed RCS events. Never inserted at OD solution seams.
 # Duration/centroid derived from local OD acceleration, not represented as valve telemetry.
 # September TRM short relative to SPK cadence: fix physical duration by impulse / July effective
 # RCS thrust instead of interpreting the interpolation footprint as a measured firing duration.
 events=[];mass=M0
 for name,utc in BURNS:
  mid=et(utc)-T0; t=np.arange(mid-600,mid+900+1,5.);rv=np.vstack([nav(z) for z in t])
  grav=np.vstack([fm.acceleration(J+(z+T0)/DAY,st[:3],st[3:],mass) for z,st in zip(t,rv)])
  acc=np.vstack([(nav(z+2)[3:]-nav(z-2)[3:])/4 for z in t])-grav
  dvvec=((rv[-1,3:]-rv[0,3:])-trapezoid(grav,t,axis=0))*1000;dv=norms(dvvec);u=dvvec/dv
  signed=acc@u; area=trapezoid(signed,t);tc=mid+trapezoid((t-mid)*signed,t)/area
  # Preserve ~centroid and area without importing navigation states on coasts.
  # Threshold/cadence derived equivalent peak, not pulse timing; July DV peaks are observed in arc.
  peak=float(np.percentile(signed[signed>.5*np.max(signed)],75))*1000
  after=mass*math.exp(-dv/(G0*ISP)); impulse=(mass-after)*G0*ISP
  if name.startswith('DV4'):
   duration=dv/peak;force=impulse/duration
  else:
   force=float(np.median([e['effective_force_N'] for e in events]));duration=impulse/force
  assert 0<force<92 and 0<duration<600 and mass>after>DRY
  events.append(dict(name=name,representative_utc=utc,center_seconds_from_anchor=tc,start=tc-duration/2,end=tc+duration/2,
       equivalent_duration_s=duration,effective_force_N=force,force_icrf_N=(u*force).tolist(),inferred_dv_ms=float(dv),pre_mass_kg=mass,post_mass_kg=after))
  mass=after
 def full(x,precision):
  out=[];now=0.
  for ev in events:
   a,b=ev['start'],ev['end']
   c=solve(now,a,x,rtol=precision);out.append((now,a,c,'coast'));x=c(a)
   c=solve(a,b,x,np.array(ev['force_icrf_N']),rtol=precision);out.append((a,b,c,ev['name']));x=c(b);now=b
  out.append((now,END,solve(now,END,x,rtol=precision),'coast'))
  joins=max(norms(a[2](a[1])-b[2](b[0])) for a,b in zip(out[:-1],out[1:]));assert joins<1.e-6
  def evaluate(t):
   for left,right,sol,phase in out:
    if left-.0002<=t<=right+.0002:return sol(t),phase
   raise RuntimeError(t)
  return evaluate
 # Optional, explicitly distinct reconstruction mode. Use three sparse transfer-geometry constraints
 # before arrival; no changes to burn location, delta-v or thrust profiles. Only one set of global
 # parameters (initial velocity correction plus effective projected SRP area) throughout the trajectory.
 late_fit=('--arrival-fit' in sys.argv)
 added=np.array([et(z)-T0 for z in ('2013-05-01T00:00:00Z','2014-05-01T00:00:00Z','2015-12-02T00:00:00Z')]) if late_fit else np.array([])
 early_params=best.x.copy()
 if late_fit:
  added_targets=np.vstack([nav(t) for t in added]); all_times=np.r_[train,added]; targets=np.vstack([target,added_targets])
  characteristic=np.array([100.]*len(train)+[200.,200.,2.])
  # Dimensionless calibration residual: fixed design weights in km; not tracking uncertainties.
  # Fit terminal geometry heavily, reserve final four days, entire long intervals between constraints
  # and exactly published ignition/exit times as out-of-fit checks. Prior anchors only velocity scale.
  def obs(p):
   mod=full(calibrated(p),2e-11);v=np.stack([mod(t)[0][:6] for t in all_times])-targets
   return np.r_[(v[:,:3]/characteristic[:,None]).ravel(),(v[:,3:]*DAY/characteristic[:,None]).ravel(),(p[0]-1)/.8,p[1:]/.15]
  def jlate(p):
   y0=obs(p);return np.column_stack([(obs(p+e)-y0)/max(e) for e in np.diag([.001,.0005,.0005,.0005])])
  initcost=float(norms(obs(early_params))); b=least_squares(obs,early_params,jac=jlate,bounds=([.25,-.8,-.8,-.8],[3.,.8,.8,.8]),
                 max_nfev=9,ftol=3e-5,xtol=2e-6,gtol=1.e-5)
  best=b;y=calibrated(best.x);print('batch result',best.x,'calibration objective',initcost,'to',norms(best.fun),flush=True)
 sim=full(y,2e-11)
 # Prospective numerical check at stronger tolerance; no fitted reference reset.
 tight=full(y,4e-12)
 # Headline model independent integration, legacy at identical times. Reference exports are not model knots.
 raw=(D/'horizons_aka_rescue_5d.txt').read_text(encoding='utf8');head,table=raw.split('$$SOE')
 assert 'Planet-C (spacecraft) (-5)' in head and 'Sun (10)' in head and 'GEOMETRIC' in head and 'ICRF' in head and 'KM-S' in head
 ar=[row for row in csv.reader(io.StringIO(table.split('$$EOE')[0].strip()))]
 qs=np.array([(float(r[0])-J)*DAY-T0 for r in ar]);rv=np.array([[float(v) for v in r[2:8]] for r in ar])
 ok=(qs>=0)&(qs<=END);ts=qs[ok];truth=rv[ok];pred=np.vstack([sim(t)[0] for t in ts]);tr2=np.vstack([tight(t)[0] for t in ts]);spkref=np.vstack([nav(t) for t in ts])
 rows=list(csv.DictReader((H/'outputs/trajectories/AKATSUKI_full.csv').open(encoding='utf8')))
 ljd=np.array([float(r['jd_tdb']) for r in rows]);cols='x_helio_km y_helio_km z_helio_km vx_helio_kms vy_helio_kms vz_helio_kms'.split()
 old=np.vstack([np.interp(J+(T0+ts)/DAY,ljd,[float(r[k]) for r in rows]) for k in cols]).T
 # Exclude a full day around each finite-thrust calibration from scoring.
 keep=(ts>train[-1]+DAY)&np.all([abs(ts-(et(when)-T0))>DAY for _,when in BURNS],axis=0)
 if late_fit:keep &= np.all([abs(ts-t)>5*DAY for t in added],axis=0)
 before=keep&(ts<events[0]['start']-DAY)
 after=keep&(ts>events[-1]['end']+DAY)
 scores={}
 for tag,k in [('all_withheld_after_training',keep),('unbroken_multiyear_coast',before),('final_return_after_all_burns',after)]:
  scores[tag]={'start_utc':iso(T0+ts[k][0]),'end_utc':iso(T0+ts[k][-1]),'model':stats(pred[k],truth[k]),'legacy':stats(old[k],truth[k])}
 nd=stats(tr2,pred);assert nd['position_max_km']<2.
 print('scores',json.dumps(scores),flush=True)
 # Output contains model only, no archived reference states. Includes event boundaries to preserve 7D continuity.
 output_t=np.unique(np.r_[0.,np.arange(0.,END,DAY),END,*[z for ev in events for z in (ev['start'],ev['end'])]])
 outrows=[]
 for q in output_t:
  x,label=sim(q);outrows.append(dict(epoch_utc=iso(T0+q),jd_tdb=J+(T0+q)/DAY,phase=label,**dict(zip(cols,x[:6])),mass_kg=x[6],source='DOP853_7D_not_navigation_sampling'))
 save('physical_candidate_trajectory.csv',outrows)
 save('physical_holdout_residuals.csv',[dict(epoch_utc=iso(T0+q),used_for_scoring=int(k),pos_error_km=norms(a[:3]-b[:3]),vel_error_ms=1000*norms(a[3:6]-b[3:]),legacy_pos_error_km=norms(c[:3]-b[:3]),legacy_vel_error_ms=1000*norms(c[3:]-b[3:])) for q,k,a,b,c in zip(ts,keep,pred,truth,old)])
 final=sim(END)[0];ref=nav(END);veni=sp.spkgeo(299,T0+END,'J2000',10)[0]
 cmp={'end_utc':iso(T0+END),'end_state_error_km':norms(final[:3]-ref[:3]),'end_velocity_error_ms':norms(final[3:6]-ref[3:])*1000,
      'true_venus_distance_km':norms(ref[:3]-veni[:3]),'model_venus_distance_km':norms(final[:3]-veni[:3])}
 details=dict(status='INTERNAL PHYSICAL CANDIDATE ONLY; NOT accepted as a complete launch-to-end reconstruction',
   scope_start_utc=iso(T0),scope_end_utc=iso(T0+END),duration_days=END/DAY,rows=len(outrows),no_midarc_state_resets=True,
   physical_force_model='Repository heliocentric HPOP: Sun, DE440s N-body differential gravitation, conical-shadow SRP, solar 1PN; DOP853 7D; 4 documented 2015 RCS events only. Solver evaluation never calls a spacecraft SPK.',
   calibration=dict(anchor_utc=iso(T0),anchor='one geometric -5 relative to Sun J2000 PDS state',training_utc=[iso(T0+t) for t in train],
     post_DV3_mass_kg=M0,mass_source='legacy reconstructed model, not measured',effective_Isp_s=ISP,nominal_Cr=1.35,
     area_nominal_m2=8.,fitted_effective_area_m2=sc.area_m2,initial_velocity_correction_ms=best.x[1:].tolist(),training_residual_before_and_after=[float(norms(oldres)),float(norms(best.fun))],
     burn_parameters='OD-conditioned equivalent mean RCS thrust/duration; August JAXA results confirm July maneuvers; September trim is in the mission SPK event table. Absolute thrust, mass, and pulse histories not telemetry; no attitude control microimpulses fabricated.',
     burn_calibration_margin='10 min before to 15 min after each action; full 24 h on each side excluded from validation. Days after last burn are strictly forward.',
     withheld_truth='Same-lineage geometric JPL Horizons -5 / Sun, ICRF, km-s, JD TDB; not independent radiometric tracking. PDS navigation only used for initial/5 training states/4 local burn windows.',
    ),burns=events,holdout=scores,numerical_tighter_tolerance=nd,SPK_vs_Horizons_same_lineage=stats(spkref,truth),return_endpoint=cmp,
    full_lifecycle_blockers=['Launch/ascent before spacecraft separation is not a spacecraft-only navigation arc. Separation to first SPK requires explicit independent accuracy evidence for a backcast.',
    '2010 original transfer, failed 2010 VOI and 2011 test/jettison/phasing not integrated into THIS trajectory; no state stitching to legacy.',
    'The return residual at the final approach is not precision VOI initialization. The overlapping 2015 navigation solutions jump across a source switch that is not an actual burn; no fictitious delta-v.',
    '2015-12-20 VOI-R2, 2016-04-04 PC1, 2020-10-07 PC2, long observation/attitude effects and weekly OD changes to April 2024 still require continuous validation; no 2025 tracking implied.'])
 dump(OUT/'physical_candidate_summary.json',details); print(json.dumps(cmp,indent=2))
 if late_fit:
  details['calibration'].update(added_sparse_training_epochs_utc=[iso(T0+t) for t in added],design_weights_km=[100.]*len(train)+[200.,200.,2.],
      early_only_global_parameters=early_params.tolist(),arrival_fit_parameters=best.x.tolist(),weighted_objective_before_after=[initcost,float(norms(best.fun))],
      identifiability='Same-lineage sparse batch calibration; not an independent four-year open-loop prediction. No state resets, steering patches or burn changes; final 4 days not fitted.')
  details['calibration']['training_residual_before_and_after']=None
  dump(OUT/'physical_candidate_summary.json',details)
 ep.close();sp.kclear()
if __name__=='__main__':
 if '--arrival-fit' in sys.argv:
  OUT=OUT/'design_trials'/'early_and_approach';OUT.mkdir(exist_ok=True,parents=True)
 main()

