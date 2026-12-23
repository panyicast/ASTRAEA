"""One continuous, finite-mass MESSENGER first-year dynamical reconstruction (NOT a full-mission solution).
Use: python -B build.py --root ASTRAEA --cache directory_containing_the_NAIF_inputs --out output_directory
Only calibration and evaluation query SPICE spacecraft -236. The ODE only uses planet/moon tables.
"""
from pathlib import Path
import sys,os,csv,gzip,io,json,re,argparse,hashlib
from collections import Counter
import numpy as np
import spiceypy as sp
from scipy.interpolate import CubicHermiteSpline
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar,lsq_linear

D=np.linalg.norm; DAY=86400.; AU=149597870.7;CS=299792.458
K='msgr_040803_150430_150430_od431sc_2.bsp'
BASE='https://naif.jpl.nasa.gov/pub/naif/pds/data/mess-e_v_h-spice-6-v1.0/messsp_1000/'
# Pulse durations and achieved delta-v: Propulsion System Flight Performance Table 1.
# Mass used: Tables 2 and 3 (includes settling and ACS). Composite rectangular burn is equivalent, not valve telemetry.
BURNS=[('TCM-1','2004-08-24T21:00:07',203.,17.901,8.880),('TCM-2','2004-09-24T18:00:00',62.93,4.589,2.354),('TCM-3','2004-11-18T19:30:00',48.93,3.247,1.705),
       ('TCM-5','2005-06-23T14:30:00',171.23,1.103,.715),('TCM-6','2005-07-21T18:00:01',22.73,.150,.100)]
MU=132712440017.987;GM=np.array([398600.4415,4902.800582,22032.080,324858.599,42828.314258,126712767.858,37940626.061,5794549.007,6836534.064])[:,None]
IDS=[399,301,1,2,4,5,6,7,8]
def sha(f):
 with f.open('rb') as fp:return hashlib.file_digest(fp,'sha256').hexdigest()
def jq(p,obj):p.write_text(json.dumps(obj,indent=2,ensure_ascii=False,allow_nan=False)+'\n','utf8')
def et(s):return sp.str2et(s)
def utc(t):return sp.et2utc(float(t),'ISOC',6)+'Z'
def S(body,t,ctr=10):return sp.spkezr(str(body),float(t),'J2000','NONE',str(ctr))[0]
def units(y):
 r,v=y[:3],y[3:6];rad=r/D(r);normal=np.cross(r,v);normal/=D(normal);return np.column_stack([rad,np.cross(normal,rad),normal])
def metrics(pred,truth):
 d=pred[:,:6]-truth;dr=D(d[:,:3],axis=1);dv=D(d[:,3:],axis=1)*1000
 return {'n':len(d),'position_rmse_km':float(np.sqrt(np.mean(dr*dr))),'velocity_rmse_m_s':float(np.sqrt(np.mean(dv*dv))),'position_max_km':float(max(dr)),'velocity_max_m_s':float(max(dv))}
def main(hook=None):
 arg=argparse.ArgumentParser();arg.add_argument('--root',type=Path,required=True);arg.add_argument('--reuse-fit',type=Path,help='Optional previous summary.json: freeze saved optimized coefficients for a fast independent rerun');arg.add_argument('--cache',type=Path,required=True);arg.add_argument('--out',type=Path,default=Path(__file__).resolve().parent);a=arg.parse_args()
 root=a.root.resolve();out=a.out.resolve();cache=a.cache.resolve();out.mkdir(exist_ok=True,parents=True);os.chdir(cache)
 sys.path.insert(0,str(root/'hpop/src'));from lunar_hpop.gravity import SphericalHarmonicsGravity
 from lunar_hpop.time_frames import earth_rotation_matrix
 sp.kclear();sp.furnsh('naif0012.tls');sp.furnsh(K)
 gf=root/'hpop/data/gravity/earth_gravity.json';earth=SphericalHarmonicsGravity.from_json(gf)
 win=sp.spkcov(K,-236);assert sp.wncard(win)==1;w0,w1=sp.wnfetd(win,0)
 impact=et('2015-04-30T19:26:01.166');launch=et('2004-08-03T06:15:56.537');assert w1>=impact
 ini=et('2004-08-04T00:00:00');end=et('2005-09-02T12:00:00');fly=et('2005-08-02T19:13:08');axis1=et('2005-03-08T12:00:00');axis2=et('2005-06-14T12:00:00')
 # Avoid uncertain launch-day desaturation; never propagate backwards or synthesize launcher ascent.
 # DE405-family ephemeris bundled by KinetX: use no second planetary SPK; spacecraft table is never interpolated.
 times=np.arange(ini-7200,end+7201,7200.);pv=np.array([sp.spkezr(str(i),times,'J2000','NONE','10')[0] for i in IDS]).transpose(1,0,2)
 ep=CubicHermiteSpline(times,pv[:,:,:3],pv[:,:,3:],axis=0); y0=np.r_[S(-236,ini),1107.25]
 print('planet ephemeris ready',len(times),flush=True)
 def g(t,y):
  r=y[:3];v=y[3:6];n=D(r);b=ep(t);dr=b-r; acc=-MU*r/n**3+np.sum(GM*(dr/np.sum(dr**2,1)[:,None]**1.5-b/np.sum(b**2,1)[:,None]**1.5),axis=0)
  acc+=MU/CS**2/n**3*((4*MU/n-v@v)*r+4*(r@v)*v)
  if D(dr[0])<2e6:
   R=earth_rotation_matrix(2451545.+t/DAY);acc+=R.T@earth.accel_perturbation(R@(-dr[0]),adaptive=False)
  return acc
 def numer(t0,t1,y,force,step=43200.):
  def f(t,Y):
   a,md=force(t,Y)
   return np.r_[Y[3:6],g(t,Y)+a,md]
  k=solve_ivp(f,(t0,t1),y,dense_output=True,rtol=1.e-12,atol=[1.e-7]*3+[1e-13]*3+[1e-10],max_step=step,method='DOP853')
  if not k.success:raise ArithmeticError(k.message)
  return k
 def optacc(t,y,coef):
  # Effective radial + lateral radiation response in heliocentric orbital RTN, divided by (fixed physical) m.
  return (4.56e-6/1000.)*(AU/D(y[:3]))**2*(units(y)@coef)/y[6]
 zero=lambda t,y:(np.zeros(3),0.)
 # Three short calibration windows, well away from flyby and burns; one effective optical area vector per attitude regime.
 # Estimate optical response from endpoint velocity mismatch of a locally seeded gravity-only coast. Those temporary
 # short fits are NOT substituted into the main trajectory. All three coefficients bounded; parameter is not flight telemetry.
 cal=[('2004-08-13','2004-08-18'),('2005-03-19','2005-03-24'),('2005-06-15','2005-06-20')]
 optical=[];excluded=[];calfit=[]
 for x,z in cal:
  lo=et(x+'T00:00:00');hi=et(z+'T00:00:00');excluded+=[(lo,hi)]
  mi=1107.25-sum(b[4] for b in BURNS if et(b[1])<lo);start=np.r_[S(-236,lo),mi]
  coast=numer(lo,hi,start,zero);dy=S(-236,hi)[3:]-coast.y[3:6,-1]
  # Vary each effective projected area by 10 m2; short forward sensitivities include tidal response.
  jac=np.array([(numer(lo,hi,start,lambda t,Y:(optacc(t,Y,v),0.)).y[3:6,-1]-coast.y[3:6,-1])/10 for v in 10*np.eye(3)]).T
  raw=np.linalg.solve(jac,dy);coef=np.clip(raw,[1,-8,-8],[35,8,8])
  optical.append(coef);calfit.append({'start_utc':utc(lo),'end_utc':utc(hi),'raw_CrA_m2_RTN':raw.tolist(),'bounded_m2_RTN':coef.tolist()})
 def srp(t,y,coefs):return optacc(t,y,coefs[0 if t<axis1 else 1 if t<axis2 else 2])
 # Direction from gravity-corrected local navigation velocities; estimated integrated impulse also recorded.
 # A 6-min flank on each side prevents attributing finite navigation-window alignment to the force.
 scheduled=[]
 for name,ut,dur,dvm,dm in BURNS:
  ti=et(ut);lo=ti-360.;hi=ti+dur+360.;excluded.append((lo,hi));m0=1107.25-sum(b[4] for b in BURNS if et(b[1])<ti)
  local=np.r_[S(-236,lo),m0];natural=numer(lo,hi,local,lambda t,Y:(srp(t,Y,optical),0.),120.)
  impulse=(S(-236,hi)[3:]-natural.y[3:6,-1])*1000.;unit=impulse/D(impulse)
  scheduled.append(dict(name=name,t=ti,duration_s=dur,achieved_dv_ms=dvm,navigation_local_dv_ms=float(D(impulse)),direction_icrf=unit.tolist(),propellant_kg=dm,calibration_half_flank_s=360.))
 print('optical',calfit,'burns',[v['navigation_local_dv_ms'] for v in scheduled],flush=True)
 def replay(coefs,mag_from_od,seed=y0,step=43200.,stop=end):
  ev=sorted(set([ini,stop]+[t for t in [axis1,axis2]+[q for b in scheduled for q in [b['t'],b['t']+b['duration_s']]] if ini<t<stop]))
  pieces=[];Y=seed.copy()
  for lo,hi in zip(ev,ev[1:]):
   burn=next((b for b in scheduled if b['t']<=.5*(lo+hi)<b['t']+b['duration_s']),None)
   if burn:
    dm=burn['propellant_kg'];m0=Y[6];flow=dm/burn['duration_s']
    dv=burn['navigation_local_dv_ms'] if mag_from_od else burn['achieved_dv_ms']
    u=np.array(burn['direction_icrf']);F=flow*dv/np.log(m0/(m0-dm))
    effort=lambda t,y:(srp(t,y,coefs)+F*u/y[6]*.001,-flow)
   else:effort=lambda t,y:(srp(t,y,coefs),0.)
   arc=numer(lo,hi,Y,effort,step if burn is None else min(5.,step))
   pieces.append(arc);Y=arc.y[:,-1]
  def eval_times(t):
   vals=[];starts=np.array([s.t[0] for s in pieces]);j=starts.searchsorted(t,side='right')-1
   for u,i in zip(t,j):
    assert i>=0 and u<=pieces[i].t[-1]+1e-6;vals.append(pieces[i].sol(u))
   return np.array(vals)
  return eval_times,pieces
 # Nominal telemetry burn magnitudes vs equivalent impulses from independently reconstructed orbit. Explore honestly,
 # with the reported tuned method chosen by provenance (reconstructed flight vector), not re-seeding at encounters.
 # Estimate fixed force coefficients and one correction to the initial velocity from sparse PRE-flyby nav epochs.
 # No subsequent satellite states enter the ODE. Hold the flyby and the full following month out.
 anchors=np.array([et('2004-08-20T00:00:00'),*[et(d+'T00:00:00') for d in ('2004-09-15','2004-10-15','2004-12-15','2005-02-15','2005-04-15','2005-06-01','2005-07-06','2005-07-25','2005-07-29')]])
 for epoch in anchors:excluded.append((epoch-12*3600,epoch+12*3600))
 observed=np.array([S(-236,t) for t in anchors]);optical=np.array(optical);p0=np.zeros(12)
 def config(p):
  correction=np.r_[np.zeros(3),p[:3]/1000.,0.];return y0+correction,optical+p[3:].reshape(3,3)
 def objective(p):
  ystart,opt=config(p);piece,_=replay(opt,True,ystart,stop=anchors[-1]);rr=piece(anchors)[:,:6]-observed
  # Contractual calibration weights for this solution only, not measurement/mission uncertainties.
  weights=np.ones(len(anchors));weights[-2:]=3.;return (rr*np.array([1.]*3+[86400.]*3)*weights[:,None]).ravel()
 lower=np.r_[[-.08]*3,[-3.]*9];upper=-lower
 steps=np.r_[[.025]*3,[.25]*9];re=np.r_[[20.]*3,[1.]*9]
 saved=a.reuse_fit.resolve() if a.reuse_fit else None
 if saved is not None:
  prior=json.loads(saved.read_text('utf8')); assert prior['pure_reference_coverage']['sha256']==sha(cache/K)
  p0=np.array(prior['calibration']['global_sparse_refinement']['parameters'],float);assert p0.size==12 and np.all(p0>=lower-1.e-9) and np.all(p0<=upper+1.e-9)
 for idx in range(0 if saved else 2):
  res=objective(p0);jac=np.column_stack([(objective(p0+step)-res)/dt for step,dt in zip(np.diag(steps),steps)])
  fit=lsq_linear(np.vstack((jac,np.diag(re))),np.r_[-res,-p0*re],bounds=(lower-p0-1e-12,upper-p0+1e-12))
  p0+=fit.x
  print('global pre-encounter calibration',idx, np.linalg.norm(res),p0,flush=True)
 ystart,opt=config(p0)
 if hook is not None:
  return hook(root=root,cache=cache,out=out,handoff=end,stage_ini=ini,replay=replay,ystart=ystart,opt=opt.copy(),stage_params=p0.copy(),excluded=excluded.copy(),early_burns=scheduled,stage_anchors=anchors,first_earth=fly)
 model,pieces=replay(opt,True,ystart);local_only,_=replay(optical,True)
 nominal,_=replay([np.array([8.775,0.,0.])]*3,False)
 tel,_=replay(optical,False)
 # Sparse on-trajectory calibration: none beyond the initial state. Evaluate each held-out epoch on a fixed daily grid;
 # exclude optical training WINDOWS and the TCM flanks. Separate pre/post encounter so the easier pre-flyby fit cannot hide failures.
 ttest=np.unique(np.r_[np.arange(ini+12*3600,end,DAY),np.arange(fly-DAY,fly+DAY,1800),end])
 keep=np.ones(len(ttest),bool)
 for lo,hi in excluded:keep&=~((ttest>=lo)&(ttest<=hi))
 ts=ttest[keep];ref=np.array([S(-236,t) for t in ts]);pred=model(ts)
 legacy_path=root/'hpop/outputs/trajectories/MESSENGER_full.csv'
 with legacy_path.open(encoding='utf8') as f:ll=list(csv.DictReader(f))
 jt=np.array([float(v['jd_tdb']) for v in ll]);cols=[f'{i}_helio_km' for i in 'xyz']+[f'v{i}_helio_kms' for i in 'xyz']
 old=np.array([[float(row[c]) for c in cols] for row in ll]);legacy=np.column_stack([np.interp(2451545+ts/DAY,jt,q) for q in old.T])
 # Numerical error audit from identical physical parameters and seed; not another public model.
 tight,_=replay(opt,True,ystart,step=21600.); numerical=metrics(tight(ts),pred[:,:6])
 score={}
 for nm,mask in [('all',np.ones(len(ts),bool)),('before_flyby_day',ts<fly-DAY),('encounter_48h',abs(ts-fly)<=DAY),('after_flyby_day',ts>fly+DAY)]:
  score[nm]={key:metrics(x[mask],ref[mask]) for key,x in [('legacy_same_epoch',legacy),('nominal_optical_reported_burns',nominal(ts)),('calibrated_optical_reported_burns',tel(ts)),('local_optical_nav_burns',local_only(ts)),('continuous_refit_nav_burns',pred)]}
 def edge(z):
  dv=np.array([float(z)]);return D(model(dv)[0,:3]-ep(z)[0])
 ca=minimize_scalar(lambda rel:edge(fly+rel),bounds=(-7200,7200),method='bounded',options={'xatol':1e-5})
 truth_ca=minimize_scalar(lambda rel:D(S(-236,fly+rel,399)[:3]),bounds=(-7200,7200),method='bounded',options={'xatol':1e-5})
 actual={'reference_utc':utc(fly+truth_ca.x),'model_utc':utc(fly+ca.x),'reference_geocentric_radius_km':float(truth_ca.fun),'model_geocentric_radius_km':float(ca.fun),'delta_closest_radius_km':float(ca.fun-truth_ca.fun),'delta_time_s':float(ca.x-truth_ca.x)}
 # Export only ODE dense output, not SPK positions. Higher sampling around flyby/TCMs changes storage cadence only.
 texport=np.unique(np.r_[ini,end,np.arange(ini,end,6*3600),np.arange(fly-DAY,fly+DAY,120.),*[np.arange(b['t']-120,b['t']+b['duration_s']+125,5.) for b in scheduled],*[v for b in scheduled for v in (b['t'],b['t']+b['duration_s'])]])
 vals=model(texport);assert np.isfinite(vals).all() and np.max(np.diff(vals[:,6]))<1.e-8 and np.min(vals[:,6])>500.
 with io.TextIOWrapper(gzip.GzipFile(filename='',fileobj=(out/'dynamics.csv.gz').open('wb'),mode='wb',mtime=0),encoding='utf8',newline='') as stream:
  wr=csv.writer(stream);wr.writerow(['epoch_utc','et_tdb_s_since_J2000','phase','x_helio_km','y_helio_km','z_helio_km','vx_helio_kms','vy_helio_kms','vz_helio_kms','mass_kg'])
  for t,v in zip(texport,vals):
   phase=next((b['name'] for b in scheduled if b['t']<=t<=b['t']+b['duration_s']),'coast');wr.writerow([utc(t),f'{t:.7f}',phase,*[f'{i:.12f}' for i in v]])
 edgejump=max(D(pieces[i-1].y[:,-1]-pieces[i].y[:,0]) for i in range(1,len(pieces)))
 asig=[]
 for f in sorted(cache.glob('orecon*_sigmas_m.asc')):
  pairs=[]
  for ln in f.read_text('ascii',errors='replace').splitlines():
   head=ln.split('%')[0].split()
   if len(head)!=7:continue
   try:pairs.append([float(i) for i in head])
   except ValueError:pass
  q=np.array(pairs);asig.append({'source_url':BASE+'document/spkrecon/'+f.name,'sha256':sha(f),'n_formal_samples':len(q),'start_utc':utc(np.min(q[:,1])),'end_utc':utc(np.max(q[:,1])),'axis_order':['radius','along_track','orbit_normal'],'median_reported_1sigma_km':np.median(q[:,4:7],axis=0).tolist()})
 summary={'mission':'MESSENGER','release_status':'NOT_ACCEPTED_FULL_LIFECYCLE','trajectory_kind':'7D continuous physical numerical integration, heliocentric J2000, geometric km and km/s, ET/TDB seconds, no spacecraft SPK queries inside integration; never remapped to a new spacecraft state. One exported trajectory only.',
 'scope':{'modeled_start_utc':utc(ini),'modeled_end_utc':utc(end),'days':(end-ini)/DAY,'rows':len(texport),'launch_utc':utc(launch),'impact_utc':utc(impact),'state_seed_from':'OD431_2 only at model start; after poorly time-tagged 0.46 m/s 3 Aug wheel desaturation.',
 'initial_mass_kg':y0[6],'final_mass_kg':float(vals[-1,-1]),'summed_reported_fuel_kg':float(sum(b[4] for b in BURNS)),'mass_status':'Initial 1107.25 kg is published departure mass proxy. Small launch-day attitude control expenditure is unquantified here. Relative burn mass use comes from flight report, not a fitted tank level.'},
 'pure_reference_coverage':{'spacecraft_id':-236,'spkcov_windows':1,'uninterrupted_start_utc':utc(w0),'uninterrupted_end_utc':utc(w1),'liftoff_to_reference_gap_s':w0-launch,'after_impact_reference_s_discarded':w1-impact,'includes_launch_vehicle_ascent':False,'file_label_stop_not_spacecraft_stop':True,'kernel':K,'sha256':sha(cache/K),'pds_label':BASE+'data/spk/'+K.replace('.bsp','.lbl'),'kind':'PDS ACTUAL; OD431 solution 2, not predictions; includes planet states. Reference only; not output as dynamical trajectory.'},
 'tracking_weights_not_state_error':'KinetX RECON001 archive comments list 1-sigma observational weights for range/Doppler. These are measurement weights, not 3-sigma spacecraft-position requirements. Later orbital reconstruction files report formal uncertainties, not realized errors.',
 'formal_orbit_uncertainty_only':asig,'force_model':'Solar monopole + 1PN, differential gravity of eight major planets plus Moon, rotating EGM96 8x8 near Earth, effective attitude-regime radiation response, five finite composite monitored thruster burns with linear mass flow. Earth/vectors from matching official planetary ephemeris bundled in OD431; only external bodies in RHS. Eclipse and full articulated surface response not modeled; no atmospheric drag at flyby.',
 'calibration':{'optical_windows':calfit,'global_sparse_refinement':{'epochs_utc':[utc(t) for t in anchors],'details':'10 pre-encounter position/velocity observations, ±12 h around each excluded from scoring. One initial velocity adjustment (each axis ±0.08 m/s) and three radiation coefficient deviations per each of three physical attitude regimes (±3 m²); no position/velocity resets. Initial position unchanged. Last fitted epoch 4.8 days before Earth encounter; no flyby or outbound trajectory observations used for fit. Coefficients fitted to MESSENGER navigation, not independent radiometry.',
 'parameters':p0.tolist(),'initial_velocity_offset_m_s':p0[:3].tolist(),'final_CrA_m2_by_regime_RTN':opt.tolist(),'relative_scales':'Position and velocity-day residuals; final two pre-flyby calibration epoch weights 3, other weights 1. Regularization on deviation from local optical model and source velocity. No ESA/NASA requirement implied.'},'force_model_equivalent_parameters':'Effective CrA RTN constrained (radial 1..35 m², lateral ±8 m²) from endpoint residuals, not direct measurements. Boundaries are noon UTC proxies for reported 8 March / 14 June flips with exact times unavailable.',
 'burns':[dict(b,utc=utc(b['t'])) for b in scheduled],'excluded_from_holdout':'all calibration windows and burn flanks; exact sparse calibration timestamps may constrain neighboring OD arcs. Single spacecraft initial state; never nudged, piece boundaries continuous. No independent raw DSN reprocessing.'},
 'heldout_against_official_navigation':score,'closest_earth_flyby':actual,'half_maxstep_model_difference':numerical,'maximum_ODE_join_state_jump':float(edgejump),'legacy_interpolation':'Positions and velocities independently linearly interpolated in same frame/time from existing CSV. Old full-flight model is preserved.',
 'unmodeled_intervals':[{'start':utc(launch),'stop':utc(ini),'why':'No OD431 spacecraft record pre-TIP (about 57m39s postlaunch). Subday launch-day wheel desaturation not modeled.'},{'start':utc(end),'stop':utc(impact),'why':'Later DSM, Venus/Mercury flybys, capture, 4,104 Mercury revolutions, momentum dumps, corrections and terminal impact not yet replayed as one uninterrupted integration.'}],
 'next_boundaries':['Extend same output state through DSM-1 and both Venus flybys; reconstruct dated TCM/CMD force integrals and attitude/SRP changes. Quantify flyby residuals before proceeding.',
 'Recover cruise force histories for all three Mercury flybys, DSM, and MOI timed mass/thrust history. No restart at Mercury from a new navigation record.',
 'Four Mercury years need pointing-dependent SRP, Mercury gravity/thermal forces, OCM, frequent momentum dumps and terminal propulsive/helium campaign; compare independent phasewise radiometric records where available. No precision guarantee if data incomplete.'],
 'sources':{'mission':'https://science.nasa.gov/mission/messenger/','final_impact':'https://science.nasa.gov/photojournal/best-determination-of-messengers-impact-location/','propulsion':'Wiley et al., MESSENGER Propulsion System Flight Performance, Tables 1-3, https://studylib.net/doc/13623148/messenger-propulsion-system-flight-performance','maneuver_times':'McAdams et al. AIAA 2008-7367 Table 3, https://doi.org/10.2514/6.2008-7367','public_flight_design':'https://www.jhuapl.edu/sites/default/files/2024-09/34-01-McAdams.pdf','launch_mass':'AAS 11-546, MESSENGER – Six Primary Maneuvers, Six Planetary Flybys, and 6.6 Years to Mercury Orbit','gravity_hash':sha(gf),'legacy_hash':sha(legacy_path),'lsk_sha256':sha(cache/'naif0012.tls')},'accuracy_gate':'No end-to-end propagated trajectory, independent error bound or project-approved whole-life threshold. Do not promote. No public variant or primary overwritten.'}
 jq(out/'summary.json',summary);print('SCORES',score,'FLYBY',actual,flush=True);sp.kclear()
if __name__=='__main__':main()
