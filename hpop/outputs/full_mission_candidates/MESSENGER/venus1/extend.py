"""Continue one and the same first-year physical MESSENGER solution across Venus-1. Requires stage-1 --reuse-fit."""
import numpy as np,spiceypy as sp, json,csv,gzip,io
from pathlib import Path
from scipy.interpolate import CubicHermiteSpline
from scipy.integrate import solve_ivp
from scipy.optimize import lsq_linear,minimize_scalar
import first_stage as core
D=np.linalg.norm;DAY=86400.;S=core.S;et=core.et;utc=core.utc
def extend(*,root,cache,out,handoff,stage_ini,replay,ystart,opt,stage_params,excluded,early_burns,stage_anchors,first_earth):
 from lunar_hpop.time_frames import venus_rotation_matrix
 from lunar_hpop.gravity import SphericalHarmonicsGravity
 venus=SphericalHarmonicsGravity.from_json(root/'hpop/data/gravity/venus_gravity.json')
 VCA=et('2006-10-24T08:34:00');end=et('2006-11-23T00:00:00');ts=np.arange(handoff-7200,end+7400,7200.)
 bodies=np.array([sp.spkezr(str(i),ts,'J2000','NONE','10')[0] for i in core.IDS]).transpose(1,0,2);P=CubicHermiteSpline(ts,bodies[:,:,:3],bodies[:,:,3:],axis=0)
 def gravity(t,y):
  r=y[:3];v=y[3:6];n=D(r);b=P(t);dr=b-r
  a=-core.MU*r/n**3+np.sum(core.GM*(dr/np.sum(dr*dr,1)[:,None]**1.5-b/np.sum(b*b,1)[:,None]**1.5),axis=0)
  a+=core.MU/core.CS**2/n**3*((4*core.MU/n-v@v)*r+4*(r@v)*v)
  if D(dr[3])<1e6:
   B=venus_rotation_matrix(2451545+t/DAY);a+=B.T@venus.accel_perturbation(B@(-dr[3]),adaptive=False)
  return a
 def press(t,y,v):return (4.56e-9*(core.AU/D(y[:3]))**2/y[6])*(core.units(y)@v)
 def integrate(lo,hi,Y,extra,step=80000.):
  def rhs(t,y):
   a,q=extra(t,y);return np.r_[y[3:6],gravity(t,y)+a,q]
  sol=solve_ivp(rhs,(lo,hi),Y,method='DOP853',rtol=1e-12,atol=[1e-7]*3+[1e-13]*3+[1e-10],dense_output=True,max_step=step)
  if not sol.success:raise RuntimeError(sol.message)
  return sol
 zero=lambda t,y:(np.zeros(3),0.)
 # Known event dates with uncertain absolute epoch for momentum dumps: locate on the date using ONLY short maneuver data.
 # No navigation states queried by the main integration.
 # The two published flight-control records carry true first/last firing UTC, EME2000 residual delta-v (mm/s) and spent mass (g).
 # No date scan/state-difference impulse is needed for these two events. Keep their difference vs OD as a diagnostic.
 csvmdm=cache/'radio_aux/mess_rs_mdm.csv'; xmlmdm=cache/'radio_aux/mess_rs_mdm.xml'
 if not csvmdm.is_file():csvmdm=Path(__file__).resolve().parent/'radio_aux/mess_rs_mdm.csv';xmlmdm=csvmdm.with_suffix('.xml')
 assert core.sha(csvmdm)=='b3ad9a6cc3f98cd129409f758a36a35e9f21b5550a831d7add618804d2badab2' and core.sha(xmlmdm)=='26e0f26ce5bfcc7b7146c45474fafcb5dc9d0050c15b880f21cfd15f40dd52b4'
 assert 'in EME2000 coordinates' in xmlmdm.read_text('utf8')
 with csvmdm.open(encoding='ascii') as mf:dr=list(csv.reader(mf))
 cmd=[];cmddata={}
 for i in (0,1):
  rr=dr[i];name='CMD-'+str(i+1);assert rr[0].split()==['CMD',str(i+1)]
  lo,hi=[et(k) for k in rr[8:10]];dv=np.array(rr[11:14],float)/1000.;dm=float(rr[14])/1000.
  cmd.append((lo,hi-lo));cmddata[name]=(dv,dm);excluded.append((lo-240.,hi+240.))
 # Actual event effects via spacecraft flight performance and KinetX fit, not designed target delta-V. Known OMS total fuel kept;
 # for missing propellant quantities use explicit rocket-equation estimates with hardware Isp (not telemetry).
 events=[
 ('DSM-1',et('2005-12-12T11:30:00'),553.,315.6334,106.42,316),
 ('CMD-1',*cmd[0],.011,cmddata['CMD-1'][1],227),('TCM-10',et('2006-02-22T16:00:00'),135.,1.2807,.901,142.8),
 ('CMD-2',*cmd[1],.036,cmddata['CMD-2'][1],227),('TCM-11A',et('2006-09-12T23:00:00'),54.,.835,None,230),
 ('TCM-11B',et('2006-09-12T23:10:00'),235.,1.444,None,188.8),('TCM-12',et('2006-10-05T22:30:00'),58.,.5014,None,142.8)]
 stage_frozen,stages=replay(opt,True,ystart);frozen_handoff=stages[-1].y[:,-1].copy();m=frozen_handoff[6]
 # Reference force window around each burn; distinct TCM-11A/B windows must not overlap each other's burns.
 bset=[]
 for name,ti,du,reported,spent,isp in events:
  flank=90. if name.startswith('TCM-11') else 240.;lo=ti-flank;hi=ti+du+flank
  y=np.r_[S(-236,lo),m];z=integrate(lo,hi,y,lambda t,y:(press(t,y,np.array([15.,0.,0.])),0.),60.).y[:,-1]
  delta=(S(-236,hi)[3:]-z[3:6])*1000.;amp=D(delta);un=delta/amp
  navamp=float(amp)
  if name in cmddata:
   dv,_=cmddata[name];amp=D(dv);un=dv/amp
  dm=spent if spent is not None else m*(1-np.exp(-amp/(9.80665*isp)))
  bset.append(dict(name=name,t=ti,utc=utc(ti),duration_s=du,published_dv_ms=reported,nav_dv_ms=navamp,model_dv_ms=float(amp),model_dv_source=('PDS MDM EME2000 onboard residual' if name in cmddata else 'gravity-corrected local OD431 navigation window'),direction=un.tolist(),mass_drop_kg=dm,mass_from=('flight report' if spent is not None else 'effective rocket-equation estimate from impulse and hardware Isp; attitude fuel unknown'),isp_model_s=isp,calibration_start_utc=utc(lo),calibration_end_utc=utc(hi)))
  excluded.append((lo,hi));m-=dm
 print('stage2 finite events:',[(b['name'],round(b['nav_dv_ms'],4),round(b['duration_s'],2)) for b in bset],flush=True)
 # Four short local optical calibration windows; interpolate effective area coefficients over time, not state vectors.
 windows=[('2005-10-10','2005-10-14'),('2006-02-03','2006-02-07'),('2006-06-10','2006-06-14'),('2006-09-25','2006-09-29')]
 ctr=[];optical=[];training=[]
 for da,db in windows:
  lo,hi=et(da+'T00:00:00'),et(db+'T00:00:00');excluded.append((lo,hi));ctr.append((lo+hi)/2)
  mass=frozen_handoff[6]-sum(b['mass_drop_kg'] for b in bset if b['t']<lo);Y=np.r_[S(-236,lo),mass];natural=integrate(lo,hi,Y,zero).y[3:6,-1];res=S(-236,hi)[3:]-natural
  jac=np.array([(integrate(lo,hi,Y,lambda t,y:(press(t,y,q),0.)).y[3:6,-1]-natural)/10. for q in 10*np.eye(3)]).T
  raw=np.linalg.solve(jac,res);bounded=np.clip(raw,[1,-8,-8],[35,8,8]);optical.append(bounded)
  training.append(dict(start=utc(lo),end=utc(hi),raw_CrA_RTN=raw.tolist(),bounded=bounded.tolist()))
 ctr=np.array(ctr);optical=np.array(optical)
 grid=sorted(set([handoff,end,*ctr,*[v for b in bset for v in (b['t'],b['t']+b['duration_s'])]]))
 def run(Y,coef,stop=end,step=80000.):
  parts=[];bounds=[*filter(lambda v:v<stop,grid),stop];y=Y.copy()
  for lo,hi in zip(bounds,bounds[1:]):
   bm=next((b for b in bset if b['t']<=(lo+hi)/2<b['t']+b['duration_s']),None);m0=y[6]
   u=np.zeros(3);flow=0.
   if bm:
    dm=bm['mass_drop_kg'];flow=dm/bm['duration_s'];u=bm['model_dv_ms']*flow/np.log(m0/(m0-dm))*np.array(bm['direction'])
   c0=np.array([np.interp(lo,ctr,v) for v in coef.T]);c1=np.array([np.interp(hi,ctr,v) for v in coef.T]);sl=(c1-c0)/(hi-lo)
   def extra(t,y):return press(t,y,c0+(t-lo)*sl)+u*.001/y[6],-flow
   z=integrate(lo,hi,y,extra,min(step,5.) if bm else step);parts.append(z);y=z.y[:,-1]
  def query(t):
   ii=np.searchsorted(bounds[:-1],t,side='right')-1;return np.array([parts[i].sol(v) for i,v in zip(ii,t)])
  return query,parts
 # Stage-1 fully frozen replay; make the real inherited error visible before proposing any joint parameter adjustment.
 frozen,_=run(frozen_handoff,optical); anchors=np.array([et(q+'T12:00:00') for q in ('2005-09-12','2005-11-20','2006-01-25','2006-03-29','2006-05-30','2006-07-24','2006-08-26','2006-10-03','2006-10-11','2006-10-16')])
 for q in anchors:excluded.append((q-12*3600,q+12*3600))
 observed=np.array([S(-236,t) for t in anchors]);w=np.ones(len(anchors));w[-2:]=3.
 # Three first-year last-attitude-regime coefficient corrections; never a free six-state hand-off. Assemble associated
 # finite-difference sensitivity at the exact Sep-2 end of its preceding HPOP solve. Correction physically integrated from start.
 def early_offset(q,need=False):
  op=opt.copy();op[-1]+=q;pr,pa=replay(op,True,ystart);return (pr,pa) if need else pa[-1].y[:,-1]
 eweights=np.array([.0006,.0006,.0006]);p=np.zeros(15)
 # Fit 3 constrained prior-stage force coefficients and four local optical vectors (NOT initial states).
 # Finite-difference Jacobian recalculated if first-year correction is significant; small bounds preserve old stage.
 low=np.r_[[-.03]*3,[-3.]*12];reg=np.r_[[60.]*3,[1.]*12];hi=-low
 def residual(s2):
  y,coef=s2;query,_=run(y,coef,stop=anchors[-1]);rr=query(anchors)[:,:6]-observed
  return (rr*np.array([1.]*3+[DAY]*3)*w[:,None]).ravel()
 # Optional prior numeric trial seeds ONLY the physical parameter optimizer; no position/velocity handoff is loaded.
 import os
 warm=os.environ.get('ASTRAEA_MSGR_VENUS_WARM')
 if warm:
  trial=json.loads(Path(warm).read_text('utf8'));p=np.array(trial['stage2_joint_force_offsets'],float);assert p.shape==(15,) and np.max(abs(p[:3]))<=.030001
 locked=os.environ.get('ASTRAEA_MSGR_VENUS_LOCKED')
 if locked:
  assert not warm, 'choose locked replay or parameter estimation, not both'
  p=np.array(json.loads(Path(locked).read_text('utf8'))['stage2_joint_force_offsets'],float)
  assert p.shape==(15,) and np.all(p>=low-1e-8) and np.all(p<=hi+1e-8)
 for k in range(0 if locked else 2):
  y=early_offset(p[:3]);coef=optical+p[3:].reshape(4,3)
  base=residual((y,coef));ja=[]
  for i,delta in enumerate(eweights):
   q=p[:3].copy();q[i]+=delta;yy=early_offset(q);ja.append((residual((yy,coef))-base)/delta)
  for i in range(12):
   c=coef.copy();c.flat[i]+=.3;ja.append((residual((y,c))-base)/.3)
  M=np.column_stack(ja);fit=lsq_linear(np.vstack((M,np.diag(reg))),np.r_[-base,-p*reg],bounds=(low-p-1e-10,hi-p+1e-10))
  p+=fit.x;print('joint physical trial',k,D(base),p,flush=True)
 early,earlyparts=early_offset(p[:3],True);start=earlyparts[-1].y[:,-1];final,parts=run(start,optical+p[3:].reshape(4,3))
 # Validate all calibration-independent dates on BOTH stages (same time grid for each competing model).
 tt1=np.unique(np.r_[np.arange(stage_ini+43200,handoff,DAY),np.arange(first_earth-DAY,first_earth+DAY,1800),handoff])
 tt2=np.unique(np.r_[np.arange(handoff+43200,end,DAY),np.arange(VCA-DAY,VCA+DAY,1800),end])
 def hold(tt):
  mask=np.ones(len(tt),bool)
  for lo,hi in excluded:mask&=~((tt>=lo)&(tt<=hi))
  return tt[mask]
 t1,t2=hold(tt1),hold(tt2);a1=early(t1);a2=final(t2)
 q1=np.array([S(-236,t) for t in t1]);q2=np.array([S(-236,t) for t in t2])
 with (root/'hpop/outputs/trajectories/MESSENGER_full.csv').open(encoding='utf8') as f:ll=list(csv.DictReader(f))
 cols=[f'{i}_helio_km' for i in 'xyz']+[f'v{i}_helio_kms' for i in 'xyz'];lj=np.array([float(v['jd_tdb']) for v in ll]);lv=np.array([[float(v[c]) for c in cols] for v in ll]);lt=np.r_[t1,t2]
 old=np.column_stack([np.interp(2451545+lt/DAY,lj,x) for x in lv.T]);frozenold=np.vstack((stage_frozen(t1),frozen(t2)));finalx=np.vstack((a1,a2));refs=np.vstack((q1,q2))
 metrics={}
 for nm,mask in [('entire',lt>0),('stage1_all',lt<=handoff),('stage1_pre_Earth',lt<first_earth-DAY),('stage1_Earth_48h',abs(lt-first_earth)<=DAY),('stage1_Earth_outbound',(lt>first_earth+DAY)&(lt<=handoff)),('stage2_all',lt>handoff),('stage2_pre_Venus',(lt>handoff)&(lt<VCA-DAY)),('stage2_Venus_48h',abs(lt-VCA)<=DAY),('stage2_post_Venus',lt>VCA+DAY)]:
  metrics[nm]={n:core.metrics(y[mask],refs[mask]) for n,y in [('old_csv',old),('frozen_prior_stage',frozenold),('joint_refit',finalx)]}
 # Match native closest-approach time and radius, not occultation/terrain or prescribed navigation target accuracy.
 def assess(when,body,mod,frozen_mod):
  def minimize_r(fun):return minimize_scalar(fun,bounds=(-10800,10800),method='bounded',options={'xatol':1e-5})
  z=minimize_r(lambda dt:D(S(-236,when+dt,body)[:3]))
  result={'source_radius_km':float(z.fun),'source_utc':utc(when+z.x)}
  for name,func in [('joint',mod),('frozen',frozen_mod)]:
   r=minimize_r(lambda dt:D(func([when+dt])[0,:3]-S(body,when+dt)[:3]))
   result[name]={'closest_radius_km':float(r.fun),'radius_error_km':float(r.fun-z.fun),'time_error_s':float(r.x-z.x),'utc':utc(when+r.x)}
  return result
 ca_e=assess(first_earth,399,early,stage_frozen);ca_v=assess(VCA,299,final,frozen)
 # One integrated trajectory for this trial. Sampling includes holdout rows exactly so independently scored CSV can be audited.
 export1=np.unique(np.r_[stage_ini,handoff,np.arange(stage_ini,handoff,21600),np.arange(first_earth-DAY,first_earth+DAY,120.),t1,*[np.arange(b['t']-120,b['t']+b['duration_s']+125,5.) for b in early_burns],*[v for b in early_burns for v in (b['t'],b['t']+b['duration_s'])]])
 export2=np.unique(np.r_[end,np.arange(handoff+21600,end,21600),np.arange(VCA-DAY,VCA+DAY,120.),t2,*[np.arange(b['t']-120,b['t']+b['duration_s']+125,5.) for b in bset],*[v for b in bset for v in (b['t'],b['t']+b['duration_s'])]])
 eT=np.r_[export1,export2];eY=np.vstack((early(export1),final(export2)));assert np.all(np.diff(eT)>0) and np.isfinite(eY).all() and max(np.diff(eY[:,6]))<1.e-8
 with (out/'dynamics_venus1.csv.gz').open('wb') as raw,gzip.GzipFile(fileobj=raw,filename='',mode='wb',mtime=0) as gz,io.TextIOWrapper(gz,encoding='utf8',newline='') as f:
  wr=csv.writer(f);wr.writerow(['epoch_utc','et_tdb_s_since_J2000','phase','x_helio_km','y_helio_km','z_helio_km','vx_helio_kms','vy_helio_kms','vz_helio_kms','mass_kg'])
  for t,y in zip(eT,eY):
   phase=next((b['name'] for b in early_burns+bset if b['t']<=t<=b['t']+b['duration_s']),'coast');wr.writerow([utc(t),f'{t:.7f}',phase,*[f'{v:.12f}' for v in y]])
 data={'mission':'MESSENGER','status':'UNACCEPTED_END_TO_END_TRIAL','full_life_accepted':False,'published_primary':False,'scope':{'start_utc':utc(stage_ini),'end_utc':utc(end),'days':(end-stage_ini)/DAY,'handoff_utc':utc(handoff),'rows':len(eT),'joint_handoff_jump':float(D(start-parts[0].y[:,0])),'frozen_prior_stage_terminal_state':frozen_handoff.tolist(),'joint_integrated_terminal_of_first_stage':start.tolist(),'initial_mass_kg':float(ystart[6]),'final_mass_kg':float(eY[-1,6])},
 'protocol':'One physical path; no free state restart either at any burn, a planetary flyby, or at stage handoff. Frozen predecessor and jointly estimated force parameters compared on the same held-out epochs. The latter can use later navigation observations to calibrate the preceding Earth encounter indirectly; it is retrospective replay, not a forward launch prediction. Raw spacecraft ephemeris used only for specified calibration/evaluation outside ODE.',
 'stage2_events':bset,'stage2_local_optical_anchors':training,'stage2_global_fit_utc':[utc(t) for t in anchors],'stage2_joint_force_offsets':p.tolist(),'prior_stage_frozen_parameters':stage_params.tolist(),'joint_constraints':{'stage1_3_last_regime_CrA_offsets_m2_absmax':.03,'stage2_12_interpolated_CrA_offsets_m2_absmax':3.,'state_resets':0,'optical_regime_note':'Effective projected optical area fit at four sparse short windows, interpolated in time (not four observed attitudes). Matter/center-of-pressure force departures unresolved.'},
 'holdout':metrics,'closest_earth':ca_e,'closest_venus':ca_v,'test_epochs_utc':[utc(t) for t in lt],'excluded_utc_intervals':[[utc(lo),utc(hi)] for lo,hi in excluded],'uncertainty':'Report numeric residuals by arc. Formal maneuver reconstruction uncertainty and the flight-team aim-point error (~60 km at Venus-1) are not absolute model acceptance thresholds.',
 'limitations':['No early launcher or launch-day control reconstruction.','Only through 2006-11-23, before TCM-13. No claim for Venus-2, Mercury cruise, capture, four years orbit/impact.','CMD-1/2 used flown UTC/masses/EME2000 residual impulses from PDS. Post-TCM10 propellant use for the smaller TCMs comes from effective rocket-equation estimates, not a tank record. TCM-11 component impulses in OD431 differ from onboard values; their joint delta-v norm is consistent with the published orbit determination (1.6762 m/s). Imperfect attitude-dependent radiation response remains especially important after Venus.'],
 'PDS_flown_command_records':{'csv_sha256':core.sha(csvmdm),'xml_sha256':core.sha(xmlmdm),'fields':'Field 9/10 spacecraft event UTC, 12–14 residual EME2000 mm/s, 15 propellant g.'},'source_docs':['https://pds-ppi.igpp.ucla.edu/data/mess-rs-raw/calib/mdm/mess_rs_mdm.csv','https://pds-ppi.igpp.ucla.edu/data/mess-rs-raw/calib/mdm/mess_rs_mdm.xml','https://ntrs.nasa.gov/api/citations/20080012711/downloads/20080012711.pdf','https://studylib.net/doc/13623132/aas-07-171--earth-to-venus-1-navigation-results-for','https://doi.org/10.2514/6.2008-7367','https://studylib.net/doc/13623148/messenger-propulsion-system-flight-performance']}
 core.jq(out/'venus1_trial.json',data);print('stage2 stats',metrics['stage2_all'],'Earth',ca_e,'Venus',ca_v,flush=True)
if __name__=='__main__':core.main(hook=extend)
