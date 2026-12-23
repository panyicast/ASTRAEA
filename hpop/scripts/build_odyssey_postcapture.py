"""Offline, mission-specific, measured-force reconstruction of Odyssey's post-capture windows.
Initial-state and force estimation never reads *_test files. Test grids are only opened after CSV freeze.
Frames: MCI=geometric Mars-centered ICRF; internal seconds from each local JD TDB, masses kg.
"""
from pathlib import Path
import argparse,csv,datetime as dt,hashlib,json,sys,re
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicHermiteSpline,PchipInterpolator
from scipy.optimize import minimize_scalar
from fetch_odyssey_postcapture import ROOT,CACHE
sys.path.insert(0,str(ROOT/'hpop/src'))
from lunar_hpop.time_frames import utc_to_jd_tdb,jd_tdb_to_utc_iso,mars_rotation_matrix
from lunar_hpop.constants import GM_MARS,R_MARS,OMEGA_MARS,F_MARS
from lunar_hpop.ephemeris import DE440Ephemeris
from lunar_hpop.gravity import SphericalHarmonicsGravity
from lunar_hpop.forces import SpacecraftConfig
from lunar_hpop.mars_missions import _make_mars_propagators
DAY=86400.;DRY=376.3;G0=9.80665;ISP=220.
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def jwrite(p,x):p.write_text(json.dumps(x,indent=2,ensure_ascii=False,allow_nan=False)+'\n','utf8')
def hread(p):
 txt=p.read_text();pre,body=txt.split('$$SOE')
 assert all(x in pre for x in ('Mars Odyssey (spacecraft) (-53)','Odyssey_merged','Mars (499)','ICRF','GEOMETRIC','KM-S','JDTDB')),p
 return np.array([[float(c[0]),*map(float,c[2:8])] for c in csv.reader(body.split('$$EOE')[0].strip().splitlines())])
def orbs(cache):
 rv={}
 for ln in (cache/'m01_ab.orb').read_text().splitlines()[2:]:
  c=ln.split()
  jd=lambda ii:utc_to_jd_tdb(dt.datetime.strptime(' '.join(c[ii:ii+4]),'%Y %b %d %H:%M:%S').isoformat()+'Z')
  rv[int(c[0])]=(jd(1),jd(6),float(c[-2]))
 return rv
def fm_new(root,area=11.03):
 data=root/'hpop/data';ep=DE440Ephemeris(data/'ephemeris/de440s.bsp')
 g=[SphericalHarmonicsGravity.from_json(data/'gravity'/(n+'_gravity.json')) for n in ('earth','moon','mars')]
 sc=SpacecraftConfig(mass_kg=456.,dry_mass_kg=DRY,area_m2=area,cr=1.3,cd=2.2,isp_s=317.,main_thrust_n=695.,tcm_thrust_n=88.,tcm_isp_s=ISP,engine_name='Mars Odyssey')
 _,_,prop=_make_mars_propagators(ep,*g,sc)
 return ep,prop.fm
def met(d):
 r=np.linalg.norm(d[:,:3],axis=1);v=1000*np.linalg.norm(d[:,3:],axis=1)
 return {k:float(f(a)) for (key,a) in [('pos',r),('vel',v)] for (metric,f) in [('rmse',lambda x:np.mean(x*x)**.5),('median',np.median),('max',np.max)] for k in [key+'_'+metric+('_km' if key=='pos' else '_ms')]}|{'n':len(r)}
mkeys=[c+'_mci_km' for c in 'xyz']+['v'+c+'_mci_kms' for c in 'xyz']
def seedcsv(p):
 with p.open(encoding='utf8',newline='') as f:r=list(csv.DictReader(f))[-1]
 return float(r['jd_tdb']),np.array([float(r[k]) for k in [*mkeys,'mass_kg']])
def rawacc(p,epoch):
 # SPEC/JPL: y is nominal drag axis. Subtract mean of robust edge medians.
 # Positive y = drag; aerodynamic force is approximately anti-relative-wind (no lift resolved).
 txt=p.read_text().splitlines();data=[s.split() for s in txt if re.match(r'^\d{4}-\d{3}T',s)]
 if len(data)<15:raise ValueError(f'too few valid samples: {p.name}')
 # Archive renders some ordinary minute boundaries XX:59, XX:60, YY:01
 # (not leap seconds). Reconstruct displayed minute plus elapsed SI seconds.
 def todate(s):return dt.datetime.strptime(s[:14],'%Y-%jT%H:%M')+dt.timedelta(seconds=float(s[15:]))
 a=todate(data[0][0]);t=np.array([(todate(z[0])-a).total_seconds() for z in data]);y=np.array([float(z[2]) for z in data])
 if np.max(np.diff(t))>2.05 or not np.all(np.isfinite(y)) or np.any(y==-1):raise ValueError(f'gap/missing: {p.name}')
 t+=((utc_to_jd_tdb(a.isoformat()+'Z')-epoch)*DAY)
 bias=float((np.median(y[:25])+np.median(y[-25:]))*.5);y-=bias
 # 20-s integral preserving cells -> smooth cumulative delta-v; exact telemetry timestamps come from
 # each raw row (not the occasionally inconsistent PROFILE START_TIME label).
 w=np.r_[np.diff(t),1.];e=np.r_[t[0],t+w];cs=np.r_[0.,np.cumsum(y*w)];k=np.unique(np.r_[np.arange(0,len(e),20),len(e)-1]);der=PchipInterpolator(e[k],cs[k]).derivative()
 return (t[0],e[-1],'drag',der),{'file':p.name,'n':len(y),'utc_first':a.isoformat()+'Z','utc_last':todate(data[-1][0]).isoformat()+'Z','bias_ms2':bias,'signed_drag_integral_ms':float(cs[-1]),'bin_sec':20}
def accfile(cache,n):
 name=f'ACCEL{n:03d}.TAB';p=cache/name
 return p if p.exists() else cache/'passes'/name
def infer_unmeasured_drag(q,peri,epoch,mass,fm,sigma=90.):
 """One scalar drag impulse from two bracketing NAV energy observations, no state resets.
 Profile width is an assumption (minute scale) and sensitivity is reported separately."""
 i=np.searchsorted(q[:,0],peri-840/DAY);k=np.searchsorted(q[:,0],peri+840/DAY)
 v0,v1=q[i],q[k];local=v0[0];end=(v1[0]-local)*DAY
 def energy(y):return .5*np.dot(y[3:6],y[3:6])-GM_MARS/np.linalg.norm(y[:3])
 def event(jd0,dv):
  mid=(peri-jd0)*DAY
  return (mid-5*sigma,mid+5*sigma,'drag',lambda t:dv*np.exp(-.5*((t-mid)/sigma)**2)/(sigma*np.sqrt(2*np.pi)))
 def loss(dv):
  s=solve(local,np.r_[v0[1:],mass],end,[event(local,dv)],fm)
  return energy(s[-1][3].y[:,-1])-energy(v1[1:])
 z=loss(0.);s=loss(1.)-z;dv=-z/s
 if not -0.05<dv<5.:raise ValueError(f'nonphysical inferred drag {dv}')
 dv=max(0.,dv)
 return event(epoch,dv),{'kind':'density-unmeasured single dissipative NAV energy estimate','center_utc':jd_tdb_to_utc_iso(peri),'signed_drag_integral_ms':dv,'profile_width_s':sigma,'calibration_jd_interval':[float(v0[0]),float(v1[0])]}
def burn_measure(q,center,epoch,mass,fm,width,kind):
 # Only an independently documented apoapsis opportunity, or the historical Jan11 burn, is inspected.
 z=q[(q[:,0]>=center-width/DAY)&(q[:,0]<=center+width/DAY)]
 if len(z)<4:raise ValueError('insufficient local force-calibration window')
 t=(z[:,0]-epoch)*DAY;h=np.diff(t);y=z[:,1:];g=[]
 for i in range(len(h)):
  v0=y[i];v1=y[i+1];vhalf=np.r_[.5*(v0[:3]+v1[:3])+h[i]*(v0[3:]-v1[3:])/8,1.5*(v1[:3]-v0[:3])/h[i]-.25*(v1[3:]+v0[3:])]
  ga=lambda at,u:fm.acceleration(epoch+at/DAY,u[:3],u[3:],mass_kg=mass)
  g.append((ga(t[i],v0)+4*ga(.5*(t[i]+t[i+1]),vhalf)+ga(t[i+1],v1))/6)
 d=(np.diff(y[:,3:],axis=0)-np.array(g)*h[:,None])*1000;mag=np.linalg.norm(d,axis=1);peak=np.argmax(mag)
 # 3-min (walkin) or 1-min (raise) intervals; specific impulse below 0.06 m/s is not a burn.
 ix=[peak];lo=peak-1;hi=peak+1;cut=max(.035,.014*mag[peak])
 while lo>=0 and mag[lo]>=cut:ix.append(lo);lo-=1
 while hi<len(mag) and mag[hi]>=cut:ix.append(hi);hi+=1
 ix=np.array(sorted(ix));dv=np.sum(d[ix],axis=0);power=np.linalg.norm(dv)
 if power<.06:raise ValueError(f'missing event signature at {jd_tdb_to_utc_iso(center)}: {power}')
 direction=dv/power
 # Effective impulse centroid within each raw interval using position displacement and Simpson
 # gravity-to-position. This avoids assigning an impulsive kernel discontinuity to an arbitrary bin midpoint.
 mids=[]
 for k in ix:
  h0=h[k];v0=y[k];v1=y[k+1];a0=fm.acceleration(z[k,0],v0[:3],v0[3:],mass_kg=mass)
  a1=fm.acceleration(z[k+1,0],v1[:3],v1[3:],mass_kg=mass)
  nong_pos=v1[:3]-v0[:3]-h0*v0[3:]-h0*h0*(2*a0+a1)/6
  proj=np.dot(d[k],direction);offset=h0-np.dot(nong_pos,direction)*1000/max(proj,.001)
  mids.append(t[k]+np.clip(offset,0,h0))
 tc=float(np.average(mids,weights=mag[ix]))
 duration={'exit':244.,'jan15':398.,'jan17':195.,'jan28':15.,'jan30':25.}.get(kind,power/(20./244.)) # January durations from JPL; walk-in duration only effective estimate.
 w0=tc-duration/2;w1=tc+duration/2
 return (w0,w1,'burn',(dv,duration)),{'nominal_apo_or_event_utc':jd_tdb_to_utc_iso(center),'start_model_utc':jd_tdb_to_utc_iso(epoch+w0/DAY),'modeled_effective_duration_s':duration,'effective_dv_ms':power,'inertial_dv_ms':dv.tolist(),'training_utc_start':jd_tdb_to_utc_iso(z[0,0]),'training_utc_stop':jd_tdb_to_utc_iso(z[-1,0]),'calibration_jd_interval':[float(z[0,0]),float(z[-1,0])],'peak_bin_dv_ms':float(mag[peak])}
def solve(epoch,initial,stop,forces,fm,mode='hpop'):
 y=initial.copy();spans=[];edges=sorted({0.,float(stop),*[t for e in forces for t in e[:2] if 0<t<stop]})
 for a,b in zip(edges[:-1],edges[1:]):
  event=next((e for e in forces if e[0]<=(a+b)*.5<e[1]),None)
  dm_dt=0.;force=0.;unit=None
  if event and event[2]=='burn':
   dv,duration=event[3];mag=np.linalg.norm(dv);unit=dv/mag
   dm_dt=y[6]*(-np.expm1(-mag/(G0*ISP)))/duration;force=dm_dt*G0*ISP
  def rhs(t,x):
   r=x[:3];v=x[3:6];jd=epoch+t/DAY
   a=(-GM_MARS*r/np.linalg.norm(r)**3 if mode=='monopole' else fm.acceleration(jd,r,v,mass_kg=x[6]))
   if event and event[2]=='drag':
    omega=mars_rotation_matrix(jd).T@np.array([0.,0.,OMEGA_MARS]);w=v-np.cross(omega,r);a-=float(event[3](t))*w/np.linalg.norm(w)*.001
   if unit is not None:a+=force*unit/x[6]/1000
   return np.r_[v,a,-dm_dt]
  ss=solve_ivp(rhs,(a,b),y,method='DOP853',rtol=3e-11,atol=3e-11,dense_output=True,max_step=16 if event and event[2]=='drag' else np.inf)
  if not ss.success:raise RuntimeError(ss.message)
  assert np.array_equal(ss.y[:,0],y)
  spans.append((a,b,event[2] if event else 'coast',ss));y=ss.y[:,-1]
 return spans
def states(spans,t):
 t=np.asarray(t);res=np.empty((len(t),7));covered=np.zeros(len(t),bool)
 for a,b,name,ss in spans:
  idx=(t>=a-2.e-5)&(t<=b+2.e-5)
  if np.any(idx):res[idx]=ss.sol(np.clip(t[idx],a,b)).T;covered[idx]=True
 assert covered.all(),(min(t),max(t),spans[0][0],spans[-1][1])
 return res
def scale_event(e,k):
 a,b,typ,data=e
 if typ=='burn':return (a,b,typ,(data[0]*k,data[1]))
 return (a,b,typ,lambda t:float(k*data(t)))
def arcfit(epoch,x0,stop,events,q,fm):
 """Sparse historical energy/phase conditioning. Only one signed magnitude per actual event.
 Calibrate to a single along-track coordinate in the next coast; no spacecraft state reset.
 Caps are explicit sensitivity scenarios (not claims of flight telemetry covariance).
 """
 x=x0.copy();now=0.;out=[];logs=[];events=sorted(events,key=lambda e:e[0])
 for i,e in enumerate(events):
  a,b,typ,data=e
  if now<a:x=solve(epoch+now/DAY,x,a-now,[],fm)[-1][3].y[:,-1]
  nxt=events[i+1][0] if i+1<len(events) else stop
  target=b+.83*(nxt-b);ix=int(np.argmin(abs((q[:,0]-epoch)*DAY-target)))
  tr=q[ix];tc=(tr[0]-epoch)*DAY
  if not b<tc<=stop:raise ValueError('invalid calibration epoch')
  def shoot(k):
   ee=scale_event(e,k);t0,t1,typ,data=ee
   info=data if typ=='burn' else lambda t:ee[3](t+a)
   model=solve(epoch+a/DAY,x,tc-a,[(0,t1-t0,typ,info)],fm)
   final=model[-1][3].y[:,-1];delta=np.dot(final[:3]-tr[1:4],tr[4:7])/np.linalg.norm(tr[4:7])
   return delta,model[0][3].y[:,-1]
  y0,x1=shoot(1.);y1,_=shoot(1.05);sens=(y1-y0)/.05
  mag=np.linalg.norm(data[0]) if typ=='burn' else float(np.trapezoid([data(t) for t in np.linspace(a,b,151)],np.linspace(a,b,151)))
  # A tangential apoapsis burn controls subsequent periapsis altitude:
  # do not compensate phase by distorting its ephemeris-measured vector.
  # Historical periapsis altitude gate is 1.5 km. Separate passive drag work and propulsive DV.
  cap=0. if typ=='burn' else min(.95,(.09+.12*mag)/max(.008,mag))
  k=float(np.clip(1.-y0/sens,1-cap,1+cap)) if abs(sens)>.0001 else 1.
  yy,xe=shoot(k);ev=scale_event(e,k);out.append(ev);now=b;x=xe
  logs.append({'kind':'single physical-force magnitude, along-track calibration','start_model_utc':jd_tdb_to_utc_iso(epoch+a/DAY),'event':typ,'reference_scale':1.0,'fitted_scale':k,'absolute_correction_ms':float((k-1)*mag),'allowed_relative_range':[1-cap,1+cap],'bound_hit':bool(abs(abs(k-1)-cap)<1e-6),'calibration_jd_interval':[float(tr[0]-.5/DAY),float(tr[0]+.5/DAY)],'alongtrack_before_km':float(y0),'alongtrack_after_km':float(yy)})
 return out,logs
def export(spans,epoch,p,ep):
 cols=['epoch_utc','jd_tdb','phase','mass_kg']+[k for f in ('eme2000','helio','mci') for k in ([c+'_'+f+'_km' for c in 'xyz']+['v'+c+'_'+f+'_kms' for c in 'xyz'])]+['r_sun_km','r_earth_km','r_moon_km','r_mars_km']
 with p.open('w',newline='',encoding='utf8') as f:
  w=csv.writer(f);w.writerow(cols)
  for i,(a,b,mode,sol) in enumerate(spans):
   dtmax=30 if mode!='coast' else 90
   tt=np.linspace(a,b,max(2,int(np.ceil((b-a)/dtmax))+1))[int(i>0):];yy=sol.sol(tt).T
   for t,x in zip(tt,yy):
    jd=epoch+t/DAY;r,v=ep._kernel[0,4].compute_and_differentiate(jd);s,sv=ep._kernel[0,10].compute_and_differentiate(jd)
    z=np.r_[r-s,(v-sv)/DAY]+x[:6];er=np.concatenate(ep.earth_heliocentric_state(jd));ye=z-er;moon,_=ep.moon_geocentric_state(jd)
    w.writerow([jd_tdb_to_utc_iso(jd),f'{jd:.11f}',mode,f'{x[6]:.8f}',*[f'{n:.9f}' for n in [*ye,*z,*x[:6]]],*[f'{np.linalg.norm(q):.6f}' for q in (z[:3],ye[:3],ye[:3]-moon,x[:3])]])
def eval_csv(p,q):
 with p.open(encoding='utf8',newline='') as fi:rows=list(csv.DictReader(fi))
 jd=np.array([float(row['jd_tdb']) for row in rows]);v=np.array([[float(row[k]) for k in mkeys] for row in rows])
 assert np.all(np.diff(jd)>0) and np.all((q[:,0]>=jd[0])&(q[:,0]<=jd[-1]))
 t=(q[:,0]-jd[0])*DAY;sp=CubicHermiteSpline((jd-jd[0])*DAY,v[:,:3],v[:,3:])
 return np.c_[sp(t),sp(t,1)]-q[:,1:]
def alt(j,x):
 r=mars_rotation_matrix(j)@x[:3];z=r[2];e2=F_MARS*(2-F_MARS);p=np.hypot(r[0],r[1]);lat=np.arctan2(z,p*(1-e2))
 for _ in range(7):
  N=R_MARS/np.sqrt(1-e2*np.sin(lat)**2);lat=np.arctan2(z+e2*N*np.sin(lat),p)
 return float(p/np.cos(lat)-R_MARS/np.sqrt(1-e2*np.sin(lat)**2))
def build(key,cache,out,root):
 ep,fm=fm_new(root);ob=orbs(cache);cal=[];ds=[];ev=[];mass=float((cache/'SC_DATA.TAB').read_text().splitlines()[-1].split()[-1]);assert mass==456.
 if key=='walkin':
  f=root/'hpop/outputs/refinements/MARS_ODYSSEY/MARS_ODYSSEY_reference_conditioned.csv';assert digest(f)=='640c628de46d63126ee26393e07e2be124b42e413647e0decdb55e2cba49c6c8'
  epoch,x=seedcsv(f);q=np.vstack([hread(cache/'walkin_train.txt'),hread(cache/'walkin_late_train.txt')[1:]])
  for n in [4,6,8,10,12,14,16]:
   e,c=burn_measure(q,ob[n][1],epoch,x[6],fm,7200,'walkin');ev.append(e);cal.append(c)
  for n in range(5,10):
   e,c=infer_unmeasured_drag(q,ob[n][0],epoch,x[6],fm);ev.append(e);cal.append(c)
  for n in range(10,21):
   e,c=rawacc(accfile(cache,n),epoch);ev.append(e);ds.append(c)
  stop=(q[-1,0]-epoch)*DAY
  ev,scales=arcfit(epoch,x,stop,ev,q,fm)
 elif key in ['p120','exit','mapping']:
  z=hread(cache/(key+'_init.txt'))[0];epoch=z[0];x=np.r_[z[1:],mass];stop={'p120':5*3600.,'exit':17.5*3600.,'mapping':48*3600.}[key]
  if key!='mapping':
   n=120 if key=='p120' else 336;e,c=rawacc(accfile(cache,n),epoch);ev.append(e);ds.append(c)
  if key=='exit':
   e,c=burn_measure(hread(cache/'exit_burn.txt'),utc_to_jd_tdb('2002-01-11T08:18:00Z'),epoch,x[6],fm,1300,'exit');ev.append(e);cal.append(c)
 else:raise ValueError(key)
 print(key,'force records',[(c.get('start_model_utc',c.get('center_utc')),round(c.get('effective_dv_ms',c.get('signed_drag_integral_ms')),3)) for c in cal],flush=True)
 if key=='walkin':cal+=scales
 model=solve(epoch,x,stop,ev,fm);out.mkdir(parents=True,exist_ok=True);file=out/('MARS_ODYSSEY_'+key+'.csv');export(model,epoch,file,ep)
 # Freeze all physical inputs and state before touching the held-out Horizons files.
 frozen=digest(file);control=solve(epoch,x,stop,[],fm,'monopole' if key=='mapping' else 'hpop')
 q=hread(cache/(key+'_test.txt'))
 if key=='walkin':q=np.vstack([q,hread(cache/'walkin_late_test.txt')])
 for c in cal:
  l,h=c['calibration_jd_interval'];q=q[(q[:,0]<l)|(q[:,0]>h)] # exclude ENTIRE calibration windows, even shifted times.
 t=(q[:,0]-epoch)*DAY;nd=eval_csv(file,q);base=states(control,t)[:,:6]-q[:,1:]
 stats={'arc':key,'start_utc':jd_tdb_to_utc_iso(epoch),'end_utc':jd_tdb_to_utc_iso(epoch+stop/DAY),'model_csv_sha256':frozen,'comparison_type':('same_initial_state_point_mass_gravity' if key=='mapping' else 'same_initial_state_HPOP_no_archive_forces'),'model':met(nd),'control':met(base),'test_note':'Predeclared shifted temporal holdouts; all force calibration windows excluded. Same archived Odyssey_merged solution; not independent DSN observations. No test file is read by the solver.','mass_basis':('immutable upstream modeled capture endpoint, no reset' if key=='walkin' else '456.0 kg PDS density-retrieval period AVERAGE, not measured at the epoch; standalone initial state, not a mass handoff'),'start_mass_kg':float(x[6]),'end_mass_kg':float(model[-1][3].y[6,-1]),'force_calibration':cal,'measured_atmospheric_profiles':ds,'spans':len(model),'mass_dry_kg':DRY,'full_life_verified':False}
 if key=='walkin':
  with (root/'hpop/outputs/trajectories/MARS_ODYSSEY_full.csv').open(newline='') as f:rr=list(csv.DictReader(f))
  jj=np.array([float(r['jd_tdb']) for r in rr]);ph=np.array([r['phase'] for r in rr]);hi=np.searchsorted(jj,q[:,0]);v=(hi>0)&(hi<len(jj));hi=np.clip(hi,1,len(jj)-1);v&=ph[hi]==ph[hi-1];qq=q[v]
  stats['original_overlap_only']={'old':met(eval_csv(root/'hpop/outputs/trajectories/MARS_ODYSSEY_full.csv',qq)),'new':met(eval_csv(file,qq)),'stop_available_utc':rr[-1]['epoch_utc']}
  stats['join_jump_km_ms_kg']=[0.,0.,0.];stats['altitude_check']={}
  for n in range(4,21):
   to=(ob[n][0]-epoch)*DAY
   if 0<to<stop:
    opt=minimize_scalar(lambda h:np.linalg.norm(states(model,[to+h])[0][:3]),bounds=(-800,800),method='bounded')
    tt=to+opt.x;item=states(model,[tt])[0];stats['altitude_check'][n]={'navigation_utc':jd_tdb_to_utc_iso(ob[n][0]),'navigation_km':ob[n][2],'model_ellipsoid_km':alt(epoch+tt/DAY,item),'time_delta_s':float(opt.x)}
 if key=='exit':
  stats['exit_events']={}
  for n in [336,337]:
   to=(ob[n][0]-epoch)*DAY;opt=minimize_scalar(lambda h:np.linalg.norm(states(model,[to+h])[0][:3]),bounds=(-180,180),method='bounded');tt=to+opt.x
   stats['exit_events'][n]={'archived_peri_alt_km':ob[n][2],'model_ellipsoid_km':alt(epoch+tt/DAY,states(model,[tt])[0]),'time_delta_s':float(opt.x)}
  to=(ob[337][1]-epoch)*DAY;opt=minimize_scalar(lambda h:-np.linalg.norm(states(model,[to+h])[0][:3]),bounds=(-420,420),method='bounded');tt=to+opt.x;stats['first_post_raise_apo_alt_km']=alt(epoch+tt/DAY,states(model,[tt])[0]);stats['historical_event']='JPL 2002-01-11: 244 s, 20 m/s, ~201 x 500 km. Effective burn fitted from partial archive, independent later altitude checks.'
 if key=='mapping':
  ts=np.arange(0,4*3600,30.);arr=states(model,ts);alts=[alt(epoch+t/DAY,z) for t,z in zip(ts,arr)];v=arr[0,3:6];r=arr[0,:3];a=1/(2/np.linalg.norm(r)-np.dot(v,v)/GM_MARS);stats['initial_osculating_period_min']=float(2*np.pi*np.sqrt(a**3/GM_MARS)/60);stats['first_four_hour_ellipsoid_alt_range_km']=[min(alts),max(alts)];stats['historical_event']='about 118 min and about 400 km; formal mapping phase 2002-02-19 17:14:32 UTC; local window only.'
 jwrite(out/('MARS_ODYSSEY_'+key+'_summary.json'),stats);ep.close();print(key,stats['model'],stats.get('original_overlap_only',{}),flush=True)
if __name__=='__main__':
 ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--root',type=Path,default=ROOT);ap.add_argument('--cache',type=Path,default=CACHE);ap.add_argument('--out',type=Path,required=True);ap.add_argument('--only',choices=['walkin','p120','exit','mapping']);a=ap.parse_args()
 for key in ([a.only] if a.only else ['walkin','p120','exit','mapping']):build(key,a.cache,a.out,a.root)

