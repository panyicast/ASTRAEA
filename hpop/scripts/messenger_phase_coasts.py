"""MESSENGER: independent finite-mass coast replays; official spacecraft vectors for one seed per arc.
Run from any cwd with the project's Python:
    python -B hpop/scripts/messenger_phase_coasts.py [--root ASTRAEA] [--out ASTRAEA]
No network or adjustments to primary trajectory. See generated report for boundaries and source identity.
"""
import argparse, csv, hashlib, io, json, re, sys
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from jplephem.spk import SPK

DAY=86400.
P0=4.56e-6 # 1 AU SRP, N/m2 (project constants)
AU=149597870.7
CS=299792.458
# GM of DE440 perturbing barycenters (or separated Earth and Moon); km3/s2. Park+ 2021 Table 2.
MU={10:132712440041.27942,1:22031.868551,2:324858.592,399:398600.435507,301:4902.800118,
    4:42828.375816,5:126712764.1,6:37940584.8418,7:5794556.4,8:6836527.10058}
D=np.linalg.norm
CRUISE="horizons_helio_cruise_3d.txt"
ORBIT="horizons_merc_moi_15m.txt"
SOURCES={
"reference":"NASA/JPL Horizons cached geometric spacecraft vectors, https://ssd.jpl.nasa.gov/horizons/ ; input headers govern identity, units, frame and time scale.",
"archive":"https://naif.jpl.nasa.gov/pub/naif/pds/data/mess-e_v_h-spice-6-v1.0/messsp_1000/data/spk/",
"events":"McAdams et al., AIAA 2008-7367, Table 3: TCM-3 2004-11-18, TCM-4 cancelled, TCM-5 2005-06-23. https://doi.org/10.2514/6.2008-7367",
"orbit_envelope":"McAdams et al., IAC-12-C1.5.6 (2012), sec. II, Orbit Insertion Requirements, pp. 3-5; project historical envelopes and initial outcome. https://studylib.net/doc/13623072/iac-12-c1.5.6-messenger-at-mercury--from-orbit-insertion-...",
"flight_team":"Johns Hopkins APL mission designers, MESSENGER trajectory and maneuvers. https://www.jhuapl.edu/sites/default/files/2024-09/34-01-McAdams.pdf",
"gravity":"Genova et al., HgM008, existing repo 6x6 truncation of NASA GSFC ggmes_100v08_sha.tab; https://pgda.gsfc.nasa.gov/products/71",
"de440":"Park et al. (2021), JPL DE440/441, https://doi.org/10.3847/1538-3881/abd414",
"srp_mass":"Projected area 6.5 m2 and Cr=1.35 are project engineering estimates, not telemetry. Nominal finite mass comes from unchanged phase-appropriate legacy summary/CSV; coast dm/dt=0. No maneuver or momentum dump is modeled."
}
def digest(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
 return h.hexdigest()
def ref(p,center):
 s=p.read_text('utf-8'); head,data=s.split('$$SOE')
 required=[r'Target body name:\s*MESSENGER \(spacecraft\) \(-236\)',r'Center body name:\s*'+('Sun \\(10\\)' if center==10 else 'Mercury \\(199\\)'),
           r'Output units\s*:\s*KM-S',r'Reference frame\s*:\s*ICRF',r'Output type\s*:\s*GEOMETRIC cartesian states',r'JDTDB']
 assert all(re.search(pat,head) for pat in required),p
 a=list(csv.reader(io.StringIO(data.split('$$EOE')[0].strip())))
 t=np.array([float(x[0]) for x in a]); y=np.array([[float(z) for z in x[2:8]] for x in a])
 assert np.all(np.diff(t)>0) and np.isfinite(y).all()
 return t,y
def score(y,ref):
 e=y[:,:6]-ref; a=D(e[:,:3],axis=1); b=1000*D(e[:,3:],axis=1)
 return dict(n=len(a),pos_rmse_km=float(np.sqrt(np.mean(a*a))),vel_rmse_ms=float(np.sqrt(np.mean(b*b))),pos_max_km=float(max(a)),vel_max_ms=float(max(b)))
def stack_interp(t,old,cur):return np.array([np.interp(t,old,x) for x in cur.T]).T
def load_old(path):
 with path.open(encoding='utf8') as f: a=list(csv.DictReader(f))
 t=np.array([float(x['jd_tdb']) for x in a]); assert np.all(np.diff(t)>0)
 mats={}
 for key in ['helio','target']:
  cols=[f'{p}_{key}_km' for p in 'xyz']+[f'v{p}_{key}_kms' for p in 'xyz']
  mats[key]=np.array([[float(x[c]) for c in cols] for x in a])
 return t,mats,np.array([float(x['mass_kg']) for x in a])
def env(spk,j0,jend,isorb):
 c=1 if isorb else 10
 # C2 interpolation is only for planetary positions, never for spacecraft states.
 ts=np.linspace(-DAY, (jend-j0)*DAY+DAY, int((jend-j0+2)*12)+2)
 jd=j0+ts/DAY
 def bary(i):
  if i in (399,301):return spk[0,3].compute(jd)+spk[3,i].compute(jd)
  return spk[0,i].compute(jd)
 origin=bary(c); ids=[i for i in MU if i!=c]
 rs=np.array([(bary(i)-origin).T for i in ids]).transpose(1,0,2)
 ds=CubicSpline(ts,rs,axis=0)
 return ds,np.array([MU[i] for i in ids])[:,None],(ids.index(10) if isorb else None)
def compact_dump(obj,p):
 p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf8')
def main():
 p=argparse.ArgumentParser();p.add_argument('--root',type=Path,default=Path(__file__).resolve().parents[2]);p.add_argument('--out',type=Path);arg=p.parse_args()
 root=arg.root.resolve();out=(arg.out or root).resolve()
 hp=root/'hpop'; rd=hp/'data/flight_ephem/messenger'; sc=hp/'outputs/trajectories/MESSENGER_full.csv'
 sys.path.insert(0,str(hp/'src'))
 from lunar_hpop.time_frames import jd_tdb_to_utc_iso as utc, utc_to_jd_tdb as jdutc, mercury_rotation_matrix as rot
 from lunar_hpop.gravity import SphericalHarmonicsGravity
 srcgrav=hp/'data/gravity/mercury_gravity.json'; grav=SphericalHarmonicsGravity.from_json(srcgrav); de=hp/'data/ephemeris/de440s.bsp'
 oldt,olds,oldmass=load_old(sc);spk=SPK.open(str(de))
 directory=out/'hpop/outputs/messenger_phase_coasts'; ui=out/'webui/data/model_variants'
 ui.mkdir(exist_ok=True,parents=True)
 report={'mission':'MESSENGER','dependencies':{'numpy':np.__version__,'scipy':__import__('scipy').__version__,'jplephem':__import__('jplephem').__version__},'sources':SOURCES,'reference_id':-236,'reference_hint':'The two vector files themselves say MESSENGER_MERGED_2. Do not infer an SPK file/version from the legacy report or call it independent Doppler/range data.','units':'ICRF geometric km and km/s; epochs JD TDB; display UTC uses leap seconds and periodic TDB−TT.','hashes':{str(q.relative_to(root)).replace(chr(92),'/'):digest(q) for q in [rd/CRUISE,rd/ORBIT,de,srcgrav,sc]},'full_legacy_recheck':{},'arcs':{},'method':'State from first Horizons epoch of each independent named coast only; propagate in continuous time with DOP853. No interpolation between spacecraft reference points. N-body DE440s indirect accelerations; solar static-monopole 1PN for cruise, bounded effective radial solar pressure (spherical eclipse in Mercury frame), finite nominal constant mass. No thrust on these coasts. Mercury 6x6 rotating field, unequal planet/satellite GMs and local solar tide; momentum dumps, time-varying attitude, albedo and IR not available. The only calibrated scalar is cruise SRP area-to-mass on early data.'}
 variants=[]
 for f,key,start,end,isorb,name in [(CRUISE,'helio','2004-11-19T00:00:00Z','2005-06-23T12:00:00Z',False,'tcm3_to_tcm5'),(ORBIT,'target','2011-03-18T01:12:00Z','2011-03-22T00:00:00Z',True,'post_moi')]:
  tt,rr=ref(rd/f,199 if isorb else 10); full=(tt>=oldt[0])&(tt<=oldt[-1]); old=stack_interp(tt[full],oldt,olds[key]); report['full_legacy_recheck'][f]=score(old,rr[full])
  if not isorb:
   comp=old-rr[full];sse=np.sum(comp[:,:3]**2,axis=1);fulljd=tt[full];early=fulljd<jdutc('2005-08-02T19:13:08Z')
   report['legacy_cruise_concentration']={'before_first_Earth_flyby_samples':int(early.sum()),'whole_window_samples':len(fulljd),'before_first_Earth_flyby_fraction_of_legacy_position_squared_error':float(sse[early].sum()/sse.sum()),'note':'Descriptive decomposition of fixed legacy baseline, not new whole-mission residuals.'}
  m=(tt>=jdutc(start))&(tt<=jdutc(end)); t=tt[m]; y=rr[m]; assert t[0]>=oldt[0] and t[-1]<=oldt[-1]
  sec=(t-t[0])*DAY; ds,mus,sunidx=env(spk,t[0],t[-1],isorb)
  mass=float(np.interp(t[0],oldt,oldmass)); assert 500.<mass<1108.
  y0=np.r_[y[0],mass]; gm=grav.gm if isorb else MU[10]; nom_area=6.5*1.35
  def integrate(mode,area,last=None,maxstep=None):
   times=sec if last is None else sec[:last]; ms=maxstep or (360. if isorb else 43200.)
   def fun(s,Y):
    r=Y[:3];v=Y[3:6];r2=r@r;rn=np.sqrt(r2);acc=-gm/r2/rn*r
    if mode!='central':
     b=ds(s);delta=b-r; acc+=np.sum(mus*(delta/np.sum(delta*delta,1)[:,None]**1.5-b/np.sum(b*b,1)[:,None]**1.5),axis=0)
     if isorb:
      B=rot(t[0]+s/DAY);acc+=B.T@grav.accel_perturbation(B@r,adaptive=False);solar=r-b[sunidx]
      # Spherical Mercury and finite solar disk overlap; no attitude/light-curve model.
      sun=b[sunidx]-r; sd=D(sun); sep=np.arccos(np.clip((-r)@sun/(rn*sd),-1,1)); alpha=np.arcsin(695700./sd); beta=np.arcsin(min(1.,2439.7/rn))
      if sep>=alpha+beta: light=1.
      elif beta>=sep+alpha: light=0.
      elif alpha>=sep+beta: light=1.-(beta/alpha)**2
      else:
       d=sep; ca=np.clip((d*d+alpha*alpha-beta*beta)/(2*d*alpha),-1,1);cb=np.clip((d*d+beta*beta-alpha*alpha)/(2*d*beta),-1,1)
       u=max(0.,(-d+alpha+beta)*(d+alpha-beta)*(d-alpha+beta)*(d+alpha+beta));light=1.-(alpha*alpha*np.arccos(ca)+beta*beta*np.arccos(cb)-0.5*np.sqrt(u))/(np.pi*alpha*alpha)
     else:
      solar=r; light=1.;acc+=(gm/CS**2/rn**3)*((4*gm/rn-v@v)*r+4*(r@v)*v)
     acc+=light*P0*area/Y[6]/1000.*AU**2*solar/D(solar)**3
    return np.r_[v,acc,0.]
   def peri(s,Y):return Y[:3]@Y[3:6]
   peri.direction=1;peri.terminal=False
   def apo(s,Y):return Y[:3]@Y[3:6]
   apo.direction=-1;apo.terminal=False
   sol=solve_ivp(fun,(0,times[-1]),y0,method='DOP853',rtol=2e-12,atol=np.array([1e-7]*3+[1e-13]*3+[1e-10]),dense_output=True,events=(peri,apo) if isorb else None,max_step=ms)
   assert sol.success;return sol,sol.sol(times).T
  # One fixed seed, no fitting in Mercury orbit. Cruise: use first 8 rows (seed+21 days) to estimate ONE nonnegative SRP parameter; all future rows are withheld.
  k=1 if isorb else 8; area=nom_area;cal_info=None
  if not isorb:
   a0=integrate('full',0.,k)[1][1:,:3];a1=integrate('full',nom_area,k)[1][1:,:3]
   sensitivity=(a1-a0)/nom_area;goal=y[1:k,:3]-a0
   raw=float(np.sum(sensitivity*goal)/np.sum(sensitivity**2));area=float(np.clip(raw,0.,2*nom_area))
   cal_info={'n_early_rows_including_seed':k,'sole_fit_parameter_effective_CrA_m2':area,'raw_m2':raw,'bounds_m2':[0.,2*nom_area],'area_over_mass_m2_kg':area/mass,'bounds_basis':'Engineering sensitivity interval from zero to double the legacy nominal effective projected area, not a measured optical area.','last_calibration_utc':utc(t[k-1])}
  legacy=stack_interp(t,oldt,olds[key]); truth=y[k:]; hold=lambda z:score(z[k:],truth)
  central=integrate('central',0.)[1]; nominal=integrate('full',nom_area)[1] if not isorb else None
  sol,pred=integrate('full',area);assert np.all(np.isfinite(pred)) and np.all(pred[:,6]==mass)
  tight,pp2=integrate('full',area,maxstep=180. if isorb else 21600.)
  num_check={'comparison':'Independently rerun DOP853 with half the allowed maximum integration step; differences on all evaluation epochs, not a truth score.','max_position_delta_km':float(np.max(D(pp2[:,:3]-pred[:,:3],axis=1))),'max_velocity_delta_ms':float(np.max(1000*D(pp2[:,3:6]-pred[:,3:6],axis=1)))}
  radius=D(pred[:,:3],axis=1); phys={'finite_states':bool(np.isfinite(pred).all()),'monotonic_time':bool(np.all(np.diff(sec)>0)),'constant_mass_kg':float(pred[0,6]),'mass_not_measured':True,'no_crossing_central_body_at_nodes':bool(radius.min()>(2439.7 if isorb else 695700.)),'minimum_sampled_central_distance_km':float(radius.min()),'positive_mass':bool(pred[:,6].min()>0),'gravity_is_navigation_informed':'HgM008 derived from this mission; reference and force model are not independent' if isorb else None}
  if isorb:
   oe_t,oe_y=ref(rd/'horizons_merc_orbit_2d.txt',199); iq=np.flatnonzero((oe_t>=t[0])&(oe_t<=t[-1])); jt,ii,jj=np.intersect1d(t,oe_t[iq],return_indices=True)
   phys['second_Horizons_export_overlap']={'same_navigation_product_not_independent':True,'filename':'horizons_merc_orbit_2d.txt','sha256':digest(rd/'horizons_merc_orbit_2d.txt'),'matches':int(len(jt)),'shared_epoch_reference_position_max_km':float(max(D(oe_y[iq[jj],:3]-y[ii,:3],axis=1))) if len(jt) else None}
   phys['minimum_integrated_periapsis_km']=float(np.min(D(sol.y_events[0][:,:3],axis=1)))
  before=hold(legacy);after=hold(pred);cmp={'legacy_same_epochs':before,'same_anchor_central_only':hold(central),'dynamics':after}
  if nominal is not None:cmp['same_anchor_full_forces_nominal_SRP']=hold(nominal)
  split=k+(len(t)-k)//2
  halfs={n:score(pred[l:u],y[l:u]) for n,l,u in [('first_temporal_half',k,split),('second_temporal_half',split,len(t))]}
  highalt=None
  if isorb:
   ev=sol.t_events;states=sol.y_events
   assert len(ev[0])>=2 and len(ev[1])>=2
   rp=states[0][0,:3];vp=states[0][0,3:6];B=rot(t[0]+ev[0][0]/DAY);h=B@np.cross(rp,vp)
   q=B@rp
   vals={'periapsis_alt_km':float(D(rp)-2439.7),'periapsis_lat_deg':float(np.degrees(np.arcsin(q[2]/D(q)))),'inc_mercury_eq_deg':float(np.degrees(np.arccos(h[2]/D(h)))),'apo_to_apo_period_hr':float((ev[1][1]-ev[1][0])/3600)}
   ranges={'periapsis_alt_km':[125,225],'periapsis_lat_deg':[56,62],'inc_mercury_eq_deg':[81.5,83.5],'apo_to_apo_period_hr':[12.-10./60,12.+10./60]}
   highalt={'first_complete_post_MOI_orbit_measurements':vals,'published_initial_orbit_bounds':ranges,'within_range':{key:(lo<=vals[key]<=hi) for key,(lo,hi) in ranges.items()},'first_periapsis_utc':utc(t[0]+ev[0][0]/DAY),'first_apoapsis_utc':utc(t[0]+ev[1][0]/DAY),'comparison_scope':'First unpowered orbit geometry after seeded cutoff state; not proof the insertion maneuver or its cutoff state was reproduced. Periapsis altitude is relative to the 2439.7-km mean sphere; period is event to event.'}
  oi=np.searchsorted(oldt,t[k:]);w=(oldt[oi]-oldt[oi-1])*DAY
  gap={'median_s':float(np.median(w)),'max_s':float(w.max()),'metric':'spacing between bracketing legacy CSV nodes on withheld Horizons epochs'}
  if not isorb:
   fst=(fulljd>=t[k])&(fulljd<=t[-1]);report['legacy_cruise_concentration']['selected_65_holdouts_fraction_of_whole_legacy_position_squared_error']=float(sse[fst].sum()/sse.sum())
  code='MESSENGER_'+name+'.csv'
  with (ui/code).open('w',encoding='utf8',newline='') as ff:
   w=csv.writer(ff);fr='meci' if isorb else 'helio';w.writerow(['jd_tdb','epoch_utc','phase','outside_calibration']+[f'{i}_{fr}_km' for i in 'xyz']+[f'v{i}_{fr}_kms' for i in 'xyz']+['mass_kg','position_error_km','velocity_error_ms'])
   for n,(j,pp,yy) in enumerate(zip(t,pred,y)):w.writerow([j,utc(j),name,int(n>=k),*pp,D(pp[:3]-yy[:3]),1000*D(pp[3:6]-yy[3:])])
  report['arcs'][name]={'start_utc':utc(t[0]),'end_utc':utc(t[-1]),'frame':'Mercury(199)/ICRF' if isorb else 'Sun(10)/ICRF','baseline_interpolation':'unchanged CSV positions and velocities individually linearly interpolated on same JD TDB, no extrapolation',
   'legacy_bracket_spacing':gap,'numerical_refinement': num_check,'seed_position_offset_vs_legacy_km':float(D(legacy[0,:3]-y[0,:3])),'physical_checks':phys,'holdout_start_utc':utc(t[k]),'holdout_rows':len(t)-k,'calibration':cal_info,'assumed_coast_mass_kg':mass,'force_ablation':cmp,'dynamics_temporal_halves':halfs,'historical_orbit_checks':highalt,'criterion':'Published initial geometry ranges only. No absolute position/velocity RMSE requirement supplied.' if isorb else 'No flight-team absolute vector RMSE threshold identified. This coast ends before TCM-5; no Earth-flyby accuracy claim.','output':'webui/data/model_variants/'+code}
  if isorb:
   v=highalt['first_complete_post_MOI_orbit_measurements']; nt=sum(highalt['within_range'].values())
   cz=f"首个完整轨道：近水点高 {v['periapsis_alt_km']:.2f} km、纬度 {v['periapsis_lat_deg']:.2f}°N、水星赤道倾角 {v['inc_mercury_eq_deg']:.2f}°、远水点间周期 {v['apo_to_apo_period_hr']:.3f} h，历史初轨几何要求满足 {nt}/4 项。"
   ce=f"First complete orbit: {v['periapsis_alt_km']:.2f} km periapsis, {v['periapsis_lat_deg']:.2f}°N, {v['inc_mercury_eq_deg']:.2f}° equatorial inclination, {v['apo_to_apo_period_hr']:.3f} h apoapsis-to-apoapsis; {nt}/4 historical geometry limits met."
  else:cz='位于已执行的 TCM-3 和 TCM-5 之间，TCM-4 取消。未找到该巡航段绝对 RMSE 验收限值。';ce='Between executed TCM-3 and TCM-5; TCM-4 cancelled. No absolute cruise vector RMSE requirement identified.'
  variants.append(dict(id=name,title_zh='MESSENGER 入轨后 · 首批水星轨道滑行' if isorb else 'MESSENGER 初期日心巡航 · TCM-3 至 TCM-5 间滑行',title_en='MESSENGER initial Mercury orbits after MOI' if isorb else 'MESSENGER early cruise coast between TCM-3 and TCM-5',
   start_utc=utc(t[0]),end_utc=utc(t[-1]),method_zh='以点火结束后的一个导航状态起算；在水星固连 6×6 引力场、第三体及带遮影光压下连续积分，不回填星历。' if isorb else '用一次日心导航初值连续积分多体引力、太阳一阶相对论及光压；前 21 天估计一个有效光压面积，随后状态全部留出。',
   method_en='One post-burn navigation seed; continuous Mercury 6x6, third-body and shadowed SRP integration; no subsequent state resets.' if isorb else 'One heliocentric seed; solar 1PN, third-body gravity and SRP. Estimate a single SRP area in the first 21 days, with every later sample held out.',
   holdout_n=len(t)-k,baseline_pos_rmse_km=before['pos_rmse_km'],pos_rmse_km=after['pos_rmse_km'],baseline_vel_rmse_ms=before['vel_rmse_ms'],vel_rmse_ms=after['vel_rmse_ms'],criteria_zh=cz,criteria_en=ce,limits_zh=('不验证入轨点火和后续四年。' if isorb else '不验证其他巡航、机动或地球飞越。')+'评估参照同一导航产品，不是独立测轨；恒定质量和光压面积为模型量。',limits_en=('Does not test the insertion burn or later four years. ' if isorb else 'Does not test other cruise legs, burns or Earth flyby. ')+'Comparison to same navigation product, not independent tracking. Constant mass and optical area are model quantities.',summary_path='hpop/outputs/messenger_phase_coasts/summary.json',trajectory_url='data/model_variants/'+code))
  print(name,before,after,cal_info,highalt,flush=True)
 spk.close(); compact_dump(report,directory/'summary.json');compact_dump({'schema_version':1,'mission_id':'MESSENGER','variants':variants},ui/'MESSENGER.json')
if __name__=='__main__':main()
