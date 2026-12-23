"""ExoMars TGO post-MOI 2016: deterministic coast, not Schiaparelli or an aerobraking simulation.

From ASTRAEA: hpop/.venv/Scripts/python -B hpop/scripts/exomars_tgo_capture_coast.py
Optional: --root <repo> --out <alternate output tree>. No network or updates to baseline.
"""
import argparse
import csv
import hashlib
import io
import json
import re
import shutil
import sys
from pathlib import Path
import numpy as np
from jplephem.spk import SPK
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline, CubicHermiteSpline
from scipy.optimize import brentq

DAY=86400.
AU=149597870.7
SOL=88775.244 # Mars mean solar day in SI seconds (24h 39m 35.244s)
D=np.linalg.norm
NASA="https://ssd.jpl.nasa.gov/horizons/"
ISSFD="https://issfd.org/ISSFD_2019/ISSFD_2019_AIAC18_Guilany%C3%A0_Jan%C3%A9-Robert.pdf"
PRESS="https://www.esa.int/Newsroom/Press_Releases/ExoMars_TGO_reaches_Mars_orbit_while_EDM_situation_under_assessment"
ESA="https://www.esa.int/media/exomars-first-year-in-orbit-en-347589"
SC='EXOMARS_TGO'
def digest(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def dump(data,p):
 p.parent.mkdir(parents=True,exist_ok=True)
 p.write_text(json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False)+'\n','utf8')
def read_ref(p):
 h,data=p.read_text('utf8').split('$$SOE')
 fields=dict(re.findall(r'^([^:\n]+?)\s*:\s*([^\n]*)$',h,re.M))
 for pat in [r'Target body name:\s*ExoMars16 TGO \(spacecraft\) \(-143\)',r'Center body name:\s*Mars \(499\)',
             r'Center-site name:\s*BODY CENTER',r'Output units\s*:\s*KM-S',r'Output type\s*:\s*GEOMETRIC cartesian states',
             r'Reference frame\s*:\s*ICRF',r'JDTDB']:
  if not re.search(pat,h):raise ValueError(f'Wrong reference body/frame/units/epoch: {pat}')
 a=list(csv.reader(io.StringIO(data.split('$$EOE')[0].strip())))
 j=np.array([float(row[0]) for row in a]);y=np.array([list(map(float,row[2:8])) for row in a])
 assert np.all(np.diff(j)>0) and np.isfinite(y).all();return j,y
def read_legacy(f,j):
 with f.open(encoding='utf8') as fp:a=list(csv.DictReader(fp))
 jt=np.array([float(p['jd_tdb']) for p in a]);assert np.all(np.diff(jt)>=0)
 col=[f'{axis}_mci_km' for axis in 'xyz']+[f'v{axis}_mci_kms' for axis in 'xyz']
 states=np.array([[float(row[c]) for c in col] for row in a]);ph=[row['phase'] for row in a]
 y=np.full((len(j),6),np.nan);reason=[];gaps=[];mass=np.array([float(p['mass_kg']) for p in a])
 for n,x in enumerate(j):
  hi=jt.searchsorted(x);skip=''
  if x<jt[0] or x>jt[-1]:skip='outside'
  elif jt[hi]==x:
   if hi+1<len(jt) and jt[hi+1]==x:skip='ambiguous_epoch'
   else:y[n]=states[hi]
  else:
   lo=hi-1;gap=jt[hi]-jt[lo]
   if ph[lo]!=ph[hi]:skip='phase_boundary'
   elif gap>1:skip='long_gap'
   else:y[n]=states[lo]+(x-jt[lo])/gap*(states[hi]-states[lo])
  reason.append(skip);gaps.append(float('nan') if hi<1 or hi>=len(jt) else float((jt[hi]-jt[hi-1])*DAY))
 return y,np.array(reason),np.array(gaps),jt,mass,next(row['epoch_utc'] for row in a if row['phase']=='mars_aerobraking')
def score(x,y):
 e=x[:,:6]-y;ep=D(e[:,:3],axis=1);ev=1000*D(e[:,3:],axis=1)
 return dict(n=len(ep),pos_rmse_km=float(np.sqrt(np.mean(ep**2))),vel_rmse_ms=float(np.sqrt(np.mean(ev**2))),
             max_position_km=float(max(ep)),max_velocity_ms=float(max(ev)))
def load_gravity(cof,model):
 lines=cof.read_text().splitlines();head=next(l for l in lines if l.startswith('POTFIELD')).split();gm=float(head[4])/1e9;rad=float(head[5])/1000
 N=12;C=np.zeros((N+1,N+1));S=np.zeros_like(C);C[0,0]=1.
 for s in lines:
  if not s.startswith('RECOEF'):continue
  c=re.findall(r'[+-]?(?:\d+\.\d+(?:[eEdD][+-]?\d+)?|\d+)',s);n,m=map(int,c[:2])
  if n>N:continue
  C[n,m]=float(c[2].replace('D','E'));S[n,m]=float(c[3].replace('D','E')) if len(c)>3 else 0.
 assert abs(C[2,0]+.000874505470818420)<1e-14 and 42000<gm<43000 and 3390<rad<3410
 return model(gm,rad,C,S,N)
def main():
 p=argparse.ArgumentParser();p.add_argument('--root',type=Path,default=Path(__file__).resolve().parents[2]);p.add_argument('--out',type=Path);p.add_argument('--period-ref',type=Path);ar=p.parse_args()
 root=ar.root.resolve();out=(ar.out or root).resolve();hp=root/'hpop'
 sys.path.insert(0,str(hp/'src'));from lunar_hpop.gravity import SphericalHarmonicsGravity
 from lunar_hpop.time_frames import jd_tdb_to_utc_iso as utc,utc_to_jd_tdb as jdutc,mars_rotation_matrix as rot
 rf=hp/'data/flight_ephem/exomars_tgo/horizons_mars_arr_1h.txt';legacy=hp/'outputs/trajectories/EXOMARS_TGO_full.csv'
 shared=hp/'data/flight_ephem/maven/naif_rec';cof=shared/'GMM2B.cof';de=hp/'data/ephemeris/de440s.bsp';mars=shared/'mar097s.bsp'
 periodref=(ar.period_ref or hp/'outputs/exomars_tgo_capture_coast/horizons_period_15m.txt').resolve()
 period_target=out/'hpop/outputs/exomars_tgo_capture_coast/horizons_period_15m.txt'
 period_target.parent.mkdir(parents=True,exist_ok=True)
 if periodref != period_target.resolve():shutil.copyfile(periodref,period_target)
 inputs=[rf,legacy,cof,de,mars];gt=load_gravity(cof,SphericalHarmonicsGravity)
 j,ref=read_ref(rf);old,reason,gaps,oldj,masses,firstab=read_legacy(legacy,j);av=reason==''
 original=score(old[av],ref[av]);assert original['n']==190
 b=j>jdutc('2016-10-19T15:24:00Z');t=j[b];y=ref[b];old=old[b];flag=av[b].copy();flag[0]=False;rs=reason[b];ss=(t-t[0])*DAY;m=float(np.interp(t[0],oldj,masses))
 # One post-cutoff MCI state; no fit anywhere. Extend only the event search up to next apoapsis (NOT new spacecraft validation).
 extension=7.5*DAY;nodes=np.linspace(-7200,extension+7200,191);jd=t[0]+nodes/DAY
 mu=np.array([132712440041.27942,398600.435507,4902.800118,324858.592,126712764.1,.0007087,.00009615])[:,None]
 with SPK.open(str(de)) as k,SPK.open(str(mars)) as mk:
  maroff=mk[4,499].compute(jd)[:3]
  mars_ssb=k[0,4].compute(jd)+maroff
  ext=[k[0,10].compute(jd),k[0,3].compute(jd)+k[3,399].compute(jd),k[0,3].compute(jd)+k[3,301].compute(jd),k[0,2].compute(jd),k[0,5].compute(jd)]
  # Small moon orbits require finer sampling than distant planets. Evaluate moon SPKs every 180 s.
  ep=CubicSpline(nodes,np.array([(x-mars_ssb).T for x in ext]).transpose(1,0,2),axis=0)
  fine=np.arange(-7200,extension+7400,180.);jf=t[0]+fine/DAY
  off=mk[4,499].compute(jf)[:3];mo=CubicSpline(fine,np.array([(mk[4,i].compute(jf)[:3]-off).T for i in (401,402)]).transpose(1,0,2),axis=0)
 def run(mode,maxstep):
  def fun(s,Y):
   r=Y[:3];rn=D(r);a=-gt.gm*r/rn**3
   if mode!='two_body':
    bf=rot(t[0]+s/DAY);a+=bf.T@gt.accel_perturbation(bf@r,degree_limit=(2 if mode=='low_degree' else 12),adaptive=False)
    bodies=np.vstack((ep(s),mo(s)));v=bodies-r; a+=np.sum(mu*(v/np.sum(v*v,1)[:,None]**1.5-bodies/np.sum(bodies*bodies,1)[:,None]**1.5),axis=0)
    solar=r-bodies[0];sd=D(solar);sr=695700.;mr=3396.19
    ang=np.arccos(np.clip(r@solar/(rn*sd),-1.,1.));sa=np.arcsin(sr/sd);ma=np.arcsin(min(1.,mr/rn))
    if ang>=sa+ma:light=1.
    elif ma>=ang+sa:light=0.
    elif sa>=ang+ma:light=1.-(ma/sa)**2
    else:
     a1=np.clip((ang**2+sa**2-ma**2)/(2*ang*sa),-1.,1.);a2=np.clip((ang**2+ma**2-sa**2)/(2*ang*ma),-1.,1.)
     q=max(0.,(-ang+sa+ma)*(ang+sa-ma)*(ang-sa+ma)*(ang+sa+ma));light=1-(sa**2*np.arccos(a1)+ma**2*np.arccos(a2)-.5*np.sqrt(q))/(np.pi*sa**2)
    a+=light*4.56e-6*22*1.30/Y[6]*.001*AU**2*solar/sd**3
   return np.r_[Y[3:6],a,0.]
  def peri(s,Y):return Y[:3]@Y[3:6]
  def apo(s,Y):return Y[:3]@Y[3:6]
  peri.direction=1.;apo.direction=-1.
  z=solve_ivp(fun,(0,extension),np.r_[y[0],m],method='DOP853',rtol=2e-12,atol=[1e-8]*3+[1e-13]*3+[1e-10],max_step=maxstep,events=(peri,apo),dense_output=True)
  assert z.success;return z,z.sol(ss).T
 central,coarse=run('two_body',1800.);_,low=run('low_degree',1800.)
 sol,pred=run('nominal',1800.);_,tight=run('nominal',900.)
 assert np.isfinite(pred).all() and np.all(pred[:,6]==m) and 1200<m<3300
 before=score(old[flag],y[flag]);after=score(pred[flag],y[flag])
 pe,ap=sol.t_events
 assert 0<ap[0]<pe[0]<ss[-1]<ap[1]
 rad=float(D(sol.y_events[0][0,:3]));ell=rot(t[0]+pe[0]/DAY)@sol.y_events[0][0,:3]
 # Along-radius topography-free reference ellipsoid, distinguish from orbital-center radius and mean-sphere altitude.
 ray=ell/D(ell); surf=1/np.sqrt(np.sum((ray/np.array([3396.19,3396.19,3376.2]))**2))
 radii=[D(sol.y_events[1][0,:3]),rad];period=(ap[1]-ap[0])/3600.;refp=4*SOL/3600+4+6/60
 geom=dict(min_radius_km=rad,periapsis_radial_ellipsoid_altitude_km=rad-surf,periapsis_equatorial_sphere_alt_km=rad-3396.19,apoapsis_equatorial_sphere_alt_km=float(radii[0]-3396.19),
           periapsis_utc=utc(t[0]+pe[0]/DAY),first_apoapsis_utc=utc(t[0]+ap[0]/DAY),second_apoapsis_utc=utc(t[0]+ap[1]/DAY),
           closed_bound=True,anomalistic_period_estimate_h=float(period),flight_OD_period_h=refp,period_difference_minutes=float((period-refp)*60),
           period_note='Apoapsis-to-apoapsis integration; second apoapsis outside navigation holdout. Flight team gives actual period = four Martian solar days plus 4 h 06 min; not a vector acceptance tolerance.',
           historic_altitudes='ESA approximate descriptive values: 250 and 98000 km; compare, but do not treat rounded figures as strict intervals.')
 # Separate, later 15-minute export; never used in the integration or fitting. It spans both apoapses.
 extra,ey=read_ref(periodref); exs=(extra-t[0])*DAY;evr=np.sum(ey[:,:3]*ey[:,3:],axis=1)
 spl=CubicHermiteSpline(exs,ey[:,:3],ey[:,3:]);spv=spl.derivative()
 ii=np.flatnonzero((evr[:-1]>0)&(evr[1:]<0))
 assert len(ii)==2 and extra[-1]>t[-1] and exs[-1]<extension
 evt=[brentq(lambda s:float(spl(s)@spv(s)),exs[i],exs[i+1]) for i in ii]
 refperiod=(evt[1]-evt[0])/3600.;eq,ia,ib=np.intersect1d(j,extra,return_indices=True); assert len(eq)>0 and np.max(abs(ref[ia]-ey[ib]))<1.e-10
 extra_mask=extra>t[-1];extra_score=score(sol.sol(exs[extra_mask]).T,ey[extra_mask])
 geom.update({'supplemental_navigator_apoapsis_times_utc':[utc(t[0]+v/DAY) for v in evt],'supplemental_navigation_apo_to_apo_h':refperiod,
              'model_minus_navigation_period_seconds':float((period-refperiod)*3600.),'supplemental_provenance':'Later Horizons 15-minute export; same merged OD not independent tracking. Raw position+velocity Hermite interpolated to locate the two extrema; spacecraft propagation never uses these later records.',
              'supplemental_reference_agrees_on_original_hourly_epochs':int(len(eq)),'published_ESA_periapsis_band_km':[230,310],'first_periapsis_in_described_band':bool(230<=rad-surf<=310),
              'period_note':'Both extrema checked against the supplemental export. Approximate ESOC flight-team recap (four solar days + 4 h 06 min) exceeds both actual navigation-product and modeled periods by about 32 min. Different report/definition/solution is unresolved; no as-flown timing acceptance claimed.'})
 geom['historic_altitudes']='ESA 2016-11-29 initial-operations description gives 230–310 km periapsis, around 98,000 km apoapsis and about 4.2 days; not formal insertion tolerances.'
 assert np.all(np.linalg.norm(pred[:,:3],axis=1)>3396.19)
 ms=score(pred[:,:6],tight[:,:6]);dv=D((pred-tight)[:,3:6],axis=1);dr=D((pred-tight)[:,:3],axis=1)
 output=out/'webui/data/model_variants';output.mkdir(parents=True,exist_ok=True);csvname='EXOMARS_TGO_post_moi.csv'
 with (output/csvname).open('w',encoding='utf8',newline='') as f:
  w=csv.writer(f);w.writerow(['jd_tdb','epoch_utc','phase','outside_calibration','paired_legacy_holdout','legacy_exclusion','x_mci_km','y_mci_km','z_mci_km','vx_mci_kms','vy_mci_kms','vz_mci_kms','mass_kg','position_error_km','velocity_error_ms'])
  for i,pp in enumerate(pred):
   w.writerow([t[i],utc(t[i]),'actual_capture_coast',int(i>0),int(flag[i]),rs[i],*pp,D(pp[:3]-y[i,:3]),1000*D(pp[3:6]-y[i,3:6])])
 repo='hpop/outputs/exomars_tgo_capture_coast/summary.json'
 summary=dict(mission_id=SC,scope='Post-MOI closed-orbit coast from first archived UTC epoch after ESA cutoff to end of the local navigation arc; no MOI burn, EDM or long-term validation.',
  start_utc=utc(t[0]),end_utc=utc(t[-1]),holdout_start_utc=utc(t[np.where(flag)[0][0]]),dynamics_reference_points=len(t),paired_holdout_points=int(flag.sum()),paired_exclusions_after_seed={str(q):int(sum(rs[1:]==q)) for q in set(rs[1:]) if q},
  identity='JPL Horizons ExoMars16 TGO (-143), Mars body center (499), ExoMars16_merged, geometric ICRF (km, km/s), JD TDB. No individual reconstructed SPK name or radiometric accuracy is claimed from that header.',
  supplemental_newer_epochs_only={'scope':'Strictly later than last original reference, 15-min cadence. Same-product forecast test beyond the original archive. No fit or state reset, no legacy paired metric over its synthetic aerobraking phase.','start_utc':utc(extra[extra_mask][0]),'end_utc':utc(extra[-1]),'score':extra_score,'raw_sha256':digest(periodref),'source_file':'hpop/outputs/exomars_tgo_capture_coast/horizons_period_15m.txt'},
  full_legacy_recheck=original,paired_legacy=before,paired_current=after,all_nonseed_new=score(pred[1:],y[1:]),same_seed_two_body=score(coarse[flag],y[flag]),same_seed_degree_2_and_perturbations=score(low[flag],y[flag]),higher_force_model_not_fit=True,
  held_out_time_halves=[score(pred[ii],y[ii]) for ii in np.array_split(np.flatnonzero(flag),2)],geometry=geom,
  physical_audit={'nominal_constant_mass_kg_from_old_product_not_telemetry':m,'minimum_periapsis_radial_ellipsoid_altitude_km':rad-surf,'states_finite':True,'no_cycle_resets_or_parameters_fit':True,'first_old_mars_aerobraking_label_utc':firstab,
  'actual_aerobraking_start_utc_date':'2017-03-15','difference_note':'Legacy source intentionally condenses later aerobraking into October 2016; unsuitable for same-epoch tracking. Corrected product stays a coast across this artificial boundary; the pairing algorithm forbids interpolating over any old phase transition.',
  'numerical_refinement_max_km':float(max(dr)),'numerical_refinement_max_ms':float(1000*max(dv)),'old_max_interpolation_gap_s_on_holdout':float(max(gaps[b][flag]))},
  method='One post-cutoff reference state. DOP853, 7D finite constant mass, no forced burns; rotating 12x12 GMM-2B field plus differential solar, planetary, Phobos and Deimos forces (DE440s / mar097s) and shadowed SRP. No orbital state library retrieval after seed; model state never reset. No atmospheric drag modeled on this short high-eccentricity coast; no measured mass or attitude timeline.',
  engineering_limits='No official absolute state-vector RMSE threshold located; compare as-flown geometry and report residuals. Checking capture geometry seeded AFTER the burn is not verifying burn performance or predicting insertion from launch. Navigation samples share the seeded source, not independent radiometric measurements.',
  sources={'horizons':NASA,'supplemental_horizons_api':'https://ssd.jpl.nasa.gov/api/horizons.api?format=text&COMMAND=%27-143%27&OBJ_DATA=%27NO%27&MAKE_EPHEM=%27YES%27&EPHEM_TYPE=%27VECTORS%27&CENTER=%27500%40499%27&START_TIME=%272016-10-21+14%3A00%27&STOP_TIME=%272016-10-26+04%3A00%27&STEP_SIZE=%2715+m%27&OUT_UNITS=%27KM-S%27&REF_PLANE=%27FRAME%27&REF_SYSTEM=%27ICRF%27&VEC_TABLE=%272%27&VEC_CORR=%27NONE%27&CSV_FORMAT=%27YES%27','initial_orbit_ESA_November':'https://www.esa.int/Science_Exploration/Human_and_Robotic_Exploration/Exploration/ExoMars/First_views_of_Mars_show_potential_for_ESA_s_new_orbiter','as_flown_cutoff_ESA':PRESS,'rounded_geometry_ESA':ESA,'flight_OD_and_actual_aerobraking':ISSFD,'mars_gravity':'https://raw.githubusercontent.com/nasa/GMAT/main/application/data/gravity/mars/GMM2B.cof','mars_center_moons_only_no_MAVEN_states':'https://naif.jpl.nasa.gov/pub/naif/MAVEN/kernels/spk/mar097s.bsp','solar_system':'https://ssd.jpl.nasa.gov/doc/de440_de441.html'},
  hashes={str(p.relative_to(root)).replace(chr(92),'/'):digest(p) for p in inputs})
 variant=dict(id='post_moi_capture_coast',title_zh='ExoMars TGO 火星首次捕获轨道 · 入轨后滑行',title_en='ExoMars TGO first Martian capture orbit · post-MOI coast',
              start_utc=utc(t[0]),end_utc=utc(t[-1]),method_zh='用一次入轨后的轨道器导航状态，在火星 12×12 引力场、第三体和遮影光压下连续积分；不把 2017 年的气动制动提前到 2016 年。',
              method_en='Continuous post-burn integration from one orbiter navigation seed with Mars 12×12, solar/planetary/moon tides and shadowed SRP; no premature aerobraking.',
              holdout_n=after['n'],baseline_pos_rmse_km=before['pos_rmse_km'],pos_rmse_km=after['pos_rmse_km'],baseline_vel_rmse_ms=before['vel_rmse_ms'],vel_rmse_ms=after['vel_rmse_ms'],
              criteria_zh=f"首个近火点 {rad-surf:.1f} km（ESA 描述 230–310 km），远火点约 {geom['apoapsis_equatorial_sphere_alt_km']:,.0f} km；远火点间周期估计 {period:.2f} h，补充星历 {refperiod:.2f} h；与回顾报告仍差约 32 分钟，无已公布绝对 RMSE 合格线。",
              criteria_en=f"First periapsis {rad-surf:.1f} km (ESA describes 230–310); apoapsis {geom['apoapsis_equatorial_sphere_alt_km']:,.0f} km, modeled apoapsis period {period:.2f} h, supplemental Horizons {refperiod:.2f} h. Flight-team recap differs by ~32 min. No absolute vector RMSE threshold identified.",
              limits_zh='主表只比较入轨后首圈，另用后续 15 分钟星历核对第二个远火点；不验证点火、着陆器或后续气动制动。不是独立测轨。',limits_en='First post-MOI coast only. Second apoapsis checked with a separate later 15-minute navigation export. No burn, EDM or subsequent aerobraking validation. Not independent orbit determination.',
              summary_path=repo,trajectory_url='data/model_variants/'+csvname)
 dump(summary,out/repo);dump({'schema_version':1,'mission_id':SC,'variants':[variant]},output/(SC+'.json'));print('original',original,'paired',before,after,'geometry',geom,flush=True)
if __name__=='__main__':main()

