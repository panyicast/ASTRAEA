"""Strict-check one best continuous INTERNAL partial dataset in a temporary file; never publish it.
No extrapolation in time, no hidden joins, no component position interpolated into a trajectory.
Conditional interpolation is only for evaluating diagnostics at independent archived epochs.
"""
from audit_dynamics import *
from scipy.interpolate import CubicHermiteSpline
import tempfile,importlib.util,gzip,shutil
from build_odyssey_postcapture import mkeys
def read(p):
 with p.open(newline='',encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def run():
 d0=read(OUT/'departure_physical_diagnostic.csv');cr=read(CR);wi=read(WI)
 z=json.loads((OUT/'registered_force_audit.json').read_text());path=OUT/'registered_force_diagnostic.csv';assert digest(path)==z['csv_sha256']
 br=read(path)
 ep=DE440Ephemeris(DATA/'ephemeris/de440s.bsp');fmt=list(cr[0].keys());ek=[s.replace('mci','eme2000') for s in mkeys];hk=[s.replace('mci','helio') for s in mkeys]
 def transform(rows,center):
  for r in rows:
   jd=float(r['jd_tdb']);earth=np.concatenate(ep.earth_heliocentric_state(jd));rr,v=ep._kernel[0,4].compute_and_differentiate(jd);sr,sv=ep._kernel[0,10].compute_and_differentiate(jd);mars=np.r_[rr-sr,(v-sv)/DAY];moon,_=ep.moon_geocentric_state(jd)
   x=np.array([float(r[k]) for k in ((['x_earth_km','y_earth_km','z_earth_km'] if center=='earth' else ['x_mci_km','y_mci_km','z_mci_km'])+['vx_kms','vy_kms','vz_kms'])]);hel=(earth if center=='earth' else mars)+x;geo=x if center=='earth' else hel-earth;mci=x if center=='mars' else hel-mars
   dat=dict(epoch_utc=r['utc'],jd_tdb=r['jd_tdb'],phase='post_separation_coast' if center=='earth' else 'atmospheric_pass_replay',mass_kg=r['mass_kg'],r_sun_km=np.linalg.norm(hel[:3]),r_earth_km=np.linalg.norm(geo[:3]),r_moon_km=np.linalg.norm(geo[:3]-moon),r_mars_km=np.linalg.norm(mci[:3]))
   dat.update(zip(ek,geo));dat.update(zip(hk,hel));dat.update(zip(mkeys,mci));yield dat
 stages=[('conditional_departure_time',list(transform(d0,'earth'))),('frozen_cruise_and_capture',cr),('frozen_walkin',wi),('new_telemetry_registered_force',list(transform(br,'mars')))]
 # At the special pre-exit overlap the generic cadence ends before P336. Carry its exact 7D
 # endpoint through the final actual drag pass without a NAV-derived scale or independent seed.
 extra=None
 if z['pass_logs'][-1]['orbit']==335:
  row=br[-1];j0=float(row['jd_tdb']);x=np.array([float(row[k]) for k in ['x_mci_km','y_mci_km','z_mci_km','vx_kms','vy_kms','vz_kms','mass_kg']]);fm,_=ready_mars()
  end=(utc_to_jd_tdb('2002-01-11T07:55:00Z')-j0)*DAY;peri,apo,ha=orbs(CACHE)[336];tp=(peri-j0)*DAY
  probe=solve(j0,x,tp+650.,[],fm);pc=minimize_scalar(lambda t:np.linalg.norm(states(probe,[t])[0,:3]),bounds=(max(0,tp-550),tp+550),method='bounded').x
  aa,bb,_,fn=rawacc(accfile(CACHE,336),j0)[0];shift=pc-tp
  if abs(shift)<360 and abs(alt(j0+pc/DAY,states(probe,[pc])[0])-ha)<8:
   seg=solve(j0,x,end,[(aa+shift,bb+shift,'drag',lambda t:fn(t-shift))],fm)
   tmin=minimize_scalar(lambda t:np.linalg.norm(states(seg,[t])[0,:3]),bounds=(max(0,pc-400),pc+400),method='bounded').x
   dh=alt(j0+tmin/DAY,states(seg,[tmin])[0])-ha;dt=tmin-tp
   arr=[]
   for i,(aa,bb,typ,sl) in enumerate(seg):
    for t in np.linspace(aa,bb,max(2,1+int(np.ceil((bb-aa)/(20. if typ=='drag' else 90.)))))[int(i>0):]:
     xx=sl.sol(t);jj=j0+t/DAY;rr=dict(zip(['x_mci_km','y_mci_km','z_mci_km','vx_kms','vy_kms','vz_kms','mass_kg'],xx));rr.update(jd_tdb=f'{jj:.11f}',utc=utc(jj));arr.append(rr)
   stages.append(('P336_final_uncalibrated_force_before_exit_burn',list(transform(arr,'mars'))))
   tcheck=np.arange(44.37,end,109.);dd=states(seg,tcheck)[:,:6]-np.array([q(j0+t/DAY,499) for t in tcheck]);extra={'orbit':336,'start_utc':utc(j0),'end_utc':utc(j0+end/DAY),'phase_shift_force_only_s':shift,'time_error_s':dt,'height_error_km':dh,'historical_gate_pass':bool(abs(dh)<=1.5 and abs(dt)<=225),'no_NAV_calibration':True,'heldout':met(dd),'stop_reason':'end of atmospheric reconstruction before the separately modeled January 11 exit maneuver; no independent stage appended'}
 seams=[]
 for (na,a),(nb,b) in zip(stages,stages[1:]):
  i,j=a[-1],b[0];assert abs(float(i['jd_tdb'])-float(j['jd_tdb']))<1e-9
  keys=ek if na=='conditional_departure_time' else mkeys
  dr=np.array([float(i[k])-float(j[k]) for k in keys]);seams.append({'from':na,'to':nb,'epoch_utc':i['epoch_utc'],'km':float(np.linalg.norm(dr[:3])),'ms':float(1000*np.linalg.norm(dr[3:])),'kg':abs(float(i['mass_kg'])-float(j['mass_kg']))})
  assert seams[-1]['km']<.00001 and seams[-1]['ms']<.00001 and seams[-1]['kg']<1e-8,seams[-1]
 auditor=ROOT/'.agents/skills/spacecraft-trajectory-reconstruction/scripts/audit_trajectory.py';spec=importlib.util.spec_from_file_location('audit_trajectory',auditor);mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
 with tempfile.TemporaryDirectory() as td:
  tmp=Path(td)/'odyssey_continuous_unreleased.csv'
  with tmp.open('w',newline='',encoding='utf8') as f:
   w=csv.DictWriter(f,fmt);w.writeheader()
   for i,(_,rows) in enumerate(stages):w.writerows(rows[int(i>0):])
  audit=mod.audit_csv(tmp,376.3)
  # One internal candidate, labeled PARTIAL. CSV rows are integrated states only, no appended NAV states.
  # No permanent duplicate standard CSV; archive the canonical audit input byte-for-byte.
  dest=OUT/'MARS_ODYSSEY_continuous_partial.csv.gz'
  with tmp.open('rb') as fi,dest.open('wb') as raw,gzip.GzipFile(filename='',mode='wb',fileobj=raw,mtime=0,compresslevel=6) as fo:shutil.copyfileobj(fi,fo)
  standard_hash=digest(tmp);compressed_hash=digest(dest)
 # All sides must remain distinct from old source file, not an overwriting alias.
 old=ROOT/'hpop/outputs/trajectories/MARS_ODYSSEY_full.csv'
 assert digest(old)=='1b90721656498e17e750b7ed8787b171a9b2ab909d1c791fd899f9dbe96abf32'
 assert digest(CR)=='640c628de46d63126ee26393e07e2be124b42e413647e0decdb55e2cba49c6c8' and digest(WI)=='dcebf408cb0f167fe9d6ae7a011e3ef8e85103c324ade5862e25037559cc9d38'
 # Exactly identical fresh common-epoch comparison, using sparse before-apo training exclusions for the first two trials and after-pass exclusions for the last.
 cp=[OUT/k for k in ['post_walkin_physical_diagnostic.csv','post_walkin_energy_phase_diagnostic.csv','registered_force_diagnostic.csv']]
 datasets=[read(p) for p in cp];jd0=float(datasets[0][0]['jd_tdb']);hi=min(float(ds[-1]['jd_tdb']) for ds in datasets)
 ob=orbs(CACHE);ban=list(z['calibration_windows']);sig=json.loads((OUT/'apo_signature_screen.json').read_text())['rows']
 ban += [d['calibration_jd_interval'] for d in sig];ban += [[ob[n][1]-min(3600.,.16*(ob[n][1]-ob[n][0])*DAY)/DAY-1/DAY,ob[n][1]-min(3600.,.16*(ob[n][1]-ob[n][0])*DAY)/DAY+1/DAY] for n in range(21,337)]
 # Never duplicate the earlier two holdout cadences, nor the final candidate's original holdout cadence.
 tt=np.arange(271.37,(hi-jd0)*DAY,1229.);jd=jd0+tt/DAY;mask=np.ones(len(tt),bool)
 for a,b in ban:mask&=~((jd>=a)&(jd<=b))
 for dt,off in [(1057.,317.),(1117.,415.)]:mask&=abs((tt-off+dt/2)%dt-dt/2)>2.
 jd=jd[mask];tt=tt[mask];ready_mars();truth=np.array([q(t,499) for t in jd]);cm={}
 for p,ds in zip(cp,datasets):
  j=np.array([float(r['jd_tdb']) for r in ds]);y=np.array([[float(r[k]) for k in ('x_mci_km','y_mci_km','z_mci_km','vx_kms','vy_kms','vz_kms')] for r in ds]);spn=CubicHermiteSpline((j-jd0)*DAY,y[:,:3],y[:,3:])
  cm[p.stem]=met(np.c_[spn(tt),spn(tt,1)]-truth)
 # Stronger audit: entire adjacent TWO-ORBIT blocks in which neither orbit used a NAV-derived
 # drag amplitude, a NAV-derived propulsive impulse, nor missing-accelerometer energy inference.
 logs=z['pass_logs'];eligible={r['orbit'] for r in logs if r['untrained_entire_orbit'] and r['orbit']!=327 and r['post_apo_signature'] is None}
 pairs=[(k,k+1) for k in sorted(eligible) if k%12==5 and k+1 in eligible];pick={n for a,b in pairs for n in (a,b)}
 ta=np.arange(511.373,(j[-1]-jd0)*DAY,1193.);ja=jd0+ta/DAY;idx=np.searchsorted([r['end_jd_tdb'] for r in logs],ja);mk=np.array([logs[k]['orbit'] in pick for k in idx]);tb=ta[mk];jb=ja[mk]
 for lo,hi in z['calibration_windows']:ok=(jb<lo)|(jb>hi);tb=tb[ok];jb=jb[ok]
 blind=met(np.c_[spn(tb),spn(tb,1)]-np.array([q(v,499) for v in jb]))
 test={'mission_id':'MARS_ODYSSEY','admission':'REJECT_FULL_MODEL','release_primary':False,'start_utc':stages[0][1][0]['epoch_utc'],'end_utc':stages[-1][1][-1]['epoch_utc'],'seams':seams,'strict_audit':audit,'same_unseen_epochs':{'first_utc':utc(jd[0]),'last_utc':utc(jd[-1]),'comparison':cm,'note':'Geometric Mars-centered NAV archive, independent times but same tracking solution family. No firsthand DSN validation claim.'},'earlier_primary_sha256':digest(old),'stages':[{'name':s,'count':len(rows),'first':rows[0]['epoch_utc'],'end':rows[-1]['epoch_utc']} for s,rows in stages]}
 test['full_life_accepted']=False;test['canonical_internal_partial']={'file':dest.name,'sha256_gzip':compressed_hash,'sha256_inflated_csv':standard_hash,'not_the_public_primary':True}
 test['actual_last_atmospheric_pass_if_reached']=extra
 failed=[r for r in logs if not r['gate_pass']]
 if extra is not None and not extra['historical_gate_pass']:failed.append(extra)
 test['near_periapsis_admission']={'inspected_orbits':len(logs)+int(extra is not None),'passed_both':len(logs)+int(extra is not None)-len(failed),'first_failure':None if not failed else {'orbit':failed[0]['orbit'],'actual_event_utc':utc(ob[failed[0]['orbit']][0]),'height_error_km':failed[0]['height_error_km'],'time_error_s':failed[0]['time_error_s']},'has_any_failed_index':bool(failed),'interpretation':'retrospective event recovery, not a truly blind operational forecast'}
 test['two_whole_orbit_no_NAV_force_fit']={'pairs':pairs,'statistics':blind,'measurement':'New epochs; in each pair neither orbit consumed NAV for maneuver or drag fitting. True past history propagated across both entire held-out intervals; actual accelerometer was available. This is not raw independent DSN validation.'}
 nxt=read(REF/'postcapture/MARS_ODYSSEY_transition.csv');lastrow=stages[-1][1][-1];end=float(lastrow['jd_tdb']);j=np.array([float(r['jd_tdb']) for r in nxt]);delta=(j[0]-end)*DAY
 if j[0]<=end<=j[-1]:
  v=np.array([[float(r[k]) for k in mkeys] for r in nxt]);s=CubicHermiteSpline((j-j[0])*DAY,v[:,:3],v[:,3:]);t=(end-j[0])*DAY;prev=np.array([float(lastrow[k]) for k in mkeys]);d=np.r_[s(t),s(t,1)]-prev;dm=np.interp(end,j,[float(r['mass_kg']) for r in nxt])-float(lastrow['mass_kg']);test['next_stage_boundary']={'temporal_overlap_s':-delta,'comparison_utc':utc(end),'unaccepted_reset_km_ms_kg':[float(np.linalg.norm(d[:3])),float(1000*np.linalg.norm(d[3:])),float(dm)],'spliced':False}
 else:test['next_stage_boundary']={'gap_to_standalone_mapping_transition_s':delta,'standalone_start_utc':utc(j[0]),'spliced':False}
 sr=json.loads((OUT/'source_coverage.json').read_text());depart=json.loads((OUT/'departure_audit.json').read_text())
 test['required_lifecycle']={'from':'historical separated spacecraft; launch event at 2001-04-07T15:02:22Z; separation timing approximate','to':'mission end 2026-12-07; exact command/physical terminal time not established','last_reconstructed_reference_boundary_utc_from_NAIF':'2026-12-07T21:28:50.817Z'}
 test['gates']={'no_primary_from_SPK':True,'position_velocity_mass_continuous':True,'physical_audit_is_not_precision':True,'aerobraking_next_peri_prediction_km_s':[1.5,225.0],'primary_mapping_21_day_prediction_down_cross_radial_km':[20,10,10],'mapping_equator_prediction_s':6,'mapping_reconstruction_each_axis_km':1,'global_3D_RMSE_requirement':None}
 test['evidence_gaps']=[{'stage':'departure','first_geometric_reference_utc':depart['first_reference_utc'],'untracked_seconds_for_31_minute_assumption':depart['untracked_before_first_reference_s'],'operator_altitude_and_time_consistent_with_backprop':False},{'stage':'aerobraking','continuous_model_until_utc':test['end_utc'],'individual_APO_signatures_after_7':24,'all_33_commanded_thrust_events_authenticated':False,'P327_accelerometer_missing':True},{'stage':'transition','boundary':test['next_stage_boundary']},{'stage':'science_and_extended','whole_model_meets_21_day_prediction':False,'whole_lifetime_DSNRANGE_Doppler_validation':False,'independent_daily_angular_momentum_desaturation_and_mass_history_assimilated':False},{'stage':'reference_provenance','labels_checked':sr['kernel_count'],'actual_binary_reference_windows':sum(v['bound_kind']=='binary_target_window' for v in sr['sources']),'predicted_fill_in_archived_aerobraking_kernel':True}]
 for k in ('csv','file','path'):
  if k in test['strict_audit']:test['strict_audit'][k]='internal compressed CSV, verified after reconstruction'
 jwrite(OUT/'admission.json',test);print(json.dumps({k:test[k] for k in ['admission','start_utc','end_utc','seams','strict_audit','same_unseen_epochs']},ensure_ascii=False),flush=True)
if __name__=='__main__':run()
