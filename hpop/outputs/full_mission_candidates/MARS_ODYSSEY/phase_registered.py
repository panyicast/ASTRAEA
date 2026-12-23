"""Measured atmosphere replay on the numerically predicted pass, not a state/clock reset.
Use local flyby time registration for the forcing only. One scalar per physical pass at most.
Default runs until actual evidence exhausted or geometry leaves archive regime.
"""
import argparse,csv,json
import numpy as np
from scipy.optimize import minimize_scalar
from audit_dynamics import *
from build_odyssey_postcapture import infer_unmeasured_drag
def run(last):
 fm,gi=ready_mars();epoch,x=seedcsv(WI);o=orbs(CACHE);ep0=epoch
 sig={v['orbit']:v for v in json.loads((OUT/'apo_signature_screen.json').read_text())['rows'] if (v['same_source_segment_near_peak'] and v['effective_dv_ms']>=.09 and v['tangential_fraction']>=.97 and v['peak_bin_dv_ms']/v['effective_dv_ms']>.27)}
 now=0;allseg=[];cal=[];logs=[];terminal={};inputs={};m0=x[6]
 def eloc(e,t0):
  a,b,typ,fn=e
  return (a-t0,b-t0,typ,(lambda t:fn(t+t0)) if typ=='drag' else fn)
 def offset(ss,t0):return [(t0+a,t0+b,typ,s,t0) for a,b,typ,s in ss]
 def burn(n):
  c=sig[n];dtc=c['modeled_effective_duration_s'];tc=(utc_to_jd_tdb(c['start_model_utc'])-epoch)*DAY
  return (tc,tc+dtc,'burn',(np.array(c['inertial_dv_ms']),dtc))
 # First nominally pre-P21 state can be 10 hours away. Arrange non-fitting scale estimation between successive pre-periapsis states.
 for n in range(21,last+1):
  start=now;p=(o[n][0]-epoch)*DAY;pnext=(o[n+1][0]-epoch)*DAY
  end=pnext-min(2100.,.24*(pnext-p)) if n<336 else (utc_to_jd_tdb('2002-01-11T06:28:55.814Z')-epoch)*DAY
  if end<=p+650:terminal={'orbit':n,'reason':'end of scoped atmospheric arc before exit maneuver'};break
  if n==327:
   # Only case without telemetry: infer one dissipative work scalar, not a trajectory state.
   j=o[n][0]+np.arange(-1000,1100,100)/DAY;zz=np.array([[v,*q(v,499)] for v in j])
   ev,info=infer_unmeasured_drag(zz,o[n][0],epoch,x[6],fm);cal.append(info['calibration_jd_interval'])
  else:ev,info=rawacc(accfile(CACHE,n),epoch)
  # Coast to before the drag window, then estimate free-orbit periapsis without using any spacecraft measurement.
  # Model only the actual previous apo trim if it lies in the FIRST span (later trims are included after each pass).
  pre=[]
  if n==21 and n-1 in sig:pre=[burn(n-1)];cal.append(sig[n-1]['calibration_jd_interval'])
  cut=max(start,p-1200.);pre1=solve(epoch+start/DAY,x,cut-start,[eloc(e,start) for e in pre],fm) if cut>start else []
  xx=pre1[-1][3].y[:,-1] if pre1 else x.copy()
  probe=solve(epoch+cut/DAY,xx,p+1100-cut,[],fm)
  opt=minimize_scalar(lambda t:np.linalg.norm(states(probe,np.array([t-cut]))[0,:3]),bounds=(max(cut,p-850.),p+850.),method='bounded')
  pc=opt.x;phase=pc-p;tic=ev[0]+phase;tend=ev[1]+phase
  if tic<=cut or tend>=end or abs(phase)>550:terminal={'reason':'outside observable phase registration domain before any further force applied','orbit':n,'phase_s':float(phase)};break
  pre2=solve(epoch+cut/DAY,xx,tic-cut,[],fm);xp=pre2[-1][3].y[:,-1]
  # A geometrically consistent drag law is needed when modeled altitude departs significantly from sampled telemetry.
  # Do not extrapolate below terrain or transplant a distant atmosphere record to a different orbit.
  if abs(alt(epoch+pc/DAY,states(probe,np.array([pc-cut]))[0])-o[n][2])>8:
   terminal={'reason':'prior force-free periapsis outside measured atmosphere regime by >8 km; no extrapolation','orbit':n,'phase_s':float(phase)};break
  post=[burn(n)] if n in sig else []
  if post:cal.append(sig[n]['calibration_jd_interval'])
  bl=n%12 in (5,6) or n==327
  target=None if bl else q(epoch+end/DAY,499)
  def shoot(k):
   ee=(0.,tend-tic,'drag',lambda t:k*float(ev[3](t+ev[0])))
   ss=solve(epoch+tic/DAY,xp,end-tic,[ee,*[eloc(e,tic) for e in post if e[0]<end]],fm)
   return ss
  if bl:k=1.;ss=shoot(k)
  else:
   u=target[3:]/np.linalg.norm(target[3:]);objective=lambda ss:np.dot(ss[-1][3].y[:3,-1]-target[:3],u)
   s0=shoot(1.);v0=objective(s0);v1=objective(shoot(1.035));g=(v1-v0)/.035
   mag=info['signed_drag_integral_ms'];cap=min(.5,.12+.09/max(mag,.05));k=float(np.clip(1-v0/g,1-cap,1+cap)) if abs(g)>.001 else 1.
   ss=shoot(k);cal.append([epoch+(end-1)/DAY,epoch+(end+1)/DAY])
  def h(t):return np.linalg.norm(states(ss,np.array([t-tic]))[0,:3])
  real=minimize_scalar(h,bounds=(max(tic,pc-400.),min(end,pc+400.)),method='bounded').x
  z=states(ss,np.array([real-tic]))[0];dh=alt(epoch+real/DAY,z)-o[n][2];dt=real-p
  allseg+=offset(pre1,start)+offset(pre2,cut)+offset(ss,tic);x=ss[-1][3].y[:,-1];now=end
  logs.append(dict(orbit=n,end_jd_tdb=epoch+end/DAY,height_error_km=dh,time_error_s=dt,gate_pass=bool(abs(dh)<=1.5 and abs(dt)<=225),untrained_entire_orbit=bl,phase_shift_force_only_s=phase,drag_measurement_ms=info['signed_drag_integral_ms'],force_scale=k,mass_kg=float(x[6]),post_apo_signature=n if post else None))
  print(n,round(dh,3),round(dt,2),round(k,3),flush=True)
  if abs(dh)>8 or abs(dt)>360:terminal={'reason':'actual integrated periapsis beyond 8 km/360s telemetry applicability cut, no subsequent force replay','orbit':n};break
 if not allseg:raise ValueError('No valid forward pass')
 path=OUT/'registered_force_diagnostic.csv'
 with path.open('w',newline='') as f:
  w=csv.writer(f);w.writerow(['jd_tdb','utc','x_mci_km','y_mci_km','z_mci_km','vx_kms','vy_kms','vz_kms','mass_kg'])
  for i,(a,b,typ,s,off) in enumerate(allseg):
   for t in np.linspace(a,b,max(2,1+int(np.ceil((b-a)/(90 if typ=='coast' else 20)))))[int(i>0):]:w.writerow([f'{epoch+t/DAY:.11f}',utc(epoch+t/DAY),*s.sol(t-off)])
 sha=digest(path);val=[];idxs=[];tt=np.arange(415.,now,1117.)
 # Independent offset cadence chosen in code before running; no SPK call to these epochs before the model CSV is frozen.
 j=0
 for t in tt:
  jd=epoch+t/DAY
  if any(lo<=jd<=hi for lo,hi in cal):continue
  while j<len(allseg)-1 and t>allseg[j][1]:j+=1
  a,b,typ,s,off=allseg[j];assert a-1e-6<=t<=b+1e-6
  val.append(s.sol(t-off)[:6]-q(jd,499));idxs.append(np.searchsorted([x['end_jd_tdb'] for x in logs],jd))
 val=np.array(val);blind=[logs[i]['untrained_entire_orbit'] for i in idxs];seams=np.array([allseg[i][3].y[:,-1]-allseg[i+1][3].y[:,0] for i in range(len(allseg)-1)])
 z={'status':'internal diagnostic, never full primary','start_utc':utc(epoch),'end_utc':utc(epoch+now/DAY),'parent_walkin_sha256':digest(WI),'csv_sha256':sha,'gravity':gi,'mass_kg':[m0,float(x[6])],'max_state_seam_km_ms_kg':[float(np.max(np.linalg.norm(seams[:,:3],axis=1))),float(1000*np.max(np.linalg.norm(seams[:,3:6],axis=1))),float(max(abs(seams[:,6])))],'holdout':met(val),'calibration_windows':cal,'whole_pass_holdout':met(val[blind]) if any(blind) else None,'periapsis_gates_passed':sum(e['gate_pass'] for e in logs),'orbit_count':len(logs),'terminal':terminal,'pass_logs':logs}
 jwrite(OUT/'registered_force_audit.json',z);print('Final',z['end_utc'],z['holdout'],terminal,flush=True)
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--last',type=int,default=336);run(ap.parse_args().last)
