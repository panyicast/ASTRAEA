"""Continuous five-event replay from the preceding actual model state (never the Jan NAV seed)."""
from pathlib import Path
import sys,gzip
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE.parent))
from audit_dynamics import *
from build_odyssey_postcapture import export,hread,eval_csv,mkeys
from odyssey_science_21day import m_rtn
from types import SimpleNamespace
def last(p):
 with (gzip.open(p,'rt',newline='') if p.suffix=='.gz' else p.open(newline='')) as f:
  for r in csv.DictReader(f):pass
 keys=mkeys if 'vx_mci_kms' in r else ['x_mci_km','y_mci_km','z_mci_km','vx_kms','vy_kms','vz_kms']
 return float(r['jd_tdb']),np.array([float(r[k]) for k in [*keys,'mass_kg']])
def run(seed,out):
 out.mkdir(exist_ok=True,parents=True);start,x=last(seed);x0=x.copy();assert abs(start-utc_to_jd_tdb('2002-01-11T07:55:00Z'))<.001
 ep,fm=fm_new(ROOT);gi=install(fm,degree=65);load('m01_ab_v2.bsp');sp.furnsh(str(next((DATA/'flight_ephem').rglob('mar097s.bsp')).relative_to(ROOT)))
 hist=json.loads((REF/'postcapture/MARS_ODYSSEY_transition_summary.json').read_text())['force_records'];tot=[];now=0;logs=[];cal=[c['calibration_jd_interval'] for c in hist]
 def add(ss,t0):tot.extend([(a+t0,b+t0,k,s,t0) for a,b,k,s in ss])
 for i,c in enumerate(hist):
  a=(utc_to_jd_tdb(c['start_model_utc'])-start)*DAY;d=c['modeled_effective_duration_s'];dv=np.array(c['inertial_dv_ms']);m=np.linalg.norm(dv);b=a+d
  co=solve(start+now/DAY,x,a-now,[],fm);add(co,now);xp=co[-1][3].y[:,-1]
  # Only one scalar from the first 10–18h after the event, not the rest of a multi-day coast;
  # no calibration after 31 January, allowing contiguous independent forecast blocks.
  end=b+[10,10,14,10,18][i]*3600.;ref=q(start+end/DAY,499);u=ref[3:]/np.linalg.norm(ref[3:]);cal.append([start+(end-1)/DAY,start+(end+1)/DAY])
  def shoot(delta):
   ss=solve(start+a/DAY,xp,end-a,[(0.,d,'burn',(dv*(1+delta/m),d))],fm);return np.dot(ss[-1][3].y[:3,-1]-ref[:3],u),ss
  err,s0=shoot(0);probe=.025;der=(shoot(probe)[0]-err)/probe;cap=.20 if i<3 else .065;corr=float(np.clip(-err/der,-cap,cap)) if abs(der)>.001 else 0.
  after,ss=shoot(corr);add(ss,a);x=ss[-1][3].y[:,-1];now=end
  logs.append({'burn':c['burn'],'start_utc':c['start_model_utc'],'duration_s':d,'local_NAV_effective_DV_ms':m,'single_physical_impulse_correction_ms':corr,'sensitivity_interval_not_telemetry_ms':cap,'model_DV_ms':m+corr,'modeled_inertial_dv_ms':(dv*(1+corr/m)).tolist(),'training_utc':utc(start+end/DAY),'single_alongtrack_before_after_km':[err,after],'mass_end_kg':float(x[6])});print(c['burn'],err,after,corr,flush=True)
 stop=(utc_to_jd_tdb('2002-02-19T17:14:32Z')-start)*DAY;co=solve(start+now/DAY,x,stop-now,[],fm);add(co,now)
 seg=[(a,b,k,SimpleNamespace(sol=lambda t,s=s,off=off:s.sol(t-off))) for a,b,k,s,off in tot];p=out/'transition.csv';export(seg,start,p,ep);hs=digest(p)
 old=REF/'postcapture/MARS_ODYSSEY_transition.csv';qq=hread(CACHE/'transition_test.txt');qq=qq[(qq[:,0]>start)&(qq[:,0]<=start+stop/DAY)]
 for a,b in cal:qq=qq[(qq[:,0]<a)|(qq[:,0]>b)]
 dx=eval_csv(p,qq);prev=eval_csv(old,qq);late=qq[:,0]>=utc_to_jd_tdb('2002-02-01T00:00:00Z')
 checks=[]
 for c in hist:
  t=(utc_to_jd_tdb(c['start_model_utc'])-start)*DAY+c['modeled_effective_duration_s']+60;js=start+(t+np.arange(0,7450,30))/DAY
  deg=[];al=[];n=0
  from lunar_hpop.time_frames import mars_rotation_matrix
  for j in js:
   tt=(j-start)*DAY
   while n<len(tot)-1 and tot[n][1]<tt:n+=1
   a,b,k,s,of=tot[n];y=s.sol(tt-of);al.append(alt(j,y));C=mars_rotation_matrix(j);h=np.cross(C@y[:3],C@y[3:6]);deg.append(float(np.degrees(np.arccos(h[2]/np.linalg.norm(h)))))
  checks.append({'burn':c['burn'],'first_orbit_alt_minmax_km':[min(al),max(al)],'mars_equator_inclination_deg':np.median(deg)})
 doc={'seed':str(seed.relative_to(ROOT)),'upstream_sha256':digest(seed),'start_utc':utc(start),'end_utc':utc(start+stop/DAY),'hash':hs,'mass_kg':[x0[6],tot[-1][3].y[6,-1]],'start_join_km_ms_kg':[0,0,0],'force_model':gi,'history':logs,'post_event_geometry':checks,'calibration_intervals':cal,'same_holdout':{'old_independently_seeded':met(prev),'continuous':met(dx)},'entire_final_coast_01to19Feb_without_fit':met(dx[late]),'end_state_mci':tot[-1][3].y[:,-1].tolist(),'complete':False}
 jwrite(out/'results.json',doc);print(doc['same_holdout'],doc['entire_final_coast_01to19Feb_without_fit'],flush=True)
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--seed',type=Path,default=OUT/'MARS_ODYSSEY_continuous_partial.csv.gz');ap.add_argument('--out',type=Path,default=HERE/'transition_baseline');args=ap.parse_args();run(args.seed.resolve(),args.out.resolve())
