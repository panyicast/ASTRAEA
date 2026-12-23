"""Independent 6D coast reconstruction samples for primary and extended Odyssey mapping.
Never invent daily fuel history: mass-free gravity-only propagations; no SRP or thrust. No cross-gap interpolation.
One reconstructed JPL seed per calendar quarter, plus last pre-safe-mode and final-week observations before the predictive product.
"""
import argparse,concurrent.futures,csv,datetime as dt,hashlib,json,multiprocessing,re,time,urllib.parse,urllib.request
from pathlib import Path
import numpy as np
from build_odyssey_postcapture import ROOT,CACHE,DAY,utc_to_jd_tdb,jd_tdb_to_utc_iso,fm_new,solve,states,met,hread,jwrite
from fetch_odyssey_postcapture import horizon
def events():
 d=[dt.datetime(2002,2,20,0)]+[dt.datetime(y,m,15,0) for y in range(2002,2027) for m in (1,4,7,10) if dt.datetime(2002,2,20)<dt.datetime(y,m,15)<dt.datetime(2026,11,6)]+[dt.datetime(2026,11,5),dt.datetime(2026,12,6)]
 return [utc_to_jd_tdb(s.isoformat()+'Z') for s in d]
def fetch(cache):
 cache.mkdir(parents=True,exist_ok=True);p=cache/'mission_coverage.txt'
 if not p.exists():
  url='https://ssd.jpl.nasa.gov/api/horizons.api?'+urllib.parse.urlencode({'format':'text','COMMAND':"'-53'",'MAKE_EPHEM':'NO','OBJ_DATA':'YES'})
  p.write_bytes(urllib.request.urlopen(url,timeout=35).read())
 txt=p.read_text();assert 'm01_map_rec' in txt and 'prediction' in txt and 'm01_ext' in txt
 # Same-navigation-solution temporal holdouts: UTC seeds; elapsed seconds in TDB thereafter.
 for kind,offs in [('seed',[0]),('test',[779,2147,3913,5681,7463,9227,10783])]:
  groups=np.array([(j+off/DAY) for j in events() for off in offs])
  args=urllib.parse.parse_qs(urllib.parse.urlsplit(horizon('x','x','1 m')).query)
  for key in ['START_TIME','STOP_TIME','STEP_SIZE','TIME_TYPE']:del args[key]
  args['TLIST_TYPE']=["'JD'"]
  for k in range(0,len(groups),50):
   q=groups[k:k+50];dst=cache/f'science_{kind}_{k//50:03d}.txt'
   if dst.exists():continue
   args['TLIST']=["'"+' '.join(f'{v:.10f}' for v in q)+"'"]
   url='https://ssd.jpl.nasa.gov/api/horizons.api?'+urllib.parse.urlencode(args,doseq=True)
   for attempt in range(3):
    try:
     with urllib.request.urlopen(url,timeout=45) as f:b=f.read()
     assert b'Odyssey_merged' in b and b'$$SOE' in b,b[:600];dst.write_bytes(b);break
    except Exception:
     if attempt==2:raise
     time.sleep(1+attempt)
def init(root,degree):
 global E,F
 E,F=fm_new(root);F.cfg.use_srp=False
 if degree!=8:
  from odyssey_science_gravity import install
  install(F,CACHE,degree)
 # Modeled acceleration is strictly mass independent: radiation/drag/propulsion all off.
 F.cfg.use_mars_drag=False
def case(args):
 z,q=args;j=z[0];x=np.r_[z[1:],1.] # Solver fixed seventh bookkeeping slot; not mass data, never exported.
 stop=10800.;ss=solve(j,x,stop,[],F);b=solve(j,x,stop,[],F,'monopole')
 ts=(q[:,0]-j)*DAY;y=states(ss,ts)[:,:6];d=y-q[:,1:];d0=states(b,ts)[:,:6]-q[:,1:]
 rows=[[jd_tdb_to_utc_iso(j),jd_tdb_to_utc_iso(r[0]),f'{r[0]:.11f}',*y0.tolist()] for r,y0 in zip(q,y)]
 from odyssey_science_21day import m_rtn
 return {'start_utc':jd_tdb_to_utc_iso(j),'end_utc':jd_tdb_to_utc_iso(j+stop/DAY),'hpop':met(d),'hpop_rtn':m_rtn(d,q[:,1:]),'point_mass':met(d0)},rows
def main(cache,out,nw,degree):
 seeds=np.vstack([hread(p) for p in sorted(cache.glob('science_seed_*.txt'))]);qs=np.vstack([hread(p) for p in sorted(cache.glob('science_test_*.txt'))])
 assert len(seeds)==len(events()) and len(qs)==7*len(seeds)
 out.mkdir(exist_ok=True,parents=True)
 with concurrent.futures.ProcessPoolExecutor(max_workers=nw,initializer=init,initargs=(ROOT,degree)) as pool:cases=list(pool.map(case,[(z,qs[i*7:i*7+7]) for i,z in enumerate(seeds)],chunksize=3))
 with (out/'MARS_ODYSSEY_science_checkpoints.csv').open('w',newline='',encoding='utf8') as f:
  w=csv.writer(f);w.writerow(['independent_arc_start_utc','epoch_utc','jd_tdb','x_mci_km','y_mci_km','z_mci_km','vx_mci_kms','vy_mci_kms','vz_mci_kms'])
  for _,rows in cases:w.writerows(rows)
 a=[c[0] for c in cases]
 def agg(key,sub):return {m:float(np.mean([v[key][m]**2 for v in sub])**.5) for m in ('pos_rmse_km','vel_rmse_ms')}
 result={'scope':'Each independent 3-hour initial-value problem uses only one spacecraft seed; seven future states held out, no output in between windows. No common mass assumed over decades. 8x8 nonspherical gravity + third bodies + relativity; explicitly omit SRP, atmospheric drag, and thrust. This is not 24 years of continuous dynamics. No post-2026-Dec-06 predicted data.','mission_end_command_date':'2026-12-07','official_mission_url':'https://science.nasa.gov/blogs/mars/2026/12/08/nasas-2001-mars-odyssey-ceases-operations-perseverance-returns-to-science/','cache_source_sha256':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in [*sorted(cache.glob('science_*.txt')),cache/'mission_coverage.txt']},'arc_n':len(a),'holdout_n':len(qs),'total_modeled_hours':3*len(a),'groups':{},'arcs':a}
 for label,sub in [('all',a),('primary',[v for v in a if v['start_utc']<'2004-08']),('extended',[v for v in a if '2004-08'<=v['start_utc']<'2026-11']),('late_or_end',[v for v in a if v['start_utc']>='2026-11'])]:
  result['groups'][label]={'windows':len(sub),'holdout_n':7*len(sub),'model':agg('hpop',sub),'control':agg('point_mass',sub)}
 result['gravity_degree']=degree;result['scope']=result['scope'].replace('8x8',f'{degree}x{degree}')
 result['max_axis_residuals_km']={axis:max(v['hpop_rtn'][axis]['max_abs_km'] for v in a) for axis in ('radial','downtrack','crosstrack')}
 result['sampled_arcs_entirely_inside_1km_per_axis']=sum(max(v['hpop_rtn'][axis]['max_abs_km'] for axis in ('radial','downtrack','crosstrack'))<=1 for v in a)
 jwrite(out/'MARS_ODYSSEY_science_checkpoints_summary.json',result);print(result['groups'],result['max_axis_residuals_km'],flush=True)
if __name__=='__main__':
 multiprocessing.freeze_support();p=argparse.ArgumentParser(description=__doc__);p.add_argument('--fetch',action='store_true');p.add_argument('--cache',type=Path,default=CACHE/'science');p.add_argument('--out',type=Path,required=True);p.add_argument('--workers',type=int,default=2);p.add_argument('--degree',type=int,choices=(8,65),default=65);a=p.parse_args()
 if a.fetch:fetch(a.cache)
 main(a.cache,a.out,a.workers,a.degree)

