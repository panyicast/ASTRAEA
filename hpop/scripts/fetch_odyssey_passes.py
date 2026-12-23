"""Acquire 1 Hz spacecraft Y accelerations for all archived Odyssey atmospheric passes.
Create non-overlapping Horizons seed and validation lists (Mars 499 / geometric ICRF / TDB).
Downloads only project-relevant public NASA archive data into ignored local cache.
"""
import argparse,csv,datetime as dt,hashlib,json,sys,urllib.parse,urllib.request,re,time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from fetch_odyssey_postcapture import PDS,ROOT,CACHE,geturl,horizon
sys.path.insert(0,str(ROOT/'hpop/src'))
from lunar_hpop.time_frames import utc_to_jd_tdb
def index(cache):
 result={}
 for ln in (cache/'m01_ab.orb').read_text().splitlines()[2:]:
  c=ln.split();n=int(c[0]);peri=dt.datetime.strptime(' '.join(c[1:5]),'%Y %b %d %H:%M:%S')
  result[n]=utc_to_jd_tdb(peri.isoformat()+'Z')
 return result
def load(cache):
 ix=index(cache); dest=cache/'passes';dest.mkdir(exist_ok=True)
 ns=[n for n in range(10,337) if n!=327] # PDS guide explicitly lists 327 missing, plus any recorded gaps
 def data(n):
  band='P001_099' if n<100 else f'P{n//100*100:03d}_{n//100*100+99:03d}';name=f'ACCEL{n:03d}.TAB'
  loc=cache if (cache/name).exists() else dest
  try:return geturl((name,f'{PDS}DATA/RAW_DATA/{band}/P{n:03d}/ACCEL.TAB',loc))
  except urllib.error.HTTPError as e:
   if e.code==404:return {'name':name,'missing_http':404}
   raise
 with ThreadPoolExecutor(5) as pool: acc=list(pool.map(data,ns))
 (dest/'accelerometer_provenance.json').write_text(json.dumps(acc,indent=2)+'\n','utf8')
 for kind,off in [('seed',[-1200]),('test',[-617,-223,53,379,727,1243,1747])]:
  cells=[(n,ofs,ix[n]+ofs/86400.) for n in ns for ofs in off]
  for i in range(0,len(cells),55):
   group=cells[i:i+55];name=f'{kind}_{i//55:03d}.txt';p=dest/name
   args=urllib.parse.parse_qs(urllib.parse.urlsplit(horizon('x','x','1 m')).query)
   for key in ['START_TIME','STOP_TIME','STEP_SIZE','TIME_TYPE']:del args[key]
   args['TLIST_TYPE']=["'JD'"];args['TLIST']=["'"+' '.join(f'{x[2]:.10f}' for x in group)+"'"]
   url='https://ssd.jpl.nasa.gov/api/horizons.api?'+urllib.parse.urlencode(args,doseq=True)
   if not p.exists():
    for attempt in range(3):
     try:
      with urllib.request.urlopen(url,timeout=60) as f:b=f.read()
      assert b'$$SOE' in b and b'Odyssey_merged' in b and b'Mars (499)' in b and b'JDTDB' in b,b[:400];p.write_bytes(b);break
     except Exception:
      if attempt==2:raise
      time.sleep(2)
   print(name,flush=True)
  (dest/(kind+'_epochs.json')).write_text(json.dumps(cells),'utf8')
if __name__=='__main__':
 a=argparse.ArgumentParser(description=__doc__);a.add_argument('--cache',type=Path,default=CACHE);load(a.parse_args().cache)

