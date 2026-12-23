"""Post-freeze temporal check on a second official Horizons request, never used by the fitter.
Fetch once with --fetch to populate the ignored NASA/JPL cache. No primary files are written.
"""
import argparse,csv,hashlib,json,urllib.parse,urllib.request
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicHermiteSpline
a=argparse.ArgumentParser(description=__doc__);a.add_argument('--root',type=Path,default=Path(__file__).resolve().parents[2]);a.add_argument('--out',type=Path,required=True);a.add_argument('--cache',type=Path,required=True);a.add_argument('--fetch',action='store_true');v=a.parse_args()
base=v.root/'hpop/outputs/trajectories/MARS_ODYSSEY_full.csv';new=v.out/'MARS_ODYSSEY_reference_conditioned.csv'
def parsed_csv(file):
 with file.open(newline='',encoding='utf8') as f:return list(csv.DictReader(f))
models=[parsed_csv(f) for f in (base,new)]
def calc(rows,frame,q):
 j=np.array([float(r['jd_tdb']) for r in rows]);y=np.array([[float(r[c+'_'+frame+'_km']) for c in 'xyz']+[float(r['v'+c+'_'+frame+'_kms']) for c in 'xyz'] for r in rows]);t=(q[:,0]-j[0])*86400;sp=CubicHermiteSpline((j-j[0])*86400,y[:,:3],y[:,3:])
 d=np.c_[sp(t),sp(t,1)]-q[:,1:];x=np.linalg.norm(d[:,:3],axis=1);w=1000*np.linalg.norm(d[:,3:],axis=1)
 return {"n":len(x),"position_rmse_km":float(np.mean(x*x)**.5),"position_median_km":float(np.median(x)),"position_max_km":float(x.max()),"velocity_rmse_ms":float(np.mean(w*w)**.5),"velocity_median_ms":float(np.median(w)),"velocity_max_ms":float(w.max())}
result={'note':'Inputs requested after the solution was frozen. Unseen temporal samples, same JPL orbit product, not an independent tracking source. Same Hermite interpolation for both CSVs. Arrival epochs inside the two previously examined minute-reference windows are excluded.',
  'frozen_sha256':hashlib.sha256(new.read_bytes()).hexdigest(),'source_sha256':hashlib.sha256(base.read_bytes()).hexdigest(),'arcs':{}}
for label,frame,cid,start,stop,step in [('cruise','helio','10','2001-04-08 06:00','2001-10-23 18:00','12 h'),('arrival','mci','499','2001-10-21 00:30','2001-10-25 23:30','1 h')]:
 p=v.cache/('frozen_'+label+'_shifted.txt')
 opts=dict(COMMAND="'-53'",CENTER="'500@"+cid+"'",EPHEM_TYPE="'VECTORS'",START_TIME="'"+start+"'",STOP_TIME="'"+stop+"'",STEP_SIZE="'"+step+"'",TIME_TYPE="'TDB'",REF_PLANE="'FRAME'",REF_SYSTEM="'ICRF'",OUT_UNITS="'KM-S'",VEC_TABLE="'2'",VEC_CORR="'NONE'",CSV_FORMAT="'YES'",MAKE_EPHEM="'YES'",OBJ_DATA="'NO'")
 url="https://ssd.jpl.nasa.gov/api/horizons.api?"+urllib.parse.urlencode({'format':'text',**opts})
 if v.fetch:
  if p.exists():raise RuntimeError('Use existing cached test set; remove manually only if intentionally starting a different comparison.')
  b=urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'ASTRAEA-archive-validation/1.0'}),timeout=35).read();assert b'$$SOE' in b
  v.cache.mkdir(parents=True,exist_ok=True);p.write_bytes(b)
 text=p.read_text();h,z=text.split('$$SOE');assert all(x in h for x in ('Mars Odyssey (spacecraft) (-53)','Odyssey_merged','('+cid+')','ICRF','GEOMETRIC','KM-S','JDTDB'))
 q=np.array([[float(c[0]),*map(float,c[2:8])] for c in csv.reader(z.split('$$EOE')[0].strip().splitlines())]);n0=len(q)
 if label=='arrival':
  # The closed windows are 01:40–03:30 and 20:20–22:00 TDB on Oct 24.
  k=q[:,0]-2452206.5;q=q[~(((k>=100/1440)&(k<=211/1440))|((k>=1220/1440)&(k<=1321/1440)))]
 keep=[]
 for f in models:
  m=np.array([float(r['jd_tdb']) for r in f]);hi=np.searchsorted(m,q[:,0]);exact=(m[np.minimum(hi,len(m)-1)]==q[:,0]);lo=np.maximum(hi-1,0);ph=np.array([r['phase'] for r in f]);keep.append(exact|((hi>0)&(hi<len(m))&(ph[lo]==ph[np.minimum(hi,len(m)-1)])))
 q=q[keep[0]&keep[1]]
 result['arcs'][label]={'original_n':n0,'after_exclusions':len(q),'cache_sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'query':url,'baseline':calc(models[0],frame,q),'new':calc(models[1],frame,q)}
(v.out/'MARS_ODYSSEY_frozen_validation.json').write_text(json.dumps(result,indent=2)+'\n','utf8')
print(json.dumps(result['arcs'],indent=2))

