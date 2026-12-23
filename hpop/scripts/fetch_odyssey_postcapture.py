"""Fetch NASA archival inputs for the Odyssey post-capture reconstruction (no predictions).
Read-only HTTP GET; cache is ignored by git. Horizons holdout dates/cadence declared before fitting.
"""
import argparse,concurrent.futures,datetime as dt,hashlib,json,re,time,urllib.parse,urllib.request
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
CACHE=ROOT/'hpop/data/flight_ephem/mars_odyssey/postcapture'
PDS='https://pds-atmospheres.nmsu.edu/PDS/data/odya_0001/'
NAIF='https://naif.jpl.nasa.gov/pub/naif/pds/data/ody-m-spice-6-v1.0/odsp_1000/'
GRIDS={
'science_prior':('2002-02-12 17:16','2002-02-19 17:16','6 h'),
'science_blind_init':('2002-03-21 01:00','2002-03-21 01:01','1 m'),
'science_blind_prior':('2002-03-14 01:00','2002-03-21 01:00','6 h'),
'science_blind_test':('2002-03-21 01:01','2002-04-11 00:59','4 m'),
'jan15_train':('2002-01-15 00:00','2002-01-16 08:00','1 m'),
'jan17_train':('2002-01-17 21:10','2002-01-17 22:35','1 m'),
'jan28_train':('2002-01-28 00:00','2002-01-29 08:00','1 m'),
'jan30_train':('2002-01-30 19:35','2002-01-30 20:45','1 m'),
'transition_test':('2002-01-11 06:41','2002-02-19 17:15','53 m'),
'science21_test':('2002-02-19 17:17','2002-03-12 17:15','4 m'),
'walkin_late_train':('2001-11-01 00:00','2001-11-07 18:00','3 m'),
'walkin_late_test':('2001-11-01 00:07','2001-11-07 17:52','45 m'),
'walkin_train':('2001-10-26 00:00','2001-11-01 00:00','3 m'),
'walkin_test':('2001-10-26 00:07','2001-10-31 23:52','45 m'),
'p120_init':('2001-12-17 08:00','2001-12-17 08:01','1 m'),
'p120_test':('2001-12-17 08:02','2001-12-17 12:59','3 m'),
'exit_init':('2002-01-11 06:30','2002-01-11 06:31','1 m'),
'exit_burn':('2002-01-11 07:56','2002-01-11 08:34','1 m'),
'exit_test':('2002-01-11 06:33','2002-01-11 23:56','7 m'),
'mapping_init':('2002-02-19 17:16','2002-02-19 17:17','1 m'),
'mapping_test':('2002-02-19 17:23','2002-02-21 17:15','17 m')}
def horizon(start,stop,step):
 opts=dict(COMMAND="-53",CENTER="500@499",EPHEM_TYPE="VECTORS",START_TIME=start,STOP_TIME=stop,STEP_SIZE=step,TIME_TYPE="TDB",REF_PLANE="FRAME",REF_SYSTEM="ICRF",OUT_UNITS="KM-S",VEC_TABLE="2",VEC_CORR="NONE",CSV_FORMAT="YES",MAKE_EPHEM="YES",OBJ_DATA="NO")
 return 'https://ssd.jpl.nasa.gov/api/horizons.api?'+urllib.parse.urlencode({'format':'text',**{k:"'"+v+"'" for k,v in opts.items()}})
def geturl(it):
 name,url,base=it;path=base/name
 if not path.exists():
  for i in range(3):
   try:
    with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'ASTRAEA-Mars-Odyssey-science/1.0'}),timeout=45) as f: data=f.read()
    if name.endswith('.txt') and name.split('.')[0] in GRIDS:
     assert all(x in data for x in (b'$$SOE',b'Mars Odyssey (spacecraft) (-53)',b'Odyssey_merged',b'Mars (499)',b'GEOMETRIC',b'ICRF',b'JDTDB',b'KM-S')),data[:280]
    elif name.endswith('.TAB'): assert b'2001 MARS ODYSSEY' in data and b'END_OBJECT' in data
    elif name.endswith(('.orb','.nrb')): assert b'UTC' in data and len(data)>5000
    path.write_bytes(data);break
   except Exception:
    if i==2:raise
    time.sleep(1+i)
 print(name,path.stat().st_size,flush=True)
 return {'name':name,'source':url,'sha256':hashlib.sha256(path.read_bytes()).hexdigest()}
def main(cache):
 cache.mkdir(exist_ok=True,parents=True)
 data={'m01_ab.orb':NAIF+'extras/orbnum/m01_ab.orb','m01_map1_v2.nrb':NAIF+'extras/orbnum/m01_map1_v2.nrb'}
 data['SC_DATA.TAB']=PDS+'CALIB/SC_DATA.TAB'
 for n in [*range(10,21),120,336]:
  band='P001_099' if n<100 else f'P{n//100*100:03d}_{n//100*100+99:03d}'
  data[f'L2P{n:03d}.TAB']=f'{PDS}DATA/PROFILE_DATA/{band}/L2P{n:03d}.TAB'
  data[f'ACCEL{n:03d}.TAB']=f'{PDS}DATA/RAW_DATA/{band}/P{n:03d}/ACCEL.TAB'
 data.update({key+'.txt':horizon(*values) for key,values in GRIDS.items()})
 with concurrent.futures.ThreadPoolExecutor(4) as ex: files=list(ex.map(geturl,[(n,url,cache) for n,url in data.items()]))
 (cache/'provenance.json').write_text(json.dumps(files,indent=2)+'\n','utf8')
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--cache',type=Path,default=CACHE);main(p.parse_args().cache)

