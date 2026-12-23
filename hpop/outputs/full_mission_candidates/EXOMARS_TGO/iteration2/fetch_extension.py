from pathlib import Path
import urllib.request as u,urllib.parse as p,json
D=Path(__file__).resolve().parent/'inputs'; D.mkdir(exist_ok=True)
def get(fn,url):
 path=D/fn
 if path.exists():return
 req=u.Request(url,headers={'User-Agent':'ASTRAEA academic spacecraft archival dynamics'})
 for i in range(3):
  try:
   r=u.urlopen(req,timeout=45);b=r.read();print(fn,len(b),flush=True);path.write_bytes(b);return
  except Exception as e:print(str(e),flush=True)
 raise RuntimeError(fn)
S='https://naif.jpl.nasa.gov/pub/naif/EXOMARS2016/kernels/'
for typ,name in [('spk','em16_tgo_fpp_015_01_20160314_20170315_v01.bsp'),('ck','em16_tgo_sc_fpp_015_01_20160314_20170315_s20170201_v01.bc'),('sclk','em16_tgo_step_20170201.tsc')]:
 get(name,S+typ+'/'+name)
def hor(name,start,stop,step):
 get(name,'https://ssd.jpl.nasa.gov/api/horizons.api?'+p.urlencode(dict(format="text",COMMAND="'-143'",OBJ_DATA="NO",MAKE_EPHEM="YES",EPHEM_TYPE="VECTORS",CENTER="'500@499'",START_TIME=repr(start),STOP_TIME=repr(stop),STEP_SIZE=repr(step),REF_PLANE="FRAME",REF_SYSTEM="ICRF",VEC_CORR="NONE",OUT_UNITS="KM-S",VEC_TABLE="2",CSV_FORMAT="YES")))
hor('extension_holdout_187m.txt','2017-01-18 00:17','2017-03-15 00:00','187m')
hor('new_waiting_holdout_449m.txt','2016-10-25 01:17','2017-01-17 23:59','449m')
get('datacite_density_metadata.json','https://api.datacite.org/dois/10.25810/tktw-1f34')
