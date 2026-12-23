"""Cache an independent query for the *same* JPL orbit solution, for withheld temporal validation, not fitting."""
import argparse,urllib.parse,urllib.request,json,hashlib
from pathlib import Path
a=argparse.ArgumentParser();a.add_argument("--out",type=Path,required=True);args=a.parse_args()
for name,start,stop in [('moi','2001-10-24 01:40','2001-10-24 03:30'),('peri2','2001-10-24 20:20','2001-10-24 22:00')]:
 opts=dict(COMMAND="'-53'",CENTER="'500@499'",EPHEM_TYPE="'VECTORS'",START_TIME="'"+start+"'",STOP_TIME="'"+stop+"'",STEP_SIZE="'1 m'",TIME_TYPE="'TDB'",REF_PLANE="'FRAME'",REF_SYSTEM="'ICRF'",OUT_UNITS="'KM-S'",VEC_TABLE="'2'",VEC_CORR="'NONE'",CSV_FORMAT="'YES'",MAKE_EPHEM="'YES'",OBJ_DATA="'NO'")
 url="https://ssd.jpl.nasa.gov/api/horizons.api?"+urllib.parse.urlencode({"format":"text",**opts})
 b=urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"ASTRAEA-scientific-archive/1.0"}),timeout=30).read()
 assert b"$$SOE" in b and b"Odyssey_merged" in b and b"Mars (499)" in b,b[:500]
 args.out.mkdir(parents=True,exist_ok=True);p=args.out/(name+"_1min.txt");p.write_bytes(b)
 (args.out/(name+"_provenance.json")).write_text(json.dumps(dict(query=url,sha256=hashlib.sha256(b).hexdigest()),indent=2),"utf8")
 print(p.name,len(b))

