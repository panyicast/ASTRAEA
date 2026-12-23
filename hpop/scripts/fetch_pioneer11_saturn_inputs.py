"""Fetch official Pioneer 11 Saturn encounter inputs sequentially; never downloads other missions."""
from pathlib import Path
import argparse, json, urllib.parse, urllib.request, time
P=argparse.ArgumentParser();P.add_argument("directory",type=Path); args=P.parse_args(); d=args.directory;d.mkdir(parents=True,exist_ok=True)
base="https://naif.jpl.nasa.gov/pub/naif/PIONEER11/kernels/spk/"
api="https://ssd.jpl.nasa.gov/api/horizons.api?"
def fetch(name,url,check):
    p=d/name
    if p.exists() and check(p.read_bytes()):return
    err=None
    for i in range(3):
        try:
            req=urllib.request.Request(url,headers={"User-Agent":"ASTRAEA archival spacecraft replay"})
            b=urllib.request.urlopen(req,timeout=30).read()
            if not check(b):raise ValueError(name+": response content not recognized")
            p.write_bytes(b);print(name,len(b),flush=True);return
        except Exception as e:err=e; print(name, str(e),flush=True);time.sleep(2)
    raise err
def query(**fields):return api+urllib.parse.urlencode({"format":"text",**fields})
fetch("pioneer11_description.txt",query(COMMAND="'-24'",OBJ_DATA="YES",MAKE_EPHEM="NO"),lambda b:b"PN11" in b)
for n in (699,601,602,603,604,605,606,607,608):
    url=query(COMMAND=str(n),OBJ_DATA="NO",MAKE_EPHEM="YES",EPHEM_TYPE="VECTORS",CENTER="'500@6'",START_TIME="'1979-08-20 12:00'",STOP_TIME="'1979-09-05 00:00'",STEP_SIZE="'1 h'",REF_PLANE="FRAME",REF_SYSTEM="ICRF",VEC_CORR="NONE",OUT_UNITS="KM-S",VEC_TABLE="2",CSV_FORMAT="YES")
    fetch(f"saturn_system_{n}.txt",url,lambda b:b"$$EOE" in b and b"Saturn Barycenter (6)" in b)
fetch("p11_sat336.bsp",base+"p11_sat336.bsp",lambda b:b[:4]==b"DAF/" and len(b)>80000)
fetch("aareadme.txt",base+"aareadme.txt",lambda b:b"Jacobson" in b)
