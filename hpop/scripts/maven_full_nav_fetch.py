"""Fetch the fixed NASA/NAIF spacecraft reconstruction inputs for MAVEN.
Never uses mutable latest, operational prediction, or launch-vehicle states.
No external I/O unless called explicitly with --fetch.
"""
from pathlib import Path
import urllib.request as u,concurrent.futures as cf,shutil,time,os,argparse,json,re,hashlib,threading
R=Path(__file__).resolve().parents[2]; CACHE=R/"hpop/data/flight_ephem/maven/naif_rec"
OUT=R/"hpop/outputs/full_mission_candidates/MAVEN";BASE="https://naif.jpl.nasa.gov/pub/naif/MAVEN/kernels/spk/"
PDS="https://naif.jpl.nasa.gov/pub/naif/pds/data/maven-m-spice-6-v1.0/mvnsp_1000/data/spk/"
CR="trj_c_131118-140923_rec_v1.bsp";LAST="trj_orb_24945-24947_rec_v1.bsp";LSK="naif0012.tls"
def files():
    dates=["140922"]+[f"{y:02d}{m:02d}01" for y in range(15,26) for m in (1,4,7,10)]+["251206"]
    return [CR]+[f"maven_orb_rec_{a}_{b}_v1.bsp" for a,b in zip(dates,dates[1:])]+[LAST]
def source(n):return "https://naif.jpl.nasa.gov/pub/naif/generic_kernels/lsk/"+n if n==LSK else BASE+n
def fetch(n):
    p=CACHE/n
    if p.is_file() and p.stat().st_size>100:return n
    tmp=p.with_suffix(p.suffix+".partial"); urls=[source(n)]
    if n!=LSK and n!=LAST and not n.endswith(".lbl"):urls+=[PDS+n]
    for j in range(6):
        try:
            url=urls[j%len(urls)]
            with u.urlopen(u.Request(url,headers={"User-Agent":"ASTRAEA archival MAVEN research / NASA NAIF data","Accept-Encoding":"identity"}),timeout=70) as f,tmp.open("wb") as o:
                length=f.headers.get("Content-Length");shutil.copyfileobj(f,o,length=1024*1024)
            if length and tmp.stat().st_size!=int(length):raise ValueError("unexpected length")
            with tmp.open("rb") as fp:h=fp.read(1024)
            if n.endswith("bsp") and h[:7]!=b"DAF/SPK":raise ValueError("not an SPK")
            if n.endswith(".lbl") and b"<html" in h.lower():raise ValueError("not a label")
            tmp.replace(p);print(n,p.stat().st_size,flush=True);return n
        except Exception as e:
            if j==5:raise
            time.sleep(min(1.5*(j+1),6))
def main():
    a=argparse.ArgumentParser();a.add_argument("--fetch",action="store_true",required=True);a.add_argument("--workers",type=int,default=4);args=a.parse_args()
    CACHE.mkdir(parents=True,exist_ok=True)
    n=files();todo=[LSK,"de430s.bsp","mar097s.bsp",LAST,LAST+".lbl"]+[x+".lbl" for x in n if x!=LAST]+[x for x in reversed(n) if x!=LAST]
    with cf.ThreadPoolExecutor(max_workers=max(1,min(args.workers,6))) as ex:
        fs={ex.submit(fetch,x):x for x in todo};errors=[]
        for f in cf.as_completed(fs):
            try:f.result()
            except Exception as e:errors.append((fs[f],str(e)))
    if errors:raise RuntimeError(errors)
if __name__=="__main__":main()

