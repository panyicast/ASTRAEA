"""Audit actual MAVEN spacecraft reconstructed navigation only. This emits metadata, NOT a trajectory."""
import os,csv,json,re,hashlib,collections
import numpy as np, spiceypy as sp
from maven_full_nav_fetch import R,CACHE,OUT,LSK,files,source
def h(p):
    a=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(4*1024*1024),b""):a.update(b)
    return a.hexdigest()
def store(p,z):p.write_text(json.dumps(z,indent=2,ensure_ascii=False,allow_nan=False)+"\n",encoding="utf-8")
def main():
    os.chdir(R);OUT.mkdir(parents=True,exist_ok=True);C=CACHE.relative_to(R);sp.furnsh(str(C/LSK))
    for n in ("de430s.bsp","mar097s.bsp"):sp.furnsh(str(C/n))
    u=lambda t:sp.et2utc(t,"ISOC",6)+"Z"
    allcov=sp.utils.support_types.SPICEDOUBLE_CELL(20000);ownership={};edges=set();src=[]
    for n in files():
        f=C/n;sp.furnsh(str(f));hh=sp.dafopr(str(f));w=sp.spkcov(str(f),-202);allcov=sp.wnunid(w,allcov);ownership[hh]=n
        sp.dafbfs(hh);seen=collections.Counter()
        while sp.daffna():
            d,i=sp.dafus(sp.dafgs(),2,6)
            if i[0]==-202:edges.update(map(float,d));seen[tuple(map(int,i[1:4]))]+=1
        src.append({"file":n,"url":source(n),"sha256":h(f),"bytes":f.stat().st_size,"label_url":source(n+".lbl"),"label_sha256":h(C/(n+".lbl")),
                    "intervals_et_s":[list(sp.wnfetd(w,i)) for i in range(sp.wncard(w))],"intervals_utc":[[u(a),u(b)] for a,b in (sp.wnfetd(w,i) for i in range(sp.wncard(w)))],
                    "center_frame_type_count":[[*k,v] for k,v in seen.items()]})
        sp.dafcls(hh)
    cov=[sp.wnfetd(allcov,i) for i in range(sp.wncard(allcov))];sw=[];delta=1e-4
    for t in sorted(edges):
        if not any(a+delta<t<b-delta for a,b in cov):continue
        l=sp.spksfs(-202,t-delta,128);r=sp.spksfs(-202,t+delta,128)
        if l[0]==r[0] and np.array_equal(l[1],r[1]):continue
        def bary(z):
            fr,x,ctr=sp.spkpvn(z[0],z[1],t)
            if fr!=1:raise ValueError(fr)
            if ctr:x=x+sp.spkgeo(int(ctr),t,"J2000",0)[0]
            return x
        d=bary(r)-bary(l);fl=ownership[l[0]];fi=ownership[r[0]]
        sw.append([u(t),t,fl,fi,float(np.linalg.norm(d[:3])),float(np.linalg.norm(d[3:])*1000)])
    with (OUT/"reference_switches.csv").open("w",encoding="utf-8",newline="") as fp:
        w=csv.writer(fp);w.writerow(["utc","et_tdb_s_j2000","left_source","right_source","archival_position_jump_km","archival_velocity_jump_m_s"]);w.writerows(sw)
    def nums(rows):return {"count":len(rows),"max_position_km":max(x[4] for x in rows),"median_position_km":float(np.median([x[4] for x in rows])),"max_velocity_ms":max(x[5] for x in rows),"largest_position_event_utc":max(rows,key=lambda r:r[4])[0]}
    cuts=[x for x in sw if x[2]!=x[3]]; gaps=[{"start_utc":u(b),"end_utc":u(c),"seconds":c-b} for (_,b),(c,_) in zip(cov,cov[1:])]
    z={"mission":"MAVEN","role":"REFERENCE ONLY, not a trajectory delivery or accepted dynamical model","naif_spacecraft":-202,"ordered_kernel_count":len(src),"coverage_union_utc":[[u(a),u(b)] for a,b in cov],"gaps":gaps,"confirmed_separation_utc":"2013-11-18T19:20:45Z","official_last_contact_date":"2025-12-06","mission_declared_ended":"2026-06-03","terminal_note":"The exact SPK end is an OD cutoff; it is not evidence for the exact last telemetry second. Do not use Earth receive times for spacecraft event times. No trajectory beyond confirmed spacecraft tracking claimed.","source_switches":nums(cuts),"all_OD_boundaries":nums(sw),"nonzero_boundary_note":"Each OD solution is individually continuous; steps between separately estimated solutions are real characteristics of the archive, NOT automatic evidence of physical impulses.","sources":src,"light_time_aberration":"NONE, J2000 geometric state for same epoch","support_kernels":[{"name":n,"sha256":h(C/n),"url":source(n)} for n in ("de430s.bsp","mar097s.bsp",LSK)],"excluded":["maven_orb.bsp (operational/mutable)","unversioned/symlink duplicates","trj_orb_24945-24946_26709_v2stoch4min-0451_v1.bsp (contains prediction into 2026)","trj_orb_251206-760101_dsf2.0-alt11_260430.bsp (post-contact long-term prediction)","launch stack before documented spacecraft separation"],"history_sources":["https://drewryanjones.com/assets/conf_paper_2016_no1.pdf","https://www.nasa.gov/news-release/nasa-says-farewell-to-maven-mars-mission-hosts-media-call-today/","https://naif.jpl.nasa.gov/pub/naif/MAVEN/kernels/spk/"]}
    store(OUT/"reference_coverage.json",z);print("nav reference:",z["coverage_union_utc"],len(gaps),z["all_OD_boundaries"],z["source_switches"],flush=True);sp.kclear()
def PathName(s):return s.replace("\\","/").split("/")[-1]
if __name__=="__main__":main()

