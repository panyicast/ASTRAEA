from pathlib import Path
import struct,urllib.request,re,json,sys,os
import spiceypy as sp
d=Path(__file__).resolve().parent
base="https://naif.jpl.nasa.gov/pub/naif/EXOMARS2016/kernels/"
c="em16_tgo_step_20261201.tsc";(d/c).write_bytes(urllib.request.urlopen(base+"sclk/"+c,timeout=25).read());os.chdir(d);sp.furnsh("naif0012.tls");sp.furnsh(c)
name="em16_tgo_sc_ssm_20260101_20261220_s20261201_v01.bc";u=base+"ck/"+name
def rr(a,b):
 res=urllib.request.urlopen(urllib.request.Request(u,headers={"Range":f"bytes={a}-{b}"}),timeout=35);assert res.status==206;return res.read()
head=rr(0,8191);fmt="<" if head[88:96].startswith(b"LTL") else ">"; last=struct.unpack_from(fmt+"i",head,80)[0];r=rr((last-1)*1024,last*1024-1);n=round(struct.unpack_from(fmt+"3d",r)[2]);sub=[struct.unpack_from(fmt+"2d6i",r,24+40*j) for j in range(n)];lastseg=max((q for q in sub if q[2]==-143000),key=lambda x:x[1]);beg,end=(sp.et2utc(sp.sct2e(-143,x),"ISOC",3) for x in lastseg[:2])
record={"url":u,"frame_center":lastseg[2],"type":lastseg[4],"clock":c,"last_segment_utc_start":beg,"last_segment_utc_stop":end,"evidence":"CSPICE SCLK conversion of actual final measured CK segment descriptor. Attitude telemetry proves operations as of this time, not orbit determination, not mission end. Range reads; bulk mission attitudes not downloaded.","last_summary_record":last,"descriptor":list(lastseg)}
(d/"operations_asof.json").write_text(json.dumps(record,indent=2)+"\n");print(beg,end)
