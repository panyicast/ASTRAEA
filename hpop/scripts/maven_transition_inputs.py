"""MAVEN 2014 physical transition only: actual operations, mass closure, finite NAV-calibrated force."""
import json
import numpy as np
import maven_staged_orbits as st
from maven_sept26_dynamics_test import short,calibrate
from maven_full_nav_fetch import OUT
m=st.m
HIST="https://drewryanjones.com/assets/conf_paper_2016_no1.pdf"
RAW=OUT/"diagnostics/transition_p0";RAW.mkdir(exist_ok=True,parents=True)
spec=[("MOI","2014-09-22T01:55:00Z",1650),("PLM1","2014-09-24T06:31:30Z",450),("SEP26_LOGGED_MODE","2014-09-26T10:46:52Z",8),("PRM1","2014-09-27T21:37:00Z",1800),("PRM2","2014-10-02T21:30:00Z",1800),("PLM2","2014-10-05T21:12:00Z",500),("PLM3","2014-10-23T23:15:00Z",500),("OTM272","2014-11-19T01:29:00Z",900)]
def dump(p,v):p.write_text(json.dumps(v,indent=2,allow_nan=False,default=lambda a:a.tolist() if hasattr(a,"tolist") else a.item())+"\n",encoding="utf-8")
def models(f,ms):
 # Flight mass loss paired with the flight NAV delta-v. Derived effective value ONLY for MOI;
 # other burns have different thruster configurations. No flight mass state replacement.
 old=m.ISP;result=[];nomms=ms;provenance=[]
 for name,epoch,half in spec:
    isp=1230.36/(-m.G0*np.log1p(-998.2/nomms)) if name=="MOI" else old
    m.ISP=isp
    try:
        event=short(f,nomms) if name=="SEP26_LOGGED_MODE" else st.fired(f,name,epoch,half,nomms)
        if name not in ("PLM3","OTM272"):calibrate(f,event)
        for a,b,cs in event["pieces"]:
            result.append((a,b,cs[6],float(isp),name))
            nomms=st.leg(f,a,b,np.r_[m.nav(a),nomms],(a,b,cs[6])).y[6,-1]
        provenance.append({**st.burn_summary(event),"effective_Isp_s":isp,"actual_integration_end_mass_kg":nomms})
    finally:m.ISP=old
 return result,provenance
def propagate(f,t,y,events,end,retain=False):
 parts=[];old=m.ISP;y=np.array(y,copy=True)
 def part(a,b,z,th=None,tag="coast"):
    r=st.leg(f,a,b,z,th)
    if retain:parts.append((a,b,r.sol,tag))
    return r.y[:,-1]
 try:
    for a,b,c,isp,tag in events:
        if b<=t:continue
        if a>=end:break
        if t<a:y=part(t,a,y)
        m.ISP=isp
        if end<=b:y=part(a,end,y,(a,b,c),tag);t=end;break
        y=part(a,b,y,(a,b,c),tag);t=b
    if t<end:y=part(t,end,y)
 finally:m.ISP=old
 return y,parts
def sample(parts,t):
 for a,b,fn,tag in parts:
    if a-1e-5<=t<=b+1e-5:return fn(np.clip(t,a,b)),tag
 raise ValueError(t)

