"""Evidence-constrained residual impulses for documented CIVILIAN MAVEN operations; not spacecraft propagation."""
import csv,os,json,urllib.request,shutil,hashlib
from pathlib import Path
import numpy as np
import maven_staged_orbits as st
from maven_full_nav_fetch import R,OUT
from maven_replay_extension_trial import sec
from lunar_hpop.forces import HPOPForceModel,ForceModelConfig
m=st.m
OPS=R/"hpop/data/flight_ephem/maven/ops_archive"
FILE="ops_events_2013-01-01-00-00-00_2021-11-15-00-00-00.csv"
URL="https://pds-ppi.igpp.ucla.edu/data/maven-anc/data/events/"+FILE
def read():
 p=OPS/FILE
 if p.stat().st_size!=53288544:raise RuntimeError("missing/truncated PDS operation log; expected PDS label's file_size")
 with p.open(encoding="utf-8") as f:
    z=list(csv.DictReader(f))
 if len(z)!=185321:raise RuntimeError("PDS label record count mismatch")
 return z
def main():
 os.chdir(R);m.get_inputs(False);fm=m.force();fm.ephem.preload_helio_window(m.D0-312,m.D0+16,.1)
 hel=HPOPForceModel(fm.ephem,fm.earth_grav,fm.moon_grav,fm.sc,ForceModelConfig(central_body="sun",use_srp=True,use_sun_and_planets=True,use_relativity=True),mars_gravity=fm.mars_grav)
 z=read();E=[r for r in z if '2013-11-18T19:20:45'<=r["start_time"]<'2014-09-18' and "momentum desaturation event" in r["description"]]
 pairs=[];start=None
 for r in E:
    if "event start" in r["description"]:start=r
    elif start is not None:
        a=sec(start["start_time"].replace("+00:00","Z"));b=sec(r["start_time"].replace("+00:00","Z"))
        if 0<b-a<3600:pairs.append((start,r,a,b))
        start=None
 def ndv(a,b):
    tt=np.linspace(a,b,9);vv=np.stack([m.spice.spkgeo(-202,t+m.ORIGIN,"J2000",10)[0] for t in tt]);acc=np.stack([hel.acceleration(m.jd(t),y[:3],y[3:],2454.) for t,y in zip(tt,vv)])
    # Composite Simpson natural velocity increment over each real event interval.
    grav=(acc[0]+acc[-1]+4*acc[1:-1:2].sum(axis=0)+2*acc[2:-1:2].sum(axis=0))*(b-a)/24
    return (vv[-1,3:]-vv[0,3:]-grav)*1000.
 rows=[]
 for l,r,a,b in pairs:
    dt=b-a;sig=ndv(a-2,b+2);pre=ndv(a-dt-20,a-20);post=ndv(b+20,b+dt+20);bg=(pre+post)/2*((dt+4)/dt);v=sig-bg;n=m.norm(v)
    v2=ndv(a-5,b+5)-bg*(dt+10)/(dt+4);err=m.norm(v-v2)
    # Signal-versus-local-coast screening, NOT an acceptance or accuracy threshold.
    keep=bool(n>max(3*m.norm(pre-post),5*err,.0001) and n<.25)
    rows.append({"utc_start":m.utc(a),"utc_end":m.utc(b),"ids":[l["id"],r["id"]],"t0":a,"t1":b,"effective_net_delta_v_ms":v.tolist(),"norm_ms":n,"window_sensitivity_ms":err,"before_after_control_diff_ms":m.norm(pre-post),"resolved":keep})
 specific=[{k:r[k] for k in ("id","event_type_id","start_time","end_time","description","discussion")} for r in z if r["start_time"].startswith("2014-09-26T10:46:")]
 d={"source":URL,"source_sha256":m.sha(OPS/FILE),"science_role":"Operations timestamps and mode flags (not thrust telemetry), corroborated by local spacecraft OD velocity changes; matched-duration surrounding coasts control numerical bias. Only documented events. No continuous force inferred from reference coast samples.","paired_cruise_dump_count":len(rows),"resolved_cruise_dump_count":sum(r["resolved"] for r in rows),"cruise_events":rows,"sept26_logged_effort":specific,"sept26_warning":"Two DeltaV mode selections and cutoff flags; a localized 0.3594 m/s NAV feature coincides. Does not prove independent nozzle-by-nozzle telemetry."}
 OUT.mkdir(exist_ok=True,parents=True);(OUT/"operations_force_inputs.json").write_text(json.dumps(d,indent=2,ensure_ascii=False)+"\n",encoding="utf-8");print(len(rows),d["resolved_cruise_dump_count"],'resolved sum norms m/s',sum(x["norm_ms"] for x in rows if x["resolved"]))
if __name__=="__main__":main()

