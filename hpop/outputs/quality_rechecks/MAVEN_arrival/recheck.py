"""Independent, standard-library recheck of MAVEN Mars arrival. No existing residual report is read.
Run: python -B hpop/outputs/quality_rechecks/MAVEN_arrival/recheck.py --root .
Writes per-hour.csv and summary.json alongside this script unless --out specifies another directory.
"""
from __future__ import annotations
import argparse, bisect, csv, hashlib, io, json, math, statistics as st
from collections import Counter
from decimal import Decimal
from pathlib import Path

B=Decimal("2456918.5")
def sec(j): return float((Decimal(j)-B)*86400)
def read_vectors(path):
    text=path.read_text(encoding="utf-8")
    h,tail=text.split("$$SOE",1)
    kv=dict((k.strip(),v.strip()) for k,v in (s.split(":",1) for s in h.splitlines() if ":" in s))
    assert "MAVEN (spacecraft) (-202)" in kv["Target body name"] and "MAVEN_merged" in kv["Target body name"]
    assert "Mars (499)" in kv["Center body name"] and kv["Center-site name"]=="BODY CENTER"
    assert kv["Output units"]=="KM-S" and kv["Output type"]=="GEOMETRIC cartesian states"
    assert kv["Reference frame"]=="ICRF" and "JDTDB" in h and "TDB" in kv["Start time"]
    data=[(sec(r[0]),r[0].strip(),r[1].strip(),[float(v) for v in r[2:8]]) for r in csv.reader(
        io.StringIO(tail.split("$$EOE",1)[0].strip()))]
    assert all(abs(y[0]-x[0]-3600)<.001 for x,y in zip(data,data[1:]))
    return data,{k:kv[k] for k in ("API SOURCE","Target body name","Center body name","Center-site name","Start time",
                "Stop  time","Step-size","Output units","Output type","Reference frame")}

def norm(v): return math.sqrt(sum(x*x for x in v))
def sub(x,y): return [a-b for a,b in zip(x,y)]
def rms(v): return math.sqrt(st.mean(x*x for x in v))
def angle(a,b): return math.degrees(math.acos(max(-1.,min(1.,sum(x*y for x,y in zip(a,b))/norm(a)/norm(b)))))
def cross(a,b): return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def kepler_period_hours(s):
    mu=42828.375816  # km^3/s^2, project GM_MARS; diagnostic only, not a fitted/event period
    inv_a=2/norm(s[:3])-sum(x*x for x in s[3:])/mu
    return (2*math.pi/math.sqrt(mu*inv_a**3)/3600) if inv_a>0 else None
def stats(v): return {"rms":rms(v),"median":st.median(v),"max":max(v),"min":min(v)}
def hermite(a,b,h,u):
    # Cubic in position, using both endpoints' velocities; differentiate the interpolant for velocity.
    p0,p1=1-3*u*u+2*u**3,3*u*u-2*u**3
    v0,v1=u*(1-u)**2,u*u*(u-1)
    dp0,dp1=6*u*(u-1)/h,6*u*(1-u)/h
    dv0,dv1=1-4*u+3*u*u,3*u*u-2*u
    return [p0*a[k]+p1*b[k]+h*(v0*a[k+3]+v1*b[k+3]) for k in range(3)]+[
            dp0*a[k]+dp1*b[k]+dv0*a[k+3]+dv1*b[k+3] for k in range(3)]

def summary(rows):
    return {"n":len(rows), "first_tdb":rows[0]["calendar_tdb"],"last_tdb":rows[-1]["calendar_tdb"],
            "position_km":stats([r["position_km"] for r in rows]),
            "velocity_m_s":stats([r["velocity_m_s"] for r in rows]),
            "velocity_hermite_m_s":stats([r["velocity_hermite_m_s"] for r in rows]),
            "velocity_speed_only_m_s":stats([r["speed_difference_m_s"] for r in rows]),
            "bracket_seconds_median_max":[st.median(r["bracket_s"] for r in rows),max(r["bracket_s"] for r in rows)],
            "median_velocity_angle_deg":st.median(r["velocity_angle_deg"] for r in rows),
            "median_orbital_plane_angle_deg":st.median(r["plane_angle_deg"] for r in rows)}
def run(root,out):
    model=root/"hpop/outputs/trajectories/MAVEN_full.csv"
    eph=root/"hpop/data/flight_ephem/maven/horizons_mars_arr_1h.txt"
    starts=[]
    with model.open(encoding="utf-8-sig",newline="") as fp:
        rows=list(csv.DictReader(fp))
    ts=[sec(r["jd_tdb"]) for r in rows]
    assert all(x<y for x,y in zip(ts,ts[1:]))
    phases=[r["phase"] for r in rows]
    cols=[f"{a}_mci_km" for a in "xyz"]+[f"v{a}_mci_kms" for a in "xyz"]
    states=[[float(r[k]) for k in cols] for r in rows]
    ref,header=read_vectors(eph); accepted=[]; rejected=Counter()
    keys=["x","y","z","vx","vy","vz"]
    for x,j,dt,rv in ref:
        hi=bisect.bisect_left(ts,x)
        if hi<len(ts) and ts[hi]==x:
            lo=hi; w=0.; h=0.; lv=hv=states[hi]
        else:
            if hi==0 or hi==len(ts): rejected["outside"]+=1; continue
            lo=hi-1; h=ts[hi]-ts[lo]
            if phases[lo]!=phases[hi]: rejected["phase_boundary"]+=1;continue
            if h>86400: rejected["long_gap"]+=1;continue
            w=(x-ts[lo])/h
            lv=[a+w*(b-a) for a,b in zip(states[lo],states[hi])]
            hv=hermite(states[lo],states[hi],h,w)
        row={"calendar_tdb":dt,"jd_tdb":j,"phase":phases[lo],"bracket_s":h,
             "nearest_epoch_s":min(abs(x-ts[lo]),abs(ts[hi]-x)),
             "model_left_utc":rows[lo]["epoch_utc"],"model_right_utc":rows[hi]["epoch_utc"],
             "ref_radius_km":norm(rv[:3]),"model_radius_km":norm(lv[:3]),
             "ref_osculating_period_h":kepler_period_hours(rv),"model_osculating_period_h":kepler_period_hours(lv),
             "position_km":norm(sub(lv[:3],rv[:3])), "velocity_m_s":1000*norm(sub(lv[3:],rv[3:])),
             "velocity_hermite_m_s":1000*norm(sub(hv[3:],rv[3:])),
             "velocity_linear_vs_hermite_m_s":1000*norm(sub(lv[3:],hv[3:])),
             "speed_difference_m_s":1000*abs(norm(lv[3:])-norm(rv[3:])),
             "velocity_angle_deg":angle(lv[3:],rv[3:]),"plane_angle_deg":angle(cross(lv[:3],lv[3:]),cross(rv[:3],rv[3:]))}
        row.update({"ref_"+k:v for k,v in zip(keys,rv)})
        row.update({"model_"+k:v for k,v in zip(keys,lv)})
        accepted.append(row)
    for i in range(len(rows)):
        if i and phases[i-1]!=phases[i] and ts[i]>=ref[0][0] and ts[i]<=ref[-1][0]:
            starts.append({"phase":phases[i],"first_exported_utc":rows[i]["epoch_utc"]})
    groups={p:[r for r in accepted if r["phase"]==p] for p in dict.fromkeys(r["phase"] for r in accepted)}
    t0=next(i for i,r in enumerate(accepted) if r["phase"]=="mars_capture_orbit")
    t1=next(i for i,r in enumerate(accepted) if r["phase"]=="mars_transition_orbit")
    coarse={}
    for col in ("ref_radius_km","model_radius_km"):
        series=[r[col] for r in accepted]
        coarse[col]=[{"tdb":accepted[i]["calendar_tdb"],"radius_km":series[i]} for i in range(1,len(series)-1)
                     if series[i-1]>series[i]<series[i+1]]
    totals=sum(r["velocity_m_s"]**2 for r in accepted)
    def statgroup(g):
        return {**summary(g),"velocity_sse_fraction":sum(r["velocity_m_s"]**2 for r in g)/totals}
    switches=starts; near=[r for r in accepted if r["nearest_epoch_s"]<30]
    mx=max(accepted,key=lambda v:v["velocity_m_s"])
    report={"mission":"MAVEN","arc":"Mars arrival; not whole mission",
        "input_sha256":{p.relative_to(root).as_posix():sha(p) for p in (eph,model)}, "source_header":header,
        "time_alignment":"decimal JD TDB -> seconds rel. JD2456918.5; no UTC offset applied; linear interpolate Cartesian components within a single phase",
        "reference_count":len(ref),"rejected":dict(rejected),"overall":summary(accepted),
        "same_epochs_hermite_vs_linear_velocity_difference_m_s":stats([r["velocity_linear_vs_hermite_m_s"] for r in accepted]),
        "all_model_phase_starts_in_window":switches,"per_model_phase":{p:statgroup(g) for p,g in groups.items()},
        "period_reduction_and_later":statgroup(accepted[t1:]), "before_first_capture_orbit_sample":statgroup(accepted[:t0]),
        "nearest_model_sample_lt30s":summary(near) if near else None,
        "hourly_sample_local_radius_minima_not_event_solutions":coarse,
        "representative_samples":[accepted[0],accepted[t0],mx,*[r for r in accepted if r["calendar_tdb"].startswith(("A.D. 2014-Sep-23 03:", "A.D. 2014-Sep-24 20:"))],accepted[-1]],
        "limitations":["Empirical discrepancy against cached Horizons vectors, not independent measurement/threshold or pass.",
                       "Hourly reference and per-phase interpolation are not resolved maneuver epoch determinations.",
                       "The cache names a merged solution, not segment-specific measurement covariance or observed/predicted status."]}
    out.mkdir(parents=True,exist_ok=True)
    with (out/"per-hour.csv").open("w",encoding="utf-8",newline="") as fp:
        wr=csv.DictWriter(fp,fieldnames=list(accepted[0]),lineterminator="\n"); wr.writeheader();wr.writerows(accepted)
    (out/"summary.json").write_bytes((json.dumps(report,ensure_ascii=False,indent=2,allow_nan=False)+"\n").encode())
    print(json.dumps({"overall":report["overall"],"rejected":dict(rejected)},ensure_ascii=False))
if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__); ap.add_argument("--root",type=Path,required=True);ap.add_argument("--out",type=Path,default=Path(__file__).resolve().parent)
    a=ap.parse_args(); run(a.root.resolve(),a.out.resolve())
