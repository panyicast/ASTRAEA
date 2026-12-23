"""Diagnose a previously unexplained MAVEN PRM pre-arc drift using a separately logged real maneuver-mode window.
The result is a controlled single, uninterrupted dynamics experiment, not a replacement public trajectory.
"""
import os,json,csv,copy
import numpy as np
import maven_staged_orbits as s
from maven_full_nav_fetch import OUT
m=s.m
def short(f,ms):
    d=json.loads((OUT/"operations_force_inputs.json").read_bytes())
    ev=d["sept26_logged_effort"]
    assert [r["start_time"][11:19] for r in ev]==["10:46:46","10:46:48","10:46:49","10:46:50","10:46:52"]
    assert sum("ACS_MODE_SEL_THR" in r["discussion"] for r in ev)==2
    t=s.sec("2014-09-26T10:46:52Z")
    r=m.profile(f,t-8,t+6,.1,ms,"NAV_correlated_DeltaV_mode_20140926")
    if not .32<r["dv"]<.40:raise ValueError("measured residual not reproduced")
    return r
def calibrate(f,ev):
    # Pass current mass for each piece, notably main MOI follows a settling subsegment.
    mm=ev["mass_start"]
    for a,b,c in ev["pieces"]:
        sub={**ev,"pieces":[(a,b,c)],"mass_start":mm}
        s.correction(f,sub);mm=s.leg(f,a,b,np.r_[m.nav(a),mm],(a,b,c[6])).y[6,-1]
    return ev
def baseline_and_fixed(extended=False):
    os.chdir(m.ROOT);s.inputs(False)
    ts,rr=m.load_reference();t0=0.;hi=s.sec("2014-10-04T18:01:02.142Z");fm=s.Dynamics()
    spec=[("MOI","2014-09-22T01:55:00Z",1650),("PLM1","2014-09-24T06:31:30Z",450),("short","",0),("PRM1","2014-09-27T21:37:00Z",1800),("PRM2","2014-10-02T21:30:00Z",1800)]
    result={};evs=[]
    for use in (False,True):
        mass=m.M0;burns=[]
        for name,t,half in spec:
            if name=="short":
                if not use:continue
                ev=short(fm,mass)
            else:ev=s.fired(fm,name,t,half,mass)
            calibrate(fm,ev);mass=ev["mass_end"];burns.append(ev)
        arcs=s.continuous(fm,t0,hi,m.ANCHOR,np.r_[m.nav(m.ANCHOR),m.M0],burns)
        def score(tt):
            tt=np.array([t for t in tt if all(not(e["start"]-2<=t<=e["end"]+2) for e in burns)])
            D=np.stack([arcs(t)[0][:6]-m.nav(t) for t in tt]);return m.metrics(np.linalg.norm(D[:,:3],axis=1),np.linalg.norm(D[:,3:],axis=1)*1000,np.ones(len(tt),bool))
        result["with_logged_window" if use else "without_logged_window"]={"arrival_week":score(ts),"prm_stage":score(np.arange(m.END+3600,hi,3600)),"moi_events":m.first_peri(arcs),"integration":"One pre-MOI state forward through every modeled maneuver without resetting. Backward to Sept18 before the initial epoch."}
        if use:evs=[s.burn_summary(e) for e in burns]
    # Independent sensitivity isolation before the PRMs: use the identical single post-event anchor
    # from the already-published PRM experiment. Reverse once across the documented pulse.
    anchor=s.sec("2014-09-27T21:15:00Z");init=np.r_[m.nav(anchor),evs[1]["mass_end"]]
    ev=short(fm,init[6]);calibrate(fm,ev);a,b,c=ev["pieces"][0]
    r=s.leg(fm,anchor,b,init);fire=s.leg(fm,b,a,r.y[:,-1],None) if False else None
    # The acceleration polynomial must retain its FORWARD epoch normalization when integrated backward.
    fb=s.leg(fm,b,a,r.y[:,-1],(a,b,c[6]));bk=s.leg(fm,a,m.END,fb.y[:,-1]);nob=s.leg(fm,anchor,m.END,init)
    hold=np.arange(m.END,a,3600);ref=np.stack([m.nav(t) for t in hold]);ss={}
    for label,model in (("omitted",nob),("included",bk)):
        D=model.sol(hold).T[:,:6]-ref;ss[label]=m.metrics(np.linalg.norm(D[:,:3],axis=1),np.linalg.norm(D[:,3:],axis=1)*1000,np.ones(len(D),bool))
    result.update({"scope":"Partial diagnostics only. ADDITIVE force pulse, no navigated state inserted in flight.","event_input":evs[2],"reverse_pre_feature_diagnostic":ss,"burns":evs})
    (OUT/"sept26_dynamics_check.json").write_text(json.dumps(result,indent=2,ensure_ascii=False,default=lambda v:v.item())+"\n",encoding="utf-8");print("sept26",ss,[(k,v["prm_stage"]) for k,v in result.items() if k.startswith("with")],flush=True)
if __name__=="__main__":baseline_and_fixed()

