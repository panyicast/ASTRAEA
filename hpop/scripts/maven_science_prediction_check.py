"""Unchanged MAVEN science model, blinded extension to a full 9.5-day post-OTM coast.
Compares only to archived MAVEN SPK; never injects reference states after the burn.
"""
import csv,json,os
from pathlib import Path
import numpy as np
import maven_staged_orbits as s
from maven_staged_products import elements,catalog_peris,NAVPAPER,dump
m=s.m
def main():
    os.chdir(m.ROOT);s.inputs(False);acc=s.atmos_fit();out=s.OUT/"SCI"
    summary=json.loads((out/"summary.json").read_text(encoding="utf-8"))
    acc["rho180_kg_m3"]*=summary["effective_drag_training"]["estimated_scale"]
    q=s.solve_stage(s.SCI,acc);start=q["burns"][-1]["end"];y=q["sim"](start)[0];end=start+9.5*86400
    p=s.leg(q["fm"],start,end,y);ts=start+3600*np.arange(1,229);sim=p.sol(ts).T
    ref=np.stack([m.nav(t) for t in ts]);d=sim[:,:6]-ref;dp=np.linalg.norm(d[:,:3],axis=1);dv=1000*np.linalg.norm(d[:,3:],axis=1)
    es=np.stack([elements(a)-elements(b) for a,b in zip(sim,ref)]);es[:,3:]=(es[:,3:]+180)%360-180;budget=np.array([50.,.025,.2,.04,.3]);ms=np.max(np.abs(es),axis=0)
    expect=catalog_peris(start,end);pred=[e for e in s.orbit_events(lambda t:(p.sol(t),"coast"),start,end) if e["type"]=="peri"]
    events=[{"orbit":i,"nav_utc":m.utc(t),"peri_epoch_offset_s":min(pred,key=lambda x:abs(x["t"]-t))["t"]-t} for i,t,z in expect]
    original_end=q["hi"];fresh=ts>original_end;eligible=[e for e in events if s.sec(e["nav_utc"])>=start+1.7*86400]
    z={"stage":"MAVEN / 9.5 days after OTM1","decision":"unchanged model holdout; not flight certification","source":NAVPAPER,"reference":m.BASE+m.NAMES[-1],"start_utc":m.utc(start),"end_utc":m.utc(end),"source_state":"Model's predicted state at reconstructed OTM1 cutoff, NO reseed/no fit.","n":len(ts),"duration_days":(end-start)/86400,"other_events":"OTM2 canceled; next historical OTM Dec 6. No added ad hoc impulses. Safe-mode attitude changes and wheel unloading not resolved.","position_velocity":m.metrics(dp,dv,np.ones(len(ts),bool)),"after_previous_validation_end":m.metrics(dp,dv,fresh),"fresh_first_last_utc":[m.utc(ts[fresh][0]),m.utc(ts[-1])],"elements_labels":["a_km","ecc","inclination_deg","RAAN_deg","arg_peri_deg"],"direct_flight_prediction_budget_values":budget.tolist(),"max_absolute_differences_vs_NAV":ms.tolist(),"all_228_sampled_epochs_inside_each_budget":list((ms<=budget).tolist()),"position_within_3km":int((dp<=3).sum()),"first_peri_at_least_1p7days_after_cutoff":eligible[0],"worst_abs_peri_timing_s":max(abs(e["peri_epoch_offset_s"]) for e in events),"sampled_peri_count":len(events),"status":"3-sigma and upload clock are flight operational definitions; a single retrospective arc cannot certify 3-sigma prediction or reconstruction. Component maxima in one realization are descriptive checks, not certified dispersion."}
    dump(out/"blind_9p5d_check.json",z)
    with (out/"blind_9p5d_residuals.csv").open("w",encoding="utf-8",newline="") as f:
        w=csv.writer(f);w.writerow(["utc","position_km","velocity_ms","unseen_beyond_cached_science","a_error_km","ecc_error","incl_error_deg","node_error_deg","arg_peri_error_deg"])
        w.writerows((m.utc(t),a,b,int(c),*d) for t,a,b,c,d in zip(ts,dp,dv,fresh,es))
    print("9.5-day blind:",z["after_previous_validation_end"],z["all_228_sampled_epochs_inside_each_budget"],z["first_peri_at_least_1p7days_after_cutoff"],flush=True)
if __name__=="__main__":main()

