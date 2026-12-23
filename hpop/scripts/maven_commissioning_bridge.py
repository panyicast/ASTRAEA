"""MAVEN only: strict no-reset commissioning extension from the PRM stage to November science."""
import argparse,json,os
from pathlib import Path
import numpy as np
import maven_staged_orbits as s
m=s.m
def main():
    ap=argparse.ArgumentParser();ap.add_argument("--out",type=Path,default=s.OUT/"COMMISSION"/"continuity_trial.json");a=ap.parse_args()
    os.chdir(m.ROOT);s.inputs(False);acc=s.atmos_fit()
    stage=s.solve_stage(s.PRE,acc);fm=stage["fm"];lo=stage["hi"];yo=stage["sim"](lo)[0];hi=s.selected(None,s.SCI)[0]
    b1=s.fired(fm,"PLM2","2014-10-05T21:12:00Z",500,yo[6]);s.correction(fm,b1)
    b2=s.fired(fm,"PLM3","2014-10-23T23:15:00Z",500,b1["mass_end"])
    sim=s.continuous(fm,lo,hi,lo,yo,[b1,b2]);tt=np.r_[np.arange(lo,hi,21600.),hi];ref=np.stack([m.nav(t) for t in tt])
    metrics,vals,pp,vv,hold=s.score(sim,tt,ref,[b1,b2],lo+1)
    obj={"scope_utc":[m.utc(lo),m.utc(hi)],"calibration":"None at the boundary; carries seven PRM ending components exactly. Only the two documented impulse windows are reconstructed from NAV; NO state resets; retained inherited atmospheric profile; no speculative momentum dumps.","cancelled":["PRM3","PLM4"],"source":"https://drewryanjones.com/assets/conf_paper_2016_no1.pdf","status":"continuity_trial_not_primary","metrics":metrics,"burns":[s.burn_summary(b) for b in [b1,b2]],"zero_state_jump_at_oct4":bool(np.array_equal(yo,sim(lo)[0])),"nov16_error_vs_nav":{"position_km":pp[-1],"velocity_ms":vv[-1],"mass_estimate_kg":vals[-1,6],"ACC_measured_mass_first_day_kg":acc["mass_kg"]},"rows":[{"utc":m.utc(t),"position_error_km":p,"velocity_error_ms":v} for t,p,v in zip(tt,pp,vv)]}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n",encoding="utf-8");print("bridge complete",obj["metrics"],obj["nov16_error_vs_nav"],flush=True)
if __name__=="__main__":main()

