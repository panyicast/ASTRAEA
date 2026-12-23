"""MAVEN last-contact day: no-reset local HPOP feasibility/evidence test, not a full-mission model."""
import os,json,csv,datetime as dt
import numpy as np
from maven_full_nav_fetch import R,CACHE,OUT,LSK,files
import maven_staged_orbits as s
m=s.m
def main():
 os.chdir(R);s.inputs(False);C=CACHE.relative_to(R);sp=m.spice;sp.furnsh(str(C/LSK));sp.furnsh(str(C/"de430s.bsp"))
 pen=C/files()[-2];final=C/files()[-1];sp.furnsh(str(pen));sp.furnsh(str(final))
 # Read last safe output time of the actual de-duplicated MAVEN small forces file. ET not UTC.
 p=R/"hpop/data/flight_ephem/maven/ops_archive/maven_orb_updated_nodups.sff"
 with p.open("rb") as fp:
    fp.seek(-4096,2);lines=fp.read().decode().splitlines();last=next(csv.reader([lines[-1]],skipinitialspace=True))
 assert last[1]=="R";sffstop=sp.str2et(last[4]+" TDB")-m.ORIGIN
 end=sp.wnfetd(sp.spkcov(str(final),-202),0)[1]-m.ORIGIN;start=sp.wnfetd(sp.spkcov(str(final),-202),0)[0]-m.ORIGIN
 tt=np.unique(np.r_[np.arange(sffstop,end,900.),start,end]);tr=np.stack([m.nav(t) for t in tt])
 full=[]
 for mass in (809.,1132.576):
    # Sensitivity bracket only: 809 kg launch dry mass and Nov 2014 measured 1132.576 kg.
    # Neither is certified final mass. Do not add unreported maneuvers during loss of communication.
    f=s.Dynamics();f.base.ephem.preload_helio_window(m.jd(sffstop)-1,m.jd(end)+1,.05)
    leg=s.leg(f,sffstop,end,np.r_[m.nav(sffstop),mass]);d=leg.sol(tt).T[:,:6]-tr
    dp=np.linalg.norm(d[:,:3],axis=1);dv=np.linalg.norm(d[:,3:],axis=1)*1000
    stats={k:m.metrics(dp,dv,mask) for k,mask in (("prior_to_final_kernel",(tt>sffstop)&(tt<start)),("final_reconstruction",tt>=start))}
    # Isolate the effect of the OD boundary jump: repeat from the final reconstruction's own
    # initial six-vector. This is a diagnostic ablation, not a state reset in the main trial.
    iz=tt>=start;vv=s.leg(f,start,end,np.r_[m.nav(start),mass]).sol(tt[iz]).T[:,:6]-tr[iz]
    epos=np.linalg.norm(vv[:,:3],axis=1);evel=1000*np.linalg.norm(vv[:,3:],axis=1);hm=tt[iz]>start+.01
    full.append({"diagnostic_mass_kg":mass,"metrics":stats,"endpoint_dpos_km":dp[-1],"endpoint_dvel_ms":dv[-1],"separate_final_OD_seed_control":{"holdout":m.metrics(epos,evel,hm),"endpoint_dpos_km":epos[-1],"endpoint_dvel_ms":evel[-1],"seed_utc":m.utc(start)}})
 data={"status":"Local final-window physical replay only; NO whole mission pass","start_utc":m.utc(sffstop),"end_utc":m.utc(end),"reference_switch_utc":m.utc(start),
       "continuous_physical_model":"Single initial NAV state at the last known archive SFF end; no later state substitution; 40x40 GMM2B, inherited drag/SRP and DE440s, DOP853. No final undocumented maneuver added.",
       "actual_final_small_forces_record":{"source":"https://naif.jpl.nasa.gov/pub/naif/MAVEN/misc/sff/maven_orb_updated_nodups.sff","sha256":m.sha(p),"last_accumulation_end_tdb":last[4],"end_utc":m.utc(sffstop),"kernel_minus_last_record_s":end-sffstop,"limitation":"These are firing records, not a continuous coverage promise. A quiet interval is not evidence for a thruster maneuver OR for no anomalous force."},"runs":full,"position_reconstruction_3sigma_km":3,"limits":"Final mass and last atmospheric profile not independently known in this test. The position jump at the final OD file crossover is not a physical impulse measurement; use no fitted anomaly or per-point thrust. NASA reports loss of signal, unusual rotation, and changed trajectory, not a unique force/attitude history."}
 (OUT/"terminal_dynamics_check.json").write_text(json.dumps(data,indent=2,default=lambda v:v.item())+"\n",encoding="utf-8");print(data["start_utc"],data["end_utc"],full)
if __name__=="__main__":main()

