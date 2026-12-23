"""Package MAVEN's single rejected initial-value model and evidence, never promote to canonical.
This exporter reads integrated states and planetary frame data; it never loads a spacecraft SPK.
"""
import csv, hashlib, json, os
from pathlib import Path
import numpy as np
import maven_arrival_replay as m
from maven_replay_extension_trial import cache_input,sec
from maven_full_nav_fetch import OUT
def read(n):return json.loads((OUT/n).read_bytes())
def sh(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(n,x):(OUT/n).write_text(json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False)+"\n",encoding="utf-8")
def main():
 os.chdir(m.ROOT)
 a=read("continuous_operational_trial.json");b=read("continuous_critical_trial.json");nav=read("reference_coverage.json");term=read("terminal_dynamics_check.json")
 native=OUT/"diagnostics/continuous_operational_trial_samples.csv";other=OUT/"diagnostics/continuous_critical_trial_samples.csv"
 # The last attempted release update was rejected; do not mix or choose "best" points.
 if sh(native)!=sh(other) or a["metrics"]!=b["metrics"]:raise ValueError("Different physical trials: explicit scientific review required; no automatic promotion.")
 sp=m.spice;sp.kclear()
 for path in [m.CACHE/"naif0012.tls",m.CACHE/"mar097s.bsp",Path("hpop/data/ephemeris/de440s.bsp")]:sp.furnsh(str(path))
 ep=m.DE440Ephemeris("hpop/data/ephemeris/de440s.bsp");ep.preload_helio_window(m.D0-312,m.D0+74,.1)
 mars=lambda t:np.r_[*ep.mars_heliocentric_state(m.jd(t))]
 utc=lambda t:sp.et2utc(float(t+m.ORIGIN),"ISOC",6)+"Z"
 q=mars(0)-sp.spkgeo(499,m.ORIGIN,"J2000",10)[0];offset=sp.spkgeo(499,m.ORIGIN,"J2000",4)[0]
 xs=[];ms=[]
 csvpath=OUT/"model_candidate.csv"
 with native.open(encoding="utf-8",newline="") as fi,csvpath.open("w",encoding="utf-8",newline="") as fo:
    rd=csv.DictReader(fi);w=csv.writer(fo);w.writerow(["utc","et_tdb_seconds_since_j2000","origin_naif_id","frame","phase","x_km","y_km","z_km","vx_km_s","vy_km_s","vz_km_s","mass_kg"])
    for row in rd:
        t=float(row["et_seconds_from_2014sep18_tdb"]);c=int(row["center"]);v=np.array([float(row[k]) for k in ("x_km","y_km","z_km","vx_kms","vy_kms","vz_kms")])
        if c==499:v+=mars(t)  # Same moving origin actually subtracted at model transition.
        elif c!=10:raise ValueError("unknown input center")
        mass=float(row["mass_kg"]);xs.append(t);ms.append(mass);w.writerow([utc(t),format(m.ORIGIN+t,".9f"),10,"J2000",row["dynamics_phase"],*[format(x,".16g") for x in v],format(mass,".15g")])
 if np.min(np.diff(xs))<=0 or np.max(np.diff(ms))>1e-6 or not np.isfinite(ms).all():raise AssertionError("Model sample chronology or mass failed.")
 sf=lambda d:sec(d+"Z");moi=a["capture_events"];out=nav["coverage_union_utc"][0][1];L=[]
 def row(stage,start,end,decision,reason,metric=None):
    x=a["metrics"].get(metric,{});L.append(dict(stage=stage,start_utc=start,end_utc=end,decision=decision,n=x.get("n"),position_rmse_km=x.get("position_rmse_km"),velocity_rmse_ms=x.get("velocity_rmse_ms"),reason=reason))
 row("launch stack","2013-11-18T18:28:00Z",nav["confirmed_separation_utc"],"outside independent-spacecraft scope","Launch vehicle ascent is not the independently flying MAVEN state.")
 for file,key,name,why in [("horizons_earth_dep_1h.txt","earth","Earth-departure validation","Earth-centred geometric validation; timeframe overlaps heliocentric cruise test."),("horizons_helio_cruise_12h.txt","sun","heliocentric cruise validation","Off-training time comparisons against cached Horizons spacecraft states, not independent tracking or flight covariance.")]:
    times=cache_input(m.REF.parent/file)[0];tt=[t for t in times if xs[0]<t<0];row(name,utc(tt[0]),utc(tt[-1]),"evaluated, not certified",why,key+"_fitted_continuous")
 for key,start,end,cad,reason in [("arrival_week",0,m.END,3600,"Negative orbital energy and broad first-periapsis target boxes reached, but post-capture vector residual is too large to certify the arc."),("period_reduction",m.END+3600,sf("2014-10-04T18:01:02"),3600,"Historical finite burn windows, no state reset; timing and geometry diverge."),("commissioning",sf("2014-10-04T18:01:02"),sf("2014-11-15T23:58:52"),21600,"Historical orbit lowering is modeled but actual orbital phasing is not reproduced."),("science",sf("2014-11-18T00:12:00"),xs[-1],3600,"Early near-science orbit not accurately reproduced. Not a successful reconstruction, prediction, or dispersion test.")]:
    tt=np.arange(start,end+.0001,cad);row(key,utc(tt[0]),utc(tt[-1]),"evaluated; full-life acceptance failed",reason,key)
 row("remaining science, deep-dips, 2019 aerobraking, relay",utc(xs[-1]),term["start_utc"],"not propagated from release","Large mismatch already in early science. Time-resolved attitude, projected area, accelerometry/density, remaining mass and executed impulses must be modeled and tested through all regimes.")
 row("last 1.4979 days",term["start_utc"],out,"separate local test only; not spliced","No later reconstructed SFF firing record found. With a local OD seed the model still misses the end by >156 km. Cause and terminal force history not identifiable from endpoint states alone.")
 row("after tracked reference",out,nav["mission_declared_ended"],"excluded; no recovered trajectory","Last contact day is known but the exact OD cutoff is not a telemetry timestamp. End-of-mission announcement is not an orbit endpoint.")
 with (OUT/"stages_and_gaps.csv").open("w",encoding="utf-8",newline="") as fp:w=csv.DictWriter(fp,fieldnames=L[0].keys());w.writeheader();w.writerows(L)
 rec={"mission":"NASA MAVEN (-202)","full_life_accepted":False,"accepted_canonical_dataset":None,"candidate_status":"rejected_for_full_life; internal research only; not a new main track","candidate_file":csvpath.name,"candidate_sha256":sh(csvpath),"candidate_type":"single forward physical initial-value integration, not spacecraft ephemeris resampling","rows":len(xs),"model_range_utc":[utc(xs[0]),utc(xs[-1])],"model_days":(xs[-1]-xs[0])/86400,"required_independent_spacecraft_range_utc":[nav["confirmed_separation_utc"],out],"launch_utc":"2013-11-18T18:28Z","last_contact_date":nav["official_last_contact_date"],"unmodeled_days_before_final_reconstructed_state":(sp.str2et(out.rstrip("Z"))-m.ORIGIN-xs[-1])/86400,"reference_type":"Only reconstructed spacecraft kernels; no extrapolation. Same-family time holdout is not independent radio tracking.","reference_coverage":"reference_coverage.json","forces_records":"operations_source_manifest.json","stage_results_and_gaps":L,"fit_and_ablation":"continuous_operational_trial.json","final_sensitivity_trial":"continuous_critical_trial.json","sensitivity":{"new_sparse_position_epoch":b["one_sparse_position_training_utc"],"attempted_updates":b["fit_trace"],"retained_identical_native_data_sha256":sh(native),"interpretation":"Initialization from previous fit. Worsening trial step rejected; not a second solution."},"candidate_frame":{"axes":"geometric J2000; constant Sun origin 10","time":"ET/TDB seconds since J2000; UTC converted with NAIF0012","units":"km, km/s, kg","origin_transform":"Reuses original model DE440s planetary cache for Mars-centred integrated states, including position AND velocity. No spacecraft kernel loaded for export. The 499-minus-4 displacement and the project cached origin versus direct planetary-only SPICE 499/10 discrepancy are measured below; these are not evidence of a physical impulse.","mars_switch_et_tdb_s_j2000":m.ORIGIN,"model_cached_minus_direct_SPICE_origin_position_km":m.norm(q[:3]),"model_cached_minus_direct_SPICE_origin_velocity_ms":m.norm(q[3:])*1000,"direct_499_minus_4_position_km":m.norm(offset[:3]),"direct_499_minus_4_velocity_ms":m.norm(offset[3:])*1000},"model_mass_kg":{"first":ms[0],"last":ms[-1],"nonincreasing":True,"status":"engineering mass balance only; not measured full-flight mass or a recovered terminal mass"},"separation_velocity_fit_norm_ms":m.norm(a["separation_reference_velocity_adjustment_ms"]),"historical_capture":{"achieved":a["moi_capture_achieved"],"period_hours":moi["apoapsis_to_apoapsis_period_h"],"mars_equator_inclination_deg":moi["inc_mars_equator_deg"],"ellipsoidal_periapsis_altitude_km":moi["ellipsoidal_altitude_km"],"historical_event_boxes":{"hours":[30,40],"degrees":[73.5,76.5],"altitude_km":[330,430]},"not_a_full_life_pass":True},"science_criteria":"Published 3 km (3 sigma, atmospheric bloom exclusion) is an operational orbit-determination requirement, not a permissible replacement with a model vector-RMSE threshold. The 9.5-day element prediction and periapsis timing requirements have specific OD/command-upload and confidence conditions. No matching raw tracking/covariance; no certification or invented substitute threshold.","terminal_local_diagnostic":"terminal_dynamics_check.json","sept26_local_diagnostic":"sept26_dynamics_check.json","public_data_changed":False}
 from maven_candidate_sanity import checks
 rec["physics_sanity_checks"]=checks(native)
 dump("assessment.json",rec);sp.kclear();print(rec["candidate_file"],rec["rows"],rec["model_range_utc"],rec["candidate_sha256"],"full_life_accepted=False")
if __name__=="__main__":main()

