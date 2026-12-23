"""Science and mass sanity checks on native integrated (unsnapped) MAVEN states; no orbit fit."""
import csv
import numpy as np
from maven_staged_orbits import m,ACC,ACCF,GM_MARS
def checks(native):
 with native.open(encoding="utf-8",newline="") as fp:rows=list(csv.DictReader(fp))
 rs=[r for r in rows if "2014-11-20"<=r["epoch_utc"]<"2014-11-29"]
 if not rs or any(r["center"]!="499" for r in rs):raise AssertionError("Mars science rows required")
 d=np.array([[float(x[k]) for k in ("x_km","y_km","z_km","vx_kms","vy_kms","vz_kms")] for x in rs])
 rt=np.linalg.norm(d[:,:3],axis=1);vt=np.linalg.norm(d[:,3:],axis=1);t=np.array([float(x["et_seconds_from_2014sep18_tdb"]) for x in rs])
 period=2*np.pi*np.sqrt((1/(2/rt-vt**2/GM_MARS))**3/GM_MARS)/3600
 peri=np.where((rt[1:-1]<rt[:-2])&(rt[1:-1]<rt[2:]))[0]+1
 pred_mass=[float(x["mass_kg"]) for x in rows if x["epoch_utc"].startswith("2014-11-16")]
 weights=[float(np.median(np.loadtxt(ACC/(key+".tab"))[:,10])) for key in ACCF]
 return {"coarse_sampled_periapsis":{"window_utc":[rs[0]["epoch_utc"],rs[-1]["epoch_utc"]],"n_points":len(rs),"sample_interval_minutes":30,"n_local_minima":len(peri),"consecutive_minima_separations_hours":list(np.diff(t[peri])/3600),"science_orbit_period_criterion_h":[4.39,4.61],"osculating_period_range_hours":[period.min(),period.max()],"osculating_period_median_hours":np.median(period),"note":"30 min sample-extrema timing is approximate, not reconstructed mission periapsis timestamps; the ~26 h period misses the science orbit by far more than the cadence."},"mass_holdout":{"date_utc":"2014-11-16","source":"https://doi.org/10.17189/1518947","acc_product_source_files":[k+".tab" for k in ACCF],"reference":"Median archived spacecraft mass column of four PDS L3 accelerometer profiles (orbits 257-260); ancillary reported mass, not a direct weigh-in.","reference_per_orbit_kg":weights,"reference_median_kg":np.median(weights),"candidate_range_kg":[min(pred_mass),max(pred_mass)],"candidate_minus_reference_median_kg":np.median(pred_mass)-np.median(weights),"note":"Entire calendar-day candidate mass is constant. Finite-burn engineering equivalent ISP/starting mass/dump impulse expenditure are not validated full-history propellant bookkeeping."}}

