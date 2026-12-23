"""Publish one internal candidate selection and audit summary, not production data."""
from pathlib import Path
import csv,json,shutil
import numpy as np
from archive_audit import OUT,dump,save,checksum
def main():
 def j(path):return json.loads(path.read_text(encoding='utf8'))
 a=j(OUT/'archive_audit.json'); early=j(OUT/'physical_candidate_summary.json'); comparison=j(OUT/'endpoint_checks.json')
 trial=OUT/'design_trials'/'early_and_approach';fit=j(trial/'physical_candidate_summary.json')
 blind=j(trial/'strict_capture_validation.json');flown=j(trial/'executed_rounded_JPL.json'); chosen=j(trial/'Doppler_efficiency_proxy.json')
 # One selected best physical candidate (not approved), never raw OD/SPK coordinates.
 src=trial/chosen['continuous_physical_csv'];p=OUT/'AKATSUKI_continuous_hpop_candidate.csv';shutil.copyfile(src,p)
 with p.open(encoding='utf8') as f: rr=list(csv.DictReader(f))
 jd=np.array([float(r['jd_tdb']) for r in rr]);mass=np.array([float(r['mass_kg']) for r in rr])
 states=np.array([[float(r[k]) for k in 'x_helio_km y_helio_km z_helio_km vx_helio_kms vy_helio_kms vz_helio_kms'.split()] for r in rr])
 assert all(r['source']=='DOP853_7D_not_navigation_sampling' for r in rr)
 assert len(rr)==chosen['total_rows'] and np.all(np.diff(jd)>0) and np.all(np.isfinite(states)) and all(np.diff(mass)<=1e-6) and mass.min()>320
 for f,folder in [(early,OUT),(fit,trial)]:
  with (folder/'physical_holdout_residuals.csv').open(encoding='utf8') as h:data=[r for r in csv.DictReader(h) if int(r['used_for_scoring'])]
  q=f['holdout']['all_withheld_after_training']['model']
  assert len(data)==q['n'] and abs(np.sqrt(np.mean([float(r['pos_error_km'])**2 for r in data]))-q['position_rmse_km'])<1.e-7
 phases=[
 ('2010-05-20 21:58:22Z','2010-05-20 22:25:51Z','launch stack','No spacecraft-only public six-state; real launch/separation epochs. Not substituted by launcher or modeled from a schematic.'),
 ('2010-05-20 22:25:51Z','2010-05-21 00:51:00Z','separation to first flight kernel','8709 s without spacecraft SPK. Separate physically propagated backcast and injection-element/withheld surrogate checks; not proof of absolute position.'),
 ('2010-05-21 00:51:00Z','2011-11-22 00:00:00Z','initial cruise, VOI-1 failure, jettison, phasing','Public PDS data. Earlier legacy reconstruction exists; no physically verified join from launch through failure and multi-burn phasing to this candidate.'),
 ('2011-11-22 00:00:00Z','2015-12-06 00:00:00Z','continuous rescue and return','Single 7D physically propagated candidate; three July 2015 burns and September trim (JPL rounded 18/56/13/1.1 m/s) with no state updates.'),
 ('2015-12-06 00:00:00Z','2015-12-20 12:00:00Z','VOI-R1 and first almost-complete orbit','Same state transferred to Venus-centered physical integrator and back to heliocentric coordinates for storage. No reset. Bound, insufficient historical precision; ends before actual trim.'),
 ('2015-12-20 12:00:00Z','2024-04-26 07:00:00Z','initial trim, regular science, extended science','Archive exists, not a verified continuous HPOP trajectory; documented VOI-R2, PC1 and PC2 plus attitude/SRP and unloads remain. Wrong first-orbit phase precludes a credible handoff.'),
 ('2024-04-26 07:00:00Z','2025-09-18 (administrative)','loss of contact and closeout','No public post-coverage measurement demonstrated; month-level communications statement cannot supply exact orbital end state. No fabricated tracking extension.')]
 save('mission_phase_gaps.csv',[dict(start_utc=x,end_utc=y,phase=z,finding=f) for x,y,z,f in phases])
 result=dict(mission_id='AKATSUKI',full_mission_high_precision_accepted=False,public_primary_replaced=False,trajectory_type='physical 7D HPOP; single continuous model, NOT navigation-vector sampling',
  selected_internal_candidate=p.name,selected_sha256=checksum(p,'sha256'),rows=len(rr),start_utc=rr[0]['epoch_utc'],end_utc=rr[-1]['epoch_utc'],days=jd[-1]-jd[0],
  earliest_archive=a['bounds']['first_archived_position_UTC'],latest_archive=a['bounds']['last_archived_position_UTC'],archive_seams_checked=a['seams_tested'],
  burn_source_decision='Preserve design-only blind test; 200 m/s rounded JPL as sensitivity; select JAXA as-flown Doppler-efficiency-conditioned 198×1.027 m/s physical replay, identifiable only as an approximation from two separately reported quantities. No capture state fitted. Event magnitude is not an independent three-axis flight measurement.',
  late_training='Five early states plus 2013-05-01, 2014-05-01 and 2015-12-02 snapshots; only a single initial velocity offset and effective SRP area globally fitted. Four dated pre-VOI burns kept fixed. Trials and withheld metrics reported separately.',
  old_early_only_arrival=early['return_endpoint'],joint_arrival=fit['return_endpoint'],transfer_validation=fit['holdout']['all_withheld_after_training'],
  uninterrupted_years=chosen['early_full_year_holdouts'],strict_design_only_capture=dict(holdout=blind['four_day_navigation_holdout'],cutoff_C3_km2s2=blind['phase_ends'][1]['c3'],first_apo=blind['archived_first_apoapsis_check']),
  executed_200ms_sensitivity=dict(holdout=flown['four_day_navigation_holdout'],first_apo=flown['archived_first_apoapsis_check']),
  execution_proxy_capture=dict(holdout=chosen['four_day_navigation_holdout'],bound=chosen['bound_at_cutoff'],cutoff_C3_km2s2=chosen['phase_ends'][1]['c3'],first_apo=chosen['archived_first_apoapsis_check'],terminal_error_km=chosen['phase_ends'][-1]['pos_error_km']),
  no_reset=True,legacy_preserved=True,not_accepted_reason='Missing joined 2010–2011 and post-2015-12-20 physics; first modeled apoapsis still differs substantially from archived event and historical ~440000 km. No raw independent tracking validation or absolute pass threshold.',
  source_urls=['https://www.isas.jaxa.jp/feature/special_issues/akatsuki/05.html','https://www.isas.jaxa.jp/feature/special_issues/akatsuki/01.html','https://descanso.jpl.nasa.gov/evolution/AAS%2021-211.pdf','https://doi.org/10.1186/s40623-016-0457-6','https://naif.jpl.nasa.gov/pub/naif/pds/pds4/vco/vco_spice/miscellaneous/orbnum/vco_v09.orb'])
 dump(OUT/'candidate_status.json',result)
 readme=f"""# AKATSUKI: one internal physics candidate, not a completed mission

**Decision: do not promote.** The single selected physical trajectory is `{p.name}` ({len(rr):,} rows; {rr[0]['epoch_utc']} to {rr[-1]['epoch_utc']}). Its integration has no midarc state resets. The 2010–11 and later 2015–24 mission phases have not been joined and validated. The annual PDS/SPICE products are references, never substituted for the dynamics.

- Four-year return arc: one initial state, one physical SRP area and initial velocity calibration, four dated thruster operations. With sparse early/transfer/Dec 2 approach constraints, 257 withheld positions/velocities give **1,101.73 km / 0.406 m/s** (legacy **568,660.30 km / 203.99 m/s**). On Dec 6, four days after the final input, arrival error is **33.43 km / 0.0888 m/s**, versus **5,354.42 km / 11.684 m/s** from the initial early-only fit. Direction, timing and impulse of the four preceding burns are unchanged between those trials.
- Two full 12-month blocks without calibration states or maneuvers: 2012 May–2013 April, 73 checks, **784.56 km / 0.290 m/s**; 2014 June–2015 May, 73 checks, **1,246.29 km / 0.460 m/s**.
- The original no-reset trial missed capture. After joint adjustment the **strict 198 m/s design-only run** yields bound capture (C3 = {blind['phase_ends'][1]['c3']:.3f} km²/s²) but the first apoapsis is late by {blind['archived_first_apoapsis_check']['offset_s']/3600:.2f} h. No powered-arc reference state used for the strict trial.
- JAXA reported 102.7% Doppler efficiency at cutoff. Taking that fraction of the reported 198 m/s design is an **execution-informed proxy**, not an exact measured three-axis impulse. With this proxy, the same candidate reaches a {chosen['archived_first_apoapsis_check']['model_altitude_km']:,.0f} km first apoapsis, {chosen['archived_first_apoapsis_check']['offset_s']/3600:.2f} h late compared with mission ORBNUM. Four-day 192-slot capture error: {chosen['four_day_navigation_holdout']['position_rmse_km']:,.2f} km / {chosen['four_day_navigation_holdout']['velocity_rmse_ms']:.2f} m/s. This is **still not high precision**. The separate JPL rounded 200 m/s run is retained for sensitivity; no discontinuity or invented burn was fitted.
- Source identity: Planet-C -5, J2000/ICRF, native center 10 or 299, ET/TDB and historical UTC. All 15 annual SPKs and mission DE423/430 binary verified against dates, sizes and MD5 in individual PDS XML labels; SHA256 recorded. No internal native time gaps from 2010-05-21 00:51Z through 2024-04-26 07:00Z; 753 solution transitions checked at the same instant, including the 2015 change of center (116.15 km / 22.56 m/s discontinuity). These are solution changes, not physical kicks. Mission operation ending 2025-09-18 is not a tracked state.
- Separation 2010-05-20 22:25:51Z to first archive sample: 2 h 25 min 9 s. Engine-off retrodiction checks separately against JAXA injection a/e/i and a fully withheld adjacent interval; no six-dimensional independent separation truth. See `endpoint_checks.json`.

## Reproduction (repo root, Python with SpiceyPy, NumPy, SciPy and jplephem)

```
python -B hpop/outputs/full_mission_candidates/AKATSUKI/archive_audit.py
python -B hpop/outputs/full_mission_candidates/AKATSUKI/physical_candidate.py
python -B hpop/outputs/full_mission_candidates/AKATSUKI/physical_candidate.py --arrival-fit
python -B hpop/outputs/full_mission_candidates/AKATSUKI/endpoint_checks.py
python -B hpop/outputs/full_mission_candidates/AKATSUKI/strict_capture.py
python -B hpop/outputs/full_mission_candidates/AKATSUKI/strict_capture.py --execution-checks
python -B hpop/outputs/full_mission_candidates/AKATSUKI/assemble_report.py
```

Run with the original baseline, flight navigation caches and DE440s. Raw public spacecraft files and XML labels: NASA NAIF PDS4 VCO SPK directory, mirrored by JAXA; names/checksums in `source_checksums.csv`. `mission_phase_gaps.csv` describes lifecycle coverage. `candidate_status.json` is the decision summary. Files under `design_trials` are internal comparison evidence, not public variants. Source URLs are in `sources.json` and `candidate_status.json`. All score reference series have shared navigation lineage and do not establish independent radiometric truth.
"""
 (OUT/'README.md').write_text(readme,encoding='utf8');print(result['selected_internal_candidate'],len(rr),result['days'],result['selected_sha256'])
if __name__=='__main__':main()


