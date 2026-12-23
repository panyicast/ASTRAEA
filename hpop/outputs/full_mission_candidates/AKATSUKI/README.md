# AKATSUKI: one internal physics candidate, not a completed mission

**Decision: do not promote.** The single selected physical trajectory is `AKATSUKI_continuous_hpop_candidate.csv` (2,375 rows; 2011-11-22T00:00:00.000Z to 2015-12-20T12:00:00.000Z). Its integration has no midarc state resets. The 2010–11 and later 2015–24 mission phases have not been joined and validated. The annual PDS/SPICE products are references, never substituted for the dynamics.

- Four-year return arc: one initial state, one physical SRP area and initial velocity calibration, four dated thruster operations. With sparse early/transfer/Dec 2 approach constraints, 257 withheld positions/velocities give **1,101.73 km / 0.406 m/s** (legacy **568,660.30 km / 203.99 m/s**). On Dec 6, four days after the final input, arrival error is **33.43 km / 0.0888 m/s**, versus **5,354.42 km / 11.684 m/s** from the initial early-only fit. Direction, timing and impulse of the four preceding burns are unchanged between those trials.
- Two full 12-month blocks without calibration states or maneuvers: 2012 May–2013 April, 73 checks, **784.56 km / 0.290 m/s**; 2014 June–2015 May, 73 checks, **1,246.29 km / 0.460 m/s**.
- The original no-reset trial missed capture. After joint adjustment the **strict 198 m/s design-only run** yields bound capture (C3 = -1.237 km²/s²) but the first apoapsis is late by 34.22 h. No powered-arc reference state used for the strict trial.
- JAXA reported 102.7% Doppler efficiency at cutoff. Taking that fraction of the reported 198 m/s design is an **execution-informed proxy**, not an exact measured three-axis impulse. With this proxy, the same candidate reaches a 466,630 km first apoapsis, 14.24 h late compared with mission ORBNUM. Four-day 192-slot capture error: 3,298.75 km / 26.79 m/s. This is **still not high precision**. The separate JPL rounded 200 m/s run is retained for sensitivity; no discontinuity or invented burn was fitted.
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
