# Akatsuki / VOI-R1 finite-thrust capture replay

Onboard burn: 2015-12-06T23:51:29Z to 2015-12-07T00:11:57Z (1,228 s). The stored legacy burn starts 14.295 h early. Using one pre-burn anchor and three early post-burn navigation rows for calibration, 140 consecutive future points are held out. On identical times, position RMSE: 66449.23 → 6762.47 km; speed-vector RMSE: 545.333 → 53.619 m/s. The 193-point full-arc historical metric is not the holdout baseline. Nominal as well as calibrated and tighter-integrator trials and the separate backward check are in summary.json.

This is a continuous *local* planet-centered replay, not a free five-year prediction or independent tracking validation. Absolute mass, effective force, and propellant are conditional model estimates; only the burn timing and thruster class are externally confirmed. No absolute residual threshold or deployment. Separate first orbit: the verified full NASA PDS 2015 kernel has overlapping heliocentric and Venus-centered solutions with a measurable discontinuity at the 02:00 UTC priority change. No phantom correction or state stitch is used. For a second, explicitly detached propagation from one Venus-centered state, see detached_first_orbit_coast in summary.json. No fitting against its future holdout. The legacy CSV and catalog are unchanged.


First-orbit coast: 504 regular half-hour holdout samples beyond the original dataset; 65645.64 → 40.99 km, 1420.176 → 0.523 m/s. First apoapsis differs from the archived orbit table by -20.7 s. At 02:05 UTC the overlapping navigation products differ by 122.83 km / 22.818 m/s after origin conversion.

- flight_team: https://doi.org/10.1186/s40623-016-0457-6
- JAXA_198_ms_design_not_measurement: https://www.isas.jaxa.jp/feature/special_issues/akatsuki/01.html
- JAXA_postfit_orbit_approx: https://global.jaxa.jp/press/2015/12/20151209_akatsuki.html
- NAIF_archive_navigation_lineage: https://naif.jpl.nasa.gov/pub/naif/pds/pds4/vco/vco_spice/document/spiceds_v002.html
- SPK_download: https://naif.jpl.nasa.gov/pub/naif/pds/pds4/vco/vco_spice/spice_kernels/spk/vco_2015_v01.bsp
- ORBNUM_v09: https://naif.jpl.nasa.gov/pub/naif/pds/pds4/vco/vco_spice/miscellaneous/orbnum/vco_v09.orb
- JAXA_archive: https://darts.isas.jaxa.jp/missions/akatsuki/spice_en.html
- reference_header: https://ssd.jpl.nasa.gov/horizons/manual.html
