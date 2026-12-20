# 破晓号 (Akatsuki / PLANET-C · 日本JAXA) / JAXA Akatsuki (PLANET-C / VCO)

- **Mission ID**: `AKATSUKI` (COSPAR `2010-020D`)
- **Agency**: JAXA
- **Launch UTC**: `2010-05-21T00:50:59.999Z`
- **Simulated End UTC**: `2016-01-31T10:41:14.706Z`
- **Extended Mission End**: `2024-04-23T00:00:00Z`
- **Launch C3**: `18.456 km²/s²`
- **Total TOF**: `2081.41 days`
- **Total Δv**: `709.91 m/s`
- **Mass**: `517.60 kg` → `333.76 kg` (dry `320.00 kg`, margin `13.76 kg`)
- **Converged**: `True`

## Historical Note

Launched 2010-05-20 UTC (H-IIA F17). During VOI-1 on 2010-12-06/07, a cracked ceramic nozzle/valve failure aborted the 500 N OME burn after ~153 s, leaving Akatsuki on a 202.3 d heliocentric rescue orbit (555 km Venus flyby). In Oct 2011 JAXA jettisoned ~65 kg of unusable MON-3 oxidizer and executed 3 Nov 2011 perihelion phasing burns (DV1=88.6, DV2=90.6, DV3~63.6-80 m/s) plus the July 2015 DV4 targeting campaign (historical 17.5+56.3+13.6=87.4 m/s) with the 4x23 N hydrazine RCS. Exactly 5 years later (2015-12-06/07), a ~13-20 min 92 N RCS VOI-R1 burn inserted Akatsuki into a ~400 x 440,000 km retrograde equatorial Venus orbit (subsequently trimmed to ~10.8 d). Operated for 8+ years studying Venus super-rotation and gravity waves until loss of contact in April 2024.

## Maneuvers

| # | Maneuver | Ignition UTC | Duration (s) | Δv (m/s) | Thrust (N) | Isp (s) | Prop Used (kg) | Mass After (kg) | Frame |
| - | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 1 | TCM-1 (2010 Cruise) | `2010-06-28T06:00:00.000Z` | 68.1 | 12.14 | 92.0 | 230.0 | 2.78 | 514.82 | `SUN_ICRF` |
| 2 | TCM-2 (VOI-1 Approach Trim) | `2010-11-02T06:00:00.000Z` | 11.7 | 2.09 | 92.0 | 230.0 | 0.48 | 514.34 | `SUN_ICRF` |
| 3 | TCM-3 (VOI-1 B-Plane Lock) | `2010-12-06T12:00:00.000Z` | 2.4 | 0.43 | 92.0 | 230.0 | 0.10 | 514.25 | `VCI` |
| 4 | VOI-1 Anomaly Burn (OME Valve Failure Cutoff) | `2010-12-06T23:48:43.499Z` | 153.0 | 131.84 | 434.1 | 326.0 | 20.77 | 493.47 | `VCI` |
| 5 | Oxidizer Jettison (MON-3 Venting, ~65 kg) | `2011-10-15T00:00:00.000Z` | 0.0 | 0.00 | 0.0 | 0.0 | 65.00 | 428.47 | `SUN_ICRF` |
| 6 | DV1 (RCS Phasing Burn 1, Nov 2011) | `2011-11-01T00:00:00.000Z` | 404.6 | 88.60 | 92.0 | 230.0 | 16.50 | 411.97 | `SUN_ICRF` |
| 7 | DV2 (RCS Phasing Burn 2, Nov 2011) | `2011-11-10T00:00:00.000Z` | 397.7 | 90.60 | 92.0 | 230.0 | 16.22 | 395.75 | `SUN_ICRF` |
| 8 | DV3 (RCS Phasing Burn 3, Nov 2011) | `2011-11-21T00:00:00.000Z` | 338.1 | 80.00 | 92.0 | 230.0 | 13.79 | 381.96 | `SUN_ICRF` |
| 9 | DV4 (July 2015 Rescue Orbit Targeting Burn) | `2015-07-24T00:00:00.000Z` | 361.1 | 88.71 | 92.0 | 230.0 | 14.73 | 367.23 | `SUN_ICRF` |
| 10 | TCM-R1 (VOI-R1 B-Plane Altitude Lock) | `2015-12-04T00:00:00.000Z` | 26.9 | 6.75 | 92.0 | 230.0 | 1.10 | 366.13 | `VCI` |
| 11 | VOI-R1 (Rescue Venus Orbit Insertion) | `2015-12-06T09:33:47.035Z` | 745.4 | 195.55 | 92.0 | 230.0 | 30.41 | 335.72 | `VCI` |
| 12 | AP-Trim (Period Reduction to 10.8 d Science Orbit) | `2015-12-19T18:10:01.901Z` | 48.0 | 13.21 | 92.0 | 230.0 | 1.96 | 333.76 | `VCI` |

## Capture Orbit
- `hp = 413.4 km`, `ha = 439992.8 km`, `T = 329.55 h`, `i_eq = 179.19°`

## Science Orbit
- `hp = 9877.0 km`, `ha = 355393.3 km`, `T = 250.98 h`, `i_eq = 178.78°`

## References

- JAXA DARTS PDS3 Archive, vco-v-spice-6-v1.0 (vco_2010_v01.bsp), https://data.darts.isas.jaxa.jp/pub/pds3/vco-v-spice-6-v1.0/
- Nakamura, M. et al. (2016), 'AKATSUKI returns to Venus', Earth, Planets and Space 68:75, DOI: 10.1186/s40623-016-0457-6
- JAXA Akatsuki Official Press Releases & VOI-R1 Operations Reports (2010-2024), global.jaxa.jp
