# 金星 16 号 (Venera 16 · 双星合成孔径雷达极轨测绘器)

- **Mission ID**: `VENERA_16` | **COSPAR**: `1983-054A` | **Agency**: USSR / NPO Lavochkin
- **Window (UTC)**: `1983-06-07T02:32:00.000Z` -> `1983-10-20T09:01:23.981Z` (135.27 days)
- **Mass Profile**: 5300.0 kg wet -> 3847.156 kg final (dry 2807.0 kg, margin +1040.156 kg)
- **Launch C3**: 9.755 km²/s² | **Total Chemical Δv**: 989.66 m/s | **Converged**: `True`
- **Science Orbit**: 1027.76 × 66028.02 km, T = 24.112 h, i_eq = 91.92°

## Maneuvers

| Name | Engine | Start UTC | Dur (s) | Δv (m/s) | Prop (kg) |
|---|---|---|---:|---:|---:|
| TCM-1 (KTDU-425A Midcourse Correction 1) | KTDU-425A (18.89 kN) | `1983-06-15T12:00:00.000Z` | 15.5 | 55.83 | 94.923 |
| TCM-2 (KTDU-425A Polar Approach Trim) | KTDU-425A (18.89 kN) | `1983-10-05T12:00:00.000Z` | 7.6 | 27.61 | 46.324 |
| VOI (KTDU-425A Polar SAR Capture) | KTDU-425A (18.89 kN) | `1983-10-14T08:17:23.596Z` | 214.5 | 906.22 | 1311.598 |

## Mission Notes

Launched 1983-06-07T02:32:00Z aboard Proton-K/D-1 (4V-2 No. 861) from Baikonur Site 200/40 as twin to Venera 15. Entered a 24 h near-polar Venus orbit (r_p=7,080 km, r_a=72,080 km, i=92.5 deg, offset ~4 deg in longitude from Venera 15) on 1983-10-14T06:22Z. Together with Venera 15, its Polyus-V SAR mapped the northern hemisphere down to 30N at 1-2 km resolution (last contact 1985-06-13).

## Ephemeris Search Record

Checked JPL Horizons API ('Venera 16', '1983-054A'), NAIF/PDS, and NASA NSSDCA: no public SPK ephemeris exists (PDS/PPI hosts radar/ROE science datasets only). Validated quantitatively against PDS/PPI and Siddiqi (2018) orbital parameters (r_p=7,080 km, r_a=72,080 km, T=24 h, i=92.5 deg).

## References

- NASA PDS/PPI Archive: Venera 15 & 16 Mission Profile (r_p=7,080 km, r_a=72,080 km, i=92.5 deg)
- Siddiqi, A. A. (2018), Beyond Earth: A Chronicle of Deep Space Exploration, NASA SP-2018-4041
- Huntress, W. T. & Marov, M. Ya. (2011), Soviet Robots in the Solar System, Springer Praxis
