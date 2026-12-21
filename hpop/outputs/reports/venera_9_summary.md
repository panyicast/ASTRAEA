# 金星 9 号 (Venera 9 · 首颗金星轨道器与全景着陆)

- **Mission ID**: `VENERA_9` | **COSPAR**: `1975-050A` | **Agency**: USSR / NPO Lavochkin
- **Window (UTC)**: `1975-06-08T02:37:59.999Z` -> `1975-11-01T07:15:15.754Z` (146.193 days)
- **Mass Profile**: 4936.0 kg wet -> 2505.492 kg final (dry 2231.0 kg, margin +274.492 kg)
- **Launch C3**: 9.137 km²/s² | **Total Chemical Δv**: 887.76 m/s | **Converged**: `True`
- **Science Orbit**: 1500.9 × 112197.11 km, T = 48.307 h, i_eq = 33.89°

## Maneuvers

| Name | Engine | Start UTC | Dur (s) | Δv (m/s) | Prop (kg) |
|---|---|---|---:|---:|---:|
| TCM-1 (KTDU-425A Midcourse Correction 1) | KTDU-425A (18.89 kN) | `1975-06-16T12:00:00.000Z` | 17.4 | 67.21 | 106.229 |
| TCM-2 (KTDU-425A Lander Entry Targeting) | KTDU-425A (18.89 kN) | `1975-10-15T12:00:00.000Z` | 1.0 | 3.91 | 6.115 |
| Orbiter Deflection Burn (Post-Lander Sep) | KTDU-425A (18.89 kN) | `1975-10-20T03:59:59.999Z` | 17.7 | 104.38 | 108.434 |
| VOI (KTDU-425A Venus Orbit Insertion) | KTDU-425A (18.89 kN) | `1975-10-22T05:41:14.606Z` | 106.2 | 712.26 | 649.730 |

## Mission Notes

Launched 1975-06-08T02:38Z aboard Proton-K/D. After TCM-1 (June 16) and TCM-2 (Oct 15), the 1,560 kg descent module separated on 1975-10-20 while the 4V-1 orbiter performed a deflection burn and entered Venus orbit on 1975-10-22 (1,510 x 112,200 km, 48.3 h, 34.15 deg) — becoming humanity's first Venus orbiter and relaying the first surface panorama from another planet.

## Ephemeris Search Record

Checked JPL Horizons API ('Venera 9', '1975-050A') and NAIF/PDS: no public SPK kernel exists. Validated quantitatively against RussianSpaceWeb, Siddiqi (2018) Beyond Earth, and Drew Ex Machina (1,510 x 112,200 km alt, 48.3 h period, 34.15 deg inclination).

## References

- Siddiqi, A. A. (2018), Beyond Earth: A Chronicle of Deep Space Exploration, NASA SP-2018-4041
- Zak, A., RussianSpaceWeb: Venera-9 and Venera-10 (4V-1 No. 660) mission & maneuver log
- Huntress, W. T. & Marov, M. Ya. (2011), Soviet Robots in the Solar System, Springer Praxis
