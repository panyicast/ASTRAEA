# 金星 14 号 (Venera 14 · 彩色玄武岩全景与钻探分析)

- **Mission ID**: `VENERA_14` | **COSPAR**: `1981-110A` | **Agency**: USSR / NPO Lavochkin
- **Window (UTC)**: `1981-11-04T05:30:59.999Z` -> `1982-05-05T00:00:00.000Z` (181.77 days)
- **Mass Profile**: 4394.5 kg wet -> 2505.001 kg final (dry 1632.71 kg, margin +872.291 kg)
- **Launch C3**: 16.216 km²/s² | **Total Chemical Δv**: 255.61 m/s | **Converged**: `True`
- **Flyby (`venus_flyby`)**: `1982-03-05T07:18:05.532Z`, r_min = 36576.56 km (alt 30524.76 km, 6.044 R_V), v_rel = 5.908 km/s

## Maneuvers

| Name | Engine | Start UTC | Dur (s) | Δv (m/s) | Prop (kg) |
|---|---|---|---:|---:|---:|
| TCM-1 (KTDU-425A Midcourse Correction 1) | KTDU-425A (18.89 kN) | `1981-11-14T12:00:00.000Z` | 11.8 | 50.91 | 71.827 |
| TCM-2 (KTDU-425A Lander Entry Targeting) | KTDU-425A (18.89 kN) | `1982-02-25T12:00:00.000Z` | 1.0 | 4.37 | 6.115 |
| Bus Deflection Burn (Post-Lander Sep -> 36,000 km Relay Flyby) | KTDU-425A (18.89 kN) | `1982-03-03T03:59:59.999Z` | 27.4 | 200.33 | 167.837 |

## Mission Notes

Launched 1981-11-04T05:31:00Z aboard Proton-K/D-1 (4V-1M No. 761) from Baikonur Site 200/39. After TCMs on 1981-11-14 and 1982-02-25, the 1,643.72 kg descent sphere (760 kg lander) separated on 1982-03-03 while the bus deflected into a ~36,000 km Venus relay flyby on 1982-03-05. The lander touched down at 13.055S, 310.19E (07:00:10Z), survived 57 minutes, analyzed tholeiitic basalt, and returned color panoramas (bus extended cruise lasted until 1983-04-09).

## Ephemeris Search Record

Checked JPL Horizons API ('Venera 14', '1981-110A'), NAIF/PDS, and NASA NSSDCA: no public SPK ephemeris exists. Validated quantitatively against Siddiqi (2018) Beyond Earth, NASA HEASARC, and NSSDCA 1981-110A (~36,000 km Venus relay flyby on 1982-03-05; post-flyby orbit ~0.71 x 0.99 AU).

## References

- Siddiqi, A. A. (2018), Beyond Earth: A Chronicle of Deep Space Exploration, NASA SP-2018-4041
- NASA HEASARC: Venera 13 & 14 Mission Summary (1981-110A)
- Huntress, W. T. & Marov, M. Ya. (2011), Soviet Robots in the Solar System, Springer Praxis
