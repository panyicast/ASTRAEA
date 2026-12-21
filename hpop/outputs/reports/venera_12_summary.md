# 金星 12 号 (Venera 12 · 110分钟表面续航与雷电探测)

- **Mission ID**: `VENERA_12` | **COSPAR**: `1978-086A` | **Agency**: USSR / NPO Lavochkin
- **Window (UTC)**: `1978-09-14T02:25:13.000Z` -> `1979-05-01T00:00:00.000Z` (228.899 days)
- **Mass Profile**: 4457.9 kg wet -> 2299.999 kg final (dry 1600.0 kg, margin +699.999 kg)
- **Launch C3**: 16.018 km²/s² | **Total Chemical Δv**: 597.39 m/s | **Converged**: `True`
- **Flyby (`venus_flyby`)**: `1978-12-21T03:43:44.459Z`, r_min = 35609.03 km (alt 29557.23 km, 5.884 R_V), v_rel = 6.25 km/s

## Maneuvers

| Name | Engine | Start UTC | Dur (s) | Δv (m/s) | Prop (kg) |
|---|---|---|---:|---:|---:|
| TCM-1 (KTDU-425A Midcourse Correction 1) | KTDU-425A (18.89 kN) | `1978-09-21T12:00:00.000Z` | 8.7 | 37.11 | 53.228 |
| TCM-2 (KTDU-425A Lander Entry Targeting) | KTDU-425A (18.89 kN) | `1978-12-14T12:00:00.000Z` | 1.0 | 4.29 | 6.115 |
| Bus Deflection Burn (Post-Lander Sep -> 35,000 km Relay Flyby) | KTDU-425A (18.89 kN) | `1978-12-19T03:59:59.999Z` | 29.1 | 205.99 | 177.628 |
| Post-Flyby Heliocentric Trim (Signe-2MZ1 GRB Baseline) | KTDU-425A (18.89 kN) | `1979-02-05T12:00:00.000Z` | 45.1 | 350.00 | 275.931 |

## Mission Notes

Launched 1978-09-14T02:25:13Z aboard Proton-K/D-1 (4V-1 No. 361) from Baikonur Site 81/24, arriving at Venus four days ahead of sister craft Venera 11. After TCMs on 1978-09-21 and 1978-12-14, the 1,645 kg descent sphere separated on 1978-12-19 while the bus deflected into a ~35,000 km relay flyby on 1978-12-21. The lander touched down at 7S, 294E (03:30Z) and operated for 110 minutes; the bus executed a ~350 m/s heliocentric trim on 1979-02-05 for Signe-2MZ1 GRB triangulation (last contact 1980-04-18).

## Ephemeris Search Record

Checked JPL Horizons API ('Venera 12', '1978-086A'), NAIF/PDS, and NASA NSSDCA: no public SPK ephemeris exists. Validated quantitatively against Siddiqi (2018) Beyond Earth and RussianSpaceWeb (~35,000 km Venus relay flyby on 1978-12-21 and 1979-02-05 ~350 m/s post-flyby heliocentric maneuver).

## References

- Siddiqi, A. A. (2018), Beyond Earth: A Chronicle of Deep Space Exploration, NASA SP-2018-4041
- Zak, A., RussianSpaceWeb: Venera-11 and Venera-12 (4V-1 No. 360/361) mission log
- Huntress, W. T. & Marov, M. Ya. (2011), Soviet Robots in the Solar System, Springer Praxis
