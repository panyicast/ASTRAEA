# 维加 2 号 (Vega 2 · 金星着陆/气球 + 30,500 km 借力飞越哈雷)

- **Mission ID**: `VEGA_2` | **COSPAR**: `1984-128A` | **Agency**: USSR / NPO Lavochkin / IKI
- **Window (UTC)**: `1984-12-21T09:13:51.999Z` -> `1986-04-10T00:00:00.000Z` (474.615 days)
- **Mass Profile**: 4840.0 kg wet -> 2565.753 kg final (dry 2415.0 kg, margin +150.753 kg)
- **Launch C3**: 13.964 km²/s² | **Total Chemical Δv**: 732.97 m/s | **Converged**: `True`
- **Flyby (`venus_ga`)**: `1985-06-15T02:30:08.076Z`, r_min = 29550.24 km (alt 23498.44 km, 4.883 R_V), v_rel = 5.795 km/s
- **Flyby (`halley_flyby`)**: `1986-03-09T07:23:14.999Z`, r_min = 8801.45 km (alt 8801.45 km, 1600.3 R_V), v_rel = 76.785 km/s

## Maneuvers

| Name | Engine | Start UTC | Dur (s) | Δv (m/s) | Prop (kg) |
|---|---|---|---:|---:|---:|
| TCM-1 (KTDU-425A Venus Entry Targeting) | KTDU-425A (18.89 kN) | `1985-01-20T12:00:00.000Z` | 43.5 | 174.48 | 265.801 |
| Bus Deflection Burn (Post-Lander/Balloon Sep) | KTDU-425A (18.89 kN) | `1985-06-13T02:00:00.000Z` | 58.8 | 383.92 | 359.277 |
| Halley TCM-1 (Post-Venus GA Trim) | KTDU-425A (18.89 kN) | `1985-06-29T12:00:00.000Z` | 23.4 | 167.21 | 143.053 |
| Halley TCM-2 (E-24d Pathfinder Final Trim) | KTDU-425A (18.89 kN) | `1986-02-13T12:00:00.000Z` | 1.0 | 7.35 | 6.115 |

## Mission Notes

Launched 1984-12-21T09:13:52Z aboard Proton-K/D six days after Vega 1. Released its 1,500 kg Venus descent unit on 1985-06-13 (lander touched down in Aphrodite Terra 7.14S, 177.67E; 21 kg helium balloon floated 46.5 h at 54 km) and executed a 30,500 km Venus gravity assist on 1985-06-15. Flew past comet 1P/Halley on 1986-03-09T07:20Z at 8,030 km (76.8 km/s), capturing clearer nucleus imagery than Vega 1 and pinning down Halley's ephemeris for Giotto.

## Ephemeris Search Record

Checked JPL Horizons API ('Vega 2', '1984-128A', NAIF ID '-67') and NAIF/PDS: no public Vega 2 spacecraft SPK is downloadable. Target comet 1P/Halley states are grounded directly in JPL Horizons 1h ephemeris (horizons_1p_halley_1h.txt); validated against JPL TDA 42-93 (Venus GA 30,500 km) and NASA NTRS 19870005923 (Halley 8,030 km, 76.8 km/s).

## References

- JPL TDA Progress Report 42-93: VEGA Venus Flyby & Pathfinder Navigation (30,500 km CA)
- NASA NTRS 19870005923: VEGA Pathfinder Navigation for 1P/Halley Encounter (8,030 km, 76.8 km/s)
- Siddiqi, A. A. (2018), Beyond Earth: A Chronicle of Deep Space Exploration, NASA SP-2018-4041
