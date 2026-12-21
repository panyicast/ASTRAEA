# 维加 1 号 (Vega 1 · 金星着陆/气球 + 借力飞越哈雷彗星)

- **Mission ID**: `VEGA_1` | **COSPAR**: `1984-125A` | **Agency**: USSR / NPO Lavochkin / IKI
- **Window (UTC)**: `1984-12-15T09:16:24.000Z` -> `1986-04-05T00:00:00.000Z` (475.614 days)
- **Mass Profile**: 4840.0 kg wet -> 2795.301 kg final (dry 2415.0 kg, margin +380.301 kg)
- **Launch C3**: 13.884 km²/s² | **Total Chemical Δv**: 477.94 m/s | **Converged**: `True`
- **Flyby (`venus_ga`)**: `1985-06-11T02:35:17.628Z`, r_min = 44079.85 km (alt 38028.05 km, 7.284 R_V), v_rel = 5.035 km/s
- **Flyby (`halley_flyby`)**: `1986-03-06T07:23:05.999Z`, r_min = 8219.06 km (alt 8219.06 km, 1494.4 R_V), v_rel = 79.233 km/s

## Maneuvers

| Name | Engine | Start UTC | Dur (s) | Δv (m/s) | Prop (kg) |
|---|---|---|---:|---:|---:|
| TCM-1 (KTDU-425A Venus Entry Targeting) | KTDU-425A (18.89 kN) | `1985-01-15T12:00:00.000Z` | 38.6 | 154.57 | 236.229 |
| Bus Deflection Burn (Post-Lander/Balloon Sep) | KTDU-425A (18.89 kN) | `1985-06-09T02:00:00.000Z` | 38.2 | 241.90 | 233.775 |
| Halley TCM-1 (Post-Venus GA Trim) | KTDU-425A (18.89 kN) | `1985-06-25T12:00:00.000Z` | 11.2 | 74.71 | 68.580 |
| Halley TCM-2 (E-24d Pathfinder Final Trim) | KTDU-425A (18.89 kN) | `1986-02-10T12:00:00.000Z` | 1.0 | 6.75 | 6.115 |

## Mission Notes

Launched 1984-12-15T09:16:24Z aboard Proton-K/D as a dual-target mission. On 1985-06-09 it released its 1,500 kg Venus descent unit (surface lander + 21 kg aerobot balloon floating 48 h at 54 km altitude) and executed a bus deflection burn for a 45,200 km Venus gravity assist on 1985-06-11. Using the Pathfinder VLBI/DSN navigation campaign, Vega 1 flew past comet 1P/Halley at 8,889 km (79.2 km/s) on 1986-03-06T07:20:06Z — returning the first close-up images of a comet nucleus.

## Ephemeris Search Record

Checked JPL Horizons API ('Vega 1', '1984-125A', NAIF ID '-66') and NAIF/PDS: no public Vega 1 spacecraft SPK is downloadable via Horizons API. Target comet 1P/Halley states are grounded directly in JPL Horizons 1h ephemeris (horizons_1p_halley_1h.txt); flyby benchmarks validated against JPL TDA 42-93 (Venus GA 45,200 km) and NASA NTRS 19870005923 (Halley 8,889 km, 79.2 km/s).

## References

- JPL TDA Progress Report 42-93: VEGA Venus Flyby & Pathfinder Navigation (45,200 km CA)
- NASA NTRS 19870005923: VEGA Pathfinder Navigation for 1P/Halley Encounter (E-24d TCM, ~8,889 km)
- Siddiqi, A. A. (2018), Beyond Earth: A Chronicle of Deep Space Exploration, NASA SP-2018-4041
