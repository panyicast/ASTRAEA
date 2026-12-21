# 金星 13 号 (Venera 13 · 首张金星彩色全景与土壤钻探)

- **Mission ID**: `VENERA_13` | **COSPAR**: `1981-106A` | **Agency**: USSR / NPO Lavochkin
- **Window (UTC)**: `1981-10-30T06:03:59.999Z` -> `1982-04-25T00:00:00.000Z` (176.747 days)
- **Mass Profile**: 4397.8 kg wet -> 2547.917 kg final (dry 1643.72 kg, margin +904.197 kg)
- **Launch C3**: 16.264 km²/s² | **Total Chemical Δv**: 260.74 m/s | **Converged**: `True`
- **Flyby (`venus_flyby`)**: `1982-03-01T04:12:53.728Z`, r_min = 36573.97 km (alt 30522.17 km, 6.043 R_V), v_rel = 6.176 km/s

## Maneuvers

| Name | Engine | Start UTC | Dur (s) | Δv (m/s) | Prop (kg) |
|---|---|---|---:|---:|---:|
| TCM-1 (KTDU-425A Midcourse Correction 1) | KTDU-425A (18.89 kN) | `1981-11-10T12:00:00.000Z` | 10.3 | 44.45 | 62.828 |
| TCM-2 (KTDU-425A Lander Entry Targeting) | KTDU-425A (18.89 kN) | `1982-02-21T12:00:00.000Z` | 1.0 | 4.36 | 6.115 |
| Bus Deflection Burn (Post-Lander Sep -> 36,000 km Relay Flyby) | KTDU-425A (18.89 kN) | `1982-02-27T03:59:59.999Z` | 29.6 | 211.93 | 180.940 |

## Mission Notes

Launched 1981-10-30T06:04Z aboard Proton-K/D-1 (4V-1M No. 760). After TCMs on 1981-11-10 and 1982-02-21, the 1,600 kg descent sphere (760 kg lander) separated on 1982-02-27 while the bus deflected into a ~36,000 km Venus relay flyby on 1982-03-01. The lander touched down at 7.5S, 303E (Phoebe Regio), survived a record 127 minutes, drilled surface basalt, and returned humanity's first color panoramas of Venus.

## Ephemeris Search Record

Checked JPL Horizons API ('Venera 13', '1981-106A') and NAIF/PDS: no public SPK kernel exists. Validated quantitatively against Siddiqi (2018) Beyond Earth and NSSDCA 1981-106A (launch 1981-10-30, TCMs Nov 10 & Feb 21, lander sep Feb 27, ~36,000 km Venus flyby on 1982-03-01).

## References

- Siddiqi, A. A. (2018), Beyond Earth: A Chronicle of Deep Space Exploration, NASA SP-2018-4041
- Huntress, W. T. & Marov, M. Ya. (2011), Soviet Robots in the Solar System, Springer Praxis
