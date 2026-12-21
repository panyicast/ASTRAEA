# 金星 11 号 (Venera 11 · 飞越中继母船与闪电声学着陆)

- **Mission ID**: `VENERA_11` | **COSPAR**: `1978-084A` | **Agency**: USSR / NPO Lavochkin
- **Window (UTC)**: `1978-09-09T03:25:38.999Z` -> `1979-05-01T00:00:00.000Z` (233.857 days)
- **Mass Profile**: 4447.3 kg wet -> 2292.407 kg final (dry 1600.0 kg, margin +692.407 kg)
- **Launch C3**: 14.223 km²/s² | **Total Chemical Δv**: 592.99 m/s | **Converged**: `True`
- **Flyby (`venus_flyby`)**: `1978-12-25T03:38:00.385Z`, r_min = 35505.9 km (alt 29454.1 km, 5.867 R_V), v_rel = 6.253 km/s

## Maneuvers

| Name | Engine | Start UTC | Dur (s) | Δv (m/s) | Prop (kg) |
|---|---|---|---:|---:|---:|
| TCM-1 (KTDU-425A Midcourse Correction 1) | KTDU-425A (18.89 kN) | `1978-09-16T12:00:00.000Z` | 9.8 | 41.85 | 59.848 |
| TCM-2 (KTDU-425A Lander Entry Targeting) | KTDU-425A (18.89 kN) | `1978-12-17T12:00:00.000Z` | 1.0 | 4.31 | 6.115 |
| Bus Deflection Burn (Post-Lander Sep -> 35,000 km Relay Flyby) | KTDU-425A (18.89 kN) | `1978-12-23T03:59:59.999Z` | 27.6 | 196.82 | 168.910 |
| Post-Flyby Heliocentric Trim (Signe-2MZ1 GRB Baseline) | KTDU-425A (18.89 kN) | `1979-02-07T12:00:00.000Z` | 45.0 | 350.00 | 275.020 |

## Mission Notes

Launched 1978-09-09T03:25:39Z aboard Proton-K/D-1 (4V-1 No. 360) from Baikonur Site 81/23. After TCMs on 1978-09-16 and 1978-12-17, the 1,645 kg descent sphere (760 kg lander) separated on 1978-12-23 while the bus deflected into a ~35,000 km Venus relay flyby on 1978-12-25. The lander touched down at 14S, 299E (03:24Z) and detected Venusian lightning for 95 minutes; the bus executed a ~350 m/s heliocentric trim on 1979-02-07 for Signe-2MZ1 GRB triangulation (last contact 1980-02-01).

## Ephemeris Search Record

Checked JPL Horizons API ('Venera 11', '1978-084A'), NAIF/PDS, and NASA NSSDCA: no public SPK ephemeris exists. Validated quantitatively against Siddiqi (2018) Beyond Earth and RussianSpaceWeb (~35,000 km Venus relay flyby on 1978-12-25 and 1979-02-07 ~350 m/s post-flyby heliocentric maneuver).

## References

- Siddiqi, A. A. (2018), Beyond Earth: A Chronicle of Deep Space Exploration, NASA SP-2018-4041
- Zak, A., RussianSpaceWeb: Venera-11 and Venera-12 (4V-1 No. 360/361) mission log
- Huntress, W. T. & Marov, M. Ya. (2011), Soviet Robots in the Solar System, Springer Praxis
