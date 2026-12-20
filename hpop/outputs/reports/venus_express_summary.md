# 金星快车 (Venus Express · 欧空局) / ESA Venus Express (VEX)

- **Mission ID**: `VENUS_EXPRESS` (COSPAR `2005-045A`)
- **Agency**: ESA
- **Launch UTC**: `2005-11-09T05:03:57.366Z`
- **Simulated End UTC**: `2006-05-14T18:19:27.504Z`
- **Extended Mission End**: `2014-12-16T00:00:00Z`
- **Launch C3**: `7.853 km²/s²`
- **Total TOF**: `186.55 days`
- **Total Δv**: `1635.87 m/s`
- **Mass**: `1270.00 kg` → `751.76 kg` (dry `666.00 kg`, margin `85.76 kg`)
- **Converged**: `True`

## Historical Note

Entered operational 24 h polar science orbit (250 x 66,580 km, i_eq=89.9 deg) in May 2006. Executed 8.5 years of atmospheric, plasma, and surface infrared mapping, followed by the June-July 2014 aerobraking campaign down to 129.2 km altitude and natural atmospheric entry in January 2015 after propellant exhaustion (last contact 2014-11-28, final carrier 2014-12-16).

## Maneuvers

| # | Maneuver | Ignition UTC | Duration (s) | Δv (m/s) | Thrust (N) | Isp (s) | Prop Used (kg) | Mass After (kg) | Frame |
| - | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 1 | TCM-1 (Launch Cleanup) | `2005-11-11T08:00:00.000Z` | 481.5 | 7.59 | 20.0 | 290.0 | 3.39 | 1266.61 | `SUN_ICRF` |
| 2 | TCM-2 (S400 Test & B-Plane Trim) | `2006-02-17T02:00:00.000Z` | 9.1 | 2.87 | 400.0 | 319.0 | 1.16 | 1265.45 | `SUN_ICRF` |
| 3 | TCM-3 (Approach B-Plane Lock) | `2006-04-10T06:59:59.999Z` | 9.2 | 0.14 | 20.0 | 290.0 | 0.06 | 1265.39 | `VCI` |
| 4 | VOI (Venus Orbit Insertion) | `2006-04-11T07:03:43.936Z` | 3271.5 | 1255.53 | 400.0 | 319.0 | 418.31 | 847.08 | `VCI` |
| 5 | ALM-1 (Apocenter Lowering 1) | `2006-04-20T08:51:13.148Z` | 421.0 | 205.39 | 400.0 | 319.0 | 53.83 | 793.25 | `VCI` |
| 6 | ALM-2 (Apocenter Lowering 2) | `2006-04-23T18:18:02.528Z` | 210.3 | 107.89 | 400.0 | 319.0 | 26.89 | 766.36 | `VCI` |
| 7 | ALM-3 (Apocenter Lowering 3) | `2006-04-27T00:17:31.911Z` | 17.7 | 9.23 | 400.0 | 319.0 | 2.26 | 764.10 | `VCI` |
| 8 | ALM-4 (Apocenter Lowering 4) | `2006-04-30T03:45:14.214Z` | 15.6 | 8.16 | 400.0 | 319.0 | 1.99 | 762.11 | `VCI` |
| 9 | ALM-5 (Apocenter Trim 5) | `2006-05-03T05:07:04.718Z` | 3.8 | 1.99 | 400.0 | 319.0 | 0.48 | 761.62 | `VCI` |
| 10 | PCM-1 (Pericenter Altitude Trim to 250 km) | `2006-05-06T17:56:05.212Z` | 1402.3 | 37.06 | 20.0 | 290.0 | 9.86 | 751.76 | `VCI` |

## Capture Orbit
- `hp = 119.5 km`, `ha = 333195.4 km`, `T = 219.79 h`, `i_eq = 89.60°`

## Science Orbit
- `hp = 277.0 km`, `ha = 66546.9 km`, `T = 24.01 h`, `i_eq = 90.13°`

## References

- ESA SPICE Service, VENUS-EXPRESS SPK archive (ORHV_T19_00030, ORVV_T19_060409, ORVV_T19_060501, ORVV_T19_060601)
- Svedhem, H. et al. (2007), 'Venus Express — The first European mission to Venus', Planetary and Space Science 55(12):1636-1652, DOI: 10.1016/j.pss.2007.01.013
- ESA Venus Express Mission Operations Reports (2005-2015), esa.int
