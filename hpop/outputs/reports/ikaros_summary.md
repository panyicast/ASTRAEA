# 伊卡洛斯号 (IKAROS · 人类首个星际太阳帆)

- **Mission ID**: `IKAROS` | **COSPAR**: `2010-020E` | **Agency**: JAXA / ISAS
- **Window (UTC)**: `2010-05-20T21:58:21.999Z` -> `2011-02-06T00:00:00.000Z` (261.084 days)
- **Mass Profile**: 307.0 kg wet -> 306.616 kg final (dry 295.0 kg, margin +11.616 kg)
- **Launch C3**: 18.54 km²/s² | **Total Chemical Δv**: 2.58 m/s | **Converged**: `True`
- **Solar Sail**: 196.0 m² (Cr=1.28), 1 AU SRP thrust = 1.144 mN, cumulative photonic Δv = 103.9 m/s
- **Flyby (`venus_flyby`)**: `2010-12-08T08:14:47.629Z`, r_min = 80415.76 km (alt 74363.96 km, 13.2879 R_V), v_rel = 4.341 km/s

## Maneuvers

| Name | Engine | Start UTC | Dur (s) | Δv (m/s) | Prop (kg) |
|---|---|---|---:|---:|---:|
| Sail-Deployment Trim | IKAROS RCS Trim (2 N) | `2010-06-15T12:00:00.000Z` | 395.7 | 2.58 | 0.384 |

## Mission Notes

Launched 2010-05-20 UTC aboard H-IIA F17 alongside Akatsuki. On 2010-06-09 IKAROS deployed its 14x14 m (196 m^2) 7.5-micron polyimide solar sail via centrifugal force, becoming the first spacecraft to achieve interplanetary photonic propulsion (1.12 mN measured at 1 AU; ~100 m/s cumulative solar-sail delta-v). Passed Venus at 80,800 km on 2010-12-08T07:39Z (16:39 JST) and continued extended solar-sail operations until May 2015.

## Ephemeris Search Record

Checked JPL Horizons API ('IKAROS', '2010-020E') and JAXA DARTS: no public SPK kernel exists for IKAROS; validated quantitatively against JAXA ISAS IKAROS Daily Report (2010-12-08T07:39Z, 80,800 km Venus flyby) and Tsuda et al. (2011) Acta Astronautica.

## References

- Tsuda, Y. et al. (2011), 'Flight status of IKAROS deep space solar sail demonstrator', Acta Astronautica 69(9-10):833-840
- Mori, O. et al. (2010), 'First Solar Power Sail Demonstration by IKAROS', Trans. JSASS Aerospace Tech. Japan 8:To_4_25-To_4_31
- JAXA ISAS IKAROS Official Operations Blog (2010-12-10 Daily Report: Venus Flyby 80,800 km)
