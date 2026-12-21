# 美国早期及经典火星任务调研档案（1964–1999，12 项）

- **核查日期**: `2026-12-21`
- **覆盖任务**: `MARINER_3`, `MARINER_4`, `MARINER_6`, `MARINER_7`, `MARINER_9`, `VIKING_1`, `VIKING_2`, `MARS_OBSERVER`, `MARS_GLOBAL_SURVEYOR`, `MARS_PATHFINDER`, `MARS_CLIMATE_ORBITER`, `MARS_POLAR_LANDER`

### 公开星历矩阵（2026-12-21 实测）

| Mission | COSPAR ID | SATCAT | JPL Horizons ID | NAIF / PDS SPK Archive |
|---|---|---|---|---|
| `MARINER_3` | `1964-073A` | `923` | NONE | NONE |
| `MARINER_4` | `1964-077A` | `942` | NONE | NONE |
| `MARINER_6` | `1969-014A` | `3759` | NONE | NONE |
| `MARINER_7` | `1969-030A` | `3837` | NONE | NONE |
| `MARINER_9` | `1971-051A` | `5261` | NONE | NONE |
| `VIKING_1` | `1975-075A` / `C` | `8108` / `9024` | NONE | `naif.jpl.nasa.gov/pub/naif/VIKING/kernels/spk/` (`vl1.bsp`, `vo1_rcon.bsp`, `vo1_sedr.bsp`) |
| `VIKING_2` | `1975-083A` / `C` | `8199` / `9408` | NONE | `naif.jpl.nasa.gov/pub/naif/VIKING/kernels/spk/` (`vl2.bsp`, `vo2_rcon.bsp`, `vo2_sedr.bsp`) |
| `MARS_OBSERVER` | `1992-063A` | `22136` | NONE | NONE |
| `MARS_GLOBAL_SURVEYOR` | `1996-062A` | `24648` | NONE | `naif.jpl.nasa.gov/pub/naif/pds/data/mgs-m-spice-6-v1.0/mgsp_1000/data/spk/` (130 `.bsp`, `1996-11-07`–`2006-11-03`) |
| `MARS_PATHFINDER` | `1996-068A` | `24667` | **`-530`** (`1997-02-04`–`1999-01-01`) | `naif.jpl.nasa.gov/pub/naif/pds/MPF/MPSP_0001` |
| `MARS_CLIMATE_ORBITER` | `1998-073A` | `25571` | NONE | `naif.jpl.nasa.gov/pub/naif/MCO/kernels/spk/` (`mco_cruise.bsp`) |
| `MARS_POLAR_LANDER` | `1999-001A` | `25605` | NONE | `naif.jpl.nasa.gov/pub/naif/MPL/kernels/spk/` (`mpl_cruise.bsp`, `mpl_edl_target.bsp`) |

### 关键工程与轨迹参数
- **`MARINER_3`**: Launch `1964-11-05T19:22:05Z`, `260.8 kg`, `222 N` hydrazine. Fairing failed to jettison; battery depleted ~8 h.
- **`MARINER_4`**: Launch `1964-11-28T14:22:01Z`, `260.8 kg`, `222 N` hydrazine. TCM `1964-12-05` (`20.07 s`). **Flyby `1965-07-15T01:00:57Z` (`9,846 km`)**. Heliocentric `a=199,591,220 km`, `e=0.17322`, `i=2.544°`, `P=567.11 d`. EOM `1967-12-21`.
- **`MARINER_6`**: Launch `1969-02-25T01:29:02Z`, `381 kg`, `223 N` hydrazine. **Flyby `1969-07-31T05:19:07Z` (`3,431 km`)**. EOM `1970-12-23`.
- **`MARINER_7`**: Launch `1969-03-27T22:22:00Z`, `381 kg`, `223 N` hydrazine. **Flyby `1969-08-05T05:00:49Z` (`3,430 km`)**. EOM `1970-12-28`.
- **`MARINER_9`**: Launch `1971-05-30T22:23:04Z`, `997.9 kg` wet / `558.8 kg` dry / `439.1 kg` prop, Rocketdyne `RS-2101a` (`1,340 N`). **MOI `1971-11-14T00:42:00Z`**. Mapping orbit `1,650 × 16,860 km`, `e=0.6014`, `i=64.4°`, `P=11.9 h`. EOM `1972-10-27`.
- **`VIKING_1`**: Launch `1975-08-20T21:22:00Z`, `3,530 kg` wet (orb dry `883 kg`, lnd dry `572 kg`), `RS-2101C` (`1,323 N`). MOI `1976-06-19` (`1,513×33,000 km`, `24.66 h`). Touchdown `1976-07-20T11:53:06Z` (`22.697°N, 312.05°E`). Disposal `320×56,000 km`, `i=39.3°`, `P=47.26 h`; EOM orb `1980-08-17`, lnd `1982-11-11`.
- **`VIKING_2`**: Launch `1975-09-09T18:39:00Z`, `3,530 kg` wet, `RS-2101C` (`1,323 N`). MOI `1976-08-07` (`1,499 km`, `i=55.2°`, `27.3 h`). Touchdown `1976-09-03T22:37:50Z` (`48.269°N, 225.990°W`). Final `300×33,176 km`, `i=80.5°`, `P=24.08 h`; EOM orb `1978-07-25`, lnd `1980-04-12`.
- **`MARS_OBSERVER`**: Launch `1992-09-25T17:05:01Z`, `2,364 kg` wet (`1,018` dry + `1,346` prop), 4× `490 N`. Lost `1993-08-21T01:00Z` (3 days before MOI).
- **`MARS_GLOBAL_SURVEYOR`**: Launch `1996-11-07T17:00Z`, `1,030.5 kg` wet, **LEROS 1b** (`635 N`, `Isp 317 s`). MOI `1997-09-11T01:17Z` (`262×54,026 km`, `45 h`). Aerobraking → `372.8×436.5 km`, `i=92.9°`, `P=117.65 min`. EOM `2006-11-02`.
- **`MARS_PATHFINDER`**: Launch `1996-12-04T06:58:07Z`, `890 kg` wet (`10.5 kg` Sojourner). Touchdown `1997-07-04T16:56:55Z` (`19.097°N, 33.254°W`). EOM `1997-09-27T10:23Z`.
- **`MARS_CLIMATE_ORBITER`**: Launch `1998-12-11T18:45:51Z`, `629 kg` wet / `338 kg` dry / `291 kg` prop, **LEROS 1b** (`635 N`, `Isp 317 s`). MOI `1999-09-23T09:00:46Z`; LOS `09:04:52Z` (~`57 km` alt due to lbf·s vs N·s unit error).
- **`MARS_POLAR_LANDER`**: Launch `1999-01-03T20:21:10Z`, `576 kg` wet (`512` dry + `64` prop), 12× `266 N` hydrazine descent. Lost `1999-12-03` during EDL (premature shutdown at ~40 m).

### UNVERIFIED / GAPS:
- `MARINER_3/4/6/7/9` & `VIKING_1/2` exact `isp_s` and orbiter propellant breakdown need NASA SP primary doc verification.
- `MARS_GLOBAL_SURVEYOR` dry/propellant split not separately confirmed in retrieved snippet.
- `VIKING_2` touchdown time discrepancy (`22:37:50Z` vs `22:58:20 UT` in Wikipedia text).
