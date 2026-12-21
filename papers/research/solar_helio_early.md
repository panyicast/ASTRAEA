# 早期太阳与日球层天文台调研档案（1960–2006，16 项）

- **核查日期**: `2026-12-21`
- **覆盖任务**: `PIONEER_5`–`9`, `HELIOS_1`–`2`, `ULYSSES`, `WIND`, `SOHO`, `ACE`, `GENESIS`, `WMAP`, `SPITZER`, `STEREO_A`, `STEREO_B`

| `mission_id` | Official Name (EN / CN) | Agency | `cospar_id` | `satcat_id` | `launch_utc` | `wet_mass_kg` | JPL Horizons ID | SSCWeb ID | NAIF SPK |
|---|---|---|---|---|---|---|---|---|---|
| `PIONEER_5` | Pioneer 5 / 先驱者5号 | NASA / DoD | `1960-001A` | `27` | `1960-03-11T13:00:07Z` | `43.2` | NONE | NONE | NONE |
| `PIONEER_6` | Pioneer 6 / 先驱者6号 | NASA | `1965-105A` | `1841` | `1965-12-16T07:31:21Z` | `62.14` | **`-6`** (`1996–1999`) | NONE | `pio6-a.bsp` |
| `PIONEER_7` | Pioneer 7 / 先驱者7号 | NASA | `1966-075A` | `2398` | `1966-08-17T15:20:17Z` | `62.75` | NONE | NONE | NONE |
| `PIONEER_8` | Pioneer 8 / 先驱者8号 | NASA | `1967-123A` | `3066` | `1967-12-13T14:08:00Z` | `65.36` | **`-20`** (`1997–1999`) | NONE | `pioneer8-seti.bsp` |
| `PIONEER_9` | Pioneer 9 / 先驱者9号 | NASA | `1968-100A` | `3533` | `1968-11-08T09:46:29Z` | `65.36` | NONE | NONE | NONE |
| `HELIOS_1` | Helios 1 / 太阳神1号 | NASA / DFVLR | `1974-097A` | `7567` | `1974-12-10T07:11:01Z` | `371.2` | NONE | **`helios1`** | `HELIOS/kernels/spk/` |
| `HELIOS_2` | Helios 2 / 太阳神2号 | NASA / DFVLR | `1976-003A` | `8582` | `1976-01-15T05:34:00Z` | `374` | NONE | **`helios2`** | `HELIOS/kernels/spk/` |
| `ULYSSES` | Ulysses / 尤利西斯号 | ESA / NASA | `1990-090B` | `20842` | `1990-10-06T11:47:16Z` | `371` | **`-55`** (`1990–2050`) | **`ulysses`** | `ulysses_1990_2009_2050.bsp` |
| `WIND` | Wind / 风号 | NASA | `1994-071A` | `23333` | `1994-11-01T09:31:00Z` | `1,250` | **`-8`** (`1994–2027`) | **`wind`** | NONE |
| `SOHO` | SOHO / 太阳和日球层探测器 | ESA / NASA | `1995-065A` | `23726` | `1995-12-02T08:08:01Z` | `1,864` | **`-21`** (`1995–2027`) | **`soho`** | NONE |
| `ACE` | ACE / 高级成分探测器 | NASA | `1997-045A` | `24912` | `1997-08-25T14:39:00Z` | `757` | **`-92`** (`2006–2027`) | **`ace`** (`1997–2027`) | NONE |
| `GENESIS` | Genesis / 起源号 | NASA / JPL | `2001-034A` / `D` | `26884` | `2001-08-08T16:13:40Z` | `636` | **`-47`** / `-47900` | **`genesis`** | NONE |
| `WMAP` | WMAP / 威尔金森探测器 | NASA | `2001-027A` | `26859` | `2001-06-30T19:46:46Z` | `840` | **`-165`** (`2001–2009`) | NONE | NONE |
| `SPITZER` | Spitzer / 斯皮策望远镜 | NASA / JPL | `2003-038A` | `27871` | `2003-08-25T05:35:39Z` | `950` | **`-79`** (`2003–2100+`) | **`spitzer`** | NONE |
| `STEREO_A` | STEREO-A (Ahead) | NASA | `2006-047A` | `29510` | `2006-10-26T00:52:00Z` | `620` | **`-234`** (`2006–2027`) | **`stereoa`** | `STEREO-A_merged.bsp` |
| `STEREO_B` | STEREO-B (Behind) | NASA | `2006-047B` | `29511` | `2006-10-26T00:52:00Z` | `620` | **`-235`** (`2006–2024`) | **`stereob`** | NONE |

### 关键轨道要素与质量补充
- **`PIONEER_5`**: `0.806 × 0.992 AU`, `i=3.35°`, `P=311.6 d`. Last signal `1960-06-26`.
- **`PIONEER_6`**: `0.814 × 0.985 AU`, `i=0.17°`, `P=311 d`. Last contact `2000-12-08`.
- **`PIONEER_7`**: `1.01 × 1.12 AU`, `i=0.098°`, `P=402.9 d`. Last track `1995-03-31`.
- **`PIONEER_8`**: `0.992 × 1.088 AU`, `i=0.057°`, `P=387.5 d`. Last contact `1996-08-22`.
- **`PIONEER_9`**: `0.75 × 0.99 AU`, `i=0.086°`, `P=297.6 d`. Last contact `1983-05-19`.
- **`HELIOS_1` / `HELIOS_2`**: `0.31 × 0.99 AU` (`P=190.15 d`) / `0.29 × 0.98 AU` (`P=185.6 d`).
- **`ULYSSES`**: `371 kg` wet (`33.5 kg` N₂H₄). Jupiter GA Feb 1992 → `1.35 × 5.40 AU`, `i=79.11°`, `P=6.2 yr`. EOM `2009-06-30`.
- **`WIND`**: `1,250 kg` wet / `950 kg` dry / `300 kg` prop. Double lunar swingby (1994–2004) → Sun–Earth L1 Lissajous (**active 2026**).
- **`SOHO`**: `1,864 kg` wet / `251 kg` N₂H₄, 16× `4.5 N`. Sun–Earth L1 halo (`206,448×668,672 km`, `~178 d`; **active 2026**).
- **`ACE`**: `757 kg` wet / `562 kg` dry / `195 kg` N₂H₄. Sun–Earth L1 Lissajous (**active 2026**; use SSCWeb for 1997–2006!).
- **`GENESIS`**: `636 kg` wet / `494 kg` dry / `142 kg` N₂H₄. L1 insertion `2001-11-16`, SRC return `2004-09-08T15:58Z`, bus heliocentric `2004-11-06`.
- **`WMAP`**: `840 kg` wet / `763 kg` dry / `77 kg` N₂H₄. L2 Lissajous Oct 2001 → EOM `2010-08-19`.
- **`SPITZER`**: `950 kg` wet / `884 kg` dry / `66 kg` (He + N₂). Earth-trailing `1.003×1.026 AU`, `P=373.2 d`; EOM `2020-01-30T22:30Z`.
- **`STEREO_A` / `STEREO_B`**: `620 kg` wet / `547 kg` dry / `73 kg` N₂H₄ each. `P=346 d` (**active**) / `388 d` (lost `2014-10-01`, ended `2018-10-17`).

### UNVERIFIED / GAPS:
- Exact thruster thrust/`Isp` not published in checked primary docs for Pioneer 6–9, Helios 1–2, Ulysses, Wind, ACE, Genesis, WMAP, Spitzer, STEREO-A/B.
- `ACE` NTRS 20110022484 misprints `785 kg` "dry mass" (conflicts with Wikipedia `757 kg` wet / `562 kg` dry).
- `STEREO` launch minute discrepancy: `00:52Z` vs Horizons header `01:53Z`.
