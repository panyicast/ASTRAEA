# ASTRAEA 剩余 118 项深空任务调研档案总索引

- **生成日期**: `2026-12-21`
- **基准进度**: `MISSIONS_TODO.md` @ `e535290`（已完成 **108 / 226**，本次完成剩余 **118 / 226** 全部文献与星历调研）
- **目标归档目录**: `D:\Orbit\月球探测\papers\research\`

## 1. 覆盖范围总览

| 分册文件 | 任务组 | 覆盖任务数 | 主要结论 |
|---|---|---:|---|
| [lunar_china_early_soviet.md](lunar_china_early_soviet.md) | 中国与早期苏联探月（2018–2024 / 1959–1966） | 15 | 全部无公开 Horizons / NAIF SPK；共享 `KTDU-5A` 基准 |
| [lunar_soviet_mid_late.md](lunar_soviet_mid_late.md) | 苏联中后期及俄罗斯探月（1966–1976 / 2023） | 18 | 仅 `LUNA_25` 上面级 Fregat 有 Horizons `-9901492`；注意 `Luna 11/14` 半径与高度口径 |
| [lunar_us_early_hgs1.md](lunar_us_early_hgs1.md) | 美国早期探月与 HGS-1 商业救援（1959–1973 / 1997–1998） | 24 | `Explorer 33/35` 有 SPDF/SSCWeb；`HGS-1` 有 TLE 与 Ocampo 2005 论文；**切勿将 `-156` 误用作 Lunar Orbiter** |
| [lunar_modern_clps_intl.md](lunar_modern_clps_intl.md) | 现代 CLPS、Artemis I 立方星与国际探月（2019–2025） | 17 | `LUNAR_FLASHLIGHT (-164)`、`PEREGRINE_M1 (-244)`、`IM1_ODYSSEUS (-229)`、`LUNAR_TRAILBLAZER (NAIF -243)` |
| [mars_soviet_russian.md](mars_soviet_russian.md) | 苏联与俄罗斯火星任务（1962–2011） | 12 | 全部无公开 Horizons / NAIF SPK；`Phobos 1/2` 主发动机与 `Phobos 2` MOI 日期存在来源冲突 |
| [mars_us_early_classic.md](mars_us_early_classic.md) | 美国早期及经典火星任务（1964–1999） | 12 | `MARS_PATHFINDER` Horizons `-530`；`Viking 1/2`、`MGS`、`MCO`、`MPL` 均有完整 NAIF/PDS SPK |
| [mars_modern_us_japan.md](mars_modern_us_japan.md) | 美日现代火星任务（1998–2026） | 11 | **全部 11 项均有 JPL Horizons ID**（含 2025 发射 `ESCAPADE -9/-10` 与 2026-10-19 发射 `MMX -239`） |
| [solar_helio_early.md](solar_helio_early.md) | 早期太阳与日球层天文台（1960–2006） | 16 | 10 项有 Horizons ID，10 项有 SSCWeb ID，`HELIOS 1/2` 与 `PIONEER 6/8` 有 NAIF SPK |
| [solar_l1_l2_modern.md](solar_l1_l2_modern.md) | 现代 L1/L2 与太阳天文台（2009–2026） | 20 | 几乎全部有 Horizons ID（含 `JWST -170`、`PARKER_SOLAR_PROBE -96`、`ADITYA_L1 -156`、`IMAP -43`、`SWFO_L1 -231`、`CARRUTHERS -171`） |

> 注：以上分册按独立航天器条目共计 **145 条记录**（对应 `MISSIONS_TODO.md` 合并计数后的全部 **118 个未勾选任务**：月球 54、火星 37、太阳与深空天文台 27，无遗漏）。

## 2. 公开星历速查表（优先动力学重建批次）

| 优先级 | 类别 | `mission_id` | 权威星历来源 | ID / 目录 |
|---|---|---|---|---|
| **P0（直接校验）** | 火星现代美日 | `MER_A_SPIRIT` / `MER_B_OPPORTUNITY` | JPL Horizons | `-254` / `-253` |
| **P0（直接校验）** | 火星现代美日 | `PHOENIX` / `MSL_CURIOSITY` / `INSIGHT` | JPL Horizons | `-84` / `-76` / `-189` |
| **P0（直接校验）** | 火星现代美日 | `MARCO_A_WALLE` / `MARCO_B_EVA` | JPL Horizons + PDS4 | `-65` / `-66` |
| **P0（直接校验）** | 火星现代美日 | `ESCAPADE_BLUE` / `ESCAPADE_GOLD` / `MMX` | JPL Horizons | `-9` / `-10` / `-239` |
| **P0（直接校验）** | 火星现代美日 | `NOZOMI_PLANET_B` | JPL Horizons (planning) + NAIF | `-178` / `NOZOMI/` |
| **P0（直接校验）** | 火星美国经典 | `MARS_PATHFINDER` | JPL Horizons + NAIF | `-530` / `MPF/MPSP_0001` |
| **P0（直接校验）** | 火星美国经典 | `VIKING_1` / `VIKING_2` / `MGS` / `MCO` / `MPL` | NAIF / PDS SPK | `VIKING/`, `mgsp_1000/`, `MCO/`, `MPL/` |
| **P0（直接校验）** | 现代太阳/L1-L2 | `KEPLER` / `HERSCHEL` / `PLANCK` / `GAIA` | JPL Horizons | `-227` / `-486` / `-489` / `-139479` |
| **P0（直接校验）** | 现代太阳/L1-L2 | `DSCOVR` / `LISA_PATHFINDER` / `TESS` | JPL Horizons | `-78` / `-141043` / `-95` |
| **P0（直接校验）** | 现代太阳/L1-L2 | `PARKER_SOLAR_PROBE` / `SOLAR_ORBITER` / `JWST` | JPL Horizons + NAIF/ESA SPICE | `-96` / `-144` / `-170` |
| **P0（直接校验）** | 现代太阳/L1-L2 | `BIOSENTINEL` / `EUCLID` / `ADITYA_L1` | JPL Horizons | `-70007` / `-680` / `-156` |
| **P0（直接校验）** | 现代太阳/L1-L2 | `IMAP` / `SWFO_L1` / `CARRUTHERS` | JPL Horizons | `-43` / `-231` / `-171` |
| **P0（直接校验）** | 早期太阳/日球 | `ULYSSES` / `WIND` / `SOHO` / `ACE` / `GENESIS` / `WMAP` / `SPITZER` / `STEREO_A` / `STEREO_B` | JPL Horizons + SSCWeb | `-55`, `-8`, `-21`, `-92`, `-47`, `-165`, `-79`, `-234`, `-235` |
| **P0（直接校验）** | 早期太阳/日球 | `PIONEER_6` / `PIONEER_8` / `HELIOS_1` / `HELIOS_2` | NAIF SPK (+ Horizons/SSCWeb) | `-6`, `-20`, `HELIOS/` |
| **P1（部分公开）** | 现代探月 | `LUNAR_FLASHLIGHT` / `PEREGRINE_M1` / `IM1_ODYSSEUS` / `LUNAR_TRAILBLAZER` | JPL Horizons / NAIF | `-164` / `-244` / `-229` / `NAIF -243` |
| **P1（部分公开）** | 早期探月 | `EXPLORER_33` / `EXPLORER_35` | NASA SPDF / SSCWeb | `A-IMP D` / `A-IMP E` |
| **P2（历史弹道重建）** | 探月/火星历史 | 苏联 `Luna 1–25`、`Zond 2–8`、`Mars 1–7`、`Phobos 1–2`、`Mars 96`、`Phobos-Grunt`、美国 `Ranger 3–9`、`Surveyor 1–7`、`Lunar Orbiter 1–5`、`Mariner 3–9` | 无公开 SPK，按文献/历元射击重建 | 见各分册 |

## 3. 动力学波次推进建议

1. **Mars Wave 1（现代与经典高确定度，16 颗）**：先打通 `MER-A/B`、`Phoenix`、`MSL`、`InSight`、`MarCO-A/B`、`ESCAPADE Blue/Gold`、`Nozomi`、`MMX`、`Mars Pathfinder`，以及带完整 NAIF SPK 的 `Viking 1/2`、`MGS`、`MCO`、`MPL`。
2. **Solar/L1-L2 Wave 1（现代 Horizons 全覆盖，18+ 颗）**：`PSP`、`Solar Orbiter`、`JWST`、`TESS`、`Euclid`、`Gaia`、`Herschel`、`Planck`、`Kepler`、`DSCOVR`、`LISA Pathfinder`、`Aditya-L1`、`IMAP`、`SWFO-L1`、`Carruthers`、`BioSentinel`、`Roman`（待官方 SPK 核实）。
3. **Solar/Helio Wave 2（经典日球层，16 颗）**：`Ulysses`、`Wind`、`SOHO`、`ACE`、`Genesis`、`WMAP`、`Spitzer`、`STEREO-A/B`、`Helios 1/2`、`Pioneer 5–9`。
4. **Lunar Modern & Commercial Wave（17 颗）**：先做有 Horizons/NAIF ID 的 `Lunar Flashlight`、`Peregrine M1`、`IM-1 Odysseus`、`Lunar Trailblazer`，再做 `Blue Ghost M1`、`IM-2 Athena`、`Beresheet`、`Chandrayaan-2`、`Hakuto-R M1/M2`、Artemis I 立方星与 `Longjiang-1/2`、`Tiandu-1/2`。
5. **Historical Reconstruction Wave（苏联/美国早期探月与火星）**：`Mariner 3–9`、`Mars 1–7`、`Phobos 1/2`、`Mars 96`、`Phobos-Grunt`、`Pioneer 4`、`Ranger 3–9`、`Surveyor 1–7`、`Lunar Orbiter 1–5`、`Explorer 33/35/49`、`HGS-1`、`Luna 1–25`、`Zond 3–8`。

## 4. 关键勘误与注意点

- **NAIF `-156` 归属**：`-156` 是 **`ADITYA_L1`**，绝非 Lunar Orbiter！
- **`Luna 11 / 14` 与 `Lunar Orbiter 3 / 4` 轨道参数**：Wikipedia 信息框混用了月心半径（radii）而非月面高度（alt），入库 HPOP 前必须减去 $R_M = 1,737.4\text{ km}$ 复核。
- **`Phobos 1/2` 发动机与 `Phobos 2` MOI 日期**：存在 `KTDU-425A` vs `S5.92` 归属差异，以及 `1989-01-29T12:55Z` vs `1989-01-21` 冲突。
- **`Luna 24` / `Luna 22` / `Luna 16` 发射日期**：NSSDCA 索引页存在把 LOI 当成发射日期的错误，已以 launchlog / RSW 为准。
- **`OMOTENASHI` / `Hakuto-R M1` / `Hakuto-R M2` / `Carruthers` / `Nancy Grace Roman`**：主会话已补充核实截断段落关键字段并写入对应分册。
