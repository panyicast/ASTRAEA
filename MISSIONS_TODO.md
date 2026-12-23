# ASTRAEA · 星槎纪年 — 人类已发射地外航天任务轨道重构总表与待办事项 (MISSIONS_TODO)

> **统计口径**：收录人类自 1958 年至 **2026 年 12 月** 已实际发射、进入地月转移/日心转移/拉格朗日点或深空轨道的主要地外航天任务（不含发射段即损毁、未能入轨的早期试验任务；若任务在入轨后发生故障但仍形成显著地外转移轨道，如阿波罗 13 号、DRO-A/B、Peregrine M1、Luna 25、Odin 等，均予收录）。
>
> **状态说明**：
> - `[x]` 已在 `hpop/` 中完成统一高精度动力学重构与轨迹导出
> - `[ ]` 待文献建档、参数核验、HPOP 重构及接入 3D WebUI

---

## 进度总览

统计截止 2026-12-23，任务总数 252，已重构 252，待重构 0。

| 类别 | 任务范围 | 已完成 | 待重构 | 阶段优先级 |
| --- | --- | :---: | :---: | :---: |
| 一、月球探测 | 中 / 美 / 俄(苏) / 日 / 欧 / 印 / 以 / 韩 / 阿联酋 | 110 | 0 | **P0**（已全覆盖：中/美/苏俄/国际 110/110 全清零！） |
| 二、火星探测 | 美 / 俄(苏) / 欧 / 日 / 印 / 中 / 阿联酋 | 44 | 0 | **P1**（已全覆盖：美/苏/俄/欧/日/印/中/阿联酋全清零！） |
| 三、金星探测 | 俄(苏) / 美 / 欧 / 日 | 28 | 0 | **P2**（已全覆盖：美欧日 9 项 + 苏联全部 19 项） |
| 四、水星探测 | 美 / 欧日 | 3 | 0 | **P2**（已全覆盖） |
| 五、外行星与星际 | 木星 / 土星 / 天王星 / 海王星 / 冥王星 / 星际 | 10 | 0 | **P2**（已全覆盖） |
| 六、小天体探测 | 小行星 / 彗星 / 矮行星 | 22 | 0 | **P2**（已全覆盖：全部 22 项完成，含 7 项 7D SEP） |
| 七、太阳与深空天文台 | 近日探测 / 日地 L1 & L2 / 日心与地月共振轨道 | 35 | 0 | **P3**（已全覆盖：全部 35 项独立任务 ID 完成！） |
| **合计** | **人类主要已发射地外任务** | **252** | **0** | **100% 全图谱满编达成！** |

---

## 一、月球探测任务 (Lunar Missions)

### 1.1 中国探月任务 (CNSA / CAS)
- [x] **嫦娥一号 (Chang'e-1)** — 2007 | 调相转移 + 200 km 极轨圆轨道 + 受控撞月 (`01_CE1`)
- [x] **嫦娥二号 (Chang'e-2)** — 2010 | 直接地月转移 + 环月 + 日地 L2 + 4179 图塔蒂斯小行星飞越 (`02_CE2`)
- [x] **嫦娥三号 (Chang'e-3)** — 2013 | 直接转移 + 虹湾软着陆 (`03_CE3`)
- [x] **嫦娥五号 T1 (Chang'e-5T1)** — 2014 | 自由返回 + 半弹道跳跃式再入 + 服务舱地月 L2 + 搭载德国 OHB 4M 商业探月载荷 (`04_CE5T1`)
- [x] **鹊桥号 (Queqiao)** — 2018 | 月球借力转移 + 地月 L2 Halo 中继轨道 (`05_Queqiao`)
- [x] **龙江一号 / 二号 (Longjiang-1 / 2)** — 2018 | 鹊桥搭载微卫星，龙江二号环月大椭圆轨道与受控撞月 (`LONGJIANG_1`, `LONGJIANG_2`)
- [x] **嫦娥四号 (Chang'e-4)** — 2018 | 月背冯·卡门撞击坑软着陆 (`06_CE4`)
- [x] **嫦娥五号 (Chang'e-5)** — 2020 | 月球采样返回 + 环月交会对接 + 月地返回 (`07_CE5`)
- [x] **DRO-A / DRO-B** — 2024 | 发射异常轨道抢救 + 远距离逆行轨道 (DRO) 入轨 (`08_DRO_AB`)
- [x] **鹊桥二号 (Queqiao-2)** — 2024 | 24 小时环月大椭圆冻结轨道 (ELFO) (`09_Queqiao2`)
- [x] **天都一号 / 二号 (Tiandu-1 / 2)** — 2024 | 鹊桥二号搭载通导技术试验双星环月编队 (`TIANDU_1`, `TIANDU_2`)
- [x] **嫦娥六号 (Chang'e-6)** — 2024 | 月背逆行环月 + 采样返回 + 搭载巴基斯坦 ICUBE-Q (`10_CE6`)

### 1.2 美国阿波罗载人探月 (NASA Apollo)
- [x] **Apollo 8** — 1968 | 人类首次载人环月 (`APOLLO_08`)
- [x] **Apollo 10** — 1969 | 载人环月与登月舱近月演练 (`APOLLO_10`)
- [x] **Apollo 11** — 1969 | 人类首次载人登月 (`APOLLO_11`)
- [x] **Apollo 12** — 1969 | 精准登月 (`APOLLO_12`)
- [x] **Apollo 13** — 1970 | 自由返回 + PC+2 登月舱下降发动机应急返航 (`APOLLO_13`)
- [x] **Apollo 14** — 1971 | 弗拉·毛罗高地登月 (`APOLLO_14`)
- [x] **Apollo 15** — 1971 | 哈德利溪 J 任务 + 子卫星 PFS-1 (`APOLLO_15`)
- [x] **Apollo 16** — 1972 | 笛卡尔高地登月 + 子卫星 PFS-2 (`APOLLO_16`)
- [x] **Apollo 17** — 1972 | 陶拉斯-利特罗峡谷阿波罗收官任务 (`APOLLO_17`)

### 1.3 苏联 / 俄罗斯月球任务 (USSR / Roscosmos)
- [x] **Luna 1 (月球 1 号)** — 1959 | 人类首次飞越月球并进入日心轨道 (`LUNA_1`)
- [x] **Luna 2 (月球 2 号)** — 1959 | 人类首个撞击月面探测器 (`LUNA_2`)
- [x] **Luna 3 (月球 3 号)** — 1959 | 人类首次绕飞月背并回传月背影像 (`LUNA_3`)
- [x] **Luna 4 ~ 8 (月球 4–8 号)** — 1963–1965 | 早期软着陆试验系列（飞越/硬着陆） (`LUNA_4`, `LUNA_5`, `LUNA_6`, `LUNA_7`, `LUNA_8`)
- [x] **Zond 3 (探测器 3 号)** — 1965 | 月球飞越成像并进入日心轨道 (`ZOND_3`)
- [x] **Luna 9 (月球 9 号)** — 1966 | 人类首次月面软着陆 (`LUNA_9`)
- [x] **Luna 10 (月球 10 号)** — 1966 | 人类首颗环月人造卫星 (`LUNA_10`)
- [x] **Luna 11 / 12 / 14** — 1966–1968 | 环月科学探测与通信试验轨道器 (`LUNA_11`, `LUNA_12`, `LUNA_14`)
- [x] **Luna 13** — 1966 | 风暴洋软着陆 (`LUNA_13`)
- [x] **Zond 4 (探测器 4 号)** — 1968 | 载人登月飞船 (7K-L1) 首次无人深空地月距离级飞行与返航试验 (`ZOND_4`)
- [x] **Zond 5 / 6 / 7 / 8 (探测器 5–8 号)** — 1968–1970 | 绕月自由返回与再入试验 (`ZOND_5`, `ZOND_6`, `ZOND_7`, `ZOND_8`)
- [x] **Luna 15** — 1969 | 环月与着陆尝试（与阿波罗 11 号同期） (`LUNA_15`)
- [x] **Luna 16 / 20 / 24** — 1970 / 1972 / 1976 | 苏联三次无人月球采样返回 (`LUNA_16`, `LUNA_20`, `LUNA_24`)
- [x] **Luna 17 / 21** — 1970 / 1973 | 月球车 1 号 / 2 号 (Lunokhod 1/2) 软着陆 (`LUNA_17`, `LUNA_21`)
- [x] **Luna 19 / 22** — 1971 / 1974 | 环月重型轨道器 (`LUNA_19`, `LUNA_22`)
- [x] **Luna 25 (月球 25 号)** — 2023 | 俄罗斯重返月球任务（近月降轨异常撞月） (`LUNA_25`)

### 1.4 美国无人月球任务、Artemis 与 CLPS (NASA / Commercial)
- [x] **Pioneer 4 (先驱者 4 号)** — 1959 | 美国首次月球飞越进入日心轨道 (`PIONEER_4`)
- [x] **Ranger 3 / 4 / 5 / 6 / 7 / 8 / 9 (徘徊者系列)** — 1962–1965 | 直接转移撞月成像系列 (`RANGER_3`, `RANGER_4`, `RANGER_5`, `RANGER_6`, `RANGER_7`, `RANGER_8`, `RANGER_9`)
- [x] **Surveyor 1 / 2 / 3 / 4 / 5 / 6 / 7 (勘测者系列)** — 1966–1968 | 美国软着陆验证系列 (`SURVEYOR_1`, `SURVEYOR_2`, `SURVEYOR_3`, `SURVEYOR_4`, `SURVEYOR_5`, `SURVEYOR_6`, `SURVEYOR_7`)
- [x] **Lunar Orbiter 1 / 2 / 3 / 4 / 5 (月球轨道器 1–5 号)** — 1966–1967 | 阿波罗着陆区全月测绘 (`LUNAR_ORBITER_1`, `LUNAR_ORBITER_2`, `LUNAR_ORBITER_3`, `LUNAR_ORBITER_4`, `LUNAR_ORBITER_5`)
- [x] **Explorer 33 (IMP-D / AIMP-1)** — 1966 | 原定环月轨道器，注入速度偏高转入远地点超越月球轨道的超高椭圆地月空间轨道 (`EXPLORER_33`)
- [x] **Explorer 35 (IMP-E) & Explorer 49 (RAE-B)** — 1967 / 1973 | 环月磁层与射电天文卫星 (`EXPLORER_35`, `EXPLORER_49`)
- [x] **Clementine (克莱门汀号)** — 1994 | 多圈调相入极轨 + 环月多光谱测绘 + 离月 (`CLEMENTINE`)
- [x] **HGS-1 / AsiaSat 3 (PAS-22, 商业)** — 1997–1998 | 上面级故障滞留大倾角 GTO 后，借两次月球引力借力（近月 6,200 km / 34,300 km）成功抢救入 GEO，人类首个飞越月球的商业航天器 (`HGS_1`)
- [x] **Lunar Prospector (月球勘探者)** — 1998 | 100 km / 40 km / 30 km 低极轨探测与南极撞月 (`LUNAR_PROSPECTOR`)
- [x] **LRO & LCROSS** — 2009 | 50 km 极轨测绘 + 摆动飞越撞击南极陨石坑 (`LRO`, `LCROSS`)
- [x] **ARTEMIS P1 / P2 (THEMIS-B/C)** — 2010–2011 | 首个进入地月 L1/L2 丽莎如轨道与环月赤道轨的复用任务 (`ARTEMIS_P1`, `ARTEMIS_P2`)
- [x] **GRAIL (Ebb & Flow)** — 2011 | 日地弱稳定边界 (WSB) 低能弹道转移 + 双星重力测绘编队 (`GRAIL`, `GRAIL_Flow`)
- [x] **LADEE** — 2013 | 3.5 圈调相转移 + 近月赤道逆行超低轨 + 月背撞击 (`LADEE`)
- [x] **CAPSTONE** — 2022 | 弹道月球转移 (BLT) + 9:2 同步近直线晕轨道 (NRHO) 探路者 (`CAPSTONE`)
- [x] **Artemis I (Orion + 10 颗深空立方星)** — 2022 | 猎户座无人远距离逆行轨道 (DRO) 往返飞行 (`ARTEMIS_1`)
- [x] **Lunar IceCube / LunaH-Map / LunIR / ArgoMoon / Team Miles (美国 / 意大利)** — 2022 | Artemis I 搭载的其余 5 颗地月空间 6U 立方星（含意大利 ASI ArgoMoon 成像与月球飞越探测） (`LUNAR_ICECUBE`, `LUNAH_MAP`, `LUNIR`, `ARGOMOON`, `TEAM_MILES`)
- [x] **Lunar Flashlight (月球手电筒, NASA / JPL)** — 2022 | 随 Hakuto-R M1 同箭发射的 6U 探月水冰立方星（推进故障未能环月，2023-05 飞越地球进入日心轨道） (`LUNAR_FLASHLIGHT`)
- [x] **Peregrine Mission One (Astrobotic)** — 2024 | CLPS 首飞（推进剂泄漏后受控再入地球） (`PEREGRINE_M1`)
- [x] **IM-1 Odysseus (Intuitive Machines)** — 2024 | 首次商业月面软着陆（侧倾着陆） (`IM1_ODYSSEUS`)
- [x] **Blue Ghost Mission 1 (Firefly)** — 2025 | 危海完美商业月面软着陆与完整月昼运行 (`BLUE_GHOST_M1`)
- [x] **IM-2 Athena (Intuitive Machines)** — 2025 | 月球南极 Mons Mouton 软着陆（侧倾） (`IM2_ATHENA`)
- [x] **Lunar Trailblazer (NASA)** — 2025 | IM-2 搭载低能转移水冰探测轨道器（入轨后失联） (`LUNAR_TRAILBLAZER`)
- [x] **Artemis II (NASA, 载人)** — 2026 | 4 名宇航员猎户座载人绕月飞越并安全返回地球 (`ARTEMIS_2`)

### 1.5 日本、欧洲、印度、以色列、韩国、阿联酋月球任务
- [x] **Hiten (飞天号 / MUSES-A, 日本)** — 1990 | 人类首次弱稳定边界 (WSB) 弹道月球捕获 + 羽衣号 + 撞月 (`HITEN`, `HITEN_Hagoromo`)
- [x] **SMART-1 (欧洲 ESA)** — 2003 | 人类首次太阳能电推 (SEP) 68 mN 霍尔推力螺旋转移 + 极轨 + 撞月 (`SMART_1`)
- [x] **Kaguya (辉夜姬 / SELENE, 日本)** — 2007 | 2.5 圈调相转移 + 100/50 km 极轨 + Okina/Ouna 子卫星 + 撞月 (`KAGUYA`, `KAGUYA_Okina`, `KAGUYA_Ouna`)
- [x] **Chandrayaan-1 (月船一号, 印度)** — 2008 | 多圈近地点变轨调相 + 100/200 km 极轨 + MIP 撞击器 (`CHANDRAYAAN_1`)
- [x] **Beresheet (创世纪号, 以色列)** — 2019 | 多圈调相转移 + 商业月面着陆尝试 (`BERESHEET`)
- [x] **Chandrayaan-2 (月船二号, 印度)** — 2019 | 轨道器长期在轨 + Vikram 着陆器尝试 (`CHANDRAYAAN_2`)
- [x] **Danuri (KPLO 赏月号, 韩国)** — 2022 | 弱稳定边界弹道月球转移 (BLT) + 100 km 极轨 (`DANURI`)
- [x] **EQUULEUS & OMOTENASHI (日本)** — 2022 | Artemis I 搭载 6U 立方星（地月 L2 转移 / 半硬着陆尝试） (`EQUULEUS`, `OMOTENASHI`)
- [x] **Hakuto-R M1 & Rashid Rover (日本 ispace / 阿联酋)** — 2022 | 低能弹道转移 + 商业着陆尝试 (`HAKUTO_R_M1`)
- [x] **Chandrayaan-3 (月船三号, 印度)** — 2023 | 月球南极高纬度软着陆 + 推进舱返回地球高轨试验 (`CHANDRAYAAN_3`, `CHANDRAYAAN_3_PM`)
- [x] **SLIM (日本 JAXA)** — 2023 | 月球借力弱稳定边界转移 + 15×600 km 降轨 + 精准软着陆 (`SLIM`)
- [x] **Hakuto-R M2 Resilience (日本 ispace)** — 2025 | 低能弹道转移与冷海着陆尝试 (`HAKUTO_R_M2`)

---

## 二、火星探测任务 (Mars Missions)

### 2.1 苏联 / 俄罗斯火星任务
- [x] **Mars 1 (火星 1 号)** — 1962 | 人类首个火星飞越探测器（途中失联，1963-06-19 静默飞越 ~193,000 km） (`MARS_1`)
- [x] **Zond 2 (探测器 2 号)** — 1964 | 进入日心火星转移轨道（途中失联，1965-08-06 距火约 1,500 km 飞越） (`ZOND_2`)
- [x] **Mars 2 / 3 (火星 2/3 号)** — 1971 | 环火轨道器（1,380×24,940 km / 1,528×211,000 km）+ 首个到达火面与软着陆的着陆器 (`MARS_2`, `MARS_3`)
- [x] **Mars 4 / 5 / 6 / 7 (火星 4–7 号)** — 1973 | 编队飞越、环火（Mars 5: 1,760×32,586 km）与着陆任务群 (`MARS_4`, `MARS_5`, `MARS_6`, `MARS_7`)
- [x] **Phobos 1 / 2 (福波斯 1/2 号)** — 1988 | ADU S5.92 推进级，Phobos 2 环火捕获（850×79,750 km）与火卫一抵近探测 (`PHOBOS_1`, `PHOBOS_2`)
- [x] **Mars 96 / Phobos-Grunt** — 1996 / 2011 | 近地停泊轨发射/逃逸异常及大气衰减（含搭载中国萤火一号） (`MARS_96`, `PHOBOS_GRUNT`)

### 2.2 美国火星任务 (NASA)
- [x] **Mariner 3 (水手 3 号)** — 1964 | 水手 4 号姊妹星，整流罩未分离未能抵火但进入日心轨道 (`MARINER_3`)
- [x] **Mariner 4 (水手 4 号)** — 1964 | 人类首次成功飞越火星（9,846 km）并传回近景影像 (`MARINER_4`)
- [x] **Mariner 6 / 7 (水手 6/7 号)** — 1969 | 双星火星近距飞越（3,431 km / 3,430 km） (`MARINER_6`, `MARINER_7`)
- [x] **Mariner 9 (水手 9 号)** — 1971 | 人类首颗环绕另一颗行星的人造卫星（1,398×17,916 km → 1,650×16,860 km） (`MARINER_9`)
- [x] **Viking 1 / 2 (海盗 1/2 号)** — 1975 | 双环火轨道器 + 双着陆器 (`VIKING_1`, `VIKING_2`)
- [x] **Mars Observer (火星观察者)** — 1992 | 火星入轨前 3 天失联（1993-08-21）未捕获掠火入日心轨 (`MARS_OBSERVER`)
- [x] **Mars Global Surveyor (MGS)** — 1996 | 首次大规模应用火星大气制动 (Aerobraking) (`MARS_GLOBAL_SURVEYOR`)
- [x] **Mars Pathfinder (火星探路者 / Sojourner)** — 1996 | 直接进入着陆与首辆火星车 (`MARS_PATHFINDER`)
- [x] **Mars Climate Orbiter & Mars Polar Lander** — 1998–1999 | 经典导航/轨道案例 (`MARS_CLIMATE_ORBITER`, `MARS_POLAR_LANDER`)
- [x] **2001 Mars Odyssey (奥德赛号)** — 2001 | 18.6h 捕获 + 零推进剂大气制动螺旋 + 长期环火中继测绘轨道 (`MARS_ODYSSEY`)
- [x] **MER-A Spirit & MER-B Opportunity (勇气号 / 机遇号)** — 2003 | 双火星车直接进入 (`MER_A_SPIRIT`, `MER_B_OPPORTUNITY`)
- [x] **Mars Reconnaissance Orbiter (MRO)** — 2005 | 35.5h 捕获 + 零推进剂大气制动入太阳同步低轨 (`MRO`)
- [x] **Phoenix (凤凰号)** — 2007 | 火星北极平原着陆 (`PHOENIX`)
- [x] **MSL Curiosity (好奇号)** — 2011 | 空中吊车精确着陆 (`MSL_CURIOSITY`)
- [x] **MAVEN** — 2013 | 火星高层大气探测大椭圆轨道（34.8h 捕获 → PRM-1..3 → 4.54h 科学轨） (`MAVEN`)
- [x] **InSight & MarCO-A/B** — 2018 | 火星洞察号着陆器 + 人类首批星际立方星飞越中继 (`INSIGHT`, `MARCO_A_WALLE`, `MARCO_B_EVA`)
- [x] **Mars 2020 Perseverance & Ingenuity (毅力号 / 机智号)** — 2020 | 直接进入双曲线 EDL + 杰泽罗陨石坑精准着陆 (`MARS_2020`)
- [x] **ESCAPADE (Blue & Gold)** — 2025 | 新格伦号发射双星，先驻留日地 L2 附近再借地球引力弹弓于 2027 年抵火 (`ESCAPADE_BLUE`, `ESCAPADE_GOLD`)

### 2.3 欧洲、日本、印度、阿联酋、中国火星任务
- [x] **Nozomi (希望号, 日本)** — 1998 | 多次月球与地球借力地火转移（最终飞越火星） (`NOZOMI_PLANET_B`)
- [x] **Mars Express & Beagle 2 (欧洲 ESA)** — 2003 | 环火大椭圆极轨长期运行（小猎犬 2 号分离 + 10.3d 捕获 + 极轨变倾角 + 6.72h 科学轨） (`MARS_EXPRESS`)
- [x] **MOM Mangalyaan (曼加里安号, 印度)** — 2013 | 多圈地球调相加速 + 440 N LAM 捕获入 72.7h 环火大椭圆轨道 (`MOM`)
- [x] **ExoMars TGO & Schiaparelli (ESA / Roscosmos)** — 2016 | DSM-1 + 斯基亚帕雷利分离 + ORM + 4-sol MOI + 零推进剂大气制动 (`EXOMARS_TGO`)
- [x] **Hope / Al-Amal (希望号, 阿联酋)** — 2020 | 33.7h 捕获 + 远火点 TSM 升入 20,000×42,000 km 环火气象高轨 (`HOPE`)
- [x] **天问一号 (Tianwen-1, 中国)** — 2020 | 一步实现“绕、着、巡”（环绕器 + 祝融号 EDL 子分支 + 极轨遥感轨） (`TIANWEN_1`)
- [x] **MMX (Martian Moons eXploration, 日本 JAXA / CNES / DLR)** — 2026 | 2026-10-19 发射，赴火卫一准卫星轨道 (QSO) 采样返回 (`MMX`)

---

## 三、金星探测任务 (Venus Missions)

### 3.1 苏联金星任务
- [x] **Venera 1 (金星 1 号)** — 1961 | 1VA No. 2，人类首个行星际飞越探测器，~100,000 km 静默飞越金星 (`VENERA_1`)
- [x] **Zond 1 (探测器 1 号)** — 1964 | 3MV-1 No. 4，KDU-414 中途修正后 ~101,763 km 静默飞越金星 (`ZOND_1`)
- [x] **Venera 2 (金星 2 号)** — 1965 | 3MV-4 No. 4，取消修正免直瞄 ~23,950 km 静默飞越金星 (`VENERA_2`)
- [x] **Venera 3 (金星 3 号)** — 1965 | 3MV-3 No. 1，人类首个撞击另一颗行星的航天器（1966-03-01） (`VENERA_3`)
- [x] **Venera 4 (金星 4 号)** — 1967 | 1V No. 310，人类首次回传地外行星大气原位数据（93 min 至 ~26 km） (`VENERA_4`)
- [x] **Venera 5 (金星 5 号)** — 1969 | 2V No. 330，强化 405 kg 降落舱夜面大气探测（53 min 至 ~18 km） (`VENERA_5`)
- [x] **Venera 6 (金星 6 号)** — 1969 | 2V No. 331，双星协同夜面大气探测（51 min 至 27 bar） (`VENERA_6`)
- [x] **Venera 7 (金星 7 号)** — 1970 | 人类首次地外行星表面软着陆与 23 min 实测数据回传 (`VENERA_7`)
- [x] **Venera 8 (金星 8 号)** — 1972 | 3V No. 670，金星昼面首次软着陆与表面光照/岩性探测（50 min 11 s） (`VENERA_8`)
- [x] **Venera 9 (金星 9 号)** — 1975 | 首颗金星轨道器 (48.3 h) + 首张地外行星表面全景照片 (`VENERA_9`)
- [x] **Venera 10 (金星 10 号)** — 1975 | 第二颗金星轨道器 (48.8 h, 1,555×113,002 km) + 65 min 表面全景着陆 (`VENERA_10`)
- [x] **Venera 11 (金星 11 号)** — 1978 | 35,506 km 金星中继飞越 + 95 min 闪电探测着陆器 + 350 m/s Signe-2MZ1 日心变轨 (`VENERA_11`)
- [x] **Venera 12 (金星 12 号)** — 1978 | 35,609 km 金星中继飞越 + 110 min 表面续航着陆器 + 350 m/s Signe-2MZ1 日心变轨 (`VENERA_12`)
- [x] **Venera 13 (金星 13 号)** — 1981 | 36,574 km 金星中继飞越 + 127 min 首张金星彩色全景着陆器 (`VENERA_13`)
- [x] **Venera 14 (金星 14 号)** — 1981 | 36,577 km 金星中继飞越 + 57 min 拉斑玄武岩钻探彩色全景着陆器 (`VENERA_14`)
- [x] **Venera 15 (金星 15 号)** — 1983 | 首颗金星 Polyus-V 合成孔径雷达 24 h 极轨测绘器 (`VENERA_15`)
- [x] **Venera 16 (金星 16 号)** — 1983 | 双星协同 Polyus-V SAR 24.1 h 极轨测绘器 (1,028×66,028 km, 91.9°) (`VENERA_16`)
- [x] **Vega 1 (维加 1 号)** — 1984 | 金星着陆器与 54 km 热气球释放 + 引力借力 79.2 km/s 飞越哈雷彗星 (`VEGA_1`)
- [x] **Vega 2 (维加 2 号)** — 1984 | 金星着陆器与 54 km 热气球释放 + 29,550 km 金星借力 76.8 km/s 飞越哈雷彗星 (`VEGA_2`)

### 3.2 美国、欧洲、日本金星任务
- [x] **Mariner 2 (水手 2 号, 美国)** — 1962 | 人类首次成功行星际飞越 (`MARINER_2`)
- [x] **Mariner 5 (水手 5 号, 美国)** — 1967 | 金星近距无线电掩星飞越 (`MARINER_5`)
- [x] **Pioneer Venus 1 (Orbiter / Pioneer 12, 美国)** — 1978 | Star 24 固体 VOI + 14 年 24 小时极轨雷达科学轨道器 (`PIONEER_VENUS_1`)
- [x] **Pioneer Venus 2 (Multiprobe, 美国)** — 1978 | 1 大 3 小 4 路大气探头分时释放 + 母船 11.58 km/s 再入金星大气 (`PIONEER_VENUS_2`)
- [x] **Magellan (麦哲伦号, 美国)** — 1989 | 金星全球雷达测绘 + 大气制动先驱 (`MAGELLAN`)
- [x] **Venus Express (金星快车, 欧洲 ESA)** — 2005 | 24 小时极轨大椭圆环金星轨道 (`VENUS_EXPRESS`)
- [x] **Akatsuki (晓号, 日本 JAXA)** — 2010 | 入轨失败后绕日 5 年二次捕获进入金星赤道大椭圆轨 (`AKATSUKI`)
- [x] **IKAROS (伊卡洛斯号, 日本 JAXA)** — 2010 | 人类首个 14×14 m 星际太阳帆，光子推进飞越金星 (`IKAROS`)
- [x] **SHIN'EN / UNITEC-1 (深渊号, 日本 UNISEC)** — 2010 | 人类首颗高校深空微卫星，20 kg 无动力弹道赴金星日心转移 (`SHIN_EN`)

---

## 四、水星探测任务 (Mercury Missions)

- [x] **Mariner 10 (水手 10 号, 美国)** — 1973 | 人类首次利用金星引力借力实现三次水星飞越 (`MARINER_10`)
- [x] **MESSENGER (信使号, 美国)** — 2004 | 1 次地球 + 2 次金星 + 3 次水星借力，人类首颗水星轨道器 (`MESSENGER`)
- [x] **BepiColombo (欧洲 ESA / 日本 JAXA)** — 2018 | 太阳能电推 + 9 次行星借力（1 地 + 2 金 + 6 水）赴水星入轨 (`BEPICOLOMBO`)

---

## 五、外行星与星际探测任务 (Outer Planets & Interstellar)

- [x] **Pioneer 10 (先驱者 10 号, 美国)** — 1972 | 首次穿越小行星带并飞越木星，双曲线逃逸太阳系 (`PIONEER_10`)
- [x] **Pioneer 11 (先驱者 11 号, 美国)** — 1973 | 飞越木星并借力首次飞越土星，逃逸太阳系 (`PIONEER_11`)
- [x] **Voyager 1 (旅行者 1 号, 美国)** — 1977 | 木星 + 土星（泰坦）飞越，人类首个进入星际空间探测器 (`VOYAGER_1`)
- [x] **Voyager 2 (旅行者 2 号, 美国)** — 1977 | 唯一完成木/土/天/海四大巨行星“大巡游”的探测器 (`VOYAGER_2`)
- [x] **Galileo (伽利略号, 美国)** — 1989 | VEEGA（金-地-地）借力 + 951 Gaspra 飞越 + 首个木星轨道器与大气探测器 (`GALILEO`)
- [x] **Cassini-Huygens (卡西尼-惠更斯号, NASA / ESA / ASI)** — 1997 | VVEJGA 借力 + 13 年环土星轨道与泰坦着陆 (`CASSINI`)
- [x] **New Horizons (新视野号, 美国)** — 2006 | 木星借力 + 冥王星系统与柯伊伯带天体 Arrokoth 飞越 (`NEW_HORIZONS`)
- [x] **Juno (朱诺号, 美国)** — 2011 | ΔV-EGA 地球借力 (556 km) + 木星 53.5 天极轨大椭圆轨道 (`JUNO`)
- [x] **JUICE (木星冰月探测器, 欧洲 ESA)** — 2023 | 月-地双重借力 (LEGA) + 金星/地球借力赴木星 180 天捕获轨 (`JUICE`)
- [x] **Europa Clipper (欧罗巴快船, 美国)** — 2024 | 火星 + 地球借力（MEGA）赴木星 198.7 天捕获轨 (`EUROPA_CLIPPER`)

---

## 六、小行星、彗星与矮行星探测任务 (Small Bodies)

- [x] **ICE / ISEE-3 (美国)** — 1978 | 首个日地 L1 Halo 轨道器 + 月球借力改道首次飞越彗星 (21P/Giacobini-Zinner) (`ICE_ISEE3`)
- [x] **Sakigake (先驱号, 日本)** — 1985 | 日本首个深空探测器，飞越哈雷彗星 (`SAKIGAKE`)
- [x] **Suisei (彗星号, 日本)** — 1985 | 飞越哈雷彗星 (`SUISEI`)
- [x] **Giotto (乔托号, 欧洲 ESA)** — 1985 | 哈雷彗星近距飞越 + 地球借力飞越 26P 彗星 (`GIOTTO`)
- [x] **NEAR Shoemaker (美国)** — 1996 | 首次环绕并着陆近地小行星 (433 Eros) (`NEAR_SHOEMAKER`)
- [x] **Deep Space 1 (深空一号, 美国)** — 1998 | 离子电推验证，飞越小行星 9969 Braille 与 19P 彗星 (`DEEP_SPACE_1`)
- [x] **Stardust (星尘号, 美国)** — 1999 | 81P/Wild 2 彗星采样返回 + 拓展飞越坦普尔 1 号 (`STARDUST`)
- [x] **CONTOUR (美国)** — 2002 | 彗星核巡游任务（离轨变轨段解体，追踪 CONTOUR-A 碎片） (`CONTOUR`)
- [x] **Hayabusa (隼鸟号, 日本 JAXA)** — 2003 | 电推转移，人类首次小行星 (25143 Itokawa) 采样返回 (`HAYABUSA`)
- [x] **Rosetta & Philae (罗塞塔号, 欧洲 ESA)** — 2004 | 多次地/火借力，首次伴飞并着陆彗星 (67P) (`ROSETTA`)
- [x] **Deep Impact / EPOXI (深度撞击号, 美国)** — 2005 | 撞击坦普尔 1 号彗星 + 拓展飞越哈特雷 2 号 (`DEEP_IMPACT`)
- [x] **Dawn (黎明号, 美国)** — 2007 | 离子电推先后环绕灶神星 (Vesta) 与谷神星 (Ceres) (`DAWN`)
- [x] **Hayabusa2 (隼鸟二号, 日本 JAXA)** — 2014 | 龙宫 (Ryugu) 采样返回 + 2026-07 拓展飞越 98943 鸟船 (Torifune) (`HAYABUSA2`)
- [x] **PROCYON (日本 JAXA / 东京大学)** — 2014 | 隼鸟二号同箭发射进入日心轨道，原定飞越近地小行星 2000 DP107（离子推进故障未能飞越，完成地冕与 67P 彗星紫外成像；同箭日心轨试验星含 Shin'en-2 / DESPATCH） (`PROCYON`)
- [x] **OSIRIS-REx / OSIRIS-APEX (美国)** — 2016 | 贝努 (Bennu) 采样返回 + 拓展赴阿波菲斯 (Apophis) (`OSIRIS_REX`)
- [x] **Lucy (露西号, 美国)** — 2021 | 地球借力巡游木星特洛伊小行星群（已飞越 Dinkinesh、Donaldjohanson） (`LUCY`)
- [x] **DART & LICIACube (NASA / ASI)** — 2021 | 人类首次行星防御动能撞击双小行星系统 (Dimorphos) (`DART`)
- [x] **NEA Scout (美国 NASA)** — 2022 | Artemis I 搭载 6U 太阳帆近地小行星飞越器（目标 2020 GE，分离后失联） (`NEA_SCOUT`)
- [x] **Psyche (灵神星号, 美国)** — 2023 | 太阳能电推 + 火星借力赴金属小行星 16 Psyche (`PSYCHE`)
- [x] **Hera (含 Milani & Juventas 立方星, 欧洲 ESA)** — 2024 | 火星借力，已于 2026 年底抵达 Didymos/Dimorphos 评估 DART 撞击效果 (`HERA`)
- [x] **Odin (AstroForge, 美国商业)** — 2025 | IM-2 搭载商业近地小行星飞越探测器（离地后失联） (`ODIN`)
- [x] **天问二号 (Tianwen-2, 中国 CNSA)** — 2025 | 2025-05-28 发射，2026-07 抵达 469219 振荡天星并于 2026-12 完成采样，后续赴 311P 主带彗星 (`TIANWEN_2`)

> **跨类别交叉索引（已收录于其它章节，此处不重复计数）**：`嫦娥二号`（第 1 部分，飞越 4179 图塔蒂斯）、`Vega 1 / 2`（第 3 部分，金星后飞越哈雷彗星）、`Galileo`（第 5 部分，顺路飞越 951 Gaspra 与 243 Ida）、`Cassini-Huygens`（第 5 部分，远距飞越 2685 Masursky）、`New Horizons`（第 5 部分，飞越 132524 APL 与柯伊伯带天体 Arrokoth）、`Clementine`（第 1 部分，原计划拓展飞越 1620 Geographos）。

---

## 七、太阳探测与日地拉格朗日点 / 日心空间天文台

> **口径说明**：本节收录进入**日心轨道、日地拉格朗日点（L1/L2）或受月球三体共振主导的深空天文台**（如借月球引力进入 2:1 月球共振高轨的 `TESS`），不含常规绕地球轨道运行的太阳与天文观测卫星（如 `SDO`、`Hinode`、`Yohkoh`、`IRIS`、`PROBA-3`、`PUNCH`、`SMILE`、中国 `羲和号 CHASE` / `夸父一号 ASO-S` 及 `Hubble`、`SPHEREx` 等）。

- [x] **Pioneer 5 / 6 / 7 / 8 / 9 (美国)** — 1960–1968 | 早期日心轨道空间天气监测网 (`PIONEER_5`, `PIONEER_6`, `PIONEER_7`, `PIONEER_8`, `PIONEER_9`)
- [x] **Helios 1 / 2 (西德 / 美国)** — 1974 / 1976 | 早期近日点 0.29 AU 太阳探测器 (`HELIOS_1`, `HELIOS_2`)
- [x] **Ulysses (尤利西斯号, ESA / NASA)** — 1990 | 木星引力借力甩出黄道面，人类首个太阳极轨探测器 (`ULYSSES`)
- [x] **Wind (美国)** — 1994 | 多次月球借力 + 日地 L1 太阳风监测 (`WIND`)
- [x] **SOHO (ESA / NASA)** — 1995 | 日地 L1 Halo 轨道太阳观测台 (`SOHO`)
- [x] **ACE (美国)** — 1997 | 日地 L1 丽莎如轨道 (`ACE`)
- [x] **Genesis (起源号, 美国)** — 2001 | 日地 L1 Halo 太阳风采样返回（低能流形返回轨道） (`GENESIS`)
- [x] **WMAP (美国)** — 2001 | 月球借力入日地 L2 轨道 (`WMAP`)
- [x] **Spitzer (斯皮策空间望远镜, 美国)** — 2003 | 地球尾随日心轨道 (Earth-trailing heliocentric) (`SPITZER`)
- [x] **STEREO-A / B (美国)** — 2006 | 月球借力进入超前/滞后地球的日心立体观测轨道 (`STEREO_A`, `STEREO_B`)
- [x] **Kepler (开普勒望远镜, 美国)** — 2009 | 地球尾随日心轨道 (`KEPLER`)
- [x] **Herschel & Planck (欧洲 ESA)** — 2009 | 日地 L2 红外与微波背景空间天文台 (`HERSCHEL`, `PLANCK`)
- [x] **Gaia (盖亚号, 欧洲 ESA)** — 2013 | 日地 L2 丽莎如轨道天体测量 (`GAIA`)
- [x] **DSCOVR (NOAA / NASA)** — 2015 | 日地 L1 丽莎如轨道 (`DSCOVR`)
- [x] **LISA Pathfinder (欧洲 ESA)** — 2015 | 螺旋变轨赴日地 L1 丽莎如轨道 (`LISA_PATHFINDER`)
- [x] **TESS (凌日系外行星巡天卫星, 美国 NASA)** — 2018 | 多次调相与月球引力借力进入 2:1 月球共振高椭圆轨道（13.7 天周期，远地点近地月距离） (`TESS`)
- [x] **Parker Solar Probe (帕克太阳探测器, 美国)** — 2018 | 7 次金星引力借力不断降低近日点至日冕层 (`PARKER_SOLAR_PROBE`)
- [x] **Spektr-RG (光谱-RG / SRG, 俄罗斯 / 德国)** — 2019 | 日地 L2 点 Halo 轨道 X 射线空间天文台 (`SPEKTR_RG`)
- [x] **Solar Orbiter (太阳轨道器, ESA / NASA)** — 2020 | 多次金星/地球借力抬升轨道倾角观测太阳两极 (`SOLAR_ORBITER`)
- [x] **JWST (詹姆斯·韦伯空间望远镜, NASA / ESA / CSA)** — 2021 | 精准入日地 L2 大振幅 Halo 轨道 (`JWST`)
- [x] **BioSentinel & CuSP (美国 NASA)** — 2022 | Artemis I 搭载 6U 深空立方星（BioSentinel 日心轨道辐射生物探测；CuSP 太阳粒子监测，分离后失联） (`BIOSENTINEL`, `CUSP`)
- [x] **Euclid (欧几里得望远镜, 欧洲 ESA)** — 2023 | 日地 L2 Halo 轨道 (`EUCLID`)
- [x] **Aditya-L1 (印度 ISRO)** — 2023 | 地球多圈调相 + 日地 L1 Halo 轨道 (`ADITYA_L1`)
- [x] **IMAP (+ SWFO-L1 / SOLAR-1 & Carruthers, NASA / NOAA)** — 2025 | 2025-09-24 发射赴日地 L1 轨道（SWFO-L1 于 2026-06 更名为 SOLAR-1 投入业务运行） (`IMAP`, `SWFO_L1`, `CARRUTHERS`)
- [x] **Nancy Grace Roman Space Telescope (罗曼空间望远镜, 美国 NASA)** — 2026 | 2026-08-30 发射，2026-12-08 进入日地 L2 准 Halo 轨道 (`ROMAN`)

> **跨类别交叉索引**：`ICE / ISEE-3`（第 6 部分，首个日地 L1 Halo 轨道器）、`嫦娥二号`（第 1 部分，曾驻留日地 L2）、`嫦娥五号轨道器`（第 1 部分，2021-03 赴日地 L1 Halo 轨）、`嫦娥六号轨道器`（第 1 部分，2024-09 赴日地 L2 Halo 轨）、`ESCAPADE`（第 2 部分，先驻留日地 L2 附近再借地球弹弓赴火星）。

---

## 八、核心引擎与 3D WebUI 平台待办 (Platform & WebUI Backlog)

- [x] **动力学引擎行星际扩展（火星首期已上线）**：支持日心 ICRF / 火心 MCI / 地心 EME2000 切换、`DE440s` 日心与火心样条星历、火星 GMM-3 8×8 Pines 球谐引力场、IAU 2015 火星自转与平滑大气阻力模型（后续可扩展至金星/外行星）
- [x] **已有探月任务全生命周期仿真扩展（遵循“有文献/实测数据即持续仿真”原则）**：已完成 6 项核心探月任务的全生命周期 HPOP 仿真重构与 `audit_trajectory.py` 物理审计（零穿地/零穿月、严格干重约束）：DRO-A/B（长期 DRO 驻留 + 2024-08-28 分离及 2025 年地月 3:2 共振/L3-L4-L5 巡游）、嫦娥一号（16 个月环月与受控撞月）、嫦娥二号（日地 L2 与 4179 图塔蒂斯飞越）、嫦娥五号 T1 服务舱（地月 L2 拓展）、嫦娥五号（月地返回 + 5,000 km 轨返分离 + 近地点 Oberth 与日地 L1 168 天 Halo 轨 `1.44–1.56M km` + 低能量 SEL1→DRO `75.9–129.8k km` 30 天绕飞，总 $\Delta v = 6372.3\text{ m/s}$、末重 `856.1 kg >= 850 kg` 干重、`converged=True`）、嫦娥六号（月地返回 + 日地 L2 拓展）
- [x] **低推力与多体借力求解器**：已上线 7D 连续低推力太阳能电推（SEP）弧段求解器与多行星引力借力序列求解（已完成 SMART-1、Deep Space 1 及 Cassini / JUICE / Rosetta / Lucy 实测验证）
- [x] **统一前端数据导出管线**：从 `hpop/outputs/` 自动生成符合 `AGENTS.md` 契约的轻量化 WebUI 任务包 JSON（轨迹分段采样 + 机动明细 + 实时遥测 + 历史偏差对照 + 文献溯源）（`webui/build_data.py`）
- [x] **3D WebUI 建设 (`webui/`)**：
  - [x] 星槎纪年四视图（序章、探索纪年、深空图谱、任务档案），支持年代导航、双语检索、移动端回放与档案定位。
  - [x] 按七大探测目标独立浏览任务时间线，支持按年跳转、影像与列表切换、单项任务回放和档案直达。默认回放速率 0.1×。
  - [x] 3D 场景引擎（地心 EME2000 / 月心 LCI / 地月旋转系切换、真实尺度 / 可视尺度切换、NASA 地球/月球真实贴图与大气散射光晕）
  - [x] 交互时间轴与事件联动（倍速播放、分段跳转与显隐、有限推力点火点标注与悬停明细）
  - [x] 航天任务控制室风格工程数据面板（实时遥测、独立任务详细数据页、航天器档案、2D 工程曲线图、机动明细表、历史误差对照、参考文献链接）
  - [x] 首批上线：中国 10 次探月 + 阿波罗 9 次载人登月（共 19 个已完成任务）
- [x] **开源发布准备**：补齐根目录 `.gitignore`（排除 PDF 原文、`.venv`、大星历文件、日志与视频）、`LICENSE`、`CONTRIBUTING.md` 与中英双语 `README.md` / `README_EN.md`

### 下一轮 3D 深空图谱提升（2026-12-23）

> 目标：将深空图谱升级为可验证、可比较且适合沉浸式回放的航天任务控制中心。以下为待开发功能，独立于上文 252 项任务的收录统计。

- [ ] **P0｜轨道对比模式**：将原主轨、独立优化模型和同历元实际参考星历作为可分别开关的图层。原轨灰色虚线、优化轨青色实线、参考点琥珀色散点，图例同时标出线型，支持共同时间窗、同参考系和位置/速度残差图联动。接入 `webui/data/model_variants/index.json`，不拼接独立弧段、无参考数据时明确显示未验证、不作前端假算。**验收**：至少使用 Mars Odyssey、MAVEN 两项验证跨模型、阶段与参考系切换；误差与后端报告同源、超出覆盖范围的图层正确隐藏。
- [ ] **P0｜全局＋局部双视图**：全局主视图显示日心/全程转移轨迹，局部小窗聚焦目标天体的捕获、绕飞或科学轨道。双视图同步 UTC、播放、选择、机动跳转；局部可独立控制相机与尺度，有明确参考系和真实/可视尺度提示，移动端可折叠。**验收**：在地火转移与火星捕获等场景切换时无需手动调整全局尺度，时间一致且局部画面无穿模。
- [ ] **P1｜任务事件导演模式**：巡航可加速，接近天体、点火、捕获和真实分离事件自动降速并平滑聚焦；提供独立的科研等速播放选项。**验收**：时间轴始终显示实际 UTC 和当前倍率，导演模式不改变原始轨迹、机动事件历元或动力学数据。
- [ ] **P1｜数据可信度 HUD**：实时遥测旁展示轨迹来源、验证证据等级、当前验证覆盖范围及已有参考星历的同历元位置/速度残差；标识重构、预测、部分回放与未验证。**验收**：切换任务、分支、独立变体和时间范围时标签同步；未知或无重叠的值显示“未验证”，不把证据等级当作精度达标。
- [ ] **P2｜轨道外观及性能**：屏幕空间恒宽轨迹、已飞/未来明暗区分、机动弧段高亮；距离及屏幕误差驱动 LOD，暂停或页面隐藏时按需渲染，动态像素比，保留真实尺度和原始数据。**验收**：比较关闭/开启优化时的帧时间、绘制调用及内存；缩放和参考系切换后轨迹连续，无伪造路径或隐匿高曲率关键段。

> 推荐实施顺序：优先 P0（轨道对比 + 双视图），然后事件导演与可信度 HUD，最后视觉性能调优。

