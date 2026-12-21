// ASTRAEA — English translation tables for mission metadata, HPOP models,
// propulsion systems, maneuver names, historical benchmarks, references,
// and full mission descriptions (47 lunar, Mars & outer-planet missions).

export const EXACT_EN = {
  // Agencies & Countries
  "CAS (中科院)": "CAS",
  "中国": "China",
  "印度": "India",
  "日本": "Japan",
  "欧洲 (ESA)": "Europe (ESA)",
  "欧洲 / 俄罗斯": "Europe / Russia",
  "美国": "United States",
  "阿联酋": "United Arab Emirates",

  // Spacecraft image credit
  "ASTRAEA (星轨志) Technical Render": "ASTRAEA Technical Render",

  // Launch sites
  "内之浦宇宙空间观测所 (Kagoshima)": "Uchinoura Space Center (Kagoshima)",
  "卡纳维拉尔角 SLC-17A": "Cape Canaveral SLC-17A",
  "卡纳维拉尔角 SLC-17B": "Cape Canaveral SLC-17B",
  "卡纳维拉尔角 SLC-41": "Cape Canaveral SLC-41",
  "卡纳维拉尔角 SLC-46": "Cape Canaveral SLC-46",
  "卡纳维拉尔角空军基地 LC-36A": "Cape Canaveral Air Force Station LC-36A",
  "卡纳维拉尔角空军基地 LC-36B": "Cape Canaveral Air Force Station LC-36B",
  "卡纳维拉尔角空军基地 LC-41": "Cape Canaveral Air Force Station LC-41",
  "库鲁航天中心 ELA-3": "Guiana Space Centre (Kourou) ELA-3",
  "拜科努尔航天发射场 200/39 号工位": "Baikonur Cosmodrome Site 200/39",
  "拜科努尔航天发射场 31/6 号工位": "Baikonur Cosmodrome Site 31/6",
  "文昌航天发射场": "Wenchang Space Launch Site",
  "文昌航天发射场 LC-101": "Wenchang Space Launch Site LC-101",
  "新西兰马希亚半岛 LC-1B": "Mahia Peninsula LC-1B, New Zealand",
  "日本种子岛宇宙中心 LA-Y1": "Tanegashima Space Center LA-Y1, Japan",
  "种子岛宇宙中心 LA-Y1": "Tanegashima Space Center LA-Y1",
  "瓦勒普斯飞行基地 MARS Pad 0B": "Wallops Flight Facility MARS Pad 0B",
  "肯尼迪航天中心 LC-39A": "Kennedy Space Center LC-39A",
  "肯尼迪航天中心 LC-39B": "Kennedy Space Center LC-39B",
  "范登堡空军基地 SLC-4W": "Vandenberg Air Force Base SLC-4W",
  "萨蒂什·达万航天中心 FLP": "Satish Dhawan Space Centre FLP",
  "萨蒂什·达万航天中心 SLP": "Satish Dhawan Space Centre SLP",
  "西昌卫星发射中心": "Xichang Satellite Launch Center",

  // Launch vehicles
  "土星五号 (Saturn V)": "Saturn V",
  "大力神 II(23)G (Titan II 23G) + Star 37FM": "Titan II (23)G + Star 37FM",
  "太空发射系统 SLS Block 1": "Space Launch System (SLS Block 1)",
  "宇宙神 V 401 (Atlas V 401 AV-007)": "Atlas V 401 (AV-007)",
  "宇宙神 V 401 (Atlas V 401 AV-020)": "Atlas V 401 (AV-020)",
  "宇宙神 V 401 (Atlas V 401)": "Atlas V 401",
  "宇宙神 V 541 (Atlas V 541 AV-088)": "Atlas V 541 (AV-088)",
  "宇宙神-半人马座 / Star-37E (Atlas SLV-3C / Centaur-D / TE364-4)": "Atlas-Centaur / Star-37E (Atlas SLV-3C / Centaur-D / TE364-4)",
  "宇宙神-半人马座 / Star-37E (Atlas SLV-3D / Centaur-D1A / TE364-4)": "Atlas-Centaur / Star-37E (Atlas SLV-3D / Centaur-D1A / TE364-4)",
  "泰坦三号 E / 半人马座 (Titan IIIE / Centaur D-1T)": "Titan IIIE / Centaur D-1T",
  "德尔塔 II 7920H-10 (Delta II Heavy)": "Delta II 7920H-10 (Heavy)",
  "德尔塔 II 7925 (Delta II 7925)": "Delta II 7925",
  "米诺陶 V (Minotaur V)": "Minotaur V",
  "联盟-FG / 弗雷盖特 (Soyuz-FG/Fregat)": "Soyuz-FG / Fregat",
  "质子-M / 微风-M (Proton-M/Breeze-M)": "Proton-M / Breeze-M",
  "长征三号丙 (LM-3C)": "Long March 3C (LM-3C)",
  "长征三号丙改二型 (LM-3C/G2)": "Long March 3C/G2 (LM-3C/G2)",
  "长征三号乙改三型 (LM-3B/G3)": "Long March 3B/G3 (LM-3B/G3)",
  "长征三号乙改二型 (LM-3B/G2)": "Long March 3B/G2 (LM-3B/G2)",
  "长征三号甲 (LM-3A)": "Long March 3A (LM-3A)",
  "长征二号丙 / 远征一号 S (LM-2C/YZ-1S)": "Long March 2C / YZ-1S (LM-2C/YZ-1S)",
  "长征五号遥五 (LM-5 Y5)": "Long March 5 Y5 (LM-5 Y5)",
  "长征五号遥八 (LM-5 Y8)": "Long March 5 Y8 (LM-5 Y8)",
  "长征五号遥四 (LM-5 Y4)": "Long March 5 Y4 (LM-5 Y4)",
  "长征八号遥三 (LM-8 Y3)": "Long March 8 Y3 (LM-8 Y3)",
  "长征四号丙 (LM-4C)": "Long March 4C (LM-4C)",
  "阿丽亚娜 5G (Ariane 5G)": "Ariane 5G",
  "雅典娜 II (Athena II) + Star 37FM": "Athena II + Star 37FM",

  // Spacecraft & Maneuver Engine Names
  "2×4.5 N 联氨单组元推力器组（6 推力器自旋姿轨控系统, Isp 220 s）": "2×4.5 N Hydrazine Monopropellant Thrusters (6-Thruster Spin AOCS, Isp 220 s)",
  "3000 N 双组元主发动机 (Isp 315 s)": "3,000 N Bipropellant Main Engine (Isp 315 s)",
  "3000 N 轨道器主发动机": "3,000 N Orbiter Main Engine",
  "440 N 液体远地点发动机 LAM (Isp 315 s)": "440 N Liquid Apogee Motor LAM (Isp 315 s)",
  "490 N 双组元主发动机": "490 N Bipropellant Main Engine",
  "490 N 服务舱主发动机": "490 N Service Module Main Engine",
  "4×0.89 N Aerojet MR-103 联氨推力器集群 (3.56 N, Isp 220 s)": "4×0.89 N Aerojet MR-103 Hydrazine Thruster Cluster (3.56 N, Isp 220 s)",
  "4×20 N 轨控推力器组 (80 N)": "4×20 N Thruster Cluster (80 N)",
  "6× 113 N 联氨推力器 (678 N, Isp 225 s 估算)": "6×113 N Hydrazine Thrusters (678 N, Isp 225 s est.)",
  "6× MR-107N 联氨主推力器 (1020 N, Isp 230 s 估算)": "6×MR-107N Hydrazine Main Thrusters (1,020 N, Isp 230 s est.)",
  "6× MR-107U 联氨主推力器 (1020 N, Isp 228 s)": "6×MR-107U Hydrazine Main Thrusters (1,020 N, Isp 228 s)",
  "80 N 轨道抢救推力器组": "80 N Orbit-Rescue Thruster Cluster",
  "Airbus DS S400-15 双组元主发 (424 N, Isp 321 s)": "Airbus DS S400-15 Bipropellant Main Engine (424 N, Isp 321 s)",
  "EADS Astrium S400 双组元主发 (420 N, Isp 318 s)": "EADS Astrium S400 Bipropellant Main Engine (420 N, Isp 318 s)",
  "LEROS-1B 双组元主发动机 (695 N, Isp 317 s)": "LEROS-1B Bipropellant Main Engine (695 N, Isp 317 s)",
  "YF-36 7500 N 变推力发动机": "YF-36 7,500 N Variable-Thrust Engine",
  "巡航级 4×4.4 N 联氨推力器 + 8×MR-80B 空中吊车": "Cruise Stage 4×4.4 N Hydrazine + 8×MR-80B Sky Crane",

  // Maneuver Names
  "DRO 转移中途修正": "DRO Transfer Mid-Course Correction",
  "Halo 入轨机动 (HOI)": "Halo Orbit Insertion (HOI)",
  "中途轨道修正 (TCM)": "Trajectory Correction Maneuver (TCM)",
  "二次月地入射 (TEI-2)": "Trans-Earth Injection 2 (TEI-2)",
  "动力下降与月面软着陆": "Powered Descent & Lunar Soft Landing",
  "动力下降准备轨": "Powered Descent Staging Orbit",
  "受控离轨撞月点火": "Controlled Lunar Impact Deorbit Burn",
  "变轨 → 环月等待与交会对接轨": "Transfer to Lunar Waiting & Rendezvous Orbit",
  "地月转移点火 (TLI)": "Trans-Lunar Injection (TLI)",
  "月地返回中途修正 (TCM)": "Trans-Earth Return TCM",
  "月地返回滑行段": "Trans-Earth Return Coast",
  "月球借力飞越段": "Lunar Gravity-Assist Flyby",
  "环月轨道维持修正": "Lunar Orbit Maintenance Trim",
  "轨道抢救变轨段": "Orbit-Rescue Maneuver Arc",
  "近月制动捕获 (LOI)": "Lunar Orbit Insertion (LOI)",
  "远距离逆行轨道 (DRO)": "Distant Retrograde Orbit (DRO)",
  "首次月地入射 (TEI-1)": "Trans-Earth Injection 1 (TEI-1)",

  // HPOP Model Fields
  "EGM96 8×8 (Pines 非奇异球谐)": "EGM96 8×8 (Pines Non-Singular Spherical Harmonics)",
  "EGM96 8×8 (Pines 非奇异球谐，离地阶段)": "EGM96 8×8 (Pines Non-Singular Spherical Harmonics, Earth Departure)",
  "EGM96 8×8 (Pines 非奇异球谐，1977 离地逃逸段)": "EGM96 8×8 (Pines Non-Singular Spherical Harmonics, Earth Departure)",
  "GMM-3 8×8 (Pines 非奇异球谐 + IAU 2015 火星自转)": "GMM-3 8×8 (Pines Non-Singular Spherical Harmonics + IAU 2015 Mars Rotation)",
  "LP165P/GRAIL 8×8 (Pines 非奇异球谐)": "LP165P/GRAIL 8×8 (Pines Non-Singular Spherical Harmonics)",
  "JPL DE440s (1849–2150, 原生覆盖 1968–1972 阿波罗历元)": "JPL DE440s (1849–2150, Native Coverage of 1968–1972 Apollo Epochs)",
  "JPL DE440s (日心 ICRF 1849–2150 全八大行星精密星历)": "JPL DE440s (Helio ICRF 1849–2150 All 8 Planets)",
  "JPL DE440s (日心 ICRF / 火心 MCI / 地心 EME2000 精确无缝交接)": "JPL DE440s (Seamless Helio ICRF / Mars MCI / Earth EME2000 Handover)",
  "1/r² 太阳光压 (SRP) + 地球高层大气阻力 + 广义相对论 1PN": "1/r² Solar Radiation Pressure (SRP) + Upper Earth Drag + 1PN Relativity",
  "1/r² 太阳光压 + 火星平滑大气阻力 (<300 km) + 广义相对论 1PN": "1/r² Solar Radiation Pressure + Smooth Mars Atmospheric Drag (<300 km) + 1PN Relativity",
  "双锥形本影/半影太阳光压 (A=0.5 m², Cr=1.3) + 地球 1PN 相对论": "Dual-Cone Umbra/Penumbra SRP (A=0.5 m², Cr=1.3) + Earth 1PN Relativity",
  "双锥形本影/半影太阳光压 (A=35 m², Cr=1.3) + US76 大气阻力 (<1000 km) + 地球 1PN 相对论": "Dual-Cone Umbra/Penumbra SRP (A=35 m², Cr=1.3) + US76 Drag (<1,000 km) + Earth 1PN Relativity",
  "双锥形本影/半影太阳光压 + US76 分段指数大气阻力 (<1000 km) + 地球 1PN 相对论": "Dual-Cone Umbra/Penumbra SRP + US76 Piecewise Exponential Drag (<1,000 km) + Earth 1PN Relativity",
  "双锥形本影/半影太阳光压 + US76 大气阻力 (<1000 km) + 地球 1PN 相对论": "Dual-Cone Umbra/Penumbra SRP + US76 Atmospheric Drag (<1,000 km) + Earth 1PN Relativity",
  "太阳、水/金/地/月/火/木/土/天/海全九天体 N 体引力摄动": "Full 9-Body N-Body Perturbations (Sun, Mercury–Neptune + Moon)",
  "太阳、地球、月球、金星、火星、木星、土星全多体摄动": "Full N-Body Perturbations (Sun, Earth, Moon, Venus, Mars, Jupiter, Saturn)",
  "太阳、月球、金星、火星、木星、土星": "Sun, Moon, Venus, Mars, Jupiter, Saturn",
  "太阳、月球、金星、火星、木星、土星（四体 BLT 核心驱动）": "Sun, Moon, Venus, Mars, Jupiter, Saturn (4-Body BLT Core Driver)",
  "SciPy DOP853 (7D 变质量巡航 + 火星大气直接进入 EDL)": "SciPy DOP853 (7D Variable-Mass Cruise + Direct Mars Atmospheric EDL)",
  "SciPy DOP853 (7D 变质量有限推力)": "SciPy DOP853 (7D Variable-Mass Finite Burn)",
  "SciPy DOP853 (7D 变质量有限推力: 3000 N 主发 / 120 N TCM / 7500 N 着陆发)": "SciPy DOP853 (7D Variable-Mass Finite Burn: 3,000 N Main / 120 N TCM / 7,500 N Lander)",
  "SciPy DOP853 (7D 变质量有限推力: 440 N LAM / 8×22 N AOCS)": "SciPy DOP853 (7D Variable-Mass Finite Burn: 440 N LAM / 8×22 N AOCS)",
  "SciPy DOP853 (7D 变质量有限推力: 4×0.25 N 联氨推进)": "SciPy DOP853 (7D Variable-Mass Finite Burn: 4×0.25 N Hydrazine)",
  "SciPy DOP853 (7D 变质量有限推力: 6×113 N 主推 678 N / 2×113 N TCM)": "SciPy DOP853 (7D Variable-Mass Finite Burn: 6×113 N Main 678 N / 2×113 N TCM)",
  "SciPy DOP853 (7D 变质量有限推力: 6×MR-107N 1020 N + 连续气动制动等效螺旋)": "SciPy DOP853 (7D Variable-Mass Finite Burn: 6×MR-107N 1,020 N + Equivalent Aerobraking Spiral)",
  "SciPy DOP853 (7D 变质量有限推力: 6×MR-107U 1020 N / 6×MR-106E 132 N)": "SciPy DOP853 (7D Variable-Mass Finite Burn: 6×MR-107U 1,020 N / 6×MR-106E 132 N)",
  "SciPy DOP853 (7D 变质量有限推力: LEROS-1B 695 N + 连续气动制动等效螺旋)": "SciPy DOP853 (7D Variable-Mass Finite Burn: LEROS-1B 695 N + Equivalent Aerobraking Spiral)",
  "SciPy DOP853 (7D 变质量有限推力: OMS-E 26.7 kN / 8×R-4D-11 AUX)": "SciPy DOP853 (7D Variable-Mass Finite Burn: OMS-E 26.7 kN / 8×R-4D-11 AUX)",
  "SciPy DOP853 (7D 变质量有限推力: S-IVB J-2 / SPS AJ10-137 / TRW LMDE)": "SciPy DOP853 (7D Variable-Mass Finite Burn: S-IVB J-2 / SPS AJ10-137 / TRW LMDE)",
  "SciPy DOP853 (7D 变质量有限推力: S400 420 N / 8×10 N RCS)": "SciPy DOP853 (7D Variable-Mass Finite Burn: S400 420 N / 8×10 N RCS)",
  "SciPy DOP853 (7D 变质量有限推力: S400-15 424 N + 连续气动制动等效螺旋)": "SciPy DOP853 (7D Variable-Mass Finite Burn: S400-15 424 N + Equivalent Aerobraking Spiral)",
  "SciPy DOP853 (rtol=1e-11, 7D 变质量有限推力 TCM 微分修正打靶)": "SciPy DOP853 (rtol=1e-11, 7D Variable-Mass Finite-Burn TCM Differential Targeting)",
  "SciPy DOP853 (自适应 8 阶, rtol=1e-11, 7D 变质量有限推力)": "SciPy DOP853 (Adaptive 8th-Order, rtol=1e-11, 7D Variable-Mass Finite Burn)",

  // References
  "中国已发射月球探测任务轨道设计论文库 — 05_鹊桥号与龙江一二号": "Chinese Lunar Mission Trajectory Design Archive — 05 Queqiao & Longjiang-1/2",
  "中国已发射月球探测任务轨道设计论文库 — 06_嫦娥四号": "Chinese Lunar Mission Trajectory Design Archive — 06 Chang'e-4",
  "中国已发射月球探测任务轨道设计论文库 — 07_嫦娥五号": "Chinese Lunar Mission Trajectory Design Archive — 07 Chang'e-5",
  "中国已发射月球探测任务轨道设计论文库 — 08_DRO-A_B_L": "Chinese Lunar Mission Trajectory Design Archive — 08 DRO-A/B/L",
  "中国已发射月球探测任务轨道设计论文库 — 09_鹊桥二号与天都一二号": "Chinese Lunar Mission Trajectory Design Archive — 09 Queqiao-2 & Tiandu-1/2",
  "中国已发射月球探测任务轨道设计论文库 — 10_嫦娥六号": "Chinese Lunar Mission Trajectory Design Archive — 10 Chang'e-6",
  "嫦娥二号卫星非对称降轨控制技术 (中国科学:技术科学, 2011)": "Asymmetric Orbit-Lowering Control Technology of Chang'e-2 (Scientia Sinica Technologica, 2011)",
  "嫦娥二号卫星高可靠高精度变轨控制技术 (中国科学:技术科学, 2013)": "High-Reliability High-Precision Orbit Maneuver Control of Chang'e-2 (Scientia Sinica Technologica, 2013)",

  // Benchmark Metrics
  "4-Sol 捕获轨 + 大气制动科学轨": "4-Sol Capture Orbit + Aerobraked Science Orbit",
  "9:2 南 L2 NRHO 几何与周期": "9:2 Southern L2 NRHO Geometry & Period",
  "BLT 弱稳定边界远地点": "BLT Weak Stability Boundary Apogee",
  "DRO 目标轨道入轨": "Target DRO Insertion",
  "Halo 入轨机动 (HOI)": "Halo Orbit Insertion (HOI)",
  "Halo 轨道特征": "Halo Orbit Characteristics",
  "中继通信轨道": "Relay Communications Orbit",
  "人类载人最远地心距纪录": "Record Furthest Crewed Distance from Earth",
  "全球遥感使命轨道": "Global Remote-Sensing Science Orbit",
  "再入界面 (EI) 与直接再入": "Entry Interface (EI) & Direct Re-Entry",
  "再入界面 (EI) 与速度/航迹角": "Entry Interface (EI), Velocity & FPA",
  "再入界面速度": "Entry Interface Velocity",
  "再入界面高度 (EI)": "Entry Interface Altitude (EI)",
  "再入航迹角 (FPA)": "Entry Flight-Path Angle (FPA)",
  "准冻结调试轨 (LOI-5 后)": "Quasi-Frozen Commissioning Orbit (Post LOI-5)",
  "初始火星捕获轨道": "Initial Mars Capture Orbit",
  "动力下降准备轨": "Powered Descent Staging Orbit",
  "半人马座末级南极撞击": "Centaur Upper-Stage South Pole Impact",
  "去程近月动力飞越 (OPF)": "Outbound Powered Flyby (OPF)",
  "发射与入轨": "Launch & Orbit Insertion",
  "发射与地月转移 (TLI)": "Launch & Trans-Lunar Injection (TLI)",
  "发射与直接 TLI": "Launch & Direct TLI",
  "发射湿重 / 干重": "Launch Wet Mass / Dry Mass",
  "发射质量": "Launch Mass",
  "发射质量 (含 Beagle 2)": "Launch Mass (incl. Beagle 2)",
  "发射质量 (含 Schiaparelli EDM)": "Launch Mass (incl. Schiaparelli EDM)",
  "发射质量 / TMI 后离地质量": "Launch Mass / Post-TMI Departure Mass",
  "发射质量 / 进入体质量 / 火星车": "Launch Mass / Entry Mass / Rover Mass",
  "地球双曲线逃逸能量 (C3)": "Earth Hyperbolic Escape Energy (C3)",
  "地月空间 DRO 拓展轨": "Extended Cislunar DRO Orbit",
  "土星环面飞越 (1979-09-01)": "Saturn Ring-Plane Flyby (1979-09-01)",
  "土星最近飞越 (1980-11-12)": "Saturn Closest Approach (1980-11-12)",
  "土星最近飞越 (1981-08-26)": "Saturn Closest Approach (1981-08-26)",
  "天王星最近飞越 (1986-01-24)": "Uranus Closest Approach (1986-01-24)",
  "木星极区飞越 (1974-12-03)": "Jupiter Polar Flyby (1974-12-03)",
  "木星最近飞越 (1973-12-04)": "Jupiter Closest Approach (1973-12-04)",
  "木星最近飞越 (1979-03-05)": "Jupiter Closest Approach (1979-03-05)",
  "木星最近飞越 (1979-07-09)": "Jupiter Closest Approach (1979-07-09)",
  "海王星最近飞越 (1989-08-25)": "Neptune Closest Approach (1989-08-25)",
  "地月转移入轨 (TLI)": "Trans-Lunar Injection (TLI)",
  "地月转移飞行时间 (TLI→NIM)": "Trans-Lunar Flight Time (TLI→NIM)",
  "大气制动等效减能 + 科学轨": "Aerobraking Energy Reduction + Science Orbit",
  "异常滞留初始轨道": "Anomalous Initial Stranded Orbit",
  "推进系统与星上 Δv": "Propulsion System & On-Board Δv",
  "日地 L1 拓展周期轨": "Extended Sun-Earth L1 Orbit",
  "月地返回与轨返分离": "Trans-Earth Return & Orbiter/Returner Separation",
  "月球 DRO 驻留与最远地心距": "Lunar DRO Stay & Max Earth Distance",
  "月球引力借力与 LGALRO": "Lunar Gravity Assist & LGALRO",
  "月背自由返回最近点": "Far-Side Free-Return Perilune",
  "极轨科学测绘轨": "Polar Science Mapping Orbit",
  "极轨科学轨道 (Horizons -41)": "Polar Science Orbit (Horizons -41)",
  "深空机动 (DSM) 燃烧时长": "Deep Space Maneuver (DSM) Burn Duration",
  "深空机动 DSM-1 (2016-07-28)": "Deep Space Maneuver DSM-1 (2016-07-28)",
  "火星停泊轨道 (2 火星日)": "Mars Parking Orbit (2-Sol)",
  "火星大气再入界面 (EI 128 km)": "Mars Atmospheric Entry Interface (EI 128 km)",
  "火星科学轨道 (Horizons -3)": "Mars Science Orbit (Horizons -3)",
  "火星表面着陆 (EDL 杰泽罗陨石坑)": "Mars Surface Landing (EDL, Jezero Crater)",
  "牧羊犬号滞后穿越羽流": "Shepherding Spacecraft Plume Transit",
  "环月工作轨道": "Lunar Operational Orbit",
  "环月轨道 / 近月飞越": "Lunar Orbit / Perilune Flyby",
  "目标 ELFO 轨道": "Target ELFO Orbit",
  "目标环月工作轨道": "Target Lunar Operational Orbit",
  "科学任务轨道 (PRM-1..3 + PLM)": "Science Orbit (PRM-1..3 + PLM)",
  "近月借力制动": "Lunar Flyby & Braking",
  "近月制动 (LOI)": "Lunar Orbit Insertion (LOI)",
  "近月制动 / 飞越时刻偏差": "LOI / Flyby Epoch Offset",
  "近月制动 LOI-1": "Lunar Orbit Insertion LOI-1",
  "近月捕获 LOI-1": "Lunar Capture LOI-1",
  "近月飞越高度": "Lunar Flyby Altitude",
  "近火捕获制动 (4-Sol MOI)": "Mars Orbit Insertion (4-Sol MOI)",
  "近火捕获制动 (440 N LAM MOI)": "Mars Orbit Insertion (440 N LAM MOI)",
  "近火捕获制动 (LEROS-1B MOI)": "Mars Orbit Insertion (LEROS-1B MOI)",
  "近火捕获制动 (MOI)": "Mars Orbit Insertion (MOI)",
  "近火捕获制动 (MOI) 时刻": "Mars Orbit Insertion (MOI) Epoch",
  "返回地球再入时刻": "Earth Re-Entry Epoch",
  "返程近月动力飞越 (RPF)": "Return Powered Flyby (RPF)",
  "远火点平面机动倾角": "Apoapsis Plane-Change Inclination",
  "首次抢救点火 (RB1)": "First Rescue Burn (RB1)",
  "首次近月制动 (LOI-1)": "First Lunar Orbit Insertion (LOI-1)",
  "高地球停泊轨 (HEO)": "High Earth Parking Orbit (HEO)",
  "高轨气象科学轨道 (TSM)": "High-Altitude Weather Science Orbit (TSM)",

  // Benchmark Historical Values
  "1,223 kg (环绕器干重 666 kg + Beagle 2 60 kg)": "1,223 kg (Orbiter dry 666 kg + Beagle 2 60 kg)",
  "1,337.2 kg (EBN+TMI 耗油 530.95 kg -> 806.25 kg)": "1,337.2 kg (EBN+TMI prop 530.95 kg -> 806.25 kg)",
  "1,343 kg / 543 kg (推进剂 800 kg)": "1,343 kg / 543 kg (propellant 800 kg)",
  "121.92 km, ~11.0 km/s, -6.5° (2026-04-11 00:07 UTC 溅落)": "121.92 km, ~11.0 km/s, -6.5° (2026-04-11 00:07 UTC splashdown)",
  "192 × 70,174 km, i = 28.5° (1 圈 ~23.5 h)": "192 × 70,174 km, i = 28.5° (1 rev ~23.5 h)",
  "2,180 kg / 1,031 kg (推进剂 1,149 kg)": "2,180 kg / 1,031 kg (propellant 1,149 kg)",
  "2,454 kg / 809 kg (推进剂 1,645 kg)": "2,454 kg / 809 kg (propellant 1,645 kg)",
  "200 × 200 km, i = 136.5° (逆行)": "200 × 200 km, i = 136.5° (retrograde)",
  "2009-06-23 09:47 UTC (~40 min 点火)": "2009-06-23 09:47 UTC (~40 min burn)",
  "2009-06-23 借力 → 3 圈高倾角 LGALRO (~37 d/圈)": "2009-06-23 flyby → 3 high-inclination LGALRO revs (~37 d/rev)",
  "2009-10-09 凯布斯南极坑 (~2.5 km/s)": "2009-10-09 Cabeus South Pole crater (~2.5 km/s)",
  "2020-12-16 17:13 UTC (5,000 km 高度)": "2020-12-16 17:13 UTC (5,000 km altitude)",
  "2021-03-15 入轨 (距地 ~150 万 km)": "2021-03-15 insertion (~1.50M km from Earth)",
  "2022-01 首次入轨 (月心距 ~7 万 km)": "2022-01 first insertion (~70,000 km from Moon)",
  "2024-07-15 (总历时 123 天)": "2024-07-15 (123 days total)",
  "319×98,395 km (102.2 h) -> >950 次气动制动 -> ~400 km (1.96 h)": "319×98,395 km (102.2 h) -> >950 aerobraking passes -> ~400 km (1.96 h)",
  "332 次气动制动 (1,080 m/s) -> ~400×400 km (1.97 h)": "332 aerobraking passes (1,080 m/s) -> ~400×400 km (1.97 h)",
  "4,332 kg (EDM 577 kg + TGO 干重 1,270.3 kg)": "4,332 kg (EDM 577 kg + TGO dry 1,270.3 kg)",
  "406,771 km (超越阿波罗 13 号)": "406,771 km (surpassed Apollo 13)",
  "445 次气动制动 (~1,200 m/s) -> 255×320 km (1.87 h)": "445 aerobraking passes (~1,200 m/s) -> 255×320 km (1.87 h)",
  "4×0.25 N 联氨单组元 (Isp 220 s)": "4×0.25 N Hydrazine Monopropellant (Isp 220 s)",
  "5,000 kg (环绕器 3,715 kg + 着巡 1,285 kg)": "5,000 kg (Orbiter 3,715 kg + Lander/Rover 1,285 kg)",
  "6 天 DRO (~64–70k km), 最远 432,210 km": "6-day DRO (~64–70k km), max 432,210 km",
  "87.3° (极轨大椭圆)": "87.3° (highly elliptical polar)",
  "~480 s (距地 ~2,940 万 km)": "~480 s (~29.40M km from Earth)",
  "滞后约 4 分钟撞击同一羽流区": "~4 min trailing impact into same ejecta plume",
  "约 110 × 110 km 逆行环月": "~110 × 110 km retrograde lunar orbit",
  "飞越 ~254 km (PC+2)": "~254 km flyby (PC+2)",

  // Benchmark Reconstructed Values
  "100 km 环月圆轨道捕获": "100 km circular lunar orbit capture",
  "1223 kg (分离 -60 kg, 余量 79.5 kg) (0.0 kg)": "1,223 kg (sep -60 kg, margin 79.5 kg) (0.0 kg)",
  "12h → 3.5h → 100 km 三级制动": "12 h → 3.5 h → 100 km 3-stage braking",
  "12h → 4h → 200 km 三级逆行制动": "12 h → 4 h → 200 km 3-stage retrograde braking",
  "132.723 d (到达偏差 4.49 km)": "132.723 d (arrival error 4.49 km)",
  "1343 kg / 543 kg (余量 165.4 kg) (0.0 kg)": "1,343 kg / 543 kg (margin 165.4 kg) (0.0 kg)",
  "192 × 69,985 km (Orion 自主 TLI 369.4 m/s, 343 s)": "192 × 69,985 km (Orion autonomous TLI 369.4 m/s, 343 s)",
  "2009-10-09T09:30:44.115Z (精确滞后 4.00 min, lat -71.42°)": "2009-10-09T09:30:44.115Z (exact 4.00 min lag, lat -71.42°)",
  "2020-12-16T17:13:00.000Z (高度 5001.9 km)": "2020-12-16T17:13:00.000Z (altitude 5,001.9 km)",
  "2021-02-18T22:06Z (连续 7D 气动进入着陆) (Direct EDL)": "2021-02-18T22:06Z (continuous 7D aero-entry landing) (Direct EDL)",
  "2180 kg / 1031 kg (余量 360.0 kg)": "2,180 kg / 1,031 kg (margin 360.0 kg)",
  "2454 kg / 809 kg (余量 297.1 kg) (0.0 kg)": "2,454 kg / 809 kg (margin 297.1 kg) (0.0 kg)",
  "278.70 m/s (耗油 3.030 kg)": "278.70 m/s (propellant 3.030 kg)",
  "3000 N 有限推力精准入逆行轨": "3,000 N finite-burn precision retrograde insertion",
  "4.14 天后霍曼降近月点至 15 km": "Hohmann perilune lowering to 15 km after 4.14 d",
  "4060 kg / 3497.6 kg (分离 -539 kg) (0.0 kg)": "4,060 kg / 3,497.6 kg (sep -539 kg) (0.0 kg)",
  "4332 kg (分离 -577 kg, 余量 575.1 kg) (0.0 kg)": "4,332 kg (sep -577 kg, margin 575.1 kg) (0.0 kg)",
  "5000 kg (环绕器 3,715 + 着巡 1,285) (0.0 kg)": "5,000 kg (Orbiter 3,715 + Lander/Rover 1,285) (0.0 kg)",
  "531.0 s (距地 29.36M km) (+51.0 s)": "531.0 s (29.36M km from Earth) (+51.0 s)",
  "729.7 kg / 376.3 kg (余量 69.0 kg) (0.0 kg)": "729.7 kg / 376.3 kg (margin 69.0 kg) (0.0 kg)",
  "7500 N 单次大推力捕获入 100 km 圆轨": "7,500 N single high-thrust capture into 100 km circular orbit",
  "806.25 kg -> 终态 557.8 kg (余量 75.3 kg) (0.0 kg)": "806.25 kg -> final 557.8 kg (margin 75.3 kg) (0.0 kg)",
  "895×97,809 km (102.2 h) -> 气动 Δv=1428 m/s -> 291×896 km (2.13 h) (ΔT +0.17 h)": "895×97,809 km (102.2 h) -> Aero Δv=1,428 m/s -> 291×896 km (2.13 h) (ΔT +0.17 h)",
  "HPOP 7D 有限推力分级制动入轨": "HPOP 7D finite-burn multi-stage orbit insertion",
  "HPOP 7D 有限推力收敛": "HPOP 7D finite-burn converged",
  "hp = 200 km, i = 28.5° → LOI-1/2 (200 km 圆轨)": "hp = 200 km, i = 28.5° → LOI-1/2 (200 km circular)",
  "与历史历元严格对齐": "Strictly aligned with historical epoch",
  "周期 24h，南极长弧段覆盖": "24 h period, long south-pole coverage arc",
  "地心距 1.30–1.56M km": "Earth distance 1.30–1.56M km",
  "地月旋转系典型 8 字自由返回": "Classic figure-8 free-return in Earth-Moon synodic frame",
  "地月旋转系稳定逆行 DRO 环绕": "Stable retrograde DRO in Earth-Moon synodic frame",
  "多圈近地点抬高远地点": "Multi-rev perigee burns raising apogee",
  "旋转系清晰呈现三维 Halo 轨迹": "Clean 3D Halo trajectory in rotating frame",
  "月心距 59,206–107,263 km (绕飞 30 d)": "Lunar distance 59,206–107,263 km (30 d stay)",
  "月心距 63,428–87,935 km, 最远 431,884 km": "Lunar distance 63,428–87,935 km, max 431,884 km",
  "气动 Δv=1079 m/s (0 kg 油) -> 385×597 km (2.04 h) (ΔT +0.07 h)": "Aero Δv=1,079 m/s (0 kg prop) -> 385×597 km (2.04 h) (ΔT +0.07 h)",
  "气动 Δv=1219 m/s (0 kg 油) -> 257×458 km (1.94 h) (ΔT +0.07 h)": "Aero Δv=1,219 m/s (0 kg prop) -> 257×458 km (1.94 h) (ΔT +0.07 h)",
  "真实初始滞留轨道起算": "Propagated from actual initial stranded orbit",
  "稳定绕飞地月 L2 点": "Stable orbit around Earth-Moon L2",
  "精准捕获入 24h 冻结轨道": "Precision capture into 24 h frozen orbit",
  "精准降近月点至 15 km": "Precision perilune lowering to 15 km",
  "约 8.18 天精准命中再入走廊": "~8.18 days precision hit on re-entry corridor",
  "近月 100 km 借力进入 L2 流形": "100 km lunar flyby into L2 manifold",
  "飞行 4.74 天到达近月点": "4.74 days transit to perilune",
  "飞越 254.0 km": "254.0 km flyby",
};

export const MISSION_DESC_EN = {
  "MARINER_2":
    "Humanity's first successful planetary flyby mission (NASA/JPL, COSPAR 1962-041A). Launched 27 August 1962 aboard Atlas-Agena B, Mariner 2 executed a 225 N hydrazine midcourse correction on 4 September and flew past Venus on 14 December 1962 at ~34,886 km altitude (40,938 km center distance, within 46.6 km of JPL Horizons -2), confirming Venus's scorching ~700 K surface and lack of a strong intrinsic magnetic field.",
  "MARINER_5":
    "Converted backup of Mariner 4 (NASA/JPL, COSPAR 1967-060A). Launched 14 June 1967 on Atlas-Agena D with a midcourse burn on 19 June, Mariner 5 passed close behind Venus on 19 October 1967 (~3,228–3,990 km altitude), conducting S-band radio occultation that revealed Venus's super-refractive dense CO2 atmosphere before entering an inner heliocentric orbit.",
  "PIONEER_VENUS_1":
    "NASA Ames's long-lived Venus polar orbiter (Pioneer 12, COSPAR 1978-051A). Launched 20 May 1978 on Atlas-Centaur, it fired its Thiokol Star 24 solid motor on 4 December 1978 into a 24-hour polar orbit (~179 × 66,899 km after periapsis trim, i≈104–106°), mapping Venus by radar and sounding its ionosphere for nearly 14 years until atmospheric entry in October 1992.",
  "IKAROS":
    "The world's first interplanetary solar sail demonstrator (JAXA/ISAS, COSPAR 2010-020E). Co-launched with Akatsuki on 20 May 2010 aboard H-IIA F17, IKAROS centrifugally deployed its 14×14 m (196 m²) polyimide sail on 9 June 2010, accumulating ~103.9 m/s of propellantless photonic Δv (~1.14 mN at 1 AU) on its way to an ~80,416 km Venus flyby on 8 December 2010.",
  "VENERA_4":
    "Humanity's first spacecraft to transmit direct in-situ measurements from inside another planet's atmosphere (USSR / NPO Lavochkin, 1V No. 310, COSPAR 1967-058A). Launched 12 June 1967 aboard Molniya-M/Blok L, it executed a single KDU-414 midcourse correction on 29 July before releasing its 383 kg spherical descent capsule 44,800 km from Venus on 18 October 1967. Entering the nightside atmosphere at 10.7 km/s (19°N, 38°E), it returned 93 minutes of temperature and pressure data down to ~26 km altitude (262 °C, 18–22 bar).",
  "VENERA_5":
    "First of the reinforced Soviet 2V Venus atmospheric probe pair (No. 330, COSPAR 1969-001A). Launched 5 January 1969 aboard Molniya-M/Blok L, it performed a single KDU-414 midcourse burn in mid-March and released its hardened 405 kg descent capsule 37,000 km from Venus on 16 May 1969. Entering at 11.19 km/s on the nightside (3°S, 18°E) with a smaller 2.8 m main parachute, it transmitted for 53 minutes down to ~18 km altitude (320–327 °C, 26.1–27 bar).",
  "VENERA_6":
    "Twin to Venera 5 in the reinforced Soviet 2V Venus atmospheric probe pair (No. 331, COSPAR 1969-002A). Launched 10 January 1969 aboard Molniya-M/Blok L, it executed a 37.4 m/s KDU-414 midcourse correction on 16 March and separated its 405 kg capsule 25,000 km from Venus on 17 May 1969. Entering the nightside atmosphere ~300 km southeast of Venera 5 (5°S, 23°E) at 11.18 km/s, it transmitted for ~51 minutes down to ~27 bar and 320 °C.",
  "VENERA_1":
    "Humanity's first spacecraft sent to another planet (USSR / OKB-1, 1VA No. 2, COSPAR 1961-003A). Launched 12 February 1961 aboard Molniya 8K78, Venera 1 lost contact on 19 February at 1.9M km from Earth before any midcourse correction (KDU-414 unfired). It silently flew past Venus on 19 May 1961 at ~100,000 km and entered a heliocentric orbit.",
  "ZOND_1":
    "Early Soviet 3MV-1 Venus flyby and lander probe (USSR / OKB-1, 3MV-1 No. 4, COSPAR 1964-016D). Launched 2 April 1964 with a 290 kg descent capsule, it performed midcourse burns on 3 April and 14 May before losing contact in late May, silently flying past Venus on 19 July 1964 at ~100,000–110,000 km.",
  "VENERA_2":
    "Soviet 3MV-4 Venus flyby probe (USSR / OKB-1, 3MV-4 No. 4, COSPAR 1965-091A). Launched 12 November 1965 aboard Molniya-M 8K78M, its planned midcourse burn was canceled because initial injection already targeted within 40,000 km. After overheating cut contact on 27 February 1966, it silently flew past Venus at 23,810–24,000 km (22,433 km HPOP).",
  "VENERA_3":
    "Humanity's first spacecraft to impact another planet (USSR / OKB-1, 3MV-3 No. 1, COSPAR 1965-092A). Launched 16 November 1965 aboard Molniya-M 8K78M, it executed a 19.68 m/s KDU-414 midcourse correction on 26 December. After losing contact in mid-February 1966, it entered and impacted Venus's nightside near the terminator on 1 March 1966 at 11.2 km/s.",
  "VENERA_8":
    "Humanity's first successful soft landing on the sunlit hemisphere of Venus and first surface photometry mission (USSR / NPO Lavochkin, 3V No. 670, COSPAR 1972-021A). Launched 27 March 1972 aboard Molniya-M/Blok L, it performed a midcourse burn on 6 April and entered Venus's morning terminator corridor at 11.6 km/s on 22 July 1972. Its pre-chilled (-15 °C) 495 kg titanium lander touched down in Vasilisa Regio (10.70°S, 335.25°E) and operated for 50 min 11 s (470 ± 8 °C, 93 ± 1.5 bar).",
  "VENERA_7":
    "Humanity's first soft landing and telemetry return from another planet (USSR / NPO Lavochkin, 3V No. 630, COSPAR 1970-060A). Launched 17 August 1970 aboard Molniya-M/Blok L, it performed two KDU-414 midcourse burns before entering Venus's nightside atmosphere at 11.5 km/s on 15 December 1970. Its 500 kg titanium pressure-hull lander touched down at 5°S, 351°E and transmitted surface temperature (475 °C) and pressure (92 bar) data for 23 minutes.",
  "VENERA_9":
    "Humanity's first Venus orbiter and first spacecraft to return surface panoramas from another planet (USSR / NPO Lavochkin, 4V-1 No. 660, COSPAR 1975-050A). Launched 8 June 1975 aboard Proton-K/D, it released its 1,560 kg descent module on 20 October, executed a bus deflection burn, and fired its KTDU-425A engine on 22 October into a 1,501 × 112,197 km, 48.3 h Venus orbit (i=33.9°), relaying 53 minutes of surface imagery and telemetry.",
  "VENERA_15":
    "The first dedicated Venus synthetic aperture radar (Polyus-V SAR) polar mapping orbiter (USSR / NPO Lavochkin, 4V-2 No. 860, COSPAR 1983-053A). Launched 2 June 1983 aboard Proton-K/D-1 with extended propellant tanks (2,443 kg propellant) in place of a lander, it entered a 24-hour near-polar orbit (1,028 × 66,028 km, i=92.5°) on 10 October 1983 and mapped Venus's northern hemisphere down to 30°N at 1–2 km resolution over 8 months.",
  "VEGA_1":
    "Soviet dual-target Venus and 1P/Halley flagship mission (5VK No. 901, COSPAR 1984-125A). Launched 15 December 1984 aboard Proton-K/D, it released its 1,500 kg Venus lander and 21 kg aerobot balloon on 9 June 1985 and used a ~44,080 km Venus gravity assist on 11 June 1985 to redirect toward comet 1P/Halley, flying past the nucleus at 79.23 km/s (~8,219 km HPOP vs 8,889 km historical) on 6 March 1986.",
  "PIONEER_VENUS_2":
    "NASA Ames's Multiprobe atmospheric entry mission (Pioneer 13, COSPAR 1978-078A). Launched 8 August 1978 aboard Atlas-Centaur SLV-3D, the bus released its 315 kg Large Probe on 16 November and three 90 kg Small Probes on 20 November before executing a retardation burn and entering Venus's upper atmosphere at 11.58 km/s on 9 December 1978 alongside all four probes across widely separated latitudes.",
  "SHIN_EN":
    "The world's first university-built deep-space probe (UNITEC-1, UNISEC Japan, COSPAR 2010-020F). Co-launched with Akatsuki and IKAROS on 20 May 2010 aboard H-IIA F17, this unpowered 20 kg ballistic spacecraft transmitted its final signal on 21 May at ~320,000 km from Earth before continuing along a 0.721 × 1.083 AU heliocentric transfer past Venus in December 2010.",
  "VENERA_13":
    "Soviet 4V-1M Venus flyby relay and lander mission (No. 760, COSPAR 1981-106A). Launched 30 October 1981 aboard Proton-K/D-1, it released its 1,600 kg descent module on 27 February 1982 and deflected into a 36,574 km Venus relay flyby on 1 March 1982 (historical ~36,000 km), relaying 127 minutes of data and humanity's first color panoramas from the Venusian surface.",
  "VEGA_2":
    "Soviet dual-target Venus and 1P/Halley sister flagship (5VK No. 902, COSPAR 1984-128A). Launched 21 December 1984 aboard Proton-K/D, it released its 1,500 kg Venus lander and 21 kg aerobot balloon on 13 June 1985 and used a 29,550 km Venus gravity assist (historical 30,500 km) on 15 June 1985 to fly past comet 1P/Halley at 76.785 km/s (~8,801 km HPOP vs 8,030 km historical) on 9 March 1986.",
  "VENERA_10":
    "Second Soviet 4V-1 Venus orbiter and surface panorama lander (No. 661, COSPAR 1975-054A). Launched 14 June 1975 aboard Proton-K/D-1, it released its 1,560 kg descent module on 23 October and entered a 1,555 × 113,002 km, 48.8 h Venus orbit (i=29.4°) on 25 October 1975, relaying 65 minutes of basalt-plain surface panoramas and telemetry from 15.42°N, 291.51°E.",
  "VENERA_11":
    "Soviet 4V-1 flyby relay bus and surface lander (No. 360, COSPAR 1978-084A). Launched 9 September 1978 aboard Proton-K/D-1, it separated its 1,645 kg descent sphere on 23 December and deflected into a 35,506 km Venus relay flyby on 25 December 1978 (historical ~35,000 km). Its lander operated 95 minutes at 14°S, 299°E and detected Venusian lightning, while the bus executed a ~350 m/s heliocentric trim on 7 February 1979 for Signe-2MZ1 GRB triangulation.",
  "VENERA_12":
    "Sister 4V-1 flyby relay bus and lander to Venera 11 (No. 361, COSPAR 1978-086A). Launched 14 September 1978 on a faster transfer arriving four days ahead of Venera 11, it separated its 1,645 kg descent sphere on 19 December and flew past Venus at 35,609 km on 21 December 1978. Its lander operated a record 110 minutes at 7°S, 294°E before the bus executed a ~350 m/s Signe-2MZ1 heliocentric maneuver on 5 February 1979.",
  "VENERA_14":
    "Soviet 4V-1M flyby relay bus and color-panorama surface lander (No. 761, COSPAR 1981-110A). Launched 4 November 1981 aboard Proton-K/D-1, it separated its 1,643.7 kg descent module on 3 March 1982 and deflected into a 36,577 km Venus relay flyby on 5 March 1982 (historical ~36,000 km), relaying 57 minutes of color panoramas and tholeiitic basalt X-ray fluorescence spectra from 13.055°S, 310.19°E.",
  "VENERA_16":
    "Twin Soviet 4V-2 Polyus-V synthetic aperture radar (SAR) polar mapping orbiter (No. 861, COSPAR 1983-054A). Launched 7 June 1983 aboard Proton-K/D-1, it entered a 24.1-hour near-polar Venus orbit (1,028 × 66,028 km, i=91.9°, within <0.5 km of PDS/PPI benchmarks) on 14 October 1983, operating ~4° offset in longitude from Venera 15 to map Venus's northern hemisphere at 1–2 km resolution.",
  "AKATSUKI":
    "JAXA's Venus Climate Orbiter (PLANET-C, COSPAR 2010-020D). Launched 20 May 2010 on an H-IIA F17, a ceramic nozzle/valve failure aborted its 500 N OME burn during VOI-1 on 6–7 December 2010 after ~153 s, leaving it on a 202.3 d heliocentric rescue orbit (569 km Venus flyby). After jettisoning ~65 kg of unusable oxidizer in October 2011 and executing 259 m/s of perihelion phasing burns plus an 88.7 m/s DV4 in July 2015 with its four 23 N hydrazine RCS thrusters, Akatsuki performed a 195.6 m/s VOI-R1 on 7 December 2015 into a 413 × 440,000 km retrograde equatorial Venus orbit (~10.5 d after trim) and operated until April 2024.",
  "BEPICOLOMBO":
    "Joint ESA/JAXA flagship dual-orbiter Mercury mission (COSPAR 2018-080A: MTM + MPO + Mio/MMO + MOSIF). Launched 20 October 2018 on an Ariane 5, its Mercury Transfer Module used two QinetiQ T6 gridded ion thrusters (290 mN, Isp 4,300 s) across nine planetary gravity assists (1 Earth, 2 Venus, 6 Mercury) over eight years before separating the MTM on 3 September 2026 and entering Mercury orbit in November 2026.",
  "01_CE1":
    "China's first lunar orbiter. Constrained by Long March 3A payload capacity, Chang'e-1 used an innovative 16 h → 24 h → 48 h highly elliptical Earth phasing orbit sequence, entering trans-lunar injection on 31 October 2007 after three perigee burns. Three lunar orbit insertion burns placed it into a 200 km, 90° polar circular orbit before a controlled lunar impact in March 2009.",
  "02_CE2":
    "Pathfinder for Phase II of China's Lunar Exploration Program and the first Chinese mission launched directly into a 212.8 × 380,000 km trans-lunar trajectory by a Long March 3C, cutting transit time to ~4.7 days. After 12 h → 3.5 h → 100 km braking burns and high-resolution imaging of Sinus Iridum for Chang'e-3, it departed to Sun-Earth L2 and performed a close flyby of asteroid 4179 Toutatis.",
  "03_CE3":
    "China's first extraterrestrial soft landing and rover mission (Yutu). Weighing 3,780 kg at launch with a 7,500 N variable-thrust main engine, it flew a ~4.7-day direct transfer, entered a 100 km circular orbit via a single high-thrust LOI burn, descended into a 100 × 15 km staging orbit, and soft-landed in northwestern Mare Imbrium.",
  "04_CE5T1":
    "Chang'e-5 re-entry return test vehicle ('Xiaofei'). Following a classic figure-8 free-return trajectory with a ~12,000 km far-side perilune flyby, it returned to Earth after ~8 days without a major lunar braking burn to validate skip re-entry near escape velocity, while the service module continued on an extended mission to Earth-Moon L2 and lunar orbit.",
  "05_Queqiao":
    "Humanity's first communications relay satellite operating in an Earth-Moon L2 Halo orbit, providing continuous telemetry and data relay for the Chang'e-4 far-side landing. A ~100 km lunar gravity-assist flyby and braking burn on 25 May 2018 injected it onto the L2 manifold, followed by Halo Orbit Insertion (HOI) on 14 June.",
  "06_CE4":
    "Humanity's first soft landing and rover exploration on the lunar far side (Von Kármán crater in the South Pole-Aitken basin, carrying Yutu-2). Retaining the Chang'e-3 direct trans-lunar transfer and 7,500 N variable-thrust capture architecture, it landed with continuous relay support from Queqiao at Earth-Moon L2.",
  "07_CE5":
    "China's first robotic lunar sample-return mission (8,200 kg four-module stack). During the 23-day primary mission, its 3,000 N engine performed two LOI burns into a 200 km orbit; after landing, sampling, and the first robotic lunar orbit rendezvous, 4×150 N thrusters executed TEI-1/2 to return 1,731 g of lunar regolith. Post-separation, the orbiter conducted a ~420-day extended mission to Sun-Earth L1 and humanity's first cislunar Distant Retrograde Orbit (DRO).",
  "08_DRO_AB":
    "Chinese Academy of Sciences cislunar Distant Retrograde Orbit (DRO) twin-satellite pathfinder. After a YZ-1S upper-stage anomaly left the pair stranded in a 525 × 134,000 km orbit, flight controllers spent 123 days executing multi-rev perigee rescue burns with onboard 80 N thrusters and lunar gravity assists to insert both spacecraft into a stable cislunar DRO.",
  "09_Queqiao2":
    "Core relay satellite for Phase IV of China's Lunar Exploration Program (co-manifested with Tiandu-1/2). After a ~4.7-day direct transfer and capture, it entered a 24-hour 300 × 15,728 km, 54.8° inclination, 90° argument-of-perilune Elliptical Lunar Frozen Orbit (ELFO), hovering over the lunar south pole to support Chang'e-6, -7, and -8.",
  "10_CE6":
    "Humanity's first lunar far-side sample-return mission (also carrying Pakistan's ICUBE-Q CubeSat). Driven by illumination and landing geometry at Apollo basin in the South Pole-Aitken region, Chang'e-6 used a 136.5° retrograde lunar orbit via three LOI burns into a 200 km circular orbit, successfully returning 1,935.3 g of far-side samples to Siziwang Banner, Inner Mongolia.",
  "APOLLO_08":
    "Humanity's first crewed mission to leave low Earth orbit and orbit another celestial body (Borman, Lovell, Anders). The Saturn V S-IVB J-2 injected Apollo 8 onto a free-return trans-lunar trajectory; the SPS performed LOI-1/2 into a ~111 km orbit for 10 lunar revolutions before TEI returned the crew safely to Earth.",
  "APOLLO_10":
    "Full dress rehearsal for the Apollo 11 Moon landing. Carrying the complete Lunar Module ('Snoopy') to lunar orbit for the first time, the crew undocked, descended to 14.4 km above the Sea of Tranquility landing zone, completed lunar orbit rendezvous, and returned safely to Earth.",
  "APOLLO_11":
    "Landmark first crewed lunar landing (Armstrong, Aldrin, Collins). Following a 335 s S-IVB J-2 TLI burn, the SPS executed LOI-1/LOI-2 into a ~101 × 123 km retrograde lunar orbit; after Eagle landed at Tranquility Base and redocked, SPS TEI precisely targeted the -6.48° Earth re-entry corridor.",
  "APOLLO_12":
    "First Apollo mission to fly a hybrid trajectory for pinpoint landing accuracy, touching down just ~163 m from Surveyor 3 in Oceanus Procellarum. The ~10.2-day mission validated precision lunar navigation for subsequent Apollo flights.",
  "APOLLO_13":
    "Spaceflight's most famous rescue mission. After an outbound Service Module No. 2 oxygen tank explosion disabled the SPS, the crew used Lunar Module 'Aquarius' as a lifeboat, swung 254 km behind the Moon, and fired the 43.9 kN TRW LMDE for 242 s at PC+2 to shorten return time and hit the Earth re-entry corridor.",
  "APOLLO_14":
    "Return-to-flight mission following Apollo 13, landing at the originally targeted Fra Mauro highlands to sample ancient Imbrium basin impact ejecta and return safely to Earth.",
  "APOLLO_15":
    "First J-mission to enter a high-inclination lunar orbit and land at Hadley-Apennine, deploying the first Lunar Roving Vehicle (LRV) and releasing the PFS-1 lunar subsatellite with significantly increased propellant and payload mass.",
  "APOLLO_16":
    "First crewed landing in the ancient lunar highlands (Descartes Highlands) with extended LRV traverses, releasing the PFS-2 scientific subsatellite and revising models of highland volcanism and impact geology.",
  "APOLLO_17":
    "Final Apollo crewed lunar landing and the only mission to carry a professional geologist (Harrison Schmitt), setting Apollo records for longest lunar surface stay (75 h) and largest sample return (110.5 kg).",
  "ARTEMIS_1":
    "NASA's first uncrewed integrated lunar flight test (SLS Block 1 + Orion CM-002 / ESM-1). Injected by the ICPS RL10B-2, Orion flew a 130 km Outbound Powered Flyby (OPF) and DRO Insertion (DRI) for a 6-day stay in a ~67,000 km lunar DRO—reaching 432,210 km from Earth—before DRD, a 128 km Return Powered Flyby (RPF), and ~11 km/s Pacific splashdown after 25.45 days.",
  "ARTEMIS_2":
    "Humanity's first crewed lunar flyby since Apollo 17 in 1972 (4 astronauts aboard Orion CM-003 Integrity / ESM-2). Launched 1 April 2026 into a 192 × 70,174 km high Earth parking orbit for one systems-checkout revolution, Orion fired its OMS-E engine for autonomous TLI, swung 6,545 km past the lunar far side on 6 April (setting a crewed distance record of 406,771 km), and splashed down off San Diego on 11 April after 9 d 1 h 32 min.",
  "ARTEMIS_P1":
    "Humanity's first deep-space repurposed mission to enter Earth-Moon L1/L2 Lissajous orbits (reassigned from THEMIS-B/C). Probe P1 transitioned via L2 Lissajous into a retrograde equatorial lunar orbit while P2 entered a prograde orbit via L1 to jointly study cislunar plasma and magnetotail physics.",
  "CAPSTONE":
    "Pathfinder for NASA's Lunar Gateway 9:2 synodic-resonant Near-Rectilinear Halo Orbit (NRHO). Launched by Rocket Lab's Electron and Lunar Photon onto a C3 ≈ -0.58 km²/s² ballistic lunar transfer, the 25 kg 12U CubeSat reached a ~1.48M km Sun-Earth WSB apogee over 132.7 days before inserting directly into the southern 9:2 NRHO without a large capture burn.",
  "CHANDRAYAAN_3":
    "ISRO's first successful lunar soft landing near the south polar region (69.37°S, Statio Shiv Shakti). After multi-rev Earth phasing and polar lunar orbit lowering, the Vikram lander separated and completed powered descent while the Propulsion Module (PM) used surplus fuel to return from lunar orbit back to high Earth orbit.",
  "CLEMENTINE":
    "Joint BMDO/NASA Deep Space Program Science Experiment (DSPSE). Using two elliptical Earth phasing orbits and a two-stage 489 N bipropellant LOI, it mapped the Moon from a 5-hour 400 × 2,940 km polar orbit (i ≈ 90°) before departing into a 19-day high Earth orbit.",
  "EXOMARS_TGO":
    "Joint ESA/Roscosmos Mars atmospheric trace-gas mission (4,332 kg launch mass). Its 424 N S400-15 main engine performed a ~348 m/s deep-space maneuver (DSM-1) on 28 July 2016; after releasing the 577 kg Schiaparelli EDM on 16 October and executing an orbit-raising burn, a 142-minute MOI placed TGO into a 4-Sol capture orbit, followed by 11 months and >950 aerobraking passes to reach its ~400 km science orbit.",
  "GRAIL":
    "NASA Discovery dual-spacecraft lunar gravity mapping mission (Ebb & Flow). Both probes flew low-energy ballistic transfers via the ~1.49M km Sun-Earth L1 weak stability boundary, staggered by ~25 hours for 22 N finite-burn lunar capture, mapped from 55 km and 23 km polar formations, and concluded with controlled north-pole impacts.",
  "HITEN":
    "Japan's first lunar probe and the first mission in history to achieve a low-energy Weak Stability Boundary (WSB) ballistic lunar capture. After releasing the 12 kg Hagoromo subsatellite on its first lunar swingby, Hiten looped ~1.45M km into the Sun-Earth WSB, captured into lunar orbit, and impacted the Moon in 1993.",
  "HOPE":
    "United Arab Emirates' first interplanetary mission (Emirates Mars Mission / Al-Amal). Launched 19 July 2020 on an H-IIA F42 onto a C3 = 13.30 km²/s² transfer, its six 113 N hydrazine thrusters (678 N) fired for 27 minutes on 9 February 2021 into a 33.7 h capture orbit, followed by apoapsis Transition-to-Science Maneuvers (TSM) raising periapsis to 20,000 km for a 55 h global diurnal Mars weather orbit.",
  "KAGUYA":
    "JAXA's flagship lunar science orbiter (SELENE), equipped with a 500 N main engine and two VLBI/relay subsatellites (Okina at 2,400 km and Ouna at 800 km). The main orbiter mapped from 100 km and 50 km polar orbits before a controlled impact near Gill crater.",
  "LADEE":
    "NASA's Lunar Atmosphere and Dust Environment Explorer, carrying the Lunar Laser Communication Demonstration (LLCD). After 3.5 elliptical Earth phasing orbits and three retrograde LOI burns with its 455 N main engine into a 240 km commissioning orbit, it lowered to a 20 × 60 km ultra-low equatorial retrograde science orbit before impacting the far side.",
  "LCROSS":
    "NASA low-cost lunar south-pole water-ice impactor. The 621 kg Shepherding Spacecraft and 2,249 kg Centaur upper stage flew together through a 23 June 2009 lunar gravity assist into a three-rev high-inclination LGALRO (112.5 d), separating prior to impact so the Shepherding Spacecraft flew through Centaur's ejecta plume exactly 4.00 minutes later.",
  "LRO":
    "NASA's longest-serving, highest-resolution lunar mapping orbiter, co-launched with LCROSS. After a 4.5-day direct transfer and five 356 N hydrazine finite-burn LOI stages (LOI-1~5) into a 30 × 216 km quasi-frozen polar commissioning orbit, MOI-1/2 transitioned it into a 50 × 50 km (113 min) polar mapping orbit.",
  "LUNAR_PROSPECTOR":
    "NASA's first Discovery-class lunar mission, using a spin-stabilized bus with 2×22 N axial hydrazine thrusters. After a 105-hour direct transfer and three LOI burns into a 100 km polar orbit, extended-mission burns lowered it to 40 km and 30 km before a controlled south-pole impact.",
  "MAGELLAN":
    "NASA's landmark Venus radar-mapping and gravity-science orbiter (COSPAR 1989-033B). Deployed from Space Shuttle Atlantis (STS-30) on 4 May 1989 atop an IUS booster onto a 1.5-rev Type IV trajectory, its Star 48B solid rocket motor fired for ~84 s on 10 August 1990 into a polar elliptical mapping orbit (294 × 8,467 km, i=85.5°). Between May and August 1993, Magellan performed humanity's first planetary aerobraking campaign (730 drag passes, ~1,220 m/s equivalent Δv saved with zero propellant) to circularize into a 197 × 541 km (94 min) gravity-mapping orbit.",
  "MARINER_10":
    "NASA's historic Mariner Venus-Mercury 1973 probe (COSPAR 1973-085A), humanity's first mission to use an interplanetary gravity assist and the first spacecraft to visit Mercury. Launched 3 November 1973 on an Atlas-Centaur, it flew 5,768 km past Venus on 5 February 1974 into a 2:1 solar resonant orbit with Mercury, completing three Mercury flybys (29 Mar 1974, 21 Sep 1974, 16 Mar 1975 — closest pass 327 km) until exhausting GN2 attitude gas on 24 March 1975.",
  "MESSENGER":
    "NASA/JHU-APL's MErcury Surface, Space ENvironment, GEochemistry, and Ranging orbiter (COSPAR 2004-030A), the first spacecraft to orbit Mercury. Launched 3 August 2004 on a Delta II 7925H, it executed six planetary gravity assists (1 Earth, 2 Venus, 3 Mercury) and five LEROS-1b 645 N deep-space maneuvers over 6.6 years before Mercury Orbit Insertion on 18 March 2011 into a 12 h polar orbit, later lowered to 8 h via OCM-7/8 until its controlled surface impact on 30 April 2015.",
  "MARS_2020":
    "NASA's flagship Mars sample-caching and extraterrestrial rotorcraft mission carrying the 1,025 kg Perseverance rover and 1.8 kg Ingenuity helicopter. Launched 30 July 2020 on an Atlas V 541 (C3 = 14.46 km²/s²) and targeted via TCM-1/2/3, it jettisoned its 539 kg cruise stage on 18 February 2021, entered Mars's atmosphere at 128 km (-15.5° FPA), and soft-landed in Jezero Crater via 21.5 m supersonic chute and Sky Crane.",
  "MARS_EXPRESS":
    "ESA's first Mars mission, exploiting the historic 2003 Mars opposition low-energy window (C3 = 8.79 km²/s²). After releasing the 60 kg Beagle 2 lander on 19 December 2003, its 420 N S400 engine executed a 32.3-minute Christmas Day MOI into a 10.33-day capture orbit, followed by apoapsis polar plane-change and three apoapsis-lowering burns (AL-1/2/3) into its 204 × 10,193 km (6.72 h) quasi-polar science orbit.",
  "MARS_ODYSSEY":
    "Longest-operating spacecraft in Mars orbit (active since 2001) and key communications relay for Spirit, Opportunity, Curiosity, and Perseverance. Launched 7 April 2001 on a Delta II 7925, its 695 N LEROS-1B main engine fired for 19.7 minutes on 24 October into an 18.6 h capture orbit, followed by 76 days and 332 propellant-free aerobraking passes (~1,080 m/s Δv) into a ~400 × 400 km sun-synchronous mapping orbit.",
  "MAVEN":
    "NASA's Mars Atmosphere and Volatile EvolutioN orbiter dedicated to upper-atmosphere escape and climate history. Launched 18 November 2013 on an Atlas V 401 (C3 = 12.22 km²/s²), its six MR-107U hydrazine thrusters (1,020 N) fired for 37.5 minutes on 22 September 2014 into a 34.8 h orbit, then lowered via PRM-1/2/3 and PLM into a 150 × 6,300 km (4.54 h) science orbit.",
  "MOM":
    "ISRO's Mars Orbiter Mission (Mangalyaan), making India the first Asian nation to reach Mars orbit on its first attempt. Launched 5 November 2013 on PSLV-C25, it completed six Earth-bound orbit-raising burns and TMI (530.95 kg propellant, 806.25 kg departure mass, C3 = 9.82 km²/s²), then fired its 440 N LAM on 24 September 2014 (Δv = 1,102.7 m/s) into a ~422 × 76,994 km (72.69 h) orbit.",
  "MRO":
    "NASA's flagship high-resolution Mars mapping and relay orbiter (carrying HiRISE). Launched 12 August 2005 on an Atlas V 401 (C3 = 16.32 km²/s²), its six MR-107N thrusters (1,020 N) fired for 27 minutes on 10 March 2006 into a 35.5 h orbit, followed by 445 aerobraking passes (~1,200 m/s propellant-free Δv) into a 255 × 320 km (112 min) sun-synchronous science orbit.",
  "PIONEER_10":
    "Humanity's first spacecraft to traverse the asteroid belt, make a close flyby of Jupiter, and achieve solar-system escape velocity. Launched 3 March 1972 on an Atlas-Centaur/Star-37E, it flew 206,000 km (2.89 R_J) past Jupiter on 4 December 1973, crossed Neptune's orbit in June 1983, transmitted its last signal in January 2003, and continues toward Taurus (~142.3 AU from the Sun by late 2026).",
  "PIONEER_11":
    "Humanity's first spacecraft to visit Saturn and its ring system. Launched 6 April 1973, it executed a pivotal Saturn-retargeting burn on 26 April 1974 before skimming 1.60 R_J past Jupiter's polar region on 3 December 1974 to sling across the inner solar system; on 1 September 1979 it passed 21,000 km above Saturn's cloud tops through the ring plane, blazing the trail for Voyager, and reached ~121 AU by late 2026.",
  "SLIM":
    "JAXA's Smart Lander for Investigating Moon precision-landing demonstrator. Flying a Sun-Earth WSB low-energy transfer to lunar capture on Christmas Day 2023, it achieved a 100 m-class pinpoint soft landing on the slope of Shioli crater west of Mare Nectaris on 19 January 2024.",
  "SMART_1":
    "ESA's first lunar mission and humanity's first deep-space flight to spiral from geostationary transfer orbit to lunar resonance capture using solar electric propulsion (PPS-1350-G Hall thruster, 68 mN, Isp 1,640 s), ending with a controlled impact in Lacus Excellentiae.",
  "TIANWEN_1":
    "China's first independent Mars mission, achieving orbiting, landing, and roving in a single launch. Sent onto a Mars transfer by Long March 5 Y4 (5,000 kg), it executed a 9 October 2020 deep-space maneuver (DSM) and 202-day cruise before a 3,000 N MOI burn on 10 February 2021; after polar plane-change and 2-Sol parking reconnaissance, it released the 1,285 kg Zhurong lander/rover for soft landing in Utopia Planitia on 14 May 2021 while the orbiter moved into an 8.2 h relay orbit and 7.08 h global remote-sensing orbit.",
  "VENUS_EXPRESS":
    "ESA's first mission to Venus (COSPAR 2005-045A), adapting the Mars Express bus for the inner solar system. Launched 9 November 2005 on a Soyuz-Fregat, its 400 N S400 main engine fired for ~50 min on 11 April 2006 (1,255 m/s) into a 9-day polar capture orbit, then lowered via ALM-1..5 and PCM-1 into a 24 h polar science orbit (250 × 66,547 km). After 8.5 years of atmospheric and surface mapping it performed the 2014 aerobraking campaign down to 129.2 km before entering Venus's atmosphere in early 2015.",
  "VOYAGER_1":
    "The farthest human-made object from Earth. Launched 5 September 1977 on a Titan IIIE/Centaur (C3 = 105.2 km²/s²), it flew past Jupiter on 5 March 1979 and Saturn/Titan on 12 November 1980, deflecting 35° north of the ecliptic; after capturing the iconic 'Pale Blue Dot' portrait in 1990, it crossed the heliopause into interstellar space on 25 August 2012 and reached ~172.6 AU by late 2026.",
  "VOYAGER_2":
    "The only spacecraft in history to visit all four giant planets (Jupiter, Saturn, Uranus, and Neptune). Exploiting a once-in-175-year outer-planet alignment on 20 August 1977, it executed gravity assists at Jupiter (1979), Saturn (1981), Uranus (1986), and Neptune/Triton (1989, 29,613 km closest approach) to complete the epic Grand Tour, crossing into interstellar space on 5 November 2018 and reaching ~144.8 AU by late 2026.",
  "ICE_ISEE3":
    "Humanity's first Sun-Earth L1 halo orbiter and first spacecraft to fly past a comet. After five lunar swingbys in 1983 (decisive 119.4 km pass on 22 December 1983), it flew 7,862 km past 21P/Giacobini-Zinner on 11 September 1985. Reconstructed from the final <1-rev comet-intercept arc (1984-10-01) using real JPL Horizons 90000319 ephemeris.",
  "SAKIGAKE":
    "ISAS Sakigake (MS-T5), Japan's first deep-space probe. Launched 7 January 1985 on M-3SII-1, it performed a sunward 6.99M km flyby of 1P/Halley on 11 March 1986. Reconstructed directly against real JPL Horizons 1P/Halley ephemeris.",
  "SUISEI":
    "ISAS Suisei (PLANET-A), twin to Sakigake. Launched 18 August 1985 on M-3SII-2, it imaged Halley's hydrogen coma and flew 151,000 km sunward of 1P/Halley on 8 March 1986. Reconstructed directly against real JPL Horizons 1P/Halley ephemeris.",
  "CONTOUR":
    "NASA's Discovery-class Comet Nucleus Tour spacecraft, lost on 15 August 2002 during its Star 30BP solid-rocket Earth-escape burn. Propagates the post-breakup CONTOUR-A debris orbit directly against real JPL Horizons -204 (OD20A).",
  "PROCYON":
    "A 67 kg JAXA/University of Tokyo deep-space microsat co-launched with Hayabusa2 on H-IIA F26 (3 December 2014). It fired its I-COUPS 330 uN xenon ion thruster from 22 February to 10 March 2015 before a grid short aborted its 2000 DP107 flyby. No public ephemeris exists in Horizons/NAIF/DARTS.",
  "NEA_SCOUT":
    "NASA's 6U solar-sail CubeSat deployed from Artemis I on 16 November 2022 to target near-Earth asteroid 2020 GE; no communications were established after deployment. Reconstructed from the predicted JPL Horizons -182 trajectory (neas_trj_ops_od000v4).",
  "ODIN":
    "AstroForge's commercial near-Earth asteroid probe (target 2022 OB5), launched 27 February 2025 as an IM-2 rideshare on Falcon 9 and declared lost on 6 March 2025. Reconstructed from the predicted JPL Horizons -10001001 trajectory.",
};

export function translateDataStringToEn(raw) {
  if (typeof raw !== "string" || !raw) return raw;
  if (EXACT_EN[raw]) return EXACT_EN[raw];
  // Fast path: no CJK characters
  if (!/[\u4e00-\u9fff]/.test(raw)) return raw;

  let s = raw;
  // Parametric benchmark & metric patterns
  s = s.replace(/^JPL Horizons 巡航实测比对 \((\d+) 点\)$/, "JPL Horizons Cruise Ephemeris Comparison ($1 pts)");
  s = s.replace(/^JPL Horizons 行星巡游段实测比对 \((\d+) 点\)$/, "JPL Horizons Planetary Tour Comparison ($1 pts)");
  s = s.replace(/^JPL Horizons (\d{4}) 年末星际位置 \((\d+) 点\)$/, "JPL Horizons End-$1 Interstellar Position ($2 pts)");
  s = s.replace(/^初始捕获轨道 \(Horizons (-\d+)\)$/, "Initial Capture Orbit (Horizons $1)");
  s = s.replace(/^离地逃逸能量 C3 \(Horizons (-\d+)\)$/, "Earth Escape Energy C3 (Horizons $1)");
  s = s.replace(/中位相对误差 /g, "Median rel. error ");
  s = s.replace(/位置 RMSE /g, "Pos RMSE ");
  s = s.replace(/速度 RMSE /g, "Vel RMSE ");
  s = s.replace(/\(偏差 ([^)]+)\)/g, "(offset $1)");
  s = s.replace(/\(余量 ([^)]+)\)/g, "(margin $1)");
  s = s.replace(/\(分离 ([^)]+)\)/g, "(sep $1)");
  s = s.replace(/\(耗油 ([^)]+)\)/g, "(prop $1)");
  s = s.replace(/\(高度 ([^)]+)\)/g, "(alt $1)");
  s = s.replace(/\(距地 ([^)]+)\)/g, "($1 from Earth)");
  s = s.replace(/气动 Δv=/g, "Aero Δv=");
  s = s.replace(/0 kg 油/g, "0 kg prop");
  return s;
}
