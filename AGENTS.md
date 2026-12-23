# AGENTS.md

本文件面向在本仓库协作的 AI Agent 与开发者，定义项目愿景、目录结构、动力学与工程数据铁律、新增任务流程、3D WebUI 规范以及验证与开源合规准则。

---

## 1. 项目定位与愿景

**项目正式名称**：**ASTRAEA（星轨志）** — *Archival Spacecraft Trajectory Reconstruction & Ephemeris Atlas*（人类地外航天任务高精度轨道重构图谱）。

本项目致力于构建一套**统一高精度轨道动力学重构平台与 3D 交互展示系统**，核心目标包括：

1. **全生命周期高精度动力学重构人类所有地外航天任务**：已覆盖地月系（中/美/日/欧/印/韩）、火星、金星、水星、外行星与星际、小天体、太阳与深空观测站**七大天体域**（最新计数以 `MISSIONS_TODO.md` 为唯一真值）。**废止“仅仿真转移段”的限制**——凡有权威文献、官方飞行报告或实测轨道数据支撑的在轨阶段（包括发射与转移、捕获/飞越、引力借力、长期工作轨道驻留、多星/着陆器/探头分离、着陆/采样返回、拓展任务、大气制动/再入或受控撞击），均持续仿真至有据可查的最终任务阶段。
2. **全真实工程参数**：航天器发射质量、干重、各级分离质量、发动机推力与比冲 ($I_{sp}$)、光压/气动参数与历史历元均严格取材于权威文献与官方飞行报告，拒绝编造占位参数。
3. **高还原度全阶段轨道机动策略**：以 7D 变质量有限推力积分还原真实点火序列（TLI、MCC、LOI、HOI、DRO 入轨与分离后拓展变轨、TEI、PC+2、自由返回、日地 L2/小行星飞越、再入界面、受控撞月等），忠实复现历史飞行事件与特殊轨控策略。
4. **精美 3D WebUI 与详实工程数据展示**：提供交互式 3D 轨道可视化与航天任务控制室风格的工程数据面板，将高精度仿真轨迹、实时遥测、机动明细、历史偏差对比与权威文献溯源融为一体。

---

## 2. 仓库目录结构

```text
.
├── AGENTS.md                         # 本指南
├── MISSIONS_TODO.md                  # 人类已发射地外航天任务重构总表与平台待办清单（实时维护）
├── .agents/skills/spacecraft-trajectory-reconstruction/  # 航天器高精度轨道动力学重构 Skill（求解器配方、避坑手册与质检脚本）
│   ├── SKILL.md                      # 端到端重构流程、12类任务架构→求解器决策表与高频避坑速查
│   ├── references/                   # 力学数值、12类打靶配方、24条踩坑诊断与导出校验规范
│   └── scripts/audit_trajectory.py   # 轨迹 CSV 质检脚本（单调性/NaN/质量/地月及金火水木土天海/太阳穿体/LLO混叠/跳变）
├── hpop/                             # 核心 Python 高精度轨道动力学包 (lunar-hpop, Python >= 3.12, uv 管理)
│   ├── pyproject.toml                # 依赖与构建配置 (numpy, scipy, jplephem, matplotlib; 可选 [papers]: pypdf)
│   ├── src/lunar_hpop/
│   │   ├── constants.py              # 天文与物理常数 (km, s, kg)
│   │   ├── time_frames.py            # UTC/JD TDB 转换、地月/日地旋转系 (Synodic)、VNB 坐标系、天体自转矩阵
│   │   ├── elements.py               # 轨道根数与笛卡尔状态互转 (coe_to_rv / rv_to_coe)
│   │   ├── ephemeris.py              # JPL DE440s 星历读取与 C2 三次样条滑窗缓存
│   │   ├── gravity.py                # Pines 无极点奇异归一化球谐引力场计算器
│   │   ├── forces.py                 # 统一 HPOP 力学模型 (球谐/多体/双锥形光压/平滑大气/1PN 相对论)
│   │   ├── propagator.py             # DOP853 积分器、7D 变质量有限推力引擎、CSV & CCSDS OEM v2.0 导出
│   │   ├── targeting.py              # 微分修正打靶器 (直飞入轨/自由返回/L2 Halo/DRO/有限推力转移)
│   │   ├── interplanetary.py         # 行星际日心/行星中心 HPOP、SOI 切换、多体借力与内行星/外行星通用工具
│   │   ├── missions.py / apollo_missions.py / us_lunar_missions.py / intl_lunar_missions.py ... # 月球任务族
│   │   ├── mars_missions.py / magellan_mission.py / venus_*_missions.py / mercury_*.py / bepicolombo_mission.py # 内行星任务族
│   │   ├── pioneer_missions.py / voyager_missions.py / galileo_mission.py / cassini_mission.py / juno_mission.py / juice_mission.py / europa_clipper_mission.py / new_horizons_mission.py # 外行星任务族
│   │   ├── small_body_missions.py / small_body_wave4.py # 小天体任务族（含 7D SEP 电推）
│   │   └── plotting.py               # 静态验证与对比绘图
│   ├── scripts/                      # setup_data.py, verify_hpop.py, fetch_inner_horizons.py 及各任务/批次 run_*.py 与 validate_*.py
│   ├── data/                         # 星历 (de440s.bsp)、重力场与实测参考轨道缓存 flight_ephem/ (大文件不入 Git)
│   └── outputs/                      # 仿真产物 (trajectories/*.csv, oem/*.oem, figures/*.png, reports/*_summary.md, *_summary.json, *_validation.json)
├── papers/                           # 权威文献索引与本地论文库 (仅索引与脚本入 Git，PDF 原文不入库)
└── webui/                            # 3D 轨道可视化与工程数据展示 WebUI (Three.js + 中英双语 + 实时遥测)
    ├── build_data.py                 # 增量数据包构建器（支持 --only-inner / --only-small-body 等过滤参数）
    ├── serve.py                      # 多线程安全本地预览服务器（禁目录列表、禁脚本/隐藏文件访问）
    ├── astro.js                      # 前端历史闰秒/ΔT 表（1957–2026+）与天体自转角计算
    ├── spacecraft.js                 # 程序化 3D 航天器模型库、按域通用回退模型与分支装配工厂
    ├── i18n_data_en.js               # 英文任务简介与双语本地化字典
    ├── assets/spacecraft/            # 官方/公有领域航天器与任务实拍档案图 (<MISSION_ID>.jpg)
    └── data/                         # 前端消费的 catalog.json 与 missions/<MISSION_ID>.json
```

---

## 3. 动力学建模与工程数据铁律

所有涉及轨道仿真、力学模型和任务参数的修改，必须严格遵守以下约束：

### 3.1 单位制、坐标系与时间基准
- **内部计算单位**：严格统一为 `km`、`s`、`kg`；仅在界面展示或报告汇总时按规范换算（如 $\Delta v$ 使用 `m/s`，推力使用 `N`）。
- **坐标系**：动力学积分默认在**地心 EME2000/ICRF**（扩展至行星际任务时支持日心/目标天体中心 ICRF）进行；可视化与分析支持向地月/日地旋转会合系（Synodic）及 VNB 轨道系无损转换。
- **时间基准**：动力学积分与星历查询使用 `JD TDB`；任务历史事件、日志与导出文件统一使用 `UTC ISO-8601`（带 `Z` 后缀）。TDB↔UTC 转换统一采用内置 **IERS 历史闰秒表（1972–2026+）与 USNO 1957–1972 $\Delta T$ 节点**（`time_frames.py` 与前端 `webui/astro.js` 保持同源同步，严禁硬编码 `37.0` 秒或将 TDB 当作 UTC 直接格式化）。
- **物理常数唯一真值**：行星半径、扁率、引力常数等必须从 `lunar_hpop.constants` 导入（如 `R_MARS = 3396.19`、`F_EARTH`、`F_MARS`），严禁在脚本或校验器中私自重定义导致高度漂移。

### 3.2 统一高精度力学模型 (HPOP)
- **精密星历**：基于 JPL `DE440s`（必要时扩展至 `DE440`），涵盖地球、月球、太阳及主要行星（金/火/木/土，行星际任务按需扩展）。
- **非球形引力场**：使用无极点奇异的 Pines 归一化笛卡尔球谐算法（地球 EGM96 $8\times 8$、月球 LP165P/GRAIL $8\times 8$、火星 GMM-3 $8\times 8$、金星 MGNP180U $6\times 6$、水星 HgM008 $6\times 6$）；工作区缓冲区通过 `threading.local()` 实现线程安全，自适应截断在 `10–12 r_ref` 与 `26–30 r_ref` 区间采用 $C^1$ 三次 Hermite 平滑淡出，避免高阶积分器遭遇 $C^0$ 跳变。
- **完整摄动项**：中心体与非球形引力、多体三体引力、双锥形本影/半影太阳光压（SRP）、平滑 $C^1$ 高层大气阻力（地球/火星均按 WGS-84 / IAU 2015 扁球面半径估算高度，消除极区 ~20 km 偏差）、1PN 广义相对论修正。
- **数值积分、事件与 OEM 导出**：默认采用自适应 8 阶 Dormand-Prince（`scipy.integrate.solve_ivp(..., method="DOP853")`），终段高精度输出保持 `rtol=1e-10 ~ 1e-11`。**严禁**在 `solve_ivp` 事件回调中编写阶跃门控（如 `if t_s < t_min: return ±1e5`），须改为两阶段等待弧段积分或平滑非终止事件（`terminal=False`）后筛；`export_ccsds_oem` 跨脉冲/有限推力机动与时间断层自动拆分为多块 `META_START..META_STOP`（遵循 CCSDS 502.0-B-2）。

### 3.3 真实工程数据与溯源原则
- **零编造原则**：任何航天器的初始质量、干重、分级分离质量、推进系统推力与比冲 ($I_{sp}$)、发射与机动历元、目标轨道根数都必须来自权威数据源（如 NASA SP/NTRS、JPL DESCANSO、`papers/` 收录的同行评审论文、各国航天局官方公报）。
- **假设透明**：对于公开资料中确实缺失的次要摄动参数（如表面反射系数 $C_R$、阻力系数 $C_D$ 或等效迎风面积），必须采用合理的航天工程典型值，并在代码注释及导出 JSON 元数据中显式标注为工程估算值，严禁伪装成实测值。
- **文献绑定**：每个任务的数据定义与导出元数据中应保留可核查的参考文献来源（DOI / NTRS ID / 官方报告编号）。

### 3.4 全生命周期持续仿真与真实机动策略还原
- **全生命周期持续仿真原则（废止“仅仿真转移段”）**：
  - 严禁在进入初始工作轨道或转移段结束处人为截断仿真；**只要存在权威文献、官方飞行报告或实测轨道数据支持，就必须一直持续仿真至有据可查的最终任务阶段**（涵盖长期工作轨道驻留、组合体/多星分离后的分支轨道、月面采样返回、日地 L1/L2 或小行星等拓展任务、DRO-B 地月 3:2 共振巡游、受控撞月/再入回收等）。
  - **数据边界与假设透明**：对于长期稳定或准周期自然驻留段（如 DRO、Halo、冻结椭圆轨道），在无未公开机动的前提下按公开运行周期或最新官方确认节点合理外推，并在代码注释与导出元数据中写明起止依据；**严禁无文献或实测依据编造未公开机动**。
- **优先 7D 变质量有限推力**：主要轨道机动（TLI、LOI、HOI、DRO 入轨、分离后变轨、TEI、PC+2、日地 L2/小行星拓展转移等）必须使用真实发动机推力与比冲执行 7D 变质量有限推力积分，精确记录点火/关机 UTC、燃烧时长、耗油量、总 $\Delta v$ 与重力损失（`gravity_loss_ms`）。
- **尊重真实飞行剖面**：忠实还原历史任务特有的轨道构型与应急/拓展机动（例如阿波罗 13 号 PC+2 登月舱下降发动机点火、嫦娥二号日地 L2 与图塔蒂斯小行星拓展飞越、嫦娥五号 T1 自由返回与跳跃式再入及服务舱拓展、鹊桥号月球借力入地月 L2 Halo、DRO-A/B 异常入轨后的抢救性转移及 2024-08-28 分离后 DRO-A 长期驻留与 DRO-B 3:2 共振巡游）。

### 3.5 真实飞行轨道数据检索与实测对比铁律
- **全任务多数据源强制排查（完整或部分轨迹）**：对每一个任务都必须系统检索各公开数据源，核查能否下载到真实飞行的轨道/星历数据（无论覆盖完整全生命周期，还是仅覆盖转移、飞越、环月、驻留、返回等部分弧段），优先覆盖：
  - JPL **Horizons**（API / SPK）
  - **NAIF / NASA PDS**（SPICE `.bsp` 及 LRO / GRAIL / LADEE / ARTEMIS / Apollo 等任务归档）
  - **ESA PSA / ESA SPICE Service**（如 SMART-1 等）
  - **JAXA DARTS**（如 Kaguya / Hiten / SLIM 等）
  - **ISRO PRADAN**（如 Chandrayaan 系列）
  - **CNSA / GRAS / 国家空间科学数据中心**
  - **Space-Track / CelesTrak / SatNOGS / 公开深空测控跟踪归档**
  - **NASA NTRS 飞行报告与权威论文**附带的精密定轨状态矢量/历表
- **实测数据下载与可复现归档**：凡可公开获取的真实飞行轨道数据（完整或部分），须下载至 `hpop/data/flight_ephem/` 或提供可复现拉取脚本，并在元数据索引中记录数据源、URL/DOI、坐标系、时间基准与覆盖时间窗（大体积原始 `.bsp`/遥测文件不入 Git）。
- **强制同基准定量对比**：凡获取到真实飞行轨道的任务，必须将 HPOP 计算结果与真实飞行轨道统一转换至同一坐标系（如地心 EME2000/ICRF 或目标天体惯性系/旋转系）与同一时间基准（`JD TDB` / UTC）并在重叠时间窗内插值比对，输出定量偏差指标：三维位置误差（RMSE、中位数、最大误差，`km`）、速度误差（RMSE、最大误差，`m/s`）、轨道根数差（近/远拱点高度、倾角、偏心率）、关键事件时刻差与 $\Delta v$ 偏差；并将对比结果写入 `summary.json`、`summary.md`、对比验证图件 `.png` 及前端 `benchmarks`。
- **无公开实测轨迹时的留痕与降级原则**：若经排查确认某任务确无公开可下载的真实飞行轨道数据，**严禁跳过检索或隐瞒缺失**；须在任务元数据及 `summary.json` / `summary.md` 中显式写明已检索的数据源清单、检索结论（无公开轨道数据），并降级为与官方飞行报告或权威论文的关键节点、轨道根数与 $\Delta v$ 进行定量对照。

### 3.6 单一全生命周期动力学主轨与实测复现验收（强制）

- **有真实飞行数据也必须完整动力学复现**：JPL Horizons、NAIF/PDS/ESA/JAXA 等提供的航天器真实导航/重建星历，仅作为初值、物理参数辨识、稀疏校准及独立留出验收的参考。即使其连续覆盖全任务，也必须建立基于真实任务历史、可复现的 HPOP 动力学模型并数值积分生成轨迹，**不得将原始航天器星历、重采样/插值结果、逐点拟合或回放包装为 HPOP 仿真主轨**。天体精密星历用于力模型与参考系转换，不受此限。
- **完整性与物理连续性**：以可证实的航天器初始状态起算，按真实顺序连续积分至有据可查的任务末端；各阶段、参考系转换与多次机动的时间、位置、速度、质量必须自洽。仅允许有历史依据的点火、真实状态迁移或物理分离事件造成可解释的变化，严禁逐点/逐弧无物理依据地重置航天器状态、把导航解交界伪造成机动、用预测冒充实测，或将独立局部优化轨迹硬拼为全程主轨。
- **完整验收门禁**：保留明确的校准样本、留出样本与独立参考来源，按同历元、同参考系、同单位、同范围对位置、速度、轨道根数、关键事件与质量/推进剂闭合进行定量验收；逐阶段核查实际采样范围、跨阶段接缝、物理审计及回归结果。优先使用有出处的任务精度/工程验收容差，禁止自设宽松阈值、以局部 RMSE 或 `converged=True` 冒称全程高精度；同一导航解的时间留出不能冒称独立测轨。
- **每个独立航天器仅保留一条对外发布的完整高精度主轨迹**：局部重构变体、历史旧解、敏感性试验、失败试验和官方参考星历只作为内部开发、误差对照与回归证据，不得作为并列的最终轨道产品。实际分离后的不同航天器各自具有独立主轨，不与同一航天器的模型变体混淆。只有全生命周期连续重构及对应精度门禁均通过后，才可将唯一新主轨原子化替换到 `hpop/outputs/`、OEM、任务摘要、验证报告与 WebUI 数据；保留可追溯的内部备份。
- **不可验证不等于已完成**：若任务资料、实测数据、点火/状态或导航解连续性存在缺口，应继续排查并进行物理合理、来源可追溯的补足实验；确实无法验收时记录准确的已验证区段、缺口、未满足的门槛与下一步，不得声称已完成全周期高精度重构，也不得以真实星历代替动力学复现。

---

## 4. 新增航天任务的标准工作流

> **推荐先读项目 Skill**：在新增航天任务重构、设计/调试打靶求解器，或排查 `DOP853`、有限推力拼接、星历与采样混叠问题前，先阅读并遵循 `.agents/skills/spacecraft-trajectory-reconstruction/SKILL.md`（及其 `references/` 下的专题手册）。

每接入一个新的地外航天任务，按以下 6 步闭环推进：

1. **文献、工程参数与真实飞行轨道数据调研**：检索并核验权威资料，在 `papers/` 对应索引中登记文献与 DOI，将核验后的工程参数写入任务规范结构（`dataclass`），注明来源；同时排查 JPL Horizons、NAIF/PDS、ESA PSA、JAXA DARTS、ISRO PRADAN、CNSA/GRAS、公开跟踪归档与飞行报告/论文附表，下载可获取的完整或部分真实飞行轨道数据至 `hpop/data/flight_ephem/`（若确无公开轨迹数据，须显式记录已检索数据源与结论）。
2. **HPOP 全生命周期轨迹与机动重构**：在 `hpop/src/lunar_hpop/`（或未来按天体域拆分的任务模块）实现有文献/官方报告/实测数据支撑的**全生命周期真实时间线**（发射、转移、捕获/飞越、长期工作轨道驻留、多星分离/交会对接、拓展任务、返回/再入、受控撞月或任务终结），在每个任务分段与元数据中注明数据截止依据，并确保与历史关键节点偏差可控且 `converged == True`。
3. **标准化产物导出**：输出完整轨迹 `.csv`、标准 `CCSDS OEM v2.0` (`.oem`)、验证图件 `.png` 以及包含“真实飞行数据/历史值 vs HPOP 复现值”定量对照与数据源溯源的 `summary.json` / `summary.md`（若无公开轨迹数据，则写入已检索数据源清单并降级为官方报告/论文关键节点与轨道根数对比）。
4. **物理、实测对比与回归校验**：运行 `verify_hpop.py` 及对应任务脚本，并对每条导出的轨迹 CSV 运行 `.agents/skills/spacecraft-trajectory-reconstruction/scripts/audit_trajectory.py`，同时核查 HPOP 结果与所下载真实飞行轨道数据（完整或部分）的同基准定量对比指标，确认无回归、无数值发散、时间戳严格单调、质量与推进剂消耗物理自洽（剩余质量严格大于干重）。
5. **接入 3D WebUI 目录（4 文件强制清单 + 零回退校验）**：
   - 下载官方/公有领域航天器档案图至 `webui/assets/spacecraft/<MISSION_ID>.jpg`（通过 Wikimedia Commons API 并携带合规 `User-Agent`，禁止盗链或失效链接）。
   - 更新 `webui/build_data.py` 四处注册表：`SPACECRAFT_IMAGES`、`PHASE_STYLE_RULES`（先从新生成的 CSV 提取全部唯一 `phase`，确保 100% 具备中英双语标签与配色，零 raw snake_case 回退）、`*_MISSION_META` 与对应 `*_ids` 列表。
   - 在 `webui/spacecraft.js` 新增程序化 3D 航天器模型并在 `createSpacecraftAssembly` 注册分发；在 `webui/i18n_data_en.js` 补全英文任务简介。
   - 运行增量构建（如 `.\hpop\.venv\Scripts\python.exe webui\build_data.py --only-inner <IDS>`），并执行 `node --check webui\spacecraft.js && node --check webui\i18n_data_en.js` 校验前端语法与 `catalog.json` 计数一致。
6. **同步更新 `MISSIONS_TODO.md` 并提交**：在同一次变更中将对应任务勾选为 `[x]`、补全任务 ID（如 ``(`MISSION_ID`)``），刷新顶部“进度总览”计数后以清晰 commit 提交。

### 4.1 多 Agent 并行批次推进规范（Wave 模式）
批量重构同类任务（每批建议 3–4 项任务）时，推荐采用“**并行只读调研 + 统一本地求解集成**”模式：
1. **并行子 Agent 调研**：按任务拆分 2–4 个只读子 Agent，各自核验权威工程参数（发射/干重/分离质量/推力/$I_{sp}$/历史历元/轨道目标）、检索 JPL Horizons / NSSDCA / NASA NTRS 实测星历与基准，以及定位 Wikimedia Commons 精确文件名。
2. **主 Agent 统一落盘**：复用同域最新已验证 Wave 模块与脚本导入（避免手写过时函数名），批量运行 HPOP → 全量 `audit_trajectory.py` → 4 文件 WebUI 补丁与增量构建 → `node --check` → 同步 `MISSIONS_TODO.md` → 单次原子提交。

---

## 5. 3D WebUI 与工程数据展示规范

WebUI 是项目面向公众与专业用户的核心窗口，开发与迭代须遵循以下原则：

### 5.1 前后端数据契约（严禁前端假算）
- **真值唯一来源**：前端展示的每一条轨道点列、天体位置、机动脉冲/有限推力弧段与瞬时遥测，必须直接来源于 `hpop` 的高精度导出数据（`webui/build_data.py` 对跨月/跨年的长生命周期轨迹及多星分离后的分支轨道采用分阶段自适应重采样与压缩，确保 60fps 流畅度），**禁止**在浏览器端用二体开普勒公式近似替代 HPOP 轨道。
- **标准化 JSON Schema**：前端消费的每个任务包应包含：
  - `metadata`：中英文任务名、国家/机构、发射年份、任务类型、权威文献引用列表。
  - `spacecraft`：质量剖面（初始/干重/分级）、主/辅发动机参数（型号、推力、$I_{sp}$）、几何与摄动参数及数据来源标注。
  - `maneuvers`：按时间排序的完整机动序列（事件名、发动机、点火/关机 UTC、时长、$\Delta v$、重力损失、推进剂消耗、坐标系）。
  - `trajectory`：分阶段（`phase`）的高精度采样点（时间 `jd_tdb` / `utc`、惯性系与旋转系位置速度、瞬时质量、瞬时距地/距月/距目标天体高度）。
  - `benchmarks`：关键指标的“真实飞行轨道/历史真实数据 vs HPOP 复现数据”偏差对比表；有公开实测轨迹（完整或部分）的任务优先展示重叠时间窗、位置/速度 RMSE、最大误差、关键事件/轨道根数偏差及数据源溯源链接；无公开轨迹数据时展示已检索数据源记录与官方报告/论文基准对照。

### 5.2 3D 可视化体验要求
- **多参考系无缝切换**：支持惯性系（EME2000/ICRF）与旋转会合系（Earth-Moon / Sun-Earth Synodic）一键切换，清晰展现 Halo、DRO、自由返回等三体轨道特征。
- **真实尺度与可视尺度切换**：提供真实比例与便于观察的增强天体比例切换，避免高轨道下天体不可见。
- **时间轴与飞行事件联动**：支持平滑拖动、多档倍速播放、一键跳转至任意历史事件节点（TLI、近月点、LOI、分离/交会、拓展变轨、TEI、EI、撞月/任务终结等），支持切换多星/组合体分离后的独立航天器分支，在 3D 轨道上高亮有限推力点火弧段并标注关键事件。
- **相机视角预设**：支持围绕地球、月球/目标天体、航天器第一/第三人称追踪及全景转移视角平滑切换。

### 5.3 工程数据面板与视觉美学
- **航天任务控制室美学**：深空高对比度暗色画布、精致的半透明毛玻璃/细边框 HUD 面板、高可读性排版；所有遥测数值与时间均使用等宽表格数字（`tabular-nums`）避免播放时抖动。
- **详实工程数据呈现**：
  - 实时遥测条：当前 UTC、任务阶段、距地/距月高度、相对速度、瞬时质量、实时轨道根数。
  - 航天器档案卡：发动机参数、质量预算分解、阶段质量变化曲线。
  - 机动与精度校验表：逐次点火明细 + 真实飞行轨道实测对比指标（位置/速度误差、根数差及数据源溯源链接）与历史实测 vs HPOP 复现误差对照 + 可点击文献溯源链接。
- **克制且不遮挡主体**：面板支持折叠/展开，确保 3D 轨道始终是视觉焦点，兼顾桌面端与常见宽屏分辨率。
- **前端工程与性能纪律**：
  - `webui/app.js` 播放循环中避免同帧重复调用 `updateViewDependentScales()`，切换至 `dossier` 档案视图时暂停 RAF 渲染循环，真实行星纹理加载完成后及时 `.dispose()` 回退纹理。
  - `webui/spacecraft.js` 已内置深空探测器 / 空间望远镜 / 立方星 / 行星轨道器四类按域通用回退模型，但新增任务仍须注册专属 3D 模型。
  - `webui/smooth_trajectories.py` 必须通过 `time_frames.jd_tdb_to_utc_iso` 转换 UTC，且默认仅处理月球任务 JSON，避免误改深空/行星际数据包。

---

## 6. 开发环境与常用命令

Python 计算后端位于 `hpop/`，使用 `uv` 管理虚拟环境（要求 Python `>= 3.12`）。在 Windows 仓库根目录可直接调用 `.\hpop\.venv\Scripts\python.exe`（或进入 `hpop/` 使用 `uv run python`）：

```bash
# 1. 安装/同步依赖与初始化 DE440s 星历（hpop/ 目录下）
cd hpop && uv sync && uv run python scripts/setup_data.py

# 2. 核心动力学物理与数值精度校验套件（修改核心算法后必跑）
.\hpop\.venv\Scripts\python.exe hpop\scripts\verify_hpop.py

# 3. 批量运行任务波次（示例：金星 Wave 4）
.\hpop\.venv\Scripts\python.exe hpop\scripts\run_venus_wave4.py

# 4. 轨迹 CSV 自动化质检（新增或修改任务后必跑；无动力纯弹道任务传 dry_mass - 0.1）
.\hpop\.venv\Scripts\python.exe .agents\skills\spacecraft-trajectory-reconstruction\scripts\audit_trajectory.py hpop\outputs\trajectories\<MISSION>_full.csv --dry-mass <DRY_KG>

# 5. WebUI 增量构建与前端语法校验（注意 node --check 每次仅检查单个文件，须用 && 串联）
.\hpop\.venv\Scripts\python.exe webui\build_data.py --only-inner <MISSION_IDS...>
node --check webui\app.js && node --check webui\astro.js && node --check webui\spacecraft.js && node --check webui\i18n_data_en.js
```

---

## 7. 代码质量、协作与开源合规准则

- **实时维护 `MISSIONS_TODO.md`（强制同步）**：`MISSIONS_TODO.md` 是本项目的唯一进度与待办真值表。每当完成任意航天任务的 HPOP 重构、完成核心引擎/3D WebUI 平台待办项、或人类新发射了地外航天任务时，必须在**同一次开发/提交中**实时更新 `MISSIONS_TODO.md`（勾选 `[x]`、追加新发射任务条目、并同步刷新顶部“进度总览”统计数字与统计截止日期），确保清单状态与代码库实际产出始终严格一致。
- **验证优先**：修改 `ephemeris.py`、`gravity.py`、`forces.py`、`propagator.py`、`targeting.py` 后，必须先运行 `verify_hpop.py` 确保 Pines 引力梯度误差（含南北极点）`< 1e-8`、二体守恒与星历校验全部 `PASS`。
- **路径与平台可移植性**：严禁在代码、脚本或配置中硬编码本机绝对路径（如 `D:\...`）或 Windows 专有命令（如硬编码 `curl.exe`、`.venv/Lib/site-packages`），统一基于 `pathlib.Path(__file__).resolve()` 与 `shutil.which` 解析。
- **开源版权与大文件治理**：
  - 严禁将受版权保护或未知许可的 PDF 论文原文提交到公共 Git 仓库；仓库中仅保留论文索引 Markdown（含 DOI/官方出处）及按需下载脚本，且 `papers/README.md` 不得残留指向被 `.gitignore` 拦截 `.pdf` 文件的 404 死链。
  - `.venv/`、`__pycache__/`、`*.log`、`videos/`、`*.mp4`、`*.wav`、大型二进制星历（如 `de440s.bsp`）、`hpop/data/flight_ephem/` 下下载的大体积真实飞行轨道/星历文件（如 SPICE `.bsp` 或原始跟踪归档）与临时缓存必须纳入 `.gitignore`，通过 `setup_data.py` 或可复现下载脚本自动化重建；Git 仓库中仅保留轻量级对比摘要、元数据索引与脚本。
- **中英双语友好**：核心元数据（任务名、阶段名、发动机名、指标说明）保持中英双语字段，便于面向全球航天开源社区发布与协作。
