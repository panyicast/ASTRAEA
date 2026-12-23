# ASTRAEA · 星槎纪年

<p align="center">
  <b><a href="README.md">简体中文</a></b> &nbsp;|&nbsp; <a href="README_EN.md">English</a>
</p>

**Archival Spacecraft Trajectory Reconstruction & Ephemeris Atlas**  
**人类地外航天任务高精度轨道重构图谱**

> **在线体验 3D WebUI（支持中英双语切换）**：[https://panyicast.github.io/ASTRAEA/](https://panyicast.github.io/ASTRAEA/)

ASTRAEA（星槎纪年）是一套面向人类已发射地外航天任务（月球、行星际、拉格朗日点与深空探测）的**统一高精度轨道动力学重构平台与 3D 交互可视化系统**。

项目坚持**全真实权威工程参数**、**全生命周期 7D 变质量有限推力动力学积分**、**真实飞行星历/历史基准定量对账**以及**零前端假算的 3D 航天控制室风格 WebUI**，将每一段深空飞行还原为可复现、可校验、可交互的工程数据图谱。

---

## 核心特性

- **全生命周期高精度动力学重构**：不止于地月/地火转移段，而是覆盖发射入轨、中途修正（MCC）、捕获（LOI/MOI）、多星/着陆器分离、长期工作轨道驻留（Halo / DRO / NRHO / ELFO）、采样返回、拓展飞越（日地 L2 / 小行星）乃至受控撞月或任务终结。
- **7D 变质量有限推力引擎**：基于权威文献与官方飞行报告的真实质量剖面、发动机推力与比冲（$I_{sp}$），完整记录点火/关机历元、燃烧时长、推进剂消耗、总 $\Delta v$ 与重力损失。
- **实测星历与历史基准对账**：结合 JPL Horizons、NAIF/PDS、公开深空测控归档及官方飞行报告，对位置/速度误差、轨道根数与关键事件节点进行同基准定量校验。
- **中英双语航天控制室风格 3D WebUI**：所有轨迹与遥测均直接源自 HPOP 数值积分产物（严禁前端开普勒近似），支持 `中文 / EN` 一键双语切换、多参考系无缝切换、真实/增强天体尺度切换、多航天器分支同屏追踪、点火弧段高亮、实时遥测 HUD 与文献溯源。
- **标准化航天数据产物**：统一导出 21 列工程轨迹 CSV、标准 **CCSDS OEM v2.0**（`.oem`）星历文件、四联工程验证图件（`.png`）与结构化 JSON/Markdown 校验报告。

---

## 任务覆盖进度（252 / 252 · 100% 全图谱满编）

> 完整任务清单与历史目录见 [`MISSIONS_TODO.md`](MISSIONS_TODO.md)。

| 领域 | 覆盖国家 / 机构 | 已完成 | 代表任务 |
| --- | --- | :---: | --- |
| **一、月球探测（全覆盖）** | 中 / 美 / 俄(苏) / 日 / 欧 / 印 / 以 / 韩 / 阿联酋 | **110** | 嫦娥一号–六号、鹊桥一/二号、DRO-A/B、Apollo 8–17、LRO/LCROSS、GRAIL、LADEE、CAPSTONE、Artemis I/II、Luna 1–25、Zond 3–8、Hiten、SMART-1、Kaguya、Chandrayaan-1/2/3、Danuri、SLIM、Ranger/Surveyor/Lunar Orbiter/Pioneer 等 |
| **二、火星探测（全覆盖）** | 中 / 美 / 俄(苏) / 欧 / 日 / 印 / 阿联酋 | **44** | 天问一号 & 祝融号、MAVEN、希望号、火星快车、MOM、MRO、2001 火星奥德赛、ExoMars TGO、毅力号、好奇号、洞察号、Viking 1/2、MGS、ESCAPADE、Nozomi、MMX、火星 1–7 号、水手 4/6/7/9 号等 |
| **三、金星探测（全覆盖）** | 俄(苏) / 美 / 欧 / 日 | **28** | 麦哲伦号、金星快车、破晓号、水手 2/5 号、先驱者金星 1/2 号、IKAROS、苏联金星 1–16 号 & 维加 1/2 号 |
| **四、水星探测（全覆盖）** | 美 / 欧日 | **3** | 水手 10 号、信使号 (MESSENGER)、贝皮科伦坡号 (BepiColombo) |
| **五、外行星与星际（全覆盖）** | 美 / 欧 | **10** | 先驱者 10/11 号、旅行者 1/2 号、伽利略号、卡西尼号、朱诺号、新视野号、JUICE、欧罗巴快帆 |
| **六、小天体探测（全覆盖）** | 中 / 美 / 欧 / 日 | **22** | 天问二号、罗塞塔号、黎明号、隼鸟 1/2 号、OSIRIS-REx、DART、露西号、灵神星号、赫拉号、星尘号、深度撞击号等（含 7 项 7D SEP 电推） |
| **七、太阳与深空天文台（全覆盖）** | 美 / 欧 / 俄德 / 印 | **35** | JWST、Euclid、Gaia、罗曼望远镜、帕克太阳探测器、太阳轨道器、SOHO、STEREO-A/B、Kepler、Spitzer、TESS、Aditya-L1、IMAP 等 |
| **合计** | — | **252** | 全部已接入 3D WebUI 目录（`webui/data/missions/`） |

<p align="center">
  <img src="hpop/outputs/figures/00_all_10_missions_overview.png" alt="中国探月 10 次任务轨道重构总览" width="49%" />
  <img src="hpop/outputs/figures/TIANWEN_1_overview.png" alt="天问一号火星探测全周期轨道重构总览" width="49%" />
</p>

---

## 高精度动力学架构 (`hpop/`)

| 模块 | 实现方案 |
| --- | --- |
| **内部单位与基准** | `km` / `s` / `kg`；EME2000/ICRF（行星际支持日心与目标天体中心 ICRF）；时间基准 `JD TDB`，内置 IERS 1972–2026+ 历史闰秒表与 USNO 1957–1972 $\Delta T$ 节点（`time_frames.py` 与前端 `webui/astro.js` 同源同步） |
| **精密星历** | JPL `DE440s`（`jplephem` + 线程安全原子快照 $C^2$ 三次样条滑窗缓存，SPK 边界钳制），覆盖地球、月球、太阳及主要行星 |
| **非球形引力场** | Pines 无极点奇异归一化笛卡尔球谐模型（`threading.local()` 线程安全工作区与 $C^1$ Hermite 平滑淡出）：地球 EGM96 $8\times 8$、月球 LP165P/GRAIL $8\times 8$、火星 GMM-3 $8\times 8$、金星 MGNP180U $6\times 6$、水星 HgM008 $6\times 6$ |
| **摄动模型** | 多体三体引力 + 双锥形本影/半影太阳光压（SRP）+ WGS-84/IAU 2015 扁球面平滑 $C^1$ 高层大气阻力 + 1PN 广义相对论修正 |
| **数值积分与导出** | SciPy `DOP853`（`rtol = 1e-10 ~ 1e-11`）、平滑连续事件回调、7D 变质量有限推力引擎（含干重耗尽保护）、微分修正打靶器与多块 `CCSDS OEM v2.0` 导出 |

---

## 快速开始

### 1. 启动 3D 交互 WebUI（开箱即用）

- **在线访问（GitHub Pages）**：直接打开 [https://panyicast.github.io/ASTRAEA/](https://panyicast.github.io/ASTRAEA/)

仓库已包含全部 252 项任务的轻量化前端数据包（`webui/data/missions/`），也可直接启动本地服务浏览：

- **Windows**：双击根目录 [`start_webui.bat`](start_webui.bat)
- **命令行**（Python 3.12+）：

```bash
python webui/serve.py
```

从「序章」选择年代，或点击「开启征途」进入探索纪年。按左右键切换任务，按 B 搜索。深空图谱可切换参考系、相机与尺度，任务档案可从机动记录定位回放时刻。链接支持 `?view=chronicle&mission=APOLLO_11`、`?view=3d` 和 `?view=dossier`。

首页和阿波罗 11 号章节使用 AI 场景插画。档案配图与出处来自任务包，三维回放使用 HPOP 导出数据。

### 2. 配置 Python HPOP 计算环境

计算后端位于 `hpop/`，使用 [`uv`](https://docs.astral.sh/uv/) 管理虚拟环境（要求 Python `>= 3.12`）：

```bash
cd hpop

# 1. 安装依赖
uv sync

# 2. 下载并初始化 JPL DE440s 星历与地球/月球球谐重力场模型
uv run python scripts/setup_data.py

# 3. 运行物理与数值精度校验套件（Pines 引力梯度、二体守恒与星历校验）
uv run python scripts/verify_hpop.py

# 4. 运行离线核心校验与回归单元测试
uv run python scripts/verify_core_offline.py
uv run python -m unittest discover -s tests -v

# 5. 校验 WebUI 数据包、注册表与 MISSIONS_TODO.md 一致性
uv run python ../webui/check_consistency.py
```

### 3. 运行任务重构与轨迹质检

```bash
cd hpop

# 批量重构不同任务集（按需运行）
uv run python scripts/run_all_missions.py        # 中国 10 次探月任务
uv run python scripts/run_apollo_missions.py     # 阿波罗 9 次载人登月任务
uv run python scripts/run_us_lunar_missions.py   # 美国无人月球任务
uv run python scripts/run_intl_lunar_missions.py # 日/欧/印国际探月任务
uv run python scripts/run_mars_missions.py       # 火星探测任务（9 项，多进程并行）

# 火星任务 JPL Horizons 实测星历定量对账验证
uv run python scripts/validate_mars_missions.py

# 轨迹 CSV 自动化质检（单调性 / NaN / 质量自洽 / 穿地 / 采样混叠检查）
uv run python ../.agents/skills/spacecraft-trajectory-reconstruction/scripts/audit_trajectory.py \
  outputs/trajectories/<MISSION>_full.csv --dry-mass <DRY_KG>

# 重新构建 3D WebUI 前端数据包
cd ..
uv run --directory hpop python webui/build_data.py
```

---

## 仓库结构

```text
.
├── README.md                         # 项目总览与使用指南（中文）
├── README_EN.md                      # Project Overview & Guide (English)
├── AGENTS.md                         # 动力学建模铁律、3D WebUI 规范与协作准则
├── MISSIONS_TODO.md                  # 人类已发射地外航天任务（1958–2026+）重构总表与进度跟踪
├── start_webui.bat                   # Windows 一键启动 3D WebUI
├── hpop/                             # Python 高精度轨道动力学重构与校验核心包 (lunar-hpop)
│   ├── src/lunar_hpop/               # 力学模型、积分器、打靶器与各任务重构模块
│   ├── scripts/                      # 数据初始化、物理校验、批量重构与实测对账脚本
│   ├── tests/                        # 回归单元测试套件（unittest）
│   ├── data/                         # 星历、重力场与实测参考轨道缓存（大文件不入 Git）
│   └── outputs/                      # 轨迹 CSV、CCSDS OEM v2.0、验证图件与对比报告
├── webui/                            # Three.js 3D 轨道可视化、一致性校验（check_consistency.py）与安全本地服务
├── papers/                           # 权威文献与工程参数索引（仅保留索引，不含版权 PDF）
└── .agents/skills/                   # 航天器轨道重构工作流 Skill、避坑手册与轨迹质检脚本
```

---

## 数据溯源与开源合规

- **工程参数溯源**：航天器质量、推进性能、历元与轨道根数均取材于 NASA SP/NTRS、JPL DESCANSO、各国航天局官方公报及同行评审论文，详见 [`papers/`](papers/) 下的文献索引；公开资料缺失的次要摄动参数均在代码与元数据中显式标注为工程估算值。
- **版权与大文件治理**：仓库不收录受版权保护的 PDF 论文原文，亦不提交大型二进制星历（如 `de440s.bsp`）与原始深空跟踪归档，所有基础星历与重力场均可通过 `hpop/scripts/setup_data.py` 一键重建。

---

## 协作与贡献

欢迎参与新增地外航天任务重构、实测轨道基准对账或 3D WebUI 体验优化。提交代码前请先阅读 [`AGENTS.md`](AGENTS.md) 中的动力学与工程规范，并确保 `verify_hpop.py` 与 `audit_trajectory.py` 校验通过，同时同步更新 [`MISSIONS_TODO.md`](MISSIONS_TODO.md)。
