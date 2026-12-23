# 中国已发射探月航天器统一 HPOP 转移轨道复现报告

> 历史快照：本表及后文记录早期转移段运行，不代表当前完整任务。最新机动账本见 [mission_summary.json](mission_summary.json)；嫦娥五号全任务另见 [ce5_full_summary.json](ce5_full_summary.json)。

## 一、统一高精度轨道动力学模型（HPOP）配置
- **星历源**：JPL `de440s.bsp`（地心 EME2000/ICRF 坐标系，包含地球 399、月球 301、太阳 10、金星、火星、木星、土星）
- **非球形引力场**：地球 EGM96 $8\times 8$ + 月球 LP165P/GRAIL $8\times 8$（无极点奇异 Pines 笛卡尔球谐算法）
- **力学摄动**：地球中心引力及球谐 + 月球中心/非球形/间接项 + 太阳/四大行星三体引力 + 太阳光压（地球/月球双锥形本影/半影）+ 地球高层大气阻力（分段指数模型，$h < 1000\text{ km}$）+ 地球 1PN 广义相对论修正
- **数值积分器**：`scipy.integrate.solve_ivp` 自适应 8 阶 Dormand-Prince (`DOP853`, 终段输出精度 `rtol=1e-11, atol=1e-11`)，脉冲机动按齐奥尔科夫斯基公式实时更新质量

## 二、10 次任务转移与工作轨道复现总表

| 任务编号 | 航天器 | 初始/干重 (kg) | 主发动机 / $I_{sp}$ | 消耗推进剂 (kg) | 航天器 $\Delta v$ (m/s) | 关键事件时刻（历史 vs 复现） | 关键入轨/目标参数 | 状态 |
| --- | --- | :---: | --- | :---: | :---: | --- | --- | :---: |
| `01_CE1` | 嫦娥一号 | 2350/1150 | 490 N Bipropellant Main Engine (309 s) | 924.0 | 1513.7 | TLI `2007-10-31T09:27:59.999Z` → LOI-1 `2007-11-05T08:33:41.695Z` (偏差 +5.31 h) | 环月 199.44×200.83 km, $i_M$=90.17°, $e$=0.00036, $T$=2.13 h | **PASS** |
| `02_CE2` | 嫦娥二号 | 2480/1180 | 490 N Bipropellant Main Engine (309 s) | 619.8 | 871.4 | TLI `2010-10-01T10:59:56.999Z` → LOI-1 `2010-10-06T03:05:59.741Z` (偏差 -0.00 h) | 环月 98.36×100.82 km, $i_M$=90.927°, $e$=0.00067, $T$=1.96 h | **PASS** |
| `03_CE3` | 嫦娥三号 | 3780/1200 | YF-36 7500 N Variable-Thrust Engine (300 s) | 963.4 | 865.5 | TLI `2013-12-01T17:29:59.999Z` → LOI-1 `2013-12-06T09:52:59.998Z` (偏差 -0.00 h) | 环月 14.83×114.08 km, $i_M$=91.29°, $e$=0.02754, $T$=1.91 h | **PASS** |
| `04_CE5T1` | 嫦娥五号T1 | 2450/1100 | 490 N Service Module Engine (309 s) | 0.0 | 0.0 | 发射 `2014-10-23T18:00:04Z` → 返回 `2014-10-31T22:49:41.513Z` (偏差 +0.53 h) | 飞越近月点 11980.16 km, 再入近地点 41.88 km, TOF=8.201 d | **PASS** |
| `05_Queqiao` | 鹊桥号 | 449/250 | 4×20 N Orbit Control Thrusters (80 N) (295 s) | 90.9 | 655.2 | 发射 `2018-05-20T21:28:00Z` → 借力 `2018-05-25T13:33:15.755Z` → HOI `2018-06-14T09:19:57.445Z` | 近月借力 99.69 km (1754.3s), L2 Halo $A_z$=18775.2 km, $x/d_{EM} \in$ [1.1202, 1.1921] | **PASS** |
| `06_CE4` | 嫦娥四号 | 3780/1200 | YF-36 7500 N Variable-Thrust Engine (308 s) | 911.9 | 833.9 | TLI `2018-12-07T18:23:34.000Z` → LOI-1 `2018-12-12T08:45:00.042Z` (偏差 +0.00 h) | 环月 14.9×101.17 km, $i_M$=90.015°, $e$=0.02402, $T$=1.9 h | **PASS** |
| `07_CE5` | 嫦娥五号 | 8200/2400 | 3000 N Orbiter Main Engine (310 s) | 1961.6 | 831.2 | TLI `2020-11-23T20:29:59.999Z` → LOI-1 `2020-11-28T12:54:39.801Z` (偏差 -0.06 h) | 环月 199.66×200.7 km, $i_M$=43.638°, $e$=0.00027, $T$=2.13 h | **PASS** |
| `08_DRO_AB` | DRO-A/B | 550/220 | 80 N Orbit Rescue Thruster Cluster (295 s) | 273.2 | 1986.8 | 发射 `2024-03-13T12:51:00Z` → RB1 偏差 -2.36 h → 入DRO `2024-07-15T00:00:00.000Z` | 初始异常 525 x 134,000 km, DRO 距月 [60248.6, 98674.2] km (28 d) | **PASS** |
| `09_Queqiao2` | 鹊桥二号 | 1200/550 | 490 N Bipropellant Main Engine (309 s) | 108.5 | 287.3 | TLI `2024-03-20T00:31:28.000Z` → LOI-1 `2024-03-24T13:08:11.347Z` (偏差 -3.63 h) | 环月 268.09×15686.77 km, $i_M$=55.271°, $e$=0.79356, $T$=23.87 h | **PASS** |
| `10_CE6` | 嫦娥六号 | 8200/2400 | 3000 N Orbiter Main Engine (310 s) | 1999.3 | 849.6 | TLI `2024-05-03T09:26:59.999Z` → LOI-1 `2024-05-08T02:11:59.752Z` (偏差 -0.00 h) | 环月 199.55×200.06 km, $i_M$=136.178°, $e$=0.00013, $T$=2.13 h | **PASS** |

## 三、分任务有限推力点火策略与输出文件

### 01_CE1 — 嫦娥一号 (Chang'e-1)
- **航天器参数**：初始质量 `2350.0 kg`，干重 `1150.0 kg`，主发动机 `490 N Bipropellant Main Engine`（$F = 490\text{ N}$，$I_{sp} = 309\text{ s}$）
- **轨迹文件**：[CSV](./trajectories/01_CE1_transfer.csv) | [CCSDS OEM v2.0](./trajectories/01_CE1_transfer.oem) | [轨迹图](./figures/01_CE1_transfer.png)
- **实际点火序列（7D 变质量有限推力积分）**：
  - **Phasing Raise 1 (16h->24h)** | 发动机: `490 N Bipropellant Main Engine` ($F=490\text{ N}, I_{sp}=309\text{ s}$) | 姿态律: `PROGRADE_VNB` | 点火 `2007-10-26T09:22:15.010Z` → 关机 `2007-10-26T09:33:44.989Z` （时长 **690.0 s / 11.50 min**）| $\Delta v = 147.40\text{ m/s}$（重力损失 `2.96 m/s`）| 耗油 `111.57 kg`（`2350.0` → `2238.4 kg`）
  - **Phasing Raise 2 (24h->48h)** | 发动机: `490 N Bipropellant Main Engine` ($F=490\text{ N}, I_{sp}=309\text{ s}$) | 姿态律: `PROGRADE_VNB` | 点火 `2007-10-27T09:21:24.912Z` → 关机 `2007-10-27T09:34:35.087Z` （时长 **790.2 s / 13.17 min**）| $\Delta v = 178.11\text{ m/s}$（重力损失 `1.96 m/s`）| 耗油 `127.77 kg`（`2238.4` → `2110.7 kg`）
  - **TLI (48h->Moon)** | 发动机: `490 N Bipropellant Main Engine` ($F=490\text{ N}, I_{sp}=309\text{ s}$) | 姿态律: `PROGRADE_VNB` | 点火 `2007-10-31T09:19:53.784Z` → 关机 `2007-10-31T09:36:06.215Z` （时长 **972.4 s / 16.21 min**）| $\Delta v = 234.61\text{ m/s}$（重力损失 `-0.58 m/s`）| 耗油 `157.24 kg`（`2110.7` → `1953.4 kg`）
  - **TCM-1** | 发动机: `490 N Bipropellant Main Engine` ($F=490\text{ N}, I_{sp}=309\text{ s}$) | 姿态律: `INERTIAL_VEC` | 点火 `2007-11-02T01:32:10.985Z` → 关机 `2007-11-02T01:40:01.445Z` （时长 **470.5 s / 7.84 min**）| $\Delta v = 120.37\text{ m/s}$（重力损失 `0.00 m/s`）| 耗油 `76.07 kg`（`1953.4` → `1877.3 kg`）
  - **LOI-1 (T=12.0h)** | 发动机: `490 N Bipropellant Main Engine` ($F=490\text{ N}, I_{sp}=309\text{ s}$) | 姿态律: `RETROGRADE_LCI` | 点火 `2007-11-05T08:23:13.897Z` → 关机 `2007-11-05T08:44:09.492Z` （时长 **1255.6 s / 20.93 min**）| $\Delta v = 346.83\text{ m/s}$（重力损失 `5.94 m/s`）| 耗油 `203.03 kg`（`1877.3` → `1674.3 kg`）
  - **LOI-2 (T=3.5h)** | 发动机: `490 N Bipropellant Main Engine` ($F=490\text{ N}, I_{sp}=309\text{ s}$) | 姿态律: `RETROGRADE_LCI` | 点火 `2007-11-06T08:23:30.939Z` → 关机 `2007-11-06T08:37:48.533Z` （时长 **857.6 s / 14.29 min**）| $\Delta v = 261.99\text{ m/s}$（重力损失 `1.39 m/s`）| 耗油 `138.68 kg`（`1674.3` → `1535.6 kg`）
  - **LOI-3 (Operational)** | 发动机: `490 N Bipropellant Main Engine` ($F=490\text{ N}, I_{sp}=309\text{ s}$) | 姿态律: `RETROGRADE_LCI` | 点火 `2007-11-07T05:25:07.583Z` → 关机 `2007-11-07T05:35:36.787Z` （时长 **629.2 s / 10.49 min**）| $\Delta v = 207.73\text{ m/s}$（重力损失 `0.16 m/s`）| 耗油 `101.74 kg`（`1535.6` → `1433.9 kg`）
  - **LOI Circularization Trim-1 (Apolune)** | 发动机: `490 N Bipropellant Main Engine` ($F=490\text{ N}, I_{sp}=309\text{ s}$) | 姿态律: `PROGRADE_LCI` | 点火 `2007-11-07T06:32:06.282Z` → 关机 `2007-11-07T06:32:31.029Z` （时长 **24.7 s / 0.41 min**）| $\Delta v = 8.47\text{ m/s}$（重力损失 `-0.00 m/s`）| 耗油 `4.00 kg`（`1433.9` → `1429.9 kg`）
  - **LOI Circularization Trim-2 (Perilune)** | 发动机: `490 N Bipropellant Main Engine` ($F=490\text{ N}, I_{sp}=309\text{ s}$) | 姿态律: `RETROGRADE_LCI` | 点火 `2007-11-07T07:36:34.981Z` → 关机 `2007-11-07T07:36:58.799Z` （时长 **23.8 s / 0.40 min**）| $\Delta v = 8.17\text{ m/s}$（重力损失 `0.00 m/s`）| 耗油 `3.85 kg`（`1429.9` → `1426.0 kg`）

### 02_CE2 — 嫦娥二号 (Chang'e-2)
- **航天器参数**：初始质量 `2480.0 kg`，干重 `1180.0 kg`，主发动机 `490 N Bipropellant Main Engine`（$F = 490\text{ N}$，$I_{sp} = 309\text{ s}$）
- **轨迹文件**：[CSV](./trajectories/02_CE2_transfer.csv) | [CCSDS OEM v2.0](./trajectories/02_CE2_transfer.oem) | [轨迹图](./figures/02_CE2_transfer.png)
- **实际点火序列（7D 变质量有限推力积分）**：
  - **Launch / Carrier TLI Injection** | `2010-10-01T10:59:56.999Z` | 运载入轨分离 $\Delta v = 3125.00\text{ m/s}$
  - **LOI-1 (T=12.0h)** | 发动机: `490 N Bipropellant Main Engine` ($F=490\text{ N}, I_{sp}=309\text{ s}$) | 姿态律: `RETROGRADE_LCI` | 点火 `2010-10-06T02:52:04.757Z` → 关机 `2010-10-06T03:19:54.724Z` （时长 **1670.0 s / 27.83 min**）| $\Delta v = 349.34\text{ m/s}$（重力损失 `11.43 m/s`）| 耗油 `270.04 kg`（`2480.0` → `2210.0 kg`）
  - **LOI-2 (T=3.5h)** | 发动机: `490 N Bipropellant Main Engine` ($F=490\text{ N}, I_{sp}=309\text{ s}$) | 姿态律: `RETROGRADE_LCI` | 点火 `2010-10-07T14:51:26.381Z` → 关机 `2010-10-07T15:09:39.832Z` （时长 **1093.5 s / 18.22 min**）| $\Delta v = 252.69\text{ m/s}$（重力损失 `2.66 m/s`）| 耗油 `176.81 kg`（`2210.0` → `2033.1 kg`）
  - **LOI-3 (Operational)** | 发动机: `490 N Bipropellant Main Engine` ($F=490\text{ N}, I_{sp}=309\text{ s}$) | 姿态律: `RETROGRADE_LCI` | 点火 `2010-10-08T15:22:17.016Z` → 关机 `2010-10-08T15:38:02.777Z` （时长 **945.8 s / 15.76 min**）| $\Delta v = 236.96\text{ m/s}$（重力损失 `0.36 m/s`）| 耗油 `152.93 kg`（`2033.1` → `1880.2 kg`）
  - **LOI Circularization Trim-1 (Apolune)** | 发动机: `490 N Bipropellant Main Engine` ($F=490\text{ N}, I_{sp}=309\text{ s}$) | 姿态律: `PROGRADE_LCI` | 点火 `2010-10-08T16:26:44.955Z` → 关机 `2010-10-08T16:27:48.345Z` （时长 **63.4 s / 1.06 min**）| $\Delta v = 16.57\text{ m/s}$（重力损失 `-0.01 m/s`）| 耗油 `10.25 kg`（`1880.2` → `1870.0 kg`）
  - **LOI Circularization Trim-2 (Perilune)** | 发动机: `490 N Bipropellant Main Engine` ($F=490\text{ N}, I_{sp}=309\text{ s}$) | 姿态律: `RETROGRADE_LCI` | 点火 `2010-10-08T17:27:22.759Z` → 关机 `2010-10-08T17:28:23.107Z` （时长 **60.3 s / 1.01 min**）| $\Delta v = 15.85\text{ m/s}$（重力损失 `0.01 m/s`）| 耗油 `9.76 kg`（`1870.0` → `1860.2 kg`）

### 03_CE3 — 嫦娥三号 (Chang'e-3)
- **航天器参数**：初始质量 `3780.0 kg`，干重 `1200.0 kg`，主发动机 `YF-36 7500 N Variable-Thrust Engine`（$F = 7500\text{ N}$，$I_{sp} = 300\text{ s}$）
- **轨迹文件**：[CSV](./trajectories/03_CE3_transfer.csv) | [CCSDS OEM v2.0](./trajectories/03_CE3_transfer.oem) | [轨迹图](./figures/03_CE3_transfer.png)
- **实际点火序列（7D 变质量有限推力积分）**：
  - **Launch / Carrier TLI Injection** | `2013-12-01T17:29:59.999Z` | 运载入轨分离 $\Delta v = 3126.31\text{ m/s}$
  - **LOI-1 (Operational)** | 发动机: `YF-36 7500 N Variable-Thrust Engine` ($F=7500\text{ N}, I_{sp}=300\text{ s}$) | 姿态律: `RETROGRADE_LCI` | 点火 `2013-12-06T09:49:56.471Z` → 关机 `2013-12-06T09:56:03.525Z` （时长 **367.1 s / 6.12 min**）| $\Delta v = 836.75\text{ m/s}$（重力损失 `0.34 m/s`）| 耗油 `935.73 kg`（`3780.0` → `2844.3 kg`）
  - **LOI Circularization Trim-1 (Apolune)** | 发动机: `YF-36 7500 N Variable-Thrust Engine` ($F=7500\text{ N}, I_{sp}=300\text{ s}$) | 姿态律: `PROGRADE_LCI` | 点火 `2013-12-06T10:27:28.636Z` → 关机 `2013-12-06T10:27:30.957Z` （时长 **2.3 s / 0.04 min**）| $\Delta v = 6.13\text{ m/s}$（重力损失 `0.00 m/s`）| 耗油 `5.92 kg`（`2844.3` → `2838.4 kg`）
  - **LOI Circularization Trim-2 (Perilune)** | 发动机: `YF-36 7500 N Variable-Thrust Engine` ($F=7500\text{ N}, I_{sp}=300\text{ s}$) | 姿态律: `RETROGRADE_LCI` | 点火 `2013-12-06T11:27:21.988Z` → 关机 `2013-12-06T11:27:24.213Z` （时长 **2.2 s / 0.04 min**）| $\Delta v = 5.88\text{ m/s}$（重力损失 `-0.00 m/s`）| 耗油 `5.67 kg`（`2838.4` → `2832.7 kg`）
  - **Descent Orbit Insertion (15 km perilune)** | 发动机: `YF-36 7500 N Variable-Thrust Engine` ($F=7500\text{ N}, I_{sp}=300\text{ s}$) | 姿态律: `RETROGRADE_LCI` | 点火 `2013-12-10T15:18:28.112Z` → 关机 `2013-12-10T15:18:34.424Z` （时长 **6.3 s / 0.11 min**）| $\Delta v = 16.76\text{ m/s}$（重力损失 `-0.00 m/s`）| 耗油 `16.09 kg`（`2832.7` → `2816.6 kg`）

### 04_CE5T1 — 嫦娥五号T1 (Chang'e-5T1)
- **航天器参数**：初始质量 `2450.0 kg`，干重 `1100.0 kg`，主发动机 `490 N Service Module Engine`（$F = 490\text{ N}$，$I_{sp} = 309\text{ s}$）
- **轨迹文件**：[CSV](./trajectories/04_CE5T1_transfer.csv) | [CCSDS OEM v2.0](./trajectories/04_CE5T1_transfer.oem) | [轨迹图](./figures/04_CE5T1_transfer.png)
- **实际点火序列（7D 变质量有限推力积分）**：
  - **Launch / CZ-3C Free-Return TLI** | `2014-10-23T18:00:04.000Z` | 运载入轨分离 $\Delta v = 3138.19\text{ m/s}$

### 05_Queqiao — 鹊桥号 (Queqiao)
- **航天器参数**：初始质量 `448.7 kg`，干重 `250.0 kg`，主发动机 `4×20 N Orbit Control Thrusters (80 N)`（$F = 80\text{ N}$，$I_{sp} = 295\text{ s}$）
- **轨迹文件**：[CSV](./trajectories/05_Queqiao_transfer.csv) | [CCSDS OEM v2.0](./trajectories/05_Queqiao_transfer.oem) | [轨迹图](./figures/05_Queqiao_transfer.png)
- **实际点火序列（7D 变质量有限推力积分）**：
  - **Launch / CZ-4C TLI** | `2018-05-20T21:27:59.999Z` | 运载入轨分离 $\Delta v = 3133.70\text{ m/s}$
  - **TCM-1** | 发动机: `2×20 N Thrusters` ($F=40\text{ N}, I_{sp}=295\text{ s}$) | 姿态律: `INERTIAL_VEC` | 点火 `2018-05-22T12:43:11.482Z` → 关机 `2018-05-22T12:43:25.086Z` （时长 **13.6 s / 0.23 min**）| $\Delta v = 1.21\text{ m/s}$（重力损失 `-0.00 m/s`）| 耗油 `0.19 kg`（`448.7` → `448.5 kg`）
  - **Lunar Swingby Braking Burn (4×20 N)** | 发动机: `4×20 N Orbit Control Thrusters (80 N)` ($F=80\text{ N}, I_{sp}=295\text{ s}$) | 姿态律: `RETROGRADE_LCI` | 点火 `2018-05-25T13:24:30.522Z` → 关机 `2018-05-25T13:42:00.987Z` （时长 **1050.5 s / 17.51 min**）| $\Delta v = 193.71\text{ m/s}$（重力损失 `3.15 m/s`）| 耗油 `29.05 kg`（`448.5` → `419.5 kg`）
  - **L2 Transfer Correction Burn (4×20 N)** | 发动机: `4×20 N Orbit Control Thrusters (80 N)` ($F=80\text{ N}, I_{sp}=295\text{ s}$) | 姿态律: `INERTIAL_VEC` | 点火 `2018-05-26T13:36:09.060Z` → 关机 `2018-05-26T13:47:52.915Z` （时长 **703.9 s / 11.73 min**）| $\Delta v = 137.45\text{ m/s}$（重力损失 `0.00 m/s`）| 耗油 `19.46 kg`（`419.5` → `400.0 kg`）
  - **HOI-1 (L2 Halo Entry, 4×20 N)** | 发动机: `4×20 N Orbit Control Thrusters (80 N)` ($F=80\text{ N}, I_{sp}=295\text{ s}$) | 姿态律: `INERTIAL_VEC` | 点火 `2018-05-30T07:41:37.002Z` → 关机 `2018-05-30T08:06:22.996Z` （时长 **1486.0 s / 24.77 min**）| $\Delta v = 313.60\text{ m/s}$（重力损失 `0.02 m/s`）| 耗油 `41.09 kg`（`400.0` → `358.9 kg`）
  - **Halo Station-Keeping 1 (4×20 N)** | 发动机: `4×20 N Orbit Control Thrusters (80 N)` ($F=80\text{ N}, I_{sp}=295\text{ s}$) | 姿态律: `INERTIAL_VEC` | 点火 `2018-06-03T08:13:09.900Z` → 关机 `2018-06-03T08:13:10.400Z` （时长 **0.5 s / 0.01 min**）| $\Delta v = 0.11\text{ m/s}$（重力损失 `0.10 m/s`）| 耗油 `0.01 kg`（`358.9` → `358.9 kg`）
  - **Halo Station-Keeping 2 (4×20 N)** | 发动机: `4×20 N Orbit Control Thrusters (80 N)` ($F=80\text{ N}, I_{sp}=295\text{ s}$) | 姿态律: `INERTIAL_VEC` | 点火 `2018-06-07T08:02:15.057Z` → 关机 `2018-06-07T08:02:32.280Z` （时长 **17.2 s / 0.29 min**）| $\Delta v = 3.84\text{ m/s}$（重力损失 `-0.02 m/s`）| 耗油 `0.48 kg`（`358.9` → `358.4 kg`）
  - **Halo Station-Keeping 3 (4×20 N)** | 发动机: `4×20 N Orbit Control Thrusters (80 N)` ($F=80\text{ N}, I_{sp}=295\text{ s}$) | 姿态律: `INERTIAL_VEC` | 点火 `2018-06-10T20:56:09.196Z` → 关机 `2018-06-10T20:56:09.716Z` （时长 **0.5 s / 0.01 min**）| $\Delta v = 0.12\text{ m/s}$（重力损失 `-0.00 m/s`）| 耗油 `0.01 kg`（`358.4` → `358.4 kg`）
  - **HOI-Final Trim (Jun 14, 4×20 N)** | 发动机: `4×20 N Orbit Control Thrusters (80 N)` ($F=80\text{ N}, I_{sp}=295\text{ s}$) | 姿态律: `INERTIAL_VEC` | 点火 `2018-06-14T09:19:51.185Z` → 关机 `2018-06-14T09:20:03.705Z` （时长 **12.5 s / 0.21 min**）| $\Delta v = 2.80\text{ m/s}$（重力损失 `0.00 m/s`）| 耗油 `0.35 kg`（`358.4` → `358.1 kg`）
  - **Halo Station-Keeping 5 (4×20 N)** | 发动机: `4×20 N Orbit Control Thrusters (80 N)` ($F=80\text{ N}, I_{sp}=295\text{ s}$) | 姿态律: `INERTIAL_VEC` | 点火 `2018-06-17T19:46:35.155Z` → 关机 `2018-06-17T19:46:35.655Z` （时长 **0.5 s / 0.01 min**）| $\Delta v = 0.11\text{ m/s}$（重力损失 `0.11 m/s`）| 耗油 `0.01 kg`（`358.1` → `358.0 kg`）
  - **Halo Station-Keeping 6 (4×20 N)** | 发动机: `4×20 N Orbit Control Thrusters (80 N)` ($F=80\text{ N}, I_{sp}=295\text{ s}$) | 姿态律: `INERTIAL_VEC` | 点火 `2018-06-21T05:43:09.811Z` → 关机 `2018-06-21T05:43:19.367Z` （时长 **9.6 s / 0.16 min**）| $\Delta v = 2.14\text{ m/s}$（重力损失 `0.03 m/s`）| 耗油 `0.26 kg`（`358.0` → `357.8 kg`）
  - **Halo Station-Keeping 7 (4×20 N)** | 发动机: `4×20 N Orbit Control Thrusters (80 N)` ($F=80\text{ N}, I_{sp}=295\text{ s}$) | 姿态律: `INERTIAL_VEC` | 点火 `2018-06-25T03:12:16.281Z` → 关机 `2018-06-25T03:12:16.781Z` （时长 **0.5 s / 0.01 min**）| $\Delta v = 0.11\text{ m/s}$（重力损失 `0.01 m/s`）| 耗油 `0.01 kg`（`357.8` → `357.8 kg`）

### 06_CE4 — 嫦娥四号 (Chang'e-4)
- **航天器参数**：初始质量 `3780.0 kg`，干重 `1200.0 kg`，主发动机 `YF-36 7500 N Variable-Thrust Engine`（$F = 7500\text{ N}$，$I_{sp} = 308\text{ s}$）
- **轨迹文件**：[CSV](./trajectories/06_CE4_transfer.csv) | [CCSDS OEM v2.0](./trajectories/06_CE4_transfer.oem) | [轨迹图](./figures/06_CE4_transfer.png)
- **实际点火序列（7D 变质量有限推力积分）**：
  - **Launch / Carrier TLI Injection** | `2018-12-07T18:23:34.000Z` | 运载入轨分离 $\Delta v = 3138.65\text{ m/s}$
  - **LOI-1 (Operational)** | 发动机: `YF-36 7500 N Variable-Thrust Engine` ($F=7500\text{ N}, I_{sp}=308\text{ s}$) | 姿态律: `RETROGRADE_LCI` | 点火 `2018-12-12T08:42:02.208Z` → 关机 `2018-12-12T08:47:57.876Z` （时长 **355.7 s / 5.93 min**）| $\Delta v = 803.74\text{ m/s}$（重力损失 `0.31 m/s`）| 耗油 `883.15 kg`（`3780.0` → `2896.8 kg`）
  - **LOI Circularization Trim-1 (Apolune)** | 发动机: `YF-36 7500 N Variable-Thrust Engine` ($F=7500\text{ N}, I_{sp}=308\text{ s}$) | 姿态律: `PROGRADE_LCI` | 点火 `2018-12-12T09:19:34.870Z` → 关机 `2018-12-12T09:19:37.005Z` （时长 **2.1 s / 0.04 min**）| $\Delta v = 5.53\text{ m/s}$（重力损失 `0.00 m/s`）| 耗油 `5.30 kg`（`2896.8` → `2891.5 kg`）
  - **LOI Circularization Trim-2 (Perilune)** | 发动机: `YF-36 7500 N Variable-Thrust Engine` ($F=7500\text{ N}, I_{sp}=308\text{ s}$) | 姿态律: `RETROGRADE_LCI` | 点火 `2018-12-12T10:19:06.499Z` → 关机 `2018-12-12T10:19:08.552Z` （时长 **2.1 s / 0.03 min**）| $\Delta v = 5.33\text{ m/s}$（重力损失 `-0.00 m/s`）| 耗油 `5.10 kg`（`2891.5` → `2886.4 kg`）
  - **Descent Orbit Insertion (15 km perilune)** | 发动机: `YF-36 7500 N Variable-Thrust Engine` ($F=7500\text{ N}, I_{sp}=308\text{ s}$) | 姿态律: `RETROGRADE_LCI` | 点火 `2018-12-12T23:59:12.200Z` → 关机 `2018-12-12T23:59:19.585Z` （时长 **7.4 s / 0.12 min**）| $\Delta v = 19.25\text{ m/s}$（重力损失 `-0.00 m/s`）| 耗油 `18.34 kg`（`2886.4` → `2868.1 kg`）

### 07_CE5 — 嫦娥五号 (Chang'e-5)
- **航天器参数**：初始质量 `8200.0 kg`，干重 `2400.0 kg`，主发动机 `3000 N Orbiter Main Engine`（$F = 3000\text{ N}$，$I_{sp} = 310\text{ s}$）
- **轨迹文件**：[CSV](./trajectories/07_CE5_transfer.csv) | [CCSDS OEM v2.0](./trajectories/07_CE5_transfer.oem) | [轨迹图](./figures/07_CE5_transfer.png)
- **实际点火序列（7D 变质量有限推力积分）**：
  - **Launch / Carrier TLI Injection** | `2020-11-23T20:29:59.999Z` | 运载入轨分离 $\Delta v = 3137.13\text{ m/s}$
  - **TCM-1** | 发动机: `TCM Thruster (150 N)` ($F=150\text{ N}, I_{sp}=295\text{ s}$) | 姿态律: `INERTIAL_VEC` | 点火 `2020-11-25T11:50:42.379Z` → 关机 `2020-11-25T11:50:48.827Z` （时长 **6.4 s / 0.11 min**）| $\Delta v = 0.12\text{ m/s}$（重力损失 `0.00 m/s`）| 耗油 `0.33 kg`（`8200.0` → `8199.7 kg`）
  - **LOI-1 (T=7.8h)** | 发动机: `3000 N Orbiter Main Engine` ($F=3000\text{ N}, I_{sp}=310\text{ s}$) | 姿态律: `RETROGRADE_LCI` | 点火 `2020-11-28T12:46:02.785Z` → 关机 `2020-11-28T13:03:16.817Z` （时长 **1034.0 s / 17.23 min**）| $\Delta v = 404.02\text{ m/s}$（重力损失 `4.35 m/s`）| 耗油 `1020.41 kg`（`8199.7` → `7179.3 kg`）
  - **LOI-2 (Operational)** | 发动机: `3000 N Orbiter Main Engine` ($F=3000\text{ N}, I_{sp}=310\text{ s}$) | 姿态律: `RETROGRADE_LCI` | 点火 `2020-11-29T12:10:44.497Z` → 关机 `2020-11-29T12:25:47.431Z` （时长 **902.9 s / 15.05 min**）| $\Delta v = 402.86\text{ m/s}$（重力损失 `0.37 m/s`）| 耗油 `891.04 kg`（`7179.3` → `6288.2 kg`）
  - **LOI Circularization Trim-1 (Apolune)** | 发动机: `3000 N Orbiter Main Engine` ($F=3000\text{ N}, I_{sp}=310\text{ s}$) | 姿态律: `PROGRADE_LCI` | 点火 `2020-11-29T13:15:31.494Z` → 关机 `2020-11-29T13:15:56.989Z` （时长 **25.5 s / 0.42 min**）| $\Delta v = 12.19\text{ m/s}$（重力损失 `0.00 m/s`）| 耗油 `25.16 kg`（`6288.2` → `6263.1 kg`）
  - **LOI Circularization Trim-2 (Perilune)** | 发动机: `3000 N Orbiter Main Engine` ($F=3000\text{ N}, I_{sp}=310\text{ s}$) | 姿态律: `RETROGRADE_LCI` | 点火 `2020-11-29T14:20:44.103Z` → 关机 `2020-11-29T14:21:09.061Z` （时长 **25.0 s / 0.42 min**）| $\Delta v = 11.98\text{ m/s}$（重力损失 `-0.00 m/s`）| 耗油 `24.63 kg`（`6263.1` → `6238.4 kg`）

### 08_DRO_AB — DRO-A/B (DRO-A/B)
- **航天器参数**：初始质量 `550.0 kg`，干重 `220.0 kg`，主发动机 `80 N Orbit Rescue Thruster Cluster`（$F = 80\text{ N}$，$I_{sp} = 295\text{ s}$）
- **轨迹文件**：[CSV](./trajectories/08_DRO_AB_transfer.csv) | [CCSDS OEM v2.0](./trajectories/08_DRO_AB_transfer.oem) | [轨迹图](./figures/08_DRO_AB_transfer.png)
- **实际点火序列（7D 变质量有限推力积分）**：
  - **Rescue Burn 1 (240k km Apogee Raise, 80 N)** | 发动机: `80 N Orbit Rescue Thruster Cluster` ($F=80\text{ N}, I_{sp}=295\text{ s}$) | 姿态律: `PROGRADE_VNB` | 点火 `2024-03-18T02:14:25.963Z` → 关机 `2024-03-18T02:25:51.813Z` （时长 **685.8 s / 11.43 min**）| $\Delta v = 101.52\text{ m/s}$（重力损失 `0.81 m/s`）| 耗油 `18.97 kg`（`550.0` → `531.0 kg`）
  - **Apogee Perigee-Raise Burn (10000 km, 80 N)** | 发动机: `80 N Orbit Rescue Thruster Cluster` ($F=80\text{ N}, I_{sp}=295\text{ s}$) | 姿态律: `INERTIAL_VEC` | 点火 `2024-03-20T11:16:48.423Z` → 关机 `2024-03-20T11:34:00.418Z` （时长 **1032.0 s / 17.20 min**）| $\Delta v = 159.80\text{ m/s}$（重力损失 `-0.00 m/s`）| 耗油 `28.54 kg`（`531.0` → `502.5 kg`）
  - **Rescue Burn 2 (272k km Apogee Raise, 80 N)** | 发动机: `80 N Orbit Rescue Thruster Cluster` ($F=80\text{ N}, I_{sp}=295\text{ s}$) | 姿态律: `PROGRADE_VNB` | 点火 `2024-03-22T23:52:18.034Z` → 关机 `2024-03-22T23:54:58.484Z` （时长 **160.5 s / 2.67 min**）| $\Delta v = 25.66\text{ m/s}$（重力损失 `-0.01 m/s`）| 耗油 `4.44 kg`（`502.5` → `498.1 kg`）
  - **Rescue Burn 3 (Sub-Lunar Phasing Trim, 80 N)** | 发动机: `80 N Orbit Rescue Thruster Cluster` ($F=80\text{ N}, I_{sp}=295\text{ s}$) | 姿态律: `PROGRADE_VNB` | 点火 `2024-03-29T01:25:01.556Z` → 关机 `2024-03-29T01:25:05.972Z` （时长 **4.4 s / 0.07 min**）| $\Delta v = 0.71\text{ m/s}$（重力损失 `-0.29 m/s`）| 耗油 `0.12 kg`（`498.1` → `497.9 kg`）
  - **Rescue Burn 4 (DRO Approach Correction, 80 N)** | 发动机: `80 N Orbit Rescue Thruster Cluster` ($F=80\text{ N}, I_{sp}=295\text{ s}$) | 姿态律: `INERTIAL_VEC` | 点火 `2024-07-09T04:06:24.253Z` → 关机 `2024-07-09T05:38:44.001Z` （时长 **5539.7 s / 92.33 min**）| $\Delta v = 1063.66\text{ m/s}$（重力损失 `-1529.82 m/s`）| 耗油 `153.19 kg`（`497.9` → `344.7 kg`）
  - **DRO Approach TCM (80 N)** | 发动机: `80 N Orbit Rescue Thruster Cluster` ($F=80\text{ N}, I_{sp}=295\text{ s}$) | 姿态律: `INERTIAL_VEC` | 点火 `2024-07-11T19:51:02.940Z` → 关机 `2024-07-11T19:57:33.461Z` （时长 **390.5 s / 6.51 min**）| $\Delta v = 92.07\text{ m/s}$（重力损失 `0.00 m/s`）| 耗油 `10.80 kg`（`344.7` → `333.9 kg`）
  - **DRO Insertion Burn (Jul 15, 80 N)** | 发动机: `80 N Orbit Rescue Thruster Cluster` ($F=80\text{ N}, I_{sp}=295\text{ s}$) | 姿态律: `INERTIAL_VEC` | 点火 `2024-07-14T23:42:46.095Z` → 关机 `2024-07-15T00:17:13.904Z` （时长 **2067.8 s / 34.46 min**）| $\Delta v = 543.34\text{ m/s}$（重力损失 `0.00 m/s`）| 耗油 `57.18 kg`（`333.9` → `276.8 kg`）

### 09_Queqiao2 — 鹊桥二号 (Queqiao-2)
- **航天器参数**：初始质量 `1200.0 kg`，干重 `550.0 kg`，主发动机 `490 N Bipropellant Main Engine`（$F = 490\text{ N}$，$I_{sp} = 309\text{ s}$）
- **轨迹文件**：[CSV](./trajectories/09_Queqiao2_transfer.csv) | [CCSDS OEM v2.0](./trajectories/09_Queqiao2_transfer.oem) | [轨迹图](./figures/09_Queqiao2_transfer.png)
- **实际点火序列（7D 变质量有限推力积分）**：
  - **Launch / Carrier TLI Injection** | `2024-03-20T00:31:28.000Z` | 运载入轨分离 $\Delta v = 3138.67\text{ m/s}$
  - **TCM-1** | 发动机: `TCM Thruster (80 N)` ($F=80\text{ N}, I_{sp}=295\text{ s}$) | 姿态律: `INERTIAL_VEC` | 点火 `2024-03-21T14:32:22.227Z` → 关机 `2024-03-21T14:32:29.132Z` （时长 **6.9 s / 0.12 min**）| $\Delta v = 0.46\text{ m/s}$（重力损失 `-0.00 m/s`）| 耗油 `0.19 kg`（`1200.0` → `1199.8 kg`）
  - **LOI-1 (Operational)** | 发动机: `490 N Bipropellant Main Engine` ($F=490\text{ N}, I_{sp}=309\text{ s}$) | 姿态律: `RETROGRADE_LCI` | 点火 `2024-03-24T13:02:36.310Z` → 关机 `2024-03-24T13:13:46.384Z` （时长 **670.1 s / 11.17 min**）| $\Delta v = 286.81\text{ m/s}$（重力损失 `1.35 m/s`）| 耗油 `108.35 kg`（`1199.8` → `1091.5 kg`）

### 10_CE6 — 嫦娥六号 (Chang'e-6)
- **航天器参数**：初始质量 `8200.0 kg`，干重 `2400.0 kg`，主发动机 `3000 N Orbiter Main Engine`（$F = 3000\text{ N}$，$I_{sp} = 310\text{ s}$）
- **轨迹文件**：[CSV](./trajectories/10_CE6_transfer.csv) | [CCSDS OEM v2.0](./trajectories/10_CE6_transfer.oem) | [轨迹图](./figures/10_CE6_transfer.png)
- **实际点火序列（7D 变质量有限推力积分）**：
  - **Launch / Carrier TLI Injection** | `2024-05-03T09:26:59.999Z` | 运载入轨分离 $\Delta v = 3130.16\text{ m/s}$
  - **LOI-1 (T=12.0h)** | 发动机: `3000 N Orbiter Main Engine` ($F=3000\text{ N}, I_{sp}=310\text{ s}$) | 姿态律: `RETROGRADE_LCI` | 点火 `2024-05-08T02:04:16.887Z` → 关机 `2024-05-08T02:19:42.617Z` （时长 **925.7 s / 15.43 min**）| $\Delta v = 359.08\text{ m/s}$（重力损失 `3.32 m/s`）| 耗油 `913.53 kg`（`8200.0` → `7286.5 kg`）
  - **LOI-2 (T=4.0h)** | 发动机: `3000 N Orbiter Main Engine` ($F=3000\text{ N}, I_{sp}=310\text{ s}$) | 姿态律: `RETROGRADE_LCI` | 点火 `2024-05-09T02:07:04.387Z` → 关机 `2024-05-09T02:15:32.396Z` （时长 **508.0 s / 8.47 min**）| $\Delta v = 216.70\text{ m/s}$（重力损失 `0.42 m/s`）| 耗油 `501.31 kg`（`7286.5` → `6785.2 kg`）
  - **LOI-3 (Operational)** | 发动机: `3000 N Orbiter Main Engine` ($F=3000\text{ N}, I_{sp}=310\text{ s}$) | 姿态律: `RETROGRADE_LCI` | 点火 `2024-05-09T10:06:38.868Z` → 关机 `2024-05-09T10:15:34.392Z` （时长 **535.5 s / 8.93 min**）| $\Delta v = 246.51\text{ m/s}$（重力损失 `0.06 m/s`）| 耗油 `528.47 kg`（`6785.2` → `6256.7 kg`）
  - **LOI Circularization Trim-1 (Apolune)** | 发动机: `3000 N Orbiter Main Engine` ($F=3000\text{ N}, I_{sp}=310\text{ s}$) | 姿态律: `PROGRADE_LCI` | 点火 `2024-05-09T11:13:20.116Z` → 关机 `2024-05-09T11:13:48.988Z` （时长 **28.9 s / 0.48 min**）| $\Delta v = 13.88\text{ m/s}$（重力损失 `0.00 m/s`）| 耗油 `28.49 kg`（`6256.7` → `6228.2 kg`）
  - **LOI Circularization Trim-2 (Perilune)** | 发动机: `3000 N Orbiter Main Engine` ($F=3000\text{ N}, I_{sp}=310\text{ s}$) | 姿态律: `RETROGRADE_LCI` | 点火 `2024-05-09T12:18:43.523Z` → 关机 `2024-05-09T12:19:11.359Z` （时长 **27.8 s / 0.46 min**）| $\Delta v = 13.44\text{ m/s}$（重力损失 `-0.00 m/s`）| 耗油 `27.47 kg`（`6228.2` → `6200.7 kg`）
