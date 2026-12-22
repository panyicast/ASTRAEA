# 嫦娥五号全任务周期统一 HPOP 轨道重构报告（主任务采样返回 + 日地 L1 + DRO 拓展）

## 一、关键轨道参数与任务指标
- **发射 UTC**：`2020-11-23T20:30:00Z` → **结束 UTC**：`2022-01-15T14:08:23.390Z`（总计 `417.7 d`）
- **轨返分离节点**：`2020-12-16T18:01:26.547Z`（地心高度 `5000.0 km`）
- **日地 L1 周期轨地心距**：`1,442,334.0` – `1,561,486.3 km`（驻留 `135 d`）
- **地月 DRO 拓展轨月心距**：`75,851.2` – `129,811.7 km`（稳定绕飞 `30 d`）
- **累计机动总 $\Delta v$**：`6372.28 m/s`（共 `17` 次机动）
- **状态**：**PASS**

## 二、7D 变质量有限推力机动序列
- **Launch / Carrier TLI Injection** | `Launch Vehicle Upper Stage` | `2020-11-23T20:29:59.999Z` → `2020-11-23T20:29:59.999Z` (**0.0 s**) | $\Delta v = 3137.14\text{ m/s}$ | 耗油 `0.00 kg`
- **TCM-1** | `TCM Thruster (150 N)` | `2020-11-25T11:50:20.207Z` → `2020-11-25T11:50:25.023Z` (**4.8 s**) | $\Delta v = 0.09\text{ m/s}$ | 耗油 `0.25 kg`
- **LOI-1 (T=7.8h)** | `3000 N Orbiter Main Engine` | `2020-11-28T12:45:33.657Z` → `2020-11-28T13:02:47.725Z` (**1034.1 s**) | $\Delta v = 404.03\text{ m/s}$ | 耗油 `1020.44 kg`
- **LOI-2 (Operational)** | `3000 N Orbiter Main Engine` | `2020-11-29T12:10:15.369Z` → `2020-11-29T12:25:18.302Z` (**902.9 s**) | $\Delta v = 402.86\text{ m/s}$ | 耗油 `891.03 kg`
- **LOI Circularization Trim-1 (Apolune)** | `3000 N Orbiter Main Engine` | `2020-11-29T13:15:02.508Z` → `2020-11-29T13:15:28.013Z` (**25.5 s**) | $\Delta v = 12.19\text{ m/s}$ | 耗油 `25.17 kg`
- **LOI Circularization Trim-2 (Perilune)** | `3000 N Orbiter Main Engine` | `2020-11-29T14:20:15.159Z` → `2020-11-29T14:20:40.126Z` (**25.0 s**) | $\Delta v = 11.98\text{ m/s}$ | 耗油 `24.64 kg`
- **TEI-1 (First Trans-Earth Injection, 4×150 N)** | `4×150 N Orbiter Thrusters` | `2020-12-12T02:03:21.313Z` → `2020-12-12T02:32:28.264Z` (**1747.0 s**) | $\Delta v = 469.20\text{ m/s}$ | 耗油 `362.32 kg`
- **TEI-2 (Second Trans-Earth Injection, 4×150 N)** | `4×150 N Orbiter Thrusters` | `2020-12-12T13:39:48.442Z` → `2020-12-12T14:11:02.547Z` (**1874.1 s**) | $\Delta v = 605.67\text{ m/s}$ | 耗油 `388.69 kg`
- **Transearth Return TCM (2×150 N)** | `4×150 N Orbiter Thrusters` | `2020-12-12T20:05:14.450Z` → `2020-12-12T20:16:50.645Z` (**696.2 s**) | $\Delta v = 127.93\text{ m/s}$ | 耗油 `72.20 kg`
- **Orbiter Avoidance Burn (Post-Separation)** | `4×150 N Orbiter Thrusters` | `2020-12-16T18:01:05.009Z` → `2020-12-16T18:01:48.086Z` (**43.1 s**) | $\Delta v = 20.00\text{ m/s}$ | 耗油 `8.93 kg`
- **SEL1 Perigee Oberth Boost** | `4×150 N Orbiter Thrusters` | `2020-12-16T18:00:52.777Z` → `2020-12-16T18:02:43.395Z` (**110.6 s**) | $\Delta v = 52.00\text{ m/s}$ | 耗油 `22.94 kg`
- **SEL1 Manifold Transfer Burn** | `4×150 N Orbiter Thrusters` | `2020-12-26T17:55:05.321Z` → `2020-12-26T18:10:21.468Z` (**916.1 s**) | $\Delta v = 470.89\text{ m/s}$ | 耗油 `190.01 kg`
- **SEL1 Manifold Join (TCM)** | `4×150 N Orbiter Thrusters` | `2021-02-14T17:37:50.468Z` → `2021-02-14T17:42:46.396Z` (**295.9 s**) | $\Delta v = 170.09\text{ m/s}$ | 耗油 `61.38 kg`
- **SEL1 Orbit Insertion (HOI-L1)** | `4×150 N Orbiter Thrusters` | `2021-03-15T05:28:41.196Z` → `2021-03-15T05:29:18.803Z` (**37.6 s**) | $\Delta v = 22.35\text{ m/s}$ | 耗油 `7.80 kg`
- **SEL1 Departure (Unstable Manifold)** | `4×150 N Orbiter Thrusters` | `2021-07-27T23:59:10.231Z` → `2021-07-28T00:00:49.768Z` (**99.5 s**) | $\Delta v = 60.00\text{ m/s}$ | 耗油 `20.64 kg`
- **Cislunar DRO Transfer TCM** | `4×150 N Orbiter Thrusters` | `2021-11-26T14:02:34.144Z` → `2021-11-26T14:05:07.664Z` (**153.5 s**) | $\Delta v = 47.13\text{ m/s}$ | 耗油 `15.92 kg`
- **DRO Insertion (DROI, 4×150 N)** | `4×150 N Orbiter Thrusters` | `2021-12-16T13:59:18.417Z` → `2021-12-16T14:08:23.391Z` (**545.0 s**) | $\Delta v = 358.74\text{ m/s}$ | 耗油 `113.03 kg`