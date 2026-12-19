# 嫦娥五号全任务周期统一 HPOP 轨道重构报告（主任务采样返回 + 日地 L1 + DRO 拓展）

## 一、关键轨道参数与任务指标
- **发射 UTC**：`2020-11-23T20:30:00Z` → **结束 UTC**：`2022-02-09T00:01:53.812Z`（总计 `442.1 d`）
- **轨返分离节点**：`2020-12-16T17:13:00.000Z`（地心高度 `5001.9 km`）
- **日地 L1 周期轨地心距**：`1,299,101.5` – `1,561,486.2 km`（驻留 `135 d`）
- **地月 DRO 拓展轨月心距**：`59,206.0` – `107,262.8 km`（稳定绕飞 `30 d`）
- **累计机动总 $\Delta v$**：`11712.63 m/s`（共 `19` 次机动）
- **状态**：**PASS**

## 二、7D 变质量有限推力机动序列
- **Launch / Carrier TLI Injection** | `Launch Vehicle Upper Stage` | `2020-11-23T20:29:59.999Z` → `2020-11-23T20:29:59.999Z` (**0.0 s**) | $\Delta v = 3137.13\text{ m/s}$ | 耗油 `0.00 kg`
- **TCM-1** | `TCM Thruster (150 N)` | `2020-11-25T11:50:42.352Z` → `2020-11-25T11:50:48.827Z` (**6.5 s**) | $\Delta v = 0.12\text{ m/s}$ | 耗油 `0.34 kg`
- **LOI-1 (T=7.8h)** | `3000 N Orbiter Main Engine` | `2020-11-28T12:46:04.304Z` → `2020-11-28T13:03:18.325Z` (**1034.0 s**) | $\Delta v = 404.01\text{ m/s}$ | 耗油 `1020.39 kg`
- **LOI-2 (Operational)** | `3000 N Orbiter Main Engine` | `2020-11-29T12:10:46.048Z` → `2020-11-29T12:25:48.974Z` (**902.9 s**) | $\Delta v = 402.86\text{ m/s}$ | 耗油 `891.03 kg`
- **LOI Circularization Trim-1 (Apolune)** | `3000 N Orbiter Main Engine` | `2020-11-29T13:15:33.219Z` → `2020-11-29T13:15:58.726Z` (**25.5 s**) | $\Delta v = 12.19\text{ m/s}$ | 耗油 `25.17 kg`
- **LOI Circularization Trim-2 (Perilune)** | `3000 N Orbiter Main Engine` | `2020-11-29T14:20:45.875Z` → `2020-11-29T14:21:10.844Z` (**25.0 s**) | $\Delta v = 11.98\text{ m/s}$ | 耗油 `24.64 kg`
- **TEI-1 (First Trans-Earth Injection, 4×150 N)** | `4×150 N Orbiter Thrusters` | `2020-12-12T02:04:04.835Z` → `2020-12-12T02:31:44.742Z` (**1659.9 s**) | $\Delta v = 469.07\text{ m/s}$ | 耗油 `344.26 kg`
- **TEI-2 (Second Trans-Earth Injection, 4×150 N)** | `4×150 N Orbiter Thrusters` | `2020-12-12T14:01:55.085Z` → `2020-12-12T14:25:01.350Z` (**1386.3 s**) | $\Delta v = 460.00\text{ m/s}$ | 耗油 `287.51 kg`
- **TEI-2b (Transearth Departure Trim, 4×150 N)** | `4×150 N Orbiter Thrusters` | `2020-12-12T18:09:55.828Z` → `2020-12-12T18:40:06.871Z` (**1811.0 s**) | $\Delta v = 737.97\text{ m/s}$ | 耗油 `375.61 kg`
- **Transearth Return TCM (2×150 N)** | `4×150 N Orbiter Thrusters` | `2020-12-14T03:12:59.749Z` → `2020-12-14T03:13:00.250Z` (**0.5 s**) | $\Delta v = 0.12\text{ m/s}$ | 耗油 `0.05 kg`
- **Orbiter Avoidance Burn (Post-Separation)** | `4×150 N Orbiter Thrusters` | `2020-12-16T17:07:15.293Z` → `2020-12-16T17:18:44.706Z` (**689.4 s**) | $\Delta v = 450.00\text{ m/s}$ | 耗油 `142.98 kg`
- **SEL1 Transfer Injection** | `4×150 N Orbiter Thrusters` | `2020-12-20T04:57:21.327Z` → `2020-12-20T05:40:08.085Z` (**2566.8 s**) | $\Delta v = 2849.87\text{ m/s}$ | 耗油 `532.35 kg`
- **SEL1 Manifold Insertion (Apogee)** | `4×150 N Orbiter Thrusters` | `2021-01-05T14:31:49.389Z` → `2021-01-05T14:37:46.340Z` (**357.0 s**) | $\Delta v = 768.80\text{ m/s}$ | 耗油 `74.03 kg`
- **SEL1 Transfer TCM** | `4×150 N Orbiter Thrusters` | `2021-02-14T21:14:26.165Z` → `2021-02-14T21:14:26.418Z` (**0.3 s**) | $\Delta v = 0.31\text{ m/s}$ | 耗油 `0.03 kg`
- **SEL1 Orbit Insertion (HOI-L1)** | `4×150 N Orbiter Thrusters` | `2021-03-15T05:28:23.319Z` → `2021-03-15T05:29:36.680Z` (**73.4 s**) | $\Delta v = 186.92\text{ m/s}$ | 耗油 `15.21 kg`
- **SEL1 Departure (Return to Earth-Moon)** | `4×150 N Orbiter Thrusters` | `2021-07-27T23:58:35.715Z` → `2021-07-28T00:01:24.284Z` (**168.6 s**) | $\Delta v = 481.64\text{ m/s}$ | 耗油 `34.96 kg`
- **Lunar Flyby Transfer Trim** | `4×150 N Orbiter Thrusters` | `2021-09-11T23:59:16.047Z` → `2021-09-12T00:00:43.952Z` (**87.9 s**) | $\Delta v = 287.07\text{ m/s}$ | 耗油 `18.23 kg`
- **Cislunar DRO Transfer TCM** | `4×150 N Orbiter Thrusters` | `2021-11-09T23:59:30.618Z` → `2021-11-10T00:00:29.381Z` (**58.8 s**) | $\Delta v = 102.67\text{ m/s}$ | 耗油 `6.09 kg`
- **DRO Insertion (DROI, 4×150 N)** | `4×150 N Orbiter Thrusters` | `2022-01-09T23:58:06.186Z` → `2022-01-10T00:01:53.813Z` (**227.6 s**) | $\Delta v = 949.90\text{ m/s}$ | 耗油 `47.21 kg`