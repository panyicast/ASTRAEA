# 嫦娥五号全任务周期统一 HPOP 轨道重构报告（主任务采样返回 + 日地 L1 + DRO 拓展）

## 一、关键轨道参数与任务指标
- **发射 UTC**：`2020-11-23T20:30:00Z` → **结束 UTC**：`2022-02-09T00:03:53.300Z`（总计 `442.1 d`）
- **轨返分离节点**：`2020-12-16T17:13:00.000Z`（地心高度 `5000.0 km`）
- **日地 L1 周期轨地心距**：`1,407,902.1` – `1,578,668.4 km`（驻留 `135 d`）
- **地月 DRO 拓展轨月心距**：`59,210.1` – `106,920.0 km`（稳定绕飞 `30 d`）
- **累计机动总 $\Delta v$**：`9578.27 m/s`（共 `18` 次机动）
- **状态**：**PASS**

## 二、7D 变质量有限推力机动序列
- **Launch / Carrier TLI Injection** | `Launch Vehicle Upper Stage` | `2020-11-23T20:29:59.999Z` → `2020-11-23T20:29:59.999Z` (**0.0 s**) | $\Delta v = 3137.13\text{ m/s}$ | 耗油 `0.00 kg`
- **TCM-1** | `TCM Thruster (150 N)` | `2020-11-25T11:50:42.379Z` → `2020-11-25T11:50:48.827Z` (**6.4 s**) | $\Delta v = 0.12\text{ m/s}$ | 耗油 `0.33 kg`
- **LOI-1 (T=7.8h)** | `3000 N Orbiter Main Engine` | `2020-11-28T12:46:02.785Z` → `2020-11-28T13:03:16.817Z` (**1034.0 s**) | $\Delta v = 404.02\text{ m/s}$ | 耗油 `1020.41 kg`
- **LOI-2 (Operational)** | `3000 N Orbiter Main Engine` | `2020-11-29T12:10:44.497Z` → `2020-11-29T12:25:47.431Z` (**902.9 s**) | $\Delta v = 402.86\text{ m/s}$ | 耗油 `891.04 kg`
- **LOI Circularization Trim-1 (Apolune)** | `3000 N Orbiter Main Engine` | `2020-11-29T13:15:31.494Z` → `2020-11-29T13:15:56.989Z` (**25.5 s**) | $\Delta v = 12.19\text{ m/s}$ | 耗油 `25.16 kg`
- **LOI Circularization Trim-2 (Perilune)** | `3000 N Orbiter Main Engine` | `2020-11-29T14:20:44.103Z` → `2020-11-29T14:21:09.061Z` (**25.0 s**) | $\Delta v = 11.98\text{ m/s}$ | 耗油 `24.63 kg`
- **TEI-1 (First Trans-Earth Injection, 4×150 N)** | `4×150 N Orbiter Thrusters` | `2020-12-12T02:04:04.820Z` → `2020-12-12T02:31:44.757Z` (**1659.9 s**) | $\Delta v = 469.08\text{ m/s}$ | 耗油 `344.27 kg`
- **TEI-2 (Second Trans-Earth Injection, 4×150 N)** | `4×150 N Orbiter Thrusters` | `2020-12-12T13:48:20.617Z` → `2020-12-12T14:37:12.843Z` (**2932.2 s**) | $\Delta v = 1077.48\text{ m/s}$ | 耗油 `608.14 kg`
- **Transearth Return TCM (2×150 N)** | `4×150 N Orbiter Thrusters` | `2020-12-14T02:54:52.139Z` → `2020-12-14T03:31:07.860Z` (**2175.7 s**) | $\Delta v = 530.09\text{ m/s}$ | 耗油 `225.62 kg`
- **Orbiter Avoidance Burn (Post-Separation)** | `4×150 N Orbiter Thrusters` | `2020-12-16T17:12:08.364Z` → `2020-12-16T17:13:51.635Z` (**103.3 s**) | $\Delta v = 50.00\text{ m/s}$ | 耗油 `21.42 kg`
- **SEL1 Transfer Injection** | `4×150 N Orbiter Thrusters` | `2020-12-20T04:52:25.919Z` → `2020-12-20T05:35:17.352Z` (**2571.4 s**) | $\Delta v = 1647.02\text{ m/s}$ | 耗油 `533.31 kg`
- **SEL1 Manifold Insertion (Apogee)** | `4×150 N Orbiter Thrusters` | `2021-01-05T14:29:53.931Z` → `2021-01-05T14:39:41.798Z` (**587.9 s**) | $\Delta v = 557.79\text{ m/s}$ | 耗油 `121.92 kg`
- **SEL1 Transfer TCM** | `4×150 N Orbiter Thrusters` | `2021-02-14T21:14:26.092Z` → `2021-02-14T21:14:26.491Z` (**0.4 s**) | $\Delta v = 0.21\text{ m/s}$ | 耗油 `0.04 kg`
- **SEL1 Orbit Insertion (HOI-L1)** | `4×150 N Orbiter Thrusters` | `2021-03-15T05:27:33.205Z` → `2021-03-15T05:30:26.794Z` (**173.6 s**) | $\Delta v = 187.63\text{ m/s}$ | 耗油 `36.00 kg`
- **SEL1 Departure (Return to Earth-Moon)** | `4×150 N Orbiter Thrusters` | `2021-07-27T23:59:24.977Z` → `2021-07-28T00:00:35.022Z` (**70.0 s**) | $\Delta v = 79.29\text{ m/s}$ | 耗油 `14.53 kg`
- **Lunar Flyby Transfer Trim** | `4×150 N Orbiter Thrusters` | `2021-09-11T23:58:43.021Z` → `2021-09-12T00:01:16.978Z` (**154.0 s**) | $\Delta v = 182.33\text{ m/s}$ | 耗油 `31.93 kg`
- **Cislunar DRO Transfer TCM** | `4×150 N Orbiter Thrusters` | `2021-11-09T23:57:56.906Z` → `2021-11-10T00:02:03.093Z` (**246.2 s**) | $\Delta v = 154.52\text{ m/s}$ | 耗油 `25.53 kg`
- **DRO Insertion (DROI, 4×150 N)** | `4×150 N Orbiter Thrusters` | `2022-01-09T23:56:06.699Z` → `2022-01-10T00:03:53.300Z` (**466.6 s**) | $\Delta v = 674.53\text{ m/s}$ | 耗油 `96.77 kg`