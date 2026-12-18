# LRO & LCROSS 全生命周期统一 HPOP 轨道重构报告

## LRO — 月球勘测轨道器 (LRO) (Lunar Reconnaissance Orbiter (LRO))
- **发射 UTC**：`2009-06-18T21:32:00Z`
- **仿真总飞行时间**：`20.282 d`
- **近月捕获 LOI-1**：`2009-06-23T09:24:05.489Z`（有限推力点火 `2477.3 s`）
- **准冻结调试轨**：`29.7 × 216.2 km`（倾角 `90.48°`）
- **极轨科学测绘轨**：`50.0 × 50.3 km`（倾角 `90.24°`，周期 `113.0 min`）
- **星上总 $\Delta v$**：`921.34 m/s`（耗油 `641.66 kg`，末质量 `1204.34 kg` / 干重 `949.0 kg`）
- **状态**：**PASS**

### 7D 变质量有限推力机动序列
- **TLI (Centaur RL10A-4-2)** | `Atlas V Centaur RL10A-4-2 (99.2 kN)` | `2009-06-18T22:02:34.793Z` → `2009-06-18T22:11:59.999Z` (**565.2 s**) | $\Delta v = 3130.36\text{ m/s}$ | 耗油 `12691.22 kg`
- **MCC-1** | `LRO 4x22 N ACS/TCM Thrusters (88 N)` | `2009-06-19T22:16:54.756Z` → `2009-06-19T22:17:05.243Z` (**10.5 s**) | $\Delta v = 0.50\text{ m/s}$ | 耗油 `0.44 kg`
- **LOI-1** | `LRO 4x89 N Hydrazine Insertion Thrusters (356 N)` | `2009-06-23T09:24:05.489Z` → `2009-06-23T10:05:22.763Z` (**2477.3 s**) | $\Delta v = 540.17\text{ m/s}$ | 耗油 `408.77 kg`
- **LOI-2** | `LRO 4x89 N Hydrazine Insertion Thrusters (356 N)` | `2009-06-24T09:32:29.435Z` → `2009-06-24T09:43:03.474Z` (**634.0 s**) | $\Delta v = 163.11\text{ m/s}$ | 耗油 `104.62 kg`
- **LOI-3** | `LRO 4x89 N Hydrazine Insertion Thrusters (356 N)` | `2009-06-25T07:36:09.564Z` → `2009-06-25T07:41:50.165Z` (**340.6 s**) | $\Delta v = 93.00\text{ m/s}$ | 耗油 `56.20 kg`
- **LOI-4** | `LRO 4x89 N Hydrazine Insertion Thrusters (356 N)` | `2009-06-26T04:25:25.463Z` → `2009-06-26T04:26:49.393Z` (**83.9 s**) | $\Delta v = 23.55\text{ m/s}$ | 耗油 `13.85 kg`
- **LOI-5** | `LRO 4x89 N Hydrazine Insertion Thrusters (356 N)` | `2009-06-27T02:01:04.866Z` → `2009-06-27T02:04:42.897Z` (**218.0 s**) | $\Delta v = 62.39\text{ m/s}$ | 耗油 `35.98 kg`
- **MOI-1 (Mapping Perilune Adjust)** | `LRO 4x22 N ACS/TCM Thrusters (88 N)` | `2009-07-04T03:07:36.087Z` → `2009-07-04T03:08:22.499Z` (**46.4 s**) | $\Delta v = 3.33\text{ m/s}$ | 耗油 `1.94 kg`
- **MOI-2 (Mapping Circularization)** | `LRO 4x89 N Hydrazine Insertion Thrusters (356 N)` | `2009-07-04T04:07:16.533Z` → `2009-07-04T04:09:16.906Z` (**120.4 s**) | $\Delta v = 35.29\text{ m/s}$ | 耗油 `19.86 kg`

## LCROSS — 月球陨石坑观测与传感卫星 (LCROSS) (Lunar Crater Observation and Sensing Satellite (LCROSS))
- **发射 UTC**：`2009-06-18T21:32:00Z`
- **仿真总飞行时间**：`112.471 d`
- **月球借力飞越**：`2009-06-23T11:00:18.956Z`（近月高度 `2039.4 km`）→ 进入高倾角 LGALRO（倾角 `60.46°`，周期 `39.64 d`，最大地心距 `580,551.3 km`）
- **凯布斯南极撞击**：半人马座末级 `2009-10-09T09:26:44.114Z`（高度 `0.00 km`，纬度 `-71.42°`，速度 `2.506 km/s`）；牧羊犬号 `2009-10-09T09:30:44.115Z`（滞后 `4.00 min`，纬度 `-71.42°`）
- **星上总 $\Delta v$**：`80.25 m/s`（耗油 `96.01 kg`，末质量 `524.99 kg` / 干重 `315.0 kg`）
- **状态**：**PASS**

### 7D 变质量有限推力机动序列
- **LCM-1 (Pre-Swingby LGALRO Targeting)** | `LCROSS S-S/C 2x22 N Hydrazine Thrusters (44 N)` | `2009-06-20T17:59:40.479Z` → `2009-06-20T18:00:19.520Z` (**39.0 s**) | $\Delta v = 0.60\text{ m/s}$ | 耗油 `0.80 kg`
- **LCM-2 (Apogee 3 Cabeus South-Pole Targeting)** | `LCROSS S-S/C 2x22 N Hydrazine Thrusters (44 N)` | `2009-09-22T11:21:56.026Z` → `2009-09-22T12:38:03.973Z` (**4567.9 s**) | $\Delta v = 71.21\text{ m/s}$ | 耗油 `93.16 kg`
- **S-S/C Braking Burn (Post-Separation)** | `LCROSS S-S/C 2x22 N Hydrazine Thrusters (44 N)` | `2009-10-08T23:45:44.138Z` → `2009-10-08T23:47:24.992Z` (**100.8 s**) | $\Delta v = 8.44\text{ m/s}$ | 耗油 `2.06 kg`
