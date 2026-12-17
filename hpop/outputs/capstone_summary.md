# CAPSTONE 全过程统一 HPOP 轨道重构报告

## 一、关键轨道参数与任务指标
- **发射 UTC**：`2022-06-28T09:55:00Z`（Rocket Lab Electron / 新西兰马希亚半岛 LC-1B）
- **TLI 分离 UTC**：`2022-07-04T07:18:00Z`（$C_3 = -0.5991\text{ km}^2/\text{s}^2$）
- **弱稳定边界 (BLT) 远地点**：`1,533,101.1 km`（`2022-08-25T19:02:34.577Z`）
- **转移飞行时间**：`132.723 d`
- **NRHO 入轨 (NIM) UTC**：`2022-11-14T00:39:00Z`（到达位置偏差 `4.487 km`）
- **9:2 南 L2 NRHO 几何**：近月点 `1379.3 km`（月球北极上方）× 远月点 `71,083.4 km`（月球南极上方），周期 `6.5624 d`
- **航天器总 $\Delta v$**：`278.70 m/s`（耗散推进剂 `3.030 kg`，末质量 `21.970 kg`）
- **状态**：**PASS**

## 二、7D 变质量有限推力机动序列
- **Lunar Photon Burn 1 (Apogee Raising -> 1,300 km)** | `Rocket Lab HyperCurie (Upper Stage)` | `2022-06-29T09:03:29.770Z` → `2022-06-29T09:03:29.770Z` (**0.0 s**) | $\Delta v = 467.26\text{ m/s}$ | 耗油 `0.000 kg`
- **Lunar Photon Burn 2 (Apogee Raising -> 3,600 km)** | `Rocket Lab HyperCurie (Upper Stage)` | `2022-06-29T11:08:25.429Z` → `2022-06-29T11:08:25.429Z` (**0.0 s**) | $\Delta v = 710.60\text{ m/s}$ | 耗油 `0.000 kg`
- **Lunar Photon Burn 3 (Apogee Raising -> 9,500 km)** | `Rocket Lab HyperCurie (Upper Stage)` | `2022-06-29T14:25:45.996Z` → `2022-06-29T14:25:45.996Z` (**0.0 s**) | $\Delta v = 779.36\text{ m/s}$ | 耗油 `0.000 kg`
- **Lunar Photon Burn 4 (Apogee Raising -> 26,000 km)** | `Rocket Lab HyperCurie (Upper Stage)` | `2022-06-29T21:56:40.034Z` → `2022-06-29T21:56:40.034Z` (**0.0 s**) | $\Delta v = 515.67\text{ m/s}$ | 耗油 `0.000 kg`
- **Lunar Photon Burn 5 (Apogee Raising -> 68,000 km)** | `Rocket Lab HyperCurie (Upper Stage)` | `2022-06-30T20:27:27.930Z` → `2022-06-30T20:27:27.930Z` (**0.0 s**) | $\Delta v = 267.45\text{ m/s}$ | 耗油 `0.000 kg`
- **Lunar Photon Burn 7 (HyperCurie TLI)** | `Rocket Lab HyperCurie (Upper Stage)` | `2022-07-04T07:18:00.000Z` → `2022-07-04T07:18:00.000Z` (**0.0 s**) | $\Delta v = 162.03\text{ m/s}$ | 耗油 `0.000 kg`
- **TCM-2 (Apogee WSB Injection)** | `Stellar Exploration 4×0.25 N Hydrazine` | `2022-08-26T18:47:44.860Z` → `2022-08-26T19:16:49.039Z` (**1744.2 s**) | $\Delta v = 70.92\text{ m/s}$ | 耗油 `0.808 kg`
- **TCM-3 (Post-Apogee WSB Targeting)** | `Stellar Exploration 4×0.25 N Hydrazine` | `2022-09-08T12:58:31.954Z` → `2022-09-08T12:58:32.454Z` (**0.5 s**) | $\Delta v = 0.02\text{ m/s}$ | 耗油 `0.000 kg`
- **TCM-4 (NRHO Perilune Approach)** | `Stellar Exploration 4×0.25 N Hydrazine` | `2022-10-27T12:44:07.509Z` → `2022-10-27T12:44:09.440Z` (**1.9 s**) | $\Delta v = 0.08\text{ m/s}$ | 耗油 `0.001 kg`
- **NIM (NRHO Insertion Maneuver)** | `Stellar Exploration 4×0.25 N Hydrazine` | `2022-11-14T00:33:50.897Z` → `2022-11-14T00:44:09.102Z` (**618.2 s**) | $\Delta v = 25.71\text{ m/s}$ | 耗油 `0.287 kg`
- **ICM-1 (Insertion Cleanup Maneuver 1)** | `Stellar Exploration 4×0.25 N Hydrazine` | `2022-11-15T00:31:10.857Z` → `2022-11-15T00:46:49.142Z` (**938.3 s**) | $\Delta v = 39.61\text{ m/s}$ | 耗油 `0.435 kg`
- **ICM-2 (NRHO Apolune Periodic Lock)** | `Stellar Exploration 4×0.25 N Hydrazine` | `2022-11-17T10:38:16.757Z` → `2022-11-17T10:43:26.137Z` (**309.4 s**) | $\Delta v = 13.22\text{ m/s}$ | 耗油 `0.143 kg`
- **OMM-2 (NRHO Rev 2 Apolune)** | `Stellar Exploration 4×0.25 N Hydrazine` | `2022-11-24T02:58:11.658Z` → `2022-11-24T03:01:17.017Z` (**185.4 s**) | $\Delta v = 7.96\text{ m/s}$ | 耗油 `0.086 kg`
- **OMM-4 (NRHO Rev 4 Apolune)** | `Stellar Exploration 4×0.25 N Hydrazine` | `2022-12-07T11:44:45.502Z` → `2022-12-07T11:48:23.787Z` (**218.3 s**) | $\Delta v = 9.41\text{ m/s}$ | 耗油 `0.101 kg`
- **OMM-5 (NRHO Rev 5 Apolune)** | `Stellar Exploration 4×0.25 N Hydrazine` | `2022-12-14T09:51:12.848Z` → `2022-12-14T09:53:42.893Z` (**150.0 s**) | $\Delta v = 6.49\text{ m/s}$ | 耗油 `0.070 kg`
- **OMM-6 (NRHO Rev 6 Apolune)** | `Stellar Exploration 4×0.25 N Hydrazine` | `2022-12-21T02:20:17.515Z` → `2022-12-21T02:21:52.120Z` (**94.6 s**) | $\Delta v = 4.10\text{ m/s}$ | 耗油 `0.044 kg`
- **OMM-7 (NRHO Rev 7 Apolune)** | `Stellar Exploration 4×0.25 N Hydrazine` | `2022-12-27T11:33:35.116Z` → `2022-12-27T11:35:22.180Z` (**107.1 s**) | $\Delta v = 4.65\text{ m/s}$ | 耗油 `0.050 kg`
- **OMM-9 (NRHO Rev 9 Apolune)** | `Stellar Exploration 4×0.25 N Hydrazine` | `2023-01-09T22:33:47.180Z` → `2023-01-09T22:37:45.025Z` (**237.8 s**) | $\Delta v = 10.38\text{ m/s}$ | 耗油 `0.110 kg`
- **OMM-10 (NRHO Rev 10 Apolune)** | `Stellar Exploration 4×0.25 N Hydrazine` | `2023-01-16T16:43:53.604Z` → `2023-01-16T16:47:39.485Z` (**225.9 s**) | $\Delta v = 9.90\text{ m/s}$ | 耗油 `0.105 kg`
- **OMM-12 (NRHO Rev 12 Apolune)** | `Stellar Exploration 4×0.25 N Hydrazine` | `2023-01-29T17:58:11.511Z` → `2023-01-29T17:58:40.933Z` (**29.4 s**) | $\Delta v = 1.29\text{ m/s}$ | 耗油 `0.014 kg`
- **OMM-14 (NRHO Rev 14 Apolune)** | `Stellar Exploration 4×0.25 N Hydrazine` | `2023-02-12T05:53:37.627Z` → `2023-02-12T05:55:18.947Z` (**101.3 s**) | $\Delta v = 4.46\text{ m/s}$ | 耗油 `0.047 kg`
- **OMM-15 (NRHO Rev 15 Apolune)** | `Stellar Exploration 4×0.25 N Hydrazine` | `2023-02-18T17:32:42.211Z` → `2023-02-18T17:35:06.653Z` (**144.4 s**) | $\Delta v = 6.37\text{ m/s}$ | 耗油 `0.067 kg`
- **OMM-16 (NRHO Rev 16 Apolune)** | `Stellar Exploration 4×0.25 N Hydrazine` | `2023-02-25T06:09:07.122Z` → `2023-02-25T06:12:45.838Z` (**218.7 s**) | $\Delta v = 9.69\text{ m/s}$ | 耗油 `0.101 kg`
- **OMM-17 (NRHO Rev 17 Apolune)** | `Stellar Exploration 4×0.25 N Hydrazine` | `2023-03-04T01:52:32.333Z` → `2023-03-04T01:54:59.830Z` (**147.5 s**) | $\Delta v = 6.56\text{ m/s}$ | 耗油 `0.068 kg`
- **OMM-18 (NRHO Rev 18 Apolune)** | `Stellar Exploration 4×0.25 N Hydrazine` | `2023-03-10T20:13:20.981Z` → `2023-03-10T20:15:39.655Z` (**138.7 s**) | $\Delta v = 6.18\text{ m/s}$ | 耗油 `0.064 kg`
- **OMM-21 (NRHO Rev 21 Apolune)** | `Stellar Exploration 4×0.25 N Hydrazine` | `2023-03-30T14:09:11.877Z` → `2023-03-30T14:13:03.977Z` (**232.1 s**) | $\Delta v = 10.39\text{ m/s}$ | 耗油 `0.108 kg`
- **OMM-22 (NRHO Rev 22 Apolune)** | `Stellar Exploration 4×0.25 N Hydrazine` | `2023-04-06T09:49:34.115Z` → `2023-04-06T09:53:22.597Z` (**228.5 s**) | $\Delta v = 10.27\text{ m/s}$ | 耗油 `0.106 kg`
- **OMM-23 (NRHO Rev 23 Apolune)** | `Stellar Exploration 4×0.25 N Hydrazine` | `2023-04-13T00:18:42.284Z` → `2023-04-13T00:22:32.287Z` (**230.0 s**) | $\Delta v = 10.39\text{ m/s}$ | 耗油 `0.107 kg`
- **OMM-24 (NRHO Rev 24 Apolune)** | `Stellar Exploration 4×0.25 N Hydrazine` | `2023-04-19T11:57:36.663Z` → `2023-04-19T12:00:22.544Z` (**165.9 s**) | $\Delta v = 7.53\text{ m/s}$ | 耗油 `0.077 kg`
- **OMM-25 (NRHO Rev 25 Apolune)** | `Stellar Exploration 4×0.25 N Hydrazine` | `2023-04-26T03:37:20.555Z` → `2023-04-26T03:37:29.054Z` (**8.5 s**) | $\Delta v = 0.39\text{ m/s}$ | 耗油 `0.004 kg`
- **OMM-26 (NRHO Rev 26 Apolune)** | `Stellar Exploration 4×0.25 N Hydrazine` | `2023-05-02T21:15:33.445Z` → `2023-05-02T21:16:33.082Z` (**59.6 s**) | $\Delta v = 2.71\text{ m/s}$ | 耗油 `0.028 kg`