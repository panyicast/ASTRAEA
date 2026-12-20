# 麦哲伦号金星探测器 (Magellan) (MAGELLAN) — HPOP 全生命周期轨道重构摘要

- **COSPAR ID**: `1989-033B`
- **发射时间 (STS-30/IUS)**: `1989-05-04T18:47:00Z`
- **VOI 历元**: `1990-08-10T16:30:59.957Z`
- **重构终历元**: `1990-08-16T01:10:27.909Z`
- **收斂状态**: `PASS`
- **发射 C3**: `7.318 km²/s²` (Lambert 初值 `7.318 km²/s²`)
- **金星到达 v∞**: `4.4568 km/s`
- **VOI 近金高度 / 倾角**: `293.96 km / 85.5°`
- **VOI 点火时长 / Δv**: `82.8 s / 2613.84 m/s`
- **初始测绘轨 (Mapping)**: `292.4 × 8468.6 km` (`i=85.5°`, `T=3.263 h`)
- **大气刹车 (Aerobraking)**: 零推进剂压缩等效 `Δv_drag=1221.1 m/s` (代表 730 圈, `1993-05-25 to 1993-08-03`)
- **圆化重力测绘轨 (Science)**: `197.0 × 552.7 km` (`i=85.5°`, `T=94.66 min`)
- **总机动 Δv / 消耗推进剂**: `2751.09 m/s / 2142.57 kg`
- **质量剖面**: `3445.0 kg` → (抛 Star 48B 壳体 `132.0 kg`) → 末段 `1170.43 kg` (干重 `1035.0 kg`, 余量 `+135.43 kg`)

## 有限推力轨道机动序列

| # | 机动名称 | 发动机 | 点火 UTC | 时长 (s) | Δv (m/s) | 重力损失 (m/s) | 耗油 (kg) |
|---|----------|--------|----------|----------|----------|----------------|-----------|
| 1 | TCM-1 (Early Cruise Injection Trim) | Hydrazine TCM Thrusters (445 N) | `1989-05-21T15:55:01.499Z` | 597.0 | 78.5 | -0.0 | 120.4 |
| 2 | TCM-2 (Mid-Course Correction) | Hydrazine TCM Thrusters (445 N) | `1990-03-13T17:59:51.331Z` | 17.34 | 2.32 | -0.0 | 3.5 |
| 3 | TCM-3 (Approach Trim) | Hydrazine RCS Thrusters (22 N) | `1990-07-25T17:53:00.485Z` | 839.03 | 5.56 | -0.0 | 8.37 |
| 4 | VOI (Star 48B Venus Orbit Insertion) | Thiokol Star 48B SRM (68.6 kN) | `1990-08-10T16:30:18.569Z` | 82.78 | 2613.84 | 0.34 | 1983.01 |
| 5 | OBM (Aerobraking Entry Periapsis Lowering) | Hydrazine Thrusters (445 N) | `1990-08-11T13:42:37.447Z` | 83.37 | 31.2 | -0.0 | 16.81 |
| 6 | ABX (Aerobraking Exit Periapsis Raise) | Hydrazine Thrusters (445 N) | `1990-08-15T12:32:19.835Z` | 51.96 | 19.67 | -0.0 | 10.48 |

## 工程假设与数据源说明

- `area_m2`: 15.0 m^2 (engineering estimate: dual solar panels + 3.7 m HGA)
- `cr`: 1.35 (typical engineering estimate)
- `cd`: 2.2 (typical engineering estimate)
- `srm_casing_jettison`: 132.0 kg Star 48B burnout casing jettisoned immediately post-VOI
- `aerobraking`: 730 real passes (70 d) condensed to continuous C1 periapsis drag spiral with dm/dt = 0

## 参考文献

- NASA/JPL Magellan Flight Report & Press Kit (1989-1994), COSPAR 1989-033B
- Lyons, D. T. et al. (1995), Aerobraking Magellan, J. Spacecraft and Rockets 32(3), 473-478
- Saunders, R. S. et al. (1992), Magellan Mission Summary, J. Geophys. Res. 97(E8), 13067-13090
- Konopliv, A. S. et al. (1999), Venus Gravity: 180th Degree and Order Model, Icarus 139(1), 3-18
