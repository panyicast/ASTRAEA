# 2001 Mars Odyssey：连续巡航和初始捕获重建

**覆盖：2001-04-08 00:00 至 2001-10-26 00:00 TDB，共 201 天。** 日心巡航至火星捕获不重置状态或质量。项目原始主轨迹未替换。

## 同一批留出历元的独立 CSV 复算

原始参考为 JPL Horizons 航天器 −53（Odyssey_merged）相对太阳 10 或火星 499 的几何 ICRF 矢量，JD TDB。位置/速度均为三维误差的模长，按参考历元等权。

| 段 | 留出历元 | 位置 RMSE 原 → 新（km） | 速度 RMSE 原 → 新（m/s） | 新位置中位 / 最大（km） |
|---|---:|---:|---:|---:|
| 日心巡航，约 199 天 | 368/399 | 107,629.52 → **25.708** | 23.9683 → **0.02504** | 21.15 / 50.32 |
| 火星接近和捕获，5 天（与日心末段有重叠） | 115/121 | 21,622.97 → **2.960** | 1,151.37 → **0.17389** | 2.16 / 6.08 |

日心 31 个校准历元，包括初状态、四次修正前后、约每 8 天及两处末段导航历元。火心 121 点中，排除该段 4 个校准历元和与日心校准共用的 2 个历元。原质量审计 397 点、107,194.38 km 是另一组样本，不能作为上述 368 点的分母。最后一次小时级校准以后的 40 个小时，位置/速度 RMSE 为 **4.10 km / 0.269 m/s**；第二近火点附近整段留出的 101 个分钟历元为 **1.74 km / 0.808 m/s**。属于同一轨道解的留出历元，不是独立的测距/多普勒观测。

冻结后新请求的错相位验证见 `MARS_ODYSSEY_frozen_validation.json`，没有根据其结果再次调参。

## 模型与公开来源

- [JPL 的 TCM‑1](https://www.jpl.nasa.gov/news/mars-odyssey-mission-status-2/)、[TCM‑2](https://www.jpl.nasa.gov/news/mars-odyssey-fine-tunes-flight-path/)、[TCM‑3](https://www.jpl.nasa.gov/news/mars-odyssey-mission-status-16/)、[TCM‑4](https://www.jpl.nasa.gov/news/mars-odyssey-mission-status-17/) 当年执行通告给出了四次机动的日期、时长和 Δv；原项目模拟了两次。TCM‑3 当地 9 月 16 日晚是 UTC 9 月 17 日。用相邻航天器状态估计方向，随后有限时长、变质量积分。每段巡航估计一个有界平均余加速度；代表姿态活动、光压等未建模作用，不是测得的独立力或附加机动。
- 入轨不从参考重置位置或质量。用少数分钟区间约束低阶指向历史，以三个早期捕获历元约束能量和方向。[JPL 导航飞行史](https://descanso.jpl.nasa.gov/evolution/AAS_14-255.pdf) 给出实际入轨约 1,433 m/s；分钟星历扣除模型重力后积分约 1,434 m/s；新模型 **1,433.79 m/s**。记录名义推力、有效推力和模型耗油，不声称这些是阀门遥测。
- [JPL 遥测表 5‑4](https://descanso.jpl.nasa.gov/DPSummary/odyssey_telecom.pdf) 的 02:26:19 UTC 是地面接收时刻；[资料](https://www.jpl.nasa.gov/news/press_kits/odysseyarrival.pdf) 给出单向光时约 8 分 30 秒。遥测表描述约 1,184 s；分钟星历推断的有效推力时长 **1,218 s**，相差约 **34 s**。保留两个定义，不把推定时长当实测阀门记录。
- 这是使用前后历元的历史平滑重建，不是自发射起的独立盲预测。所有未拟合轨迹点由连续方程产生，未把对照星历逐点贴回轨迹。

## 事件、物理门禁与未完成范围

- 历史捕获周期约 **18.6 h**；同一高空历元模型 / 参考 **18.599340 / 18.599338 h**，该点用于校准。推力截止瞬间的密切周期另为 **18.660911 h**，不能与缓变轨道的平均描述混淆。
- 第二近火点：参考 / 模型 IAU 椭球法线高度 **293.263 / 293.739 km**，偏高 **0.477 km**，晚 **0.262 s**。如用半径减赤道半径，两者为 **276.203 / 276.680 km**。本次椭球口径下模型在历史设计高度 **300 ±25 km** 内；飞行资料中的 ±25 km 是交付的 **3σ** 窗，未给出与本模型完全相同的高度基准及协方差，不能据此认证 3σ。
- 标准 CSV 3,662 行，201 天时间严格递增，质量 729.7 → 459.016 kg，始终高于干重 376.3 kg。两帧实际文件交接位置差 0 km，速度约 6.5×10⁻¹⁰ m/s，质量 0 kg；项目 strict 物理审计通过。
- 终点与旧主轨同历元仍相差 **35,205 km / 943 m/s / 6.70 kg**。旧轨将实际跨月的大气制动压缩到数天，不能在该处接续；后续 332 次大气制动、科学测绘及长期中继未由本解验证。项目没有统一数值 RMSE 合格线。

## 复现

目录中的连续 CSV 提供地/日/火星中心状态；OEM 含日心、火心两个 META 段，PNG 为对照图。两份 summary JSON 含标准、来源、参数与排除点，variant_checks 含输入哈希及接缝检查。WebUI 变体卡能下载连续 CSV。

从项目根目录运行（另建输出目录，不覆盖原主轨）：

```powershell
$py = '.\hpop\.venv\Scripts\python.exe'
$out = Join-Path $env:TEMP 'astraea_odyssey_rebuild'
# 若缺少两个分钟级缓存才执行下一行：
# & $py -B hpop/scripts/fetch_odyssey_moi.py --out hpop/data/flight_ephem/mars_odyssey
& $py -B hpop/scripts/build_odyssey_variant.py --out $out
& $py -B hpop/scripts/odyssey_frozen_check.py --out $out --cache hpop/data/flight_ephem/mars_odyssey
& $py -B .agents/skills/spacecraft-trajectory-reconstruction/scripts/audit_trajectory.py "$out/MARS_ODYSSEY_reference_conditioned.csv" --dry-mass 376.3 --strict
```

首次获取冻结检验参考，可在冻结输出 CSV 后对冻结验证命令加 `--fetch`。它不属于校准输入。
