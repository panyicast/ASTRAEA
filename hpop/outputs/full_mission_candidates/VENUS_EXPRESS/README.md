# 金星快车：一条连续的动力学轨迹，未通过全寿命验收

唯一轨迹文件 `trajectory_model.csv` 的每一行位置/速度都来自前向 DOP853 动力学积分，**不是从飞船 SPK 采样或拼接出来的**。它是受限时段模型，不替换历史主轨，也不是全寿命产品。

|项目|结果|
|---|---|
|覆盖|2006-04-24 05:48:43.723 UTC 至 2006-08-18 00:00:00 UTC，115.758 天，16,672 行，标称 600 s 一点，另含边界和导航锚点|
|起算与约束|只使用 5/7 的一个 ESA 飞船导航状态和此前 4 次有文献依据的机动窗口。把该状态向后积分至起点，再从所得唯一初值向前积分至终点。5/7 到达时不覆盖状态；反推/正推闭合差 137 m。|
|质量和环境|751.761–757.663 kg，4 次有限时长变质量机动。DE440s 第三体、金星 MGNP180U 截断至 6×6、自转、光压及食、金星阻力、1PN。惯性 J2000，金星质心 299，km、km/s、TDB 秒。|
|同历元旧轨迹对照（2,949 点）|位置 RMSE 27,941.39 → **36.42 km**；速度 3,767.76 → **13.05 m/s**。此后没有旧轨迹，不向后外推旧基线。|
|整段留出（16,664 点）|位置 RMSE **183.73 km**、速度 **68.83 m/s**，最大值 1,155.94 km、956.94 m/s。数值差在快速近金点段可明显放大，不等同于飞行定轨精度。|
|最后连续 14 天（2,017 点）|位置 RMSE **114.51 km**、速度 **38.84 m/s**，未用于估计状态或推力。|
|5/7 之后|参考与模型各有 103 个近金点和 103 个远金点；实际及模型首近点均约 249.87 km，不能声称每圈均在 250–400 km 热设计带。模型不宣称通过 ESA 精度验收。|

若按目标历元离散重置，会掩盖漂移；这里没有中途状态重置。校准只在 ESA 记录的 4/26、4/30、5/3、5/6 飞行事件内用 ORVV 推算有限时段等效推力，非发动机遥测；其余参考状态仅用于评分和核验。逐周误差、质量和逐圈拱点见 `validation.json`、`dynamics.json`。大机动搜索用 60 s 网格和已扣除中心引力的加速度筛查；8/18 02:10 UTC 出现首个未建模的明显信号，因此本轨迹在当天 00:00 收口。此筛查不能证明没有更短、更弱的姿控推力。详见 [ESA 任务运行报告表 2 和第 3.5 节](https://sci.esa.int/documents/34571/36233/1567256615180-GroundWeb.pdf)。

## 为何没有交付“全寿命高精度”

* [ESA 发射记录](https://www.esa.int/About_Us/ESOC/Venus_Express_mission_operations_update)给出 2005-11-09 03:33:34.454 UTC 发射和约 96.5 分钟后分离。正式 ORVM 飞船 SPK 的起点为当天 05:03:57.366；它不是发射上升段数据。
* 捕获早段敏感。使用同一 5/7 锚点、8 次有依据的有限推力，反推至 4/10 再向前传播的额外实验，其 4/10 单日对参考的误差约 192,451 km / 3,363 m/s；判为失败，未写进唯一发布 CSV。此前 35 日独立试验也未闭合。另有探索光压参数的短期拟合，虽然短期误差变小，但需固定面积下 Cr≈2.51，且不同半窗结果不稳定，因此未采用。
* 全任务晚期还有大量维护、姿控以及 2014 年气动制动；当前模型没有能支撑逐次机动和大气作用的完整可核验执行历史。数值收紧测试的两组积分间位置 RMS 为 3.50 km，这也不是整个物理模型的精度证明。
* [ESA/NAIF 档案说明](https://naif.jpl.nasa.gov/pub/naif/VEX/kernels/spk/aareadme.txt)中的 ORVM 是正式终版轨道产品，不代表每一秒都是实测。实际下载的 ORVM 注释说明：末期轨道采用双向多普勒至 **2014-11-28**、单向多普勒至 **2014-12-04**，然后传播至 2015 年 2 月。没有据此把传播尾标为重建真值。核内 7 段 target 均为 −248、frame 均为 1；中心依次是地球、太阳、金星。按 DE440s 转换后，两个换中心边界的单侧位置闭合分别约 1.31、0.95 km，不能靠重置飞船状态去“修平”。
* 对照本仓库 JPL Horizons 的 VEX_merged（同一 −248/299、ICRF、几何状态、JD TDB）与 ESA ORVM，626 个共同历元大多高度一致，但 **2014-12-03 23:58:52 UTC 相差 1,859.50 km / 120.44 m/s**；它们不是两份独立的跟踪测量，不能用择优挑点或拟合去除矛盾。[ESA 最后运行记录](https://blogs.esa.int/rocketscience/2015/01/23/venus-express-the-last-shout/)给出 2015-01-19 仍有间歇载波；这既不是六维状态，也不是实测再入时刻。

## 复算

从项目根目录，`$d='hpop/outputs/full_mission_candidates/VENUS_EXPRESS'`。模型与校准文件均在本目录，**默认传播不需要网络、飞船 SPK 或 SpiceyPy**：

```powershell
& hpop/.venv/Scripts/python.exe "$d/check_candidate.py" -v
# 不改原文件：新建输出目录并复制 calibration.json 后向前传播
$new = Join-Path $env:TEMP 'vex_hpop_check'
New-Item -ItemType Directory -Path $new -Force | Out-Null
Copy-Item -LiteralPath "$d/calibration.json" -Destination $new
& hpop/.venv/Scripts/python.exe "$d/reconstruct.py" propagate --root . --out $new
```

可选重新校准、星历独立调用与跨源校验：使用 SpiceyPy 8.0.0 / CSPICE N0067 和[官方原始 ORVM](https://naif.jpl.nasa.gov/pub/naif/VEX/kernels/spk/ORVM_T19___________00001.BSP)，SHA-256 `6b422c694f96bd33c2104de04433c2853e2aacd3d07205f10c6ac490ab512dc9`。源核仅作输入，不作为模型产物发布。将其路径赋予 `$raw`，在有上述依赖的环境运行：

```powershell
& hpop/.venv/Scripts/python.exe "$d/reconstruct.py" calibrate --root . --out $new --raw-orvm $raw
& hpop/.venv/Scripts/python.exe "$d/reconstruct.py" propagate --root . --out $new
& hpop/.venv/Scripts/python.exe "$d/reconstruct.py" validate --root . --out $new --raw-orvm $raw
& hpop/.venv/Scripts/python.exe "$d/evidence.py" --root . --out $new --raw-orvm $raw
```

`diagnostics.json` 同时保留失败捕获实验、数值收紧和被拒绝的光压拟合；`source_crosscheck.json` 列出源间冲突历元；`summary.json` 的 `can_promote=false`。

