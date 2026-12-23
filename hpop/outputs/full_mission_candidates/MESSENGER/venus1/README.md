# MESSENGER：首年接续至第一次金星飞越（内部唯一当前候选）

**结论：没有通过全寿命高精度验收。** 当前唯一候选是本目录的 `dynamics_venus1.csv.gz`。它在 2004-08-04 00:00 至 2006-11-23 00:00 UTC 按数值微分方程连续积分 841 天，包含首次地球和金星飞越。不是归档星历采样；没有拼接两个独立起算的弧段；也没有写入公共主轨。父目录的首年文件保留作不可覆盖的冻结回归基线。

| 共同留出区段（采样并非均匀） | 点数 | 旧 CSV，km | 冻结首年后向前传播，km | 跨阶段重估物理参数，km | 后者速度，m/s |
|---|---:|---:|---:|---:|---:|
| 整个已积分区段 |984|50,430,697.31|800,105.25|2,047.15|2.15768|
| 首年 |466|73,279,501.73|120.04|7.31|0.06494|
| 首年末端起的延伸段 |518|616,007.58|1,102,756.90|2,821.51|2.97321|
| 首次金星飞越前一日以前，仅延伸段 |390|697,615.55|6,087.22|53.17|0.01974|
| 首次金星飞越前后 48 小时 |98|12,190.75|108,789.68|280.25|5.46930|
| 首次金星飞越一日之后 |30|474,277.56|4,578,032.34|11,711.76|7.41050|

984 个对照点来自与标定窗口分离的 OD431 *导航重构*，并非独立测轨观测，也不是均匀时间加权。最近金星距离较导航解低 16.840 km，最近点早 0.432 秒。不能用最近点或到达精度取代整段误差，末段最大位置误差约 18,914 km。没有可信的项目全任务验收门槛或符合任务全程高精度的依据。与归档在同一组留出历元比较也不自动等于绝对测轨精度。

**方法。** 使用一个初始状态，DOP853 连续传播日心 J2000 的三维位置、速度、剩余质量；边界连接误差为零。十二个有限时长推力段的耗质量与滑行一并传播，始末质量 1,107.250、984.662 kg。地球和金星近遇使用项目非球形重力，巡航包括第三体与太阳 1PN。当前尚非全姿态辐射模型；从四个短时局部窗约束延伸段有效光压面积，以及十个分离的稀疏历元约束有界力参数。共同估计可间接利用后续历元约束地球交会；这是回算，不是起飞即预知未来。最后一个全局拟合历元是 2006-10-16 12:00 UTC，飞越及其后二十九日未参加拟合。

**实飞约束与限度。** `radio_aux/` 保存 PDS 两份原始 [MDM 命令实绩](https://pds-ppi.igpp.ucla.edu/data/mess-rs-raw/calib/mdm/mess_rs_mdm.csv) 与 [格式字段](https://pds-ppi.igpp.ucla.edu/data/mess-rs-raw/calib/mdm/mess_rs_mdm.xml)。前两行给出 CMD-1/2 的实际首末喷气时刻、EME2000 净速度脉冲与 23.6、24.9 g 推进剂；不是通过调整轨道残差虚构事件。只使用有资料支持的其他事件，不把缺失的秒级推力时间序列称为实测。TCM-11 分量存在箭上/导航差异；部分小机动耗质量由火箭方程估算，详见试验 JSON。每个事件连续施加等效有限推力，不允许状态跳转。相同状态下的逆向参考位置不作输入。飞越后光压、姿态与入射速度几何误差仍需区分；没有证据时不加自由参数。

**未覆盖。** 从发射至 2004-08-04 (包括首日航天器控制) 以及 2006-11-23 后至 2015-04-30 撞击尚未通过连续复现。公开 OD431 归档确实覆盖分离后大部分航程；查询必须选航天器 -236，而不是取整份文件最后一个行星状态。飞越后的出境大误差不能移交给一次重置来伪造 Venus-2、水星飞越、入轨或四年绕飞已完成。后续存在 MESSENGER Radio Science [小力记录](https://pds-ppi.igpp.ucla.edu/data/mess-rs-raw/calib/sff/) 等历史资料，并不代表已建模或验证。父目录 `reference_audit.json` 记录原生覆盖与发射/撞击边界。冻结首年末态直接延伸的失败试验也在 `venus1_trial.json` 的每个 `frozen_prior_stage` 子表保留。

**独立复算（PowerShell，仓库根目录，Python 需安装 SpiceyPy、SciPy 和 NumPy）：**

```powershell
$r=(Get-Location).Path
$m=Join-Path $r 'hpop/outputs/full_mission_candidates/MESSENGER'
$v=Join-Path $m 'venus1'
$c=Join-Path $env:LOCALAPPDATA 'ASTRAEA/reference/MESSENGER_OD431'
python -B "$m/fetch_reference.py" --cache $c
python -B "$v/verify_extension.py" --root $r --cache $c --out $v
$o=Join-Path $env:TEMP 'astraea_messenger_venus1_replay'
$env:ASTRAEA_MSGR_VENUS_LOCKED="$v/venus1_trial.json"
python -B "$v/extend.py" --root $r --cache $c --reuse-fit "$m/summary.json" --out $o
python -B "$v/verify_extension.py" --root $r --cache $c --out $o
Get-FileHash "$o/dynamics_venus1.csv.gz"
```

使用冻结参数仍会重新数值积分全部七个状态，并不读取输出 CSV 生成轨迹。原环境复算 7,190 行字节一致，SHA-256 `63d7029885b332a95127ced9365861bd05f58fa6969fadc740f1c028c3fccb4d`，无需假定跨平台 ODE 最后数位相同。如果重做最终两次参数估计，清空 `$env:ASTRAEA_MSGR_VENUS_LOCKED`，设 `$env:ASTRAEA_MSGR_VENUS_WARM="$v/prefit_seed.json"` 再积分到另一临时目录。该种子只有 15 个力参数，没有位置速度。未记录姿态、缺少的早期发动机遥测与无全程验收门槛不能由重复拟合消除。
