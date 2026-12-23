# MAVEN：单条连续动力学候选的验收结论

**不通过。** 本目录只有一份面向验收的模型输出：[model_candidate.csv](model_candidate.csv)。它从分离以后的同一初值一路向前积分，**不是**空间器 SPK 的采样、前后独立定轨弧的拼接，亦**不是**已发布的任务主数据。正式决定见 [assessment.json](assessment.json)：`full_life_accepted=false`、`accepted_canonical_dataset=null`。未改现有主轨迹和 WebUI。以前的分段回放不能拼成完整产品。

| 边界 | UTC |
|---|---|
| 发射；独立飞行从分离起算 | 2013-11-18 18:28；19:20:45 |
| 已连续积分 | 分离至 2014-11-28 13:30:08，374.7565 天、4,650 个样本 |
| 最后一次可审计的归档重建状态 | 2025-12-06 06:03:50.816792，比模型末点晚 4,025.69 天 |
| 最后通信／正式宣布结束 | 2025-12-06／2026-06-03；定轨核截止不是已知的精确最后通信时间 |

## 阶段验收

下表为三维矢量差范数的 RMSE，不是分量 RMS、误差上界或飞行认证。地球出发与日心巡航的时间重叠，勿累加。前两段对照本地实际空间器 Horizons 矢量（ICRF/J2000、KM-S、地心/日心、TDB），火星段对照 -202 相对火星 499 的同历元几何状态。导航核用于训练或验证，时间留出不代表独立定轨数据源。精确留出范围、缺口和责任边界在 [stages_and_gaps.csv](stages_and_gaps.csv)；各阶段的中位数、最大误差见 [试验原始报告](continuous_operational_trial.json)。

| 验证阶段 | 样本 | 位置 km | 速度 m/s |
|---|---:|---:|---:|
| 地球出发 | 77 | 9.728 | 0.06264 |
| 日心巡航 | 606 | 248.209 | 0.03714 |
| 到达／捕获周 | 168 | 1,582.732 | 391.627 |
| 降周期 | 234 | 22,426.828 | 2,450.386 |
| 调试 | 169 | 25,092.043 | 2,893.566 |
| 早期科学轨道 | 254 | 25,594.762 | 2,927.244 |

- 捕获的近火点椭球高 388.824 km、赤道倾角 74.304°、远火点到远火点周期 35.454 h，落在当次 380±50 km、75±1.5°、35±5 h 的目标盒内。**捕获不等于正确降轨**：11 月 20–28 日半小时输出辨认出 8 次近火点；7 个间隔为 **25.5–26.0 h**，并非科学轨道 4.39–4.61 h；由速度位置计算的瞬时开普勒周期中位 25.91 h。此差异远超过取样分辨率。
- 11/16 连续候选质量 1,104.344 kg，而同日 PDS 四个 ACC 剖面所报空间器质量中位值为 1,132.576 kg，差 −28.232 kg。模型质量自分离 2,454 kg 单调减至 1,102.867 kg；这个账本不是实测推进剂消耗。归档 SFF 的 DMASS 为 0 是格式/产品特性，并非未耗推进剂。
- 任务团队的科学轨道重建位置要求是 **3 km（3σ，排除大气异常增密）**；预测还有 9.5 天轨道要素及针对指定上传/预报条件的近火点时间要求。回放的单次 RMSE、命中捕获设计盒或使用归档 SPK 均不构成统计验收；未发明全任务 RMSE 门槛。这里已在科学轨道周期上直接不合格。

## 如何产生及验证

用同一份分离位置，估计一个分离速度修正（0.14464 m/s，非实测或飞行协方差范围）。用 11 个独立于整点验证序列的早期局部加速度估计一次指数排气（有效 Δv 0.02511 m/s），6 个离散巡航时刻估计反照/面质比合并的有效太阳辐射压比例（0.7794），一个 9 月 17 日离格位置约束释放速度。未调释放速度时地球出发/巡航 RMSE 分别为 32.887 km、0.20873 m/s 和 6,736.101 km、0.83855 m/s。2014 年 9 月 22 日 MOI 前另设单位置约束的敏感性试验：尝试的修正将训练位置差从 27.582 km 增至 901.413 km，因此被拒绝。两个内部原生输出 SHA256 一致，没有制造第二条候选。

地球引力场起算 8 小时、日心 N 体/相对论/太阳光压、历史 TCM1/2 与 50 个可辨认动量卸载有效力；继而在火星 40×40 非球形场、第三体、简化阻力及辐射压下连续使用 MOI、PLM1、9 月 26 日小扰动、PRM1/2、PLM2/3 与 11 月 19 日 OTM 的有限力时间窗。程序只在这些有史料的窗口根据局部定轨估计有效力，不声称有独立逐脉冲遥测。积分状态在每次换心/机动前后连续传递，未重置为后续定轨状态。大气模型和受光面积不是逐日飞行实况；没有偷偷按轨道圈数或逐点补偿相位。

候选导出为同一太阳中心（NAIF 10）J2000 几何状态，单位 km、km/s、kg，有自 J2000 起的 ET/TDB 秒与闰秒核换算的 UTC。火星段导出沿用积分的行星中心平移（位置与速度），**打包时不加载空间器核**。换心历元实查项目缓存平移量与直接行星 SPICE 499/10 相差 0.6444 km、0.000082 m/s，未把它误认为实测推力。分离历元与记录标称时刻有 40 微秒的转换舍入差。输出采样为巡航约 6 小时、火星约 30 分钟，非积分器内部步长；不可用粗相邻行反推机动脉冲。

## 已解决的疑点与尚未跨越的缺口

1. [官方重建覆盖](reference_coverage.json)：审计 47 个实际空间器重建核和标签，共 1 个连续覆盖区间。46 个文件边界、3,245 个有效定轨段边界；同一时刻左右解位置阶跃中位 16.55 m，最大 5.242 km／2.857 m/s，发生在 2025-12-06 00:26:50.817。预测至 2026／2076 的核被排除。导航核覆盖**不意味着**物理模型覆盖；阶跃也不是执行机动的证据。
2. [9/26 真机日志与局部试验](sept26_dynamics_check.json)：两次进入 DeltaVMOI 推力模式与截止标志，SFF 活动相互印证。在已记录窗口内估计有效力，相同离格种子、向前史倒推的 35 个留出点从 415.23 km／199.27 m/s 改至 1.463 km／0.529 m/s。该局部改善没有解决从分离贯穿到后续科学段的几何与相位。
3. [最后轨道独立诊断](terminal_dynamics_check.json)：743,446 条归档重建小力记录，最晚在 2025-12-04 18:06:51.703 UTC。距定轨截止尚有 129,419.113 s。这个间隔本身既不证明有机动，也不证明无异常力。以此处实际定轨初值做局部无重置外推，试取干质量与 2014 年后期报告质量两个敏感性值：最终定轨界面前的 121 个留出点为 0.307–0.502 km／0.187–0.302 m/s；进入最终定轨文件后 24 点为 71.859–72.266 km／45.526–45.797 m/s；末点误差 156.34–156.96 km／69.78–70.09 m/s。改从最终核本身的首状态开始，剩余 23 点仍约 70.94 km／44.78 m/s。**该诊断不属于连续候选**，也不能把偏差唯一归因于推力、姿态、大气或定轨误差。
4. 早期科学段已出现约 26 小时而非 4.5 小时的轨道，故没有将这段失配硬外推或把公开核重采样至 2025 年。尚需以独立证据约束真实捕获后机动方向、质量与推力效率，分阶段纳入指向/迎风面积及由加速度计反演的大气密度，再覆盖低轨深潜、2019 气动制动及轨道维持。末日还需末次可靠工程遥测/姿态、可识别的异常受力或独立无线电测轨约束和定轨不确定度。NASA 报告失联时快速自转及轨道变化，未给出唯一的六自由度力矩/推力历史。保留已证实缺口，不编造缺失样本。

## 复算

在仓库根目录，使用带 NumPy/SciPy/SpiceyPy/PySHTOOLS 的 Python、现有 DE440s/重力场和两个 Horizons 参考缓存。冷缓存取数后首先校验已交付的指纹，而非用新摘要覆盖它们。以下均不发布、提交或变更主轨迹：

```powershell
python -B hpop/scripts/maven_full_nav_fetch.py --fetch
python -B hpop/scripts/maven_full_ops_inputs.py --fetch
python -B hpop/scripts/maven_verify_source_manifest.py
# 首次缺少 GMM2B、ACC 剖面或轨次表时，仅补已声明的输入：
python -B -c "import sys;sys.path.insert(0,'hpop/scripts');import maven_staged_orbits as s;s.inputs(True)"
python -B hpop/scripts/maven_full_nav_audit.py
python -B hpop/scripts/maven_operations_forces.py
python -B hpop/scripts/maven_sept26_dynamics_test.py
python -B hpop/scripts/maven_continuous_lifecycle.py
python -B hpop/scripts/maven_continuous_lifecycle.py --critical
python -B hpop/scripts/maven_terminal_dynamics_check.py
python -B hpop/scripts/maven_full_assess.py
python -B -m unittest discover -s hpop/tests -p "test_maven*.py" -v
```

上述 102 个导航核/标签/辅助及工程文件均已核对 SHA256；模型使用的 DE440s、重力系数、Horizons 和 ACC 也应使用本仓库同版。其他 JSON/CSV 是独立证据和诊断，不是可供挑选拼接的轨迹。

来源：[MAVEN 导航团队／实际机动与要求](https://drewryanjones.com/assets/conf_paper_2016_no1.pdf)、[NASA/NAIF 实际 SPK](https://naif.jpl.nasa.gov/pub/naif/MAVEN/kernels/spk/)、[PDS 运行事件](https://pds-ppi.igpp.ucla.edu/data/maven-anc/data/events/)、[NAIF 重建小力文件](https://naif.jpl.nasa.gov/pub/naif/MAVEN/misc/sff/)、[PDS ACC](https://doi.org/10.17189/1518947)、[NASA：2019 气动制动](https://science.nasa.gov/missions/maven/nasas-maven-uses-red-planets-atmosphere-to-change-orbit/)、[NASA：最后通信与任务结束](https://www.nasa.gov/news-release/nasa-says-farewell-to-maven-mars-mission-hosts-media-call-today/)。

