# MAVEN 后续轨段：验收与复算

**只发布降轨窗口和早期科学轨道窗口。它们各自连续，但彼此、与到达周都不是同一条连续全飞行解。** 默认全程 CSV 和已验证的 7 日回放均未替换。WebUI 任务卡有两份新轨迹下载。

| 比较（相同历元） | 数量 | 位置 RMSE（km） | 速度 RMSE（m/s）|
|---|---:|---:|---:|
| 9/25–10/4 TDB 降轨：旧主模型 |235|23976.773|3335.855|
| 同窗独立起算 PRM 模型 |235|160.896|77.292|
| 上一行的子集：两次实际降轨之间 |120|1.533|0.771|
| 上一行主模型的末次 PRM 后完整滑行 |45|32.865|17.657|
| 强制沿用已发布到达周的末七分量，不重置 |235|4885.523|1980.100|
| 11 月科学段：相同独立初值、原 8 阶力模作为对照（并非旧主轨） |192|475.319|253.026|
| 同科学段：40 阶重力和实测大气先验，未估阻力倍率 |192|183.766|98.524|
| 同科学段：40 阶重力、实测大气先验、仅在验证前拟合 1 个有界有效阻力比例 |192|106.114|56.974|
| 同科学段机动后完整滑行 |167|113.773|61.086|
| 不重新拟合，超出原验证范围的全新 62 个历元（11/26–28 UTC）|62|338.972|184.319|

原 CSV 到 10/4 为止，对 11 月**没有**可同比的原始误差，Web 数据为 null。降轨比较的原 CSV 三分量按相同 TDB 时间线性插值，没有外推。坐标均为火星质心几何 ICRF，速度表为三维矢量差而非速率差。

## 机动与正式门槛

- PRM1 / PRM2 拟合历史执行窗口的有效加速度；积分推得 454.94 / 79.17 m/s。新的两段周期 5.4497 / 4.6256 小时，PDS 实测相邻近火点中位 5.4499 / 4.6261 小时。这是达到历史阶段尺度，不是导航精度证书。34 次近火点逐一匹配，但最长定时偏差 376.05 秒；独立解起点与既有 7 日轨末仍差 2339.15 km / 1576.50 m/s。
- 11/19 OTM1 的档案核是速度阶跃。以该阶跃得到 2.993 m/s，用标称 132 N 的等效变质量脉冲积分，约 25.66 秒**不是实际遥测时长**。272→273 轨近火点降低 19.922 km，NAIF 轨表为 19.920 km。
- 科学段 51/51 个周期均落入任务要求的 4.39–4.61 小时、52/52 个近火点倾角均落入 73.125–76.875°；192 个留出整点只有 16 个位置偏差不超过 3 km。无法宣称满足导航团队的 3 km（3σ、剔除大气膨胀）重建要求。
- 单独冻结模型后，自 11/19 01:30 UTC 预测状态无重置向前延长至 11/28 13:30 UTC。228 个整时差点覆盖完整 9.5 天，半长轴、偏心率、倾角、升交点经度、近火点幅角各自最大与导航核差分别 **8.646 km、0.000683、0.00373°、0.01049°、0.10181°**，低于论文在这五项上给的 50 km、0.025、0.20°、0.04°、0.3°数值预算。1.7 天后第一个近火点与轨表相差 −12.90 s（仅代理历元，没有飞行上行时刻）；50 次近火点最差 170.41 s，228 点三维位置均超 3 km。单次回放不等于有飞行误差协方差的运营 3σ 核证。
- NASA 的科学段任务导航采购指标不是 ASTRAEA 全任务 RMSE 门槛。有限时间窗口效果不能延用到主任务多年轨道。

## 42 天连续接入试验：拒绝

从改进 PRM 候选的 10/4 最后七分量原样传到 11/16，无任何重置；补入 10/5 的真实 PLM2、10/23 的真实 PLM3，没有添加取消的 PRM3、PLM4。169 个留出参考历元仍为 **3345.22 km / 1644.06 m/s**，11/16 交界的状态差 5059.03 km / 1537.82 m/s；模型质量 1100.11 kg，相比首日加速度计产品的 1132.58 kg 差约 32.47 kg。两个窗口不能硬拼或称为全程达标。逐点证据在 `COMMISSION/continuity_trial.json`。

## 入轨前段误差的新增线索（未用于拟合）

9/26 10:46:52 UTC 附近的 PDS 六分量在扣除本版自然力后出现集中速度变化，在 8、20、60 秒窗分别为 0.35942、0.35942、0.35951 m/s。它发生在 PRM1 之前和近火点附近，此时轨道相位对很小的速度变化敏感。仅凭归档轨迹不能把它认定为真实点火、轮卸载或定轨拼接；**未**将其添加为可自由调参的推力。这提示继续查该历元实际执行和定轨批次记录，而不是为了降低前段误差虚构机动。证据：PRM/archived_preanchor_feature.json。

## 训练与限制

两段各只有一组离格导航初态；前段额外读取两个局部燃烧窗口的导航六分量获得有效推力，后段参考原始科学小时向量。既没有按验证点替换状态，也没有独立多普勒/测距观测。导航 SPK 与 Horizons 同源；11 月科学弧两份航天器参考在同 241 个整点的最大分歧仅 0.134 km / 0.077 m/s，不能当成两套独立实验。轨次表用于比对，未用于校准轨次/周期。

11 月气动先验仅用 11/16 的 257–260 轨 ACC 外部实测剖面；拟合高度约 178.7–201.8 km，而后续最低高度约 160.4 km，向低空外推有不确定度。4 个早期离格导航位置约束 1 个阻力倍率；其未限最小二乘值 0.21 超出探索范围，最终卡在 0.8（范围 0.8–1.2 不是飞行协方差）。并未把密度或迎风面积伪称为可单独辨识的精确参数。任务方记录 11/19 后进入安全模式、11/21 退出、11/30 才恢复科学运行；真实姿态和卸载历史、热层逐轨变化、载荷与比冲误差没有在本版全部同化。阻力/面积常量不应当作通用修复，单靠调一项贴不住全弧。后续宜加入带时标的 flight CK/姿态帆板几何、推进剂及实际卸载历史、分轨时空密度资料；航天器 SPK 和[公开姿态 CK（例如 11/17–23，23 MB）](https://naif.jpl.nasa.gov/pub/naif/MAVEN/kernels/ck/mvn_sc_rel_141117_141123_v01.bc) 可取得；姿态核单独不提供气动系数、机动遥测或卸载冲量。缺的不是“火星没有参考轨道”。

## 复算

仓库根目录，Python 需 SciPy、NumPy、Matplotlib、SpiceyPy、PySHTOOLS，项目现有 DE440s、原始参考与到达周模型产物：

```powershell
python -B hpop/scripts/maven_staged_orbits.py --fetch --publish-web
python -B hpop/scripts/maven_staged_diagnostics.py PRM joined
python -B hpop/scripts/maven_staged_diagnostics.py SCI lowdegree
python -B hpop/scripts/maven_staged_diagnostics.py SCI drag
python -B hpop/scripts/maven_staged_diagnostics.py SCI unscaled
python -B hpop/scripts/maven_prm_reference_probe.py
python -B hpop/scripts/maven_commissioning_bridge.py
python -B hpop/scripts/maven_science_prediction_check.py
python -B -m unittest discover -s hpop/tests -p 'test_maven*.py' -v
```

已有缓存可去掉 `--fetch`；不加 `--publish-web` 不修改 WebUI。PRM/、SCI/ 的 summary.json/summary.md、hourly.csv、comparison.png 包括真实时间、每点状态、质量、三维残差、逐轨验收、输入 SHA256；SCI/blind_9p5d_check.json 和对应 CSV 另存超窗盲测。WebUI 卡片读取 webui/data/model_variants/MAVEN.json；不覆盖既有到达周变体。

[任务导航团队论文，页 4–5、表 4–5](https://drewryanjones.com/assets/conf_paper_2016_no1.pdf) · [NASA/JPL 飞行史](https://descanso.jpl.nasa.gov/evolution/AAS%2021-211.pdf) · [NASA NAIF 实际轨道核和逐轨事件表](https://naif.jpl.nasa.gov/pub/naif/MAVEN/kernels/spk/) · [NASA PDS 加速度计测量](https://doi.org/10.17189/1518947) · [NASA GMAT GMM2B](https://raw.githubusercontent.com/nasa/GMAT/main/application/data/gravity/mars/GMM2B.cof)。

