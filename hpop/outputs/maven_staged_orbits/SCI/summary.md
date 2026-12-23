# MAVEN · SCI 历史动力学分段

2014-11-15T23:58:52.817Z 至 2014-11-25T23:58:52.817Z。离格单状态起算；仅按真实已执行机动局部校准；连续 7 维积分，完整留出不重置。 不是旧模型续接；同窗原轨迹不存在。密度受姿态与高度外推影响；11/19 调轨仅为导航核阶跃的等效有限脉冲；安全模式姿态、卸载未逐次重建。

- 192 个留出整点三维位置/速度 RMSE：106.114 km / 56.974 m/s；中位 53.753 km / 19.162 m/s；最大 360.270 km / 285.497 m/s。
- 末次机动后整段连续滑行 167 个整点：113.773 km / 61.086 m/s。
- 实测相邻近火点周期 51/51 落在 4.39–4.61 h，倾角 52/52 落在 73.125–76.875°。未证实满足 3 km（3σ）运营重建要求。 匹配 52/52 个 PDS 近火点，最大时间差 90.95 s。无绝对 RMSE 合格线，导航来源同源，时间留出不等于独立原始测轨。
- 地图和报告为独立变体，不覆盖原主轨迹。原 CSV、既有 7 日回放均保留。

复算：仓库根目录 `python -B hpop/scripts/maven_staged_orbits.py --stage SCI --publish-web`；冷缓存加 `--fetch`，需项目 DE440s、原 Horizons 对照文件、上一版到达周 hourly.csv，Python NumPy / SciPy / SpiceyPy / PySHTOOLS / Matplotlib。 `hourly.csv` 每行是真积分状态，`summary.json` 给出留出分组、来源哈希、质量、每轨事件与正式指标限制。

[任务团队导航指标及逐次机动](https://drewryanjones.com/assets/conf_paper_2016_no1.pdf) · [NASA NAIF 导航核和轨次表](https://naif.jpl.nasa.gov/pub/naif/MAVEN/kernels/spk/) · [NASA GMAT 火星引力场](https://raw.githubusercontent.com/nasa/GMAT/main/application/data/gravity/mars/GMM2B.cof) · [PDS 实测大气剖面](https://doi.org/10.17189/1518947)。
