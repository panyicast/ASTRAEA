# MAVEN · PRM 历史动力学分段

2014-09-24T23:58:52.817Z 至 2014-10-04T17:58:52.817Z。离格单状态起算；仅按真实已执行机动局部校准；连续 7 维积分，完整留出不重置。 仅降轨段；与到达周首个交界相差 2339.15 km、1576.50 m/s；不能当作无缝全程。

- 235 个留出整点三维位置/速度 RMSE：160.896 km / 77.292 m/s；中位 1.409 km / 0.405 m/s；最大 1735.872 km / 1163.850 m/s。
- 末次机动后整段连续滑行 45 个整点：32.865 km / 17.657 m/s。
- PRM1 与 PRM2 后未跨点火的相邻近火点中位周期 5.4497 / 4.6256 h；对应真实历史约 5.45/4.63 h，非绝对容差。 匹配 34/34 个 PDS 近火点，最大时间差 376.05 s。无绝对 RMSE 合格线，导航来源同源，时间留出不等于独立原始测轨。
- 地图和报告为独立变体，不覆盖原主轨迹。原 CSV、既有 7 日回放均保留。

复算：仓库根目录 `python -B hpop/scripts/maven_staged_orbits.py --stage PRM --publish-web`；冷缓存加 `--fetch`，需项目 DE440s、原 Horizons 对照文件、上一版到达周 hourly.csv，Python NumPy / SciPy / SpiceyPy / PySHTOOLS / Matplotlib。 `hourly.csv` 每行是真积分状态，`summary.json` 给出留出分组、来源哈希、质量、每轨事件与正式指标限制。

[任务团队导航指标及逐次机动](https://drewryanjones.com/assets/conf_paper_2016_no1.pdf) · [NASA NAIF 导航核和轨次表](https://naif.jpl.nasa.gov/pub/naif/MAVEN/kernels/spk/) · [NASA GMAT 火星引力场](https://raw.githubusercontent.com/nasa/GMAT/main/application/data/gravity/mars/GMM2B.cof) · [PDS 实测大气剖面](https://doi.org/10.17189/1518947)。
