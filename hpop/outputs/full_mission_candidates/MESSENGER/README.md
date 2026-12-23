# MESSENGER：完整动力学模型候选（未通过全任务验收）

**当前唯一候选**已从首年延伸至 2006-11-23 的第一次金星飞越后。见 [841 天连续积分与独立验证](venus1/README.md) 和 [机器可读状态](CANDIDATE_STATUS.json)。项目首选轨迹未变，全寿命验收仍未通过。

本页以下为已冻结的首年回归记录。该阶段文件：`dynamics.csv.gz`，由连续 7 维物理积分生成。**不是**官方星历的采样、插值或逐点回填；**不是**完整的 2004–2015 年任务主轨。现有主轨与以往验证成果未改动。

## 已经做到什么

2004-08-04 00:00 UTC 至 2005-09-02 12:00 UTC，共 394.5 天。按照飞行资料在 5 次 TCM 的实际历元施加有时长、耗质量的等效推力，不模拟已取消的 TCM-4/7/8。第三体、非球形地球引力、太阳相对论和光压都作用在同一条连续轨迹上。推进剂共耗 13.754 kg；初质量为离开运载器时质量的近似代理，不是 8 月 4 日独立实测。

校准限于五次机动两侧的导航速度、三个五天光压标定窗，以及飞越前的十个稀疏导航历元。只调整初速度与三种姿态区段的有效光压系数；动力学积分边界继承上一个节点的全部七个分量。最后一个稀疏拟合点为 2005-07-29 00:00 UTC；飞越与其后整月从未用于拟合。第三方任务归档本身是导航解，不是独立测轨。

| 相同历元的检验 | 留出数 | 新模型位置 RMSE | 新模型速度 RMSE |
|---|---:|---:|---:|
| 全检验窗（飞越附近采样较密） | 466 | 120.04 km | 0.18463 m/s |
| 飞越前一日以前 | 338 | 5.93 km | 0.00244 m/s |
| 飞越前后 48 小时 | 98 | 12.85 km | 0.36818 m/s |
| 飞越一日以后 | 30 | 472.12 km | 0.29436 m/s |

旧模型在同一组 466 点为 73,279,501.73 km、13,108.82 m/s。新模型最近点地心距高出导航解 **0.455 km**，时刻晚 **0.424 s**。整月出境误差仍会增长；不能用最近点的精度替代后续巡航精度。这里约 4,000 天的整任务只有首个约 394.5 天动力学阶段，结论是“不验收”。

## 真实数据如何使用

- KinetX 最终重构核 `OD431 solution 2`，官方释义为实际飞行重构且包含配套行星星历，履历见 [PDS 归档标签](https://naif.jpl.nasa.gov/pub/naif/pds/data/mess-e_v_h-spice-6-v1.0/messsp_1000/data/spk/msgr_040803_150430_150430_od431sc_2.lbl)。使用 SPICE 对 `-236` 本体做覆盖检查，而非读取整个文件的宽泛日期。
- 文件本体 -236 有 241 个原始区段、一个连续覆盖区间：2004-08-03 07:13:35.210 至 2015-04-30 19:26:02.166 UTC。起点早于模型起算，但晚于发射 57 分 38.673 秒。末端比 [NASA 最终撞击重构](https://science.nasa.gov/photojournal/best-determination-of-messengers-impact-location/) 晚一秒；发射上升段、撞击后尾段不能冒充在飞状态。附属行星记录更晚截止，也不能据此延长航天器寿命。
- 约束、训练历元、每次点火燃料、光压拟合值、留出误差与各组中间对照见 `summary.json`。核内既有 1σ 测量权重，ORECON 还附带轨道期形式位置不确定度；两者都不是从发射到撞击的物理模型误差承诺，不能直接宣称“全程 3σ 达标”。
- `dynamics.csv.gz` 的坐标为太阳中心 J2000/ICRF，笛卡尔 km、km/s，绝对时间列为 UTC 和 ET/TDB J2000 秒；单一连续积分解的可变输出采样间隔由阶段决定。不得对该稀疏表作未验证的线性长跨度插值来声称亚公里精度。

## 如何复算

需要 Python 3.11+、NumPy、SciPy、SpiceyPy 及此项目既有力模型模块。下面的 PowerShell 示例在仓库根目录运行。参考核约 653 MiB，只保存在本地缓存，不在这里发布第二份轨迹。用 Python 环境中安装了 SpiceyPy 的解释器。

```powershell
$dir = (Resolve-Path 'hpop/outputs/full_mission_candidates/MESSENGER').Path
$cache = Join-Path $env:LOCALAPPDATA 'ASTRAEA/reference/MESSENGER_OD431'
python -B "$dir/fetch_reference.py" --cache "$cache"
python -B "$dir/audit_reference.py" --cache "$cache" --out "$dir"
python -B "$dir/build.py" --root (Get-Location) --cache "$cache" --out "$dir"
python -B "$dir/verify.py" --root (Get-Location) --cache "$cache" --out "$dir"
```

若只复核已保存的参数而不重新估计十个校准历元，运行 `build.py` 时额外传 `--reuse-fit "$dir/summary.json"`。未完成事项及接续顺序见 `summary.json` 的 `unmodeled_intervals` 和 `next_boundaries`：恢复发射日实际控制历史、使后续多次深空点火和飞越与入轨的质量及状态连接，再完成四年水星轨道到撞击。不能把原短弧或另一条星历接到尾端来宣称全程复现。
