"""Refresh the scoped admission decision from frozen physical-model outputs."""
from audit_dynamics import *
def run():
 def get(name):return json.loads((OUT/name).read_text())
 a=get('admission.json');f=get('registered_force_audit.json');d=get('departure_audit.json');s=get('source_coverage.json');weak=get('low_impulse_events.json')
 c=a['same_unseen_epochs']['comparison'];case=f['pass_logs'];bad=[i['orbit'] for i in case if not i['gate_pass']];p=f['holdout'];b=a['two_whole_orbit_no_NAV_force_fit']['statistics'];common=list(c.values());bound=a['next_stage_boundary']
 ps=lambda v:f"{v['pos_rmse_km']:.3f} km / {v['vel_rmse_ms']:.3f} m/s"
 if bad:
  from itertools import groupby
  groups=[list(g) for _,g in groupby(enumerate(bad),lambda kv:kv[1]-kv[0])];bad=', '.join('P'+str(g[0][1])+('–P'+str(g[-1][1]) if len(g)>1 else '') for g in groups)
 h=d['independent_initial_state_sensitivity'];baseline=get('post_walkin_physical_audit.json');v2=get('post_walkin_energy_phase_audit.json')
 gap= ('与单独初始化的转入测绘段在候选终点相比，若强行续接将引入 '+str([round(x,5) for x in bound['unaccepted_reset_km_ms_kg']])+'（km、m/s、kg）。未拼接。' if 'unaccepted_reset_km_ms_kg' in bound else f"距独立转轨段的真实日期仍有 {bound['gap_to_standalone_mapping_transition_s']/DAY:.3f} 天时间缺口；该段本身使用独立六维初值/456 kg 阶段平均值，未拼接。")
 stable=[r['orbit'] for r in case if not r['gate_pass']];maxalt=max(case,key=lambda r:abs(r['height_error_km']));maxt=max(case,key=lambda r:abs(r['time_error_s']));last=f['pass_logs'][-1]['orbit']
 text=f"""# 2001 Mars Odyssey：单一连续动力学候选的全寿命验收

**结论：不升格。 `full_life_accepted=false`。** 本轮唯一整合数据是内部的 `MARS_ODYSSEY_continuous_partial.csv.gz`，从 {a['start_utc']} 到 {a['end_utc']}。起始时刻是有争议的公开分离时间近似值，不是可验证的精密定轨起点；终点不是任务结束。解压后是项目标准 CSV。没有替换公开主轨，也没有把 SPICE、局部试验窗口或其他任务阶段当作积分状态。

## 新完成的事

| 物理闭环 | 结果 |
|---|---|
| 分离日地心自由飞行 | 从原 201 天段首状态反推，再正向 7D 积分；前后接口 {d['roundtrip_seam_km_ms'][0]*1e6:.3f} mm。首个真实 NAV 至当日结束，{d['holdout']['n']} 个新留出时刻，{ps(d['holdout'])}。初始假设 729.7 kg，未当成实际称重。 |
| 不重置的入大气段延长 | 固定既有 11 月 7 日的末状态和质量，积分至 P{last}。{f['periapsis_gates_passed']}/{f['orbit_count']} 个新近火事件同时满足历史 ±1.5 km、±225 s 的事件重放对照；最大高度误差 {abs(maxalt['height_error_km']):.3f} km（P{maxalt['orbit']}），最大时间误差 {abs(maxt['time_error_s']):.2f} s（P{maxt['orbit']}）。这不是声称达到自主预测任务要求。 |
| 真正未用于标定的时刻 | 新长弧 {p['n']} 个错相时刻：{ps(p)}。中位/最大位置 {p['pos_median_km']:.2f}/{p['pos_max_km']:.2f} km，中位/最大速度 {p['vel_median_ms']:.3f}/{p['vel_max_ms']:.3f} m/s。连两圈不标定气动量的预留块：{b['n']} 点，{ps(b)}。不把同一导航源称为独立 DSN 真值。 |
| 完全相同时刻比较 | 三轮都未使用的 {common[0]['n']} 个相同样本、相同中心与时标：固定时标一维校准 {ps(common[0])}；固定时标相位+能量 {ps(common[1])}；最终的物理相位注册 {ps(common[2])}。前两轮在 P{baseline['terminal']['orbit']}、P{v2['terminal']['orbit']} 超出实测气动力适用边界而拒绝。 |
| 质量/接口/地表 | 新气动段质量 {f['mass_kg'][0]:.6f} → {f['mass_kg'][1]:.6f} kg。内部积分步段接口最大跳变（km、m/s、kg）为 {f['max_state_seam_km_ms_kg']}。跨文件接口及严格项目审计、文件散列见 `admission.json`。物理门禁不能替代精度验证。 |

**冻结终止原因**：{f['terminal']}。不满足历史双门限的圈号：{bad or '无'}。{gap}

## 实际力、观测与不确定性

- 原 201 天巡航、捕获段含四次历史 TCM 和 MOI；与后续七次初始走入调轨共用单一状态和推进剂质量。新增积分使用火心高阶（32×32）GMM3、DE440s 摄动、光压及相对论；飞行器质量只因有限时长推进事件而变。实测减速主要沿共转大气相对风反向。拖曳是**被动**比力，不算推进 Δv、不扣燃料。
- 对 316 个后续远火点局部导航资料筛查得到 24 个切向紧凑脉冲；另行使用 60 s 重力扣除积分后复现 {weak['positive_count']} 个，总 {weak['delta_v_total_ms']:.3f} m/s，在 {weak['controls_tested']} 个错时控制窗中没有通过条件的脉冲。前七次加前五个后续事件与 [JPL 11 月 30 日公布的累计 12 次](https://www.jpl.nasa.gov/news/mars-odyssey-mission-status-21/)吻合。签名不是每次点火的阀门遥测，等效时长/比冲仍为模型量。七次早期 + 24 次后续净量约 26.3 m/s，不硬凑文献所述 **33 次、46.6 m/s**；1 月 11 日约 20 m/s 的终止机动不能无证据改归为此前漏项。
- 新方法把逐秒加速度计的实测剖面按模型弹道自然近火对齐，只移动**力的自变量**，不移动时钟或重置状态；每个实际过境最多利用下一次近火前一个归档历元的一项沿轨标量，约束实际阻力大小在声明范围内。每十二圈中有相邻两圈完全不定标该阻力量；近火时刻/高度做事件门检而非拟合。P327 无加速度计，若运行抵达该圈，则单独从包围该事件的 NAV 能量差估计一项耗散功，不能把它标作独立飞行遥测或完全无 NAV 的盲圈。归档读数不是替代动力学的状态来源。各圈缩放值、力剖面偏移与签名编号见 `registered_force_audit.json`。
- 另行实读五圈公开 RATEQUAT/加速度资料，检验标量在末的姿态四元数和火星惯性坐标。P21/P55/P120/P282 的正确候选轴变换与 NAV 非引力残差的中位方向差约 2.7–6.4°；反转变换大于 119°，P336 弱信号对两种力模型都不可靠。没有把未证实的三维机体系力或不分修订版本的小力记录注入发布轨迹。详见 `imu_frame_diagnostic.json`。

## 全寿命缺口（不是“有星历就完成”）

| 阶段 | 已证实 | 不满足的门槛、仍需证据 |
|---|---|---|
| 发射与分离 | [飞行通信史](https://descanso.jpl.nasa.gov/DPSummary/odyssey_telecom.pdf)给出发射；[承包商飞行后通告](https://boeing.mediaroom.com/2001-04-07-Boeing-Delta-II-Paves-the-Way-to-the-Red-Planet)报约 31 min、850 海里，JPL/NASA 的报道亦有约 33 min。 | 第一个 -53 原始轨道参考为 **{d['first_reference_utc']}**，距 31 min 口径约 {d['untracked_before_first_reference_s']/60:.2f} min。按地球赤道半径扣除，模型 31/33 分别约 692/1118 km；两套独立初态的自由飞行动力学都在发射后 **{h['first_NAV_independent_initialization']['minutes_after_launch']:.2f} min** 才到报道的 1574.2 km，不能用改时钟强行对齐。需分离遥测六维及时间/高度基准。分离前无独立自由飞行状态。 |
| 转入科学轨道 | 既有单独 1 月 11 日至 2 月 19 日 7D 模型重放五次有限历史点火；995 个留出时刻约 317.46 km / 280.47 m/s。 | {gap} 历史近火时刻与高度达标也不是三维精度证明。 |
| 科学及延寿 | 65×65 GMM3；102 个季度抽取的独立 3h 短窗约 6.2 m，不是 25 年预测。[JPL 飞行史](https://descanso.jpl.nasa.gov/evolution/AAS_14-255.pdf)记载通常每日一次约 2–5 mm/s 的动量轮卸载，21 天预报沿/横/径 ≤20/10/10 km、赤道通过 ≤6 s；事后重建三轴均 ≤1 km。 | 真实 21 天独立前推已出现 32.91 km/9.72 s（2 月）、21.88 km/6.46 s（3 月）等不达标量。需要同化逐日真实卸载、小力、机动、姿态与系统质量记录，单独保留测距/多普勒作验证，而非每天重置为星历。 |
| 任务终点 | [NASA 运营结束公告](https://science.nasa.gov/blogs/mars/2026/12/08/nasas-2001-mars-odyssey-ceases-operations-perseverance-returns-to-science/)给出 **2026-12-07**；[最终 -53 重建核标签](https://naif.jpl.nasa.gov/pub/naif/M01/kernels/spk/spk_m_od110747-110816_rec_v1.bsp.lbl)列 **21:28:50.817 UTC** 为最后参考边界。 | 不是下令/关机的精确时刻，更不是碰撞；不延长到预测数据。 |

**参考覆盖查验**：`source_coverage.json` 核对 {s['kernel_count']} 份 [NAIF M01 官方轨道资料](https://naif.jpl.nasa.gov/pub/naif/M01/kernels/spk/)；三个原始二进制直接用 CSPICE 检查目标 -53 的覆盖区间，其余为正式标签时间包络。标签外层时间包络无空档，不代表所有内部时刻都由观测重建。[气动段元数据](https://naif.jpl.nasa.gov/pub/naif/M01/kernels/spk/m01_ab_v2.bsp.lbl)明说使用预测填洞且 300 余段边界可能不连续。项目 DE440s 与历史核推荐的 DE405 也不是一个动力学实现。几何参考为 TDB、ICRF/J2000、km/s，源目标 -53、地心 399/火心 499；显示 UTC。火星原核以 4 为中心时用火卫星星历转至 499；项目导出日心坐标仍沿用已有 Mars-system barycenter 近似。

**下一步可取的实际观测，不是没有数据**：[PDS 无线电科学目录](https://pds-geosciences.wustl.edu/missions/odyssey/radioscience.html)、[0096/0097 两卷](https://pds-geosciences.wustl.edu/missions/odyssey/rsvolumes_2005.html)含 ODF/小力产品；[0007 小力目录](https://pds-geosciences.wustl.edu/ody/ody-m-rss-1-raw-v1/odrs_0007/sff/)实际列有 2002-02-19 等科学日期。公开索引和样例标签已核查；本次 Windows 下载端对该站点 TLS 握手失败，未宣称已处理全档，也未采用预测修订、缺失质量或公开索引本身充当遥测。

### 复验（项目根目录，含 NumPy/SciPy、SpiceyPy、Numba 的 Python）

```powershell
$d='hpop/outputs/full_mission_candidates/MARS_ODYSSEY'
python -B "$d/source_coverage.py" --fetch-binaries
python -B "$d/audit_dynamics.py" early
python -B "$d/audit_dynamics.py" screen
python -B "$d/audit_dynamics.py" forward
python -B "$d/audit_dynamics.py" energy_phase
python -B "$d/low_impulse_events.py"
python -B "$d/check_imu_frame.py"
python -B "$d/phase_registered.py"
python -B "$d/verify_candidate.py"
python -B "$d/final_report.py"
python -B "$d/verify_delivery.py"  # 只复验冻结件可单独运行这一行，无须重新积分
```

前置数据：既有两个冻结连续段、原有飞行缓存、项目 DE440s、mar097s、[PDS 实测加速度资料](https://pds.nasa.gov/ds-view/pds/viewProfile.jsp?dsid=ODY-M-ACCEL-2-ACCELDATA-V2.0)及三个原始 NAIF 核 `m01_cruise.bsp`、`m01_ab_v2.bsp`、`spk_m_od110747-110816_rec_v1.bsp`。受限诊断 CSV 不是新增公开轨迹。最终文件的 SHA-256 和各阶段的首末时标均在 `admission.json`。
"""
 (OUT/'README.md').write_text(text,'utf8')
 tail=a.get('actual_last_atmospheric_pass_if_reached')
 if tail:
  z=f"**最后一个实测过境 P336 已接续**：从 P335 的同一七维末态积分，无任何位置/速度/质量重置，未用 NAV 标定末圈气动力；终止于 {tail['end_utc']}，在已知终止气动制动点火之前。P336 高度误差 {tail['height_error_km']:.3f} km，近火时刻误差 {tail['time_error_s']:.2f} s；单独 {tail['heldout']['n']} 个全新留出时刻 {ps(tail['heldout'])}。上表的 P21–P335 多圈统计与本末圈分列。"
  text=text.replace("## 新完成的事",z+"\n\n## 新完成的事").replace("**冻结终止原因**：","**多圈求解器的分段终点**（已将上述 P336 单独正向连续计算）：")
  (OUT/'README.md').write_text(text,'utf8')
if __name__=='__main__':run()
