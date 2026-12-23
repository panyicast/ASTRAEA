"""Write MAVEN-only source-linked evidence and optional static WebUI product."""
from pathlib import Path
import csv
import json
import shutil
import numpy as np

SOURCES={
    "flight_requirements":"https://descanso.jpl.nasa.gov/evolution/AAS%2020-447.pdf",
    "flight_transition":"https://descanso.jpl.nasa.gov/evolution/AAS%2021-211.pdf",
    "mission_status":"https://lasp.colorado.edu/maven/2014/09/23/maven-status-update-sept-22-2014/",
    "post_moi_navigation":"https://lasp.colorado.edu/maven/features-news/events/",
    "kernels":"https://naif.jpl.nasa.gov/pub/naif/MAVEN/kernels/spk/",
}
def products(root,out,obj,publish):
    e=obj["first_post_moi_periapsis"][obj["primary_variant"]]
    orbit_list=root/"hpop/data/flight_ephem/maven/naif_rec/maven_orb_rec_140922_150101_v1.orb"
    from datetime import datetime
    event_line=next(x for x in orbit_list.read_text().splitlines() if x.split() and x.split()[0]=="2")
    f=event_line.split(); event_utc=datetime.strptime(" ".join(f[1:5]),"%Y %b %d %H:%M:%S")
    alt_ref=float(f[-2]);dt=(datetime.fromisoformat(e["utc"].replace("Z",""))-event_utc).total_seconds()
    gates=[
        {"name":"capture_period_h","value":e["apoapsis_to_apoapsis_period_h"],"min":30.,"max":40.,"historical_value":35.02,"interpretation":"elapsed time between successive integrated apoapses; PLM1 close to second apoapsis"},
        {"name":"first_periapsis_height_km","value":e["ellipsoidal_altitude_km"],"min":330.,"max":430.,"historical_value":alt_ref},
        {"name":"inclination_to_mars_equator_deg","value":e["inc_mars_equator_deg"],"min":73.5,"max":76.5,"historical_value":74.2},
    ]
    for g in gates:g["within_historical_envelope"]=bool(g["min"]<=g["value"]<=g["max"])
    obj["sources"]=SOURCES
    obj["flight_event_requirements"]={"source":SOURCES["flight_requirements"],"type":"historical insertion design 3-sigma envelopes, not residual thresholds",
        "checks":gates,"first_post_moi_periapsis_utc_reference":event_utc.isoformat()+"Z","first_peri_time_error_s":dt,
        "ellipsoidal_height_difference_km":e["ellipsoidal_altitude_km"]-alt_ref,
        "moi_delta_v_difference_vs_1230_5_ms":obj["effective_burns"][0]["dv"]-1230.5}
    key="out_of_calibration_epochs";bm=obj["metrics"]["baseline"][key];v=obj["metrics"][obj["primary_variant"]][key]
    obj["validation_partition"]={"total_hours":obj["metrics"]["baseline"]["all"]["n"],"excluded_hours":obj["metrics"]["baseline"]["all"]["n"]-v["n"],
        "held_out":"All original Horizons hourly vector epochs outside the PDS burn calibration windows (entire post-PLM coasting block also scored). Retrospective and same OD lineage, not blind independent tracking."}
    obj["canonical_primary_replaced"]=False
    (out/"summary.json").write_bytes((json.dumps(obj,indent=2,ensure_ascii=False,allow_nan=False)+"\n").encode())
    limits="只覆盖火星到达一周；采用 PDS 导航初值与点火弧拟合，非独立测轨。未拼接旧全程轨迹，也未设置绝对 RMSE 合格线。"
    method="用正式导航核中的一组入轨前状态与两次已执行点火，连续传播 7D 火心状态；保留 8×8 引力、太阳光压、第三体、阻力和变质量。"
    crit=f'相邻远火点实测周期 {e["apoapsis_to_apoapsis_period_h"]:.2f} h、火星赤道倾角 {e["inc_mars_equator_deg"]:.3f}°、首次近火点椭球高 {e["ellipsoidal_altitude_km"]:.2f} km 均在历史入轨包线内。'
    var={"id":"historical_arrival_7d","title_zh":"MAVEN 火星到达周 · 有限推力历史回放","title_en":"MAVEN arrival week · finite-thrust historical replay",
        "start_utc":obj["scope_utc"][0],"end_utc":obj["scope_utc"][1],"method_zh":method,
        "method_en":"Continuous 7D Mars-centered dynamics using one navigated pre-event state and two finite burn histories. No pointwise state resets.",
        "holdout_n":v["n"],"baseline_pos_rmse_km":bm["position_rmse_km"],"pos_rmse_km":v["position_rmse_km"],
        "baseline_vel_rmse_ms":bm["velocity_rmse_ms"],"vel_rmse_ms":v["velocity_rmse_ms"],"criteria_zh":crit,
        "criteria_en":f'Elapsed apoapsis-to-apoapsis period {e["apoapsis_to_apoapsis_period_h"]:.2f} h, inclination {e["inc_mars_equator_deg"]:.3f}° and ellipsoidal periapsis {e["ellipsoidal_altitude_km"]:.2f} km within historical MOI envelopes.',
        "limits_zh":limits,"limits_en":"Arrival week only. Navigation-calibrated, not independent tracking. Not stitched into the full-flight legacy trajectory. No absolute RMSE pass criterion.",
        "summary_path":"hpop/outputs/maven_arrival_replay/summary.json","trajectory_url":"data/model_variants/MAVEN_arrival_week.csv"}
    if publish:
        folder=root/"webui/data/model_variants";folder.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(out/"hourly.csv",folder/"MAVEN_arrival_week.csv")
        # Replace only this generator's own variant; keep other MAVEN stages.
        target=folder/"MAVEN.json"
        manifest=json.loads(target.read_text(encoding="utf-8")) if target.exists() else {"schema_version":1,"mission_id":"MAVEN","variants":[]}
        assert manifest["mission_id"]=="MAVEN" and manifest["schema_version"]==1
        vv=manifest["variants"];loc=next((i for i,old in enumerate(vv) if old["id"]==var["id"]),None)
        if loc is None:vv.append(var)
        else:vv[loc]=var
        target.write_bytes((json.dumps(manifest,indent=2,ensure_ascii=False)+"\n").encode())
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    cr=list(csv.DictReader((out/"hourly.csv").open(encoding="utf-8")));br=list(csv.DictReader((root/"hpop/outputs/quality_rechecks/MAVEN_arrival/per-hour.csv").open(encoding="utf-8")))
    x=(np.array([float(t["jd_tdb"]) for t in cr])-float(cr[0]["jd_tdb"]))*24
    fig,axs=plt.subplots(2,1,figsize=(9,5.2),sharex=True,layout="constrained")
    for ax,old,new,unit in zip(axs,("position_km","velocity_m_s"),("position_error_km","velocity_error_ms"),("km","m/s")):
        ax.semilogy(x,[max(float(t[old]),1e-7) for t in br],label="Legacy full-flight model",color="#9b4728")
        ax.semilogy(x,[max(float(t[new]),1e-7) for t in cr],label="Historical arrival-week replay",color="#007e79")
        ax.set_ylabel(f"Vector error ({unit})");ax.grid(alpha=.3)
        for burn in obj["effective_burns"]:ax.axvspan(burn["start"]/3600,burn["end"]/3600,color="gray",alpha=.3)
    axs[0].legend();axs[0].set_title("MAVEN Mars arrival / residuals vs cached Horizons geometric vectors")
    axs[1].set_xlabel("Hours since 2014-09-18 00:00 TDB; shaded = navigation-calibrated maneuvers")
    fig.savefig(out/"comparison.png",dpi=130);plt.close(fig)
    rows=["| 模型 | 同组留出位置 RMSE（km） | 同组留出速度 RMSE（m/s） |",
          "|---|---:|---:|"]
    for model,stats in obj["metrics"].items():
        c=stats[key];rows.append(f'| {model} | {c["position_rmse_km"]:,.3f} | {c["velocity_rmse_ms"]:,.3f} |')
    md=f"""# MAVEN：火星到达周动力学模型

{method} {limits}

覆盖：{obj['scope_utc'][0]} 至 {obj['scope_utc'][1]}；共 {obj['validation_partition']['total_hours']} 个原始 Horizons 整点，其中 {v['n']} 个未参与点火校准。它们不等同独立原始测距。状态与残差均据火心 ICRF、JD TDB。官方重建 SPK 仅用于一组入轨前初值及两个真实执行窗口内的有效推力拟合；这些推力不是机载遥测。积分期间没有逐点重置状态。coefficient degree 0/3/6 表示分段有效推力拟合阶数，不是位置插值。degree6 为预定模型，degree0/3 为消融。

{chr(10).join(rows)}

{crit} 第一近火点发生时间相对 NAIF 轨次表（{event_utc.isoformat()}Z）偏 {dt:.1f} 秒，椭球高度偏 {e['ellipsoidal_altitude_km']-alt_ref:+.2f} km。MOI 的有效 Δv 为 {obj['effective_burns'][0]['dv']:.2f} m/s；项目方报道约 1230.5 m/s。历史入轨 3σ 包线是周期 30–40 h、火星赤道倾角 73.5–76.5°、近火点高度 330–430 km，不是 RMSE 精度线。模型使用继承质量/比冲估计，不是导航质量历史。残差含峰值，不能说每个样本都达到 RMSE。

仓库根目录运行：
- `python -B hpop/scripts/maven_arrival_replay.py --fetch --publish-web`（首次下载 NASA NAIF 缓存；约 140 MB，后续离线省略 --fetch）。需要项目依赖、SciPy、Matplotlib 与 SpiceyPy。若缺基线逐小时文件，先按 `hpop/outputs/quality_rechecks/MAVEN_arrival/README.md` 生成；本脚本不改原模型。
- `python -B hpop/scripts/maven_replay_extension_trial.py`（只做连续衔接试验，不能把试验结果当作全程重构。）

`hourly.csv` 列出模型六分量、质量、状态、每点误差。 `summary.json` 含三维位置/速度 RMSE、中位/最大值、消融、机动、质量、来源 SHA-256 与验收门槛。 `comparison.png` 是同历元位置和速度残差图； `extension_trial.json` 是更长范围的衔接检查。默认全程模型未替换。

来源：[MAVEN 导航事件门槛]({SOURCES['flight_requirements']}) · [过渡轨道实际机动]({SOURCES['flight_transition']}) · [任务方入轨实绩]({SOURCES['post_moi_navigation']}) · [NASA NAIF 原始导航核及轨次表]({SOURCES['kernels']})。
"""
    md+="""
## 为什么未替换原全程模型

旧主轨范围是 2013-11-18 分离至 2014-10-04。直接拼接会产生首末位置和速度跳变。回放的 9 月最后一周不包含后来的正式 PRM1、PRM2。下列试验不发布为新主轨：
- `maven_replay_extension_trial.py` 从到达前导航初值连续向前与向后积分。向后在 2013-11-18 19:22:32.035 UTC 触发地球参考半径保护，比旧首历元晚 92.036 秒，同刻 PDS 导航核距参考面约 1,949 km；这是反推失配，不是实际发生触地。向后未验证覆盖分离端。向前用 9 月 27 日、10 月 2 日的真实有限变轨后，9 月 25 日至 10 月 4 日 234 个非点火整点仍有位置/速度 RMSE 4,887.89 km / 1,982.90 m/s。
- `python -B hpop/scripts/maven_joint_scope_trial.py` 固定实际导航分离状态、实际 TCM 日期及飞行重建冲量 4.842 / 0.671 m/s，以两处火星到达前导航位置尝试联合估计 TCM 指向。无重置地连续积分至旧主轨终点。地球出发 77 点 31.34 km / 0.200 m/s，日心巡航 607 点 206.05 km / 0.060 m/s，但抵达周 168 点 2,155.49 km / 583.75 m/s；9 月 25 日至 10 月 4 日 234 个非点火留出整点恶化至 23,562.36 km / 2,406.24 m/s，未通过提高后段保真度的目标。\u00a0\u0060joint_trial.json\u0060 保存拟合迭代、参数和误差。所用数值探索范围不是经证实的机动指向不确定度。

- `python -B hpop/scripts/maven_multitarget_scope_trial.py` 为最后一次更严格的联合试验：在 2013-12-10、2014-05-12、2014-09-17 三个离格历元同时校准位置和速度，保持 9/18 至 10/4 全段不参与估计。真实分离状态与 TCM 冲量不放宽；缺乏可独立验证的巡航姿态误差包线，只试验官方点火起止秒数取整在 SPK 中支持的微小方向变化（不是飞行 3σ）。点火后未被火星捕获，9/25–10/4 留出 234 点的位置和速度 RMSE 分别为 1,357,524 km / 2,777 m/s。因此拒绝，未发布为主解。`multitarget_trial.json` 含校准历元、取值范围、迭代与误差。

轨道核可获得，尚未证实的是跨全程同时与分离状态、巡航、入轨几何及后续轨次相容的参数集。需要按独立导航弧段收紧分离/进场六分量、核实执行指向与误差预算，再用未用于估计的后期轨次验证；不宜增大自由度强行贴合。现有结果不能单独归因于某个力项。
"""
    (out/"summary.md").write_bytes(md.encode())

