"""Write auditable historical MAVEN segment products without modifying the primary trajectory."""
import csv,datetime as dt,json,re,shutil
from pathlib import Path
import numpy as np
import maven_staged_orbits as s
m=s.m
NAVPAPER="https://drewryanjones.com/assets/conf_paper_2016_no1.pdf"
def dump(path,obj):
    path.write_text(json.dumps(obj,indent=2,ensure_ascii=False,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else (_ for _ in ()).throw(TypeError(type(v).__name__)))+"\n",encoding="utf-8")
def merge_card(folder,var):
    p=folder/"MAVEN.json";o=json.loads(p.read_text(encoding="utf-8")) if p.exists() else {"mission_id":"MAVEN","schema_version":1,"variants":[]}
    assert o["mission_id"]=="MAVEN" and o["schema_version"]==1
    z=[i for i,v in enumerate(o["variants"]) if v["id"]==var["id"]]
    if len(z)>1:raise ValueError("duplicate MAVEN variant id")
    if z:o["variants"][z[0]]=var
    else:o["variants"].append(var)
    tmp=p.with_suffix(".new");dump(tmp,o);tmp.replace(p)
def catalog_peris(lo,hi):
    out=[]
    for line in s.ORBS.read_text().splitlines():
        z=line.split()
        if len(z)!=16 or not z[0].isdigit():continue
        t=s.sec(dt.datetime.strptime(" ".join(z[1:5]),"%Y %b %d %H:%M:%S").isoformat()+"Z")
        if lo<=t<=hi:out.append((int(z[0]),t,float(z[-2])))
    if not out:raise ValueError("no orbit events parsed")
    return out
def calc_events(kind,sol,ev):
    lo,hi=sol["lo"],sol["hi"];ref=catalog_peris(lo,hi);per=[e for e in ev if e["type"]=="peri"]
    comp=[]
    for e in per:
        row=min(ref,key=lambda y:abs(y[1]-e["t"]))
        if abs(row[1]-e["t"])>3600:continue
        comp.append({"orbit":row[0],"nav_utc":m.utc(row[1]),"sim_utc":e["utc"],"time_error_s":e["t"]-row[1],"nav_peri_km":row[2],"sim_peri_km":e["ellipsoid_height_km"],"inclination_deg":e["incl_deg"]})
    nums=[x["orbit"] for x in comp]
    if len(nums)!=len(set(nums)):raise ValueError("ambiguous event matching")
    periods=[]
    for a,b in zip(comp,comp[1:]):
        if b["orbit"]!=a["orbit"]+1:continue
        x,y=s.sec(a["sim_utc"]),s.sec(b["sim_utc"]);u,v=s.sec(a["nav_utc"]),s.sec(b["nav_utc"])
        periods.append({"first_orbit":a["orbit"],"last_orbit":b["orbit"],"start_utc":a["sim_utc"],"sim_h":(y-x)/3600,"nav_h":(v-u)/3600,
                        "stage":sum(z["end"]<x for z in sol["burns"]),"crosses_burn":any(x<z["end"] and y>z["start"] for z in sol["burns"])})
    st={}
    for j in range(1+len(sol["burns"])):
        seq=[a for a in periods if a["stage"]==j and not a["crosses_burn"]]
        if seq:st[str(j)]={"n":len(seq),"sim_median_h":float(np.median([a["sim_h"] for a in seq])),"nav_median_h":float(np.median([a["nav_h"] for a in seq]))}
    aft=[x for x in comp if s.sec(x["sim_utc"])>=sol["anchor"]]
    end={"nav_peri_count":len(ref),"model_peri_count":len(per),"matched_unique_count":len(nums),"unmatched_nav_orbits":[r[0] for r in ref if r[0] not in nums],"first_peri_after_anchor_time_offset_s":aft[0]["time_error_s"],"all_peri_max_abs_timing_s":max(abs(q["time_error_s"]) for q in comp),
         "all_peri_median_abs_timing_s":float(np.median([abs(q["time_error_s"]) for q in comp])),"all_peri_max_abs_height_km":max(abs(q["sim_peri_km"]-q["nav_peri_km"]) for q in comp),"periods_by_stage":st,"periapses":comp,"elapsed_periods":periods}
    if kind==s.SCI:
        incls=[q["inclination_deg"] for q in comp];pv=[q["sim_h"] for q in periods]
        end["science_envelopes"]={"period_h":[4.39,4.61],"incl_deg":[73.125,76.875],"period_range_h":[min(pv),max(pv)],"in_period_envelope":sum(4.39<=q<=4.61 for q in pv),"elapsed_periods":len(pv),"incl_range_deg":[min(incls),max(incls)],"in_incl_envelope":sum(73.125<=q<=76.875 for q in incls),"peri_count":len(incls)}
        by={o["orbit"]:o for o in comp}
        end["OTM272_peri_lowering_km"]={"sim":by[273]["sim_peri_km"]-by[272]["sim_peri_km"],"nav":by[273]["nav_peri_km"]-by[272]["nav_peri_km"]}
    return end
def elements(y):
    r,v=y[:3],y[3:6];orient=s.mars_rotation_matrix(m.D0);r=orient@r;v=orient@v
    n=np.cross([0.,0.,1.],h:=np.cross(r,v));ec=np.cross(v,h)/s.GM_MARS-r/m.norm(r)
    return np.array([1/(2/m.norm(r)-np.dot(v,v)/s.GM_MARS),m.norm(ec),np.degrees(np.arccos(h[2]/m.norm(h))),np.degrees(np.arctan2(n[1],n[0])),np.degrees(np.arctan2(np.dot(np.cross(n,ec),h)/m.norm(h),np.dot(n,ec)))])
def deliver(kind,acc,sol,ev,out,publish):
    out=out/kind;out.mkdir(exist_ok=True,parents=True);ts=sol["ts"];ref=sol["ref"];vals=sol["vals"];mask=sol["hold"];p,v=sol["p"],sol["v"]
    events=calc_events(kind,sol,ev);bm=None;src=sol["metrics"];hold=src["heldout_time_blocks"];strict=src["final_unbroken_coast"]
    ids=np.where(mask)[0];csvname="MAVEN_"+kind.lower()+"_stage.csv"
    if kind==s.PRE:
        old=np.stack([s.baseline(t) for t in ts]);d=old-ref;bp=np.linalg.norm(d[:,:3],axis=1);bv=1000*np.linalg.norm(d[:,3:],axis=1);bm=m.metrics(bp,bv,mask)
    with (out/"hourly.csv").open("w",encoding="utf-8",newline="") as fp:
        w=csv.writer(fp);w.writerow(["jd_tdb","epoch_utc","phase","outside_calibration",*s.KEYS,"position_error_km","velocity_error_ms"])
        for i,t in enumerate(ts):
            w.writerow([m.jd(t),m.utc(t),sol["sim"](t)[1],int(mask[i]),*vals[i],p[i],v[i]])
    eres=np.stack([elements(x)-elements(y) for x,y in zip(vals[mask],ref[mask])]);eres[:,3:]=(eres[:,3:]+180)%360-180
    q={"mission_id":"MAVEN","variant_id":"historical_"+kind.lower()+"_orbit_stage","stage":kind,"status":"navigation_calibrated_partial_replay","frame":"spacecraft -202 relative to Mars center 499, geometric J2000/ICRF, dynamics seconds JD TDB; UTC is separately converted","served_hourly_scope_utc":[m.utc(ts[0]),m.utc(ts[-1])],"integration_scope_utc":[m.utc(sol["lo"]),m.utc(sol["hi"])],"state_anchor_utc":m.utc(sol["anchor"]),"hourly_n":len(ts),
       "scoring":{"heldout_first_last_utc":[m.utc(ts[ids[0]]),m.utc(ts[ids[-1]])],"independent_tracking":False,"withheld_definition":"PRM: all hourly epochs outside burn windows; includes backward propagation before the single pre-PRM1 anchor. SCI: post-Nov18 UTC hourly only; excludes the local OTM burn. Final unbroken coast contains NO later maneuver inputs.","reference":"JPL reconstructed spacecraft SPK (UTC orbit table for event checks)" if kind==s.PRE else "Cached JPL Horizons spacecraft geometric vectors (closely related to training SPK, not independent flight observations)","no_per_sample_state_snap":True},
       "holdout":hold,"metrics":src,"same_epochs_legacy":bm,"worst_heldout_position_utc":m.utc(ts[ids[np.argmax(p[mask])]]),"worst_heldout_velocity_utc":m.utc(ts[ids[np.argmax(v[mask])]]),
       "burns":[s.burn_summary(x) for x in sol["burns"]],"events":events,"min_peri_height_km":min(x["ellipsoid_height_km"] for x in ev if x["type"]=="peri"),"mass_start_end_kg":list(vals[[0,-1],6]),"dry_mass_guard_kg":809.,"polynomial_force_degree":6,
       "tools":"DOP853 rtol 3e-11; 40x40 normalized GMM2B/SHTOOLS, monopole applied once; DE440s perturbations, SRP, Mars drag, 7D variable mass. Project inertia/gravity/SRP convention retained; effective Cd=2.2/area=20m2/Cr=1.3 and Isp=228s model estimates, not telemetry.",
       "sources":{"orbital_requirements_primary":NAVPAPER,"flight_history":"https://descanso.jpl.nasa.gov/evolution/AAS%2021-211.pdf","nav_spk":m.BASE+m.NAMES[-1],"orbit_table":m.BASE+s.ORBS.name,"gravity":s.GMSRC,"pds_accelerometer":s.ACC_DOI,"acc_files":s.ACCSRC},
       "inputs_sha256":{str(f):m.sha(f) for f in [s.GMFILE,s.ORBS,m.CACHE/m.NAMES[-1],*((m.RECON,) if kind==s.PRE else (s.SREF,*(s.ACC/(x+ext) for x in s.ACCF for ext in [".xml",".tab"])))]},
       "absolute_RMSE_acceptance":None,"no_default_trajectory_replacement":True}
    # Record the partial interval following the seed, not only the retrospective full-span aggregates.
    for i in range(len(sol["burns"])+1):
        aa=sol["lo"] if i==0 else sol["burns"][i-1]["end"]+2;bb=sol["hi"] if i==len(sol["burns"]) else sol["burns"][i]["start"]-2
        ix=mask&(ts>=aa)&(ts<=bb)
        if ix.any():q["metrics"]["segment_"+str(i)]=m.metrics(p,v,ix)
    for f in ("lowdegree_trial.json","joined_trial.json","drag_trial.json","unscaled_trial.json"):
        if (out/f).exists():q.setdefault("related_trials",{})[f]=json.loads((out/f).read_text(encoding="utf-8"))["metrics"]["heldout_time_blocks"]
    if kind==s.PRE:
        last=list(csv.DictReader((m.ROOT/"hpop/outputs/maven_arrival_replay/hourly.csv").open(encoding="utf-8")))[-1];oldend=np.array([float(last[x]) for x in s.KEYS])
        delta=vals[0]-oldend;q["discontinuity_if_spliced_to_arrival"]={"position_km":m.norm(delta[:3]),"velocity_ms":m.norm(delta[3:6])*1000,"mass_kg":delta[6]}
        c=f"PRM1 与 PRM2 后未跨点火的相邻近火点中位周期 {events['periods_by_stage']['1']['sim_median_h']:.4f} / {events['periods_by_stage']['2']['sim_median_h']:.4f} h；对应真实历史约 5.45/4.63 h，非绝对容差。"
        ce="Observed stage periods are flight-history benchmarks, not tolerances."
        lim=f"仅降轨段；与到达周首个交界相差 {m.norm(delta[:3]):.2f} km、{m.norm(delta[3:6])*1000:.2f} m/s；不能当作无缝全程。"
    else:
        q["density_external_training"]=acc;q["effective_drag_training"]=sol["drag_calibration"];en=events["science_envelopes"]
        q["operations_comparison"]={"source":NAVPAPER,"science_reconstruction_position_3sigma_km":3.,"within_3km_count":int(np.sum(p[mask]<=3)),"out_of_3km_count":int(np.sum(p[mask]>3)),"note":"Mission reconstruction/conditional 3sigma is not a project RMSE threshold; no certified covariance, density bloom or flight upload flag. First-peri-after-seed errors are proxies, NOT evidence of upload-time success.",
          "prediction_9p5d_budget":{"a_km":50.,"e":.025,"i_deg":.2,"RAAN_deg":.04,"arg_peri_deg":.3},"max_observed_abs_element_differences_in_heldout_order_a_e_i_RAAN_argperi":np.max(np.abs(eres),axis=0).tolist(),"max_contiguous_heldout_after_last_burn_days":float((ts[-1]-sol["burns"][-1]["end"])/m.S),"first_orbit_peri_after_upload_s_requirement":20,"formal_acceptance":False}
        c=f"实测相邻近火点周期 {en['in_period_envelope']}/{en['elapsed_periods']} 落在 4.39–4.61 h，倾角 {en['in_incl_envelope']}/{en['peri_count']} 落在 73.125–76.875°。未证实满足 3 km（3σ）运营重建要求。"
        ce="Science period and inclination envelopes checked. Operational 3-km (3 sigma) position reconstruction is not demonstrated."
        lim="不是旧模型续接；同窗原轨迹不存在。密度受姿态与高度外推影响；11/19 调轨仅为导航核阶跃的等效有限脉冲；安全模式姿态、卸载未逐次重建。"
    dump(out/"summary.json",q)
    met="离格单状态起算；仅按真实已执行机动局部校准；连续 7 维积分，完整留出不重置。"
    var={"id":q["variant_id"],"title_zh":"MAVEN · "+("轨道周期降低 PRM1/PRM2" if kind==s.PRE else "早期科学轨道与 OTM（非运行精度）"),"title_en":"MAVEN · "+("orbit-period reduction" if kind==s.PRE else "early science / observed orbit trim"),"start_utc":m.utc(ts[0]),"end_utc":m.utc(ts[-1]),"method_zh":met,"method_en":"Single off-grid state, local executed burn constraints, uninterrupted 7D propagation.","holdout_n":hold["n"],"pos_rmse_km":hold["position_rmse_km"],"vel_rmse_ms":hold["velocity_rmse_ms"],"baseline_pos_rmse_km":bm["position_rmse_km"] if bm else None,"baseline_vel_rmse_ms":bm["velocity_rmse_ms"] if bm else None,"criteria_zh":c,"criteria_en":ce,"limits_zh":lim,"limits_en":"Historical partial arc, same NAV source family, not independent orbit determination; separate from default trajectory, baseline absent if nonoverlapping.","summary_path":f"hpop/outputs/maven_staged_orbits/{kind}/summary.json","trajectory_url":"data/model_variants/"+csvname}
    if publish:
        folder=m.ROOT/"webui/data/model_variants";folder.mkdir(exist_ok=True,parents=True);shutil.copyfile(out/"hourly.csv",folder/csvname);merge_card(folder,var)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,axs=plt.subplots(2,1,figsize=(8,5),sharex=True,layout="constrained");day=(ts-ts[0])/86400
    for k,(ax,arr,unit) in enumerate(zip(axs,[p,v],["km","m/s"])):
        ax.semilogy(day,np.maximum(arr,1e-7),label="stage model");ax.scatter(day[mask],arr[mask],s=3,label="held-out")
        if kind==s.PRE:ax.semilogy(day,np.maximum([bp,bv][k],1e-7),alpha=.65,label="legacy (same hours)")
        ax.set_ylabel(unit);ax.grid(alpha=.2)
    axs[0].legend();axs[0].set_title("MAVEN "+kind+" | vector residuals, Mars-centered ICRF");axs[-1].set_xlabel("Days since first cached epoch");fig.savefig(out/"comparison.png",dpi=130);plt.close(fig)
    md=f"""# MAVEN · {kind} 历史动力学分段

{m.utc(ts[0])} 至 {m.utc(ts[-1])}。{met} {lim}

- {hold['n']} 个留出整点三维位置/速度 RMSE：{hold['position_rmse_km']:.3f} km / {hold['velocity_rmse_ms']:.3f} m/s；中位 {hold['position_median_km']:.3f} km / {hold['velocity_median_ms']:.3f} m/s；最大 {hold['position_max_km']:.3f} km / {hold['velocity_max_ms']:.3f} m/s。
- 末次机动后整段连续滑行 {strict['n']} 个整点：{strict['position_rmse_km']:.3f} km / {strict['velocity_rmse_ms']:.3f} m/s。
- {c} 匹配 {events['matched_unique_count']}/{events['nav_peri_count']} 个 PDS 近火点，最大时间差 {events['all_peri_max_abs_timing_s']:.2f} s。无绝对 RMSE 合格线，导航来源同源，时间留出不等于独立原始测轨。
- 地图和报告为独立变体，不覆盖原主轨迹。原 CSV、既有 7 日回放均保留。

复算：仓库根目录 `python -B hpop/scripts/maven_staged_orbits.py --stage {kind} --publish-web`；冷缓存加 `--fetch`，需项目 DE440s、原 Horizons 对照文件、上一版到达周 hourly.csv，Python NumPy / SciPy / SpiceyPy / PySHTOOLS / Matplotlib。 `hourly.csv` 每行是真积分状态，`summary.json` 给出留出分组、来源哈希、质量、每轨事件与正式指标限制。

[任务团队导航指标及逐次机动]({NAVPAPER}) · [NASA NAIF 导航核和轨次表]({m.BASE}) · [NASA GMAT 火星引力场]({s.GMSRC}) · [PDS 实测大气剖面]({s.ACC_DOI})。
"""
    (out/"summary.md").write_text(md,encoding="utf-8")

