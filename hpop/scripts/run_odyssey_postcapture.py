"""Run stagewise Odyssey integration, frozen checks, strict audits, and optional local WebUI publish.
Does not touch primary trajectories, shared catalogs, default app.js or any other mission.
"""
import argparse,csv,gzip,hashlib,json,shutil,subprocess,sys
from pathlib import Path
from fetch_odyssey_postcapture import ROOT,CACHE
D=ROOT/'hpop/scripts';PREFIX='MARS_ODYSSEY_'
def read(out,name):return json.loads((out/(PREFIX+name+'.json')).read_text('utf8'))
def jwrite(p,x):p.write_text(json.dumps(x,indent=2,ensure_ascii=False,allow_nan=False)+'\n','utf8')
def run(out,fetch,workers):
 out.mkdir(parents=True,exist_ok=True)
 def call(script,*args):subprocess.run([sys.executable,'-B',str(D/script),*map(str,args)],cwd=ROOT,check=True)
 if fetch:
  call('fetch_odyssey_postcapture.py');call('fetch_odyssey_passes.py')
 from odyssey_science_gravity import install
 from build_odyssey_postcapture import fm_new
 ep,fm=fm_new(ROOT);install(fm,CACHE,65,fetch=fetch);ep.close()
 call('build_odyssey_postcapture.py','--out',out)
 call('odyssey_walkin_frozen.py','--out',out,*(['--fetch'] if fetch else []))
 call('validate_odyssey_postcapture_passes.py','--out',out,'--workers',workers)
 call('odyssey_science_checkpoints.py','--degree',65,'--out',out,'--workers',workers,*(['--fetch'] if fetch else []))
 call('odyssey_mapping_transition.py','--out',out)
 for d in (8,65):call('odyssey_science_21day.py','--out',out,'--degree',d)
 for k in ('feb','mar'):call('odyssey_science_prior.py','--out',out,'--case',k)
def audit(out):
 from build_odyssey_postcapture import digest
 from lunar_hpop.constants import R_MARS,F_MARS
 strict=[]
 auditor=ROOT/'.agents/skills/spacecraft-trajectory-reconstruction/scripts/audit_trajectory.py'
 for k in ('walkin','p120','exit','mapping','transition','science21_feb_prior','science21_mar_prior','science21_d65','science21_d8'):
  p=out/(PREFIX+k+'.csv')
  if not p.exists():continue # Diagnostic unselected full CSV can be regenerated.
  r=subprocess.run([sys.executable,'-B',str(auditor),str(p),'--dry-mass','376.3','--strict'],capture_output=True,text=True,encoding='utf8',errors='replace')
  if r.returncode:raise RuntimeError(r.stdout+'\n'+r.stderr)
  strict.append({'file':p.name,'sha256':digest(p),'strict_audit_pass':True})
 window_checks={}
 for k,i in [('pass_windows','orbit_independent_arc'),('science_checkpoints','independent_arc_start_utc')]:
  with (out/(PREFIX+k+'.csv')).open(encoding='utf8',newline='') as f:rows=list(csv.DictReader(f))
  from collections import defaultdict
  import numpy as np
  groups=defaultdict(list)
  for rr in rows:groups[rr[i]].append(rr)
  vals=[]
  for group,rr in groups.items():
   js=np.array([float(a['jd_tdb']) for a in rr]);xs=np.array([[float(a[c+'_mci_km']) for c in 'xyz'] for a in rr]);vs=np.array([[float(a['v'+c+'_mci_kms']) for c in 'xyz'] for a in rr]);rv=np.linalg.norm(xs,axis=1)
   assert len(rr)==7 and np.all(np.diff(js)>0) and np.isfinite(vs).all() and np.min(rv)>R_MARS*(1-F_MARS)
   if 'conditional_mass_kg' in rr[0]:assert all(float(v['conditional_mass_kg'])==456. for v in rr)
   vals+=list(rv)
  window_checks[k]={'groups':len(groups),'rows':len(rows),'min_mars_radius_km':float(min(vals)),'separate_arcs_no_cross_gap_interpolation':True,'mass_present':'conditional_mass_kg'in rows[0],'sha256':digest(out/(PREFIX+k+'.csv'))}
 expected='640c628de46d63126ee26393e07e2be124b42e413647e0decdb55e2cba49c6c8'
 old=ROOT/'hpop/outputs/refinements/MARS_ODYSSEY/MARS_ODYSSEY_reference_conditioned.csv';assert digest(old)==expected
 main=ROOT/'hpop/outputs/trajectories/MARS_ODYSSEY_full.csv';assert digest(main)=='1b90721656498e17e750b7ed8787b171a9b2ab909d1c791fd899f9dbe96abf32'
 # Check on-disk seam, not just the solver's initial-value expression.
 from build_odyssey_postcapture import mkeys,seedcsv
 with (out/(PREFIX+'walkin.csv')).open(encoding='utf8',newline='') as f:r=next(csv.DictReader(f))
 j,x=seedcsv(old);assert float(r['jd_tdb'])==j and all(float(r[k])==x[n] for n,k in enumerate([*mkeys,'mass_kg']))
 jwrite(out/(PREFIX+'postcapture_checks.json'),{'continuous_csv_strict':strict,'local_windows':window_checks,'verified_prior_csv_sha256':expected,'verified_legacy_sha256':digest(main),'frozen_join_position_velocity_mass_jumps':[0,0,0],'original_primary_replaced':False})
def publish(out,web):
 # Install only separately scoped variants; preserve all original or externally added cards.
 sm='hpop/outputs/refinements/MARS_ODYSSEY/postcapture/'
 vals=[]
 def card(id,f,summary,title,en,method,eng,start,end,n,b,m,criteria,c_en,lim,l_en):
  vals.append({'id':id,'title_zh':title,'title_en':en,'start_utc':start,'end_utc':end,'method_zh':method,'method_en':eng,'holdout_n':n,'baseline_pos_rmse_km':b['pos_rmse_km'],'pos_rmse_km':m['pos_rmse_km'],'baseline_vel_rmse_ms':b['vel_rmse_ms'],'vel_rmse_ms':m['vel_rmse_ms'],'criteria_zh':criteria,'criteria_en':c_en,'limits_zh':lim,'limits_en':l_en,'summary_path':sm+PREFIX+summary+'.json','trajectory_url':'data/model_variants/'+PREFIX+f+'.csv'})
 a=read(out,'walkin_summary');w=read(out,'walkin_frozen')
 card('postcapture_walkin','walkin','walkin_frozen','大气制动进入段：七次调轨（连续）','Aerobraking walk-in: seven maneuvers (continuous)','不重置已冻结捕获段的末状态；据导航和逐秒加速度资料连续推进。卡片前后比较只用旧主轨覆盖的历元。','Continues the frozen capture state and mass. The comparison on this card is limited to epochs actually covered by the old trajectory.',a['start_utc'],a['end_utc'],w['legacy_overlap_new']['n'],w['legacy_overlap_old'],w['legacy_overlap_new'],'第 4–20 圈近火点落在高度 1.5 km、时间 225 s 数值窗口。','Orbits 4–20 fall within historical 1.5 km / 225 s event windows.','属历史平滑，不是现场盲预测。全 12.75 天的独立错相采样另见报告；不是完整 76 天。','Historical smoothing, not operational forecasting; full 12.75-day shifted-grid results are separate. Not all 76 days.')
 p=read(out,'pass_windows_summary');vs=list(p['passes'].values())
 card('postcapture_atmosphere_windows','pass_windows','pass_windows_summary','大气拖曳：326 个独立实测窗口','Atmospheric drag: 326 separate measured windows','每圈独立用过境前 20 分钟的导航状态起算，施加飞行加速度计；对照为同初态不施加拖曳。','One measured acceleration profile and one independent seed 20 min before each periapsis; same initial state without drag as control.',vs[0]['source']['utc_first'],vs[-1]['source']['utc_last'],p['holdout_n'],p['results']['control'],p['results']['model'],'每个窗口积分 50 分钟、留出 7 个验证点。','50-minute windows, seven held-out states per window.','时间范围仅为窗口分布，不能连线；第 1–9、327 圈没有加速度计。456 kg 是阶段平均。','Disjoint windows, not a continuous track. No accelerometry for 1–9 or 327; 456 kg is an archive average.')
 e=read(out,'exit_summary')
 card('postcapture_exit','exit','exit_summary','最后一圈拖曳与离开大气','Last drag pass and atmosphere exit','最后一次实测拖曳与公开持续 244 秒的抬轨；对照为相同状态、无该拖曳及点火。','Final measured drag pass and historical 244-second raise burn; same-state no-drag/no-burn control.',e['start_utc'],e['end_utc'],e['model']['n'],e['control'],e['model'],'抬轨后约 201 × 503 km，历史近火点 201 km。','Post-raise orbit approximately 201 × 503 km, historical periapsis 201 km.','从本段独立初状态起算；不能跨越 11 月至 1 月空档。','Standalone state and mass assumption; the November–January gap is not integrated.')
 sci=read(out,'science_checkpoints_summary');cs=sci['groups']['all'];arc=sci['arcs']
 card('postcapture_mapping_windows','science_checkpoints','science_checkpoints_summary','测绘与扩展任务：102 个独立短弧','Mapping and extended mission: 102 independent short arcs','火星 65×65 高阶重力与多体摄动；与同初态点质量重力比较。各窗口只有一个初状态，无事后改轨。','65x65 Mars harmonics plus third bodies, compared with same-state point-mass gravity. No post-seed corrections.',arc[0]['start_utc'],arc[-1]['end_utc'],sci['holdout_n'],cs['control'],cs['model'],'每个窗口 3 小时，三轴分量与 1 km 历史重建要求数值对照。','Three hours per window; three axes compared with the historical 1 km reconstruction accuracy.', '跨度不是连续覆盖。此 6 维模型不编造多年质量、姿态卸载或推进遥测。','Dates are the distribution, not continuous coverage. Six-dimensional model without fabricated mass or daily attitude unloading.')
 diag=read(out,'science21_feb_prior_summary');old=read(out,'science21_d65_summary');dg=diag['groups']['all']['cartesian']
 card('postcapture_prediction_diagnostic','science21_feb_prior','science21_feb_prior_summary','21 天测绘预测：未达标的诊断模型','21-day mapping forecast: failed historical gates','65×65 同初态预测，增加前 7 天资料估计的单个沿速度方向加速度。','65x65 same-state prediction plus one along-velocity acceleration estimated strictly from seven preceding days.',diag['start_utc'],diag['end_utc'],dg['n'],old['groups']['all']['cartesian'],dg,'21 天预测沿轨/法向/径向上限 20/10/10 km，过赤道 6 s。','21-day forecast limits 20/10/10 km down-/cross-track/radial and 6 s equator timing.','二月仍有两项失败，三月盲测甚至退化。只供诊断，不能代替导航。','Two February conditions fail and a March blind repeat degrades. Diagnostic only, not a navigation solution.')
 web.mkdir(exist_ok=True,parents=True);dst=web/'MARS_ODYSSEY.json';manifest=json.loads(dst.read_text('utf8'));assert manifest['mission_id']=='MARS_ODYSSEY' and manifest['schema_version']==1
 oldids={r['id'] for r in manifest['variants']};assert {'cruise','capture'}<=oldids
 newids={v['id'] for v in vals};manifest['variants']=[v for v in manifest['variants'] if v['id'] not in newids]+vals
 for v in vals:
  n=Path(v['trajectory_url']).name;path=web/n;src=out/n
  if path.exists() and hashlib.sha256(path.read_bytes()).digest()!=hashlib.sha256(src.read_bytes()).digest():raise ValueError(f'Existing different {n}: inspect before replacement')
  if not path.exists():shutil.copyfile(src,path)
 jwrite(dst,manifest);return vals
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',required=True,type=Path);p.add_argument('--fetch',action='store_true');p.add_argument('--workers',default=3,type=int);p.add_argument('--verify-only',action='store_true');p.add_argument('--web',type=Path);a=p.parse_args()
 if not a.verify_only:run(a.out,a.fetch,a.workers)
 audit(a.out)
 if a.web:publish(a.out,a.web)

