"""Export standard CSV, CCSDS OEM, metrics, chart and WebUI card for two continuous local reconstruction arcs.
Usage: see hpop/outputs/refinements/MARS_ODYSSEY/README.md. Run ONLY after both replay scripts.
"""
from pathlib import Path
import argparse,csv,json,hashlib,sys,shutil
import numpy as np
def run(root,out,web=None):
    sys.path.insert(0,str(root/"hpop/src"))
    from lunar_hpop.ephemeris import DE440Ephemeris
    from lunar_hpop.time_frames import jd_tdb_to_utc_iso
    from lunar_hpop.constants import R_MARS
    ep=DE440Ephemeris(root/"hpop/data/ephemeris/de440s.bsp")
    def mars(jd):
        p4,v4=ep._kernel[0,4].compute_and_differentiate(jd); ps,vs=ep._kernel[0,10].compute_and_differentiate(jd)
        return np.r_[p4-ps,(v4-vs)/86400.]
    rc=json.loads((out/"MARS_ODYSSEY_cruise_summary.json").read_text('utf8'));ra=json.loads((out/"MARS_ODYSSEY_capture_summary.json").read_text('utf8'))
    p=out/'MARS_ODYSSEY_reference_conditioned.csv'
    col=['epoch_utc','jd_tdb','phase','mass_kg'] + [k for f in ('eme2000','helio','mci') for k in ([c+'_'+f+'_km' for c in 'xyz']+['v'+c+'_'+f+'_kms' for c in 'xyz'])] + ['r_sun_km','r_earth_km','r_moon_km','r_mars_km']
    minrad=1e12;mindry=1e12;last=None;start=None;max_dm=0.;frame_stats=[];oem=[]
    with p.open('w',encoding='utf8',newline='') as csvf:
        w=csv.writer(csvf);w.writerow(col)
        for section,frame,ctr in [('cruise','helio','SUN'),('capture','mci','MARS')]:
            with (out/f'MARS_ODYSSEY_{section}.csv').open(encoding='utf8',newline='') as ff: rows=list(csv.DictReader(ff))
            frame_stats.append((rows[0]['epoch_utc'],rows[-1]['epoch_utc']))
            oem += ['META_START','OBJECT_NAME = 2001 MARS ODYSSEY','OBJECT_ID = 2001-013A','CENTER_NAME = '+ctr,'REF_FRAME = ICRF','TIME_SYSTEM = UTC','START_TIME = '+rows[0]['epoch_utc'].removesuffix('Z'),'STOP_TIME = '+rows[-1]['epoch_utc'].removesuffix('Z'),'META_STOP','']
            for i,r in enumerate(rows):
                jd=float(r['jd_tdb']);m=float(r['mass_kg']);y=np.array([float(r[c+'_'+frame+'_km']) for c in 'xyz']+[float(r['v'+c+'_'+frame+'_kms']) for c in 'xyz'])
                oem.append(r['epoch_utc'].removesuffix('Z')+' '+' '.join(f'{x:.12f}' for x in y))
                er=np.concatenate(ep.earth_heliocentric_state(jd));mr=mars(jd);lr,_=ep.moon_geocentric_state(jd)
                yh=y if frame=='helio' else y+mr
                ym=yh-mr if frame=='helio' else y;ye=yh-er
                if start is None:start=r['epoch_utc']
                if last is not None:
                    if jd==last[0] and i==0:
                        dp=np.linalg.norm(yh[:3]-last[2][:3]);dv=np.linalg.norm(yh[3:]-last[2][3:]);dm=m-last[1]
                        assert dp<1e-5 and dv<1e-8 and abs(dm)<1e-6,(dp,dv,dm)
                        seam={"position_jump_km":float(dp),"velocity_jump_ms":float(dv*1000),"mass_jump_kg":float(dm)}
                        continue
                    assert jd>last[0],(jd,last[0])
                    max_dm=max(max_dm,m-last[1]);assert m-last[1]<1e-6
                assert np.isfinite(yh).all() and m>376.3
                mindry=min(mindry,m);minrad=min(minrad,np.linalg.norm(ym[:3]));last=(jd,m,yh.copy(),r['epoch_utc'])
                w.writerow([r['epoch_utc'],r['jd_tdb'],r['phase'],f'{m:.8f}',*[f'{x:.9f}' for arr in (ye,yh,ym) for x in arr],*[f'{np.linalg.norm(v):.6f}' for v in (yh[:3],ye[:3],ye[:3]-lr,ym[:3])]])
            oem.append('')
    ep.close()
    op=out/'MARS_ODYSSEY_reference_conditioned.oem'
    from datetime import datetime,timezone
    creation=datetime.now(timezone.utc).isoformat(timespec='seconds').replace('+00:00','Z')
    op.write_text('\n'.join(['CCSDS_OEM_VERS = 2.0','CREATION_DATE = '+creation,'ORIGINATOR = ASTRAEA','COMMENT Reference-conditioned reconstruction; not an operational navigation product.','']+oem)+'\n','utf8')
    oldpath=root/'hpop/outputs/trajectories/MARS_ODYSSEY_full.csv'
    with oldpath.open(encoding='utf8',newline='') as f:rows=list(csv.DictReader(f))
    oj=np.array([float(r['jd_tdb']) for r in rows]);oldlast=np.array([np.interp(last[0],oj,[float(r[c]) for r in rows]) for c in ('x_helio_km','y_helio_km','z_helio_km','vx_helio_kms','vy_helio_kms','vz_helio_kms','mass_kg')])
    d=oldlast[:6]-last[2];old_seam={'position_gap_km':float(np.linalg.norm(d[:3])),'velocity_gap_ms':float(np.linalg.norm(d[3:])*1000),'old_minus_new_mass_kg':float(oldlast[6]-last[1])}
    result={'mission_id':'MARS_ODYSSEY','variant':'reference_conditioned_cruise_initial_capture','start_utc':start,'end_utc':last[3],'arc_ranges':frame_stats,'model_join':seam,'next_legacy_join_not_accepted':old_seam,'max_mass_upstep_kg':max_dm,'min_mass_kg':mindry,'dry_mass_kg':376.3,'min_radius_from_mars_center_km':float(minrad),'uniform_precision_threshold':None,'three_sigma_statistical_certification':False,'full_life_verified':False,'source_sha256':{x.name:hashlib.sha256(x.read_bytes()).hexdigest() for x in (p,oldpath)}}
    (out/'MARS_ODYSSEY_variant_checks.json').write_text(json.dumps(result,indent=2)+'\n','utf8')
    sm='hpop/outputs/refinements/MARS_ODYSSEY/'
    common='data/model_variants/MARS_ODYSSEY_reference_conditioned.csv'
    variants=[]
    for key,title,ten,rng,b,c in [('cruise','日心巡航：四次历史修正','Heliocentric cruise: four historical corrections',frame_stats[0],rc['metrics']['baseline_same_holdouts'],rc['metrics']['model_same_holdouts']),('capture','火星到达：连续入轨重放','Mars arrival: continuous orbit-insertion replay',(jd_tdb_to_utc_iso(2452203.5),frame_stats[1][1]),ra['same_holdout_baseline'],ra['same_holdout_model'])]:
        variants.append({'id':key,'title_zh':title,'title_en':ten,'start_utc':rng[0],'end_utc':rng[1],'method_zh':('稀疏星历定标、四次有限时长机动、五段有界余加速度，校准后连续积分。' if key=='cruise' else '太阳中心转火星中心不重置状态或质量，按历史记录和稀疏星历估计一次有限时长入轨机动。'),'method_en':('Continuous HPOP with four documented finite burns and five bounded empirical coast accelerations.' if key=='cruise' else 'Same spacecraft state and mass at frame change; finite capture burn estimated using historical records and sparse reference states.'),'holdout_n':c['n'],'baseline_pos_rmse_km':b['position_rmse_km'],'pos_rmse_km':c['position_rmse_km'],'baseline_vel_rmse_ms':b['velocity_rmse_ms'],'vel_rmse_ms':c['velocity_rmse_ms'],'criteria_zh':'按未参与该解拟合的同历元比较；没有项目统一 RMSE 通过线。','criteria_en':'Same held-out epochs and frame; no project-wide numerical RMSE pass threshold.','limits_zh':'同一轨道解的留出样本，不是独立跟踪数据。仅覆盖所列时段，不替代完整任务轨迹。','limits_en':'Temporal holdouts of one JPL solution, not independent tracking data. Covers listed dates only; does not replace the full mission.','summary_path':sm+('MARS_ODYSSEY_cruise_summary.json' if key=='cruise' else 'MARS_ODYSSEY_capture_summary.json'),'trajectory_url':common})
    manifest={'schema_version':1,'mission_id':'MARS_ODYSSEY','variants':variants}
    if web:
        web.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,web/'MARS_ODYSSEY_reference_conditioned.csv')
        # Rebuilding just the two original variants must not remove later mission-specific cards.
        existing=web/'MARS_ODYSSEY.json'
        if existing.exists():
            saved=json.loads(existing.read_text('utf8'))
            if saved.get('mission_id')!='MARS_ODYSSEY' or saved.get('schema_version')!=1:
                raise ValueError('Refusing to replace an incompatible Odyssey manifest')
            owned={v['id'] for v in variants}
            manifest['variants']=variants+[v for v in saved['variants'] if v['id'] not in owned]
        (web/'MARS_ODYSSEY.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2)+'\n','utf8')
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(1,2,figsize=(9,3.8))
    for ax,metric,unit in zip(axes,('pos_rmse_km','vel_rmse_ms'),('Position RMSE (km)','Velocity RMSE (m/s)')):
        x=np.arange(2);ax.bar(x-.18,[r['baseline_'+metric] for r in variants],.36,label='Legacy');ax.bar(x+.18,[r[metric] for r in variants],.36,label='Conditioned');ax.set_yscale('log');ax.set_ylabel(unit+' (log scale)');ax.set_xticks(x,['Cruise','Arrival'])
    axes[0].legend();fig.suptitle('Mars Odyssey | same withheld epochs within each arc');fig.tight_layout();fig.savefig(out/'MARS_ODYSSEY_comparison.png',dpi=140);plt.close(fig)
    print(json.dumps(result,indent=2))
if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__);a.add_argument('--root',type=Path,default=Path(__file__).resolve().parents[2]);a.add_argument('--out',type=Path,required=True);a.add_argument('--web',type=Path);x=a.parse_args();run(x.root.resolve(),x.out.resolve(),x.web)



