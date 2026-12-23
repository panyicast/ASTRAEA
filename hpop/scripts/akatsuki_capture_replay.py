"""AKATSUKI / JAXA historical VOI-R1 capture replay, never a replacement for the full mission.
Run from the repository root: hpop/.venv/Scripts/python -B hpop/scripts/akatsuki_capture_replay.py
No network. --out overrides the report folder; --web overrides the variant folder.
"""
from __future__ import annotations
import argparse, csv, hashlib, io, json, math, re, sys
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares, minimize_scalar

P=argparse.ArgumentParser(description=__doc__)
P.add_argument('--root',type=Path,default=Path.cwd())
P.add_argument('--out',type=Path); P.add_argument('--web',type=Path)
P.add_argument('--kernel',type=Path,help='Complete vco_2015_v01.bsp in place of the default cache')
P.add_argument('--check-only',action='store_true',help='recompute without publishing any file')
args=P.parse_args()
ROOT=args.root.resolve(); H=ROOT/'hpop'
sys.path.insert(0,str(H/'src'))
from lunar_hpop.constants import G0_KM_S2, R_VENUS, SECONDS_PER_DAY as DAY
from lunar_hpop.ephemeris import DE440Ephemeris
from lunar_hpop.forces import HPOPForceModel, ForceModelConfig, SpacecraftConfig
from lunar_hpop.gravity import SphericalHarmonicsGravity
from lunar_hpop.time_frames import utc_to_jd_tdb,jd_tdb_to_utc_iso
from lunar_hpop.venus_missions import venus_orbital_elements

REF=H/'data/flight_ephem/akatsuki/horizons_aka_voir1_30m.txt'
BASE=H/'outputs/trajectories/AKATSUKI_full.csv'
LEG=H/'outputs/akatsuki_summary.json'
DE=H/'data/ephemeris/de440s.bsp'
KERNEL=args.kernel or REF.parent/'vco_2015_v01.bsp'
GR=H/'data/gravity'
VAL=H/'outputs/akatsuki_validation.json'
OUT=args.out or H/'outputs/akatsuki_capture_replay'
WEB=args.web or ROOT/'webui/data/model_variants'
G0=G0_KM_S2*1000
ON='2015-12-06T23:51:29Z'
OFF='2015-12-07T00:11:57Z'
jdon=utc_to_jd_tdb(ON); jdoff=utc_to_jd_tdb(OFF)
# Mission-team paper gives exactly 1228 s onboard elapsed time, not Earth receive time.
DUR=1228.; assert abs((jdoff-jdon)*DAY-DUR)<.001
SOURCES={
    'flight_team':'https://doi.org/10.1186/s40623-016-0457-6',
    'JAXA_198_ms_design_not_measurement':'https://www.isas.jaxa.jp/feature/special_issues/akatsuki/01.html',
    'JAXA_postfit_orbit_approx':'https://global.jaxa.jp/press/2015/12/20151209_akatsuki.html',
    'NAIF_archive_navigation_lineage':'https://naif.jpl.nasa.gov/pub/naif/pds/pds4/vco/vco_spice/document/spiceds_v002.html',
    'SPK_download':'https://naif.jpl.nasa.gov/pub/naif/pds/pds4/vco/vco_spice/spice_kernels/spk/vco_2015_v01.bsp',
    'ORBNUM_v09':'https://naif.jpl.nasa.gov/pub/naif/pds/pds4/vco/vco_spice/miscellaneous/orbnum/vco_v09.orb',
    'JAXA_archive':'https://darts.isas.jaxa.jp/missions/akatsuki/spice_en.html',
    'reference_header':'https://ssd.jpl.nasa.gov/horizons/manual.html',
}
def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
def norm(x):return np.linalg.norm(x,axis=-1)
def meta(h,k):return re.search('^'+k+r'\s*:\s*(.+)$',h,re.M).group(1).strip()
def reference():
    h,rows=REF.read_text(encoding='utf8').split('$$SOE',1)
    assert 'Planet-C (spacecraft) (-5)' in meta(h,'Target body name') and 'planet-c_merged' in meta(h,'Target body name')
    assert 'Venus (299)' in meta(h,'Center body name') and meta(h,'Center-site name')=='BODY CENTER'
    assert meta(h,'Reference frame')=='ICRF' and meta(h,'Output units')=='KM-S' and 'GEOMETRIC' in meta(h,'Output type') and 'JDTDB' in h
    data=list(csv.reader(io.StringIO(rows.split('$$EOE')[0].strip())))
    jd=np.array([float(r[0]) for r in data]); rv=np.array([[float(x) for x in r[2:8]] for r in data])
    assert len(jd)==193 and np.max(abs(np.diff(jd)*DAY-1800))<.001
    return jd,rv
def score(pred,ref):
    dp=norm(pred[:,:3]-ref[:,:3]); dv=norm(pred[:,3:6]-ref[:,3:])*1000
    def met(a):return [float(np.sqrt(np.mean(a*a))),float(np.median(a)),float(max(a))]
    return dict(zip(('n','position_rmse_median_max_km','velocity_rmse_median_max_ms'),(len(dp),met(dp),met(dv))))
def run():
    jd, ref=reference(); t=(jd-jdon)*DAY
    legacy=json.loads(LEG.read_text(encoding='utf8'))
    man=next(m for m in legacy['maneuvers'] if m['name'].startswith('VOI-R1 ('))
    m0,isp,g0=man['mass_before_kg'],man['isp_s'],G0
    assert m0>legacy['dry_mass_kg'] and isp>0
    rows=list(csv.DictReader(BASE.open(encoding='utf8')))
    basejd=np.array([float(r['jd_tdb']) for r in rows])
    cols=('x_target_km','y_target_km','z_target_km','vx_target_kms','vy_target_kms','vz_target_kms')
    bv=np.array([[float(r[k]) for k in cols] for r in rows])
    assert np.all(np.diff(basejd)>=0) and basejd[0]<=jd[0]<jd[-1]<=basejd[-1]
    base=np.array([np.interp(jd,basejd,col) for col in bv.T]).T
    base_all=score(base,ref)
    old=next(a for a in json.loads(VAL.read_text(encoding='utf8'))['arcs'] if a['file']==REF.name)
    assert abs(base_all['position_rmse_median_max_km'][0]-old['pos_rmse_km'])<.001
    assert abs(base_all['velocity_rmse_median_max_ms'][0]-old['vel_rmse_ms'])<.001
    ep=DE440Ephemeris(DE); ep.preload_helio_window(jd[0]-.25,utc_to_jd_tdb('2015-12-21T00:00:00Z'),dt_days=.05)
    grav=SphericalHarmonicsGravity.from_json
    sc=SpacecraftConfig(mass_kg=m0,dry_mass_kg=legacy['dry_mass_kg'],area_m2=8.,cr=1.35,cd=2.2,tcm_isp_s=isp)
    fm=HPOPForceModel(ep,grav(GR/'earth_gravity.json'),grav(GR/'moon_gravity.json'),sc,
        ForceModelConfig(central_body='venus',venus_degree=6,use_venus_harmonics=True,use_venus_drag=True,
        use_srp=True,use_relativity=True,adaptive_harmonics=True),venus_gravity=grav(GR/'venus_gravity.json'))
    def phase(a,b,x,F=None,rtol=1e-11):
        F=np.zeros(3) if F is None else F; dm=-norm(F)/(isp*g0)
        def rhs(u,y):
            acc=fm.acceleration(jdon+u/DAY,y[:3],y[3:6],y[6])
            return np.r_[y[3:6],acc+F/(1000*y[6]),dm]
        sol=solve_ivp(rhs,(a,b),x,method='DOP853',rtol=rtol,atol=rtol*1e-2,dense_output=True,
                      max_step=120 if norm(F) else 4500)
        if not sol.success:raise RuntimeError(sol.message)
        return sol.sol
    # Pre-declared one initial state, three fit epochs across the first two post-burn hours.
    # Primary holdout is the contiguous future block after all calibration. No holdout read by optimizer.
    anchor=47; train=np.array([49,50,52]); future=np.arange(53,len(jd)); back=np.arange(anchor)
    assert t[anchor]<0<t[48]<DUR<t[49]
    state=np.r_[ref[anchor],m0]
    approach=phase(t[anchor],0.,state)
    start=approach(0.); center=phase(0.,DUR/2,start)(DUR/2)
    u0=-center[3:6]/norm(center[3:6])
    # Translational effective force conditional on m0 and Isp, not rated thrust of the four engines.
    F0=u0*(m0*(-math.expm1(-198/(g0*isp)))*g0*isp/DUR)
    def forward(F,end,rtol=1e-11):
        burn=phase(0.,DUR,start,F,rtol); tail=phase(DUR,end,burn(DUR),None,rtol)
        return burn,tail
    def res(F):
        _,tail=forward(F,t[train[-1]]); delta=tail(t[train]).T[:,:6]-ref[train]
        # Scale velocity to displacement over one 30-minute sampling interval (not OD covariance).
        delta[:,3:]*=1800.
        return delta.ravel()
    fit=least_squares(res,F0,xtol=1e-9,ftol=1e-9,gtol=1e-8,
        jac='3-point',diff_step=1e-5,max_nfev=35)
    if not fit.success:raise RuntimeError(fit.message)
    F=fit.x; assert 0<norm(F)<92
    burn,tail=forward(F,t[-1]); nominal,ncoast=forward(F0,t[-1])
    past=phase(t[anchor],t[0],state)
    def assemble(b,c):
        out=np.empty((len(t),7))
        for i,e in enumerate(t):
            fn=past if i<=anchor else approach if e<0 else b if e<=DUR else c
            out[i]=fn(e)
        return out
    y=assemble(burn,tail); alternative=assemble(nominal,ncoast)
    assert np.all(np.isfinite(y)) and np.all(np.diff(y[:,6])<1e-7)
    assert y[:,6].min()>sc.dry_mass_kg
    # Check independent propagation tolerance and exact 7D join continuity (no reference resets).
    fineburn,finecoast=forward(F,t[-1],rtol=1e-12); fine=assemble(fineburn,finecoast)
    change=score(y,fine[:,:6]); assert change['position_rmse_median_max_km'][2]<.15
    joins=max(norm(approach(0.)-burn(0.)),norm(burn(DUR)-tail(DUR)),norm(approach(t[anchor])-past(t[anchor])))
    assert joins<1e-7
    nominal_scores=score(alternative[train],ref[train]); fitted_scores=score(y[train],ref[train])
    bp=score(base[future],ref[future]); cp=score(y[future],ref[future])
    # Pre-registered physics checks: bound Venus orbit after the burn, mass above spacecraft dry mass,
    # no below-surface trajectory, directional impulse < four nominal 23-N-class thrusters combined.
    nearest=minimize_scalar(lambda s:norm(burn(s)[:3]),bounds=(0.,DUR),method='bounded')
    mcut=burn(DUR)[6]; dv=isp*g0*math.log(m0/mcut)
    pars=venus_orbital_elements(tail(t[49])[:3],tail(t[49])[3:6])
    refpars=venus_orbital_elements(ref[49,:3],ref[49,3:])
    assert pars['e']<1 and nearest.fun>R_VENUS and math.isclose(mcut,m0-DUR*norm(F)/(isp*g0),abs_tol=1e-7)
    # Official overlapping source solutions: inspect both before and after their archival priority switch.
    sys.path.insert(0,str(H/'data/flight_ephem/venus_express'))
    from spk_reader import SimpleSPKReader
    digest=sha(KERNEL)
    if digest!='ab066eb07e927ab9059c2d71e2669fa3c19db9b5768262eb1cf09e16a9b9b933':raise ValueError('Incorrect/incomplete vco_2015_v01.bsp')
    with SimpleSPKReader(KERNEL) as spk:
        segments=[sg for sg in spk.segments_info() if sg['target']==-5 and sg['start_jd']<jd[55] and sg['end_jd']>jd[51]]
        s299=next(sg for sg in segments if sg['center']==299); s10=next(sg for sg in segments if sg['center']==10)
        assert s299['frame']==s10['frame']==1 and s299['type']==s10['type']==13
        def query(j,center=None):
            r,v,c=spk.state_at_jd(float(j),-5,center)
            if c==10:
                rp,vp=ep.venus_heliocentric_state(float(j)); r,v=r-rp,v-vp
            elif c!=299:raise ValueError(c)
            return np.r_[r,v]
        check_j=utc_to_jd_tdb('2015-12-07T02:05:00Z')
        assert s299['start_jd']<check_j<s10['end_jd']
        old_branch=query(check_j,10); new_branch=query(check_j,299)
        nav_compare=np.array([query(q) for q in jd])
        # Independent model, separate initial condition; no fictitious kick at the source boundary.
        # Inputs/force law are now frozen. Primary verification begins *after* the original four-day
        # sample set; no sample there was used to diagnose the source boundary or to tune this coast.
        # Stop well before the next documented R1/R2 periapsis/trim on Dec 20 14:11 UTC.
        endj=utc_to_jd_tdb('2015-12-20T12:00:00Z')
        coastj=np.r_[check_j, jd[53]+np.arange(int(np.ceil((endj-jd[53])*48)))/48,endj]; coastt=(coastj-jdon)*DAY
        crv=np.vstack([query(q,299) for q in coastj])
        cm=phase(coastt[0],coastt[-1],np.r_[new_branch,mcut])
        cmfine=phase(coastt[0],coastt[-1],np.r_[new_branch,mcut],rtol=1e-12)
        cy=cm(coastt).T; assert np.max(norm((cy-cmfine(coastt).T)[:,:3]))<.15
        cb=np.vstack([np.interp(coastj,basejd,col) for col in bv.T]).T
        # Prevent float roundoff at four-day boundary from misclassifying a sample.
        locked=(coastj>jd[-1]+1/86400)&(coastj<endj-1/86400)
        forward_new=score(cy[locked],crv[locked]);forward_base=score(cb[locked],crv[locked])
        # Out-of-fit orbital-event check, NAIF ORBNUM v09 first apoapsis. No tuning against this time.
        apo=minimize_scalar(lambda z:-norm(cm(z)[:3]),bounds=(6*DAY,8*DAY),method='bounded')
        apo_utc='2015-12-13T19:09:19Z'
        official_peri='2015-12-07T00:01:31Z'
        handoff={'comparison_utc':jd_tdb_to_utc_iso(check_j),'sha256_vco_2015_v01':digest,'segments':segments,
            'priority_switch_utc':jd_tdb_to_utc_iso(s299['start_jd']),'older_segment_end_utc':jd_tdb_to_utc_iso(s10['end_jd']),
            'same_epoch_difference_ICRF':[float(x) for x in old_branch-new_branch],
            'same_epoch_disagreement_position_km':float(norm(old_branch[:3]-new_branch[:3])),
            'same_epoch_disagreement_velocity_ms':float(norm(old_branch[3:]-new_branch[3:])*1000),
            'older_solution_osculating':venus_orbital_elements(old_branch[:3],old_branch[3:]),
            'newer_solution_osculating':venus_orbital_elements(new_branch[:3],new_branch[3:]),
            'pre_switch_PDS_vs_Horizons':score(nav_compare[:53],ref[:53]),'post_switch_PDS_vs_Horizons':score(nav_compare[53:],ref[53:]),
            'sources_note':'Native PDS Type 13 target -5 in J2000, center 10 and 299, both evaluated at the SAME epoch. Older Sun-centered states translated by project DE440s Venus; archived flight ephemeris used DE430. PDS and Horizons share navigation ancestry, not independent tracking.'}
        coast_report={'initial_state_source':'PDS Venus-centered segment, one anchor only; no state/thrust fit or reset.',
            'anchor_utc':jd_tdb_to_utc_iso(check_j),'last_utc':jd_tdb_to_utc_iso(endj),
            'headline':'Frozen-model extrapolation past the end of the original 4-day dataset; only uniformly spaced 30-minute PDS samples. Terminal 12:00 UTC output is not included in this metric.',
            'future_holdout_start':jd_tdb_to_utc_iso(coastj[locked][0]),'future_holdout_legacy':forward_base,'future_holdout_model':forward_new,
            'all_forward_excluding_anchor_model':score(cy[1:],crv[1:]),'all_forward_excluding_anchor_legacy':score(cb[1:],crv[1:]),
            'apoapsis_model_utc':jd_tdb_to_utc_iso(jdon+apo.x/DAY),'apoapsis_ORBNUM_utc':apo_utc,
            'apoapsis_time_delta_s':float((jdon-utc_to_jd_tdb(apo_utc))*DAY+apo.x),
            'apoapsis_model_altitude_km':float(-apo.fun-R_VENUS),'mass_kg_constant':float(mcut),
            'note':'Post-handoff recovery variant, not stitched to the capture replay; ORBNUM is navigation-derived, not an independent measurement.'}
        capture_peri_check={'orbnum_utc':official_peri,'orbnum_altitude_km':540.83,
            'time_delta_s':float((jdon-utc_to_jd_tdb(official_peri))*DAY+nearest.x),
            'altitude_delta_km':float(nearest.fun-R_VENUS-540.83)}
    print(json.dumps({'handoff_pos_km':handoff['same_epoch_disagreement_position_km'],'handoff_vel_ms':handoff['same_epoch_disagreement_velocity_ms'],
          'after':coast_report,'capture_peri':capture_peri_check},indent=2))

    report=dict(mission_id='AKATSUKI',variant='historical_voir1',sources=SOURCES,physical_source_handoff=handoff,detached_first_orbit_coast=coast_report,archive_periapsis_check=capture_peri_check,
        reference={'target':'Planet-C (spacecraft) (-5), planet-c_merged','center':'Venus (299), body center',
            'frame_units':'ICRF geometric km and km/s','time':'JDTDB; UTC rendered using repository time_frames',
            'cadence_s':1800,'n':len(t),'type':'Navigation solution; not independent tracking or raw Doppler.',
            'spk':'The incomplete .part and the 2010 SPK are not used. A full verified 2015 PDS4 copy (SHA256 recorded) is used to cross-check the navigation handoff and propagate/score a separate first-orbit coast; shared navigation ancestry.',
            'utc_range':[jd_tdb_to_utc_iso(jd[0]),jd_tdb_to_utc_iso(jd[-1])]},
        inputs_sha256={str(p.relative_to(ROOT).as_posix()):sha(p) for p in (REF,BASE,LEG,VAL,DE,GR/'venus_gravity.json')},
        baseline_model_evidence={'published_ignition_utc':ON,'published_cutoff_utc':OFF,'published_duration_s':DUR,
            'legacy_ignition_utc':man['ignition_utc'],'legacy_cutoff_utc':man['cutoff_utc'],
            'legacy_burn_duration_s':man['burn_duration_s'],
            'legacy_ignition_early_s':(jdon-utc_to_jd_tdb(man['ignition_utc']))*DAY,
            'legacy_full_193':base_all},
        dynamics='DOP853, Venus ICRF central, MGNP180U 6x6 with adaptive fade, DE440s third bodies (Sun, Mercury, Earth, Moon, Mars, Jupiter, Saturn), conical shadow SRP, 1PN, repository Venus drag below 250 km. No state reset.',
        assumptions={'mass_before_kg':m0,'isp_s':isp,
            'mass_and_isp':'From archived legacy reconstruction; no measured mass or tank-pressure/thrust telemetry. Thrust and modeled propellant depend on this scale; trajectory chiefly constrains acceleration.',
            'cr':1.35,'area_m2':8.,'cd':2.2,'srp':'legacy engineering estimates; no fitted coast acceleration',
            'force_law':'single constant inertial effective thrust vector during the two published event boundaries',
            'planet_ephemeris':'DE440s for forces; actual mission navigation used DE430 at the time. No reference state synthesized from DE440s.'},
        calibration={'anchor_index':anchor,'anchor_utc':jd_tdb_to_utc_iso(jd[anchor]),
            'post_burn_fit_indices':train.tolist(),'post_burn_fit_utc':[jd_tdb_to_utc_iso(jd[i]) for i in train],
            'excluded_interleaved_indices':[48,51],'headline_holdout':'strictly forward, index 53 to 192 inclusive; no intermediate state resets or fitted coast terms',
            'objective':'3D position residuals plus 1800 seconds times 3D velocity residuals at the 3 post-burn epochs only.',
            'nominal_198_ms_midpoint_retrograde_train':nominal_scores,'constant_inertial_calibrated_train':fitted_scores,
            'effective_thrust_icrf_N':F.tolist(),'effective_thrust_norm_N':float(norm(F)),
            'direction_offset_from_midpoint_retrograde_deg':math.degrees(math.acos(np.clip(np.dot(F/norm(F),u0),-1,1))),
            'burn_dv_integral_ms':dv,'jaxa_dv_design_ms':198,'model_mass_change_kg':m0-mcut,
            'gravity_loss':'Not separately identifiable as flight telemetry; finite gravity integrated throughout; no impulsive substitute.'},
        forward_holdout={'utc_range':[jd_tdb_to_utc_iso(jd[future[0]]),jd_tdb_to_utc_iso(jd[-1])],
            'legacy':bp,'nominal_constant_direction_198_ms':score(alternative[future],ref[future]),'new':cp},
        separate_backward_holdout={'indices':'0..46 backward from anchor; not part of future metric','legacy':score(base[back],ref[back]),'new':score(y[back],ref[back])},
        other_diagnostics={'inside_burn_single_epoch':score(y[[48]],ref[[48]]),'withheld_interleaved_single_epoch':score(y[[51]],ref[[51]]),
            'all_193_includes_calibration':score(y,ref),'postburn_osculating_evaluation_utc':jd_tdb_to_utc_iso(jd[49]),
            'postburn_osculating_model':pars,'postburn_osculating_reference':refpars,'model_periapsis_altitude_km':float(nearest.fun-R_VENUS),
            'model_periapsis_utc':jd_tdb_to_utc_iso(jdon+nearest.x/DAY),'max_join_vector_difference':float(joins),
            'tighter_integration_tolerance_delta':change},
        decision='Localized navigation-conditioned capture replay only. No absolute RMSE pass threshold supplied, no independent tracking validation, no claim on five-year rescue arc, later trim/science, or launch-to-orbit continuity.')
    print(json.dumps({'baseline':bp,'new':cp,'dv':dv,'force':float(norm(F)),'peri':nearest.fun-R_VENUS,
       'nominal_forward':score(alternative[future],ref[future]),'training':fitted_scores,'elements':pars},indent=2))
    if not args.check_only:
        OUT.mkdir(exist_ok=True,parents=True); WEB.mkdir(exist_ok=True,parents=True)
        dump=lambda val:json.dumps(val,indent=2,ensure_ascii=False,allow_nan=False)+'\n'
        (OUT/'summary.json').write_text(dump(report),encoding='utf8')
        p=cp['position_rmse_median_max_km'][0];v=cp['velocity_rmse_median_max_ms'][0]
        p0=bp['position_rmse_median_max_km'][0];v0=bp['velocity_rmse_median_max_ms'][0]
        variant=dict(id='historical_voir1_capture',title_zh='破晓号 · 2015年金星入轨四日重放',title_en='Akatsuki · four-day Venus orbit insertion replay',
            start_utc=report['reference']['utc_range'][0],end_utc=report['reference']['utc_range'][1],
            method_zh='按任务组公布的点火至关机时间连续传播金心 7D 状态；用点火前一个状态和关机后三个历元估计平均推力矢量，不重置轨道。',
            method_en='Continuous Venus-centered 7D propagation; published onboard burn boundaries, one approach state and three early post-burn navigation epochs for effective thrust. No resets.',
            holdout_n=len(future),baseline_pos_rmse_km=p0,pos_rmse_km=p,baseline_vel_rmse_ms=v0,vel_rmse_ms=v,
            criteria_zh=f'主指标仅用最后一次校准后的 {len(future)} 个连续留出点。物理约束：有限推力持续 1228 s、保持束缚轨道、不穿体。',
            criteria_en=f'Headline metrics: {len(future)} strictly future navigation epochs; 1,228 s finite burn, bound exit, no surface crossing.',
            limits_zh='仅入轨四日；02:00 UTC 源导航解切换后仍有数千公里偏差，无虚构机动拼接。参考来自同一导航解，不等于独立测轨；推力和耗质依赖旧模型质量与比冲。未拼接五年巡航、后续调轨或全程模型；无绝对精度门槛。',
            limits_en='Four-day replay only; multi-thousand-km residual beyond the 02:00 UTC source handoff. No fictitious correction or independent tracking. Thrust/mass depend on legacy scale. No full-mission stitching or absolute RMSE acceptance criterion.',
            summary_path='hpop/outputs/akatsuki_capture_replay/summary.json',trajectory_url='data/model_variants/AKATSUKI_voir1_capture.csv')
        variant2=dict(id='first_orbit_after_navigation_handoff',title_zh='破晓号 · 星历交界后的金星首圈滑行',title_en='Akatsuki · first-orbit coast after navigation handoff',
            start_utc=coast_report['anchor_utc'],end_utc=coast_report['last_utc'],
            method_zh='从正式归档金心导航解取一个初值，用 6×6 金星引力、多体、光压等连续传播至首次近金点调轨前。不拟合修正力，不重置状态。',
            method_en='One PDS Venus-centered navigation state, continuously propagated to before first periapsis trim with 6×6 gravity, N-body and SRP; no coast corrections.',
            holdout_n=forward_new['n'],baseline_pos_rmse_km=forward_base['position_rmse_median_max_km'][0],pos_rmse_km=forward_new['position_rmse_median_max_km'][0],
            baseline_vel_rmse_ms=forward_base['velocity_rmse_median_max_ms'][0],vel_rmse_ms=forward_new['velocity_rmse_median_max_ms'][0],
            criteria_zh='主指标仅统计原四日参考窗以后的外推检验点。另用官方轨道事件表核对首个远金点时间。',
            criteria_en='Headline holdout is strictly beyond the original four-day capture dataset; first apoapsis time also checked against mission ORBNUM.',
            limits_zh='与入轨重放分开，从新导航解初始化；同源导航星历，非独立测轨。止于 12 月 20 日调轨之前，不代表全程达标。',
            limits_en='Separate post-handoff initialization, shared OD lineage, not independent tracking. Ends before Dec 20 trim; not full-mission acceptance.',
            summary_path='hpop/outputs/akatsuki_capture_replay/summary.json',trajectory_url='data/model_variants/AKATSUKI_first_orbit_coast.csv')
        (WEB/'AKATSUKI.json').write_text(dump({'schema_version':1,'mission_id':'AKATSUKI','variants':[variant,variant2]}),encoding='utf8')
        with (WEB/'AKATSUKI_first_orbit_coast.csv').open('w',newline='',encoding='utf8') as f:
            w=csv.writer(f);w.writerow('jd_tdb epoch_utc phase outside_calibration split x_vci_km y_vci_km z_vci_km vx_vci_kms vy_vci_kms vz_vci_kms mass_kg position_error_km velocity_error_ms'.split())
            for i,(q,e,a) in enumerate(zip(coastj,cy,crv)):
                w.writerow([q,jd_tdb_to_utc_iso(q),'first_capture_coast',int(i!=0),'future_holdout' if locked[i] else 'terminal_check' if i==len(coastj)-1 else 'short_window_check' if i else 'anchor',*e,norm(e[:3]-a[:3]),1000*norm(e[3:6]-a[3:])])
        dp=norm(y[:,:3]-ref[:,:3]);dvel=norm(y[:,3:6]-ref[:,3:])*1000
        with (WEB/'AKATSUKI_voir1_capture.csv').open('w',newline='',encoding='utf8') as f:
            w=csv.writer(f);w.writerow('jd_tdb epoch_utc phase outside_calibration split x_vci_km y_vci_km z_vci_km vx_vci_kms vy_vci_kms vz_vci_kms mass_kg position_error_km velocity_error_ms'.split())
            for i,ti in enumerate(t):
                split=('future_holdout' if i in future else 'backward_holdout' if i in back else 'anchor' if i==anchor else 'fit' if i in train else 'interleaved_check')
                w.writerow([jd[i],jd_tdb_to_utc_iso(jd[i]),'approach' if ti<0 else 'voi_r1' if ti<=DUR else 'capture_coast',int(split not in ('anchor','fit')),split,*y[i],dp[i],dvel[i]])
        (OUT/'summary.md').write_text(
            f'# Akatsuki / VOI-R1 finite-thrust capture replay\n\nOnboard burn: {ON} to {OFF} (1,228 s). The stored legacy burn starts {report["baseline_model_evidence"]["legacy_ignition_early_s"]/3600:.3f} h early. '
            f'Using one pre-burn anchor and three early post-burn navigation rows for calibration, {len(future)} consecutive future points are held out. On identical times, position RMSE: {p0:.2f} → {p:.2f} km; speed-vector RMSE: {v0:.3f} → {v:.3f} m/s. '
            f'The 193-point full-arc historical metric is not the holdout baseline. Nominal as well as calibrated and tighter-integrator trials and the separate backward check are in summary.json.\n\n'
            'This is a continuous *local* planet-centered replay, not a free five-year prediction or independent tracking validation. Absolute mass, effective force, and propellant are conditional model estimates; only the burn timing and thruster class are externally confirmed. No absolute residual threshold or deployment. '
            'Separate first orbit: the verified full NASA PDS 2015 kernel has overlapping heliocentric and Venus-centered solutions with a measurable discontinuity at the 02:00 UTC priority change. No phantom correction or state stitch is used. For a second, explicitly detached propagation from one Venus-centered state, see detached_first_orbit_coast in summary.json. No fitting against its future holdout. The legacy CSV and catalog are unchanged.\n\n'
            +f"\nFirst-orbit coast: {forward_new['n']} regular half-hour holdout samples beyond the original dataset; {forward_base['position_rmse_median_max_km'][0]:.2f} → {forward_new['position_rmse_median_max_km'][0]:.2f} km, {forward_base['velocity_rmse_median_max_ms'][0]:.3f} → {forward_new['velocity_rmse_median_max_ms'][0]:.3f} m/s. First apoapsis differs from the archived orbit table by {coast_report['apoapsis_time_delta_s']:.1f} s. At 02:05 UTC the overlapping navigation products differ by {handoff['same_epoch_disagreement_position_km']:.2f} km / {handoff['same_epoch_disagreement_velocity_ms']:.3f} m/s after origin conversion.\n\n"
            +'\n'.join('- '+k+': '+u for k,u in SOURCES.items())+'\n',encoding='utf8')
        import matplotlib
        matplotlib.use('Agg'); import matplotlib.pyplot as plt
        fig,axs=plt.subplots(2,1,sharex=True,figsize=(8,5.8))
        hrs=t/3600
        for ax,old_err,new_err,label in zip(axs,(norm(base[:,:3]-ref[:,:3]),1000*norm(base[:,3:]-ref[:,3:])),(dp,dvel),('Position error (km)','Velocity error (m/s)')):
            ax.semilogy(hrs,np.maximum(old_err,1.e-6),label='Stored legacy');ax.semilogy(hrs,np.maximum(new_err,1.e-6),label='Finite-thrust local replay')
            ax.axvspan(0,DUR/3600,color='gray',alpha=.25);ax.axvline(hrs[future[0]],color='k',ls=':',label='Forward holdout begins')
            ax.set_ylabel(label);ax.grid(alpha=.2)
        axs[0].legend(fontsize=8);axs[1].set_xlabel('Hours from actual onboard ignition');fig.tight_layout()
        fig.savefig(OUT/'residuals.png',dpi=150);plt.close(fig)
        fig,axs=plt.subplots(2,1,sharex=True,figsize=(8,5.8))
        for ax,lo,hi,unit in zip(axs,(0,3),(3,6),('km','m/s')):
            k=1 if lo==0 else 1000
            for arr,lab in [(cb,'Stored legacy'),(cy,'Single-anchor coast')]:
                ax.semilogy(coastj[1:]-check_j,np.maximum(norm(arr[1:,lo:hi]-crv[1:,lo:hi])*k,1.e-8),label=lab)
            ax.set_ylabel('Position error (km)' if lo==0 else 'Velocity error (m/s)');ax.grid(alpha=.2)
            ax.axvline(coastj[locked][0]-check_j,ls=':',color='k',label='Beyond original 4-day data')
        axs[0].legend(fontsize=8);axs[1].set_xlabel('Days from first post-handoff state');fig.tight_layout()
        fig.savefig(OUT/'first_orbit_residuals.png',dpi=150);plt.close(fig)
    ep.close()
if __name__=='__main__':run()

