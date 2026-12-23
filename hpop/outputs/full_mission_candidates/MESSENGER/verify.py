"""Independent product verifier: regenerate the full paired validation set and check burn mass and physical coverage."""
import argparse,csv,gzip,json,hashlib,os
from pathlib import Path
import numpy as np
import spiceypy as sp
D=np.linalg.norm; S=86400.
def score(y,r):
 e=y-r;return np.sqrt(np.mean(np.sum(e[:,:3]**2,axis=1))),1000*np.sqrt(np.mean(np.sum(e[:,3:]**2,axis=1)))
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('--cache',type=Path,required=True);a.add_argument('--out',type=Path,default=Path(__file__).resolve().parent);a.add_argument('--root',type=Path,required=True);q=a.parse_args()
 out=q.out.resolve();root=q.root.resolve();os.chdir(q.cache.resolve())
 data=json.loads((out/'summary.json').read_text('utf8'));src=data['pure_reference_coverage']
 with open(src['kernel'],'rb') as fp:assert hashlib.file_digest(fp,'sha256').hexdigest()==src['sha256']
 assert data['release_status']=='NOT_ACCEPTED_FULL_LIFECYCLE'
 sp.kclear();sp.furnsh('naif0012.tls');sp.furnsh(src['kernel']);w=sp.spkcov(src['kernel'],-236);w0,w1=sp.wnfetd(w,0);assert sp.wncard(w)==1
 assert abs(w1-sp.str2et(data['scope']['impact_utc'])-1.)<1e-5
 with gzip.open(out/'dynamics.csv.gz','rt',encoding='utf8',newline='') as f: arr=list(csv.DictReader(f))
 t=np.array([float(z['et_tdb_s_since_J2000']) for z in arr]);m=np.array([float(z['mass_kg']) for z in arr]);assert np.all(np.diff(t)>0) and np.all(np.diff(m)<1e-8)
 assert np.isclose(m[0]-m[-1],sum(b['propellant_kg'] for b in data['calibration']['burns']),rtol=0.,atol=1.e-8)
 names=[f'{i}_helio_km' for i in 'xyz']+[f'v{i}_helio_kms' for i in 'xyz']; yy=np.array([[float(z[i]) for i in names] for z in arr])
 ti=sp.str2et(data['scope']['modeled_start_utc']);te=sp.str2et(data['scope']['modeled_end_utc']);fly=sp.str2et('2005-08-02T19:13:08')
 epochs=np.unique(np.r_[np.arange(ti+12*3600,te,S),np.arange(fly-S,fly+S,1800),te]);use=np.ones(len(epochs),bool)
 for item in data['calibration']['optical_windows']:
  lo,hi=[sp.str2et(item[x]) for x in ('start_utc','end_utc')];use&=~((epochs>=lo)&(epochs<=hi))
 for b in data['calibration']['burns']:
  lo=b['t']-b['calibration_half_flank_s'];hi=b['t']+b['duration_s']+b['calibration_half_flank_s'];use&=~((epochs>=lo)&(epochs<=hi))
 for epoch in data['calibration']['global_sparse_refinement']['epochs_utc']:use&=abs(epochs-sp.str2et(epoch))>12*3600
 epochs=epochs[use]
 i=np.array([min([abs(t[k]-tt),k] for k in np.unique(np.clip([np.searchsorted(t,tt)-1,np.searchsorted(t,tt)],0,len(t)-1)))[1] for tt in epochs])
 assert np.max(abs(t[i]-epochs))<2e-6
 ref=np.array([sp.spkezr('-236',float(tt),'J2000','NONE','10')[0] for tt in epochs]);pred=yy[i];p,v=score(pred,ref)
 recorded=data['heldout_against_official_navigation']['all']['continuous_refit_nav_burns'];assert recorded['n']==len(i)
 assert abs(recorded['position_rmse_km']-p)<1e-5 and abs(recorded['velocity_rmse_m_s']-v)<1e-5
 with (root/'hpop/outputs/trajectories/MESSENGER_full.csv').open(encoding='utf8') as f:old=list(csv.DictReader(f))
 jt=np.array([float(z['jd_tdb']) for z in old]);oldy=np.array([[float(z[n]) for n in names] for z in old]);oo=np.column_stack([np.interp(2451545+epochs/S,jt,v) for v in oldy.T]);p0,v0=score(oo,ref)
 baseline=data['heldout_against_official_navigation']['all']['legacy_same_epoch'];assert np.allclose([p0,v0],[baseline['position_rmse_km'],baseline['velocity_rmse_m_s']],atol=2e-5,rtol=1e-12)
 assert recorded['position_rmse_km']<baseline['position_rmse_km'] and data['maximum_ODE_join_state_jump']==0.
 print(f'PASS: {len(t)} monotonically ordered finite-mass model states, five measured propellant consumptions, {len(i)} held-out states independently recomputed in native target/center: {p0:.5f} -> {p:.5f} km, {v0:.6f} -> {v:.6f} m/s. Full-mission acceptance: NO.')
