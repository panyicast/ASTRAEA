"""Verify extended model output from CSV, immutable spacecraft reference, and real paired holdout epochs."""
import argparse,csv,hashlib,gzip,json,os,numpy as np,spiceypy as sp
from pathlib import Path
D=np.linalg.norm
a=argparse.ArgumentParser();a.add_argument('--out',type=Path,default=Path(__file__).resolve().parent);a.add_argument('--cache',type=Path,required=True);a.add_argument('--root',type=Path,required=True);q=a.parse_args()
out=q.out.resolve();root=q.root.resolve();os.chdir(q.cache.resolve());k='msgr_040803_150430_150430_od431sc_2.bsp';sp.furnsh('naif0012.tls');sp.furnsh(k)
z=json.loads((out/'venus1_trial.json').read_text('utf8'));assert z['status']=='UNACCEPTED_END_TO_END_TRIAL' and z['scope']['joint_handoff_jump']==0.
with gzip.open(out/'dynamics_venus1.csv.gz','rt',encoding='utf8') as f:a=list(csv.DictReader(f))
j=np.array([float(x['et_tdb_s_since_J2000']) for x in a]);assert np.all(np.diff(j)>0)
cols=[f'{i}_helio_km' for i in 'xyz']+[f'v{i}_helio_kms' for i in 'xyz']
states=np.array([[float(x[k]) for k in cols] for x in a]);mass=np.array([float(x['mass_kg']) for x in a])
assert np.max(np.diff(mass))<1e-8 and np.all(np.isfinite(states))
assert abs(mass[-1]-(z['scope']['initial_mass_kg']-13.754-sum(b['mass_drop_kg'] for b in z['stage2_events'])))<2e-7
ev=np.array([sp.str2et(t) for t in z['test_epochs_utc']]);ii=np.clip(j.searchsorted(ev),1,len(j)-1);ii=np.where(abs(ev-j[ii])<abs(ev-j[ii-1]),ii,ii-1);assert np.max(abs(j[ii]-ev))<2.e-6
ref=sp.spkezr('-236',ev,'J2000','NONE','10')[0];diff=states[ii]-ref
with (root/'hpop/outputs/trajectories/MESSENGER_full.csv').open(encoding='utf8') as f:old=list(csv.DictReader(f))
oldj=np.array([float(x['jd_tdb']) for x in old]);oldx=np.array([[float(row[k]) for k in cols] for row in old]); od=np.column_stack([np.interp(2451545+ev/86400.,oldj,c) for c in oldx.T])-ref
assert z['full_life_accepted'] is False and z['published_primary'] is False
assert hashlib.sha256(Path(k).read_bytes()).hexdigest()=='2f0b08f3d45ec21f11ccc2286d538d714367c04710bdf391d5c48909d5f22125'
assert all(not np.any((ev>=sp.str2et(lo)) & (ev<=sp.str2et(hi))) for lo,hi in z['excluded_utc_intervals'])
eh=sp.str2et('2005-08-02T19:13:08');vh=sp.str2et('2006-10-24T08:34:00');hand=sp.str2et(z['scope']['handoff_utc'])
masks={'entire':ev>0,'stage1_all':ev<=hand,'stage1_pre_Earth':ev<eh-86400-1e-6,'stage1_Earth_48h':abs(ev-eh)<=86400+1e-6,'stage1_Earth_outbound':(ev>eh+86400+1e-6)&(ev<=hand),'stage2_all':ev>hand,'stage2_pre_Venus':(ev>hand)&(ev<vh-86400-1e-6),'stage2_Venus_48h':abs(ev-vh)<=86400+1e-6,'stage2_post_Venus':ev>vh+86400+1e-6}
for group,mask in masks.items():
 for name,data in [('joint_refit',diff),('old_csv',od)]:
  x=data[mask]
  r=(np.sqrt(np.mean(np.sum(x[:,:3]**2,axis=1))),1000*np.sqrt(np.mean(np.sum(x[:,3:]**2,axis=1))))
  want=z['holdout'][group][name];assert want['n']==len(x) and np.allclose(r,[want['position_rmse_km'],want['velocity_rmse_m_s']],atol=1e-4,rtol=1e-11)
# No heliocentric handoff reset: check actual serialized record against independently reconstructed join.
t=sp.str2et(z['scope']['handoff_utc']);ix=np.argmin(abs(j-t));assert abs(j[ix]-t)<2.e-6
assert np.max(abs(np.r_[states[ix],mass[ix]]-np.array(z['scope']['joint_integrated_terminal_of_first_stage'])))<2.e-7
print(f"PASS: {len(a)} finite ODE samples; {len(ev)} heldout epochs; both independently verified same-epoch scores; mass and stage handoff continuous.")
