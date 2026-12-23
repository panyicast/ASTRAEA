"""Historical Odyssey 21-day science prediction test, GMM3-RM1 65x65 vs repo 8x8.
No post-initial spacecraft state is exposed to either propagator. Evaluated in RTN and
by individual Mars-equator crossing time, rather than substituting scalar RMSE for navigation requirements.
"""
import argparse,csv,hashlib,json
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicHermiteSpline
from scipy.optimize import brentq
from build_odyssey_postcapture import ROOT,CACHE,DAY,fm_new,solve,states,hread,export,jwrite,jd_tdb_to_utc_iso,mars_rotation_matrix,alt,met
from odyssey_science_gravity import install
def m_rtn(d,q):
 R=q[:,:3]/np.linalg.norm(q[:,:3],axis=1)[:,None];N=np.cross(q[:,:3],q[:,3:]);N/=np.linalg.norm(N,axis=1)[:,None];T=np.cross(N,R);s={}
 for k,axis in [('radial',R),('downtrack',T),('crosstrack',N)]:
  e=np.einsum('ij,ij->i',d[:,:3],axis);s[k]={'rmse_km':float(np.mean(e*e)**.5),'max_abs_km':float(max(abs(e))),'within_1km':int(np.sum(abs(e)<=1))}
 return s
def evaluate(sp,j,q,stop):
 t=(q[:,0]-j)*DAY;y=states(sp,t)[:,:6];dr=y-q[:,1:];groups={}
 for label,m in [('48h',t<=2*DAY),('day1_7',t<=7*DAY),('day8_21',t>7*DAY),('all',np.ones(len(t),bool))]:
  qq=q[m,1:];d=dr[m];groups[label]={'cartesian':met(d),'rtn':m_rtn(d,qq)}
 # Official 6 s forecast relates to individual equator crossings, not geocentric inertial Z.
 zz=np.array([mars_rotation_matrix(jd)[2]@v[:3] for jd,v in zip(q[:,0],q[:,1:])]);cross=np.where(zz[:-1]*zz[1:]<0)[0]
 ref=CubicHermiteSpline(t,q[:,1:4],q[:,4:7]);delta=[]
 for i in cross:
  def fref(u):return mars_rotation_matrix(j+u/DAY)[2]@ref(u)
  def fnew(u):return mars_rotation_matrix(j+u/DAY)[2]@states(sp,[u])[0][:3]
  tr=brentq(fref,t[i],t[i+1],xtol=1e-6);lo=max(0,tr-1100);hi=min(stop,tr+1100)
  if fnew(lo)*fnew(hi)>0:continue
  tm=brentq(fnew,lo,hi,xtol=1e-6);delta.append([tr,tm-tr])
 d=np.array(delta);groups['equator_crossings']={'ref_count':len(cross),'matched':len(d),'max_abs_s':float(max(abs(d[:,1]))),'rms_s':float(np.mean(d[:,1]**2)**.5),'within_6s':int(np.sum(abs(d[:,1])<=6.)),'within_6s_first_week':int(np.sum((abs(d[:,1])<=6.)&(d[:,0]<=7*DAY))),'first_week_n':int(np.sum(d[:,0]<=7*DAY))}
 return groups
def run(root,cache,out,degree,fetch=False):
 ep,fm=fm_new(root);ginfo=({'degree':8,'source':'repo original 8x8'} if degree==8 else install(fm,cache,degree,fetch));z=hread(cache/'mapping_init.txt')[0];j=z[0];x=np.r_[z[1:],456.];stop=21*DAY
 print('integrating',ginfo,flush=True);s=solve(j,x,stop,[],fm)
 out.mkdir(parents=True,exist_ok=True);p=out/f'MARS_ODYSSEY_science21_d{degree}.csv';export(s,j,p,ep)
 q=hread(cache/'science21_test.txt')
 stats={'name':f'21-day scientific mapping forecast degree {degree}','initial_utc':jd_tdb_to_utc_iso(j),'end_utc':jd_tdb_to_utc_iso(j+21.),'initial_counts':1,'fit_other_states':0,'coverage_of_source':'JPL actual mapping nav product, not future orbit predictions; 4-minute archive cadence; same track family as initial state.','gravity':ginfo,'model_file_sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'reference_sha256':hashlib.sha256((cache/'science21_test.txt').read_bytes()).hexdigest(),'requirements':{'21_day_prediction_max_km_downtrack_cross_radial':[20,10,10],'equator_crossing_s':6,'reconstruction_km_each_axis':1,'historical_source':'https://descanso.jpl.nasa.gov/evolution/AAS_14-255.pdf','not_missionwide':True},'groups':evaluate(s,j,q,stop),'model_notes':'No empirical fitting or state updates. 456 kg is adjacent aerobraking calibration mean, not measured mapping mass. No daily attitude-unloading thruster telemetry included. Actual navigation used MGS75E to degree 65, not modern GMM-3 RM1.'}
 gates=stats['groups']['all']['rtn'];cross=stats['groups']['equator_crossings'];stats['21_day_deterministic_gates']={k:gates[k]['max_abs_km']<=v for k,v in [('downtrack',20),('crosstrack',10),('radial',10)]}|{'crossing_time':cross['within_6s']==cross['ref_count']};jwrite(out/f'MARS_ODYSSEY_science21_d{degree}_summary.json',stats);print(degree,stats['21_day_deterministic_gates'],stats['groups']['all'],cross,flush=True);ep.close()
if __name__=='__main__':
 a=argparse.ArgumentParser(description=__doc__);a.add_argument('--out',type=Path,required=True);a.add_argument('--cache',type=Path,default=CACHE);a.add_argument('--degree',type=int,choices=[8,65],default=65);a.add_argument('--fetch',action='store_true');v=a.parse_args();run(ROOT,v.cache,v.out,v.degree,v.fetch)

