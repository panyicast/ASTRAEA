"""ExoMars TGO ONLY. Single forward integration through the historic MOI and waiting orbits.
This is research diagnostic output, not a full-mission trajectory. No state resets or sampling of the spacecraft
kernel as dynamics. --root ASTRAEA, --inputs frozen reference and spacecraft body axis; --out separate test tree.
"""
from pathlib import Path
import argparse,csv,hashlib,json,sys,subprocess
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares
from jplephem.spk import SPK
HERE=Path(__file__).resolve().parent;repo=HERE.parents[4];hp=repo/'hpop';si=HERE.parent/'inputs'
sys.path[:0]=[str(hp/"src"),str(hp/"scripts")];from exomars_tgo_capture_coast import read_ref,load_gravity,score,read_legacy
from lunar_hpop.gravity import SphericalHarmonicsGravity
from lunar_hpop.time_frames import utc_to_jd_tdb as jutc,jd_tdb_to_utc_iso as utc,mars_rotation_matrix as rot
from lunar_hpop.constants import AU_KM,GM_SUN,GM_EARTH,GM_MOON,GM_JUPITER,GM_VENUS,R_EARTH,R_MOON,R_MARS,R_SUN
DAY=86400.;n=np.linalg.norm
rf=si/"moi_ref_60s.txt";wf=si/"waiting_ref_3h.txt";axis=si/"moi_fd_axes_5s.csv";jm,y=read_ref(rf);jw,yw=read_ref(wf)
base=jm[0];end=(jw[-1]-base)*DAY+65*DAY;t=np.round((jm-base)*DAY,3);tw=np.round((jw-base)*DAY,3)
assert len(t)==601 and np.all(np.diff(t)==60) and np.all(tw>t[-1])
shared=hp/"data/flight_ephem/maven/naif_rec";gfile=shared/"GMM2B.cof";gt=load_gravity(gfile,SphericalHarmonicsGravity);de=hp/"data/ephemeris/de440s.bsp";mars=shared/"mar097s.bsp"
v=np.loadtxt(axis,delimiter=",",skiprows=1);ty=v[:,0]-(base-2451545.)*DAY;assert np.allclose(np.diff(ty),5,atol=1e-5) and len(ty)==1741
att=CubicSpline(ty,v[:,1:].reshape(-1,3,3),axis=0,extrapolate=False)
mu=np.array([GM_SUN,GM_EARTH,GM_MOON,GM_VENUS,GM_JUPITER,0.0007087,0.00009615])[:,None]
de440=SPK.open(str(de));mk=SPK.open(str(mars))
nodes=np.arange(-14400,end+18000,7200.);jd=base+nodes/DAY
def sg(k,i,j,jd):pos,vel=k[i,j].compute_and_differentiate(jd);return np.c_[pos[:3].T,vel[:3].T/DAY]
def msstate(jd):return sg(de440,0,4,jd)+sg(mk,4,499,jd)
marsb=msstate(jd);earthb=sg(de440,0,3,jd)+sg(de440,3,399,jd);moonb=sg(de440,0,3,jd)+sg(de440,3,301,jd);sunb=sg(de440,0,10,jd)
ext=[sunb,earthb,moonb,sg(de440,0,2,jd),sg(de440,0,5,jd)]
ep=CubicSpline(nodes,np.stack([a[:,:3]-marsb[:,:3] for a in ext],axis=1),axis=0)
fine=np.arange(-14400,end+15000,240.);jf=base+fine/DAY;off=mk[4,499].compute(jf)[:3];mo=CubicSpline(fine,np.stack([(mk[4,i].compute(jf)[:3]-off).T for i in (401,402)],axis=1),axis=0)
def illumination(r,s):
 rn=n(r);sd=n(s);ang=np.arccos(np.clip(r@s/rn/sd,-1,1));a=np.arcsin(R_SUN/sd);b=np.arcsin(min(1,R_MARS/rn))
 if ang>=a+b:return 1.
 if b>=ang+a:return 0.
 if a>=ang+b:return 1-(b/a)**2
 x=np.clip((ang**2+a*a-b*b)/(2*ang*a),-1,1);z=np.clip((ang**2+b*b-a*a)/(2*ang*b),-1,1)
 q=max(0.,(-ang+a+b)*(ang+a-b)*(ang-a+b)*(ang+a+b))
 return 1-(a*a*np.arccos(x)+b*b*np.arccos(z)-.5*np.sqrt(q))/(np.pi*a*a)
def gravity(s,Y,N):
 r=Y[:3];rn=n(r);a=-gt.gm*r/rn**3;bf=rot(base+s/DAY);a+=bf.T@gt.accel_perturbation(bf@r,degree_limit=N,adaptive=True)
 rb=np.vstack((ep(s),mo(s)));ds=rb-r
 a+=np.sum(mu*(ds/np.sum(ds*ds,1)[:,None]**1.5-rb/np.sum(rb*rb,1)[:,None]**1.5),axis=0)
 sol=r-rb[0];sd=n(sol); return a+illumination(r,sol)*4.56e-6*22*1.3/Y[6]/1000*AU_KM**2*sol/sd**3
# ESA engine 424 N; inherited engineering Isp 321 s, not measured. Actual mass/pressure telemetry is unavailable.
nom0=(jutc("2016-10-19T13:04:47Z")-base)*DAY;nom1=(jutc("2016-10-19T15:24:00Z")-base)*DAY
seed=y[0]
def run(par,stop,degree=12,maxstep=10800.,tight=False):
 actualm,slope,cy,cz,dt0,dt1=par; ti=nom0+dt0;to=nom1+dt1; vec=np.array([1.,cy,cz]);vec/=n(vec)
 assert ty[0]<=ti<to<=ty[-1]; parts=[]; now=np.r_[seed,actualm]; 
 for a,b,burn in [(0.,ti,False),(ti,to,True),(to,stop,False)]:
  if stop<=a:break
  b=min(b,stop)
  def ff(s,Y):
   acc=gravity(s,Y,degree);md=0.
   if burn:
    thrust=424*(1+slope*((s-ti)/(to-ti)-.5));mat=att(s);dire=mat@vec;dire/=n(dire);acc+=dire*thrust/Y[6]/1000;md=-thrust/(321*9.80665)
   return np.r_[Y[3:6],acc,md]
  sol=solve_ivp(ff,(a,b),now,method="DOP853",rtol=4e-12 if tight else 3e-11,atol=[3e-8]*3+[2e-12]*3+[1e-10],max_step=(min(240.,maxstep) if burn else maxstep),dense_output=True); assert sol.success,sol.message
  parts.append((a,b,sol.sol));now=sol.y[:,-1]
 def evaluate(times):
  q=np.atleast_1d(times);out=np.full((len(q),7),np.nan)
  for a,b,sol in parts:
   mask=(q>=a-0.0001)&(q<=b+0.0001)
   if mask.any():out[mask]=sol(np.clip(q[mask],a,b)).T
  assert np.isfinite(out).all();return out
 return evaluate
