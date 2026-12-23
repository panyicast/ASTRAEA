"""Investigate, never propagate, ESA FPP015 operating/planning archive: known published maneuver dates."""
from capture_core import *
import os,spiceypy as s
d=HERE/'inputs'; centeret=(base-2451545)*DAY
def ld(p):os.chdir(p.parent);s.furnsh(p.name)
for p in [si/'naif0012.tls',si/'em16_tgo_v27.tf',next(d.glob('*.tsc')),next(d.glob('*.bc')),next(d.glob('*.bsp'))]:ld(p)
sg0=lambda ts: np.asarray([s.spkgeo(-143,x,'J2000',499)[0] for x in ts])
for date,days in [('2017-01-19',1),('2017-01-23',1),('2017-01-27',1),('2017-02-05',1),('2017-02-07',19)]:
 t0=s.str2et(date+'T00:00:00');dd=20 if days==1 else 60;et=t0+np.arange(0,DAY*days,dd);vs=sg0(et);r=vs[:,:3];v=vs[:,3:];g=-gt.gm*r/n(r,axis=1)[:,None]**3
 acc=np.diff(v,axis=0)/dd-(g[:-1]+g[1:])/2; # remove zonals near peri in next, fine pass.
 # At low altitude zonals comparable to RCS but not a main firing; require large arc locally and verify with full gravity.
 idx=np.flatnonzero(n(acc,axis=1)>.000055)
 groups=np.split(idx,np.flatnonzero(np.diff(idx)>1)+1)
 for ix in groups:
  if len(ix)==0:continue
  i,j=ix[0],ix[-1]+1
  if j-i<2 and days>1:continue
  print(date,s.et2utc(et[i],'ISOC',0),s.et2utc(et[j],'ISOC',0),round(n(acc[ix],axis=1).max()*1e3,4),round(n(vs[i,:3])-R_MARS,1),np.round(acc[ix].sum(0)*dd*1000,2),flush=True)
