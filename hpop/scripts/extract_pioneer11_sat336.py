"""Extract geometric J2000 state of spacecraft -24 about system barycenter 6. Optional SpiceyPy 8.0.0 for this extraction only."""
import argparse,hashlib
from pathlib import Path
import numpy as np
import spiceypy as sp
p=argparse.ArgumentParser();p.add_argument("directory",type=Path);d=p.parse_args().directory
k=d/"p11_sat336.bsp"; sp.furnsh(str(k.resolve()));cover=sp.spkcov(str(k.resolve()),-24);lo,hi=sp.wnfetd(cover,0)
t=np.arange(lo,hi+0.1,900.0);assert t[-1]==hi
z=np.array([sp.spkgeo(-24,float(s),"J2000",6)[0] for s in t])
np.savetxt(d/"reference_sat336_15min.csv",np.c_[t-lo,z],delimiter=",",fmt="%.14e",header="seconds_from_JD2444106_TDB,x_km,y_km,z_km,vx_kms,vy_kms,vz_kms",comments="")
print(hashlib.sha256(k.read_bytes()).hexdigest(),len(t),lo,hi)

# Sample the kernel itself around periapsis; avoid event-time bias from coarse output interpolation.
t0=t[np.argmin(np.linalg.norm(z[:,:3],axis=1))]
fine=np.arange(t0-3600.,t0+3600.01,10.)
zf=np.array([sp.spkgeo(-24,float(si),"J2000",6)[0] for si in fine])
np.savetxt(d/"reference_sat336_ca_10s.csv",np.c_[fine-lo,zf],delimiter=",",fmt="%.14e",header="seconds_from_JD2444106_TDB,x_km,y_km,z_km,vx_kms,vy_kms,vz_kms",comments="")
