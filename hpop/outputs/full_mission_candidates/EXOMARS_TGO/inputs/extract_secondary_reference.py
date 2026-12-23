from pathlib import Path
import sys,csv,numpy as np,spiceypy as sp,os
from jplephem.spk import SPK
d=Path(__file__).resolve().parent;r=Path(sys.argv[1]).resolve();bs=next(d.glob("em16_tgo_fpp_*.bsp"))
def load(p): os.chdir(p.parent);sp.furnsh(p.name)
load(r/"hpop/data/ephemeris/de440s.bsp");load(r/"hpop/data/flight_ephem/maven/naif_rec/mar097s.bsp");load(bs)
k=SPK.open(str(bs));print([ (s.center,s.target,s.frame,s.data_type,s.start_jd,s.end_jd) for s in k.segments if s.target==-143][:10]);print(k.comments()[0:380])
def jfile(name):
 s=(d/name).read_text().split("$$SOE")[1].split("$$EOE")[0].strip()
 return np.array([float(row[0]) for row in csv.reader(s.splitlines())])
jj=np.r_[jfile("moi_ref_60s.txt"),jfile("waiting_ref_3h.txt")]
out=np.array([[j,*sp.spkgeo(-143,(j-2451545)*86400,"J2000",499)[0]] for j in jj])
np.savetxt(d/"FPP008_holdout_geometry.csv",out,header="JDTDB,x_km,y_km,z_km,vx_kms,vy_kms,vz_kms",comments="",delimiter=",",fmt="%.15e");print(out.shape)

# Audit both sides of the center switch after converting to a *common* body center and J2000 frame.
seg=next(x for x in k.segments if x.center==499 and 2457681.14<x.start_jd<2457681.145)
et=seg.start_second; tt=np.array([et-.05,et+.05])
np.savetxt(d/"FPP008_join.csv",np.asarray([[x,*sp.spkgeo(-143,x,"J2000",499)[0]] for x in tt]),fmt="%.15e",delimiter=",",header="et_s_J2000_TDB,x,y,z,vx,vy,vz",comments="")