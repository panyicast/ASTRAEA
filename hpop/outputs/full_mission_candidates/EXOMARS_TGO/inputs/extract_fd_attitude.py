import pathlib as P,sys,os,numpy as np
import spiceypy as sp
d=P.Path(__file__).resolve().parent
os.chdir(d)
for p in [d/"naif0012.tls",d/"em16_tgo_v27.tf",d/"em16_tgo_step_20171007.tsc",next(d.glob("*sc_fcp*.bc"))]:sp.furnsh(p.name)
c=next(d.glob("*sc_fcp*.bc"));ids=sp.ckobj(str(c));print(list(ids));name=sp.frmnam(ids[0]);print(name)
start=sp.str2et("2016-10-19 13:02:00 UTC");et=start+np.arange(0,145*60+1,5)
z=np.asarray([sp.pxform(name,"J2000",tt) for tt in et]);np.savetxt(d/"moi_fd_axes_5s.csv",np.c_[et,z.reshape(-1,9)],fmt="%.14e",delimiter=",",header="TDB_et,body_to_J2000_row_major_3x3",comments="");print(z[0],z[-1])
