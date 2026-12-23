"""Mission-local higher-degree gravity for low Mars mapping orbit; no change to shared HPOP.
Goddard GMM3_RM1_1E0 (Goossens et al. 2017) with published checksum. Degree 65,
matching historical OD degree/order but NOT claiming the same historical MGS75E coefficients.
Optionally accelerates the project's identical nonsingular Pines recurrence with numba.
Without numba the normal project Pines evaluator is used (slower).
"""
import hashlib,sys,urllib.request
from pathlib import Path
import numpy as np
from fetch_odyssey_postcapture import ROOT,CACHE
sys.path.insert(0,str(ROOT/'hpop/src'))
from lunar_hpop.gravity import SphericalHarmonicsGravity
try:
 from numba import njit
 HAVE_NUMBA=True
except ImportError:
 HAVE_NUMBA=False
 def njit(fn):return fn
URL='https://pgda.gsfc.nasa.gov/data/MarsDensityRM1/sha.gmm3_l150_rm1_lambda_1'
HASH='b309917362bd2014df42a62cb19ea321ee8db97997b0688eda2774deb46ef538'
@njit
def pines(x,C,S,alpha,beta,diag,sub,gm,rr):
 nmax=len(diag)-1;r=np.sqrt(np.dot(x,x));s,t,u=x/r
 # Restricted to practiced near-Mars domain; caller uses full project's fade outside this.
 R=np.ones(nmax+1);I=np.zeros(nmax+1);A=np.zeros_like(C);B=np.zeros_like(C);A[0,0]=1.
 for m in range(1,nmax+1):R[m]=s*R[m-1]-t*I[m-1];I[m]=s*I[m-1]+t*R[m-1]
 for m in range(nmax+1):
  if m>0:A[m,m]=diag[m]*A[m-1,m-1]
  if m<nmax:A[m+1,m]=sub[m]*u*A[m,m];B[m+1,m]=sub[m]*A[m,m]
  for n in range(m+2,nmax+1):
   A[n,m]=alpha[n,m]*u*A[n-1,m]-beta[n,m]*A[n-2,m]
   B[n,m]=alpha[n,m]*(A[n-1,m]+u*B[n-1,m])-beta[n,m]*B[n-2,m]
 a1=a2=a3=a4=0.;rho=rr/r;rn=rho
 for n in range(2,nmax+1):
  rn*=rho;sd=A[n,0]*C[n,0];su=B[n,0]*C[n,0];se=sf=0.
  for m in range(1,n+1):
   d=C[n,m]*R[m]+S[n,m]*I[m];sd+=A[n,m]*d;su+=B[n,m]*d
   se+=m*A[n,m]*(C[n,m]*R[m-1]+S[n,m]*I[m-1]);sf+=m*A[n,m]*(S[n,m]*R[m-1]-C[n,m]*I[m-1])
  a1+=rn*se;a2+=rn*sf;a3+=rn*su;a4+=(n+1)*rn*sd
 dot=s*a1+t*a2+u*a3+a4
 return gm/(r*r)*np.array([a1-s*dot,a2-t*dot,a3-u*dot])
def install(fm,cache=CACHE,degree=65,fetch=False):
 file=cache/'gmm3_rm1_l150.txt'
 if not file.exists() and fetch:
  b=urllib.request.urlopen(URL,timeout=55).read();assert hashlib.sha256(b).hexdigest()==HASH;file.write_bytes(b)
 assert hashlib.sha256(file.read_bytes()).hexdigest()==HASH
 with file.open() as f:head=f.readline().split()
 gm,r0=float(head[0])*1e-9,float(head[1])*1e-3
 a=np.loadtxt(file,skiprows=1);a=a[a[:,0]<=degree];C=np.zeros((degree+1,degree+1));S=np.zeros_like(C)
 n,m=a[:,:2].astype(int).T;C[n,m]=a[:,2];S[n,m]=a[:,3];C[0,0]=1.
 g=SphericalHarmonicsGravity(gm,r0,C,S,degree)
 pars=[C,S,np.array(g._alpha_l),np.array(g._beta_l),np.array(g._diag_l),np.array(g._subdiag_l),gm,r0]
 tested=[]
 if HAVE_NUMBA:
  for pos in [[3650,125,-350],[5,-20,3750],[0,0,3600],[-1400,3200,-524],[0,0,-3600]]:
   r=np.array(pos,dtype=float);d=np.linalg.norm(g.accel_perturbation(r)-pines(r,*pars));tested.append(float(d));assert d<5e-16,(r,d)
  std=g.accel_perturbation
  def acc(r,degree_limit=None,adaptive=True):
   if .99*r0<np.linalg.norm(r)<10*r0 and degree_limit in (None,degree):return pines(r,*pars)
   return std(r,degree_limit=degree_limit,adaptive=adaptive)
  g.accel_perturbation=acc
 fm.mars_grav=g;fm.cfg.mars_degree=degree
 return {'source':URL,'sha256':HASH,'degree':degree,'gm_hdr_km3s2':gm,'radius_hdr_km':r0,'accel_method':'project Pines Cartesian recursion'+(' (numba acceleration)' if HAVE_NUMBA else ''),'pines_direct_max_difference_kms2':max(tested,default=0.)}

