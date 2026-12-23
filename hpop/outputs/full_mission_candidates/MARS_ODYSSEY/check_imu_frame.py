"""Independent diagnostic of whether public IMU attitude documentation supports using full vector.
Do not select a transform solely because it matches the same calibration ephemeris.
"""
from audit_dynamics import *
import re,datetime as dt,urllib.request
from scipy.spatial.transform import Rotation
from concurrent.futures import ThreadPoolExecutor
from lunar_hpop.time_frames import mars_rotation_matrix
from lunar_hpop.constants import OMEGA_MARS
PDS='https://pds-atmospheres.nmsu.edu/PDS/data/odya_0001/'
def seek(n):
 band='P001_099' if n<100 else f'P{n//100*100:03d}_{n//100*100+99:03d}'
 p=D/f'RATEQUAT{n:03d}.TAB';url=f'{PDS}DATA/RAW_DATA/{band}/P{n:03d}/RATEQUAT.TAB'
 if not p.exists():
  data=urllib.request.urlopen(url,timeout=24).read();assert b'RATES_AND_QUATERNIONS' in data;p.write_bytes(data)
 return n,p,url
def rows(p):return {v[0]:np.array(v[1:],float) for l in p.read_text().splitlines() if re.match(r'^\d{4}-\d{3}T',l) for v in [l.split()]}
def check():
 fm,_=ready_mars();T=sp.pxform('MARSIAU','J2000',0.);cases=[]
 with ThreadPoolExecutor(3) as ex:files=list(ex.map(seek,[21,55,120,282,336]))
 for n,p,url in files:
  a=rows(accfile(CACHE,n));qq=rows(p);keys=sorted(set(a)&set(qq));a=np.array([a[k] for k in keys]);Q=Rotation.from_quat(np.array([qq[k][-4:] for k in keys]));a-=.5*(np.median(a[:25],axis=0)+np.median(a[-25:],axis=0))
  # Determine the sign and orientation of the reconstructed force independently with gravity-removed SPK finite differences.
  # Use 30-s-wide centered pairs only in the high-signal portion; cannot prove full transform from one near-collinear drag axis.
  peaks=np.where(a[:,1]>max(a[:,1])*.30)[0][::8];val={};norm=lambda z:float(np.linalg.norm(z))
  units={k:[] for k in ['naif_direct','naif_inverse','icrf_direct','icrf_inverse','antirelativewind','reference']};rates=[]
  for i in peaks:
   k=keys[i];base=dt.datetime.strptime(k[:14],'%Y-%jT%H:%M')+dt.timedelta(seconds=float(k[15:]));jd=utc_to_jd_tdb(base.isoformat()+'Z')
   y=q(jd,499);om=mars_rotation_matrix(jd).T@np.array([0.,0.,OMEGA_MARS]);wind=y[3:]-np.cross(om,y[:3]);u=wind/np.linalg.norm(wind)
   # Two-second centered derivative converges wrt 1-second reference to relative 4e-4 for moderate signal.
   g=fm.acceleration(jd,y[:3],y[3:],mass_kg=456.);dv=(q(jd+2/DAY,499)[3:]-q(jd-2/DAY,499)[3:])/4
   units['reference'].append(1000*(dv-g));units['antirelativewind'].append(-a[i,1]*u)
   for tag,pos in [('direct',Q[i].apply(a[i])),('inverse',Q[i].inv().apply(a[i]))]:
    units['naif_'+tag].append(T@pos);units['icrf_'+tag].append(pos)
  ref=np.array(units.pop('reference'))
  for tag,v in units.items():
   m=np.array(v);rr=np.linalg.norm(ref,axis=1);mm=np.linalg.norm(m,axis=1);cs=np.sum(m*ref,axis=1)/(rr*mm)
   val[tag]={'angle_deg_median':float(np.median(np.arccos(np.clip(cs,-1,1)))*180/np.pi),'acc_rms_diff_ms2':np.sqrt(np.mean(np.sum((m-ref)**2,axis=1)))}
  cases.append({'orbit':n,'raw_source':url,'raw_sha256':digest(p),'samples':len(peaks),'comparisons':val})
 jwrite(OUT/'imu_frame_diagnostic.json',{'note':'Predeclared canonical transform hypotheses using scalar-last quaternions; compares to the same NAV/HPOP gravity, not independent truth. Never choose an undocumented orientation from a match. Raw archive prose says Mars equatorial, in one location saying MRO body instead of Odyssey. Replaying an unsupported 3-vector is not an improvement.','cases':cases});print([(c['orbit'],{k:round(v['angle_deg_median'],1) for k,v in c['comparisons'].items()}) for c in cases])
if __name__=='__main__':check()
