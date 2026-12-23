"""Resolve weak, compact apo tangential signals vs identically sampled off-apo control windows.
This is a small-force measurement from a tracked trajectory, not a record of valve commands.
"""
from audit_dynamics import *
def run():
 fm,_=ready_mars();ob=orbs(CACHE);rows=[];controls=[];nulls=[]
 accepted=json.loads((OUT/'apo_signature_screen.json').read_text())['rows'];strong={a['orbit'] for a in accepted}
 for n in range(17,336):
  j=ob[n][1];t=np.arange(-1470,1471,30.);js=j+t/DAY
  yy=np.array([q(k,499) for k in js]);gg=np.array([fm.acceleration(k,y[:3],y[3:],mass_kg=455.) for k,y in zip(js,yy)])
  v=(yy[2::2,3:]-yy[:-2:2,3:]-(gg[2::2]+4*gg[1::2]+gg[:-2:2])*10)*1000;tm=t[1::2];m=np.linalg.norm(v,axis=1)
  off=(abs(tm)>=600)&(abs(tm)<=1350);noise=float(np.median(m[off]));nulls.extend(m[off])
  for ct in [0,-900,900]:
   ww=np.where(abs(tm-ct)<=245.)[0];kk=ww[np.argmax(m[ww])];pk=m[kk]
   include=[kk];k=kk-1
   while k>=0 and m[k]>max(.004,pk*.02,noise*6):include.append(k);k-=1
   k=kk+1
   while k<len(m) and m[k]>max(.004,pk*.02,noise*6):include.append(k);k+=1
   inds=np.sort(include);dv=v[inds].sum(axis=0);amp=np.linalg.norm(dv);ts=sum(tm[inds]*m[inds])/sum(m[inds]);yc=yy[2*kk+1]
   tan=abs(np.dot(dv,yc[3:]))/(amp*np.linalg.norm(yc[3:]));jt=j+ts/DAY
   tags=[tuple(sp.spksfs(-53,(k-2451545.)*DAY,128)[1]) for k in [jt-100/DAY,jt,jt+100/DAY]];same=len(set(tags))==1
   if amp<.012 or pk<max(noise*12,.008) or not same or tan<.92 or len(inds)>4:continue
   delta={'orbit':n,'center_utc':utc(jt),'relative_center_s':ts,'dv_ms':amp,'inertial_dv_ms':dv.tolist(),'tangential_fraction':tan,'peak_bin_ms':pk,'background_median_ms':noise,'same_source_segment':same,'known_strong_screen':n in strong,'calibration_jd_interval':[j+(tm[inds[0]]-30)/DAY,j+(tm[inds[-1]]+30)/DAY]}
   (rows if ct==0 else controls).append(delta)
 result={'positive_count':len(rows),'off_apo_control_occurrences':controls,'controls_tested':2*(336-17),'off_apo_all_bin_quantiles_ms':np.quantile(nulls,[.5,.95,.99,.999]).tolist(),'positive':rows,'delta_v_total_ms':sum(v['dv_ms'] for v in rows)}
 jwrite(OUT/'low_impulse_events.json',result);print('extra',[(d['orbit'],round(d['dv_ms'],3)) for d in rows if not d['known_strong_screen']],'controls',len(controls),'stats',result['off_apo_all_bin_quantiles_ms'])
if __name__=='__main__':run()
