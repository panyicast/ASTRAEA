"""Test physical continuity, not a source replay: no state reset at the return to Venus.
Also test separation-to-first-SPK backpropagation and independent historical orbit descriptors.
"""
import os,sys,csv,json
from pathlib import Path
import numpy as np
import spiceypy as spice
from scipy.integrate import solve_ivp
from archive_audit import ROOT,H,D,OUT,J,DAY,et,iso,dump
from lunar_hpop.constants import G0_KM_S2,GM_EARTH,R_EARTH,R_VENUS
from lunar_hpop.forces import HPOPForceModel,ForceModelConfig,SpacecraftConfig
from lunar_hpop.gravity import SphericalHarmonicsGravity as SH
from lunar_hpop.ephemeris import DE440Ephemeris
from lunar_hpop.venus_missions import venus_orbital_elements
def norm(x):return float(np.linalg.norm(x))
def main():
 os.chdir(ROOT)
 for f in ['vco_de423_de430.bsp','vco_2010_v01.bsp','vco_2015_v01.bsp']:spice.furnsh(str((D/f).relative_to(ROOT)))
 g=H/'data/gravity';eg,lg,vg=[SH.from_json(g/(n+'_gravity.json')) for n in ['earth','moon','venus']]
 ep=DE440Ephemeris(H/'data/ephemeris/de440s.bsp')
 jd=lambda t:J+t/DAY
 def flow(fm,a,b,y,F=None,isp=230.,impact=None):
  F=np.zeros(3) if F is None else F
  def rhs(dt,x):
   acc=fm.acceleration(jd(a+dt),x[:3],x[3:6],x[6]);return np.r_[x[3:6],acc+F/(1000*x[6]),-norm(F)/(G0_KM_S2*1000*isp)]
  def surf(dt,x):return norm(x[:3])-impact
  surf.terminal=True;surf.direction=-1
  sol=solve_ivp(rhs,(0,b-a),y,method='DOP853',rtol=2e-12,atol=1e-13,dense_output=True,max_step=60 if norm(F) else 600,events=surf if impact else None)
  if not sol.success:raise RuntimeError(sol.message)
  return sol
 # 1. No spacecraft-only states on the launch stack. Backcast only after documented physical separation.
 first=et('2010-05-21T00:51:00Z')+.01;sep=et('2010-05-20T22:25:51Z')
 ep.preload_helio_window(jd(sep)-1,jd(first)+1,dt_days=.01)
 sc=SpacecraftConfig(mass_kg=517.6,dry_mass_kg=320,cr=1.35,area_m2=8,cd=2.2)
 fm=HPOPForceModel(ep,eg,lg,sc,ForceModelConfig(central_body='earth',adaptive_harmonics=True))
 er=lambda t:spice.spkgeo(-5,t,'J2000',399)[0]
 dt=first-sep;x=np.r_[er(first),sc.mass_kg]
 sepstate=flow(fm,first,sep,x).y[:,-1];r,v=sepstate[:3],sepstate[3:6]
 hv=np.cross(r,v);a=1/(2/norm(r)-np.dot(v,v)/GM_EARTH);ecc=norm(np.cross(v,hv)/GM_EARTH-r/norm(r));inc=np.degrees(np.arccos(hv[2]/norm(hv)))
 st=first+dt;hold=np.linspace(first,st,30,endpoint=False);analog=flow(fm,st,first,np.r_[er(st),sc.mass_kg])
 dr=[];dv=[]
 for h in hold:
  p=analog.sol(h-st);ref=er(h);dr.append(norm(p[:3]-ref[:3]));dv.append(norm(p[3:6]-ref[3:])*1000)
 sepqa=dict(separation_utc='2010-05-20T22:25:51Z',anchor_utc=iso(first),backpropagation_s=dt,
  method='Earth-centered DOP853 7D, EGM96 8x8, Moon + Sun/planets, SRP and 1PN. No post-separation orbital correction reported in JAXA critical-phase report. Engine-off free flight only; neither launch stack nor an observation.',
  model_geocentric_altitude_at_separation_km=norm(r)-R_EARTH,model_osculating=[a,ecc,inc],
  actual_JAXA_injection_a_km_e_i_deg=[-21533.2,1.31001,31.537],
  model_minus_injection_report=[a+21533.2,ecc-1.31001,inc-31.537],
  note='JAXA lists injection a/e/i without complete six-state, epoch or equator convention on this table. Differences are a sanity check only, not an independent meter-level separation truth. Backcast not promoted.',
  same_duration_adjacent_known_interval_validation={'n':len(hold),'position_rmse_km':float(np.sqrt(np.mean(np.array(dr)**2))),'velocity_rmse_ms':float(np.sqrt(np.mean(np.array(dv)**2)))})
 # 2. The actual four-year endpoint is converted to Venus relative using the same DE440s frame.
 # No PDS or Horizons position/velocity is used to initialize at Venus. Only timing and direction/force
 # parameters of the previously documented branch study are taken as a reference-conditioned burn.
 summary=json.loads((OUT/'physical_candidate_summary.json').read_text(encoding='utf8'))
 burnstudy=json.loads((H/'outputs/akatsuki_capture_replay/summary.json').read_text(encoding='utf8'))
 with (OUT/'physical_candidate_trajectory.csv').open(encoding='utf8') as f:last=list(csv.DictReader(f))[-1]
 cols='x_helio_km y_helio_km z_helio_km vx_helio_kms vy_helio_kms vz_helio_kms'.split()
 enter=(float(last['jd_tdb'])-J)*DAY; hel=np.array([float(last[k]) for k in cols]);mass=float(last['mass_kg'])
 on=et('2015-12-06T23:51:29Z');off=on+1228;end=et('2015-12-07T02:05:00Z')
 ep.preload_helio_window(jd(enter)-1,jd(end)+1,dt_days=.05)
 sc=SpacecraftConfig(mass_kg=mass,dry_mass_kg=320,cr=1.35,area_m2=summary['calibration']['fitted_effective_area_m2'],cd=2.2)
 fm=HPOPForceModel(ep,eg,lg,sc,ForceModelConfig(central_body='venus',use_venus_drag=True,adaptive_harmonics=True),venus_gravity=vg)
 origin=np.concatenate(ep.venus_heliocentric_state(jd(enter)));x=np.r_[hel-origin,mass]
 force=np.array(burnstudy['calibration']['effective_thrust_icrf_N']);isp=burnstudy['assumptions']['isp_s'];lastet=enter
 out=[];collision=False
 for a,b,F,label in [(enter,on,None,'approach'),(on,off,force,'VOI-R1'),(off,end,None,'postburn')]:
  sol=flow(fm,a,b,x,F,isp=isp,impact=R_VENUS);te=a+sol.t[-1];x=sol.y[:,-1];lastet=te
  truth=spice.spkgeo(-5,te,'J2000',299)[0];center=norm(x[:3])
  energy=np.dot(x[3:6],x[3:6])/2-float(fm.venus_grav.gm if hasattr(fm.venus_grav,'gm') else 0.)/center
  el=venus_orbital_elements(x[:3],x[3:6])
  out.append(dict(phase=label,utc=iso(te),altitude_km=center-R_VENUS,position_error_km=norm(x[:3]-truth[:3]),velocity_error_ms=1000*norm(x[3:6]-truth[3:]),c3_km2_s2=el['c3_km2_s2'],osculating_peri_alt_km=el['hp_km'],osculating_apo_alt_km=el['ha_km'] if np.isfinite(el['ha_km']) else None))
  if len(sol.t_events[0]):collision=True;break
 rb=dict(model_state_reset=False,sun_to_venus_coordinates_only=True,model_contact_surface=collision,phases=out,
       conclusion='Control experiment only: no physical continuation beyond predicted surface crossing.' if collision else 'A continuous execution with the four-year endpoint and locally inferred finite thrust has a nonzero arrival geometry error. Do not replace this state by navigation data or claim capture precision.')
 dump(OUT/'endpoint_checks.json',dict(departure_backcast=sepqa,no_reset_capture_extension=rb))
 print(json.dumps(dict(departure=sepqa,capture=rb),indent=2))
 ep.close();spice.kclear()
if __name__=='__main__':main()

