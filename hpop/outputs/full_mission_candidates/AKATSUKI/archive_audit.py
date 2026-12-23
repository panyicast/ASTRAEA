"""Read-only source audit for Akatsuki. No resampled ephemeris is published as a trajectory.
Run from repository root: python -B hpop/outputs/full_mission_candidates/AKATSUKI/archive_audit.py
Requires jplephem and SpiceyPy. See sources.json and the CSV outputs.
"""
import os, csv, hashlib, json, sys
from pathlib import Path
import xml.etree.ElementTree as ET
import numpy as np
import spiceypy as s
from jplephem.spk import SPK
from collections import Counter
ROOT=Path(__file__).resolve().parents[4]
H=ROOT/'hpop'; D=H/'data/flight_ephem/akatsuki'; OUT=Path(__file__).resolve().parent
sys.path.insert(0,str(H/'src'))
from lunar_hpop.time_frames import utc_to_jd_tdb,jd_tdb_to_utc_iso
J=2451545.; DAY=86400.
def iso(et): return jd_tdb_to_utc_iso(float(et/DAY+J))
def et(utc): return (utc_to_jd_tdb(utc)-J)*DAY
def dump(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf8')
def save(name,rows):
 with (OUT/name).open('w',encoding='utf8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def checksum(p,alg):
 h=hashlib.new(alg)
 with p.open('rb') as f:
  for blk in iter(lambda:f.read(4096*1024),b''):h.update(blk)
 return h.hexdigest()
SCHEMA={'JAXA_elapsed_separation':'https://global.jaxa.jp/projects/sas/planet_c/topics.html','flight_results':'https://www.jaxa.jp/press/2010/05/20100526_sac_h2af17.pdf','critical_phase':'https://www.jaxa.jp/press/2010/05/20100526_sac_akatsuki.pdf','phase_timeline':'https://data.darts.isas.jaxa.jp/pub/pds4/data/vco/vco/document/vco_mission_event_timeline_v02.pdf','operations_loss':'https://www.isas.jaxa.jp/en/topics/003755.html','termination':'https://cosmos.isas.jaxa.jp/our-last-presence-at-venus-has-gone-silent/','pds_navigation':'https://naif.jpl.nasa.gov/pub/naif/pds/pds4/vco/vco_spice/document/spiceds_v002.html','kernel_directory':'https://naif.jpl.nasa.gov/pub/naif/pds/pds4/vco/vco_spice/spice_kernels/spk/','mirror':'https://data.darts.isas.jaxa.jp/pub/pds4/data/vco/vco_spice/spice_kernels/spk/','july_2015_campaign':'https://www.isas.jaxa.jp/topics/000220.html','VOI_R1':'https://doi.org/10.1186/s40623-016-0457-6'}
def main():
 os.chdir(ROOT)
 names=['vco_de423_de430.bsp']+[f'vco_{y}_v01.bsp' for y in range(2010,2025)]
 inv=[];segments=[];handles={};annual=[];events=[]
 for fn in names:
  p=D/fn;x=ET.parse(p.with_suffix('.xml'));g=lambda name:x.find('.//{*}'+name).text
  assert p.stat().st_size==int(g('file_size')) and checksum(p,'md5')==g('md5_checksum')
  inv.append(dict(file=fn,bytes=p.stat().st_size,md5=g('md5_checksum'),sha256=checksum(p,'sha256'),logical_id=g('logical_identifier'),label_start=g('start_date_time'),label_stop=g('stop_date_time')))
  handles[fn]=s.spklef(str(p.relative_to(ROOT)))
  if fn==names[0]: continue
  with SPK.open(p) as sp:
   items=sp.segments
   assert all(q.target==-5 and q.frame==1 and q.data_type==13 and q.center in (10,299) for q in items)
   annual.append(dict(year=fn[4:8],utc_start=iso(min(q.start_second for q in items)),utc_end=iso(max(q.end_second for q in items)),segments=len(items),native_centers='/'.join(map(str,sorted(set(q.center for q in items))))))
   for n,q in enumerate(items):
    segments.append(dict(k=fn,index=n,source=q.source.decode(),center=q.center,start=q.start_second,end=q.end_second,
         descriptor=s.dafps(2,6,[q.start_second,q.end_second],[q.target,q.center,q.frame,q.data_type,q.start_i,q.end_i])))
   if fn=='vco_2024_v01.bsp':
    raw=sp.comments();comm=raw.decode() if isinstance(raw,bytes) else raw;events=comm.split('Name of maneuver')[-1].split('Contacts')[0].splitlines()
 b=np.unique([e for q in segments for e in (q['start'],q['end'])])
 order=[]
 for a,z in zip(b[:-1],b[1:]):
  mid=(a+z)/2;sel=next((q for q in reversed(segments) if q['start']<=mid<=q['end']),None)
  if order and order[-1][2] is sel:order[-1]=(order[-1][0],z,sel)
  else: order.append((a,z,sel))
 def hrv(q,t):
  frame,rv,cent=s.spkpvn(handles[q['k']],q['descriptor'][:5],t);assert frame==1 and cent==q['center']
  return np.array(rv)+(s.spkgeo(cent,t,'J2000',10)[0] if cent!=10 else 0.)
 edges=[];gaps=[]
 for a,z,q in order:
  if q is None:gaps.append(dict(start_utc=iso(a),end_utc=iso(z),gap_s=float(z-a)))
 for (_,t,p),(u,_,q) in zip(order[:-1],order[1:]):
  assert t==u
  if p is None or q is None: continue
  d=hrv(p,t)-hrv(q,t);edges.append(dict(epoch_utc=iso(t),et=float(t),outgoing=p['k']+':'+str(p['index']),incoming=q['k']+':'+str(q['index']),center_out=p['center'],center_in=q['center'],position_difference_km=float(np.linalg.norm(d[:3])),velocity_difference_ms=float(np.linalg.norm(d[3:])*1000)))
 save('annual_coverage.csv',annual);save('navigation_solution_seams.csv',edges)
 save('effective_reference_intervals.csv',[dict(start_utc=iso(a),stop_utc=iso(z),start_et=float(a),end_et=float(z),kernel=q['k'] if q else '',segment=q['index'] if q else '',center=q['center'] if q else '',source_record=q['source'] if q else '',type='archived OD; occasional short propagated intervals unmarked' if q else 'gap') for a,z,q in order])
 save('source_checksums.csv',inv);dump(OUT/'sources.json',SCHEMA)
 start,end=float(b[0]),float(b[-1])
 model_bounds={'physical_launch_UTC':'2010-05-20T21:58:22Z','actual_sc_separation_UTC':'2010-05-20T22:25:51Z','first_archived_position_UTC':iso(start),'last_archived_position_UTC':iso(end),'last_contact':'late April 2024; JAXA does not state exact last telemetry epoch in the cited release','mission_close':'2025-09-18; administrative cessation, no subsequent measured trajectory asserted'}
 result=dict(bounds=model_bounds,archive_files_verified=len(inv),target='-5 Planet-C (not the launch vehicle, Venus, or IKAROS)',frames='native J2000, ET TDB seconds past J2000; native 10 or 299. J2000 heliocentric only for comparing same-epoch seam states, transformed with mission DE423/430.',source_quality='PDS reference/navigation states, with occasional propagated periods and independently determined weekly solutions. No claim of uniform tracking accuracy.',separation_to_first_state_gap_s=float(start-et(model_bounds['actual_sc_separation_UTC'])),internal_true_time_gaps=gaps,seams_tested=len(edges),seams_gt_1km=sum(e['position_difference_km']>1 for e in edges),worst_seam_position=max(edges,key=lambda e:e['position_difference_km']),worst_seam_velocity=max(edges,key=lambda e:e['velocity_difference_ms']),capture_seam=[e for e in edges if e['center_out']!=e['center_in']],event_list_from_2024_kernel=[v.strip() for v in events if 'T' in v and any(c.isdigit() for c in v)],archive_not_a_model=True)
 dump(OUT/'archive_audit.json',result)
 print(json.dumps({k:v for k,v in result.items() if k in ('bounds','internal_true_time_gaps','seams_tested','seams_gt_1km','worst_seam_position','capture_seam')},indent=2))
 s.kclear()
if __name__=='__main__':main()


