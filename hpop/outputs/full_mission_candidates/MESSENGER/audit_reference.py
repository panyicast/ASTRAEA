"""Audit reference identity, archive-label/spacecraft coverage and official-source phase transitions; no trajectory export."""
import argparse,os,json,hashlib
from pathlib import Path
from collections import Counter
import spiceypy as s
def utc(et):return s.et2utc(et,'ISOC',6)+'Z'
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('--cache',required=True,type=Path);a.add_argument('--out',type=Path,default=Path(__file__).resolve().parent)
 args=a.parse_args();out=args.out.resolve();os.chdir(args.cache.resolve());k='msgr_040803_150430_150430_od431sc_2.bsp';s.kclear();s.furnsh('naif0012.tls');s.furnsh(k)
 label=Path(k.replace('.bsp','.lbl')).read_text('ascii');assert 'PRODUCT_VERSION_TYPE' in label and 'ACTUAL' in label and 'final reconstructed' in label
 f=s.dafopr(k);s.dafbfs(f);rows=[]
 while s.daffna():
  body,ctr,fr,kind,t0,t1,_,_=s.spkuds(s.dafgs(5))
  if body==-236:rows.append(dict(target=body,center=ctr,frame=fr,type=kind,start_utc=utc(t0),end_utc=utc(t1),source_identifier=s.dafgn(120).strip()))
 s.dafcls(f);w=s.spkcov(k,-236);p=s.wnfetd(w,0)
 details={'role':'Validation/calibration reference only; NOT a dynamical trajectory file. Native SPK input never served as user model.',
 'object':-236,'file':k,'all_target_segments':len(rows),'all_target_coverage_windows':s.wncard(w),'center_types':dict(Counter(str(i['center']) for i in rows)),
 'generation_in_utc':'2015-11-05T10:14:56','label_stop_utc':'2015-04-30T19:34:16Z','actual_-236_stop_utc':utc(p[1]),
 'actual_-236_start_utc':utc(p[0]),'actual_intervals':[[utc(t) for t in s.wnfetd(w,i)] for i in range(s.wncard(w))],'impact_utc':'2015-04-30T19:26:01.166Z',
 'tail_policy':'Last second of -236 solution beyond inferred surface contact is not a flight state. Later planetary coverage is unrelated.',
 'spacecraft_separation_context':'Mission-team launch report says solar-orbit delivery about 57 min after launch; RECON001 internal KinetX comments explicitly call start TIP time. No archive-backed launcher ascent before that.',
 'source_archive':'https://naif.jpl.nasa.gov/pub/naif/pds/data/mess-e_v_h-spice-6-v1.0/messsp_1000/data/spk/',
 'physical_error_context':'No uniform flight-life absolute radial/velocity accuracy: 1-sigma range/Doppler observational weights and formal covariance are not state-space validation bounds. ORECON1–3 position-axis formal statistics are in summary.json. Decisions require separate stage criteria and holdouts.',
 'native_target_segments':rows}
 out.mkdir(parents=True,exist_ok=True);(out/'reference_audit.json').write_text(json.dumps(details,indent=2,ensure_ascii=False)+'\n','utf8');print('Verified native coverage and metadata:',len(rows),'target segments,',s.wncard(w),'coverage window(s).')
