"""Document navigation REFERENCE coverage, never convert it into a modeled flight path."""
from audit_dynamics import *
from concurrent.futures import ThreadPoolExecutor
import re,urllib.request,time,datetime as dt,hashlib
BASE='https://naif.jpl.nasa.gov/pub/naif/M01/kernels/spk/'
def fetch(name):
 p=D/name
 if not p.is_file():
  for i in range(3):
   try:
    b=urllib.request.urlopen(BASE+name,timeout=25).read()
    if len(b)<120:raise RuntimeError('short source')
    tmp=p.with_suffix(p.suffix+'.part');tmp.write_bytes(b);tmp.replace(p);break
   except Exception:
    if i==2:raise
    time.sleep(1+i)
 return p
def run(fetch_binaries=False):
 D.mkdir(parents=True,exist_ok=True)
 if fetch_binaries:
  hashes={'m01_cruise.bsp':'13b3e79777f3f1af0ac104d0be804fcbb04c3bc7ee7613ab793d2ad4fe607940','m01_ab_v2.bsp':'8e34e9cb08f0e6446435f0594f884a0d5c5c7a72d19c1273b81587b6dcf9a7a5','spk_m_od110747-110816_rec_v1.bsp':'25812de37e0497686b75a07af2f68085db9be46890eef67e6955cf3e343aeebc'}
  for name,v in hashes.items():
   dest=D/name
   if not dest.exists():
    tmp=dest.with_suffix('.bsp.download')
    with urllib.request.urlopen(BASE+name+'?full=1',timeout=110) as response,tmp.open('wb') as f:
     while chunk:=response.read(1024*1024):f.write(chunk)
    assert digest(tmp)==v,(name,'source differs from frozen binary');tmp.replace(dest)
   assert digest(dest)==v,(name,'source differs from frozen binary')
 if not (D/'ops.txt').exists():(D/'ops.txt').write_bytes(urllib.request.urlopen(BASE,timeout=30).read())
 files=re.findall(r'href="([^"]+)"',(D/'ops.txt').read_text())
 files=['m01_cruise.bsp.lbl','m01_ab_v2.bsp.lbl']+[s for s in files if re.fullmatch(r'm01_(map|ext)\d+(_v\d+)?\.bsp.lbl|spk_m_od\d+-\d+_rec_v\d+\.bsp.lbl',s)]
 with ThreadPoolExecutor(4) as ex:lbls=list(ex.map(fetch,files))
 # ET dates, not UTC dates. No fictitious leap second offset; use project TDB to UTC only for presentation.
 def jd_from_tdb(t):
  t=' '.join(t.upper().split())
  for fmt in ('%Y %b %d %H:%M:%S.%f','%Y-%m-%dT%H:%M:%S.%f','%Y %b %d %H:%M:%S'):
   try:return 2451545.+(dt.datetime.strptime(t,fmt)-dt.datetime(2000,1,1,12)).total_seconds()/DAY
   except ValueError:pass
  raise ValueError(t)
 rows=[]
 for p in lbls:
  s=p.read_text();name=p.name[:-4];b=D/name
  kind='binary_target_window' if b.exists() else 'NAIF_label_stated_ET_envelope_only'
  if b.exists():
   w=sp.spkcov(str(b.relative_to(ROOT)),-53);intervals=[[2451545.+e/DAY for e in sp.wnfetd(w,k)] for k in range(sp.wncard(w))]
  else:
   if p.name.startswith('spk_'):
    times=[re.search(k+r'=([0-9T:.\-]+)',s).group(1) for k in ('START_TIME','STOP_TIME')]
   else:
    hdr=s.split('Status')[0]
    times=re.findall(r'\b\d{4}\s+[A-Za-z]{3}\s+\d{1,2}\s+\d{2}:\d{2}:\d{2}(?:\.\d+)?\b',hdr)
   if len(times)!=2:raise ValueError((p.name,times,s[:1400]))
   intervals=[[jd_from_tdb(t) for t in times]]
  for j,k in intervals:rows.append(dict(kernel=name,source=BASE+name+'.lbl',metadata_sha256=digest(p),bound_kind=kind,first_utc=utc(j),last_utc=utc(k),first_jd_tdb=j,last_jd_tdb=k,explicit_predicted_fill='propagated (predicted)' in s,explicit_original_reconstructed_only='contained only' in s and 'reconstructed trajectory' in s))
 rows.sort(key=lambda r:r['first_jd_tdb']);gaps=[];last=0
 for i,r in enumerate(rows):
  if i and r['first_jd_tdb']>last+1e-8:gaps.append({'after_utc':utc(last),'before_utc':r['first_utc'],'seconds':(r['first_jd_tdb']-last)*DAY})
  last=max(last,r['last_jd_tdb'])
 jwrite(OUT/'source_coverage.json',{'reference_only':True,'target':-53,'kernel_count':len(set(v['kernel'] for v in rows)),'bounds_gaps':gaps,'bounds_warning':'Only locally downloaded kernels verified by CSPICE target windows; the others supply label-stated envelopes only, not proof of gapless internal segments, independent truth, a certified error budget, or dynamic reconstruction. NASA gives EOM date; end of a recon kernel is not necessarily EOM command time.','sources':rows})
 print('references',len(rows),'gaps',gaps,flush=True)
if __name__=='__main__':
 args=argparse.ArgumentParser();args.add_argument('--fetch-binaries',action='store_true');run(args.parse_args().fetch_binaries)
