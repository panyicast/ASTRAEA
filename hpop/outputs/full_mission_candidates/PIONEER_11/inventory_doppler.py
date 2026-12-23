import argparse, gzip, pathlib, collections, re, json, hashlib,datetime
ap=argparse.ArgumentParser(); ap.add_argument('--source-dir',type=pathlib.Path,required=True); ap.add_argument('--out',type=pathlib.Path,required=True); args=ap.parse_args(); p=args.source_dir; f=p/'pioneer11_doppler_tracking_SC_24.asc.gz'
record=re.compile(rb'RECORD NUMBER\s*=\s*(\d+)\s+TIMETAG\s*=\s*(\d{1,2}-[A-Z]{3}-\d{4} \d\d:\d\d:\d\d\.\d+)')
byyear=collections.Counter(); earliest=None; latest=None; examples=[]; n=0; lines=0
with gzip.open(f,'rb') as fh:
 for line in fh:
  lines+=1
  if b'RECORD NUMBER' in line:
   m=record.search(line)
   if not m:
    if len(examples)<5: examples.append(line.decode('ascii',errors='replace').strip())
    continue
   t=datetime.datetime.strptime(m.group(2).decode(),'%d-%b-%Y %H:%M:%S.%f'); n+=1; byyear[t.year]+=1; earliest=min(earliest,t) if earliest else t; latest=max(latest,t) if latest else t
out=dict(source='https://cdaweb.gsfc.nasa.gov/pub/data/pioneer/pioneer11/radio/pioneer11_doppler_tracking_SC_24.asc.gz',sha256=hashlib.sha256(f.read_bytes()).hexdigest(),lines=lines,records=n,earliest=str(earliest),latest=str(latest),by_year=dict(sorted(byyear.items())),unmatched_examples=examples,scope='record headers only; not validated data or independent orbit solution')
args.out.write_text(json.dumps(out,indent=2),encoding='utf-8'); print(json.dumps(out,indent=2))

