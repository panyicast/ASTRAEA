"""Download immutable MESSENGER reference inputs to the chosen LOCAL cache (not a published trajectory)."""
import argparse,hashlib,json,os,urllib.request
from pathlib import Path
def digest(path):
 with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
if __name__=='__main__':
 cli=argparse.ArgumentParser();cli.add_argument('--cache',type=Path,required=True);args=cli.parse_args();args.cache.mkdir(parents=True,exist_ok=True)
 inputs=json.loads((Path(__file__).resolve().parent/'reference_inputs.json').read_text('utf8'))
 for n,x in inputs.items():
  target=args.cache/n
  if target.is_file():
   if digest(target)!=x['sha256']:raise ValueError(f'Existing source does not match pinned digest: {n}')
   continue
  tmp=target.with_suffix(target.suffix+'.partial')
  with urllib.request.urlopen(x['url'],timeout=180) as source,tmp.open('wb') as dest:
   for block in iter(lambda:source.read(2**20),b''):dest.write(block)
  if tmp.stat().st_size!=x['bytes'] or digest(tmp)!=x['sha256']:raise ValueError(f'Incomplete/changed source: {n}')
  os.replace(tmp,target);print(n,'verified')
