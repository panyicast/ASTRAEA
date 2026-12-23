"""Fast public-entry-point recheck of the exact delivered, explicitly partial archive."""
import csv,gzip,hashlib,json,shutil,subprocess,sys,tempfile
from pathlib import Path
def main():
 out=Path(__file__).resolve().parent;root=out.parents[3];s=json.loads((out/'admission.json').read_text(encoding='utf8'));d=s['canonical_internal_partial'];gz=out/d['file']
 assert not s['full_life_accepted'] and not s['release_primary']
 def sha(p):
  with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
 assert sha(gz)==d['sha256_gzip']
 with tempfile.TemporaryDirectory() as temp:
  p=Path(temp)/'mars_odyssey_partial.csv'
  with gzip.open(gz,'rb') as fi,p.open('wb') as fo:shutil.copyfileobj(fi,fo)
  assert sha(p)==d['sha256_inflated_csv']
  with p.open(newline='',encoding='utf8') as f:
   reader=csv.DictReader(f);first=next(reader);last=first;n=1
   for last in reader:n+=1
  assert first['epoch_utc']==s['start_utc'] and last['epoch_utc']==s['end_utc'] and n==s['strict_audit']['rows']
  program=root/'.agents/skills/spacecraft-trajectory-reconstruction/scripts/audit_trajectory.py'
  cp=subprocess.run([sys.executable,'-B',str(program),str(p),'--strict','--dry-mass','376.3','--json'],capture_output=True)
  print(cp.stdout.decode('utf8',errors='replace'));assert cp.returncode==0,cp.stderr.decode(errors='replace')
 print(f'Verified {n} actual delivered rows; {first["epoch_utc"]} -> {last["epoch_utc"]}; full_life_accepted=false')
if __name__=='__main__':main()
