"""Pin and validate MAVEN Operations and reconstructed Small Forces sources without installing or transmitting anything."""
from pathlib import Path
import argparse,csv,json,urllib.request,time,hashlib,shutil
from maven_full_nav_fetch import R,OUT
P=R/"hpop/data/flight_ephem/maven/ops_archive";OPS="https://pds-ppi.igpp.ucla.edu/data/maven-anc/data/events/";SFF="https://naif.jpl.nasa.gov/pub/naif/MAVEN/misc/sff/"
FIRST="ops_events_2013-01-01-00-00-00_2021-11-15-00-00-00"; SOURCES={FIRST+".csv":(OPS,"af9b528afffae7ae7a584030c1a8431f107f80647e2d0635a9f077e70cbbdd73"),FIRST+".xml":(OPS,"4443e819fc341c56542497192a0d3e98f2eced436a307befca5caab4fb683f5c"),"maven_orb_updated_nodups.sff":(SFF,"3162a05ad5f9949101575315cf96f0acb914829e5e2a581e713ddda51e8847f0"),"mvn_rec_140921_140928_updated_v05.sff":(SFF,"de79400e5e31de7c95872e8c676618e17ad60c1eba1645d09b2864d9fa052b5b"),"mvn_rec_251205_251210_updated_v03.sff":(SFF,"407009d6116a963a2e6905c94557a1b92b0986d7159d5f70e0cbe8f64581db4d")}
def hashf(p):
 d=hashlib.sha256()
 with p.open("rb") as f:
    for buf in iter(lambda:f.read(4*1024*1024),b""):d.update(buf)
 return d.hexdigest()
def run(fetch):
 P.mkdir(parents=True,exist_ok=True);OUT.mkdir(parents=True,exist_ok=True);records=[]
 for file,(base,expected) in SOURCES.items():
    p=P/file
    if not p.exists():
        if not fetch:raise FileNotFoundError(str(p)+"; run --fetch")
        tmp=p.with_suffix(p.suffix+".partial")
        for j in range(4):
            try:
                with urllib.request.urlopen(base+file,timeout=90) as f,tmp.open("wb") as o:shutil.copyfileobj(f,o,1024**2)
                assert hashf(tmp)==expected;tmp.replace(p);break
            except Exception:
                if j==3:raise
                time.sleep(j+1)
    if hashf(p)!=expected:raise ValueError("source version changed: "+file)
    rec={"file":file,"url":base+file,"bytes":p.stat().st_size,"sha256":expected}
    if file.endswith(".sff"):
        lo="9999";hi="";n=0;other=0;massnonzero=0;prev="";reverse=0
        with p.open() as fp:
            for row in csv.reader(fp,skipinitialspace=True):
                if len(row)<20:continue
                if row[1]!="R":other+=1;continue
                n+=1;lo=min(lo,row[3]);hi=max(hi,row[4]);reverse+=row[4]<prev;prev=row[4];massnonzero+=float(row[6])!=0
        rec.update({"reconstructed_rows":n,"other_records":other,"earliest_accumulation_start_ET":lo,"latest_accumulation_end_ET":hi,"out_of_order_stop_rows":reverse,"nonzero_dmass_records":massnonzero})
    records.append(rec)
 (OUT/"operations_source_manifest.json").write_text(json.dumps({"historical_engineering_inputs":records,"warning":"SFF aggregation is about reported firing intervals, not continuous state or independent orbit data. ET fields are TDB; latest filename is not a coverage proof. SFF DMASS is zero by product design and cannot certify actual current spacecraft mass."},indent=2)+"\n",encoding="utf-8");return records
if __name__=="__main__":
 a=argparse.ArgumentParser();a.add_argument("--fetch",action="store_true");print([(r["file"],r.get("reconstructed_rows")) for r in run(a.parse_args().fetch)])

