"""Read-only SHA256 check of original MAVEN NAV and engineering inputs against the delivered manifests.
Run before regenerating the reference manifests; source drift must not be silently accepted.
"""
import hashlib,json
from pathlib import Path
from maven_full_nav_fetch import OUT,CACHE
from maven_full_ops_inputs import P
def verify():
 def read(n):return json.loads((OUT/n).read_bytes())
 def digest(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for c in iter(lambda:f.read(1024*1024),b""):h.update(c)
    return h.hexdigest()
 q=read("reference_coverage.json");s=read("operations_source_manifest.json");items=[]
 for x in q["sources"]:items.extend([(CACHE/x["file"],x["sha256"]),(CACHE/(x["file"]+".lbl"),x["label_sha256"])])
 items.extend((CACHE/x["name"],x["sha256"]) for x in q["support_kernels"])
 items.extend((P/x["file"],x["sha256"]) for x in s["historical_engineering_inputs"])
 for p,g in items:
    if digest(p)!=g:raise ValueError(f"Source changed: {p.name}. Stop and investigate before regenerating a manifest.")
 print("Verified",len(items),"source files byte-for-byte")
if __name__=="__main__":verify()

