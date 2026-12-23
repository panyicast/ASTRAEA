"""Extra source provenance and sensitivity audit; not a second trajectory product."""
import argparse
from reconstruct import *
from scipy.interpolate import CubicHermiteSpline
def main():
    pa=argparse.ArgumentParser();pa.add_argument("--root",type=Path,default=Path.cwd());pa.add_argument("--out",type=Path,default=Path(__file__).resolve().parent);pa.add_argument("--raw-orvm",type=Path,required=True);args=pa.parse_args()
    root=args.root.resolve();out=args.out.resolve();raw=args.raw_orvm.resolve();paths(root)
    sp=init_spice(root,raw)
    h=root/"hpop/data/flight_ephem/venus_express/horizons_vex_ext_5d.txt";txt=h.read_text(encoding="utf8")
    for term in ("(-248) {source: VEX_merged}","Venus (299)","GEOMETRIC cartesian states","Reference frame : ICRF","JDTDB","Output units    : KM-S"):
        if term not in txt:raise ValueError("Unexpected Horizons file: "+term)
    rows=list(csv.reader(txt.split("$$SOE",1)[1].split("$$EOE",1)[0].strip().splitlines()))
    t=np.array([(float(q[0])-2451545.)*DAY for q in rows]);y=np.array([[float(v) for v in q[2:8]] for q in rows])
    clip=t<=sp.str2et("2014-12-04T00:00:00");x=sp.spkezr("-248",t[clip],"J2000","NONE","299")[0]
    a,b=sample_model(out);md=CubicHermiteSpline(a,b[:,:3],b[:,3:6],extrapolate=False)
    good=(t>=a[0])&(t<=a[-1])
    z=t[good];pred=np.c_[md(z),md(z,1)]
    dv=x-y[clip];delta=stats(dv);model=stats(pred-y[good]);ids=np.argsort(np.linalg.norm(dv[:,:3],axis=1))[-5:][::-1]; top=[dict(utc=sp.et2utc(t[clip][i],"ISOC",3)+"Z",km=np.linalg.norm(dv[i,:3]),ms=1000*np.linalg.norm(dv[i,3:])) for i in ids]
    dump(out/"source_crosscheck.json",dict(description="JPL Horizons identified VEX spacecraft -248 / Venus 299 / geometric ICRF / JD TDB / km-s. VEX_merged may share reconstructed inputs; not independent radio tracking. Model is interpolated only inside its grid for this comparison.",horizons_source_file=h.name,horizons_hash=sha(h),orvm_minus_horizons_through_last_tracking_date=delta,partial_model_minus_horizons=model,five_largest_orvm_horizons_differences=top,orvm_reference_url=ORVM_URL))
    sp.kclear();print(delta,model)
if __name__=="__main__":main()


