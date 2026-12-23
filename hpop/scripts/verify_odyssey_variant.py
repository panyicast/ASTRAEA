"""Independent gate on delivered CSV/OEM, matched holdouts, telemetry caveats and joins. No dynamics solver import."""
from pathlib import Path
import csv,hashlib,json,argparse
import numpy as np
from scipy.interpolate import CubicHermiteSpline
def run(root,out):
    def read(p):return json.loads(p.read_text("utf8"))
    def raw(p):
        return np.array([[float(v[0]),*map(float,v[2:8])] for v in csv.reader(p.read_text("utf8").split("$$SOE")[1].split("$$EOE")[0].strip().splitlines())])
    s=read(out/'MARS_ODYSSEY_cruise_summary.json'); a=read(out/'MARS_ODYSSEY_capture_summary.json'); checks=read(out/'MARS_ODYSSEY_variant_checks.json')
    cf=out/'MARS_ODYSSEY_reference_conditioned.csv'
    with cf.open(encoding="utf8",newline="") as f:rows=list(csv.DictReader(f))
    jd=np.array([float(x['jd_tdb']) for x in rows]);m=np.array([float(x['mass_kg']) for x in rows]);assert (np.diff(jd)>0).all() and m.min()>376.3 and np.max(np.diff(m))<1e-7
    assert len(s['maneuvers'])==4 and all(x['duration_s']>0 and x['model_propellant_kg']>0 for x in s['maneuvers'])
    assert checks['model_join']['position_jump_km']<1e-5 and checks['model_join']['velocity_jump_ms']<1e-5 and checks['model_join']['mass_jump_kg']==0
    rp=root/'hpop/data/flight_ephem/mars_odyssey'
    validation={}
    for label,file,frame,idx,display in [('cruise','horizons_helio_cruise_12h.txt','helio',s['calibration_indices'],s['metrics']['model_same_holdouts']),
                                    ('arrival','horizons_mars_arr_1h.txt','mci',a['calibration_indices']+a['excluded_upstream_cruise_calibration_indices'],a['same_holdout_model'])]:
        ref=raw(rp/file)
        times=(jd-jd[0])*86400;tref=(ref[:,0]-jd[0])*86400
        y=np.array([[float(r[c+'_'+frame+'_km']) for c in 'xyz']+[float(r['v'+c+'_'+frame+'_kms']) for c in 'xyz'] for r in rows])
        sp=CubicHermiteSpline(times,y[:,:3],y[:,3:]);q=np.ones(len(ref),bool);q[idx]=False
        delta=np.c_[sp(tref[q]),sp(tref[q],1)]-ref[q,1:]
        nr=np.linalg.norm(delta[:,:3],axis=1);nv=np.linalg.norm(delta[:,3:],axis=1)*1000
        val=dict(n=int(q.sum()),position_rmse_km=float(np.mean(nr**2)**.5),velocity_rmse_ms=float(np.mean(nv**2)**.5))
        assert val['n']==display['n']
        # Standard CSV has nine decimal places and frame transforms use the exact DE440s centers.
        assert abs(val['position_rmse_km']-display['position_rmse_km'])<0.02,(label,val,display)
        assert abs(val['velocity_rmse_ms']-display['velocity_rmse_ms'])<0.02,(label,val,display)
        validation[label]=val
    oem=(out/'MARS_ODYSSEY_reference_conditioned.oem').read_text("utf8")
    assert oem.count('META_START')==2 and 'CENTER_NAME = MARS' in oem and 'CENTER_NAME = SUN' in oem
    print(json.dumps({'status':'PASS','rows':len(jd),'cadence_days_span':float(jd[-1]-jd[0]),'independent_csv_holdouts':validation,'sha256':hashlib.sha256(cf.read_bytes()).hexdigest()},indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,default=Path(__file__).resolve().parents[2]);p.add_argument('--out',type=Path,required=True);v=p.parse_args();run(v.root,v.out)

