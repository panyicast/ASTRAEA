"""Diagnose, do not fit or inject, the pre-PRM archival acceleration features."""
import os
import numpy as np
import maven_staged_orbits as s
from maven_staged_products import dump
m=s.m
def main():
    os.chdir(m.ROOT);s.inputs(False);fm=s.Dynamics();out=[]
    for iso in ["2014-09-24T23:59:56Z","2014-09-26T10:51:14Z"]:
        c=s.sec(iso);tt=c+np.arange(-1800.,1800.,2.);d=[]
        for t in tt:
            y=m.nav(t);d.append(m.nav(t+1)[3:]-m.nav(t-1)[3:]-2*fm.acceleration(m.jd(t),y[:3],y[3:],1400))
        a=np.array(d);i=int(np.argmax(np.linalg.norm(a,axis=1)));center=tt[i]
        # Compare integrals rather than derivatives at just one instant.
        windows={}
        for w in (4,10,30):
            g=center+np.arange(-w,w+.1,.25);grav=np.stack([fm.acceleration(m.jd(t),(y:=m.nav(t))[:3],y[3:],1400) for t in g]);dv=(m.nav(g[-1])[3:]-m.nav(g[0])[3:]-np.trapezoid(grav,g,axis=0))*1000
            windows[str(2*w)]={"effective_unmodeled_dv_vector_ms":dv.tolist(),"norm_ms":m.norm(dv)}
        out.append({"peri_utc":iso,"window_half_width_s":1800.,"largest_two_second_bin_utc":m.utc(center),"largest_two_second_delta_ms":float(np.max(np.linalg.norm(a,axis=1))*1000),"centered_duration_s_sensitivity":windows})
    dump(s.OUT/"PRM"/"archived_preanchor_feature.json",{"method":"Central differencing actual spacecraft kernel minus the 40x40 force model; integrates vector over separate windows. Diagnostic only; no state/force change.","evidence_limit":"Near Sep26 periapsis a localized non-gravitational-or-OD feature is present. The kernel alone does not identify flight hardware activity vs reconstruction artifacts; without separate execution/OD evidence DO NOT invent a burn or claim unique cause.","observations":out})
    print(out)
if __name__=="__main__":main()

