"""Single positive SRP-scale sensitivity using only the first operational week."""
from reconstruct import *
def fit(root,raw,out):
    paths(root);sp=init_spice(root,raw);cfg=load(out/"calibration.json")
    aa=cfg["anchor_et"];m=cfg["anchor_state_mass"][-1];y=np.array(cfg["anchor_state_mass"][:6]);jd0=2451545.+aa/DAY
    # Use 4-hour checks at high altitude to avoid inserting an apsidal timing bias.
    times=np.arange(4*3600,7*DAY+1,4*3600)
    ref=sp.spkezr("-248",aa+times,"J2000","NONE","299")[0]
    valid=np.linalg.norm(ref[:,:3],axis=1)>2*R
    fit_t=times[valid];obs=ref[valid,:3]
    with ExitStack() as stack:
        fm=force(root,stack,jd0,jd0+8)
        def model(cr):
            fm.sc.cr=cr
            def rhs(t,s):return np.r_[s[3:],fm.acceleration(jd0+t/DAY,s[:3],s[3:],m)]
            h=solve_ivp(rhs,(0,7*DAY),y,method="DOP853",t_eval=fit_t,rtol=1e-12,atol=[2e-10]*3+[3e-14]*3,max_step=1200.)
            if not h.success:raise ValueError(h.message)
            return h.y[:3].T
        cr0=1.35
        pos=model(cr0);sens=(model(cr0+.1)-model(cr0-.1))/.2
        offsets=obs-pos
        def est(ix):return cr0+float(np.sum(offsets[ix]*sens[ix])/np.sum(sens[ix]**2))
        idx=np.arange(len(fit_t))
        fitted=est(idx);pars=[est(idx[fit_t<=4*DAY]),est(idx[fit_t>4*DAY])]
        return dict(parameter="effective radiation coefficient at fixed 10.5 m2; no state adjustment",original_cr=cr0,fit_cr=fitted,half_window_cr=pars,fit_epochs=int(valid.sum()),start_utc=ANCHOR+"Z",end_utc="2006-05-14T00:00:00Z",procedure="1D finite-difference position sensitivity, delta Cr 0.1, 4-hour epochs with r >2*Venus radius; May 7 state fixed. Coefficient must be identifiable and physically credible, not a hidden acceleration.",nominal_fit_rmse_km=float(np.sqrt(np.mean(np.sum(offsets**2,axis=1)))),linearized_fit_rmse_km=float(np.sqrt(np.mean(np.sum((offsets-(fitted-cr0)*sens)**2,axis=1)))))
if __name__=="__main__":
    a=argparse.ArgumentParser();a.add_argument("--raw-orvm",type=Path,required=True);a.add_argument("--root",type=Path,default=Path.cwd());a.add_argument("--out",type=Path,default=Path(__file__).resolve().parent);q=a.parse_args();cs=fit(q.root.resolve(),q.raw_orvm.resolve(),q.out.resolve());print(json.dumps(cs,indent=2))
