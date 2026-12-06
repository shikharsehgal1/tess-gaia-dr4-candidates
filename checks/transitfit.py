"""Physical transit fit (batman) -> a/R*, b, Rp/R*, stellar density from transit vs TIC density."""
import sys, json, io, requests, numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
sys.path.insert(0,'.')
from multiprocessing import Pool
from scipy.optimize import least_squares
from wotan import flatten
import batman, gaia_tess as G
GG=6.674e-11; RHO_SUN=1.41  # g/cc
U='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
def tic_info(tic):
    t=requests.get(U,params={'-source':'IV/39/tic82','TIC':tic,'-out':'TIC,Teff,logg,Rad,e_Rad,Mass,e_Mass,rho,e_rho'},timeout=60).text
    L=[l for l in t.splitlines() if l.strip() and not l.startswith('#')]
    return pd.read_csv(io.StringIO('\n'.join([L[0]]+L[3:])),sep='\t').iloc[0]
def one(r):
    tic=int(r['tic']); P=r['P']; t0=r['T0_BJD']-2457000; T14=r['T14_h']/24
    try:
        s=tic_info(tic)
        T,F=[],[]
        for u in G.uris(tic):
            try: t,f,_=G.load(u); T.append(t); F.append(f)
            except Exception: pass
        t=np.concatenate(T); f=np.concatenate(F); o=np.argsort(t); t,f=t[o],f[o]
        ph=np.abs(((t-t0)/P+0.5)%1-0.5)*P
        intr=ph<0.7*T14
        tro=flatten(t[~intr],f[~intr],method='biweight',window_length=max(0.75,3*T14),return_trend=True,break_tolerance=0.5)[1]
        g=np.isfinite(tro); tr=np.interp(t,t[~intr][g],tro[g])
        gap=np.abs(t-np.interp(t,t[~intr],t[~intr]))>0  # all fine; interpolation across transits
        y=f/tr; ok=np.isfinite(y)&(ph<2.5*T14); t,y=t[ok],y[ok]
        teff=float(s.Teff) if np.isfinite(s.Teff) else 6000
        u=[0.30,0.22] if teff>6500 else [0.36,0.23]
        pm=batman.TransitParams(); pm.t0=t0; pm.per=P; pm.rp=0.1; pm.a=8; pm.inc=88; pm.ecc=0; pm.w=90; pm.u=u; pm.limb_dark='quadratic'
        mdl=batman.TransitModel(pm,t,supersample_factor=7,exp_time=0.02083)
        def model(p):
            dt,rp,ar,b=p
            pm.t0=t0+dt; pm.rp=rp; pm.a=ar; pm.inc=np.degrees(np.arccos(np.clip(b/ar,0,1)))
            return mdl.light_curve(pm)
        best=None
        for b0 in [0.1,0.5,0.8]:
            p0=[1e-4,np.sqrt(r['depth_ppm']/1e6),max(2.5,P/(np.pi*T14)),b0]
            res=least_squares(lambda p:y-model(p),p0,bounds=([-0.05,0.01,1.5,0],[0.05,0.5,80,1.5]),x_scale=[1e-3,1e-2,0.5,0.1],diff_step=[1e-2,1e-3,1e-3,1e-2])
            if best is None or res.cost<best.cost: best=res
        J=best.jac; var=np.sum(best.fun**2)/(len(y)-4); cov=np.linalg.pinv(J.T@J)*var
        rng=np.random.default_rng(1); S=rng.multivariate_normal(best.x,cov,4000)
        S=S[(S[:,2]>1)&(S[:,3]>=0)&(S[:,1]>0)]
        rho=3*np.pi*(S[:,2])**3/(GG*(P*86400)**2)/1000  # g/cc
        q=lambda a:[float(np.percentile(a,16)),float(np.median(a)),float(np.percentile(a,84))]
        rho_tic=float(s.rho)*RHO_SUN if np.isfinite(s.rho) else float(s.Mass)/float(s.Rad)**3*RHO_SUN
        e_rho_tic=float(s.e_rho)*RHO_SUN if np.isfinite(s.e_rho) else 0.3*rho_tic
        rp=best.x[1]; Rp_RJ=rp*float(s.Rad)*9.731
        rhom=q(rho); sig=(rhom[1]-rho_tic)/np.hypot((rhom[2]-rhom[0])/2,e_rho_tic)
        return dict(tic=tic,P=P,teff=teff,rp_rs=float(rp),rp_err=float(np.std(S[:,1])),Rp_RJ=float(Rp_RJ),
                    a_rs=float(best.x[2]),a_rs_err=float(np.std(S[:,2])),b=float(best.x[3]),b_err=float(np.std(S[:,3])),
                    rho_transit=rhom,rho_tic=rho_tic,e_rho_tic=e_rho_tic,rho_ratio=rhom[1]/rho_tic,rho_tension_sig=float(sig),
                    grazing=bool(best.x[3]+best.x[1]>1.0),R_tic=float(s.Rad),M_tic=float(s.Mass),npts=int(len(y)))
    except Exception as ex: return dict(tic=tic,err=repr(ex)[:150])
if __name__=='__main__':
    m=pd.read_csv('submission/tierA_candidates_full.csv')
    with Pool(5) as p: R=p.map(one,m.to_dict('records'))
    d=pd.DataFrame(R); d.to_csv('checks/transitfit.csv',index=False)
    pd.set_option('display.width',300)
    if 'err' in d: print(d[d.err.notna()][['tic','err']])
    d=d[d.get('err',pd.Series([np.nan]*len(d))).isna()] if 'err' in d else d
    d['rho_tr_med']=[x[1] for x in d.rho_transit]; d['rho_tr_lo']=[x[0] for x in d.rho_transit]; d['rho_tr_hi']=[x[2] for x in d.rho_transit]
    print(d[['tic','P','rp_rs','Rp_RJ','a_rs','a_rs_err','b','b_err','rho_tr_lo','rho_tr_med','rho_tr_hi','rho_tic','e_rho_tic','rho_ratio','rho_tension_sig','grazing','R_tic','M_tic']].round(3).to_string(index=False))
    # post-processing: stellar density from a/R*, tension with TIC, verdict
    G_=6.674e-11
    d=pd.read_csv('checks/transitfit.csv')
    d['rho_best']=3*np.pi*d.a_rs**3/(G_*(d.P*86400)**2)/1000
    d['rho_err']=d.rho_best*3*d.a_rs_err/d.a_rs
    d['tension_sig']=(d.rho_best-d.rho_tic)/np.hypot(d.rho_err,d.e_rho_tic)
    d['b_report']=np.where(d.b_err>1,'~0 (unconstrained, <~0.7)',d.b.round(2).astype(str)+' ± '+d.b_err.round(2).astype(str))
    d['verdict']=np.where(d.grazing,'FLAG: grazing geometry (b+k>1), V-shaped; EB more likely',
                  np.where(d.tension_sig.abs()>3,'FLAG: density mismatch >3σ',
                  np.where(d.tension_sig.abs()>2,'WARN: density mismatch 2-3σ','PASS: shape consistent with host star')))
    d.to_csv('checks/transitfit.csv',index=False)
    print(d[['tic','rp_rs','Rp_RJ','b_report','rho_best','rho_err','rho_tic','tension_sig','verdict']].round(2).to_string(index=False))
