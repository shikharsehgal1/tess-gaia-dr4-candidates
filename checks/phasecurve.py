"""Ellipsoidal / beaming / reflection amplitudes from TESS out-of-transit light curves."""
import sys, json, numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
sys.path.insert(0, '.')
from multiprocessing import Pool
from wotan import flatten
import gaia_tess as G
Gc=6.674e-11; Ms=1.989e30; MJ=1.898e27; Rs=6.957e8; c=2.998e8
def one(r):
    tic=int(r['tic']); P=r['P']; t0=r['T0_BJD']-2457000; T14=r['T14_h']/24
    try:
        T,F=[],[]
        # NOTE: all 7 targets have QLP FFI data only (raw SAP flux); amplitudes are systematics-limited
        for u in G.uris(tic):
            try: t,f,s=G.load(u); T.append(t); F.append(f)
            except Exception: pass
        t=np.concatenate(T); f=np.concatenate(F); o=np.argsort(t); t,f=t[o],f[o]
        ph=((t-t0)/P)%1
        intr=np.minimum(ph,1-ph)*P<0.75*T14
        sec=np.abs(ph-0.5)*P<0.75*T14
        w=max(3*P,3.0)
        trend=flatten(t,np.where(intr|sec,np.nan,f),method='biweight',window_length=w,return_trend=True,break_tolerance=0.5)[1]
        y=f/trend-1; ok=np.isfinite(y)&~intr&~sec
        t,y,ph=t[ok],y[ok],ph[ok]
        mad=1.4826*np.median(np.abs(y-np.median(y))); k=np.abs(y-np.median(y))<5*mad; t,y,ph=t[k],y[k],ph[k]
        X=np.c_[np.ones_like(ph),-np.cos(4*np.pi*ph),np.sin(2*np.pi*ph),-np.cos(2*np.pi*ph)]
        beta,res,_,_=np.linalg.lstsq(X,y,rcond=None)
        resid=y-X@beta
        # red-noise inflation: binned rms at ~1 h vs white expectation
        nb=max(2,int(round(1/24/np.median(np.diff(t)))))
        nbin=len(resid)//nb; rb=resid[:nbin*nb].reshape(nbin,nb).mean(1)
        beta_r=max(1.0,np.std(rb)/(np.std(resid)/np.sqrt(nb)))
        cov=np.linalg.inv(X.T@X)*np.var(resid)*beta_r**2; e=np.sqrt(np.diag(cov))
        M=np.clip(r['Rad'],0.8,2.0); R=r['Rad']
        a=(Gc*M*Ms*(P*86400)**2/(4*np.pi**2))**(1/3)
        def exp(mc):
            K=(2*np.pi*Gc/(P*86400))**(1/3)*mc/((M*Ms+mc)**(2/3))
            return 1.2*(mc/(M*Ms))*(R*Rs/a)**3*1e6, 4*K/c*1e6
        e13=exp(13*MJ); e01=exp(0.1*Ms); e02=exp(0.2*Ms)
        return dict(tic=tic,P=P,n=int(len(y)),beta_red=float(beta_r),A_ell=float(beta[1]*1e6),A_ell_err=float(e[1]*1e6),
                    A_beam=float(beta[2]*1e6),A_beam_err=float(e[2]*1e6),A_refl=float(beta[3]*1e6),A_refl_err=float(e[3]*1e6),
                    ell_exp_13MJ=e13[0],ell_exp_01Msun=e01[0],ell_exp_02Msun=e02[0],beam_exp_01Msun=e01[1])
    except Exception as ex: return dict(tic=tic,err=repr(ex)[:120])
if __name__=='__main__':
    m=pd.read_csv('submission/tierA_candidates_full.csv')
    with Pool(5) as p: R=p.map(one,m.to_dict('records'))
    d=pd.DataFrame(R); d.to_csv('checks/phasecurve.csv',index=False)
    d['ell_sig']=d.A_ell/d.A_ell_err
    d['ell_2sig_upper']=np.clip(d.A_ell,0,None)+2*d.A_ell_err
    d['verdict']=np.where(d.ell_sig>3,'FLAG: ellipsoidal detected',np.where(d.ell_2sig_upper<d.ell_exp_01Msun,'PASS: excludes 0.1 Msun','not constraining'))
    pd.set_option('display.width',300); d.to_csv('checks/phasecurve.csv',index=False)
    print(d[['tic','P','n','beta_red','A_ell','A_ell_err','ell_sig','ell_exp_13MJ','ell_exp_01Msun','ell_exp_02Msun','A_beam','A_beam_err','A_refl','A_refl_err','verdict']].round(1).to_string(index=False))
