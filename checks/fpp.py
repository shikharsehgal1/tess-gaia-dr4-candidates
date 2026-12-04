"""TRICERATOPS FPP/NFPP for the candidates. python checks/fpp.py [tic ...]"""
import socket; socket.setdefaulttimeout(300)
import sys, json, numpy as np, pandas as pd, warnings, os; warnings.filterwarnings('ignore')
sys.path.insert(0,'.')
import triceratops.triceratops as tr
from wotan import flatten
import gaia_tess as G
CACHE='/private/tmp/claude-501/-Users-shikharsehgal/9314d467-7cfb-4b6b-af5c-6889cd84865d/scratchpad/lkcache'
os.makedirs(CACHE,exist_ok=True)
m=pd.read_csv('submission/tierA_candidates_full.csv').set_index('tic')
R={json.loads(l)['tic']:json.loads(l) for l in open('gaia_tess.jsonl')}
tics=[int(x) for x in sys.argv[1:]] or list(m.index)
for tic in tics:
    r=m.loc[tic]; P=r.P; t0=r.T0_BJD-2457000; T14=r.T14_h/24
    try:
        secs=np.array(sorted(set(R[tic]['sectors']))[-2:])
        tg=tr.target(ID=tic,sectors=secs,search_radius=10,lightkurve_cache_dir=CACHE)
        aps=[]
        for pc in tg.pix_coords:
            c0,r0=int(round(pc[0,0])),int(round(pc[0,1]))
            aps.append(np.array([[c0+i,r0+j] for i in (-1,0,1) for j in (-1,0,1)]))
        tg.calc_depths(tdepth=r.depth_ppm/1e6,all_ap_pixels=aps)
        # light curve folded
        T,F=[],[]
        for u in G.uris(tic):
            try: t,f,_=G.load(u); T.append(t); F.append(f)
            except Exception: pass
        t=np.concatenate(T); f=np.concatenate(F); o=np.argsort(t); t,f=t[o],f[o]
        x=((t-t0)/P+0.5)%1*P-0.5*P; intr=np.abs(x)<0.7*T14
        tro=flatten(t[~intr],f[~intr],method='biweight',window_length=max(0.75,3*T14),return_trend=True,break_tolerance=0.5)[1]
        g=np.isfinite(tro); y=f/np.interp(t,t[~intr][g],tro[g])
        w=np.abs(x)<2.5*T14; x,y=x[w],y[w]
        # bin in phase to ~10 min
        bw=10/1440; b=np.floor((x-x.min())/bw).astype(int); ub,inv,cnt=np.unique(b,return_inverse=True,return_counts=True)
        xb=np.bincount(inv,x)/cnt; yb=np.bincount(inv,y)/cnt; k=cnt>=3; xb,yb,cnt=xb[k],yb[k],cnt[k]
        oot=np.abs(xb)>0.6*T14; err=float(np.std(yb[oot]))
        tg.calc_probs(time=xb,flux_0=yb,flux_err_0=err,P_orb=float(P),N=300000,parallel=True,verbose=0,exptime=0.02083)
        df=tg.probs
        top=df.sort_values('prob',ascending=False).head(4)[['ID','scenario','prob']].values.tolist()
        out=dict(tic=tic,FPP=float(tg.FPP),NFPP=float(tg.NFPP),sectors=secs.tolist(),n_nearby=int(len(tg.stars)),top=[[int(a),b,float(c)] for a,b,c in top])
        df.to_csv(f'checks/fpp_probs_TIC{tic}.csv',index=False)
        # Gaia-informed run: Gaia DR4 detects the transit on-target with ~0.1" PSF, and TESScut per-pixel test is on-target,
        # so drop resolved neighbours beyond 2.5" (unresolved companions/background still modelled via PTP/PEB/STP/SEB/DTP/DEB/BTP/BEB).
        sepcol=[c for c in tg.stars.columns if c.startswith('sep')][0]
        drop=tg.stars.ID[(tg.stars[sepcol]>2.5)].values
        tg.remove_star(drop); tg.calc_depths(tdepth=r.depth_ppm/1e6,all_ap_pixels=aps)
        tg.calc_probs(time=xb,flux_0=yb,flux_err_0=err,P_orb=float(P),N=300000,parallel=True,verbose=0,exptime=0.02083)
        top2=tg.probs.sort_values('prob',ascending=False).head(4)[['ID','scenario','prob']].values.tolist()
        out.update(FPP_gaia=float(tg.FPP),NFPP_gaia=float(tg.NFPP),n_kept=int(len(tg.stars)),top_gaia=[[int(a),b,float(c)] for a,b,c in top2])
        tg.probs.to_csv(f'checks/fpp_probs_gaia_TIC{tic}.csv',index=False)
    except Exception as ex:
        import traceback; traceback.print_exc(); out=dict(tic=tic,err=repr(ex)[:200])
    print(json.dumps(out),flush=True)
    with open('checks/fpp.jsonl','a') as fh: fh.write(json.dumps(out)+'\n')
