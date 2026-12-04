"""Per-pixel fractional transit depth + difference-image centroid from TESScut.
python pixfrac.py gaia_tess_ctoi_candidates.csv out.jsonl"""
import socket; socket.setdefaulttimeout(240)
import sys, json, io, requests, numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astroquery.mast import Tesscut
from astropy.coordinates import SkyCoord
from astropy.wcs import WCS
from wotan import flatten
from multiprocessing import Pool
U='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
def tsv(q):
    for k in range(3):
        try:
            t=requests.get(U,params=q,timeout=60).text; break
        except Exception: t=''
    L=[l for l in t.splitlines() if l.strip() and not l.startswith('#')]
    return pd.read_csv(io.StringIO('\n'.join([L[0]]+L[3:])),sep='\t') if len(L)>3 else pd.DataFrame()
def star(tic):
    d=tsv({'-source':'IV/39/tic82','TIC':tic,'-out':'TIC,RAJ2000,DEJ2000,Tmag'}); return d.iloc[0]
def nbrs(ra,dec):
    d=tsv({'-source':'IV/39/tic82','-c':f'{ra} {dec}','-c.rs':'150','-out':'TIC,RAJ2000,DEJ2000,Tmag,Disp,_r','-out.max':'300'})
    d['Disp']=d.get('Disp',pd.Series(['']*len(d))).fillna('').astype(str).str.strip()
    return d[(d.Disp!='DUPLICATE')]
def one(row, secs):
    tic=int(row['tic']); P=row['P']; t0=row['epoch_BJD_TDB']-2457000; dur=row['dur_h']/24
    s=star(tic); ra,dec,tm=float(s.RAJ2000),float(s.DEJ2000),float(s.Tmag)
    nb=nbrs(ra,dec); nb=nb[nb.Tmag<tm+5]
    c=SkyCoord(ra,dec,unit='deg'); out={'tic':tic,'sectors':[]}
    panels=[]
    for sec in secs:
        try: h=Tesscut.get_cutouts(coordinates=c,size=11,sector=int(sec))[0]
        except Exception as e: out['sectors'].append({'sec':int(sec),'err':repr(e)[:80]}); continue
        d=h[1].data; w=WCS(h[2].header)
        ok=(d['QUALITY']==0)&np.isfinite(d['TIME'])&np.all(np.isfinite(d['FLUX']),axis=(1,2)); t=d['TIME'][ok]; F=d['FLUX'][ok]
        if len(t)<100: continue
        x=(((t-t0)/P+0.5)%1-0.5)*P; it=abs(x)<dur/2.5; oo=(abs(x)>0.75*dur)&(abs(x)<3*dur)
        if it.sum()<5: out['sectors'].append({'sec':int(sec),'err':'no in-transit'}); continue
        n,ny,nx=F.shape; frac=np.full((ny,nx),np.nan); fe=np.full((ny,nx),np.nan); dfl=np.full((ny,nx),np.nan)
        for i in range(ny):
            for j in range(nx):
                y=F[:,i,j]; base=np.median(y)
                if base<=0: continue
                fl=flatten(t,y,method='biweight',window_length=max(0.5,3*dur)); g=np.isfinite(fl)
                a=fl[it&g]; b=fl[oo&g]
                if len(a)<5 or len(b)<10: continue
                dd=np.median(b)-np.median(a); er=1.25*np.std(b)/np.sqrt(len(a))
                frac[i,j]=dd; fe[i,j]=er; dfl[i,j]=dd*base
        sx,sy=w.all_world2pix([[ra,dec]],0)[0]; ti,tj=int(round(sy)),int(round(sx))
        snr=dfl/ (fe*np.nanmedian(F,axis=0))
        pos=np.where(snr>3, np.clip(dfl,0,None),0)
        if pos.sum()<=0: out['sectors'].append({'sec':int(sec),'err':'no signal pixels'}); continue
        yy,xx=np.indices(pos.shape); cx,cy=(pos*xx).sum()/pos.sum(),(pos*yy).sum()/pos.sum()
        off=float(np.hypot(cx-sx,cy-sy)*21)
        # brightest-signal pixel and fractional depth at each neighbour's pixel
        px,py=w.all_world2pix(nb[['RAJ2000','DEJ2000']].values,0).T
        nbres=[]
        for r_,X,Y in zip(nb.itertuples(),px,py):
            i,j=int(round(Y)),int(round(X))
            if 0<=i<ny and 0<=j<nx and np.isfinite(frac[i,j]): nbres.append((int(r_.TIC),float(r_.Tmag),float(r_._6) if hasattr(r_,'_6') else float(getattr(r_,'_r',0)),i,j,float(frac[i,j]*1e6),float(fe[i,j]*1e6)))
        # max fractional depth among pixels with decent flux & signal
        good=np.isfinite(frac)&(snr>3)
        mi=np.unravel_index(np.nanargmax(np.where(good,frac,-1)),frac.shape) if good.any() else (ti,tj)
        rec=dict(sec=int(sec),off_arcsec=off,frac_target=float(frac[ti,tj]*1e6) if 0<=ti<ny and 0<=tj<nx else None,
                 fe_target=float(fe[ti,tj]*1e6) if 0<=ti<ny and 0<=tj<nx else None,
                 maxfrac_pix=[int(mi[0]),int(mi[1])],maxfrac=float(frac[mi]*1e6),maxfrac_err=float(fe[mi]*1e6),target_pix=[ti,tj],
                 pix_dist_max_from_target=float(np.hypot(mi[0]-sy,mi[1]-sx)))
        # which stars sit in the max-frac pixel
        rec['stars_in_maxpix']=[(a,b) for a,b,_,i,j,_,_ in nbres if (i,j)==tuple(mi)]
        out['sectors'].append(rec); panels.append((sec,dfl,frac,snr,px,py,nb.Tmag.values,sx,sy,cx,cy))
    if panels:
        fig,ax=plt.subplots(2,len(panels),figsize=(4.3*len(panels),8.4),squeeze=False)
        for k,(sec,dfl,frac,snr,px,py,tms,sx,sy,cx,cy) in enumerate(panels):
            for rr,img,lab in [(0,dfl,'diff image (out-in)'),(1,np.where(snr>3,frac*1e6,np.nan),'frac depth ppm (SNR>3 px)')]:
                a=ax[rr,k]; im=a.imshow(img,origin='lower',cmap='viridis'); plt.colorbar(im,ax=a,fraction=0.046)
                a.scatter(px,py,s=np.clip(80*10**(-0.4*(tms-tms.min())),6,80),facecolors='none',edgecolors='r')
                a.plot(sx,sy,'w*',ms=14); a.plot(cx,cy,'mx',ms=10,mew=3); a.set_xlim(-.5,10.5); a.set_ylim(-.5,10.5); a.set_title(f'TIC {tic} S{sec} {lab}',fontsize=8)
        plt.tight_layout(); plt.savefig(f'pix/TIC{tic}.png',dpi=70); plt.close()
    return out
def go(r):
    try: return one(r,r['secs'])
    except Exception as e: return {'tic':int(r['tic']),'err':repr(e)[:150]}
if __name__=='__main__':
    c=pd.read_csv(sys.argv[1]); R={json.loads(l)['tic']:json.loads(l) for l in open('gaia_tess.jsonl')}
    rows=c.to_dict('records'); NS=sys.argv[3] if len(sys.argv)>3 else 3
    EX={}
    try:
        for l in open(sys.argv[4]): o=json.loads(l); EX[o['tic']]=[x['sec'] for x in o.get('sectors',[])]
    except Exception: pass
    for r in rows: r['secs']=[x for x in sorted(set(R[int(r['tic'])]['sectors'])) if x not in (EX.get(int(r['tic']),[]))][-int(NS):]
    with Pool(4) as ex, open(sys.argv[2],'w') as fh:
        for o in ex.imap_unordered(go,rows): fh.write(json.dumps(o)+'\n'); fh.flush(); print(json.dumps(o)[:600],flush=True)
