import pandas as pd, numpy as np, requests, io
from concurrent.futures import ThreadPoolExecutor
e=pd.read_csv('data/gdr4_exo_cands.csv'); v=pd.read_csv('data/gdr4_vari_transit.csv')
tr=e[e.gaia_candidate_id.str.contains('TROI')].merge(v,on='source_id')
new=tr[tr.known_system.isna() & (tr.comments.fillna('')!='REJECTED')].copy()
U='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
def tsv(q):
    for k in range(4):
        try:
            r=requests.get(U,params=q,timeout=60); r.raise_for_status(); break
        except Exception: r=None
    if r is None: return None
    L=[l for l in r.text.splitlines() if l.strip() and not l.startswith('#')]
    if len(L)<4: return None
    return pd.read_csv(io.StringIO('\n'.join([L[0]]+L[3:])),sep='\t')
def one(sid):
    g=tsv({'-source':'I/355/gaiadr3','-out':'Source,RAJ2000,DEJ2000,Gmag,BP-RP,Plx,RUWE','Source':str(sid)})
    if g is None: return {'source_id':sid}
    g=g.iloc[0]; out={'source_id':sid,'ra':g.RAJ2000,'dec':g.DEJ2000,'G':g.Gmag,'bprp':g['BP-RP'],'plx':g.Plx,'ruwe':g.RUWE}
    t=tsv({'-source':'IV/39/tic82','-c':f'{g.RAJ2000} {g.DEJ2000}','-c.rs':'4','-out':'TIC,Tmag,Teff,Rad,Dist,_r','-sort':'_r','-out.max':'3'})
    if t is not None:
        t=t.iloc[0]; out.update(TIC=int(t.TIC),Tmag=t.Tmag,Teff=t.Teff,Rad=t.Rad,Dist=t.Dist,r_tic=t._r)
    return out
with ThreadPoolExecutor(8) as ex: res=list(ex.map(one,new.source_id))
new=new.merge(pd.DataFrame(res),on='source_id',how='left')
print('with coords',new.ra.notna().sum(),'with TIC', new.TIC.notna().sum(), 'of', len(new))
toi=pd.read_csv('data/toi.csv',comment='#'); ctoi=pd.read_csv('data/ctoi.csv',comment='#')
new['toi']=new.TIC.astype(float).isin(toi['TIC ID'].astype(float)); new['ctoi']=new.TIC.astype(float).isin(ctoi.iloc[:,0].astype(float))
print('TOI',new.toi.sum(),'CTOI',new.ctoi.sum())
new.to_csv('data/gaia_new_troi.csv',index=False)
