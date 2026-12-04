import pandas as pd, numpy as np, socket, sys; socket.setdefaulttimeout(120)
from astroquery.mast import Catalogs
e=pd.read_csv('data/gdr4_exo_cands.csv'); v=pd.read_csv('data/gdr4_vari_transit.csv')
tr=e[e.gaia_candidate_id.str.contains('TROI')].merge(v,on='source_id')
new=tr[tr.known_system.isna() & (tr.comments.fillna('')!='REJECTED')].copy()
print('new TROI w/ solution', len(new))
rows=[]
ids=[str(x) for x in new.source_id]
for i in range(0,len(ids),50):
    for k in range(4):
        try:
            t=Catalogs.query_criteria(catalog='Tic',GAIA=ids[i:i+50]).to_pandas(); break
        except Exception as ex: print('retry',i,repr(ex)[:80],flush=True)
    print(i,len(t),flush=True)
    rows.append(t[['ID','GAIA','ra','dec','Tmag','Teff','rad','mass','d','contratio','objType']])
tic=pd.concat(rows); tic['source_id']=tic.GAIA.astype('int64')
new=new.merge(tic,on='source_id',how='left')
print('with TIC', new.ID.notna().sum())
toi=pd.read_csv('data/toi.csv',comment='#'); ctoi=pd.read_csv('data/ctoi.csv',comment='#')
new['toi']=new.ID.astype(float).isin(toi['TIC ID'].astype(float)); new['ctoi']=new.ID.astype(float).isin(ctoi.iloc[:,0].astype(float))
print('TOI',new.toi.sum(),'CTOI',new.ctoi.sum())
new.to_csv('data/gaia_new_troi.csv',index=False)
