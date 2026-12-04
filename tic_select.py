import pandas as pd, numpy as np, warnings; warnings.filterwarnings('ignore')
from astroquery.mast import Catalogs
rows=[]
for s in range(96,102):
    d=pd.read_csv(f'data/s{s}.csv',comment='#'); d['sector']=s; rows.append(d)
t=pd.concat(rows)
g=t.groupby('TICID').agg(nsec=('sector','nunique'),secs=('sector',lambda x:','.join(map(str,sorted(set(x))))),Tmag=('Tmag','first')).reset_index()
toi=pd.read_csv('data/toi.csv'); ctoi=pd.read_csv('data/ctoi.csv')
known=set(toi['TIC ID'].astype(int))|set(ctoi['TIC ID'].astype(int))
g=g[~g.TICID.isin(known)]
print('unique non-TOI targets',len(g))
out=[]
ids=g.TICID.tolist()
for i in range(0,len(ids),500):
    r=Catalogs.query_criteria(catalog='Tic',ID=[str(x) for x in ids[i:i+500]]).to_pandas()
    out.append(r[['ID','Teff','rad','mass','d','Tmag','ra','dec','objType','lumclass','contratio']])
tic=pd.concat(out); tic['ID']=tic.ID.astype(int)
m=g.merge(tic,left_on='TICID',right_on='ID')
m.to_csv('data/targets_all.csv',index=False)
sel=m[(m.Teff<4300)&(m.d<80)&(m.rad<0.8)&(m.objType=='STAR')]
sel=sel.sort_values('d'); sel.to_csv('data/targets_cool.csv',index=False)
print('cool nearby non-TOI',len(sel)); print(sel.head(10))
