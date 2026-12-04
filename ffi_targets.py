import pandas as pd, numpy as np, warnings; warnings.filterwarnings('ignore')
from astroquery.mast import Catalogs
parts=[]
for lo,hi in [(0,20),(20,30),(30,40),(40,50),(50,60)]:
    for tlo,thi in [(2300,3200),(3200,3600),(3600,4000)]:
        r=Catalogs.query_criteria(catalog='Tic',d=[lo,hi],Teff=[tlo,thi],objType='STAR',lumclass='DWARF').to_pandas()
        print(lo,hi,tlo,thi,len(r),flush=True)
        parts.append(r[['ID','ra','dec','Tmag','Teff','rad','mass','d','contratio','GAIA']])
t=pd.concat(parts).drop_duplicates('ID'); t['ID']=t.ID.astype(int)
toi=pd.read_csv('data/toi.csv'); ctoi=pd.read_csv('data/ctoi.csv')
known=set(toi['TIC ID'].astype(int))|set(ctoi['TIC ID'].astype(int))
t=t[~t.ID.isin(known)&(t.Tmag<14.5)]
t.to_csv('data/ffi_pool.csv',index=False); print('pool',len(t))
