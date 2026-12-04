import requests, io, pandas as pd, warnings; warnings.filterwarnings('ignore')
from astroquery.mast import Catalogs
VZ='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
def viz(cat, ra, dec, r, cols):
    p={'-source':cat,'-c':f'{ra} {dec}','-c.rs':r,'-out':cols,'-out.add':'_r','-out.max':50,'-sort':'_r'}
    t=requests.get(VZ,params=p,timeout=60).text
    lines=[l for l in t.splitlines() if l and not l.startswith('#')]
    if len(lines)<3: return pd.DataFrame()
    return pd.read_csv(io.StringIO('\n'.join([lines[0]]+lines[3:])),sep='\t')
def simbad(ra, dec, r=10):
    q=f"SELECT main_id, otype FROM basic WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{r/3600}))=1"
    t=requests.get('https://simbad.cfa.harvard.edu/simbad/sim-tap/sync',params={'request':'doQuery','lang':'adql','format':'csv','query':q},timeout=60).text
    return pd.read_csv(io.StringIO(t))
def xm(tic):
    r=Catalogs.query_criteria(catalog='Tic',ID=str(tic)).to_pandas().iloc[0]
    v=viz('B/vsx/vsx',r.ra,r.dec,60,'Name,Type,Period')
    g=viz('I/355/gaiadr3',r.ra,r.dec,63,'Source,Gmag,RUWE')
    s=simbad(r.ra,r.dec)
    return dict(vsx=v.values.tolist()[:3], simbad=s.values.tolist()[:3], gaia=g.values.tolist()[:6], ra=r.ra, dec=r.dec)
if __name__=='__main__':
    import sys
    c=pd.read_csv('cands.csv').head(int(sys.argv[1]))
    for x in c.itertuples():
        try: print(x.tic, round(x.P,4), xm(x.tic), flush=True)
        except Exception as e: print(x.tic, 'ERR', repr(e)[:100], flush=True)
