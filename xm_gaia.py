import pandas as pd, numpy as np, requests, io, json, socket; socket.setdefaulttimeout(90)
import astropy.units as u
from astropy.coordinates import SkyCoord
from concurrent.futures import ThreadPoolExecutor
s=pd.read_csv('gaia_tess_summary.csv'); g=pd.read_csv('data/gaia_new_troi.csv')
s=s.merge(g[['TIC','ra','dec','Tmag','Teff','Rad','Dist','G','ruwe']].rename(columns={'TIC':'tic'}),on='tic')
c=s[(s.bsnr>8)&(s.oe<3)&(s.secsig<3)].copy()
# NASA exoplanet archive: all known planets coords
q="select pl_name,ra,dec,pl_orbper from pscomppars"
ex=pd.read_csv('https://exoplanetarchive.ipac.caltech.edu/TAP/sync?query=select+pl_name,ra,dec,pl_orbper+from+pscomppars&format=csv')
ec=SkyCoord(ex.ra.values*u.deg,ex.dec.values*u.deg)
toi=pd.read_csv('data/toi.csv',comment='#'); ct=pd.read_csv('data/ctoi.csv',comment='#')
def sc(t):
    ra=[x for x in t.columns if x.startswith('RA')][0]; de=[x for x in t.columns if x.startswith('Dec')][0]
    un=u.hourangle if t[ra].dtype==object else u.deg
    return SkyCoord(t[ra],t[de],unit=(un,u.deg))
tc=sc(toi); cc=sc(ct)
U='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
def viz(cat,ra,dec,r,out):
    try:
        t=requests.get(U,params={'-source':cat,'-c':f'{ra} {dec}','-c.rs':str(r),'-out':out,'-out.max':'5'},timeout=60).text
        L=[l for l in t.splitlines() if l.strip() and not l.startswith('#')]
        return ' | '.join(l.replace('\t',' ').strip() for l in L[3:])
    except Exception as e: return 'err'
def one(r):
    p=SkyCoord(r.ra*u.deg,r.dec*u.deg)
    o={'tic':r.tic}
    m=ec.separation(p).arcsec<10; o['exo']=';'.join(f'{a} P={b}' for a,b in zip(ex.pl_name[m],ex.pl_orbper[m]))
    m=tc.separation(p).arcsec<180; o['toi_nb']=';'.join(f'{a}({x:.0f}")' for a,x in zip(toi.iloc[:,1][m],tc.separation(p).arcsec[m]))
    m=cc.separation(p).arcsec<180; o['ctoi_nb']=';'.join(str(a) for a in ct.iloc[:,1][m])
    o['vsx']=viz('B/vsx/vsx',r.ra,r.dec,60,'Name,Type,Period,_r')
    o['tessEB']=viz('J/ApJS/258/16/tess-ebs',r.ra,r.dec,60,'TIC,Per,_r')
    o['veb']=viz('I/358/veb',r.ra,r.dec,10,'Source,Freq,_r')
    o['simbad']=viz('B/simbad/simbad',r.ra,r.dec,5,'Main_Id,OType')  # may not exist
    return o
with ThreadPoolExecutor(6) as e: res=list(e.map(one,c.itertuples()))
c=c.merge(pd.DataFrame(res),on='tic')
c.to_csv('gaia_tess_xm.csv',index=False)
pd.set_option('display.width',300); pd.set_option('display.max_colwidth',70)
for r in c.sort_values('bsnr',ascending=False).itertuples():
    print(f"{r.tic} {r.id} Tmag{r.Tmag:.1f} Teff{r.Teff:.0f} R{r.Rad} Pg={r.Pg:.4f} k={r.bk:.2f} snr={r.bsnr:.0f} depT={r.bdep:.0f} depG={r.depg:.0f} ruwe={r.ruwe}")
    for k in ['exo','toi_nb','ctoi_nb','vsx','tessEB','veb']:
        if getattr(r,k): print('    ',k,':',str(getattr(r,k))[:200])
