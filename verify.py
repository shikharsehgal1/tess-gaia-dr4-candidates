import json, requests, io, numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
m=pd.read_csv('submission/tierA_candidates_full.csv')
g=pd.read_csv('data/gaia_new_troi.csv').set_index('TIC')
def vsx(ra,dec,r=60):
    try:
        j=requests.get('https://www.aavso.org/vsx/index.php',params={'view':'api.list','ra':ra,'dec':dec,'radius':r/3600,'format':'json'},timeout=60).json()
        v=j.get('VSXObjects',{}).get('VSXObject',[]) if isinstance(j.get('VSXObjects'),dict) else []
        if isinstance(v,dict): v=[v]
        return [(x.get('Name'),x.get('VariabilityType'),x.get('Period')) for x in v]
    except Exception as e: return 'err '+str(e)[:60]
def gaia_tap(q):
    r=requests.post('https://gea.esac.esa.int/tap-server/tap/sync',data={'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','QUERY':q},timeout=120)
    return pd.read_csv(io.StringIO(r.text))
def exo(ra,dec):
    dr=0.0167/max(np.cos(np.radians(dec)),0.05)
    q=f"select pl_name,pl_orbper from ps where ra between {ra-dr} and {ra+dr} and dec between {dec-0.0167} and {dec+0.0167}"
    t=requests.get('https://exoplanetarchive.ipac.caltech.edu/TAP/sync',params={'query':q,'format':'csv'},timeout=120).text
    return sorted(set(pd.read_csv(io.StringIO(t)).pl_name)) if t.strip() else []
out=[]
for r in m.itertuples():
    G=g.loc[r.tic]
    # 1. Gaia DR4 ephemeris consistency: propagate Gaia T0 to our T0
    Pg=G.transit_period; T0g=G.transit_reference_time+2455197.5
    n=round((r.T0_BJD-T0g)/r.P); pred=T0g+n*r.P
    dphase=(r.T0_BJD-pred)/r.P
    # same with Gaia's own period
    n2=round((r.T0_BJD-T0g)/Pg); dt_gp=(r.T0_BJD-(T0g+n2*Pg))*24
    rec=dict(tic=r.tic,P_tess=r.P,P_gaia=Pg,dP_ppm=(r.P-Pg)/Pg*1e6,cycles=n,offset_h_using_tessP=(r.T0_BJD-pred)*24,
             offset_h_using_gaiaP=dt_gp,T14_h=r.T14_h,gaia_dur_h=G.transit_duration*24 if G.transit_duration<1 else G.transit_duration,
             vsx60=vsx(G.ra,G.dec,60),exo1arcmin=exo(G.ra,G.dec),gaia_comment=G.comments,known=G.known_system)
    out.append(rec); print(json.dumps(rec,default=str),flush=True)
pd.DataFrame(out).to_csv('verify_planets.csv',index=False)
