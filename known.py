"""Flag candidates whose signal matches a TOI/CTOI within 3' or a Fetherolf+2023 variable (by TIC)."""
import socket; socket.setdefaulttimeout(90)
import sys, io, json, numpy as np, pandas as pd, requests
import astropy.units as u
from astropy.coordinates import SkyCoord
from astroquery.mast import Catalogs
def load(f):
    t = pd.read_csv(f, comment='#')
    ra = [c for c in t.columns if c.startswith('RA')][0]; de = [c for c in t.columns if c.startswith('Dec')][0]
    pc = [c for c in t.columns if c.startswith('Period')][0]
    unit = u.hourangle if t[ra].dtype == object else u.deg
    return t, SkyCoord(t[ra], t[de], unit=(unit, u.deg)), pc
TOI, TC, TP = load('data/toi.csv'); CT, CC, CP = load('data/ctoi.csv')
def pmatch(P, Q):
    if not np.isfinite(Q) or Q <= 0: return False
    r = P / Q
    for k in [1, 2, 3, 0.5, 1/3, 1.5, 2/3]:
        if abs(r - k) < 0.003 * k: return True
    return False
def fetherolf(tic):
    out = []
    for tb in ['table1', 'table2', 'table3']:
        try:
            r = requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv', params={'-source': f'J/ApJS/268/4/{tb}', 'TIC': tic, '-out.all': ''}, timeout=60).text
            rows = [l for l in r.splitlines() if l and not l.startswith('#')]
            if len(rows) > 3: out.append((tb, rows[3][:120]))
        except Exception as e: out.append((tb, 'err'))
    return out
c = pd.read_csv(sys.argv[1]); n = int(sys.argv[2])
for r in c.head(n).itertuples():
    tx = requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv', params={'-source': 'IV/39/tic82', 'TIC': r.tic, '-out': 'RAJ2000,DEJ2000'}, timeout=60).text
    L = [l for l in tx.splitlines() if l.strip() and not l.startswith('#')]
    ra_, de_ = map(float, L[3].split('\t')[:2])
    p = SkyCoord(ra_ * u.deg, de_ * u.deg)
    hits = []
    for t, cc, pc, lab in [(TOI, TC, TP, 'TOI'), (CT, CC, CP, 'CTOI')]:
        sep = cc.separation(p).arcsec; m = sep < 180
        for (_, row), sp in zip(t[m].iterrows(), sep[m]):
            hits.append(f"{lab} {row.iloc[1]} TIC{row.iloc[0]} {sp:.0f}\" P={row[pc]} {'MATCH' if pmatch(r.P, float(row[pc])) else ''}")
    f = fetherolf(r.tic)
    print(json.dumps(dict(tic=int(r.tic), P=round(r.P, 5), near=hits, fetherolf=f)), flush=True)
