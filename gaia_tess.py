"""Check Gaia DR4 transit candidates in TESS FFI/2-min light curves.
python gaia_tess.py data/gaia_new_troi.csv out.jsonl"""
import sys, json, warnings, io, socket, re, time; socket.setdefaulttimeout(150)
warnings.filterwarnings('ignore')
import numpy as np, pandas as pd, requests
from multiprocessing import Pool
from astropy.io import fits
from astropy.timeseries import BoxLeastSquares
from astroquery.mast import Observations
from wotan import flatten
MAST = 'https://mast.stsci.edu/api/v0.1/Download/file?uri='

def uris(tic):
    obs = Observations.query_criteria(target_name=str(tic), dataproduct_type='timeseries', provenance_name=['SPOC', 'TESS-SPOC', 'QLP'])
    if len(obs) == 0: return []
    prods = Observations.get_product_list(obs)
    us = [str(u) for u in prods['dataURI'] if str(u).endswith('.fits') and ('_lc.fits' in str(u) or 'llc' in str(u)) and 'fast' not in str(u)]
    bysec = {}
    rank = lambda u: 0 if '/tess20' in u or 'spoc' in u and 'tess-spoc' not in u else (1 if 'tess-spoc' in u else 2)
    for u in us:
        fn = u.split('/')[-1]
        m = re.search(r'-s0*(\d{1,4})-', fn) or re.search(r'_s0*(\d{1,4})_', fn) or re.search(r's0*(\d{2,4})', fn)
        k = m.group(1) if m else fn
        if k not in bysec or rank(u) < rank(bysec[k]): bysec[k] = u
    return sorted(bysec.values())

def load(u):
    r = requests.get(MAST + u, timeout=120); r.raise_for_status()
    with fits.open(io.BytesIO(r.content)) as h:
        d = h[1].data; cols = d.columns.names; sec = h[0].header.get('SECTOR')
        # QLP: use raw SAP_FLUX. KSPSAP_FLUX is spline-flattened without transit masking, which
        # suppresses transit depths and creates 'shoulders'; we detrend ourselves with transits masked.
        fc = 'PDCSAP_FLUX' if 'PDCSAP_FLUX' in cols else 'SAP_FLUX'
        t, f, q = np.array(d['TIME'], float), np.array(d[fc], float), np.array(d['QUALITY'])
    ok = np.isfinite(t) & np.isfinite(f) & (q == 0)
    t, f = t[ok], f[ok]
    # bin to 30 min for uniformity
    b = np.floor(t / 0.02083).astype(int); ub, inv, cnt = np.unique(b, return_inverse=True, return_counts=True)
    tb = np.bincount(inv, t) / cnt; fb = np.bincount(inv, f) / cnt
    return tb, fb / np.nanmedian(fb), sec

def run(row):
    tic, Pg, t0g, depg = int(row['TIC']), float(row['transit_period']), float(row['transit_reference_time']) - 1802.5, float(row['dep_ppm'])
    out = {'tic': tic, 'id': row['gaia_candidate_id'], 'Pg': Pg, 'depg': depg}
    try:
        us = uris(tic)
        if not us: out['err'] = 'nodata'; return out
        T, F, S = [], [], []
        for u in us:
            try: t, f, s = load(u); T.append(t); F.append(f); S.append(s)
            except Exception: pass
        t = np.concatenate(T); f = np.concatenate(F); o = np.argsort(t); t, f = t[o], f[o]
        wl = float(np.clip(3 * max(0.04, min(0.3, 0.04 * Pg ** (1/3))), 0.3, 1.0))
        fl = flatten(t, f, method='biweight', window_length=wl); ok = np.isfinite(fl); t, fl = t[ok], fl[ok]
        mad = 1.4826 * np.median(np.abs(fl - np.median(fl)))
        keep = fl < 1 + 5 * mad; t, fl = t[keep], fl[keep]
        span = t.max() - t.min()
        bls = BoxLeastSquares(t, fl, np.full_like(fl, mad))
        durs = np.array([0.03, 0.05, 0.08, 0.12, 0.18, 0.25])
        out.update(nsec=len(S), sectors=[int(x) for x in S if x], span=float(span), rms=float(mad))
        best = None
        for k in [1, 2, 0.5, 3, 1/3]:
            P0 = Pg * k
            if P0 < 0.2 or P0 > span / 1.5: continue
            dfreq = 0.05 / span
            fr = np.arange(1 / (P0 * 1.004), 1 / (P0 * 0.996), dfreq / 5)
            if len(fr) < 5: fr = np.linspace(1 / (P0 * 1.004), 1 / (P0 * 0.996), 50)
            d = durs[durs < 0.3 * P0]
            r = bls.power(1 / fr, d, objective='snr')
            i = int(np.argmax(r.depth_snr))
            st = bls.compute_stats(r.period[i], r.duration[i], r.transit_time[i])
            res = dict(k=k, P=float(r.period[i]), t0=float(r.transit_time[i]), dur=float(r.duration[i]), dep=float(r.depth[i]) * 1e6,
                       snr=float(r.depth_snr[i]), ntr=int(np.sum(st['per_transit_count'] > 0)),
                       odd=float(st['depth_odd'][0]) * 1e6, even=float(st['depth_even'][0]) * 1e6,
                       oe_err=float(np.hypot(st['depth_odd'][1], st['depth_even'][1])) * 1e6,
                       sec=float(st['depth_phased'][0]) * 1e6, sec_err=float(st['depth_phased'][1]) * 1e6)
            out[f'k{k:.2f}'] = res
            if best is None or res['snr'] > best['snr']: best = res
        out['best'] = best
        return out
    except Exception as e:
        out['err'] = repr(e)[:150]; return out

def run_retry(row):
    for k in range(3):
        r = run(row)
        if 'Connection' not in r.get('err', '') and 'Timeout' not in r.get('err', ''): return r
        time.sleep(20 * (k + 1))
    return r

if __name__ == '__main__':
    d = pd.read_csv(sys.argv[1]); d = d[~d.toi & ~d.ctoi & d.TIC.notna() & (d.Tmag < 13.5)]
    d['dep_ppm'] = (1 - 10 ** (-0.4 * d.transit_depth / 1000)) * 1e6
    done = set()
    try: done = {json.loads(l)['tic'] for l in open(sys.argv[2])}
    except FileNotFoundError: pass
    rows = [r for r in d.to_dict('records') if int(r['TIC']) not in done]
    print('todo', len(rows), flush=True)
    with Pool(8) as pool, open(sys.argv[2], 'a') as fh:
        for n, r in enumerate(pool.imap_unordered(run_retry, rows)):
            fh.write(json.dumps(r) + '\n'); fh.flush()
            b = r.get('best') or {}
            print(n, r['tic'], r['id'], 'Pg', round(r['Pg'], 4), 'depg', round(r['depg']), '| k', b.get('k'), 'snr', round(b.get('snr', 0), 1), 'dep', round(b.get('dep', 0)), r.get('err', ''), flush=True)
