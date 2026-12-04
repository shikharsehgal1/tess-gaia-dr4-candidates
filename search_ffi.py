"""Blind transit search on SPOC 2-min light curves (all sectors stitched), no disk caching.
Usage: python search.py targets.csv start end out.jsonl
"""
import sys, json, warnings, io, traceback, socket; socket.setdefaulttimeout(180)
warnings.filterwarnings('ignore')
import numpy as np, pandas as pd
from multiprocessing import Pool
from astropy.io import fits
from astropy.timeseries import BoxLeastSquares
from astroquery.mast import Observations
from wotan import flatten
import requests

import pandas as _pd
_t = _pd.read_csv('data/ffi_pool.csv')
STAR = {int(r.ID): (r.rad, r.mass) for r in _t.itertuples()}
MAST = 'https://mast.stsci.edu/api/v0.1/Download/file?uri='

def get_uris(tic):
    obs = Observations.query_criteria(target_name=str(tic), dataproduct_type='timeseries',
                                      provenance_name=['TESS-SPOC', 'QLP'])
    if len(obs) == 0:
        return []
    prods = Observations.get_product_list(obs)
    us = [str(u) for u in prods['dataURI'] if str(u).endswith('.fits') and ('tess-spoc' in str(u) or 'qlp' in str(u)) and ('_lc' in str(u) or 'llc' in str(u))]
    # one file per sector, prefer TESS-SPOC
    import re
    bysec = {}
    for u in us:
        m = re.search(r's0*(\d{1,4})[-_]', u.split('/')[-1]) or re.search(r'_s0*(\d+)', u)
        k = m.group(1) if m else u
        if k not in bysec or 'tess-spoc' in u: bysec[k] = u
    return sorted(bysec.values())

def load(uri):
    r = requests.get(MAST + uri, timeout=120); r.raise_for_status()
    with fits.open(io.BytesIO(r.content)) as h:
        d = h[1].data; sec = h[0].header.get('SECTOR')
        cols = d.columns.names
        fc = 'PDCSAP_FLUX' if 'PDCSAP_FLUX' in cols else ('KSPSAP_FLUX' if 'KSPSAP_FLUX' in cols else 'SAP_FLUX')
        t, f, q = d['TIME'], d[fc], d['QUALITY']
    ok = np.isfinite(t) & np.isfinite(f) & (q == 0)
    t, f = np.array(t[ok], float), np.array(f[ok], float)
    return t, f / np.nanmedian(f), sec

TG = None
def tmax(P, R, M):
    # max central-transit duration (days) for circular orbit
    a_rs = 215.03 * (M * (P / 365.25) ** 2) ** (1 / 3) / R
    return P / np.pi * np.arcsin(min(1.0, 1.0 / a_rs)) * 1.0

def run(tic):
    R, M = STAR.get(int(tic), (0.3, 0.3))
    if not np.isfinite(R): R = 0.3
    if not np.isfinite(M): M = R
    try:
        uris = get_uris(tic)
        if not uris:
            return {'tic': int(tic), 'err': 'nodata'}
        T, F, secs = [], [], []
        for u in uris:
            t, f, s = load(u); T.append(t); F.append(f); secs.append(s)
        t = np.concatenate(T); f = np.concatenate(F)
        o = np.argsort(t); t, f = t[o], f[o]
        from astropy.timeseries import LombScargle
        sel = slice(None, None, 10)
        fr, pw = LombScargle(t[sel], f[sel]).autopower(minimum_frequency=1/10., maximum_frequency=10., samples_per_peak=5)
        prot = 1 / fr[np.argmax(pw)]; amp = pw.max()
        wl = 0.5
        if amp > 0.2 and prot < 3: wl = float(np.clip(0.3 * prot, 0.12, 0.5))
        flat = flatten(t, f, method='biweight', window_length=wl)
        ok = np.isfinite(flat); t, flat = t[ok], flat[ok]
        # bin to 6 min
        bw = 0.004
        b = np.floor((t - t[0]) / bw).astype(int)
        ub, inv, cnt = np.unique(b, return_inverse=True, return_counts=True)
        tb = np.bincount(inv, t) / cnt; fb = np.bincount(inv, flat) / cnt
        if np.median(np.diff(t)) < 0.003:
            good = cnt >= 2; tb, fb = tb[good], fb[good]
        else:
            tb, fb = t, flat
        mad = 1.4826 * np.median(np.abs(fb - np.median(fb)))
        keep = fb < np.median(fb) + 4 * mad; tb, fb = tb[keep], fb[keep]
        # split into groups at gaps > 30 d
        gi = np.concatenate([[0], np.where(np.diff(tb) > 30)[0] + 1, [len(tb)]])
        best = None
        for a, c in zip(gi[:-1], gi[1:]):
            tt, ff = tb[a:c], fb[a:c]
            span = tt.max() - tt.min()
            if span < 10 or len(tt) < 300: continue
            pmax = min(20.0, span / 3.0)
            df = 0.02 / span / 3.0
            freqs = np.arange(1 / pmax, 1 / 0.25, df)
            periods = np.sort(1 / freqs)
            dy = np.full_like(ff, 1.4826 * np.median(np.abs(ff - np.median(ff))))
            bls = BoxLeastSquares(tt, ff, dy)
            dmax = min(1.3 * tmax(pmax, R, M), wl / 2.5, 0.2)
            durs = np.unique(np.clip(np.geomspace(0.015, max(dmax, 0.02), 6), 0.015, None))
            res = bls.power(periods, durs, objective='likelihood')
            # penalise unphysically long boxes at short period
            phys = res.duration <= 1.5 * np.array([tmax(x, R, M) for x in res.period]) + 0.01
            res.power[~phys] = np.median(res.power)
            sysm = np.zeros(len(res.period), bool)
            for x in [13.7, 6.85, 4.567, 3.425, 1.0, 0.5]:
                sysm |= np.abs(res.period - x) / x < 0.03
            res.power[sysm] = np.median(res.power)
            p = res.power; i = int(np.argmax(p))
            sde = (p[i] - np.median(p)) / np.std(p)
            P, t0, dur, depth = res.period[i], res.transit_time[i], res.duration[i], res.depth[i]
            st = bls.compute_stats(P, dur, t0)
            snr = depth / res.depth_err[i]
            r = {'P': float(P), 't0': float(t0), 'dur': float(dur), 'depth': float(depth),
                 'snr': float(snr), 'sde': float(sde), 'ntr': int(np.sum(st['per_transit_count'] > 0)),
                 'rms': float(dy[0]), 'gstart': float(tt.min()), 'gspan': float(span),
                 'odd': [float(x) for x in st['depth_odd']], 'even': [float(x) for x in st['depth_even']],
                 'harm': float(st['harmonic_delta_log_likelihood'])}
            if best is None or r['sde'] > best['sde']: best = r
        if best is None:
            return {'tic': int(tic), 'err': 'short'}
        best.update({'tic': int(tic), 'sectors': secs, 'prot': float(prot), 'lsamp': float(amp), 'wl': wl})
        return best
    except Exception as e:
        return {'tic': int(tic), 'err': repr(e)[:200]}

def run_retry(tic):
    import time
    for k in range(4):
        r = run(tic)
        if 'Connection' not in r.get('err', '') and 'Timeout' not in r.get('err', ''): return r
        time.sleep(30 * (k + 1))
    return r

if __name__ == '__main__':
    tg, a, b, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    df_ = pd.read_csv(tg)
    tics = df_[df_.columns[0]].astype(int).tolist()[a:b]
    with Pool(9) as pool, open(out, 'a') as fh:
        for k, r in enumerate(pool.imap_unordered(run_retry, tics)):
            fh.write(json.dumps(r) + '\n'); fh.flush()
            if 'err' not in r and r['sde'] > 9:
                print(k, r['tic'], round(r['P'], 4), round(r['depth'] * 1e6), 'ppm sde', round(r['sde'], 1), 'snr', round(r['snr'], 1), flush=True)
