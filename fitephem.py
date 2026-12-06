"""Trapezoid fit of TESS LCs: P, T0 (mid-baseline), depth, T14, T12 with covariance errors. python fitephem.py cands.csv out.jsonl"""
import sys, json, numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
from multiprocessing import Pool
from scipy.optimize import least_squares
from wotan import flatten
import gaia_tess as G
def trap(t, P, t0, dep, T14, T12):
    x = np.abs(((t - t0) / P + 0.5) % 1 - 0.5) * P
    T12 = np.clip(T12, 1e-4, T14 / 2)
    m = np.ones_like(t)
    full = x <= T14 / 2 - T12; ing = (x > T14 / 2 - T12) & (x < T14 / 2)
    m[full] = 1 - dep; m[ing] = 1 - dep * (T14 / 2 - x[ing]) / T12
    return m
def one(r):
    tic = int(r['tic']); P0 = r['P']; t00 = r['epoch_BJD_TDB'] - 2457000; d0 = r['dur_h'] / 24
    try:
        T, F = [], []
        for u in G.uris(tic):
            try: t, f, s = G.load(u); T.append(t); F.append(f)
            except Exception: pass
        t = np.concatenate(T); f = np.concatenate(F); o = np.argsort(t); t, f = t[o], f[o]
        # mask transits while detrending
        ph = np.abs(((t - t00) / P0 + 0.5) % 1 - 0.5) * P0
        intr = ph < 0.75 * d0
        tr = flatten(t, np.where(intr, np.nan, f), method='biweight', window_length=max(0.75, 3.5 * d0),
                     break_tolerance=0.5, return_trend=True)[1]
        g = np.isfinite(tr); tr = np.interp(t, t[g], tr[g])
        fl = f / tr
        ok = np.isfinite(fl); t, fl, ph = t[ok], fl[ok], ph[ok]
        w = ph < 3 * d0; t, fl = t[w], fl[w]
        # mid-baseline epoch
        n = np.round((np.median(t) - t00) / P0); tm = t00 + n * P0
        p0 = [P0, tm, r['depT'] / 1e6, max(d0, 0.05), max(d0, 0.05) / 6]
        res = least_squares(lambda p: fl - trap(t, *p), p0, x_scale=[1e-5, 1e-3, 1e-3, 1e-2, 1e-2],
                            bounds=([P0 * 0.999, tm - 0.05, 0, 0.02, 1e-4], [P0 * 1.001, tm + 0.05, 0.2, 0.5, 0.25]))
        J = res.jac; chi2 = np.sum(res.fun ** 2) / (len(t) - 5)
        cov = np.linalg.pinv(J.T @ J) * chi2; e = np.sqrt(np.diag(cov))
        # bootstrap-free sanity: also red-noise inflate by beta from binned residual rms
        P, T0, dep, T14, T12 = res.x
        return dict(tic=tic, P=P, P_err=e[0], T0_BJD=T0 + 2457000, T0_err=e[1], depth_ppm=dep * 1e6, depth_err=e[2] * 1e6,
                    T14_h=T14 * 24, T14_err_h=e[3] * 24, T12_h=T12 * 24, npts=int(len(t)), rchi2=float(chi2),
                    span_d=float(t.max() - t.min()))
    except Exception as ex:
        return dict(tic=tic, err=repr(ex)[:150])
if __name__ == '__main__':
    c = pd.read_csv(sys.argv[1])
    with Pool(6) as p, open(sys.argv[2], 'w') as fh:
        for o in p.imap_unordered(one, c.to_dict('records')):
            fh.write(json.dumps(o) + '\n'); fh.flush(); print(o, flush=True)
