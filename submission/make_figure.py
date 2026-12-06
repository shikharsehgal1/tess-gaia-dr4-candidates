"""Figure 1 for the RNAAS: phase-folded TESS light curves of the 7 candidates.
Run from ~/astro: .venv/bin/python submission/make_figure.py
"""
import sys, warnings; warnings.filterwarnings('ignore')
sys.path.insert(0, '.')
import numpy as np, pandas as pd
from types import SimpleNamespace
from multiprocessing import Pool
from wotan import flatten, transit_mask
import gaia_tess as G

m = pd.read_csv('submission/tierA_candidates_full.csv')

def trap(dt, depth, T14, T12):
    """Trapezoid model (dt, T14, T12 in hours)."""
    a = np.abs(dt); f = np.zeros_like(a)
    full = a <= T14 / 2 - T12; f[full] = depth
    ing = (a > T14 / 2 - T12) & (a < T14 / 2)
    f[ing] = depth * (T14 / 2 - a[ing]) / T12
    return 1 - f

def batfit(dt_h, y, row):
    import batman
    from scipy.optimize import least_squares
    x = dt_h / 24.0
    u = [0.30, 0.22] if row.Teff > 6500 else [0.36, 0.23]
    pm = batman.TransitParams(); pm.t0 = 0; pm.per = row.P; pm.rp = 0.08; pm.a = 8; pm.inc = 89
    pm.ecc = 0; pm.w = 90; pm.u = u; pm.limb_dark = 'quadratic'
    def model(q, xx):
        dt0, rp, a, b = q
        pm.t0 = dt0; pm.rp = rp; pm.a = a; pm.inc = np.degrees(np.arccos(np.clip(b / a, 0, 1)))
        return batman.TransitModel(pm, xx, supersample_factor=7, exp_time=0.02083).light_curve(pm)
    q0 = [0, np.sqrt(row.depth_ppm / 1e6), 8, 0.3]
    res = least_squares(lambda q: model(q, x) - y, q0, bounds=([-0.02, 0.01, 2, 0], [0.02, 0.3, 40, 1.2]),
                        diff_step=[1e-2, 1e-3, 1e-3, 1e-2])
    return res.x, (lambda xx_h: model(res.x, xx_h / 24.0))

def get(row):
    T, F = [], []
    for u in G.uris(int(row.tic)):
        try:
            t, f, s = G.load(u); T.append(t); F.append(f)
        except Exception:
            pass
    t = np.concatenate(T); f = np.concatenate(F); o = np.argsort(t); t, f = t[o], f[o]
    P, t0 = row.P, row.T0_BJD - 2457000.0
    msk = transit_mask(time=t, period=P, duration=2 * row.T14_h / 24, T0=t0)
    # detrend with in-transit points masked so the trend is not pulled down
    tr = flatten(t, np.where(msk, np.nan, f), method='biweight',
                 window_length=max(0.75, 3.5 * row.T14_h / 24), return_trend=True)[1]
    tr = np.interp(t, t[np.isfinite(tr)], tr[np.isfinite(tr)])
    y = f / tr
    ph = ((t - t0 + 0.5 * P) % P) - 0.5 * P
    ok = np.isfinite(y)
    return int(row.tic), ph[ok] * 24, y[ok], len(set(np.round((t[ok] - t0) / P)[np.abs(ph[ok]) * 24 < row.T14_h / 2]))

if __name__ == '__main__':
    with Pool(4) as pool:
        res = {r[0]: r[1:] for r in pool.map(get, [SimpleNamespace(**r) for r in m.to_dict("records")])}
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 8, 'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
                         'font.family': 'serif'})
    order = m.sort_values('P').itertuples()
    fits = {}
    fig, axs = plt.subplots(2, 4, figsize=(7.2, 4.3), constrained_layout=True)
    axs = axs.ravel()
    for ax, row in zip(axs, order):
        dt, y, ntr = res[int(row.tic)]
        w = 8.0
        s = np.abs(dt) < w
        dt, y = dt[s], y[s]
        ax.plot(dt, (y - 1) * 1e3, '.', ms=1.2, color='#b4b4b4', rasterized=True, zorder=1)
        bw = 0.25 if ntr > 50 else 0.5
        be = np.arange(-w, w + bw, bw)
        idx = np.digitize(dt, be)
        bx = np.array([dt[idx == k].mean() for k in range(1, len(be)) if np.sum(idx == k) > 3])
        by = np.array([np.median(y[idx == k]) for k in range(1, len(be)) if np.sum(idx == k) > 3])
        ax.plot(bx, (by - 1) * 1e3, 'o', ms=2.6, color='#1f1f1f', zorder=3)
        xx = np.linspace(-w, w, 600)
        q, mdl = batfit(dt, y, row)
        fits[int(row.tic)] = dict(rp_rs=q[1], a_rs=q[2], b=q[3], depth_model_ppm=(1 - mdl(np.array([0.0]))[0]) * 1e6)
        ax.plot(xx, (mdl(xx) - 1) * 1e3, '-', lw=1.4, color='#d1495b', zorder=2)
        d = row.depth_ppm / 1e3
        ax.set_ylim(-2.0 * d, 1.0 * d); ax.set_xlim(-w, w)
        ax.set_title(f'TIC {row.tic}\n' + f'{row.P:.3f} d, {row.rp_re:.1f} $R_\\oplus$, $N$ = {ntr}',
                     fontsize=7.5, pad=3, linespacing=1.3)
        ax.grid(alpha=0.25, lw=0.4)
    for ax in axs[4:7]: ax.set_xlabel('Hours from mid-transit')
    for i in (0, 4): axs[i].set_ylabel('Relative flux (ppt)')
    # 8th panel: key
    k = axs[7]; k.axis('off')
    k.plot([], [], '.', color='#b4b4b4', ms=5, label='TESS, 30-min')
    k.plot([], [], 'o', color='#1f1f1f', ms=3, label='Binned (15 or 30 min)')
    k.plot([], [], '-', color='#d1495b', lw=1.4, label='Transit model (batman)')
    k.legend(loc='center', frameon=False, fontsize=7.5)
    fig.savefig('submission/figure1.pdf', dpi=300); fig.savefig('submission/figure1.png', dpi=200)
    print({t: v[2] for t, v in res.items()})
    print(pd.DataFrame(fits).T.round(4).to_string())
