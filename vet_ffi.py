"""Vet a candidate: python vet.py TIC P t0 dur [outdir]"""
import sys, io, warnings; warnings.filterwarnings('ignore')
import numpy as np, requests, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from astropy.io import fits
from wotan import flatten
from search_ffi import get_uris, MAST
from astroquery.vizier import Vizier, conf as _vc; _vc.server = 'vizier.cfa.harvard.edu'
from astroquery.simbad import Simbad
from astroquery.mast import Catalogs
import astropy.units as u
from astropy.coordinates import SkyCoord

def lc(tic):
    T, F, C, S = [], [], [], []
    for uri in get_uris(tic):
        r = requests.get(MAST + uri, timeout=120)
        with fits.open(io.BytesIO(r.content)) as h:
            d = h[1].data; s = h[0].header['SECTOR']
            cols = d.columns.names
            fc = 'PDCSAP_FLUX' if 'PDCSAP_FLUX' in cols else ('KSPSAP_FLUX' if 'KSPSAP_FLUX' in cols else 'SAP_FLUX')
            ok = np.isfinite(d['TIME']) & np.isfinite(d[fc]) & (d['QUALITY'] == 0)
            t = np.array(d['TIME'][ok], float); f = np.array(d[fc][ok], float)
            if 'MOM_CENTR1' in cols:
                cx = np.array(d['MOM_CENTR1'][ok], float); cy = np.array(d['MOM_CENTR2'][ok], float)
            else:
                cx = np.full(len(t), np.nan); cy = np.full(len(t), np.nan)
        T.append(t); F.append(f / np.nanmedian(f)); C.append(np.c_[cx - np.nanmedian(cx), cy - np.nanmedian(cy)]); S.append(np.full(len(t), s))
    return np.concatenate(T), np.concatenate(F), np.concatenate(C), np.concatenate(S)

def binned(x, y, n=80):
    e = np.linspace(x.min(), x.max(), n + 1); c = 0.5 * (e[1:] + e[:-1])
    m = np.array([np.nanmedian(y[(x >= a) & (x < b)]) if np.any((x >= a) & (x < b)) else np.nan for a, b in zip(e[:-1], e[1:])])
    return c, m

def catalogs(tic):
    r = Catalogs.query_criteria(catalog='Tic', ID=str(tic)).to_pandas().iloc[0]
    c = SkyCoord(r.ra * u.deg, r.dec * u.deg)
    out = {k: r[k] for k in ['Tmag', 'Teff', 'rad', 'mass', 'd', 'contratio', 'GAIA', 'ra', 'dec']}
    v = Vizier(columns=['*', '+_r']).query_region(c, radius=60 * u.arcsec, catalog='B/vsx/vsx')
    out['vsx'] = [] if not v else [(row['Name'], row['Type'], row['Period'], round(float(row['_r']), 1)) for row in v[0]]
    try:
        s = Simbad.query_region(c, radius=10 * u.arcsec)
        out['simbad'] = [] if s is None else list(s['main_id'][:5])
    except Exception as e:
        out['simbad'] = str(e)[:80]
    g = Vizier(columns=['Source', 'RUWE', 'Gmag', '+_r'], row_limit=50).query_region(c, radius=63 * u.arcsec, catalog='I/355/gaiadr3')
    out['gaia_nbrs'] = [] if not g else [(int(x['Source']), round(float(x['Gmag']), 2), round(float(x['RUWE']), 2) if x['RUWE'] else None, round(float(x['_r']), 1)) for x in g[0]]
    return out

def vet(tic, P, t0, dur, outdir='vet', wl=0.5):
    import os; os.makedirs(outdir, exist_ok=True)
    t, f, cen, sec = lc(tic)
    fl = flatten(t, f, method='biweight', window_length=wl)
    ok = np.isfinite(fl); t, f, fl, cen, sec = t[ok], f[ok], fl[ok], cen[ok], sec[ok]
    ph = ((t - t0) / P + 0.5) % 1 - 0.5
    epoch = np.round((t - t0) / P).astype(int)
    intr = np.abs(ph * P) < dur / 2
    oot = (np.abs(ph * P) > dur) & (np.abs(ph * P) < 3 * dur)
    depth = np.median(fl[oot]) - np.median(fl[intr])
    odd = epoch % 2 == 1
    d_odd = np.median(fl[oot & odd]) - np.median(fl[intr & odd])
    d_even = np.median(fl[oot & ~odd]) - np.median(fl[intr & ~odd])
    sec_ph = np.abs(np.abs(ph) - 0.5) * P < dur / 2
    d_sec = np.median(fl[np.abs(ph) * P > 2 * dur]) - np.median(fl[sec_ph])
    per = []
    for e in np.unique(epoch[intr]):
        m = intr & (epoch == e); mo = oot & (epoch == e)
        if m.sum() > 5 and mo.sum() > 5:
            per.append((int(e), float(t0 + e * P), float(np.median(fl[mo]) - np.median(fl[m])), int(m.sum())))
    rms = 1.4826 * np.median(np.abs(fl - np.median(fl)))
    # centroid shift in vs out
    dcx = np.nanmedian(cen[intr, 0]) - np.nanmedian(cen[oot, 0]); dcy = np.nanmedian(cen[intr, 1]) - np.nanmedian(cen[oot, 1])
    fig, ax = plt.subplots(3, 2, figsize=(14, 11))
    ax[0, 0].plot(t, f, ',k'); ax[0, 0].set_title(f'TIC {tic} raw PDCSAP, sectors {sorted(set(sec))}')
    ax[0, 1].plot(t, fl, ',k'); ax[0, 1].plot(t[intr], fl[intr], '.r', ms=2); ax[0, 1].set_title('flattened; red = in transit')
    w = np.abs(ph * P) < 4 * dur
    ax[1, 0].plot(ph[w] * P * 24, fl[w], '.', color='0.7', ms=1)
    x, y = binned(ph[w] * P * 24, fl[w]); ax[1, 0].plot(x, y, 'o-r', ms=3)
    ax[1, 0].set_title(f'fold P={P:.5f} d  depth={depth*1e6:.0f} ppm  (hours from mid)')
    for m, c, lab in [(odd, 'b', 'odd'), (~odd, 'g', 'even')]:
        x, y = binned(ph[w & m] * P * 24, fl[w & m], 40); ax[1, 1].plot(x, y, 'o-', color=c, ms=3, label=f'{lab}')
    ax[1, 1].legend(); ax[1, 1].set_title(f'odd {d_odd*1e6:.0f} vs even {d_even*1e6:.0f} ppm')
    ph2 = ((t - t0) / P) % 1 - 0.5
    w2 = np.abs(ph2 * P) < 4 * dur
    x, y = binned(ph2[w2] * P * 24, fl[w2]); ax[2, 0].plot(ph2[w2] * P * 24, fl[w2], '.', color='0.7', ms=1); ax[2, 0].plot(x, y, 'o-b', ms=3)
    ax[2, 0].set_title(f'phase 0.5 (secondary) depth={d_sec*1e6:.0f} ppm')
    if per:
        pe = np.array(per); ax[2, 1].errorbar(pe[:, 1], pe[:, 2] * 1e6, yerr=rms / np.sqrt(pe[:, 3]) * 1e6, fmt='o')
        ax[2, 1].axhline(depth * 1e6, color='r'); ax[2, 1].set_title('individual transit depths (ppm)')
    for a in ax[1:].flat: a.set_ylim(None, None)
    plt.tight_layout(); fn = f'{outdir}/TIC{tic}.png'; plt.savefig(fn, dpi=80); plt.close()
    return dict(depth_ppm=depth * 1e6, odd=d_odd * 1e6, even=d_even * 1e6, secondary=d_sec * 1e6, rms_ppm=rms * 1e6,
                n_transits=len(per), per_transit=per, centroid_shift_pix=(dcx, dcy), png=fn)

if __name__ == '__main__':
    tic, P, t0, dur = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4])
    import pprint
    pprint.pprint(vet(tic, P, t0, dur, sys.argv[5] if len(sys.argv) > 5 else 'vet'))
    pprint.pprint(catalogs(tic))
