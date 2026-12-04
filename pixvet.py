"""Pixel-level vet: difference image (out - in transit) per sector + per-pixel depth, with TIC neighbours overlaid.
python pixvet.py TIC P t0 dur [sectors comma-sep]"""
import sys, io, warnings; warnings.filterwarnings('ignore')
import numpy as np, requests, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.io import fits
from astropy.wcs import WCS
from astroquery.mast import Observations, Catalogs
from wotan import flatten
MAST = 'https://mast.stsci.edu/api/v0.1/Download/file?uri='
tic, P, t0, dur = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4])
want = set(int(x) for x in sys.argv[5].split(',')) if len(sys.argv) > 5 else None
obs = Observations.query_criteria(target_name=str(tic), obs_collection='TESS', dataproduct_type='timeseries', provenance_name='SPOC')
prods = Observations.get_product_list(obs)
uris = sorted(u for u in prods['dataURI'] if str(u).endswith('_tp.fits') and 'fast' not in str(u))
star = Catalogs.query_criteria(catalog='Tic', ID=str(tic)).to_pandas().iloc[0]
nb = Catalogs.query_region(f'{star.ra} {star.dec}', radius=0.035, catalog='TIC').to_pandas()
nb = nb[nb.Tmag < star.Tmag + 6]
res = []
panels = []
for u in uris:
    h = fits.open(io.BytesIO(requests.get(MAST + u, timeout=300).content))
    sec = h[0].header['SECTOR']
    if want and sec not in want: continue
    d = h[1].data; ap = h[2].data
    ok = (d['QUALITY'] == 0) & np.isfinite(d['TIME'])
    t = d['TIME'][ok]; fl = d['FLUX'][ok]
    mask = (ap & 2) > 0
    lc = np.nansum(fl[:, mask], axis=1)
    ph = ((t - t0) / P + 0.5) % 1 - 0.5
    intr = np.abs(ph * P) < dur / 2.5
    oot = (np.abs(ph * P) > dur) & (np.abs(ph * P) < 2.5 * dur)
    # per-pixel detrend: divide each pixel by its own 0.5 d biweight
    n, ny, nx = fl.shape
    depthmap = np.full((ny, nx), np.nan); snrmap = np.full((ny, nx), np.nan)
    for i in range(ny):
        for j in range(nx):
            y = fl[:, i, j]
            if not np.all(np.isfinite(y)) or np.nanmedian(y) <= 0: continue
            fy = flatten(t, y, method='biweight', window_length=0.5)
            g = np.isfinite(fy)
            a, b = fy[intr & g], fy[oot & g]
            dd = (np.median(b) - np.median(a)) * np.nanmedian(y)  # flux units
            err = 1.2533 * np.std(a) / np.sqrt(len(a)) * np.nanmedian(y)
            depthmap[i, j] = dd; snrmap[i, j] = dd / err
    flc = flatten(t, lc, method='biweight', window_length=0.5)
    dep = np.median(flc[oot]) - np.median(flc[intr])
    w = WCS(h[2].header)
    px, py = w.all_world2pix(nb.ra.values, nb.dec.values, 0)
    sx, sy = w.all_world2pix([star.ra], [star.dec], 0)
    # flux-weighted centroid of the difference image
    pos = np.clip(np.nan_to_num(depthmap), 0, None)
    yy, xx = np.indices(pos.shape)
    cx, cy = (pos * xx).sum() / pos.sum(), (pos * yy).sum() / pos.sum()
    off = np.hypot(cx - sx[0], cy - sy[0]) * 21
    res.append((sec, dep * 1e6, off))
    panels.append((sec, depthmap, snrmap, mask, px, py, sx, sy, cx, cy, nb, dep))
    print(f'S{sec}: aperture depth {dep*1e6:.0f} ppm, diff-image centroid offset from target {off:.1f}" ', flush=True)
fig, ax = plt.subplots(2, len(panels), figsize=(4.5 * len(panels), 9), squeeze=False)
for k, (sec, dm, sm, mask, px, py, sx, sy, cx, cy, nb_, dep) in enumerate(panels):
    for row, img, lab in [(0, dm, 'out-in flux'), (1, sm, 'per-pixel SNR')]:
        a = ax[row, k]; a.imshow(img, origin='lower', cmap='viridis')
        a.contour(mask, levels=[0.5], colors='w', linewidths=1)
        a.scatter(px, py, s=np.clip(60 * 10 ** (-0.4 * (nb_.Tmag - nb_.Tmag.min())), 5, 80), facecolors='none', edgecolors='r')
        for x_, y_, tm in zip(px, py, nb_.Tmag):
            if 0 <= x_ < img.shape[1] and 0 <= y_ < img.shape[0]: a.text(x_ + .3, y_ + .3, f'{tm:.1f}', color='r', fontsize=7)
        a.plot(sx, sy, 'w*', ms=14); a.plot(cx, cy, 'mx', ms=12, mew=3)
        a.set_xlim(-0.5, img.shape[1] - 0.5); a.set_ylim(-0.5, img.shape[0] - 0.5)
        a.set_title(f'S{sec} {lab}')
plt.tight_layout(); plt.savefig(f'vet2/pix_TIC{tic}.png', dpi=75)
print('target Tmag', star.Tmag); print(nb[['ID', 'Tmag', 'dstArcSec']].sort_values('dstArcSec').head(8).to_string())
