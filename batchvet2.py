import sys, json, warnings; warnings.filterwarnings('ignore')
import numpy as np, pandas as pd
from multiprocessing import Pool
def go(r):
    try:
        if r.get('ffi'):
            import vet_ffi as V
        else:
            import vet as V
        v = V.vet(int(r['tic']), r['P'], r['t0'], r['dur'], 'vet3', wl=r['wl'])
        pt = v['per_transit']; n = len(pt)
        dep = np.array([x[2] for x in pt]); npt = np.array([x[3] for x in pt])
        err = v['rms_ppm'] / 1e6 / np.sqrt(np.maximum(npt, 1))
        w = 1 / err**2; mean = np.sum(w * dep) / np.sum(w)
        chi2r = float(np.sum((dep - mean)**2 * w) / max(n - 1, 1))
        snr_all = float(mean * np.sqrt(np.sum(w)))
        k = np.argmax(dep * np.sqrt(w)); m = np.ones(n, bool); m[k] = False
        snr_drop = float(np.sum(w[m] * dep[m]) / np.sum(w[m]) * np.sqrt(np.sum(w[m]))) if m.sum() else 0.
        return dict(tic=int(r['tic']), P=r['P'], t0=r['t0'], dur=r['dur'], wl=r['wl'], d=r['d'], dep=v['depth_ppm'], odd=v['odd'], even=v['even'],
                    sec=v['secondary'], rms=v['rms_ppm'], n=n, fracpos=float(np.mean(dep > 0)) if n else 0, chi2r=chi2r,
                    snr_all=snr_all, snr_drop=snr_drop, cen=[float(x) for x in v['centroid_shift_pix']])
    except Exception as e:
        return dict(tic=int(r['tic']), err=repr(e)[:100])
if __name__ == '__main__':
    c = pd.read_csv(sys.argv[1]); c['ffi'] = 'ffi' in sys.argv[1]
    done = set()
    try: done = {json.loads(l)['tic'] for l in open(sys.argv[2])}
    except FileNotFoundError: pass
    rows = [r for r in c.head(int(sys.argv[3])).to_dict('records') if int(r['tic']) not in done]
    with Pool(4) as p, open(sys.argv[2], 'a') as fh:
        for o in p.imap_unordered(go, rows):
            fh.write(json.dumps(o) + '\n'); fh.flush(); print(o, flush=True)
