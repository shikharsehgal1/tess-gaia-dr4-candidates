import sys, json, warnings; warnings.filterwarnings('ignore')
import numpy as np, pandas as pd
from multiprocessing import Pool
import vet
def go(r):
    try:
        v = vet.vet(int(r['tic']), r['P'], r['t0'], r['dur'], 'vet2', wl=r['wl'])
        pt = np.array([x[2] for x in v['per_transit']]); n = len(pt)
        # consistency: fraction of transits with positive depth; depth scatter vs expected
        frac = float(np.mean(pt > 0)) if n else 0
        return dict(tic=int(r['tic']), P=r['P'], d=r['d'], dep=v['depth_ppm'], odd=v['odd'], even=v['even'], sec=v['secondary'],
                    rms=v['rms_ppm'], n=n, fracpos=frac, cen=[float(x) for x in v['centroid_shift_pix']])
    except Exception as e:
        return dict(tic=int(r['tic']), err=repr(e)[:100])
if __name__ == '__main__':
  c = pd.read_csv(sys.argv[4] if len(sys.argv)>4 else 'cands.csv')
  a, b = int(sys.argv[1]), int(sys.argv[2])
  rows = c.iloc[a:b].to_dict('records')
  with Pool(4) as p, open(sys.argv[3], 'a') as fh:
    for o in p.imap_unordered(go, rows):
        fh.write(json.dumps(o) + '\n'); fh.flush(); print(o, flush=True)
