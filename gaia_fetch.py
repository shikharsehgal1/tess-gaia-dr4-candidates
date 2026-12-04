import time, os, sys
from gaia4 import q
jobs = {'data/gdr4_exo_cands.csv': 'SELECT * FROM gaiadr4.gaia_exoplanet_candidates',
        'data/gdr4_vari_transit.csv': 'SELECT * FROM gaiadr4.vari_planetary_transit'}
for attempt in range(60):
    for fn, adql in jobs.items():
        if os.path.exists(fn): continue
        try:
            d = q(adql, tries=1)
        except Exception as e:
            print('net err', repr(e)[:120], flush=True); d = None
        if d is not None:
            d.to_csv(fn, index=False); print(time.strftime('%H:%M'), 'saved', fn, len(d), flush=True)
    if all(os.path.exists(f) for f in jobs): break
    print(time.strftime('%H:%M'), 'waiting', flush=True); time.sleep(300)
