import json, numpy as np, pandas as pd
rs = [json.loads(l) for l in open('results_ffi.jsonl')]
ok = [r for r in rs if 'err' not in r]
print('done', len(rs), 'ok', len(ok), 'err', len(rs) - len(ok))
d = pd.DataFrame(ok)
tg = pd.read_csv('data/ffi_pool.csv').rename(columns={'ID':'TICID','Tmag':'Tmag_x'})[['TICID', 'Tmag_x', 'Teff', 'rad', 'd', 'contratio']]
d = d.merge(tg, left_on='tic', right_on='TICID')
d['oe_sig'] = d.apply(lambda r: abs(r.odd[0] - r.even[0]) / np.hypot(r.odd[1], r.even[1]), axis=1)
d['rp_re'] = np.sqrt(d.depth.clip(0)) * d.rad * 109.1
# known TESS systematic periods: ~13.7 d orbit & harmonics, ~1 d, ~0.5 d
bad = lambda P: any(abs(P - x) / x < 0.06 for x in [13.7, 6.85, 27.4, 4.57, 9.13]) or P > 0.9 * 20
d['sys'] = d.P.apply(bad)
d['rot_ratio'] = d.P / d.prot
d['rot_harm'] = d.apply(lambda r: (r.lsamp > 0.02 and abs(r.P/r.prot - round(r.P/r.prot)) < 0.02 and round(r.P/r.prot) <= 80) or any(abs(r.P / r.prot - k) < 0.03 * k for k in [0.5, 1/3]), axis=1)
c = d[(~d.rot_harm) & (d.sde > 9) & (d.snr > 9) & (d.ntr >= 3) & (~d.sys) & (d.oe_sig < 3) & (d.depth < 0.03)]
c = c.sort_values('sde', ascending=False)
pd.set_option('display.width', 250)
print(c[['tic', 'd', 'Tmag_x', 'Teff', 'rad', 'P', 'dur', 'depth', 'rp_re', 'snr', 'sde', 'ntr', 'oe_sig', 'prot', 'lsamp', 'wl', 'contratio']].head(60).to_string())
c.to_csv('cands_ffi.csv', index=False)
