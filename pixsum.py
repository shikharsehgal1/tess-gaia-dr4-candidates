import json, numpy as np, sys
for l in open(sys.argv[1]):
    o=json.loads(l)
    if 'err' in o and 'sectors' not in o: print(o['tic'],'ERR',o['err']); continue
    S=[s for s in o['sectors'] if 'err' not in s]
    if not S: print(o['tic'],'NO SIGNAL in sectors',[s['sec'] for s in o['sectors']]); continue
    offs=[round(s['off_arcsec'],1) for s in S]
    tgt_is_max=[s['maxfrac_pix']==s['target_pix'] for s in S]
    dist=[round(s['pix_dist_max_from_target'],1) for s in S]
    ratio=[round(s['maxfrac']/s['frac_target'],2) if s['frac_target'] else None for s in S]
    sig=[round((s['maxfrac']-s['frac_target'])/np.hypot(s['maxfrac_err'],s['fe_target']),1) for s in S]
    others=[x for s in S for x in s['stars_in_maxpix'] if x[0]!=o['tic']]
    print(o['tic'],'secs',[s['sec'] for s in S],'centroid off"',offs,'max@target',tgt_is_max,'maxpix dist(px)',dist,'max/target',ratio,'excess sig',sig,'other stars in max pix',others)
