import json, pandas as pd, numpy as np
m=pd.read_csv('submission/tierA_candidates_full.csv')[['tic','gaia_candidate_id','P','rp_re']]
rv=pd.read_csv('checks/gaia_rv.csv')[['tic','std_dev_over_rms_err_rv','num_selected_rv','excess_sigma','K_upper2sig_kms','K_0.1Msun_kms','verdict']].rename(columns={'verdict':'rv_verdict'})
pc=pd.read_csv('checks/phasecurve.csv')[['tic','A_ell','A_ell_err','ell_exp_01Msun','A_refl','A_refl_err','verdict']].rename(columns={'verdict':'ell_verdict'})
tf=pd.read_csv('checks/transitfit.csv')[['tic','b_report','Rp_RJ','rho_best','rho_err','rho_tic','tension_sig','verdict']].rename(columns={'verdict':'shape_verdict','Rp_RJ':'Rp_RJ_fit'})
fp=pd.DataFrame([json.loads(l) for l in open('checks/fpp.jsonl')])
for c in ['FPP','NFPP','FPP_gaia','NFPP_gaia']:
    if c not in fp: fp[c]=np.nan
d=m.merge(rv,on='tic').merge(pc,on='tic').merge(tf,on='tic').merge(fp[['tic','FPP','NFPP','FPP_gaia','NFPP_gaia']],on='tic',how='left')
def overall(r):
    bad=[]; warn=[]
    if r.rv_verdict.startswith('FAIL'): bad.append('Gaia RV excess')
    if r.rv_verdict.startswith('WARN'): warn.append('mild Gaia RV excess')
    if r.ell_verdict.startswith('FLAG'): bad.append('ellipsoidal')
    if 'grazing' in r.shape_verdict: bad.append('grazing/V-shaped, large Rp')
    elif r.shape_verdict.startswith('FLAG'): warn.append('transit density mismatch')
    if r.Rp_RJ_fit>1.8: warn.append('Rp>1.8 RJ')
    f=r.FPP_gaia if np.isfinite(r.FPP_gaia) else r.FPP
    if np.isfinite(f) and f>0.5: bad.append(f'FPP {f:.2f}')
    elif np.isfinite(f) and f>0.15: warn.append(f'FPP {f:.2f}')
    if bad: return 'DROP: '+'; '.join(bad+warn)
    if len(warn)>=2: return 'DROP: '+'; '.join(warn)
    if warn: return 'KEEP (caution): '+'; '.join(warn)
    return 'KEEP'
d['overall']=d.apply(overall,axis=1)
d.to_csv('checks/summary.csv',index=False)
pd.set_option('display.width',300); pd.set_option('display.max_colwidth',80)
print(d[['tic','P','Rp_RJ_fit','rv_verdict','ell_verdict','shape_verdict','FPP','FPP_gaia','NFPP_gaia','overall']].round(3).to_string(index=False))
