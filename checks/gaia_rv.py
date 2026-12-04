import requests, io, pandas as pd, numpy as np
def tap(q):
    t=requests.post('https://gea.esac.esa.int/tap-server/tap/sync',data={'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','QUERY':q},timeout=600).text
    if t.startswith('<'): print('ERR',t[200:600]); return pd.DataFrame()
    return pd.read_csv(io.StringIO(t))
m=pd.read_csv('submission/tierA_candidates_full.csv'); g=pd.read_csv('data/gaia_new_troi.csv').set_index('TIC')
m['source_id']=[int(g.loc[t,'source_id']) for t in m.tic]
L=','.join(map(str,m.source_id))
a=tap(f"SELECT source_id,phot_g_mean_mag,grvs_mag,radial_velocity,radial_velocity_error,rv_nb_transits,rv_renormalised_gof,rv_expected_sig_to_noise,rv_assumed_sb2,ruwe FROM gaiadr4.gaia_source WHERE source_id IN ({L})")
b=tap(f"SELECT source_id,num_selected_rv,std_dev_rv,trimmed_range_rv,mad_rv,std_dev_over_rms_err_rv,time_duration_rv FROM gaiadr4.vari_rad_vel_statistics WHERE source_id IN ({L})")
for tb in ['nss_two_body_orbit','nss_multiplicity','nss_acceleration_astro','nss_non_linear_spectro']:
    x=tap(f"SELECT * FROM gaiadr4.{tb} WHERE source_id IN ({L})")
    print(f'{tb}: {len(x)} matches'); 
    if len(x): print(x.iloc[:, :14].to_string()); x.to_csv(f'checks/gaia_{tb}.csv',index=False)
d=m[['tic','source_id','P','Rad','depth_ppm']].merge(a,on='source_id',how='left')
if len(b): d=d.merge(b,on='source_id',how='left')
G=6.674e-11; Ms=1.989e30; MJ=1.898e27
Mst=np.clip(d.Rad.astype(float),0.8,2.0); P=d.P*86400
K=lambda mc:(2*np.pi*G/P)**(1/3)*mc/((Mst*Ms+mc)**(2/3))/1000
d['K_1MJ_kms']=K(MJ); d['K_13MJ_kms']=K(13*MJ); d['K_0.1Msun_kms']=K(0.1*Ms)
pd.set_option('display.width',300)
print(d.round(2).to_string(index=False))
d.to_csv('checks/gaia_rv.csv',index=False)
