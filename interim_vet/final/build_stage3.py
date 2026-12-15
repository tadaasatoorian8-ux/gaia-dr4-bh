import pandas as pd, numpy as np
d=pd.read_pickle('final/revet_tbl2.pkl')
raw=pd.read_csv('final/s3_merged_raw.csv',dtype={'source_id':str})
v=pd.read_csv('../final_vet/vetted.csv',dtype={'source_id':str},low_memory=False)
def comb(r):
    a=[] if not r.alias_manual else [x for x in r.alias_manual.split('; ') if not x.startswith('freqres')]
    if r.alias and str(r.alias) not in ('nan','None'): a.append('revet2 list '+str(r.alias))
    return '; '.join(dict.fromkeys(a))
d['alias_kill']=d.apply(comb,axis=1)
d['phys_kill']=np.where(d.M2p16>40,'M2 p16 >40 Msun (p50 85)','')
def final(r):
    if r.verdict!='SURVIVES': return 'KILLED_NUMERIC: '+r.fails
    if r.alias_kill: return 'KILLED_ALIAS: '+r.alias_kill
    if r.phys_kill: return 'KILLED_PHYSICALITY: '+r.phys_kill
    return 'STRONG_LEAD'
d['final']=d.apply(final,axis=1)
m=raw.merge(v[['source_id','e','a0_signif_post','M2_p05','M2_p50','M2_p95','phot_g_mean_mag','ruwe','M1','evolved']],on='source_id',how='left')
m['numeric_pass_full400']=(m.full400_frac>=0.8)&(m.a0_signif_post>=5)
dd=d.rename(columns={'sid':'source_id'})[['source_id','M2','a0s','boot','nrv','rv','rvd','verdict','fails','alias_kill','phys_kill','final','M2p16','L2_over_L1']].copy()
dd['M2_p16_p50_p84_revet']=dd.M2.apply(lambda x:'/'.join(map(str,x)))
dd=dd.drop(columns=['M2']).rename(columns={'a0s':'a0_sigma_revet','boot':'boot_frac_revet','nrv':'n_rv','rv':'K_ratio','rvd':'rv_dchi2','verdict':'revet2_verdict','fails':'revet2_fails','alias_kill':'alias_flags','phys_kill':'phys_flags','final':'final_status','M2p16':'M2_p16'})
m=m.merge(dd,on='source_id',how='left')
def base(r):
    if r.full400_frac<0.8: return 'FAILED: full-range bootstrap <80%'
    if r.a0_signif_post<5: return 'FAILED: a0 sigma <5'
    return 'KILLED_NUMERIC: M2 p50<1.8 (p16<2)'
m['final_status']=m.final_status.where(m.final_status.notna(), m.apply(base,axis=1))
m.to_csv('final/stage3_merged.csv',index=False)
print(len(m), m.final_status.str.split(':').str[0].value_counts().to_dict())
print('frac>=.8',(m.full400_frac>=0.8).sum(),'frac&a0',m.numeric_pass_full400.sum(),'revetted',len(d),'revet2 survives',(d.verdict=='SURVIVES').sum())
print(m[m.final_status=='STRONG_LEAD'].source_id.tolist())
print((m.full400_frac<0.8).sum(), ((m.full400_frac>=0.8)&(m.a0_signif_post<5)).sum())
print(d[d.final.str.startswith('KILLED_ALIAS')][['sid','P','alias_kill']].to_string())
x=m[m.final_status=='STRONG_LEAD']; print(x[['source_id','P','e','M2_p16_p50_p84_revet','a0_sigma_revet','phot_g_mean_mag','ruwe','boot_frac_revet','boot1000_frac','n_rv','K_ratio','rv_dchi2','M1','evolved','L2_over_L1']].to_string())
