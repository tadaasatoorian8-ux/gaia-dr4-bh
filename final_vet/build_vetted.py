import pandas as pd, glob, numpy as np, sys
sys.path.insert(0,'..'); import vetting as vt
S=pd.read_pickle('stage1_all.pkl')
d=pd.concat([pd.read_pickle(f) for f in glob.glob('s2/*.pkl')]).drop_duplicates('source_id')
S=S.drop(columns=[c for c in ['a0_p05','a0_p50','a0_p95','fM_p50','M2_p05','M2_p50','M2_p95','M2_min','AMRF_p05','post_ess','a0_signif_post','M2_gt1000_frac'] if c in S])
keep=['source_id','posterior_done','post_error','a0_p05','a0_p50','a0_p95','fM_p50','M2_p05','M2_p50','M2_p95','M2_min','AMRF_p05','post_ess','a0_signif_post','M2_gt1000_frac','v_signif','v_triple','v_rv','v_ess']
d=d[[c for c in keep if c in d]].rename(columns={'v_signif':'v_signif_p','v_triple':'v_triple_p','v_rv':'v_rv_p','v_ess':'v_ess_p'})
S=S.merge(d,on='source_id',how='left'); pdn=S.posterior_done.fillna(False).astype(bool); S['posterior_done']=pdn
for v in ['v_signif','v_triple','v_rv']: S.loc[pdn,v]=S.loc[pdn,v+'_p'].astype(bool)
S['v_ess']=(S.v_ess_p.fillna(False)).astype(bool)
S=S.drop(columns=[c for c in S if c.endswith('_p')])
S['n_vetoes']=S[vt.PRE+vt.PHYS].fillna(False).astype(int).sum(axis=1)
S['survivor']=S.status.eq('ok')&S.pre_ok&S.posterior_done&~S[vt.PHYS].fillna(False).any(axis=1)
S['boot_frac']=np.nan; S['candidate']=False
S.to_csv('vetted.csv',index=False); print(len(S),int(S.posterior_done.sum()),int(S.survivor.sum()))
