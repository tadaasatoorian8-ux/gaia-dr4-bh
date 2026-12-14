import sys, os, glob, time, pickle, numpy as np, pandas as pd, torch
sys.path.insert(0,'..'); import vetting as vt, gpu_fit as gf
from run_hunt import shard_pairs, read_shard
torch.set_num_threads(1)
k,K=int(sys.argv[1]),int(sys.argv[2]); lim=int(sys.argv[3]) if len(sys.argv)>3 else 0
S=pd.read_pickle('stage1_all.pkl'); n=S[S.pre_ok & (S.a0_signif>3) & (S.dBIC_vs_single>10) & (S.dBIC_vs_accel>10)]; n=n[(n.evolved | (n.AMRF>0.9*n.A_triple)) & (n.M2_dark>=1.0)]; need=set(n.source_id.astype('int64')); print('tierA',len(need),flush=True)
D0=pd.read_pickle('merged_all.pkl'); C=vt.load_cal()
os.makedirs('s2',exist_ok=True)
pairs=list(shard_pairs('../data_cdn'))[k::K]
for fa,fr in pairs:
    tag=os.path.basename(fa)[6:-4]; outp=f's2/{tag}.pkl'
    if os.path.exists(outp): continue
    t0=time.time(); A,R=read_shard(fa,fr,need)
    ids=list(A.keys())
    if lim: ids=ids[:lim]
    D=D0[D0.source_id.isin(ids)].copy()
    V=vt.vet(D,A,R,C,'cpu',bootstrap_on=False) if len(D) else D
    keep=['source_id','pre_ok','posterior_done','survivor','post_error','a0_p05','a0_p50','a0_p95','fM_p50','M2_p05','M2_p50','M2_p95','M2_min','AMRF_p05','post_ess','a0_signif_post','M2_gt1000_frac','v_signif','v_triple','v_rv','v_ess','in_window','in_gap','lb_window','is_unclosed']
    V[[c for c in keep if c in V]].to_pickle(outp+'.tmp'); os.replace(outp+'.tmp',outp)
    print(tag,len(ids),int(V.survivor.sum()) if len(V) else 0,f'{time.time()-t0:.0f}s',flush=True)
    if lim: break
