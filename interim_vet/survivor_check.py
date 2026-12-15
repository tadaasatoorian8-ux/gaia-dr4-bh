
import sys, json, glob, time, numpy as np, pandas as pd, torch
sys.path.insert(0,"code"); import vetting as vt, gpu_fit as gf
torch.set_num_threads(3)
R={x["source_id"]:x for f in glob.glob("out/batch_?.json") for x in json.load(open(f))}
for sid in [4056610153216979328,4069908677544774400,4104189869561306752,4050746040982762624]:
    x=R[sid]; print(sid,{k:v for k,v in x.items() if k.startswith("stg2_") or k in("evolved","pre_vetoes","AMRF","A_triple","phot_g_mean_mag","ruwe","P_alt1","dchi2_alt1","free_K","chi2_freeK","K_obs","K_obs_err","K_pred","rv_std")})
# extended bootstrap on 4 leads (300 resamples, 2 seeds)
T=pd.read_csv("targets_pending16.csv")
for sid in [4056610153216979328,4069908677544774400,4104189869561306752,4050746040982762624]:
    x=R[sid]; A=pd.read_csv(f"out/astro_{sid}.csv"); import os
    Rv=pd.read_csv(f"out/rv_{sid}.csv") if os.path.exists(f"out/rv_{sid}.csv") else None
    a=gf.prewhiten(gf.bin_astro(A)); r=gf.clean_rv(Rv)
    for seed in (11,12):
        bf,pc=vt.bootstrap(a,r,x["P"],False,300,"cpu",torch.float64,np.random.default_rng(seed)); print(sid,"boot300 seed",seed,bf,[round(float(v),2) for v in pc],flush=True)
