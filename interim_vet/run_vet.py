
import sys, time, numpy as np, pandas as pd, torch
sys.path.insert(0, "code"); import vetting as vt
torch.set_num_threads(int(sys.argv[3]) if len(sys.argv)>3 else 6)
TS="20261213_113517"
C = pd.read_pickle("out/cands_stage1.pkl")
raw = [c for c in C.columns if c in set(pd.read_csv(f"targets_subset_{TS}.csv", nrows=1).columns) or c in __import__("run_hunt").RES_COLS]
D = C[raw].copy()
lim = int(sys.argv[1]); nboot = int(sys.argv[2])
if lim: D = D.head(lim)
A = pd.read_csv("out/epoch_astro_cands.csv"); R = pd.read_csv("out/epoch_rv_cands.csv")
AST = dict(tuple(A.groupby("source_id"))); RV = dict(tuple(R.groupby("source_id")))
t=time.time()
V = vt.vet(D, AST, RV, vt.load_cal("code/crowd_calibration.csv"), "cpu", n_boot=nboot, max_post=0, max_boot=100, outdir="out")
print("elapsed", round(time.time()-t,1), "s for", len(D))
V.to_pickle(f"out/vetted_cands_lim{lim}_b{nboot}.pkl")
cols=["source_id","M1","M2_p05","M2_p50","M2_p95","M2_min","a0_signif_post","post_ess","AMRF_p05","A_triple","v_signif","v_triple","v_rv","v_ess","K_ratio","boot_frac","survivor","candidate","post_error"]
print(V[[c for c in cols if c in V]].to_string(index=False, float_format=lambda x:f"{x:.3g}"))
