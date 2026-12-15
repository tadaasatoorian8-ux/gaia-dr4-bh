
import sys, time, numpy as np, pandas as pd, torch
sys.path.insert(0, "code"); import vetting as vt, run_hunt
torch.set_num_threads(3)
C = pd.read_pickle("out/cands_stage1.pkl"); T0 = pd.read_csv("targets_subset_20261213_113517.csv", nrows=1)
D = C[[c for c in C.columns if c in set(T0.columns) or c in run_hunt.RES_COLS]].copy()
A = pd.read_csv("out/epoch_astro_cands.csv"); R = pd.read_csv("out/epoch_rv_cands.csv")
AST = dict(tuple(A.groupby("source_id"))); RV = dict(tuple(R.groupby("source_id")))
t=time.time(); V = vt.vet(D, AST, RV, vt.load_cal("code/crowd_calibration.csv"), "cpu", bootstrap_on=False)
V.to_pickle("out/vetted_stage2.pkl"); print("stage2 done", round(time.time()-t))
