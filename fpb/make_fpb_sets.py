"""Split the null shard into per-star tables and build the FP-budget injection set (130 injections into null hosts, seed 5150).
Reserves 70 nulls (never used as injection hosts here) for the round-2 blind bundle."""
import os, sys, json, glob, pickle, numpy as np, pandas as pd
sys.path.insert(0, "/workspace/gaia-dr4-bh/fpb"); import inject_lib as IL
os.chdir("/workspace/gaia-dr4-bh/fpb")
M = pd.read_csv("null_meta.csv", dtype={"source_id": "int64"}).set_index("source_id")
A = pd.concat([pd.read_csv(f, dtype={"source_id": "int64"}) for f in glob.glob("nulldata/epoch/astro_*.csv")])
R = pd.concat([pd.read_csv(f, dtype={"source_id": "int64"}) for f in glob.glob("nulldata/epoch/rv_*.csv")])
AST = dict(tuple(A.groupby("source_id"))); RV = dict(tuple(R.groupby("source_id")))
ids = [s for s in M.index if s in AST]
print("nulls with astro", len(ids), "with rv rows", sum(s in RV for s in ids))
rng = np.random.default_rng(5150); perm = [ids[i] for i in rng.permutation(len(ids))]
reserve = perm[:70]; pool = perm[70:]
json.dump(dict(reserve=[str(s) for s in reserve]), open("bundle_reserve.json", "w"))
nulls = [(s, AST[s], RV.get(s), M.loc[s].to_dict()) for s in ids]
pickle.dump(nulls, open("set_nulls.pkl", "wb"))
# injection design
spec = []
for _ in range(100): spec.append(("general", float(np.exp(rng.uniform(np.log(10), np.log(2000)))), float(rng.uniform(0, 0.9)), float(np.exp(rng.uniform(np.log(1.5), np.log(20))))))
for _ in range(10): spec.append(("alias_0.5yr", float(182.625*rng.uniform(0.95, 1.05)), float(rng.uniform(0, 0.6)), float(np.exp(rng.uniform(np.log(2), np.log(15))))))
for _ in range(10): spec.append(("alias_1yr", float(365.25*rng.uniform(0.9, 1.1)), float(rng.uniform(0, 0.6)), float(np.exp(rng.uniform(np.log(2), np.log(15))))))
for _ in range(10): spec.append(("high_e", float(np.exp(rng.uniform(np.log(30), np.log(1500)))), float(rng.uniform(0.95, 0.98)), float(np.exp(rng.uniform(np.log(2), np.log(20))))))
hosts = pool[:len(spec)]; inj = []; truth = []
for (cls, P, e, M2), h in zip(spec, hosts):
    m = M.loc[h].to_dict(); p = IL.orbit_params(m, P, e, M2, rng)
    new = int(((int(h) >> 35) << 35) | int(rng.integers(1, 2**35)))
    inj.append((new, IL.inject_astro(AST[h], p, new), IL.inject_rv(RV.get(h), p, new), m))
    truth.append(dict(id=str(new), host=str(h), cls=cls, G=float(m["phot_g_mean_mag"]), **p))
pickle.dump(inj, open("set_inj.pkl", "wb")); json.dump(truth, open("inj_truth_fpb.json", "w"), indent=0)
print("injections", len(inj), pd.Series([t["cls"] for t in truth]).value_counts().to_dict())
