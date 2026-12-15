
import sys, time, numpy as np, pandas as pd, torch
sys.path.insert(0, "code"); import vetting as vt, gpu_fit as gf
k, K, nb = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); torch.set_num_threads(1)
C = pd.read_pickle("out/cands_stage1.pkl").sort_values("source_id").iloc[k::K]
A = pd.read_csv("out/epoch_astro_cands.csv"); R = pd.read_csv("out/epoch_rv_cands.csv")
AST = dict(tuple(A.groupby("source_id"))); RV = dict(tuple(R.groupby("source_id")))
rng = np.random.default_rng(3+k); rows=[]
for _, row in C.iterrows():
    sid=int(row.source_id); a = gf.prewhiten(gf.bin_astro(AST[sid])); r = gf.clean_rv(RV.get(sid)); t=time.time()
    try:
        bf, pc = vt.bootstrap(a, r, row.P, bool(row.is_unclosed), nb, "cpu", torch.float64, rng)
        rows.append(dict(source_id=sid, boot_frac=bf, Pb16=pc[0], Pb50=pc[1], Pb84=pc[2], n_boot=nb))
        vt.plot(a, r, row, (row.P, row.e, row.Tp), f"out/plots/{sid}.png") if False else None
    except Exception as ex: rows.append(dict(source_id=sid, boot_error=str(ex)[:80]))
    print(sid, rows[-1].get("boot_frac"), round(time.time()-t,1), flush=True)
    pd.DataFrame(rows).to_csv(f"out/boot_{k}.csv", index=False)
