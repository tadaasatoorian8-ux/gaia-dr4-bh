"""Supplementary null on the REAL target population: random hunt targets (acceleration-solution stars, all RUWE), epoch astrometry with the 5-parameter
residuals randomly permuted across FOV transits (times, scan angles, parallax factors, errors and the 5p solution unchanged; any coherent orbit or
acceleration signal destroyed, noise amplitude/outliers kept). Every orbit-like result is a false positive."""
import os, sys, glob, pickle, numpy as np, pandas as pd, json
sys.path.insert(0, "/workspace/gaia-dr4-bh/interim_vet/code"); import gpu_fit as gf
os.chdir("/workspace/gaia-dr4-bh"); rng = np.random.default_rng(20261214)
T = pd.read_csv("interim_vet/final/targets.csv", dtype={"source_id": "int64"}).set_index("source_id")
files = sorted(glob.glob("data_cdn/epoch/astro_*.csv")); pick = [files[i] for i in rng.choice(len(files), 14, replace=False)]
out = []; skipped = 0; wrote = 0
for f in pick:
    A = pd.read_csv(f, dtype={"source_id": "int64"})
    rf = f.replace("astro_", "rv_"); R = pd.read_csv(rf, dtype={"source_id": "int64"}) if os.path.exists(rf) else None
    ids = [s for s in A.source_id.unique() if s in T.index]
    for s in rng.permutation(ids)[:30]:
        Ai = A[A.source_id == s].reset_index(drop=True); a = gf.bin_astro(Ai)
        keep = []
        for rr in Ai.itertuples():
            w = gf._arr(rr.centroid_pos_al); n = w.size; e = gf._arr(rr.centroid_pos_error_al, n); t = gf._arr(rr.obs_time_tcb, n); psi = gf._arr(rr.scan_pos_angle, n); u = np.resize(gf._arr(str(rr.used_by_agis_al), n), n)
            keep.append(bool((np.isfinite(w) & np.isfinite(e) & (e > 0) & (u > 0) & np.isfinite(t) & np.isfinite(psi)).sum() > 0))
        keep = np.array(keep)
        if a is None or keep.sum() != len(a["t"]): skipped += 1; continue
        p, _, _ = gf.wls(gf.base_design(a), a["w"], a["sig"]); r = a["w"] - gf.base_design(a) @ p
        dd = r[rng.permutation(len(r))] - r; d = np.zeros(len(Ai)); d[keep] = dd
        def shift(row, dk):
            w = gf._arr(row); return "(" + ", ".join("NaN" if not np.isfinite(x) else repr(float(x)) for x in w + dk) + ")"
        Ai["centroid_pos_al"] = [shift(x, dk) for x, dk in zip(Ai.centroid_pos_al, d)]
        m = T.loc[s].to_dict(); m["evolved"] = bool(m.get("evolved", False))
        out.append((int(s), Ai, None if R is None else R[R.source_id == s], m))
    print(f, len(out), flush=True)
pickle.dump(out, open("fpb/set_scr.pkl", "wb")); print("scrambled stars", len(out), "skipped", skipped)
print("ruwe median", np.nanmedian([x[3]["ruwe"] for x in out]), "G median", np.nanmedian([x[3]["phot_g_mean_mag"] for x in out]))
