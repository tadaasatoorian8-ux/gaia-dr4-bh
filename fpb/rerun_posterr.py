"""Re-run the real stars whose Stage-2 posterior crashed ('list index out of range') in the hunt. Same pipeline; gf.posterior is wrapped so that a crash is retried with seed+1..+5."""
import os, sys, json, glob, subprocess, multiprocessing as mp
os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", NT="1")
sys.path.insert(0, "/workspace/gaia-dr4-bh/fpb")
B = "/workspace/gaia-dr4-bh/"
def work(sid):
    import pandas as pd, numpy as np, pipeline as PL, traceback
    gf = PL.gf; orig = gf.posterior; info = {"retries": 0}
    def wrap(*a, **k):
        s0 = k.get("seed", 0)
        for j in range(6):
            k["seed"] = s0 + j
            try: return orig(*a, **k)
            except IndexError: info["retries"] = j + 1
        raise IndexError("posterior crashed on all 6 seeds")
    gf.posterior = wrap
    T = pd.read_csv(B + "interim_vet/final/targets.csv", dtype={"source_id": "int64"}).set_index("source_id")
    m = T.loc[sid].to_dict(); m["evolved"] = bool(m.get("evolved", False))
    A = pd.read_csv(B + f"fpb/posterr_epochs/astro_{sid}.csv"); fr = B + f"fpb/posterr_epochs/rv_{sid}.csv"
    R = pd.read_csv(fr) if os.path.exists(fr) else None
    try:
        r = PL.run_star(sid, A, R, m); r["retries"] = info["retries"]; return r
    except Exception: return dict(source_id=str(sid), status="error", error=traceback.format_exc()[-300:], strong=False)
if __name__ == "__main__":
    import pandas as pd
    V = pd.read_csv(B + "final_vet/vetted.csv", usecols=["source_id", "post_error", "P", "e", "a0_signif"], low_memory=False)
    ids = V[V.post_error.notna()].source_id.astype("int64").tolist(); print(len(ids), "stars", flush=True)
    d = B + "fpb/posterr_epochs"; os.makedirs(d, exist_ok=True)
    if not os.path.exists(d + "/done"):
        open(d + "/ids.txt", "w").write("\n".join(f",{i}," for i in ids) + "\n")
        fl = subprocess.run(f"ls {B}data_cdn/epoch/*.csv | xargs -P 8 -n 6 grep -lF -f {d}/ids.txt", shell=True, capture_output=True, text=True).stdout.split()
        print(len(fl), "files hit", flush=True)
        A, R = [], []
        for f in fl:
            df = pd.read_csv(f, dtype={"source_id": "int64"}); df = df[df.source_id.isin(ids)]
            if len(df): (A if "astro_" in os.path.basename(f) else R).append(df)
        A = pd.concat(A); R = pd.concat(R) if R else None
        for s, g in A.groupby("source_id"): g.to_csv(f"{d}/astro_{s}.csv", index=False)
        if R is not None:
            for s, g in R.groupby("source_id"): g.to_csv(f"{d}/rv_{s}.csv", index=False)
        open(d + "/done", "w").write("1")
    with mp.get_context("fork").Pool(7) as pool, open(B + "fpb/res_posterr.jsonl", "w") as f:
        for r in pool.imap_unordered(work, ids): f.write(json.dumps(r, default=str) + "\n"); f.flush(); print(r["source_id"], r.get("strong"), r.get("fails"), r.get("retries"), flush=True)
    print("DONE")
