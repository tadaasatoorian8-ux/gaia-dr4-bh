import os, sys, json, pickle, multiprocessing as mp
os.environ["NT"] = "1"; os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"; os.environ["MKL_NUM_THREADS"] = "1"
sys.path.insert(0, "/workspace/gaia-dr4-bh/fpb")
def work(x):
    import pipeline as PL, traceback
    sid, A, R, m = x
    try: return PL.run_star(sid, A, R, m)
    except Exception as ex: return dict(source_id=str(sid), status="error", error=traceback.format_exc()[-300:], strong=False)
if __name__ == "__main__":
    name = sys.argv[1]; nw = int(sys.argv[2]) if len(sys.argv) > 2 else 7
    S = pickle.load(open(f"/workspace/gaia-dr4-bh/fpb/set_{name}.pkl", "rb"))
    out = f"/workspace/gaia-dr4-bh/fpb/res_{name}.jsonl"
    done = set()
    if os.path.exists(out): done = {json.loads(l)["source_id"] for l in open(out)}
    todo = [x for x in S if str(x[0]) not in done]
    print(name, len(S), "todo", len(todo), flush=True)
    with mp.get_context("fork").Pool(nw, maxtasksperchild=20) as pool, open(out, "a") as f:
        for i, r in enumerate(pool.imap_unordered(work, todo, chunksize=1)):
            f.write(json.dumps(r, default=str) + "\n"); f.flush()
            if i % 10 == 0: print(i, r["source_id"], r.get("strong"), r.get("fails"), r.get("seconds"), flush=True)
    print("DONE", name, flush=True)
