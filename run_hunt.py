"""End-to-end resumable runner (v2): epoch files -> float32 coarse GPU scan -> float64 top-K rescoring + refinement -> SQLite.

  python run_hunt.py --data data --batch-size 256                    # RTX 5070 Ti: float32 coarse scan, float64 final
  python run_hunt.py --data pilot --device cpu --batch-size 20 --np 1000
Resumable: Ctrl+C and rerun (SQLite WAL, results table keyed by source_id).
"""
import argparse, glob, os, sqlite3, sys, time
import numpy as np, pandas as pd, torch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gpu_fit as gf

RES_COLS = ["source_id", "status", "n_fov", "n_rv_epochs", "n_rv", "P", "e", "Tp", "chi2", "chi2_astro", "chi2_rv", "s2_astro", "plx_fit", "plx_fit_err",
            "A", "B", "F", "G", "a0", "a0_err_lin", "a0_signif", "inc", "omega", "Omega_node", "omega_rv", "omega_diff180", "K_obs", "K_obs_err",
            "gamma", "chi2_5p", "chi2_7p", "chi2_9p", "P_alt1", "dchi2_alt1", "P_alt2", "dchi2_alt2", "t_span", "chi2_coarse32", "P_coarse32",
            "edge_P", "edge_e", "gain_total", "gain_top3", "spike_top3_frac", "seconds"]

def open_db(path):
    db = sqlite3.connect(path); db.execute("PRAGMA journal_mode=WAL")
    have = [r[1] for r in db.execute("PRAGMA table_info(results)")]
    if have and have != RES_COLS: db.execute("DROP TABLE results"); have = []      # schema changed (v1 -> v2): recompute
    if not have: db.execute(f"CREATE TABLE results({', '.join(c + (' INTEGER PRIMARY KEY' if c == 'source_id' else '') for c in RES_COLS)})")
    return db

def _tag(path): return os.path.basename(path).split("_")[1]            # astro_b0000005_<ts>.csv -> b0000005

def shard_pairs(data):
    """(astro_file, rv_file or None) for every downloaded shard, in batch order. One shard = one DataLink batch (50 ids anonymous, 5000 authenticated)."""
    R = {_tag(f): f for f in glob.glob(f"{data}/epoch/rv_*.csv") if os.path.getsize(f) > 0}
    for f in sorted(glob.glob(f"{data}/epoch/astro_*.csv")):
        if os.path.getsize(f) > 0: yield f, R.get(_tag(f))

def read_shard(fa, fr, ids=None):
    """-> ({source_id: astro rows}, {source_id: rv rows}) for ONE shard (optionally keeping only ids)."""
    A = pd.read_csv(fa); R = pd.read_csv(fr) if fr else pd.DataFrame(columns=["source_id"])
    if ids is not None: A = A[A.source_id.isin(ids)]; R = R[R.source_id.isin(ids)]
    return dict(tuple(A.groupby("source_id"))), dict(tuple(R.groupby("source_id")))

def load_epochs(data, ids=None):
    """Everything at once (small data / validation) or only the given ids (streams shard by shard: peak RAM = one shard).
    A full 362k-star slice is ~78 GB of astrometry CSV (0.215 MB/star measured on the pilot): never load it whole."""
    AST, RV = {}, {}; ids = None if ids is None else set(int(i) for i in ids)
    for fa, fr in shard_pairs(data):
        a, r = read_shard(fa, fr, ids); AST.update(a); RV.update(r)
    return AST, RV

def fit_sources(ids, AST, RV, dev, dt, grid, nP, chunk_rows, flags=None, topk=48, cpu_workers=1):
    """Fit a list of source_ids; returns list of result dicts (also used by validate_v2.py)."""
    stars, rvs, keep, rows = [], [], [], []
    for sid in ids:
        try:
            a = gf.bin_astro(AST[sid], None if flags is None else flags.get(sid)) if sid in AST else None
            if a is None: rows.append(dict(source_id=sid, status="no_astro")); continue
            stars.append(gf.prewhiten(a)); rvs.append(gf.clean_rv(RV.get(sid))); keep.append(sid)
        except Exception as ex: rows.append(dict(source_id=sid, status="load_error:" + str(ex)[:60]))
    if keep:
        try: out = gf.fit_batch(stars, rvs, dev, dt, grid, nP, chunk_rows, topk, cpu_workers=cpu_workers)
        except Exception as ex:
            out = []
            for a, r, sid in zip(stars, rvs, keep):
                try: out.append(gf.fit_batch([a], [r], dev, dt, grid, nP, chunk_rows, topk)[0])
                except Exception as e2: out.append(dict(status="fit_error:" + str(e2)[:60]))
        for sid, d, r in zip(keep, out, rvs):
            d["source_id"] = sid; d.setdefault("status", "ok" if np.isfinite(d.get("chi2", np.nan)) else "nan")
            d["n_rv_epochs"] = len(RV[sid]) if sid in RV else 0; d["n_rv"] = 0 if r is None else len(r["t"]); rows.append(d)
    return rows

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default="data"); ap.add_argument("--batch-size", type=int, default=256)
    ap.add_argument("--device"); ap.add_argument("--dtype", choices=["float32", "float64"]); ap.add_argument("--chunk-rows", type=int, default=0)
    ap.add_argument("--pmin", type=float, default=20); ap.add_argument("--pmax", type=float, default=12000)
    ap.add_argument("--np", type=int, default=2500); ap.add_argument("--limit", type=int, default=0); ap.add_argument("--topk", type=int, default=48)
    ap.add_argument("--cpu-workers", type=int, default=gf.default_cpu_workers(), help="threads for the float64 top-k rescore + Powell refinement per star")
    o = ap.parse_args(); dev = gf.pick_device(o.device)
    dt = getattr(torch, o.dtype) if o.dtype else (torch.float32 if dev != "cpu" else torch.float64)
    chunk_rows = o.chunk_rows or (8 if dev == "cuda" else 4)
    if dev == "cuda": torch.backends.cuda.matmul.allow_tf32 = False
    db = open_db(f"{o.data}/state.sqlite")
    done = {r[0] for r in db.execute("SELECT source_id FROM results")}
    targets = pd.read_csv(f"{o.data}/targets.csv"); todo = [int(s) for s in targets.source_id if int(s) not in done]
    if o.limit: todo = todo[:o.limit]
    todo_set = set(todo); seen = set()
    grid, nP = gf.make_grid(o.pmin, o.pmax, o.np)
    print(f"device={dev} coarse dtype={dt} targets={len(targets)} done={len(done)} todo={len(todo)} grid={len(grid)} cpu_workers={o.cpu_workers}", flush=True)
    t_all = time.time(); n_ok = 0; nb = 0; bufA, bufR = {}, {}
    def clean(k, v):
        if k == "source_id": return int(v)                     # NEVER via float: Gaia ids exceed 2**53
        if v is None or (isinstance(v, (float, np.floating)) and not np.isfinite(v)): return None
        return float(v) if isinstance(v, (np.floating, np.integer, float, int)) and not isinstance(v, bool) else v
    def flush(ids):
        nonlocal n_ok, nb
        t0 = time.time(); rows = fit_sources(ids, bufA, bufR, dev, dt, grid, nP, chunk_rows, topk=o.topk, cpu_workers=o.cpu_workers); dtb = time.time() - t0
        n_ok += sum(1 for d in rows if d.get("status") == "ok")
        for d in rows: d["seconds"] = dtb / len(ids)
        db.executemany(f"INSERT OR REPLACE INTO results VALUES ({','.join('?' * len(RES_COLS))})", [tuple(clean(k, d.get(k)) for k in RES_COLS) for d in rows]); db.commit()
        print(f"batch {nb}: {len(ids)} stars, {dtb:.1f}s ({dtb / len(ids):.2f} s/star)", flush=True); nb += 1
        for i in ids: bufA.pop(i, None); bufR.pop(i, None)
    for fa, fr in shard_pairs(o.data):                          # stream shard by shard: peak RAM = one shard + one batch
        a, r = read_shard(fa, fr, todo_set); bufA.update(a); bufR.update(r); seen.update(a)
        while len(bufA) >= o.batch_size: flush(list(bufA)[:o.batch_size])
    if bufA: flush(list(bufA))
    if todo_set - seen: print(f"{len(todo_set - seen)} targets not downloaded yet (rerun after fetch_targets.py finishes)")
    print(f"finished: {n_ok} fitted in {time.time() - t_all:.1f}s")
    pd.read_sql("SELECT * FROM results", db).to_csv(f"{o.data}/results.csv", index=False)

if __name__ == "__main__":
    main()
