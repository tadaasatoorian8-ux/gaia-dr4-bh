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
            "edge_P", "edge_e", "seconds"]

def open_db(path):
    db = sqlite3.connect(path); db.execute("PRAGMA journal_mode=WAL")
    have = [r[1] for r in db.execute("PRAGMA table_info(results)")]
    if have and have != RES_COLS: db.execute("DROP TABLE results"); have = []      # schema changed (v1 -> v2): recompute
    if not have: db.execute(f"CREATE TABLE results({', '.join(c + (' INTEGER PRIMARY KEY' if c == 'source_id' else '') for c in RES_COLS)})")
    return db

def load_epochs(data):
    A = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(f"{data}/epoch/astro_*.csv")) if os.path.getsize(f) > 0], ignore_index=True)
    rvf = [f for f in sorted(glob.glob(f"{data}/epoch/rv_*.csv")) if os.path.getsize(f) > 0]
    R = pd.concat([pd.read_csv(f) for f in rvf], ignore_index=True) if rvf else pd.DataFrame(columns=["source_id"])
    return dict(tuple(A.groupby("source_id"))), dict(tuple(R.groupby("source_id")))

def fit_sources(ids, AST, RV, dev, dt, grid, nP, chunk_rows, flags=None, topk=48):
    """Fit a list of source_ids; returns list of result dicts (also used by validate_v2.py)."""
    stars, rvs, keep, rows = [], [], [], []
    for sid in ids:
        try:
            a = gf.bin_astro(AST[sid], None if flags is None else flags.get(sid)) if sid in AST else None
            if a is None: rows.append(dict(source_id=sid, status="no_astro")); continue
            stars.append(gf.prewhiten(a)); rvs.append(gf.clean_rv(RV.get(sid))); keep.append(sid)
        except Exception as ex: rows.append(dict(source_id=sid, status="load_error:" + str(ex)[:60]))
    if keep:
        try: out = gf.fit_batch(stars, rvs, dev, dt, grid, nP, chunk_rows, topk)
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
    o = ap.parse_args(); dev = gf.pick_device(o.device)
    dt = getattr(torch, o.dtype) if o.dtype else (torch.float32 if dev != "cpu" else torch.float64)
    chunk_rows = o.chunk_rows or (8 if dev == "cuda" else 4)
    if dev == "cuda": torch.backends.cuda.matmul.allow_tf32 = False
    db = open_db(f"{o.data}/state.sqlite")
    done = {r[0] for r in db.execute("SELECT source_id FROM results")}
    targets = pd.read_csv(f"{o.data}/targets.csv"); todo = [int(s) for s in targets.source_id if int(s) not in done]
    if o.limit: todo = todo[:o.limit]
    AST, RV = load_epochs(o.data)
    have = {r[0] for r in db.execute("SELECT source_id FROM fetched")} if db.execute("SELECT name FROM sqlite_master WHERE name='fetched'").fetchone() else set(AST)
    n_wait = sum(1 for s in todo if s not in have and s not in AST); todo = [s for s in todo if s in have or s in AST]
    if n_wait: print(f"{n_wait} targets not downloaded yet (rerun after fetch_targets.py finishes)")
    grid, nP = gf.make_grid(o.pmin, o.pmax, o.np)
    print(f"device={dev} coarse dtype={dt} targets={len(targets)} done={len(done)} todo={len(todo)} grid={len(grid)}", flush=True)
    t_all = time.time(); n_ok = 0
    for b0 in range(0, len(todo), o.batch_size):
        ids = todo[b0:b0 + o.batch_size]; t0 = time.time()
        rows = fit_sources(ids, AST, RV, dev, dt, grid, nP, chunk_rows, topk=o.topk); dtb = time.time() - t0
        n_ok += sum(1 for d in rows if d.get("status") == "ok")
        for d in rows: d["seconds"] = dtb / len(ids)
        def clean(k, v):
            if k == "source_id": return int(v)                     # NEVER via float: Gaia ids exceed 2**53
            if v is None or (isinstance(v, (float, np.floating)) and not np.isfinite(v)): return None
            return float(v) if isinstance(v, (np.floating, np.integer, float, int)) and not isinstance(v, bool) else v
        db.executemany(f"INSERT OR REPLACE INTO results VALUES ({','.join('?' * len(RES_COLS))})", [tuple(clean(k, d.get(k)) for k in RES_COLS) for d in rows]); db.commit()
        print(f"batch {b0 // o.batch_size}: {len(ids)} stars, {dtb:.1f}s ({dtb / len(ids):.2f} s/star)", flush=True)
    print(f"finished: {n_ok} fitted in {time.time() - t_all:.1f}s")
    pd.read_sql("SELECT * FROM results", db).to_csv(f"{o.data}/results.csv", index=False)

if __name__ == "__main__":
    main()
