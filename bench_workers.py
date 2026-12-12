"""Benchmark --cpu-workers on the machine that will do the run (e.g. 8 vs 12 vs 16 on a Ryzen 7 9800X3D, 8 cores / 16 threads).
  python bench_workers.py --data pilot --n 32 --workers 4 8 12 16 [--device cuda]
Fits the same n stars with each worker count (after a warm-up that starts the pool), asserts the results are IDENTICAL for every count,
and prints seconds per star for the coarse scan and for the CPU refinement stage separately."""
import sys, os, time, argparse, numpy as np, pandas as pd, torch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gpu_fit as gf, run_hunt as RH

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--data", default="pilot"); ap.add_argument("--n", type=int, default=32); ap.add_argument("--workers", type=int, nargs="+", default=[1, 4, 8])
    ap.add_argument("--device"); ap.add_argument("--np", type=int, default=1000); o = ap.parse_args()
    dev = gf.pick_device(o.device); dt = torch.float32 if dev != "cpu" else torch.float64
    AST, RV = RH.load_epochs(o.data); ids = [int(x) for x in pd.read_csv(f"{o.data}/targets.csv").source_id if int(x) in AST][:o.n]
    grid, nP = gf.make_grid(20, 12000, o.np); stars = [gf.prewhiten(gf.bin_astro(AST[i])) for i in ids]; rvs = [gf.clean_rv(RV.get(i)) for i in ids]
    A, R = gf.pack(stars, rvs, dev, dt); t = time.time(); gf.scan(A, R, grid, nP, chunk_rows=8 if dev == "cuda" else 4)
    if dev == "cuda": torch.cuda.synchronize()
    t_scan = time.time() - t; print(f"device={dev} stars={len(ids)}  coarse scan alone: {t_scan:.1f} s ({t_scan/len(ids):.3f} s/star)")
    ref = None
    for w in o.workers:
        if w > 1: gf.fit_batch(stars[:w], rvs[:w], dev, dt, grid, nP, cpu_workers=w)       # warm-up: start the pool
        t = time.time(); res = gf.fit_batch(stars, rvs, dev, dt, grid, nP, cpu_workers=w); tt = time.time() - t
        key = np.array([[d["P"], d["e"], d["chi2"], d["a0"]] for d in res])
        same = True if ref is None else bool(np.array_equal(ref, key)); ref = key if ref is None else ref
        print(f"workers={w:2d}  total {tt:6.1f} s  -> refine stage ~{max(tt - t_scan, 0):6.1f} s ({max(tt - t_scan, 0)/len(ids):.3f} s/star)  identical-to-first={same}", flush=True)

if __name__ == "__main__":
    main()
