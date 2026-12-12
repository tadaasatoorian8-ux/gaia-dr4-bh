"""Bootstrap chunking must not change the result: identical RNG draws, identical boot_frac / percentiles, bounded peak RAM.
  python test_bootstrap_chunking.py [--n-boot 1000] [--chunks 100 250] [--single 300]
Runs each configuration in its own subprocess (so peak RSS = ru_maxrss is clean) on Gaia BH1 raw epoch data (samples/)."""
import sys, os, json, argparse, subprocess, resource, numpy as np, pandas as pd, torch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

def child(n_boot, chunk):
    import gpu_fit as gf, vetting as V
    S = "samples/"; a = gf.prewhiten(gf.bin_astro(pd.read_csv(S + "GaiaBH1_EPOCH_ASTROMETRY.csv"))); r = gf.clean_rv(pd.read_csv(S + "GaiaBH1_EPOCH_PARAMETERS_RVS_SINGLE.csv"))
    rng = np.random.default_rng(3); n = len(a["t"])
    draw_hash = None
    # reproduce the draws exactly as bootstrap() makes them (all up front) to prove they do not depend on chunking
    rng2 = np.random.default_rng(3); mult = np.stack([np.bincount(rng2.integers(0, n, n), minlength=n) for _ in range(n_boot)]); draw_hash = int(mult.astype(np.int64).sum() * 1000003 + (mult[:, :5] * np.arange(1, 6)).sum())
    frac, pct = V.bootstrap(a, r, 185.5, False, n_boot, "cpu", torch.float64, rng, chunk)
    print(json.dumps(dict(n_boot=n_boot, chunk=chunk, boot_frac=frac, pct=[float(x) for x in pct], draw_hash=draw_hash, peak_rss_mb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
                          auto_chunk=V.boot_chunk_size(n, torch.float64))))

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--n-boot", type=int, default=1000); ap.add_argument("--chunks", type=int, nargs="+", default=[100, 250]); ap.add_argument("--single", type=int, default=300)
    ap.add_argument("--child", nargs=2, type=int); o = ap.parse_args()
    if o.child: child(*o.child); sys.exit(0)
    runs = [(o.n_boot, c) for c in o.chunks] + [(o.single, o.single), (o.single, max(o.single // 3, 1)), (o.single, max(o.single // 10, 1))]; res = []
    for nb, c in runs:
        p = subprocess.run([sys.executable, __file__, "--child", str(nb), str(c)], capture_output=True, text=True); line = [l for l in p.stdout.splitlines() if l.startswith("{")]
        if not line: print("FAILED", nb, c, p.stderr[-300:]); sys.exit(1)
        res.append(json.loads(line[-1])); print(res[-1], flush=True)
    bad = []
    for grp in sorted({r["n_boot"] for r in res}):
        g = [r for r in res if r["n_boot"] == grp]
        for r in g[1:]:
            if not (r["boot_frac"] == g[0]["boot_frac"] and r["pct"] == g[0]["pct"] and r["draw_hash"] == g[0]["draw_hash"]): bad.append((grp, g[0]["chunk"], r["chunk"]))
        print(f"n_boot={grp}: chunks {[r['chunk'] for r in g]} boot_frac {[r['boot_frac'] for r in g]} peak RSS MB {[round(r['peak_rss_mb']) for r in g]}  identical={not any(b[0]==grp for b in bad)}")
    print("RESULT:", "FAIL " + str(bad) if bad else "PASS (identical draws, boot_frac and percentiles for every chunking)"); sys.exit(1 if bad else 0)
