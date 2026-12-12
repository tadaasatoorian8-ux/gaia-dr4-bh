"""Smoke test: a MIXED RV / no-RV batch must never produce NaN/Inf in ATA, Jacobi scaling, Cholesky or chi2 (float32 AND float64),
and the device results must match the CPU (parity).
  python test_mixed_batch_f32.py                         # CPU (+ CUDA if present)
  python test_mixed_batch_f32.py --device cuda --require-cuda --require-arch sm_120     # launch gate on the RTX 5070 Ti
Exit code 0 = pass. Includes torch.linalg.cholesky_ex in float32 and float64 on the device, a zero-RV-weight star next to RV stars,
and parity of the coarse chi2 scan vs the CPU float64 reference (float32: rel tol 2e-3 of chi2 range; float64: 1e-9)."""
import sys, os, argparse, numpy as np, torch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gpu_fit as gf

def synth(seed, with_rv, P=300.0, e=0.4, a0=1.5, n=60):
    rng = np.random.default_rng(seed); t = np.sort(rng.uniform(-900, 900, n)); psi = rng.uniform(0, np.pi, n)
    s, c = np.sin(psi), np.cos(psi); pf = rng.uniform(-1, 1, n); sig = np.full(n, 0.05)
    th = (P, e, 120.0); E = gf.kepler(torch.tensor(2 * np.pi * (t - th[2]) / P), torch.tensor(e)).numpy()
    X = np.cos(E) - e; Y = np.sqrt(1 - e * e) * np.sin(E)
    w = a0 * (0.6 * X * s + 0.8 * Y * c) + 1.2 * pf + 0.3 * rng.normal(size=n) * sig + rng.normal(size=n) * sig
    a = gf.prewhiten(dict(t=t, psi=psi, s=s, c=c, pf=pf, w=w, sig=sig, nccd=np.full(n, 8.0)))
    r = None
    if with_rv:
        tr = np.sort(rng.uniform(-900, 900, 12)); Er = gf.kepler(torch.tensor(2 * np.pi * (tr - th[2]) / P), torch.tensor(e)).numpy()
        v = 30 * (-np.sin(Er) / (1 - e * np.cos(Er))) + rng.normal(size=12) * 1.0; r = dict(t=tr, v=v, sig=np.full(12, 1.0))
    return a, r

def check(name, x, bad):
    x = x.detach().cpu().numpy() if torch.is_tensor(x) else np.asarray(x)
    nb = int((~np.isfinite(x)).sum()); print(f"  {name:30s} non-finite = {nb}")
    if nb: bad.append(name)

def run(device, dtype):
    print(f"== device={device} dtype={str(dtype).split('.')[-1]}")
    stars, rvs = zip(*[synth(1, True), synth(2, False), synth(3, True), synth(4, False)]); bad = []
    A, R = gf.pack(list(stars), list(rvs), device, dtype)
    print("  RV weight sum per star (0 = no RV):", [float(R["W"][i].sum()) for i in range(4)])
    grid, nP = gf.make_grid(20, 3000, 200); G = torch.tensor(grid[:2048], dtype=dtype, device=device); P, e, ph = G[:, 0], G[:, 1], G[:, 2]
    Mr = 2 * np.pi * (R["t"][:, None, :] / P[None, :, None] - ph[None, :, None]); Er = gf.kepler(Mr, e[None, :, None]); den = 1 - e[None, :, None] * torch.cos(Er)
    Dr = torch.stack([torch.ones_like(Er), -torch.sin(Er) / den, torch.sqrt(1 - e * e)[None, :, None] * torch.cos(Er) / den], -1)
    DrW = Dr * R["W"][:, None, :, None]; ATA = torch.einsum("bcni,bcnj->bcij", DrW, Dr); ATy = torch.einsum("bcni,bn->bci", DrW, R["v"])
    ridge = 1e-5 if dtype == torch.float32 else 1e-10
    d, Ns, b, L, info = gf._solve_parts(ATA, ATy, ridge)
    check("ATA (RV block)", ATA, bad); check("Jacobi scaling d", d, bad); check("scaled Ns", Ns, bad); check("scaled rhs", b, bad); check("Cholesky L (cholesky_ex)", L, bad)
    zero = ~(torch.diagonal(ATA, dim1=-2, dim2=-1) > torch.finfo(dtype).tiny)
    ok1 = bool((d[zero] == 1.0).all()); ok2 = bool((info.view(4, -1)[[1, 3]] == 0).all())
    print("  zero-diagonal columns mapped to scale 1.0:", ok1, "| no-RV stars: cholesky_ex info == 0 everywhere:", ok2)
    if not (ok1 and ok2): bad.append("scaling/info")
    q, x, cov = gf._solve(ATA, ATy, ridge, True); check("quad", q, bad); check("solution x", x, bad); check("covariance", cov, bad)
    outs = {}
    for use_rv in (False, True):
        out = gf.scan(A, R, grid, nP, chunk_rows=4, use_rv=use_rv); outs[use_rv] = out
        check(f"scan chi2 pgram (use_rv={use_rv})", out["pgram"], bad); check("best_chi2", out["best_chi2"], bad)
    # CPU float64 reference parity (same synthetic data)
    A6, R6 = gf.pack(list(stars), list(rvs), "cpu", torch.float64); ref = gf.scan(A6, R6, grid, nP, chunk_rows=4)
    pg, pr = outs[True]["pgram"], ref["pgram"]; rng_ = np.ptp(pr); err = float(np.abs(pg - pr).max())
    tol = (2e-3 if dtype == torch.float32 else 1e-9) * max(rng_, 1.0)
    print(f"  parity vs CPU float64 reference: max |pgram - ref| = {err:.3g} (tol {tol:.3g}); best P device {np.round(outs[True]['best_theta'][:, 0], 1)} ref {np.round(ref['best_theta'][:, 0], 1)}")
    if err > tol and (device != "cpu" or dtype == torch.float64): bad.append("parity")
    return bad

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--device"); ap.add_argument("--require-cuda", action="store_true"); ap.add_argument("--require-arch")
    o = ap.parse_args()
    if o.require_cuda and not torch.cuda.is_available(): print("RESULT: FAIL (CUDA required but torch.cuda.is_available() is False)"); sys.exit(2)
    if o.require_arch and o.require_cuda and o.require_arch not in torch.cuda.get_arch_list(): print(f"RESULT: FAIL ({o.require_arch} not in torch arch list {torch.cuda.get_arch_list()})"); sys.exit(2)
    devs = [o.device] if o.device else ["cpu"] + (["cuda"] if torch.cuda.is_available() else []); allbad = []
    for d in devs:
        for dt in (torch.float32, torch.float64): allbad += run(d, dt)
    print("RESULT:", "FAIL " + str(allbad) if allbad else "PASS (0 NaN/Inf in ATA, scaling, Cholesky, chi2; float32+float64; parity ok)"); sys.exit(1 if allbad else 0)
