"""GPU-batched orbit fitting of Gaia DR4 epoch astrometry (AL, FOV-binned) + RVS epoch RVs.   (v2, audited)

Model for theta = (P [d], e, Tp [d rel. J2017.5]):
  AL:  w_k = da* s_k + dd c_k + plx pf_k + mua* tau_k s_k + mud* tau_k c_k + (B X + G Y) s_k + (A X + F Y) c_k
  RV:  v_j = gamma + c1 Xdot_j + c2 Ydot_j,   c1 = K sqrt(1-e^2) sin(omega), c2 = K sqrt(1-e^2) cos(omega)
Linear parameters are profiled out by batched weighted normal equations.

v2 pipeline per batch of stars
  1. coarse float32 scan over (P, e, Tp-phase) on the GPU (Jacobi-scaled + small ridge: speed only);
  2. top-K distinct periodogram peaks re-scored in float64 with NO ridge bias (their full e x phase cells);
  3. float64 batched local refinement of the best 3 distinct peaks -> final theta, alias peaks (dchi2_alt1/2).
Uncertainties: posterior() = population-Monte-Carlo importance sampling over (P, e, Tp) with the linear
parameters (incl. parallax) drawn from their conditional Gaussian -> a0, parallax, f_M, M2 percentiles.
"""
import sys, ast, math, time, numpy as np, pandas as pd, torch

REF_DAYS = 2739.375          # J2017.5 - J2010.0 [d]; DR4 t_periastron is relative to J2017.5
NS_PER_DAY = 86400e9
KMS_PER_AU_YR = 4.740470446
F64 = torch.float64
if hasattr(torch.backends, 'cuda') and hasattr(torch.backends.cuda, 'matmul'):
    torch.backends.cuda.matmul.allow_tf32 = False

def pick_device(pref=None):
    if pref: return pref
    if torch.cuda.is_available(): return "cuda"
    if getattr(torch.backends, "mps", None) and torch.backends.mps.is_available(): return "mps"
    return "cpu"

def _arr(s, n=None):
    if isinstance(s, str) and s.startswith("("):
        s2 = s.replace("NaN", "None").replace("nan", "None").replace("true", "1").replace("false", "0").replace("True", "1").replace("False", "0")
        a = np.array([np.nan if x is None else x for x in ast.literal_eval(s2)], dtype=float)
    else:
        try: a = np.array([float(s)])
        except Exception: a = np.array([np.nan])
    if n is not None and a.size == 1: a = np.repeat(a, n)
    return a

# ------------------------------------------------------------------ data loading
def bin_astro(df, nss_flags=None, clip=3.0):
    """EPOCH_ASTROMETRY rows of ONE source -> FOV-transit bins. nss_flags (EPOCH_FLAGS_NSS) gives the DPAC
    per-CCD selection; otherwise used_by_agis_al + robust 3-sigma clip. psi uses a CIRCULAR weighted mean."""
    ccd_mask = None
    if nss_flags is not None and len(nss_flags):
        f = nss_flags[nss_flags.solution_type.astype(str).isin(["Orbital", "AstroSpectroSB1"])] if "solution_type" in nss_flags else nss_flags
        f = f.drop_duplicates("transit_id")
        ccd_mask = {int(r.transit_id): _arr(str(r.al_ccd_used)) for r in f.itertuples() if str(r.al_used).lower() in ("true", "1")}
    out = []
    for r in df.itertuples():
        w = _arr(r.centroid_pos_al); n = w.size
        e = _arr(r.centroid_pos_error_al, n); t = _arr(r.obs_time_tcb, n); psi = _arr(r.scan_pos_angle, n)
        if ccd_mask is not None:
            u = ccd_mask.get(int(r.transit_id))
            if u is None: continue
        else: u = _arr(str(r.used_by_agis_al), n)
        u = np.resize(u, n)
        m = np.isfinite(w) & np.isfinite(e) & (e > 0) & (u > 0) & np.isfinite(t) & np.isfinite(psi)
        if ccd_mask is None and clip and m.sum() >= 4:
            med = np.median(w[m]); mad = 1.4826 * np.median(np.abs(w[m] - med))
            m &= np.abs(w - med) <= clip * np.sqrt(e ** 2 + mad ** 2)
        if m.sum() == 0: continue
        wt = e[m] ** -2; pr = np.deg2rad(psi[m])
        psi_bar = np.arctan2((wt * np.sin(pr)).sum(), (wt * np.cos(pr)).sum())
        out.append((np.average(t[m], weights=wt) / NS_PER_DAY - REF_DAYS, psi_bar, float(r.parallax_factor_al),
                    np.average(w[m], weights=wt), wt.sum() ** -0.5, m.sum()))
    if len(out) < 12: return None
    a = np.array(out)
    return dict(t=a[:, 0], psi=a[:, 1], s=np.sin(a[:, 1]), c=np.cos(a[:, 1]), pf=a[:, 2], w=a[:, 3], sig=a[:, 4], nccd=a[:, 5])

def clean_rv(df, max_outlier_prob=0.5):
    """EPOCH_PARAMETERS_RVS_SINGLE rows of ONE source: valid (rv_validity_flag), non-outlier epochs only."""
    if df is None or len(df) == 0: return None
    d = df
    if "rv_validity_flag" in d: d = d[d.rv_validity_flag.astype(str).str.lower().isin(["true", "1"])]
    if "rv_outlier_probability" in d: d = d[~(d.rv_outlier_probability.astype(float) > max_outlier_prob)]
    d = d[np.isfinite(d.radial_velocity.astype(float)) & np.isfinite(d.radial_velocity_error.astype(float)) & (d.radial_velocity_error.astype(float) > 0)]
    if len(d) < 3: return None
    return dict(t=d.obs_time_rv.values.astype(float) - REF_DAYS, v=d.radial_velocity.values.astype(float), sig=d.radial_velocity_error.values.astype(float))

def rv_counts(df):
    """(n_epochs, n_valid) of an EPOCH_PARAMETERS_RVS_SINGLE frame (record usable-RV statistics)."""
    if df is None or len(df) == 0: return 0, 0
    r = clean_rv(df); return len(df), (0 if r is None else len(r["t"]))

# ------------------------------------------------------------------ float64 helpers
def base_design(a):
    tau = a["t"] / 365.25
    return np.stack([a["s"], a["c"], a["pf"], tau * a["s"], tau * a["c"]], 1)

def wls(D, y, sig):
    W = sig ** -2; NtN = (D * W[:, None]).T @ D; Nty = (D * W[:, None]).T @ y
    cov = np.linalg.pinv(NtN); p = cov @ Nty; r = y - D @ p
    return p, cov, float((W * r * r).sum())

def accel_chi2(a):
    """Single-star (5p), acceleration (7p) and jerk (9p) chi2 - the NSS ladder."""
    D5 = base_design(a); tau = a["t"] / 365.25
    D7 = np.c_[D5, 0.5 * tau**2 * a["s"], 0.5 * tau**2 * a["c"]]
    D9 = np.c_[D7, tau**3 / 6 * a["s"], tau**3 / 6 * a["c"]]
    return {k: wls(D, a["w"], a["sig"])[2] for k, D in (("chi2_5p", D5), ("chi2_7p", D7), ("chi2_9p", D9))}

def prewhiten(a):
    p, _, _ = wls(base_design(a), a["w"], a["sig"])
    b = dict(a); b["w0"] = a["w"]; b["p5"] = p; b["w"] = a["w"] - base_design(a) @ p; return b

# ------------------------------------------------------------------ Kepler + batched exact chi2 (float64, CPU or GPU)
def kepler(M, e, it=30):
    M = torch.remainder(M, 2 * math.pi)
    E = torch.where(e > 0.8, torch.full_like(M, math.pi), M + e * torch.sin(M))
    for _ in range(it): E = E - (E - e * torch.sin(E) - M) / (1 - e * torch.cos(E))
    return E

def _solve_parts(NtN, Nty, ridge):
    """Jacobi scaling + Cholesky. Zero (or sub-normal) diagonal entries (e.g. the RV block of a star with no RVs in a mixed batch)
    get scale 1.0 instead of ~0, so Ns = ridge*I rather than 0/0 = NaN in float32 or float64. Returns the intermediates for testing."""
    diag = torch.diagonal(NtN, dim1=-2, dim2=-1); tiny = torch.finfo(NtN.dtype).tiny
    d = torch.where(diag > tiny, torch.sqrt(diag.clamp_min(tiny)), torch.ones_like(diag))
    Ns = NtN / (d[..., :, None] * d[..., None, :]) + ridge * torch.eye(NtN.shape[-1], dtype=NtN.dtype, device=NtN.device)
    b = Nty / d
    L, info = torch.linalg.cholesky_ex(Ns)
    return d, Ns, b, L, info

def _solve(NtN, Nty, ridge, want_cov=False):
    """Jacobi-scaled normal-equation solve. Returns quad = Nty^T NtN^-1 Nty, x, optional cov."""
    d, Ns, b, L, info = _solve_parts(NtN, Nty, ridge)
    x = torch.cholesky_solve(b.unsqueeze(-1), L).squeeze(-1)
    quad = torch.where(info == 0, (x * b).sum(-1), torch.zeros_like(b[..., 0]))
    cov = None
    if want_cov:
        cov = torch.cholesky_inverse(L) / (d[..., :, None] * d[..., None, :])
    return quad, x / d, cov

def chi2_batch(a, r, th, use_rv=True, want_cov=False, ridge=1e-12, device="cpu", chunk=4096):
    """Exact (float64, ridge ~ 0) profiled chi2 for C trial orbits th (C,3)=[P,e,Tp]. Returns dict of numpy arrays."""
    th = np.atleast_2d(np.asarray(th, float)); outs = []
    t = torch.tensor(a["t"], dtype=F64, device=device)[None]; s = torch.tensor(a["s"], dtype=F64, device=device)[None, :, None]
    c = torch.tensor(a["c"], dtype=F64, device=device)[None, :, None]; W = torch.tensor(a["sig"] ** -2, dtype=F64, device=device)
    base = torch.tensor(base_design(a), dtype=F64, device=device); y = torch.tensor(a["w"], dtype=F64, device=device)
    yWy = (W * y * y).sum()
    have_rv = use_rv and r is not None
    if have_rv:
        tr = torch.tensor(r["t"], dtype=F64, device=device)[None]; Wr = torch.tensor(r["sig"] ** -2, dtype=F64, device=device)
        vm = np.average(r["v"], weights=r["sig"] ** -2); yr = torch.tensor(r["v"] - vm, dtype=F64, device=device); yWyr = (Wr * yr * yr).sum()
    for i0 in range(0, len(th), chunk):
        g = torch.tensor(th[i0:i0 + chunk], dtype=F64, device=device); P, e, Tp = g[:, 0:1], g[:, 1:2], g[:, 2:3]
        E = kepler(2 * math.pi * (t - Tp) / P, e)
        X = torch.cos(E) - e; Y = torch.sqrt(1 - e * e) * torch.sin(E)
        D = torch.cat([base[None].expand(g.shape[0], -1, -1), torch.stack([X * s[..., 0], Y * s[..., 0], X * c[..., 0], Y * c[..., 0]], -1)], -1)
        DW = D * W[None, :, None]
        NtN = torch.einsum("cni,cnj->cij", DW, D); Nty = torch.einsum("cni,n->ci", DW, y)
        qa, pa, cova = _solve(NtN, Nty, ridge, want_cov)
        o = dict(chi_a=(yWy - qa).cpu().numpy(), pa=pa.cpu().numpy())
        if want_cov: o["cova"] = cova.cpu().numpy()
        chi = yWy - qa
        if have_rv:
            Er = kepler(2 * math.pi * (tr - Tp) / P, e); den = 1 - e * torch.cos(Er)
            Dr = torch.stack([torch.ones_like(Er), -torch.sin(Er) / den, torch.sqrt(1 - e * e) * torch.cos(Er) / den], -1)
            DrW = Dr * Wr[None, :, None]
            qr, pr, covr = _solve(torch.einsum("cni,cnj->cij", DrW, Dr), torch.einsum("cni,n->ci", DrW, yr), ridge, want_cov)
            o.update(chi_r=(yWyr - qr).cpu().numpy(), pr=pr.cpu().numpy()); chi = chi + yWyr - qr
            if want_cov: o["covr"] = covr.cpu().numpy()
        else:
            o.update(chi_r=np.zeros(len(g)), pr=np.zeros((len(g), 3)))
        o["chi"] = chi.cpu().numpy(); outs.append(o)
    return {k: np.concatenate([o[k] for o in outs]) for k in outs[0]}

def refine(a, r, theta0, use_rv=True, iters=5, device="cpu"):
    """Batched float64 zoom refinement around theta0=(P,e,Tp). Returns (theta, chi2)."""
    P, e, Tp = theta0; best = chi2_batch(a, r, [theta0], use_rv, device=device)["chi"][0]
    for it in range(iters):
        fz = 0.5 ** it
        Pg = P * (1 + 0.04 * fz * np.linspace(-1, 1, 21)); eg = np.clip(e + 0.12 * fz * np.linspace(-1, 1, 9), 0, 0.97)
        Tg = Tp + P * 0.08 * fz * np.linspace(-1, 1, 11)
        G = np.stack(np.meshgrid(Pg, eg, Tg, indexing="ij"), -1).reshape(-1, 3); G = G[G[:, 0] > 1]
        ch = chi2_batch(a, r, G, use_rv, device=device)["chi"]; j = int(np.argmin(ch))
        if ch[j] < best: best = ch[j]; P, e, Tp = G[j]
    # Powell polish in (lnP, e, Tp/P): the zoom grid alone leaves ~10 in chi2 on long-period orbits
    from scipy.optimize import minimize
    def f(x):
        Pn, en = float(np.exp(x[0])), float(np.clip(x[1], 0, 0.97)); return float(chi2_batch(a, r, [(Pn, en, x[2] * Pn)], use_rv, device=device)["chi"][0]) + 1e3 * max(0.0, abs(x[1] - en))
    m = minimize(f, [np.log(P), e, Tp / P], method="Powell", options=dict(xtol=1e-5, ftol=1e-6, maxiter=4000))
    if m.fun < best: best = float(m.fun); P = float(np.exp(m.x[0])); e = float(np.clip(m.x[1], 0, 0.97)); Tp = float(m.x[2] * P)
    return (float(P), float(e), float(Tp)), float(best)

# ------------------------------------------------------------------ orbit element conversion
def ti_to_campbell(A, B, F, G):
    u = (A * A + B * B + F * F + G * G) / 2; v = A * G - B * F
    a0 = np.sqrt(u + np.sqrt(np.maximum(u * u - v * v, 0)))
    wpO = np.arctan2(B - F, A + G); wmO = np.arctan2(-B - F, A - G)
    w = (wpO + wmO) / 2; O = (wpO - wmO) / 2
    return a0, np.degrees(np.arccos(np.clip(v / a0 ** 2, -1, 1))), np.degrees(w) % 360, np.degrees(O) % 360

def transit_gain(a, th):
    """Per-FOV-transit improvement (chi2 units) of the orbit model at th=(P,e,Tp) over the 5-parameter baseline (astrometry only).
    A fit whose gain sits in a few transits (outliers or a single periastron spike) is not a credible orbit."""
    o = chi2_batch(a, None, [th], False); P, e, Tp = th
    E = kepler(torch.tensor(2 * np.pi * (a["t"] - Tp) / P), torch.tensor(e)).numpy(); X = np.cos(E) - e; Y = np.sqrt(1 - e * e) * np.sin(E)
    D = np.c_[base_design(a), X * a["s"], Y * a["s"], X * a["c"], Y * a["c"]]
    res_o = (a["w"] - D @ o["pa"][0]) / a["sig"]; res_5 = a["w"] / a["sig"]       # prewhitened w = residual of the 5-par fit
    return res_5 ** 2 - res_o ** 2

def ang_diff(a, b, period=360.0):
    return np.abs((a - b + period / 2) % period - period / 2)

def canonical_angles(omega, Omega, omega_rv=None):
    """(omega,Omega) and (omega+180,Omega+180) give the same AL signal. Fold Omega into [0,180); if an RV
    solution exists, flip BOTH by 180 deg so that omega matches omega_RV (the fold must not flip omega alone)."""
    if Omega >= 180: omega, Omega = (omega + 180) % 360, Omega - 180
    if omega_rv is not None and ang_diff(omega, omega_rv) > 90: omega, Omega = (omega + 180) % 360, (Omega + 180) % 360
    return omega, Omega

def campbell_to_ti(a, inc, omega, Omega):
    i, w, O = np.radians([inc, omega, Omega])
    return dict(A=a * (np.cos(w) * np.cos(O) - np.sin(w) * np.sin(O) * np.cos(i)), B=a * (np.cos(w) * np.sin(O) + np.sin(w) * np.cos(O) * np.cos(i)),
                F=-a * (np.sin(w) * np.cos(O) + np.cos(w) * np.sin(O) * np.cos(i)), G=-a * (np.sin(w) * np.sin(O) - np.cos(w) * np.cos(O) * np.cos(i)))

def k_pred(a0_mas, plx_mas, P_d, e, inc_deg):
    a_au = a0_mas / plx_mas; P_yr = P_d / 365.25
    return 2 * np.pi * a_au * np.sin(np.radians(inc_deg)) / (P_yr * np.sqrt(1 - e * e)) * KMS_PER_AU_YR

def derive(a, r, theta, use_rv=True, device="cpu"):
    """Best-fit orbit summary at theta (float64). Linear errors are CONDITIONAL on theta (underestimates: see posterior())."""
    use_rv = use_rv and r is not None
    o = chi2_batch(a, r, [theta], use_rv, want_cov=True, device=device)
    pa, ca = o["pa"][0], o["cova"][0]; xa = float(o["chi_a"][0]); xr = float(o["chi_r"][0]); N = len(a["t"])
    s2 = max(1.0, xa / max(N - 12, 1))
    A, B, F, G = pa[7], pa[5], pa[8], pa[6]            # design cols 5..8 = Xs, Ys, Xc, Yc -> Gaia (B, G, A, F)
    a0, inc, om, Om = ti_to_campbell(A, B, F, G)
    rng = np.random.default_rng(1); d = rng.multivariate_normal(pa[5:9], ca[5:9, 5:9] * s2, 300)
    a0s = ti_to_campbell(d[:, 2], d[:, 0], d[:, 3], d[:, 1])[0]
    plx = pa[2] + a["p5"][2]
    out = dict(P=theta[0], e=theta[1], Tp=theta[2], chi2=xa + xr, chi2_astro=xa, chi2_rv=xr, n_fov=N, s2_astro=s2, plx_fit=plx,
               plx_fit_err=float(np.sqrt(ca[2, 2] * s2)), A=A, B=B, F=F, G=G, a0=a0, a0_err_lin=float(np.std(a0s)), inc=inc)
    out["a0_signif"] = a0 / out["a0_err_lin"] if out["a0_err_lin"] > 0 else np.inf
    om_rv = None
    if use_rv:
        pr, cr = o["pr"][0], o["covr"][0]; sr = max(1.0, xr / max(len(r["t"]) - 3, 1))
        K = np.hypot(pr[1], pr[2]) / np.sqrt(1 - theta[1] ** 2)
        Ks = np.hypot(*rng.multivariate_normal(pr[1:3], cr[1:3, 1:3] * sr, 300).T) / np.sqrt(1 - theta[1] ** 2)
        om_rv = float(np.degrees(np.arctan2(pr[1], pr[2])) % 360)
        out.update(K_obs=K, K_obs_err=float(np.std(Ks)), omega_rv=om_rv, gamma=pr[0] + np.average(r["v"], weights=r["sig"] ** -2), n_rv=len(r["t"]))
    om, Om = canonical_angles(om, Om, om_rv)
    out.update(omega=om, Omega_node=Om, omega_diff180=(float(ang_diff(om, om_rv, 180.0)) if om_rv is not None else np.nan))
    return out

# ------------------------------------------------------------------ coarse GPU scan (float32-safe)
def pack(stars, rvs, device, dtype):
    B = len(stars); N = max(len(s["t"]) for s in stars); Nr = max([len(r["t"]) for r in rvs if r is not None] + [1])
    A = {k: np.zeros((B, N)) for k in ("t", "s", "c", "pf", "w", "W")}; R = {k: np.zeros((B, Nr)) for k in ("t", "v", "W")}
    for i, s in enumerate(stars):
        n = len(s["t"])
        for k in ("t", "s", "c", "pf", "w"): A[k][i, :n] = s[k]
        A["W"][i, :n] = s["sig"] ** -2
        r = rvs[i]
        if r is not None:
            m = len(r["t"]); R["t"][i, :m] = r["t"]; R["W"][i, :m] = r["sig"] ** -2; R["v"][i, :m] = r["v"] - np.average(r["v"], weights=r["sig"] ** -2)
    T = lambda x: torch.tensor(x, dtype=dtype, device=device)
    return {k: T(v) for k, v in A.items()}, {k: T(v) for k, v in R.items()}

def make_grid(P_min=20.0, P_max=12000.0, nP=2500, e_vals=(0.0, 0.15, 0.3, 0.45, 0.6, 0.75, 0.9), n_phase=16):
    P = np.exp(np.linspace(np.log(P_min), np.log(P_max), nP))
    Pg, eg, ph = np.meshgrid(P, np.asarray(e_vals), np.arange(n_phase) / n_phase, indexing="ij")
    return np.stack([Pg.ravel(), eg.ravel(), ph.ravel()], 1), nP

@torch.no_grad()
def scan(A, R, grid, nP, chunk_rows=8, use_rv=True, mult=None, ridge=None):
    """Coarse chi2 scan; returns best chi2/theta and per-period minimum chi2 ('periodogram') and its theta index."""
    dev, dt = A["w"].device, A["w"].dtype
    G = torch.tensor(grid, dtype=dt, device=dev); per = G.shape[0] // nP
    ridge = ridge if ridge is not None else (1e-5 if dt == torch.float32 else 1e-10)
    W = A["W"] if mult is None else A["W"] * mult
    base = torch.stack([A["s"], A["c"], A["pf"], A["t"] / 365.25 * A["s"], A["t"] / 365.25 * A["c"]], -1)
    Bn = A["w"].shape[0]; pgram = torch.empty((Bn, nP), dtype=dt, device=dev); parg = torch.empty((Bn, nP), dtype=torch.long, device=dev)
    yWy = (W * A["w"] ** 2).sum(-1); have_rv = use_rv and bool((R["W"] > 0).any())
    if have_rv: yWyr = (R["W"] * R["v"] ** 2).sum(-1)
    for r0 in range(0, nP, chunk_rows):
        g = G[r0 * per:(r0 + chunk_rows) * per]; P, e, ph = g[:, 0], g[:, 1], g[:, 2]
        M = 2 * math.pi * (A["t"][:, None, :] / P[None, :, None] - ph[None, :, None])
        E = kepler(M, e[None, :, None]); X = torch.cos(E) - e[None, :, None]; Y = torch.sqrt(1 - e * e)[None, :, None] * torch.sin(E)
        s, c = A["s"][:, None, :], A["c"][:, None, :]
        D = torch.cat([base[:, None].expand(-1, g.shape[0], -1, -1), torch.stack([X * s, Y * s, X * c, Y * c], -1)], -1)
        DW = D * W[:, None, :, None]
        q, _, _ = _solve(torch.einsum("bcni,bcnj->bcij", DW, D), torch.einsum("bcni,bn->bci", DW, A["w"]), ridge)
        chi = yWy[:, None] - q
        if have_rv:
            Mr = 2 * math.pi * (R["t"][:, None, :] / P[None, :, None] - ph[None, :, None])
            Er = kepler(Mr, e[None, :, None]); den = 1 - e[None, :, None] * torch.cos(Er)
            Dr = torch.stack([torch.ones_like(Er), -torch.sin(Er) / den, torch.sqrt(1 - e * e)[None, :, None] * torch.cos(Er) / den], -1)
            DrW = Dr * R["W"][:, None, :, None]
            qr, _, _ = _solve(torch.einsum("bcni,bcnj->bcij", DrW, Dr), torch.einsum("bcni,bn->bci", DrW, R["v"]), ridge)
            chi = chi + yWyr[:, None] - qr
        nr = chi.shape[1] // per; mn = chi.view(Bn, nr, per).min(-1)
        pgram[:, r0:r0 + nr] = mn.values; parg[:, r0:r0 + nr] = mn.indices + (torch.arange(nr, device=dev) + r0)[None] * per
    bi = pgram.argmin(1)
    return dict(best_chi2=pgram.min(1).values.double().cpu().numpy(), best_theta=grid[parg[torch.arange(Bn), bi].cpu().numpy()],
                pgram=pgram.double().cpu().numpy(), pgram_idx=parg.cpu().numpy())

def top_peaks(pg, Pgrid, k=48, sep=0.03):
    """Indices of up to k distinct (>sep in ln P) lowest periodogram points."""
    out = []
    for j in np.argsort(pg):
        if all(abs(np.log(Pgrid[j] / Pgrid[q])) > sep for q in out):
            out.append(j)
            if len(out) == k: break
    return out

def _fit_star(a, r, th, per, chi_coarse, th_coarse, refine_top, P_lo, P_hi):
    """CPU float64 stage for ONE star: ridge-free rescoring of the candidate cells th (K*per, 3) + zoom/Powell refinement +
    derived quantities. Pure numpy/torch on picklable inputs, so it runs in worker processes."""
    ch = chi2_batch(a, r, th, r is not None)["chi"]; K = len(th) // per
    best_per = [(float(th[k * per:(k + 1) * per][np.argmin(ch[k * per:(k + 1) * per])][0]), float(ch[k * per:(k + 1) * per].min()),
                 th[k * per:(k + 1) * per][np.argmin(ch[k * per:(k + 1) * per])]) for k in range(K)]
    order = np.argsort([b[1] for b in best_per]); chosen = []
    for k in order:
        if all(abs(np.log(best_per[k][0] / best_per[q][0])) > 0.1 for q in chosen):
            chosen.append(k)
            if len(chosen) == refine_top: break
    refd = [refine(a, r, tuple(best_per[k][2]), r is not None, iters=4) for k in chosen]
    j = int(np.argmin([x[1] for x in refd])); th_best, chi_best = refd[j]
    alts = sorted([(abs(x[1] - chi_best), x[0][0]) for q, x in enumerate(refd) if q != j])
    d = derive(a, r, th_best, r is not None); d.update(accel_chi2(a))
    d.update(P_alt1=alts[0][1] if len(alts) > 0 else np.nan, dchi2_alt1=alts[0][0] if len(alts) > 0 else np.nan,
             P_alt2=alts[1][1] if len(alts) > 1 else np.nan, dchi2_alt2=alts[1][0] if len(alts) > 1 else np.nan,
             t_span=float(np.ptp(a["t"])), chi2_coarse32=float(chi_coarse), P_coarse32=float(th_coarse[0]), P_min_grid=float(P_lo), P_max_grid=float(P_hi))
    d["edge_P"] = int(d["P"] < 1.1 * P_lo or d["P"] > 0.9 * P_hi); d["edge_e"] = int(d["e"] >= 0.95)
    g = transit_gain(a, th_best); top3 = float(np.sort(g)[::-1][:3].sum())
    d.update(gain_total=float(g.sum()), gain_top3=top3, spike_top3_frac=top3 / max(float(g.sum()), 1e-9))
    return d

def _fit_star_proc(args):
    return _fit_star(*args)

def default_cpu_workers():
    import os
    return max(1, min(8, (os.cpu_count() or 2) - 1))

_POOL = {}
_THREAD_VARS = ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")

def _worker_init():
    """CPU-only worker: one BLAS/OpenMP thread (no oversubscription across workers) and CUDA must never be touched."""
    import os
    for k in _THREAD_VARS: os.environ[k] = "1"
    os.environ["CUDA_VISIBLE_DEVICES"] = "-1"
    torch.set_num_threads(1)
    assert not torch.cuda.is_initialized(), "CUDA initialised inside a CPU worker"

def _get_pool(n):
    """Persistent spawn-based process pool (spawn: safe with CUDA parents and on Windows; workers use CPU float64 only).
    The thread-count env vars are set in the parent before any worker is spawned so each worker inherits them BEFORE numpy/torch load
    (the parent's already-loaded libraries keep their thread counts)."""
    if n not in _POOL:
        import os, multiprocessing as mp
        from concurrent.futures import ProcessPoolExecutor
        for k in _THREAD_VARS: os.environ[k] = "1"      # kept set: workers may be spawned lazily later and must inherit them before numpy loads
        _POOL[n] = ProcessPoolExecutor(max_workers=n, mp_context=mp.get_context("spawn"), initializer=_worker_init)
    return _POOL[n]

def fit_batch(stars, rvs, dev, dt, grid, nP, chunk_rows=8, topk=48, refine_top=3, scan_rv=True, cpu_workers=1):
    """stars: prewhitened astro dicts; rvs: rv dicts/None. Returns list of result dicts (float64-final).
    The batched coarse scan runs once on dev (GPU); the float64 top-k rescore + Powell refinement is per star on the CPU and is spread
    over cpu_workers processes so the GPU is not left waiting on single-threaded refinement. Results are identical for any worker count.
    NOTE (spawn): scripts that call this with cpu_workers > 1 must guard their entry point with if __name__ == '__main__'."""
    A, R = pack(stars, rvs, dev, dt)
    res = scan(A, R, grid, nP, chunk_rows=chunk_rows, use_rv=scan_rv)
    del A, R  # release the GPU batch tensors right after the coarse scan (before CPU refinement)
    if str(dev).startswith("cuda"): torch.cuda.empty_cache()
    per = grid.shape[0] // nP; Pgrid = grid[::per, 0]; args = []
    for i, (a, r) in enumerate(zip(stars, rvs)):
        cands = top_peaks(res["pgram"][i], Pgrid, topk)
        cell = np.concatenate([grid[j * per:(j + 1) * per] for j in cands]); th = np.c_[cell[:, 0], cell[:, 1], cell[:, 2] * cell[:, 0]]
        args.append((a, r, th, per, res["best_chi2"][i], res["best_theta"][i], refine_top, Pgrid[0], Pgrid[-1]))
    if cpu_workers and cpu_workers > 1 and len(args) > 1:
        return list(_get_pool(cpu_workers).map(_fit_star_proc, args, chunksize=1))
    return [_fit_star(*x) for x in args]

# ------------------------------------------------------------------ posterior (nonlinear + linear uncertainty)
def m2_dark(fM, M1):
    """Vectorised solve M2^3/(M1+M2)^2 = fM by bisection on an exact bracket: since M2^3/(M1+M2)^2 >= M2 - 2 M1,
    hi = fM + 2 M1 + 1 always satisfies f(hi) >= fM (no fixed cap that can silently leak into percentiles).
    Non-finite / non-positive fM or M1 returns NaN (caller counts and excludes them)."""
    fM = np.asarray(fM, float); M1 = np.broadcast_to(np.asarray(M1, float), fM.shape)
    good = np.isfinite(fM) & (fM > 0) & np.isfinite(M1) & (M1 > 0)
    f = np.where(good, fM, 1.0); m1 = np.where(good, M1, 1.0)
    lo = np.full(f.shape, 1e-6); hi = f + 2 * m1 + 1.0
    for _ in range(100):
        mid = np.sqrt(lo * hi); big = mid ** 3 / (m1 + mid) ** 2 > f
        hi = np.where(big, mid, hi); lo = np.where(big, lo, mid)
    return np.where(good, np.sqrt(lo * hi), np.nan)

def posterior(a, r, theta, unclosed=False, n=8000, rounds=5, max_rounds=24, ess_min=200, plx_bias=0.0, M1=None, M1_sigma_frac=0.10, seed=0, device="cpu", n_centers=400):
    """Adaptive population-MC importance sampling over (ln P, e, phase), conditional-Gaussian linear parameters (incl. parallax).
    Round 0 uses an inflated Gaussian; later rounds use a kernel-mixture proposal centred on resampled particles of the previous round
    (follows banana-shaped P-e-Tp posteriors) with a 10% broad-Gaussian defensive component. The last three rounds are pooled with
    weights proportional to their ESS, so ESS adds. Rounds continue (up to max_rounds, n grows after 8) until pooled ESS >= ess_min;
    'ess' is the pooled ESS and 'ess_ok' records whether the gate was met.
    Returns percentile dict for a0, parallax, P, e, f_M and M2 (5/16/50/84/95); M2 uses M1 ~ N(M1, 10%), bias-corrected parallax."""
    rng = np.random.default_rng(seed); P0, e0, Tp0 = theta; ph0 = (Tp0 / P0) % 1
    mu = np.array([np.log(P0), e0, 0.0]); cov = np.diag(np.array([0.5 if unclosed else 0.1, 0.15, 0.08]) ** 2)
    floor = np.diag(np.array([0.002, 0.008, 0.004]) ** 2)
    use_rv = r is not None; N = len(a["t"]); pool = []; Z = None; Wt = None; rd = 0
    def logpdf_gauss(z, m, C):
        Ci = np.linalg.inv(C); dz = z - m; return -0.5 * np.einsum("ni,ij,nj->n", dz, Ci, dz) - 0.5 * np.log(np.linalg.det(C)) - 1.5 * np.log(2 * np.pi)
    while True:
        nn = n if rd < 8 else int(n * 1.5)
        if Z is None: z = rng.multivariate_normal(mu, cov, size=nn)
        else:
            cen = Z[rng.choice(len(Z), size=n_centers, p=Wt)]; K = cov * 0.25; Lk = np.linalg.cholesky(K)
            nk = int(0.9 * nn); zk = cen[rng.integers(0, n_centers, nk)] + rng.normal(size=(nk, 3)) @ Lk.T
            Cb = cov * 4.0; zb = rng.multivariate_normal(mu, Cb, size=nn - nk); z = np.vstack([zk, zb])
        ok = (z[:, 1] >= 0) & (z[:, 1] <= 0.97); z = z[ok]
        if Z is None: lq = logpdf_gauss(z, mu, cov)
        else:
            Ki = np.linalg.inv(K); d = z[:, None, :] - cen[None]; m2 = np.einsum("nmi,ij,nmj->nm", d, Ki, d)
            lk = -0.5 * m2 - 0.5 * np.log(np.linalg.det(K)) - 1.5 * np.log(2 * np.pi); mx = lk.max(1)
            lmix = mx + np.log(np.exp(lk - mx[:, None]).mean(1)); lq = np.logaddexp(np.log(0.9) + lmix, np.log(0.1) + logpdf_gauss(z, mu, Cb))
        th = np.c_[np.exp(z[:, 0]), z[:, 1], (ph0 + z[:, 2]) * np.exp(z[:, 0])]
        o = chi2_batch(a, r, th, use_rv, want_cov=True, device=device)
        chi_a = np.where(np.isfinite(o["chi_a"]), o["chi_a"], np.inf); s2 = max(1.0, chi_a.min() / max(N - 12, 1)); chi = chi_a / s2 + np.where(np.isfinite(o["chi_r"]), o["chi_r"], np.inf)
        lw = -0.5 * (chi - chi.min()) - lq; lw = np.where(np.isfinite(lw), lw, -np.inf)       # non-finite chi2 / proposal density -> zero weight
        if not np.isfinite(lw).any(): raise RuntimeError("posterior: no finite importance weights")
        w = np.exp(lw - lw.max()); w /= w.sum(); ess = 1 / (w ** 2).sum()
        pool.append(dict(z=z, th=th, w=w, ess=ess, pa=o["pa"], cova=o["cova"] * s2)); pool = pool[-3:]
        Z, Wt = z, w; mu = (w[:, None] * z).sum(0); cov = (np.cov(z.T, aweights=w) * 1.7 if ess >= 2 else cov * 4.0) + floor; cov = np.nan_to_num(cov, nan=0.0, posinf=0.0, neginf=0.0); cov = (cov + cov.T) / 2; ev, U = np.linalg.eigh(np.nan_to_num(cov, nan=0.0)); cov = (U * np.maximum(ev, 1e-10)) @ U.T; rd += 1
        ess_pool = sum(p["ess"] for p in pool)
        if (rd >= rounds and ess_pool >= ess_min) or rd >= max_rounds: break
    tot = sum(p["ess"] for p in pool); ess_pool = tot
    wall = np.concatenate([p["w"] * p["ess"] / tot for p in pool]); thall = np.vstack([p["th"] for p in pool])
    pa_all = np.vstack([p["pa"] for p in pool]); cov_all = np.concatenate([p["cova"] for p in pool])
    idx = rng.choice(len(wall), size=4000, p=wall / wall.sum())
    pa, cova = pa_all[idx], cov_all[idx]; th = thall
    sub = [2, 5, 6, 7, 8]; Cs = cova[:, sub][:, :, sub]
    L = np.linalg.cholesky(Cs + 1e-18 * np.eye(5)); dr = pa[:, sub] + np.einsum("nij,nj->ni", L, rng.normal(size=(len(idx), 5)))
    a0, inc, _, _ = ti_to_campbell(dr[:, 3], dr[:, 1], dr[:, 4], dr[:, 2])
    plx = dr[:, 0] + a["p5"][2] - plx_bias; Pd = th[idx, 0]; ee = th[idx, 1]
    fM = (a0 / plx.clip(min=1e-3)) ** 3 / (Pd / 365.25) ** 2
    out = dict(ess=float(ess_pool), ess_last=float(pool[-1]["ess"]), ess_ok=bool(ess_pool >= ess_min), rounds=rd, n_draws=len(idx))
    pct = lambda x, nm: out.update({f"{nm}_p{q:02d}": float(np.nanpercentile(x, q)) for q in (5, 16, 50, 84, 95)})
    pct(a0, "a0"); pct(plx, "plx"); pct(Pd, "P"); pct(ee, "e"); pct(fM, "fM")
    if M1 is not None and np.isfinite(M1):
        M1d = np.clip(rng.normal(M1, M1_sigma_frac * M1, len(idx)), 0.08, None); M2 = m2_dark(fM, M1d)
        out["M2_nonfinite_frac"] = float(np.mean(~np.isfinite(M2))); out["M2_gt1000_frac"] = float(np.mean(M2 > 1000)); pct(M2, "M2")
        out["M2_min"] = out["M2_p05"]
    out["_a0"] = a0; out["_plx"] = plx; out["_P"] = Pd; out["_e"] = ee; out["_fM"] = fM
    return out

if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(); ap.add_argument("astro"); ap.add_argument("rv", nargs="?"); ap.add_argument("--flags")
    ap.add_argument("--device"); ap.add_argument("--pmax", type=float, default=12000); ap.add_argument("--dtype", default=None)
    o = ap.parse_args(); dev = pick_device(o.device); dt = getattr(torch, o.dtype) if o.dtype else (torch.float64 if dev == "cpu" else torch.float32)
    fl = pd.read_csv(o.flags) if o.flags else None
    a = prewhiten(bin_astro(pd.read_csv(o.astro), fl)); r = clean_rv(pd.read_csv(o.rv)) if o.rv else None
    grid, nP = make_grid(P_max=o.pmax); t0 = time.time()
    d = fit_batch([a], [r], dev, dt, grid, nP)[0]
    for k, v in d.items(): print(f"{k:>14s} = {v:.6g}" if isinstance(v, (float, np.floating)) else f"{k:>14s} = {v}")
    print("seconds", round(time.time() - t0, 1))
