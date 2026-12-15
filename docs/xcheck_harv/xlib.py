
import os, ast, math, numpy as np, pandas as pd
os.environ.setdefault("JAX_ENABLE_X64","1")
REF_DAYS = 2739.375; NS_PER_DAY = 86400e9
REPO = "/workspace/gaia-dr4-bh"

def _arr(s, n=None):
    if isinstance(s, str) and s.startswith("("):
        s2 = s.replace("NaN","None").replace("nan","None").replace("true","1").replace("false","0").replace("True","1").replace("False","0")
        a = np.array([np.nan if x is None else x for x in ast.literal_eval(s2)], dtype=float)
    else:
        try: a = np.array([float(s)])
        except Exception: a = np.array([np.nan])
    if n is not None and a.size == 1: a = np.repeat(a, n)
    return a

def bin_fov(df, clip=3.0):
    """Same FOV-transit binning as the repo pipeline (used_by_agis_al + 3-sigma clip, weighted means, circular-mean scan angle).
    Re-implemented here (numpy only) so the harv fit sees identical input data."""
    out = []
    for r in df.itertuples():
        w = _arr(r.centroid_pos_al); n = w.size
        e = _arr(r.centroid_pos_error_al, n); t = _arr(r.obs_time_tcb, n); psi = _arr(r.scan_pos_angle, n)
        u = np.resize(_arr(str(r.used_by_agis_al), n), n)
        m = np.isfinite(w) & np.isfinite(e) & (e > 0) & (u > 0) & np.isfinite(t) & np.isfinite(psi)
        if clip and m.sum() >= 4:
            med = np.median(w[m]); mad = 1.4826 * np.median(np.abs(w[m] - med))
            m &= np.abs(w - med) <= clip * np.sqrt(e**2 + mad**2)
        if m.sum() == 0: continue
        wt = e[m]**-2; pr = np.deg2rad(psi[m])
        psi_bar = np.arctan2((wt*np.sin(pr)).sum(), (wt*np.cos(pr)).sum())
        out.append((np.average(t[m], weights=wt)/NS_PER_DAY - REF_DAYS, psi_bar, float(r.parallax_factor_al),
                    np.average(w[m], weights=wt), wt.sum()**-0.5, m.sum()))
    a = np.array(out)
    return dict(t=a[:,0], psi=a[:,1], pf=a[:,2], w=a[:,3], sig=a[:,4], nccd=a[:,5])

def m2_dark(fM, M1):
    fM = np.asarray(fM, float); M1 = np.broadcast_to(np.asarray(M1, float), fM.shape)
    good = np.isfinite(fM) & (fM > 0) & np.isfinite(M1) & (M1 > 0)
    f = np.where(good, fM, 1.0); m1 = np.where(good, M1, 1.0)
    lo = np.full(f.shape, 1e-6); hi = f + 2*m1 + 1.0
    for _ in range(100):
        mid = np.sqrt(lo*hi); big = mid**3/(m1+mid)**2 > f
        hi = np.where(big, mid, hi); lo = np.where(big, lo, mid)
    return np.where(good, np.sqrt(lo*hi), np.nan)
