"""Positive control: recover Gaia BH1's orbit from raw DR4 per-CCD AL epoch astrometry
with the linear Thiele-Innes AL model + nonlinear (P, e, Tp) grid. Same math as the GPU kernel (gpu_fit.py), numpy here."""
import sys, numpy as np, pandas as pd, ast
f = sys.argv[1] if len(sys.argv) > 1 else "samples/GaiaBH1_EPOCH_ASTROMETRY.csv"
d = pd.read_csv(f)
arr = lambda s: np.array(ast.literal_eval(s.replace("NaN", "None").replace("nan","None")), dtype=float) if isinstance(s, str) and s.startswith("(") else np.array([float(s)])
rows = []
for _, r in d.iterrows():
    t = arr(r.obs_time_tcb); psi = arr(r.scan_pos_angle); w = arr(r.centroid_pos_al); e = arr(r.centroid_pos_error_al)
    used = arr(str(r.used_by_agis_al).replace("true","1").replace("false","0").replace("True","1").replace("False","0")) if isinstance(r.used_by_agis_al,str) else np.ones_like(w)
    n = len(w); t = np.broadcast_to(t, n) if t.size == 1 else t; psi = np.broadcast_to(psi, n) if psi.size == 1 else psi
    for i in range(n):
        rows.append((r.transit_id, t[i], np.deg2rad(psi[i]), r.parallax_factor_al, w[i], e[i], used[i] if used.size == n else 1))
D = pd.DataFrame(rows, columns="tid t psi pf w e used".split()).dropna()
D = D[(D.used > 0) & (D.e > 0)]
# FOV-transit binning (NSS-tools style): weighted mean of CCDs per transit
g = D.groupby("tid")
B = pd.DataFrame(dict(t=g.t.mean(), psi=g.psi.apply(lambda x: np.arctan2(np.sin(x).mean(), np.cos(x).mean())), pf=g.pf.mean(),
    w=g.apply(lambda x: np.average(x.w, weights=x.e**-2)), e=g.apply(lambda x: (x.e**-2).sum()**-0.5)))
t_yr = (B.t.values * 1e-9 / 86400.0) / 365.25  # ns -> yr (TCB origin irrelevant; we centre)
t_d = B.t.values * 1e-9 / 86400.0
tc = t_yr - t_yr.mean(); SPSI, CPSI = np.sin(B.psi.values), np.cos(B.psi.values)
w, sig = B.w.values, np.sqrt(B.e.values**2 + 0.0**2)
print(f"CCD obs used {len(D)}, FOV transits {len(B)}, span {np.ptp(t_d):.0f} d, median sigma_AL(FOV) {np.median(sig):.3f} mas")
def kepler_E(M, e):
    E = M + e*np.sin(M)
    for _ in range(30): E = E - (E - e*np.sin(E) - M)/(1 - e*np.cos(E))
    return E
def design(P, e, Tp, convention):
    M = 2*np.pi*(t_d - Tp)/P; E = kepler_E(M, e)
    X = np.cos(E) - e; Y = np.sqrt(1-e*e)*np.sin(E)
    # convention: which of (sin psi, cos psi) multiplies RA*-like vs Dec-like terms
    a1, a2 = (SPSI, CPSI) if convention == 0 else (CPSI, SPSI)
    cols = [a1, a2, B.pf.values, tc*a1, tc*a2]
    cols += [X*a2, Y*a2, X*a1, Y*a1]  # A,F (Dec) ; B,G (RA*)   [w = B X + G Y on RA* axis; A X + F Y on Dec axis]
    return np.stack(cols, 1)
def chi2(P, e, Tp, conv):
    Mx = design(P, e, Tp, conv) / sig[:, None]; y = w / sig
    p, *_ = np.linalg.lstsq(Mx, y, rcond=None); r = y - Mx @ p; return (r @ r), p
for conv in (0, 1):
    # baseline single-star (5-param) chi2
    Mx = design(100, 0, 0, conv)[:, :5] / sig[:, None]; p5, *_ = np.linalg.lstsq(Mx, w/sig, rcond=None); c5 = ((w/sig - Mx@p5)**2).sum()
    best = (np.inf,)
    for P in np.exp(np.linspace(np.log(20), np.log(3000), 1500)):
        for e in (0.0, 0.2, 0.4, 0.5, 0.6, 0.8):
            for ph in np.linspace(0, 1, 8, endpoint=False):
                c2, p = chi2(P, e, ph*P, conv)
                if c2 < best[0]: best = (c2, P, e, ph*P, p)
    c2, P, e, Tp, p = best
    # refine
    for _ in range(3):
        for P2 in P*np.linspace(0.97, 1.03, 61):
            for e2 in np.clip(e + np.linspace(-0.1, 0.1, 21), 0, 0.95):
                for Tp2 in Tp + P*np.linspace(-0.06, 0.06, 13):
                    c, pp = chi2(P2, e2, Tp2, conv)
                    if c < c2: c2, P, e, Tp, p = c, P2, e2, Tp2, pp
    A, F, Bc, G = p[5:9]
    u = (A*A + Bc*Bc + F*F + G*G)/2
    v = A*G - Bc*F; a0 = np.sqrt(u + np.sqrt(u*u - v*v))
    print(f"conv={conv}: chi2_5par={c5:.0f}  chi2_orbit={c2:.0f}  N={len(w)}  best P={P:.1f} d  e={e:.2f}  a0={a0:.3f} mas  plx={p[2]:.3f} mas")
