"""Why do pilot fits pile up at e >= 0.95 (the 0.97 cap)?  Per star, with the saved best-fit period (unclosed or not):
  1. profile chi2 versus FIXED e (P and phase re-optimised by grid + Powell) -> is e constrained, or is chi2 flat / still falling at the cap?
  2. per-transit contribution to the improvement of the orbit over the 5-parameter baseline -> is it a handful of transits (outliers / a single periastron spike)?
  3. worst standardized residuals of the 5-parameter baseline (outliers that survived the 3-sigma CCD clip)?
  4. P / t_span and a0 / a0_err.
Usage: python diagnose_e_pileup.py --data pilot [--n 10]    -> <data>/e_pileup_table.csv"""
import sys, os, argparse, math, numpy as np, pandas as pd, torch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gpu_fit as gf
from run_hunt import load_epochs
from scipy.optimize import minimize

def model_resid(a, r, th):
    """per-transit residuals (sigma units) of the full orbit model at theta=(P,e,Tp)."""
    o = gf.chi2_batch(a, r, [th], False)
    P, e, Tp = th; E = gf.kepler(torch.tensor(2 * np.pi * (a["t"] - Tp) / P), torch.tensor(e)).numpy(); X = np.cos(E) - e; Y = np.sqrt(1 - e * e) * np.sin(E)
    D = np.c_[gf.base_design(a), X * a["s"], Y * a["s"], X * a["c"], Y * a["c"]]
    return (a["w"] - D @ o["pa"][0]) / a["sig"]

def prof_e(a, r, P0, e_fix):
    """min chi2 (astrometry + RV) at fixed e over lnP in +-60% and all phases."""
    best = (np.inf, None)
    Ps = P0 * np.exp(np.linspace(-0.5, 0.5, 41)); ph = np.arange(48) / 48
    G = np.array([(P, e_fix, p * P) for P in Ps for p in ph]); ch = gf.chi2_batch(a, r, G, r is not None)["chi"]; k = np.argsort(ch)[:3]
    for j in k:
        f = lambda x: float(gf.chi2_batch(a, r, [(math.exp(x[0]), e_fix, x[1] * math.exp(x[0]))], r is not None)["chi"][0])
        m = minimize(f, [math.log(G[j, 0]), G[j, 2] / G[j, 0]], method="Powell", options=dict(xtol=1e-5, ftol=1e-6, maxiter=1500))
        if m.fun < best[0]: best = (float(m.fun), (math.exp(m.x[0]), e_fix, m.x[1] * math.exp(m.x[0])))
    return best

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--data", default="pilot"); ap.add_argument("--n", type=int, default=10); o = ap.parse_args()
    V = pd.read_csv(f"{o.data}/vetted.csv"); AST, RV = load_epochs(o.data)
    S = V[(V.e >= 0.95) & (V.dBIC_vs_accel > 10)].copy(); print(len(S), "of", len(V), "stars have e>=0.95 and dBIC_vs_accel>10;", int((V.e >= 0.95).sum()), "have e>=0.95")
    rows = []
    for k, row in S.iterrows():
        sid = int(row.source_id); a = gf.prewhiten(gf.bin_astro(AST[sid])); r = gf.clean_rv(RV.get(sid)); th = (row.P, row.e, row.Tp)
        e_list = [0.0, 0.3, 0.6, 0.8, 0.9, 0.95, 0.97, 0.99]; chis = {}
        for ef in e_list: chis[ef] = prof_e(a, r, row.P, ef)[0]
        best_ef = min(chis, key=chis.get); chi_cap = gf.chi2_batch(a, r, [th], r is not None)["chi"][0]
        # per-transit contribution of the orbit over the 5-par baseline (astrometry only)
        res_o = model_resid(a, None, th); res_5 = a["w"] / a["sig"]; gain = res_5 ** 2 - res_o ** 2; top3 = np.sort(gain)[::-1][:3].sum() / max(gain.sum(), 1e-9)
        order = np.argsort(-np.abs(res_5)); tt = np.sort(a["t"])
        # periastron phase of the best fit relative to the data span: is it inside the observed baseline?
        n_cyc = (a["t"].max() - a["t"].min()) / row.P; ph = ((a["t"] - row.Tp) / row.P) % 1; dphi = np.minimum(ph, 1 - ph)
        n_near = int((dphi < 0.03).sum())
        rows.append(dict(source_id=sid, G=row.phot_g_mean_mag, n_fov=len(a["t"]), P=row.P, P_over_span=row.P / row.t_span, is_unclosed=row.P > row.t_span, e_fit=row.e, a0=row.a0, a0_signif=row.a0_signif,
            dBIC_accel=row.dBIC_vs_accel, ruwe=row.ruwe, chi2_5p_over_N=row.chi2_5p / len(a["t"]) / row.s2_astro, **{f"chi2_e{ef}": round(chis[ef] - min(chis.values()), 1) for ef in e_list}, best_fixed_e=best_ef,
            top3_gain_frac=round(top3, 2), n_resid_gt4sig_5p=int((np.abs(res_5) > 4).sum()), max_abs_resid_5p=round(float(np.abs(res_5).max()), 1), n_near_periastron=n_near, n_cycles_in_span=round(n_cyc, 2)))
        print(rows[-1]["source_id"], "P/span %.2f" % rows[-1]["P_over_span"], "dchi2 vs e:", {ef: rows[-1][f"chi2_e{ef}"] for ef in e_list}, "top3 gain frac", rows[-1]["top3_gain_frac"], "outl", rows[-1]["n_resid_gt4sig_5p"], flush=True)
    T = pd.DataFrame(rows); T.to_csv(f"{o.data}/e_pileup_table.csv", index=False); print(T.drop(columns=[]).describe().T[["mean", "50%"]].round(2).to_string())

if __name__ == "__main__": main()
