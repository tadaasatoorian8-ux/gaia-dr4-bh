"""False-positive funnel v2 (GAMS 2612.15890, Shui+ 2612.15148, An+ 2612.09953, Cetin 2612.02630, audited).

  python vetting.py --data data [--n-boot 1000] [--device cuda]
Outputs: <data>/vetted.csv (every star, every veto column), <data>/candidates.csv, <data>/plots/*.png

Stage 1 (point-estimate vetoes, all stars): fit ok, parallax consistency, period aliases (1 yr, 0.5 yr, Gaia precession ~63 d, beat
  frequencies), scan-angle, eclipsing / LPV / resolved-pair contaminants, DR4-calibrated crowding, grid/e edges.
Stage 2 (posterior, shortlist only): (P,e,Tp,parallax) posterior -> a0, f_M, M2 percentiles; DeltaBIC / a0 significance from the
  posterior; triple veto AMRF_p05 > A_triple (main-sequence primaries only; giants go to the 'giant' stream, no MS triple test);
  RV amplitude ratio K_obs/K_pred. Unclosed orbits (P > data span) are NOT vetoed: they carry M2_min = M2_p05 (lower limit).
Stage 3: bootstrap stability (resample FOV transits) + plots.   omega vs omega_RV is a diagnostic only (mod 180 deg).
"""
import argparse, os, sys, numpy as np, pandas as pd, torch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gpu_fit as gf

HERE = os.path.dirname(os.path.abspath(__file__))
# main-sequence G-band absolute magnitude vs mass (Pecaut & Mamajek 2013, approximate)
MS_MASS = np.array([0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90, 1.00, 1.10, 1.20, 1.40, 1.60, 1.80, 2.00, 2.20, 2.50])
MS_MG   = np.array([13.9, 12.6, 11.6, 10.4, 9.4,  8.5,  7.6,  6.8,  6.0,  5.3,  4.7,  4.3,  3.9,  3.1,  2.5,  2.0,  1.5,  1.1,  0.6])
def mg_of_mass(m): return np.interp(m, MS_MASS, MS_MG)
def mass_of_mg(mg): return np.interp(-mg, -MS_MG, MS_MASS)
_AT = {}
def A_triple(M1):
    """Max AMRF of an unresolved close MS+MS companion pair (Shahaf+2019 boundary); approximate G-band M-L relation."""
    key = round(float(M1), 2)
    if key in _AT: return _AT[key]
    best = 0.0
    for q in np.linspace(0.05, 2.0, 160):
        for q2 in np.linspace(0.05, 1.0, 40):
            ma = q * M1 / (1 + q2); mb = q2 * ma
            if ma > M1 or ma < 0.08: continue
            S = 10 ** (-0.4 * (mg_of_mass(ma) - mg_of_mass(M1))) + 10 ** (-0.4 * (mg_of_mass(max(mb, .08)) - mg_of_mass(M1)))
            if S > 1: continue
            best = max(best, (1 + q) ** (1 / 3) * (q / (1 + q) - S / (1 + S)))
    _AT[key] = best; return best

SPECIAL_P = {"1yr": 365.25, "0.5yr": 182.625, "precession": 62.97, "1/3yr": 121.75, "0.25yr": 91.31}
def alias_related(P, Palt, tol=0.03):
    """Palt is an alias of P: equal to a Gaia-year beat |1/P +- 1/365.25| (or harmonic thereof)?"""
    if not (np.isfinite(P) and np.isfinite(Palt)): return False
    f, fa = 1 / P, 1 / Palt; ys = [1 / 365.25, 2 / 365.25, 1 / 62.97]
    return any(abs(fa - abs(f + s * y)) / fa < tol for y in ys for s in (1, -1)) or any(abs(fa - abs(f - s * y)) / fa < tol for y in ys for s in (1, -1))

def load_cal(path=None):
    C = pd.read_csv(path or os.path.join(HERE, "crowd_calibration.csv")); C["g_mid"] = (C.g_lo + C.g_hi) / 2; return C
def crowd_thresholds(G, C):
    return {k: np.interp(G, C.g_mid, C[k]) for k in ("hg_p99", "mp_p99", "ow_p99")}

def stage1(D, C):
    ok = D.status.eq("ok"); G = D.phot_g_mean_mag.values
    D["v_fit"] = ~ok
    D["is_unclosed"] = ok & (D.P > D.t_span)
    # parallax consistency (reference: the acceleration-solution parallax when present; 0.03 mas systematics floor)
    ref = D.acc_parallax.where(D.acc_parallax.notna(), D.parallax); rerr = D.acc_parallax_error.where(D.acc_parallax.notna(), D.parallax_error)
    sig = np.sqrt(D.plx_fit_err.fillna(0) ** 2 + rerr.fillna(0) ** 2 + 0.03 ** 2)
    D["plx_shift_sigma"] = (D.plx_fit - ref).abs() / sig; D["plx_shift_frac"] = (D.plx_fit - ref).abs() / ref
    D["v_parallax"] = ok & ((D.plx_shift_sigma > 5) | (D.plx_shift_frac > 0.30))
    # bias-corrected parallax (used in RV alias-rescue K_pred and masses)
    D["plx_corr"] = D.plx_fit - D.tentative_parallax_bias.fillna(0)
    # aliases
    # special periods: match within the frequency resolution of the data, |1/P - 1/P_s| < 0.5 / t_span (~+-10% at 1 yr, +-5% at 0.5 yr, +-1.7% at 63 d for a 5-yr span)
    fres = 0.5 / D.t_span.clip(lower=30)
    sp = pd.DataFrame({k: (np.abs(1 / D.P - 1 / v) < fres) for k, v in SPECIAL_P.items()}); D["alias_special_any"] = sp.any(axis=1)
    D["alias_special_1yr"] = sp["1yr"]
    # scanning-law aliases are astrometry-only; an independent RV orbit with K consistent with K_pred(a0, P) (>=3 sigma, omega within 45 deg mod 180)
    # rescues a non-1-yr special-period match (1 yr is exactly degenerate with parallax, so it is never rescued; the parallax veto still applies)
    rv_conf = (D.n_rv.fillna(0) >= 8) & (D.K_obs / D.K_obs_err.replace(0, np.nan) >= 3) & D.K_obs.notna() & ((D.K_obs / gf.k_pred(D.a0, D.plx_corr, D.P, D.e, D.inc)).between(0.6, 1.6)) & (D.omega_diff180 < 45)
    D["alias_rv_rescued"] = D.alias_special_any & ~D.alias_special_1yr & rv_conf
    D["alias_special"] = D.alias_special_any & ~D.alias_rv_rescued
    D["alias_beat"] = [ok_ and any(alias_related(P, Pa) and da < 16 for Pa, da in ((p1, d1), (p2, d2))) for ok_, P, p1, d1, p2, d2 in
                       zip(ok, D.P, D.P_alt1, D.dchi2_alt1, D.P_alt2, D.dchi2_alt2)]
    D["v_alias"] = ok & (D.alias_special | D.alias_beat)
    D["multimodal"] = ok & ~D.is_unclosed & (D.dchi2_alt1 < 9) & ~D.v_alias       # competing non-alias period (closed orbits only)
    D["v_scanangle"] = ok & (D.P < 365.25) & (D.astro_scanangle_ampl35_over_error >= 5)
    D["v_eclipsing"] = D.c_eb.fillna(False).astype(bool); D["v_lpv"] = D.c_lpv.fillna(False).astype(bool); D["v_optpair"] = D.c_optpair.fillna(False).astype(bool)
    th = crowd_thresholds(G, C)
    D["crowd_n"] = (D.ipd_gof_harmonic_amplitude > th["hg_p99"]).astype(int) + (D.ipd_frac_multi_peak > th["mp_p99"]) + (D.ipd_frac_odd_win > np.maximum(th["ow_p99"], 1))
    D["v_crowding"] = D.crowd_n >= 1
    D["v_edge"] = ok & ((D.edge_P == 1) | (D.edge_e == 1))
    # spike / outlier-driven fits: significance left after removing the 3 most influential transits (e >= 0.95 pile-up diagnosis, pilot/e_pileup_diagnosis.md)
    D["dBIC_wo_top3"] = (D.gain_total - D.gain_top3) / D.s2_astro.fillna(1) - 7 * np.log(D.n_fov.clip(lower=1))
    D["v_spike"] = ok & ~(D.dBIC_wo_top3 > 10)
    # masses (bias-corrected parallax; FLAME -> GSP-Phot -> main-sequence M_G)
    D["M_G0"] = D.phot_g_mean_mag + 5 * np.log10(D.plx_corr.clip(lower=1e-3) / 100) - D.ag_gspphot.fillna(0)
    D["M1"] = D.mass_flame.where(D.mass_flame.notna(), D.mass_gspphot); D["M1_src"] = np.where(D.mass_flame.notna(), "flame", np.where(D.mass_gspphot.notna(), "gspphot", "MS_MG"))
    miss = D.M1.isna(); D.loc[miss, "M1"] = mass_of_mg(D.M_G0[miss])
    D["evolved"] = D.evolved.fillna(False).astype(bool) if "evolved" in D else False
    D["stream"] = np.where(D.evolved, "giant", "ms")
    D["jitter_note"] = D.evolved & (D.P < 75)         # convective photocentre jitter ~6% R* matters for P < 75 d (giants)
    P_yr = D.P / 365.25
    D["fM"] = (D.a0 / D.plx_corr) ** 3 / P_yr ** 2
    D["M2_dark"] = np.where(ok, gf.m2_dark(D.fM.fillna(1e-6).values, D.M1.fillna(1).values), np.nan)
    D["AMRF"] = (D.a0 / D.plx_corr) * P_yr ** (-2 / 3) * D.M1 ** (-1 / 3)
    D["A_triple"] = [A_triple(min(max(m, 0.15), 2.4)) if np.isfinite(m) else np.nan for m in D.M1]
    s2 = D.s2_astro.fillna(1); lnN = np.log(D.n_fov.clip(lower=1))
    D["dBIC_vs_single"] = (D.chi2_5p - D.chi2_astro) / s2 - 7 * lnN; D["dBIC_vs_accel"] = (D.chi2_9p - D.chi2_astro) / s2 - 3 * lnN
    D["v_signif"] = ok & ~((D.a0_signif > 5) & (D.dBIC_vs_single > 10) & (D.dBIC_vs_accel > 10))
    D["v_triple"] = ok & ~D.evolved & ~(D.AMRF > D.A_triple)           # MS primaries only
    D["K_pred"] = gf.k_pred(D.a0, D.plx_corr, D.P, D.e, D.inc); D["K_ratio"] = D.K_obs / D.K_pred
    D["rv_usable"] = D.n_rv.fillna(0) >= 8; D["needs_ground_rv"] = ~D.rv_usable
    D["v_rv"] = ok & D.rv_usable & ((D.K_ratio < 0.6) | (D.K_ratio > 1.6)) & ((D.K_obs - D.K_pred).abs() > 3 * D.K_obs_err)
    return D

PRE = ["v_fit", "v_parallax", "v_alias", "v_scanangle", "v_eclipsing", "v_lpv", "v_crowding", "v_edge", "v_spike"]   # c_optpair / c_cc / c_nlspectro / c_bhcat are flags only
PHYS = ["v_signif", "v_triple", "v_rv", "v_ess"]

def orbit_signal(a, th):
    P, e, Tp = th; o = gf.chi2_batch(a, None, [th], False); p = o["pa"][0]
    M = 2 * np.pi * (a["t"] - Tp) / P; E = gf.kepler(torch.tensor(M), torch.tensor(e)).numpy()
    X = np.cos(E) - e; Y = np.sqrt(1 - e * e) * np.sin(E)
    return np.c_[X * a["s"], Y * a["s"], X * a["c"], Y * a["c"]] @ p[5:9]

BOOT_MAX_BYTES = 1.5e9          # budget for one bootstrap chunk; copies=3.7 is calibrated on BH1 (n=64: 11.1 MB per resample measured) so process peak RSS ~ 0.3 GB + chunk <= ~2 GB

def boot_chunk_size(n_obs, dt, chunk_rows=4, per=112, n_cols=13, copies=3.7):
    """Resamples per chunk so that chunk_rows*per*n_obs*n_cols*itemsize*copies*chunk <= BOOT_MAX_BYTES (D, DW and the einsum temporaries)."""
    item = torch.finfo(dt).bits // 8
    return max(1, int(BOOT_MAX_BYTES // (chunk_rows * per * max(n_obs, 1) * n_cols * item * copies)))

def bootstrap(a, r, P, unclosed, n_boot, dev, dt, rng, chunk=0):
    """Resample FOV transits (multiplicity weights) n_boot times; fraction whose best period stays within tol of P.
    ALL resampling draws are made up front from rng, then the scans run in chunks, so the draws (and boot_frac) do not depend on chunk size."""
    grid, nP = gf.make_grid(max(P / 3, 5), P * 3, 300); n = len(a["t"])
    mult = np.stack([np.bincount(rng.integers(0, n, n), minlength=n) for _ in range(n_boot)])
    chunk = chunk or boot_chunk_size(n, dt); Pb = []
    for c0 in range(0, n_boot, chunk):
        mc = mult[c0:c0 + chunk]; A, R = gf.pack([a] * len(mc), [r] * len(mc), dev, dt)
        m = torch.zeros_like(A["W"]); m[:, :n] = torch.tensor(mc, dtype=dt, device=dev)
        Pb.append(gf.scan(A, R, grid, nP, chunk_rows=4, mult=m)["best_theta"][:, 0]); del A, R, m
    Pb = np.concatenate(Pb); tol = 0.4 if unclosed else 0.1
    return float(np.mean(np.abs(np.log(Pb / P)) < tol)), np.percentile(Pb, [16, 50, 84])

def plot(a, r, row, th, out):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    sig = orbit_signal(a, th); res = a["w"]; ph = ((a["t"] - th[2]) / th[0]) % 1
    fig, ax = plt.subplots(1, 2 if r is not None else 1, figsize=(11, 4)); ax = np.atleast_1d(ax)
    ax[0].errorbar(ph, res, a["sig"], fmt="o", ms=3); ax[0].plot(ph, sig, "r.", ms=4); ax[0].set_xlabel("orbital phase"); ax[0].set_ylabel("AL signal [mas]")
    ax[0].set_title(f"{int(row.source_id)} P={row.P:.0f} d e={row.e:.2f} a0={row.a0:.2f} M2={row.get('M2_p50', row.M2_dark):.1f}", fontsize=9)
    if r is not None:
        o = gf.chi2_batch(a, r, [th], True); pr = o["pr"][0]; vm = np.average(r["v"], weights=r["sig"] ** -2)
        tt = np.linspace(th[2], th[2] + th[0], 400); E = gf.kepler(torch.tensor(2 * np.pi * (tt - th[2]) / th[0]), torch.tensor(th[1])).numpy(); den = 1 - th[1] * np.cos(E)
        mod = pr[0] + vm + pr[1] * (-np.sin(E) / den) + pr[2] * np.sqrt(1 - th[1] ** 2) * np.cos(E) / den
        ax[1].errorbar(((r["t"] - th[2]) / th[0]) % 1, r["v"], r["sig"], fmt="o", ms=3); ax[1].plot(((tt - th[2]) / th[0]) % 1, mod, "r.", ms=1)
        ax[1].set_xlabel("orbital phase"); ax[1].set_ylabel("RV [km/s]"); ax[1].set_title(f"K_obs/K_pred = {row.K_ratio:.2f}", fontsize=9)
    fig.tight_layout(); fig.savefig(out, dpi=100); plt.close(fig)

def vet(D, AST, RV, C, dev="cpu", n_boot=1000, max_post=0, ess_min=200, max_boot=50, outdir=None, flags=None, bootstrap_on=True, boot_chunk=0):
    D = stage1(D.copy(), C)
    D["pre_ok"] = ~D[PRE].fillna(False).any(axis=1)
    for c in ("a0_p05", "a0_p50", "a0_p95", "fM_p05", "fM_p50", "fM_p95", "M2_p05", "M2_p50", "M2_p95", "M2_min", "AMRF_p05", "post_ess", "post_ess_last", "post_rounds", "M2_nonfinite_frac", "M2_gt1000_frac", "a0_signif_post", "plx_p50"): D[c] = np.nan
    D["posterior_done"] = False
    sl = D[D.pre_ok & (D.a0_signif > 3)].sort_values("dBIC_vs_accel", ascending=False)
    if max_post and max_post > 0: sl = sl.head(max_post)         # --max-post 0 (default) = every stage-1 survivor
    for idx, row in sl.iterrows():
        a = gf.prewhiten(gf.bin_astro(AST[row.source_id], None if flags is None else flags.get(row.source_id))); r = gf.clean_rv(RV.get(row.source_id))
        try:
            po = gf.posterior(a, r, (row.P, row.e, row.Tp), unclosed=bool(row.is_unclosed), plx_bias=float(row.tentative_parallax_bias if np.isfinite(row.tentative_parallax_bias) else 0), M1=row.M1, seed=int(row.source_id) % 2**31, ess_min=ess_min)
        except Exception as ex:                      # a failed posterior is recorded, never silently dropped
            D.loc[idx, "post_error"] = str(ex)[:80]; continue
        for k in ("a0_p05", "a0_p50", "a0_p95", "fM_p05", "fM_p50", "fM_p95", "M2_p05", "M2_p50", "M2_p95", "M2_min", "plx_p50"): D.loc[idx, k] = po.get(k, np.nan)
        D.loc[idx, "post_ess"] = po["ess"]; D.loc[idx, "post_ess_last"] = po["ess_last"]; D.loc[idx, "post_rounds"] = po["rounds"]; D.loc[idx, "M2_nonfinite_frac"] = po.get("M2_nonfinite_frac", np.nan); D.loc[idx, "M2_gt1000_frac"] = po.get("M2_gt1000_frac", np.nan); D.loc[idx, "a0_signif_post"] = po["a0_p50"] / max((po["a0_p84"] - po["a0_p16"]) / 2, 1e-9)
        amrf = (po["_a0"] / po["_plx"].clip(min=1e-3)) * (po["_P"] / 365.25) ** (-2 / 3) * row.M1 ** (-1 / 3); D.loc[idx, "AMRF_p05"] = np.percentile(amrf, 5)
        D.loc[idx, "posterior_done"] = True
    pd_ = D.posterior_done
    # posterior-based replacements of the physical vetoes
    D.loc[pd_, "v_signif"] = ~((D.a0_signif_post > 5) & (D.dBIC_vs_single > 10) & (D.dBIC_vs_accel > 10))[pd_]
    D.loc[pd_, "v_triple"] = (~D.evolved & ~(D.AMRF_p05 > D.A_triple))[pd_]
    D["v_ess"] = (pd_ & ~(D.post_ess >= ess_min)).astype(bool)          # posterior ESS gate: percentiles from < ess_min effective draws are not trusted
    D["n_vetoes"] = D[PRE + PHYS].fillna(False).astype(int).sum(axis=1)
    D["survivor"] = D.status.eq("ok") & D.pre_ok & D.posterior_done & ~D[PHYS].fillna(False).any(axis=1)
    # closed orbits: point-estimate window on M2_p50. Unclosed orbits (P > span): M2_p50 is prior-driven, so only the LOWER bound counts
    D["in_window"] = ~D.is_unclosed & D.M2_p50.between(2.0, 7.0); D["in_gap"] = ~D.is_unclosed & D.M2_p50.between(2.3, 6.4)
    D["lb_window"] = D.is_unclosed & (D.M2_min >= 2.0); D["lb_gap"] = D.is_unclosed & (D.M2_min >= 2.3)
    D["cand_kind"] = np.where(D.is_unclosed, "lower_bound", "point")
    D["boot_frac"] = np.nan
    if bootstrap_on and outdir:
        os.makedirs(f"{outdir}/plots", exist_ok=True); dt = torch.float64 if dev == "cpu" else torch.float32; rng = np.random.default_rng(3)
        for idx, row in D[D.survivor].sort_values("M2_p50", ascending=False).head(max_boot).iterrows():
            a = gf.prewhiten(gf.bin_astro(AST[row.source_id], None if flags is None else flags.get(row.source_id))); r = gf.clean_rv(RV.get(row.source_id))
            D.loc[idx, "boot_frac"], _ = bootstrap(a, r, row.P, bool(row.is_unclosed), n_boot, dev, dt, rng, boot_chunk)
            plot(a, r, D.loc[idx], (row.P, row.e, row.Tp), f"{outdir}/plots/{int(row.source_id)}.png")
    D["boot_ok"] = D.boot_frac >= 0.8
    D["candidate"] = D.survivor & D.boot_ok & (D.M2_gt1000_frac.fillna(0) < 0.05) & ((D.in_window & (D.M2_min >= 1.4)) | D.lb_window)     # closed: M2_p50 in [2,7] and M2_min above max NS mass; unclosed: M2_min >= 2 M_sun
    return D

def funnel(D):
    lines = ["veto".ljust(18) + "flagged"]
    for v in PRE + PHYS: lines.append(f"{v:18s}{int(D[v].fillna(False).sum())}")
    for v in ("is_unclosed", "multimodal", "evolved", "jitter_note", "needs_ground_rv"): lines.append(f"[flag] {v:11s}{int(D[v].fillna(False).sum())}")
    lines.append(f"total {len(D)}  fitted {int(D.status.eq('ok').sum())}  pass stage-1 {int(D.pre_ok.sum())}  posterior {int(D.posterior_done.sum())}  "
                 f"survivors {int(D.survivor.sum())}  bootstrap-stable {int(D.boot_ok.sum())}  closed M2 in [2,7] {int((D.survivor & D.in_window).sum())}  unclosed M2_min>=2 {int((D.survivor & D.lb_window).sum())}  candidates {int(D.candidate.sum())}")
    return "\n".join(lines)

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--data", default="data"); ap.add_argument("--n-boot", type=int, default=1000)
    ap.add_argument("--device"); ap.add_argument("--max-post", type=int, default=0, help="0 = all stage-1 survivors"); ap.add_argument("--ess-min", type=float, default=200); ap.add_argument("--boot-chunk", type=int, default=0, help="bootstrap resamples per chunk (0 = auto, <=1.5 GB)"); ap.add_argument("--max-boot", type=int, default=50); ap.add_argument("--cal")
    o = ap.parse_args(); dev = gf.pick_device(o.device)
    from run_hunt import load_epochs
    D = pd.read_csv(f"{o.data}/results.csv").merge(pd.read_csv(f"{o.data}/targets.csv"), on="source_id", how="left")
    C = load_cal(o.cal); S1 = stage1(D.copy(), C)                    # only the stage-1 survivors need their epoch files (never load the whole slice)
    need = S1[~S1[PRE].fillna(False).any(axis=1) & (S1.a0_signif > 3)].sort_values("dBIC_vs_accel", ascending=False).source_id
    AST, RVS = load_epochs(o.data, ids=need if o.max_post == 0 else need.head(o.max_post))
    D = vet(D, AST, RVS, load_cal(o.cal), dev, o.n_boot, o.max_post, o.ess_min, o.max_boot, o.data, boot_chunk=o.boot_chunk)
    D.to_csv(f"{o.data}/vetted.csv", index=False); D[D.candidate].to_csv(f"{o.data}/candidates.csv", index=False)
    txt = funnel(D); print(txt); open(f"{o.data}/funnel.txt", "w").write(txt + "\n")

if __name__ == "__main__":
    main()
