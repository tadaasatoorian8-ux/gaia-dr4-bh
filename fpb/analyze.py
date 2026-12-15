import json, numpy as np, pandas as pd, collections
from scipy.stats import beta
B = "/workspace/gaia-dr4-bh/fpb/"
NS = 224756; NSURV = 9
def ul95(k, n): return 1.0 if k >= n else float(beta.ppf(0.95, k + 1, n - k))     # one-sided 95% Clopper-Pearson upper limit
def ci95(k, n): return (0.0 if k == 0 else float(beta.ppf(0.025, k, n - k + 1)), 1.0 if k == n else float(beta.ppf(0.975, k + 1, n - k)))
out = {}
N = pd.DataFrame([json.loads(l) for l in open(B + "res_nulls.jsonl")])
n = len(N); ok = N.status.eq("ok")
st = dict(n=n, fitted=int(ok.sum()), errors=int((~ok).sum()), stage1_pass=int(N.pre_ok.fillna(False).astype(bool).sum()),
          posterior_run=int(N.posterior_done.fillna(False).astype(bool).sum()), stage2_survivor=int(N.survivor.fillna(False).astype(bool).sum()), strong=int(N.strong.fillna(False).astype(bool).sum()),
          a0_signif_gt5=int((N.a0_signif > 5).sum()), post_error=int(N.post_error.notna().sum()) if "post_error" in N else 0)
k = st["strong"]; st["strong_rate"] = k / n; st["strong_ul95"] = ul95(k, n); st["expected_false_strong_ul95"] = ul95(k, n) * NS
st["expected_false_strong_point"] = k / n * NS
k1 = st["stage1_pass"]; st["stage1_rate"] = k1 / n; st["stage1_ul95"] = ul95(k1, n)
k2 = st["stage2_survivor"]; st["stage2_rate"] = k2 / n; st["stage2_ul95"] = ul95(k2, n)
st["n_needed_for_ul_below_survivors"] = int(np.ceil(np.log(0.05) / np.log(1 - NSURV / NS)))
st["n_needed_for_ul_below_1"] = int(np.ceil(np.log(0.05) / np.log(1 - 1 / NS)))
vc = collections.Counter(v for L in N.stage1_vetoes.dropna() for v in L); st["stage1_veto_counts"] = dict(vc)
fc = collections.Counter((f[0] if isinstance(f, list) and f else "none") for f in N.fails); st["first_fail"] = dict(fc)
st["a0_signif_quantiles"] = {q: round(float(N.a0_signif.quantile(q)), 2) for q in (0.5, 0.9, 0.99, 1.0)}
# period clustering of null fits at the Stage-3 alias-killed periods
AL = [("27.1", 26.1, 28.1), ("34.2", 33.2, 35.2), ("42.5", 41.5, 43.5), ("45.6", 44.6, 46.6), ("47.2", 46.2, 48.2), ("52.5-55", 51.5, 56.0), ("96.3", 96.3*0.98, 96.3*1.02), ("98.5", 98.5*0.98, 98.5*1.02)]
lnP = np.log(N.P.dropna()); lo, hi = np.log(20), np.log(12000)
rows = []
for nm, a, b in AL:
    cnt = int(((N.P >= a) & (N.P <= b)).sum()); exp = len(lnP) * (np.log(b) - np.log(a)) / (hi - lo)
    c1 = int(((N.P >= a) & (N.P <= b) & N.pre_ok.fillna(False).astype(bool)).sum())
    cs = int(((N.P >= a) & (N.P <= b) & N.survivor.fillna(False).astype(bool)).sum())
    rows.append(dict(window=nm, P_lo=round(a, 2), P_hi=round(b, 2), null_fits=cnt, expected_if_uniform_lnP=round(exp, 2), stage1_pass=c1, stage2_surv=cs))
st["alias_windows"] = rows
st["passers"] = N[N.pre_ok.fillna(False).astype(bool)][["source_id", "P", "e", "a0_signif", "fails", "alias_list"]].to_dict("records")
out["nulls"] = st
# injections
I = pd.DataFrame([json.loads(l) for l in open(B + "res_inj.jsonl")]); T = pd.DataFrame(json.load(open(B + "inj_truth_fpb.json")))
J = T.merge(I, left_on="id", right_on="source_id", how="left", suffixes=("_t", ""))
J["strong"] = J.strong.fillna(False).astype(bool)
J["P_ok"] = (J.P / J.P_d - 1).abs() <= 0.05
J["recovered"] = J.strong & J.P_ok
J["M2_in"] = [bool(isinstance(m, list) and m[0] <= x * 1.0 <= m[2] * 1.0) if isinstance(m, list) else False for m, x in zip(J.get("M2_16_50_84", [None]*len(J)), J.M2_Msun)]
def first(f): return f[0].split(":")[0] + ":" + f[0].split(":")[1].split(",")[0] if isinstance(f, list) and f else "PASS"
J["first_fail"] = [first(f) for f in J.fails]
J["post_err"] = J.post_error.notna() if "post_error" in J else False
J["a0_over_sig"] = J.a0_mas  # filled below
res = {}
for cls, g in J.groupby("cls"):
    res[cls] = dict(n=len(g), strong=int(g.strong.sum()), recovered=int(g.recovered.sum()), first_fail=dict(collections.Counter(g.first_fail)))
out["inj_by_class"] = res
G = J[J.cls == "general"].copy()
def binned(col, edges):
    r = []
    for a, b in zip(edges[:-1], edges[1:]):
        g = G[(G[col] >= a) & (G[col] < b)]; k = int(g.recovered.sum()); lo_, hi_ = ci95(k, len(g)) if len(g) else (np.nan, np.nan)
        r.append(dict(bin=f"{a}-{b}", n=len(g), recovered=k, frac=round(k/len(g), 2) if len(g) else None, ci95=[round(lo_, 2), round(hi_, 2)]))
    return r
out["completeness_P"] = binned("P_d", [10, 22, 50, 100, 300, 1000, 2001])
out["completeness_e"] = binned("e_t" if "e_t" in G else "e", [0, 0.3, 0.6, 0.91])
out["completeness_M2"] = binned("M2_Msun", [1.5, 2.5, 4, 7, 12, 20.1])
out["completeness_a0"] = binned("a0_mas", [0, 0.1, 0.2, 0.4, 1, 3, 100])
# detectable subset: true M2 >= 2.5 (so p16 >= 2 is attainable), 22 <= P <= 1700, a0 >= 0.2 mas
D = G[(G.M2_Msun >= 2.5) & (G.P_d >= 22) & (G.P_d <= 1700) & (G.a0_mas >= 0.2)]
out["detectable_subset"] = dict(n=len(D), recovered=int(D.recovered.sum()), first_fail=dict(collections.Counter(D.first_fail)), post_error=int(D.post_err.sum()),
                                v_ess=int(sum("v_ess" in str(f) for f in D.fails)))
out["general_overall"] = dict(n=len(G), recovered=int(G.recovered.sum()), strong=int(G.strong.sum()), M2_true_in_16_84=int((G.recovered & G.M2_in).sum()))
out["posterior_failures_all_inj"] = dict(post_error=int(J.post_err.sum()), v_ess=int(sum("v_ess" in str(f) for f in J.fails)))
out["false_strong_from_low_mass"] = J[J.strong & (J.M2_Msun < 2)][["id", "cls", "P_d", "e_t" if "e_t" in J else "e", "M2_Msun", "M2_16_50_84"]].to_dict("records")
out["strong_wrong_P"] = J[J.strong & ~J.P_ok][["id", "cls", "P_d", "P", "M2_Msun"]].to_dict("records")
out["alias_or_highe_strong"] = J[J.strong & J.cls.isin(["alias_0.5yr", "alias_1yr", "high_e"])][["id", "cls", "P_d", "P", "e_t" if "e_t" in J else "e", "M2_Msun", "M2_16_50_84"]].to_dict("records")
J.to_csv(B + "inj_joined.csv", index=False)
json.dump(out, open(B + "fpb_summary.json", "w"), indent=1, default=str)
print(json.dumps(out, indent=1, default=str)[:12000])
