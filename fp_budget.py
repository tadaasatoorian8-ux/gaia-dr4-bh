"""Exact false-positive-channel counts from <data>/vetted.csv (feeds docs/false_positive_budget.md).
  python fp_budget.py --data pilot        -> prints markdown tables and writes <data>/fp_budget_counts.json"""
import sys, os, json, argparse, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import vetting as V

CH = {"crowding / IPD blends": ["v_crowding"], "period & scan-angle aliases": ["v_alias", "v_scanangle"], "outlier / periastron-spike fits": ["v_spike"],
      "parallax-shift fakes": ["v_parallax"], "grid / e-cap edge fits": ["v_edge"], "eclipsing / long-period variable contaminants": ["v_eclipsing", "v_lpv"],
      "hierarchical-triple / luminous-companion impostors": ["v_triple", "v_rv"], "unconstrained significance": ["v_signif"], "posterior-ESS gate": ["v_ess"]}

def wilson(k, n, z=1.96):
    p = k / n; d = 1 + z * z / n; c = p + z * z / (2 * n); h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)); return (c - h) / d, (c + h) / d

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--data", default="pilot"); o = ap.parse_args()
    D = pd.read_csv(f"{o.data}/vetted.csv"); n = len(D); vs = V.PRE + V.PHYS; B = {v: D[v].fillna(False).astype(bool) for v in vs}
    pre_any = pd.concat([B[v] for v in V.PRE], axis=1).any(axis=1); rows = []
    for ch, cols in CH.items():
        m = pd.concat([B[v] for v in cols], axis=1).any(axis=1)
        others_pre = [v for v in V.PRE if v not in cols]; only_pre = m & ~pd.concat([B[v] for v in others_pre], axis=1).any(axis=1) if cols[0] in V.PRE else None
        rows.append(dict(channel=ch, vetoes="+".join(cols), flagged=int(m.sum()), frac=round(m.mean(), 3), flagged_only_by_this_stage1=(int(only_pre.sum()) if only_pre is not None else None)))
    T = pd.DataFrame(rows)
    # removal test: stars that would SURVIVE if one veto were dropped (stage-2 vetoes only exist for stars that passed stage 1 and got a posterior)
    rem = {}
    for v in vs:
        others = [u for u in vs if u != v]; anyo = pd.concat([B[u] for u in others], axis=1).any(axis=1)
        ok = D.status.eq("ok") & ~anyo & (B[v] if v in V.PRE else True)
        rem[v] = int(((~anyo) & D.status.eq("ok") & B[v]).sum()) if v in V.PRE else int((D.posterior_done.fillna(False).astype(bool) & ~anyo & B[v]).sum())
    # sequential waterfall
    cur = pd.Series(True, index=D.index); wf = []
    for v in vs:
        new = B[v] & cur; cur &= ~B[v]; wf.append((v, int(new.sum()), int(cur.sum())))
    summ = dict(n=n, per_veto={v: int(B[v].sum()) for v in vs}, removal_test_would_pass_if_dropped=rem, waterfall=wf, survivors=int(D.survivor.sum()), candidates=int(D.candidate.sum()),
                survivors_ids=[str(x) for x in D[D.survivor].source_id], pass_stage1=int(D.pre_ok.sum()), posterior_done=int(D.posterior_done.sum()),
                residual_fp_rate_wilson95=[round(x, 4) for x in wilson(int(D.survivor.sum()), n)],
                flags=dict(c_optpair=int(D.c_optpair.fillna(False).sum()), c_cc=int(D.c_cc.fillna(False).sum()), c_nlspectro=int(D.c_nlspectro.fillna(False).sum()), c_bhcat=int(D.c_bhcat.fillna(False).sum()),
                           evolved=int(D.evolved.sum()), unclosed=int(D.is_unclosed.sum()), needs_ground_rv=int(D.needs_ground_rv.sum()), alias_rv_rescued=int(D.alias_rv_rescued.sum()),
                           alias_special_any=int(D.alias_special_any.sum()), alias_beat=int(D.alias_beat.sum()), edge_e=int(D.edge_e.sum()), edge_P=int(D.edge_P.sum()),
                           e_ge_095=int((D.e >= 0.95).sum()), crowd_n_ge1=int((D.crowd_n >= 1).sum()), crowd_n_ge2=int((D.crowd_n >= 2).sum())),
                parallax=dict(median_shift_sigma=round(float(D.plx_shift_sigma.median()), 2), max_shift_sigma=round(float(D.plx_shift_sigma.max()), 1), n_gt5sigma=int((D.plx_shift_sigma > 5).sum()), n_gt30pct=int((D.plx_shift_frac > 0.3).sum())),
                spike=dict(median_top3_frac=round(float(D.spike_top3_frac.median()), 2), n_top3_frac_gt_0_4=int((D.spike_top3_frac > 0.4).sum()), n_wo_top3_below_10=int((D.dBIC_wo_top3 <= 10).sum())))
    json.dump(summ, open(f"{o.data}/fp_budget_counts.json", "w"), indent=1)
    print(T.to_string(index=False)); print(json.dumps({k: summ[k] for k in ("removal_test_would_pass_if_dropped", "waterfall", "flags", "parallax", "spike", "residual_fp_rate_wilson95")}, indent=1))

if __name__ == "__main__": main()
