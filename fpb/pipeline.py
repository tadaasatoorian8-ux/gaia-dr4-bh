"""Frozen hunt pipeline, end to end on one star, CPU only (FP budget / injection-recovery driver).
Uses the frozen code in interim_vet/code (gpu_fit.py = PC copy a0a53387, vetting.py 448059fd) exactly as the hunt + revet2 did:
  fit (2500-pt 20-12000 d grid, top-48 float64 rescoring, refine) -> vetting.stage1 -> vetting.vet stage 2 (posterior, v_signif/v_triple/v_rv/v_ess)
  -> strong-lead gates of interim_vet/revet2.py (posterior a0 signif >= 5, M2 p16 >= 2, ESS, RV test, competing periods, 400-resample 10-4000 d bootstrap).
Gates are evaluated cheapest first and stop at the first failure (verdict is identical; later gates are then not computed).
The bootstrap scan runs in float32, as the hunt did on the GPU (final_vet/stage3_gpu.py). The bootstrap stops early once more than 20% of 400 resamples have missed (outcome then fixed as fail)."""
import os, sys, json, time, numpy as np, pandas as pd, torch
sys.path.insert(0, "/workspace/gaia-dr4-bh/interim_vet/code")
import vetting as vt, gpu_fit as gf
torch.set_num_threads(int(os.environ.get("NT", "1")))
C = vt.load_cal("/workspace/gaia-dr4-bh/interim_vet/code/crowd_calibration.csv")
GRID = gf.make_grid(20.0, 12000.0, 2500)
RES_COLS = ["status", "n_fov", "n_rv_epochs", "n_rv", "P", "e", "Tp", "chi2", "chi2_astro", "chi2_rv", "s2_astro", "plx_fit", "plx_fit_err",
            "A", "B", "F", "G", "a0", "a0_err_lin", "a0_signif", "inc", "omega", "Omega_node", "omega_rv", "omega_diff180", "K_obs", "K_obs_err",
            "gamma", "chi2_5p", "chi2_7p", "chi2_9p", "P_alt1", "dchi2_alt1", "P_alt2", "dchi2_alt2", "t_span", "chi2_coarse32", "P_coarse32",
            "edge_P", "edge_e", "gain_total", "gain_top3", "spike_top3_frac"]
ALIAS = [23.4,25.0,27.1,30.8,31.5,34.2,42.5,45.6,47.2,60.75,76.5,90.9,96.3,98.5,183.5,366,378.9]
def alias_hit(P):
    if 52.5-1 <= P <= 55+1: return "52.5-55"
    for a in ALIAS:
        if abs(P-a) <= (0.02*a if a > 90 else 1.0): return str(a)
    return None
def clean(v):
    if isinstance(v, (np.bool_,)): return bool(v)
    if isinstance(v, (np.floating, np.integer)): v = v.item()
    if isinstance(v, float) and not np.isfinite(v): return None
    return v

def run_star(sid, A, Rv, meta, boot=True, NB=400):
    t0 = time.time(); sid = int(sid); res = dict(source_id=str(sid))
    try:
        a0_ = gf.bin_astro(A)
    except Exception as ex:
        return dict(res, status="load_error", error=repr(ex)[:120], strong=False)
    if a0_ is None: return dict(res, status="no_astro", strong=False)
    a = gf.prewhiten(a0_); r = gf.clean_rv(Rv)
    d = gf.fit_batch([a], [r], "cpu", torch.float64, GRID[0], GRID[1], 4, 48, cpu_workers=1)[0]
    d["source_id"] = sid; d.setdefault("status", "ok" if np.isfinite(d.get("chi2", np.nan)) else "nan")
    d["n_rv_epochs"] = 0 if Rv is None else len(Rv); d["n_rv"] = 0 if r is None else len(r["t"])
    for k in RES_COLS: d.setdefault(k, np.nan)
    m = meta.copy(); m["source_id"] = sid
    D = pd.DataFrame([d]).merge(pd.DataFrame([m]), on="source_id", how="left")
    V = vt.vet(D, {sid: A}, {sid: Rv} if Rv is not None else {}, C, "cpu", bootstrap_on=False); row = V.iloc[0]
    for k in ["status","P","e","Tp","a0","a0_signif","n_fov","n_rv","t_span","is_unclosed","M1","M2_dark","dBIC_vs_single","dBIC_vs_accel","pre_ok","posterior_done","survivor","M2_p05","M2_p50","a0_signif_post","post_ess","K_ratio"]:
        res[k] = clean(row.get(k))
    res["post_error"] = clean(row.get("post_error")) if "post_error" in row else None
    res["stage1_vetoes"] = [c for c in vt.PRE if bool(row[c])]
    res["stage2_vetoes"] = [c for c in vt.PHYS if bool(row.get(c)) and not pd.isna(row.get(c))] if bool(row.pre_ok) and bool(row.posterior_done) else []
    res["alias_list"] = alias_hit(float(row.P)) if np.isfinite(row.P) else None
    res["fails"] = []
    if not bool(row.pre_ok): res["fails"].append("stage1:" + ",".join(res["stage1_vetoes"]))
    elif not bool(row.posterior_done): res["fails"].append("stage2:not_run(a0_signif<=3 or posterior error)")
    elif not bool(row.survivor): res["fails"].append("stage2:" + ",".join(res["stage2_vetoes"]))
    if res["fails"]:
        res["strong"] = False; res["seconds"] = round(time.time()-t0, 1); return res
    # ---- strong-lead gates (revet2.py logic) ----
    t = a["t"]; N = len(t); pb = float(row.tentative_parallax_bias) if np.isfinite(row.tentative_parallax_bias) else 0.0
    po = gf.posterior(a, r, (row.P, row.e, row.Tp), unclosed=bool(row.is_unclosed), plx_bias=pb, M1=row.M1, seed=sid % 2**31, ess_min=200)
    q = lambda k: [round(float(po[f"{k}_p{x}"]), 3) for x in (16, 50, 84)]
    res.update(M2_16_50_84=q("M2"), P_16_50_84=q("P"), e_16_50_84=q("e"), a0_16_50_84=q("a0"),
               a0_signif_post2=round(float(po["a0_p50"]/max((po["a0_p84"]-po["a0_p16"])/2, 1e-9)), 2), ess=float(po["ess"]))
    f = res["fails"]
    if res["a0_signif_post2"] < 5: f.append("gate:a0_signif_post<5")
    if res["M2_16_50_84"][0] < 2: f.append("gate:M2_p16<2")
    if res["ess"] < 200: f.append("gate:ESS<200")
    if r is not None and len(r["t"]) >= 3 and not f:
        vv = np.asarray(r["v"]); s = np.asarray(r["sig"]); w = s**-2; vm = np.average(vv, weights=w); tt = np.asarray(r["t"])
        chi_c = float(np.sum(((vv-vm)/s)**2)); Kp = float(row.K_pred)
        M = 2*np.pi*(tt-row.Tp)/row.P; E = gf.kepler(torch.tensor(M), torch.tensor(float(row.e))).numpy(); nu = 2*np.arctan2(np.sqrt(1+row.e)*np.sin(E/2), np.sqrt(1-row.e)*np.cos(E/2))
        out = []
        for om in [row.omega, row.omega+180]:
            if not np.isfinite(om): continue
            sh = np.cos(nu+np.radians(om))+row.e*np.cos(np.radians(om)); mod = Kp*sh; g = np.average(vv-mod, weights=w); cp = float(np.sum(((vv-mod-g)/s)**2))
            X = np.c_[np.ones_like(sh), sh]; Wm = np.diag(w); b = np.linalg.solve(X.T@Wm@X, X.T@Wm@vv)
            out.append(dict(chi2_pred=cp, K_free=float(b[1])))
        o = min(out, key=lambda z: z["chi2_pred"]); Kr = o["K_free"]/Kp if Kp else np.nan
        res["rv"] = dict(n=int(len(vv)), K_pred=round(Kp, 2), K_ratio=round(float(Kr), 3), dchi2=round(chi_c-o["chi2_pred"], 1))
        if not (0.6 <= Kr <= 2.0 and chi_c-o["chi2_pred"] >= 25): f.append("gate:RV")
    if not f:
        Pg = np.exp(np.linspace(np.log(10), np.log(4000), 3000)); eg = np.arange(0, 1.0, 0.1); ph = np.linspace(0, 1, 24, endpoint=False)
        best = np.full(len(Pg), np.inf); be = np.zeros(len(Pg))
        for e in eg:
            th = np.array([(P, e, p*P) for P in Pg for p in ph]); ch = gf.chi2_batch(a, None, th, False)["chi"].reshape(len(Pg), len(ph)).min(1)
            mm = ch < best; best[mm] = ch[mm]; be[mm] = e
        mins = sorted([i for i in range(1, len(Pg)-1) if best[i] <= best[i-1] and best[i] <= best[i+1]], key=lambda i: best[i])
        comp = []; shown = []
        for i in mins:
            if any(abs(np.log(Pg[i]/p)) < 0.03 for p in shown): continue
            shown.append(Pg[i]); comp.append(dict(P=float(Pg[i]), chi2=float(best[i]), e=float(be[i])))
            if len(shown) >= 8: break
        i0 = int(np.argmin(np.abs(np.log(Pg/row.P)))); c_fit = float(best[max(0, i0-3):i0+4].min()); bad = []
        for c in comp:
            c["dchi2"] = c["chi2"]-c_fit
            if c["dchi2"] < 10 and abs(np.log(c["P"]/row.P)) > 0.05:
                try:
                    phs = np.linspace(0, 1, 48, endpoint=False); ths = [(c["P"], c["e"], p*c["P"]) for p in phs]
                    j = int(np.argmin(gf.chi2_batch(a, None, ths, False)["chi"])); th, chv = gf.refine(a, None, [c["P"], c["e"], ths[j][2]], False)
                    pc = gf.posterior(a, None, th, unclosed=bool(th[0] > t.max()-t.min()), plx_bias=pb, M1=row.M1, seed=sid % 2**31, ess_min=200)
                    c["M2_p16"] = float(pc["M2_p16"])
                    if c["M2_p16"] < 2: bad.append(round(c["P"], 2))
                except Exception as ex: c["err"] = repr(ex)[:80]; bad.append(round(c["P"], 2))
        res["competing_bad"] = bad
        if bad: f.append("gate:competing_period")
    if not f and boot:
        rng = np.random.default_rng(3); mult = np.stack([np.bincount(rng.integers(0, N, N), minlength=N) for _ in range(NB)])
        grid, nP = gf.make_grid(10, 4000, 600); Pb = []
        for c0 in range(0, NB, 20):
            mc = mult[c0:c0+20]; Ap, Rp = gf.pack([a]*len(mc), [None]*len(mc), "cpu", torch.float32)
            mt = torch.zeros_like(Ap["W"]); mt[:, :N] = torch.tensor(mc, dtype=torch.float32)
            Pb.append(gf.scan(Ap, Rp, grid, nP, chunk_rows=4, mult=mt, use_rv=False)["best_theta"][:, 0]); del Ap, Rp, mt
            miss = int(np.sum(np.abs(np.concatenate(Pb)/row.P-1) > 0.05))
            if miss > 0.2*NB: break
        Pb = np.concatenate(Pb); res["boot_done"] = int(len(Pb))
        res["boot_frac"] = round(float(np.mean(np.abs(Pb/row.P-1) <= 0.05)), 4) if len(Pb) == NB else round(1-miss/NB, 4)
        res["boot_frac_upper"] = res["boot_frac"]
        if len(Pb) < NB or res["boot_frac"] < 0.8: f.append("gate:bootstrap<0.8")
    res["strong"] = not f
    res["seconds"] = round(time.time()-t0, 1)
    return res
