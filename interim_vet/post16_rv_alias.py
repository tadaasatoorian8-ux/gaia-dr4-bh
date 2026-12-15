
import sys, numpy as np, pandas as pd, torch
sys.path.insert(0, "code"); import vetting as vt, gpu_fit as gf
torch.set_num_threads(2)
C = pd.read_pickle("out/cands_stage1.pkl")
A = pd.read_csv("out/epoch_astro_cands.csv"); R = pd.read_csv("out/epoch_rv_cands.csv")
AST = dict(tuple(A.groupby("source_id"))); RV = dict(tuple(R.groupby("source_id")))
rows=[]
for _, row in C.iterrows():
    sid=int(row.source_id); a = gf.prewhiten(gf.bin_astro(AST[sid])); r = gf.clean_rv(RV.get(sid))
    try:
      po = gf.posterior(a, r, (row.P, row.e, row.Tp), unclosed=bool(row.is_unclosed), plx_bias=float(row.tentative_parallax_bias if np.isfinite(row.tentative_parallax_bias) else 0), M1=row.M1, seed=sid % 2**31, ess_min=200)
    except Exception as ex:
      po = {"post_error": str(ex)[:80]}
    d = {k:v for k,v in po.items() if not k.startswith("_")}; d["source_id"]=sid
    # RV check: observed RVs vs astrometric-orbit-predicted K
    if r is not None and len(r["t"])>0:
        v=np.asarray(r["v"]); s=np.asarray(r["sig"]); w=s**-2; vm=np.average(v,weights=w)
        d["rv_n_clean"]=len(v); d["rv_std"]=float(np.std(v)); d["rv_med_err"]=float(np.median(s))
        d["rv_chi2_const"]=float(np.sum(((v-vm)/s)**2)); d["rv_dof"]=len(v)-1
        # predicted RV curve from astrometric orbit (K_pred, omega, Tp) with free gamma, compare chi2
        Kp=float(row.K_pred) if np.isfinite(row.K_pred) else np.nan; d["K_pred"]=Kp
        if np.isfinite(Kp):
            t=np.asarray(r["t"]); M=2*np.pi*(t-row.Tp)/row.P; E=gf.kepler(torch.tensor(M),torch.tensor(float(row.e))).numpy()
            nu=2*np.arctan2(np.sqrt(1+row.e)*np.sin(E/2), np.sqrt(1-row.e)*np.cos(E/2))
            best=np.inf
            for om in [row.omega, row.omega+180]:   # omega ambiguity mod 180 for astrometry
                if not np.isfinite(om): continue
                shape=np.cos(nu+np.radians(om))+row.e*np.cos(np.radians(om)); mod=Kp*shape
                g=np.average(v-mod,weights=w); c=float(np.sum(((v-mod-g)/s)**2)); best=min(best,c)
            d["rv_chi2_pred"]=best
            d["pred_rv_ptp_at_epochs"]=float(np.ptp(Kp*np.cos(nu)))
    rows.append(d); print(sid, round(d.get("M2_p16",np.nan),2), round(d.get("M2_p50",np.nan),2), round(d.get("M2_p84",np.nan),2), flush=True)
pd.DataFrame(rows).to_csv("out/posterior16_rv.csv", index=False)
