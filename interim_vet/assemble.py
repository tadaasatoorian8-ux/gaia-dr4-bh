
import glob, json, numpy as np, pandas as pd
V = pd.read_pickle("out/vetted_stage2.pkl"); P = pd.read_csv("out/posterior16_rv.csv")
B = pd.concat([pd.read_csv(f) for f in glob.glob("out/boot_*.csv")]) if glob.glob("out/boot_*.csv") else pd.DataFrame(columns=["source_id","boot_frac"])
X = V.merge(P[["source_id","M2_p16","M2_p50","M2_p84","rv_n_clean","rv_std","rv_med_err","rv_chi2_const","rv_dof","rv_chi2_pred","post_error"]].rename(columns={"M2_p50":"M2_p50_b","post_error":"post_error_b"}), on="source_id", how="left").merge(B, on="source_id", how="left", suffixes=("","_b"))
if "boot_frac_b" in X: X["boot_frac"]=X["boot_frac_b"]
PEAKS=[90.89,31.52,47.16,366.04,45.55,25.03,96.28,60.75,30.80,183.46,98.52,53.52,378.90,23.36,27.14,42.51,76.48,34.16]
def alias(P):
    f=[]
    if 23<=P<=24.5: f.append("23-24d")
    if 42<=P<=51.5: f.append("42-51d")
    if 95<=P<=103: f.append("~99d")
    if 52.5<=P<=55.2: f.append("53-55d(new)")
    pk=[p for p in PEAKS if abs(np.log(P/p))<0.015]
    if pk: f.append("peak"+"/".join(f"{p:g}" for p in pk))
    return ",".join(f) if f else "-"
X["alias_flag"]=X.P.map(alias)
def rvc(r):
    n=r.n_rv if np.isfinite(r.n_rv) else 0
    if n==0: return "no RV"
    kr=r.K_ratio; s=f"K_obs/K_pred={kr:.2f}" if np.isfinite(kr) else "K n/a"
    c=f" chi2/dof pred={r.rv_chi2_pred/max(r.rv_dof-1,1):.1f} const={r.rv_chi2_const/max(r.rv_dof,1):.1f}" if np.isfinite(r.get("rv_chi2_pred",np.nan)) else ""
    if n<8: return f"n<8 (unusable per repo); {s}{c}"
    if r.v_rv: return "INCONSISTENT; "+s+c
    return ("consistent; " if 0.6<=kr<=1.6 else "weak; ")+s+c
X["rv_check"]=X.apply(rvc,axis=1)
X["M2_str"]=X.apply(lambda r: f"{r.M2_p50_b:.2f} [{r.M2_p16:.2f}-{r.M2_p84:.2f}]" if np.isfinite(r.M2_p16) else "posterior failed",axis=1)
PHYS=["v_signif","v_triple","v_rv","v_ess"]
X["phys_vetoes"]=X.apply(lambda r: ",".join(v for v in PHYS if bool(r[v])) or "-",axis=1)
X.to_pickle("out/interim_table.pkl")
cols=["source_id","M1","evolved","M2_str","M2_p05","P","e","a0_signif","a0_signif_post","n_rv","alias_flag","rv_check","phys_vetoes","AMRF_p05","A_triple","post_ess","boot_frac","survivor","post_error"]
pd.set_option("display.width",400); pd.set_option("display.max_colwidth",90)
print(X[[c for c in cols if c in X]].sort_values("M2_p05").to_string(index=False, float_format=lambda x:f"{x:.3g}"))
