
import sys, sqlite3, subprocess, numpy as np, pandas as pd, torch
sys.path.insert(0, "code"); import vetting as vt, gpu_fit as gf, run_hunt
torch.set_num_threads(3)
sid=3326001199190154368
db=sqlite3.connect("file:state_snapshot_20261213_145118_row3326.sqlite?mode=ro", uri=True)
R=pd.read_sql_query("select * from results where source_id=3326001199190154368", db); db.close()
T=pd.read_csv("target_3326001199190154368.csv"); D=R.merge(T,on="source_id",how="left")
S=vt.stage1(D.copy(), vt.load_cal("code/crowd_calibration.csv")); S["pre_ok"]=~S[vt.PRE].fillna(False).any(axis=1)
show=["status","phot_g_mean_mag","parallax","M1","M1_src","evolved","stream","M2_dark","P","e","Tp","a0","a0_signif","dBIC_vs_single","dBIC_vs_accel","AMRF","A_triple","n_fov","n_rv","t_span","is_unclosed","pre_ok","K_pred","K_obs","K_obs_err","K_ratio","omega_diff180","P_alt1","dchi2_alt1","P_alt2","dchi2_alt2","alias_special_any","jitter_note","ra","dec","mass_flame","evolstage_flame","logg_gspphot","ag_gspphot","ruwe","plx_fit","plx_corr"]+vt.PRE
for c in show:
    if c in S: print(f"{c:>20s} = {S.iloc[0][c]}")
# epochs from box CDN
subprocess.run("ls ../data_cdn/epoch/*.csv | xargs -P 8 -n 4 grep -lF ',3326001199190154368,' > out/files_3326.txt", shell=True)
A=[];Rv=[]
for f in open("out/files_3326.txt").read().split():
    df=pd.read_csv(f); df=df[df.source_id==sid]
    (A if "astro_" in f else Rv).append(df)
A=pd.concat(A); A.to_csv("out/astro_3326.csv",index=False)
Rv=pd.concat(Rv) if Rv else None
if Rv is not None: Rv.to_csv("out/rv_3326.csv",index=False)
print("astro rows",len(A),"rv rows", 0 if Rv is None else len(Rv))
AST={sid:A}; RV={} if Rv is None else {sid:Rv}
V=vt.vet(D.copy(), AST, RV, vt.load_cal("code/crowd_calibration.csv"), "cpu", bootstrap_on=False)
V.to_pickle("out/vetted_3326.pkl")
for c in ["a0_p05","a0_p50","a0_p95","fM_p50","M2_p05","M2_p50","M2_p95","M2_min","a0_signif_post","post_ess","AMRF_p05","v_signif","v_triple","v_rv","v_ess","posterior_done","survivor","post_error","M2_nonfinite_frac","M2_gt1000_frac"]:
    if c in V: print(f"{c:>20s} = {V.iloc[0][c]}")
row=S.iloc[0]
a=gf.prewhiten(gf.bin_astro(A)); r=gf.clean_rv(None if Rv is None else Rv)
po=gf.posterior(a,r,(row.P,row.e,row.Tp),unclosed=bool(row.is_unclosed),plx_bias=float(row.tentative_parallax_bias if np.isfinite(row.tentative_parallax_bias) else 0),M1=row.M1,seed=sid%2**31,ess_min=200)
print("posterior16 M2 p16/50/84:", [round(po[f"M2_p{q}"],3) for q in (16,50,84)], "P", [round(po[f"P_p{q}"],2) for q in (16,50,84)], "e",[round(po[f"e_p{q}"],3) for q in (16,50,84)])
if r is not None:
    v=np.asarray(r["v"]); s=np.asarray(r["sig"]); w=s**-2; vm=np.average(v,weights=w)
    print("rv n_clean",len(v),"std",np.std(v),"med err",np.median(s),"chi2_const",np.sum(((v-vm)/s)**2),"dof",len(v)-1, "min/max", v.min(), v.max())
    t=np.asarray(r["t"]); M=2*np.pi*(t-row.Tp)/row.P; E=gf.kepler(torch.tensor(M),torch.tensor(float(row.e))).numpy()
    nu=2*np.arctan2(np.sqrt(1+row.e)*np.sin(E/2), np.sqrt(1-row.e)*np.cos(E/2)); Kp=row.K_pred; print("K_pred",Kp)
    best=[]
    for om in [row.omega, row.omega+180]:
        if not np.isfinite(om): continue
        shape=np.cos(nu+np.radians(om))+row.e*np.cos(np.radians(om)); mod=Kp*shape; g=np.average(v-mod,weights=w); best.append(np.sum(((v-mod-g)/s)**2))
    print("chi2 pred orbit:",best, "omega", row.omega, "omega_rv", row.omega_rv)
    # free-amplitude fit of the predicted shape: best K scale
    for om in [row.omega]:
        shape=np.cos(nu+np.radians(om))+row.e*np.cos(np.radians(om)); X=np.c_[np.ones_like(shape),shape]; W=np.diag(w)
        b=np.linalg.solve(X.T@W@X, X.T@W@v); res=v-X@b; print("free K fit: K =", b[1], "chi2", np.sum(res**2*w))
    pd.DataFrame(dict(t=t,v=v,sig=s)).to_csv("out/rvpts_3326.csv",index=False)
bf,pc=vt.bootstrap(a,r,row.P,bool(row.is_unclosed),300,"cpu",torch.float64,np.random.default_rng(3))
print("bootstrap n=300 boot_frac",bf,"P16/50/84",pc)
bf2,pc2=vt.bootstrap(a,r,row.P,bool(row.is_unclosed),100,"cpu",torch.float64,np.random.default_rng(3))
import sys; sys.stdout.flush()
print("bootstrap n=100 boot_frac",bf2)
