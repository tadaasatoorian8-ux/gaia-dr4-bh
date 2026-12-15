
import sys, sqlite3, subprocess, json, numpy as np, pandas as pd, torch
sys.path.insert(0, "code"); import vetting as vt, gpu_fit as gf
torch.set_num_threads(2)
SNAP="state_snapshot_20261213_174559.sqlite"
ids=[int(x) for x in json.load(open("out/pending_ids.json"))]
k,K=int(sys.argv[1]),int(sys.argv[2]); ids=ids[k::K]
db=sqlite3.connect(f"file:{SNAP}?mode=ro",uri=True); R=pd.read_sql_query("select * from results",db); db.close()
T=pd.read_csv("targets_pending16.csv"); C=vt.load_cal("code/crowd_calibration.csv")
out=[]
for sid in ids:
    res=dict(source_id=sid)
    try:
        D=R[R.source_id==sid].merge(T,on="source_id",how="left")
        S=vt.stage1(D.copy(),C); S["pre_ok"]=~S[vt.PRE].fillna(False).any(axis=1); row=S.iloc[0]
        res.update({c:(None if pd.isna(row[c]) else float(row[c])) for c in ["phot_g_mean_mag","M1","M2_dark","P","e","a0","a0_signif","dBIC_vs_single","dBIC_vs_accel","AMRF","A_triple","n_rv","K_pred","K_obs","K_obs_err","K_ratio","t_span","n_fov","P_alt1","dchi2_alt1","ruwe"]})
        res["evolved"]=bool(row.evolved); res["pre_ok"]=bool(row.pre_ok); res["pre_vetoes"]=[c for c in vt.PRE if bool(row[c])]; res["is_unclosed"]=bool(row.is_unclosed)
        fs=subprocess.run(f"grep -lF ',{sid},' ../data_cdn/epoch/*.csv",shell=True,capture_output=True,text=True).stdout.split()
        A=[];Rv=[]
        for f in fs:
            df=pd.read_csv(f); df=df[df.source_id==sid]
            if len(df): (A if "astro_" in f else Rv).append(df)
        A=pd.concat(A); Rv=pd.concat(Rv) if Rv else None
        A.to_csv(f"out/astro_{sid}.csv",index=False)
        if Rv is not None: Rv.to_csv(f"out/rv_{sid}.csv",index=False)
        res["n_astro_rows"]=len(A); res["n_rv_rows"]=0 if Rv is None else len(Rv)
        V=vt.vet(D.copy(),{sid:A},{} if Rv is None else {sid:Rv},C,"cpu",bootstrap_on=False); v=V.iloc[0]
        for c in ["a0_signif_post","post_ess","AMRF_p05","M2_p05","v_signif","v_triple","v_rv","v_ess","posterior_done","survivor","post_error"]:
            if c in v and not (isinstance(v[c],float) and np.isnan(v[c])): res["stg2_"+c]=bool(v[c]) if isinstance(v[c],(bool,np.bool_)) else (float(v[c]) if not isinstance(v[c],str) else v[c])
        a=gf.prewhiten(gf.bin_astro(A)); r=gf.clean_rv(Rv)
        po=gf.posterior(a,r,(row.P,row.e,row.Tp),unclosed=bool(row.is_unclosed),plx_bias=float(row.tentative_parallax_bias if np.isfinite(row.tentative_parallax_bias) else 0),M1=row.M1,seed=sid%2**31,ess_min=200)
        res["M2_p16_50_84"]=[po[f"M2_p{q}"] for q in (16,50,84)]; res["P_p16_50_84"]=[po[f"P_p{q}"] for q in (16,50,84)]; res["e_p16_50_84"]=[po[f"e_p{q}"] for q in (16,50,84)]
        res["a0_p16_50_84"]=[po[f"a0_p{q}"] for q in (16,50,84)]; res["post_a0_signif"]=po["a0_p50"]/max((po["a0_p84"]-po["a0_p16"])/2,1e-9); res["post_ess"]=po["ess"]
        if r is not None and len(r["t"])>0:
            vv=np.asarray(r["v"]); s=np.asarray(r["sig"]); w=s**-2; vm=np.average(vv,weights=w)
            res["rv_n_clean"]=len(vv); res["rv_std"]=float(np.std(vv)); res["chi2_const"]=float(np.sum(((vv-vm)/s)**2)); res["rv_dof"]=len(vv)-1
            if np.isfinite(row.K_pred):
                t=np.asarray(r["t"]); M=2*np.pi*(t-row.Tp)/row.P; E=gf.kepler(torch.tensor(M),torch.tensor(float(row.e))).numpy()
                nu=2*np.arctan2(np.sqrt(1+row.e)*np.sin(E/2),np.sqrt(1-row.e)*np.cos(E/2)); best=[]
                for om in [row.omega,row.omega+180]:
                    if np.isfinite(om):
                        mod=row.K_pred*(np.cos(nu+np.radians(om))+row.e*np.cos(np.radians(om))); g=np.average(vv-mod,weights=w); best.append(float(np.sum(((vv-mod-g)/s)**2)))
                res["chi2_pred_orbit"]=min(best) if best else None
                shape=np.cos(nu+np.radians(row.omega))+row.e*np.cos(np.radians(row.omega)); X=np.c_[np.ones_like(shape),shape]; W=np.diag(w); b=np.linalg.solve(X.T@W@X,X.T@W@vv); res["free_K"]=float(b[1]); res["chi2_freeK"]=float(np.sum((vv-X@b)**2*w))
        bf,pc=vt.bootstrap(a,r,row.P,bool(row.is_unclosed),100,"cpu",torch.float64,np.random.default_rng(3)); res["boot_frac"]=bf; res["boot_P16_50_84"]=[float(x) for x in pc]
    except Exception as ex:
        res["error"]=repr(ex)[:200]
    out.append(res); json.dump(out,open(f"out/batch_{k}.json","w"),default=str)
    print(sid,res.get("M2_p16_50_84"),res.get("post_a0_signif"),res.get("boot_frac"),res.get("error"),flush=True)
