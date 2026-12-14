import sys, os, glob, json, sqlite3, subprocess, numpy as np, pandas as pd, torch
sys.path.insert(0,"code"); import vetting as vt, gpu_fit as gf
torch.set_num_threads(int(os.environ.get("NT","2")))
sid=int(sys.argv[1]); NB=int(os.environ.get("NB","400"))
ALIAS=[23.4,25.0,27.1,30.8,31.5,34.2,42.5,45.6,47.2,60.75,76.5,90.9,96.3,98.5,183.5,366,378.9]
def alias_hit(P):
    if 52.5-1<=P<=55+1: return "52.5-55"
    for a in ALIAS:
        tol = 0.02*a if a>90 else 1.0
        if abs(P-a)<=tol: return str(a)
    return None
# row: final DB > snapshot > row file
R=None
for f in ["final/state_final_20261214.sqlite","state_snapshot_20261214_032434.sqlite",f"row_{sid}.sqlite"]:
    if os.path.exists(f):
        db=sqlite3.connect(f"file:{f}?mode=ro",uri=True); x=pd.read_sql_query("select * from results where source_id=?",db,params=(sid,)); db.close()
        if len(x): R=x; src=f; break
T=None
for f in [f"target_{sid}.csv","final/targets.csv","targets_subset_20261214_032434.csv","targets_subset_20261213_113517.csv","targets_pending16.csv"]:
    if os.path.exists(f):
        t=pd.read_csv(f,dtype={"source_id":"int64"}); t=t[t.source_id==sid]
        if len(t): T=t; break
D=R.merge(T,on="source_id",how="left")
C=vt.load_cal("code/crowd_calibration.csv")
S=vt.stage1(D.copy(),C); S["pre_ok"]=~S[vt.PRE].fillna(False).any(axis=1); row=S.iloc[0]
res=dict(source_id=str(sid),row_src=src,P=float(row.P),e=float(row.e),a0=float(row.a0),a0_signif_pt=float(row.a0_signif),M1=float(row.M1),M1_src=str(row.M1_src),
         G=float(row.phot_g_mean_mag),evolved=bool(row.evolved),pre_vetoes=[c for c in vt.PRE if bool(row[c])],n_fov=int(row.n_fov),n_rv=float(row.n_rv) if pd.notna(row.n_rv) else 0,
         t_span=float(row.t_span),is_unclosed=bool(row.is_unclosed),M2_dark_pt=float(row.M2_dark),ruwe=float(row.ruwe) if "ruwe" in row and pd.notna(row.ruwe) else None,
         plx=float(row.plx_corr),alias=alias_hit(float(row.P)),suspicious_42_51=bool(42<=row.P<=51))
# epochs
fa=f"out/astro_{sid}.csv"; fr=f"out/rv_{sid}.csv"
if not os.path.exists(fa):
    fs=subprocess.run(f"ls ../data_cdn/epoch/*.csv | xargs -P 4 -n 8 grep -lF ',{sid},'",shell=True,capture_output=True,text=True).stdout.split()
    A=[];Rv=[]
    for f in fs:
        df=pd.read_csv(f); df=df[df.source_id==sid]
        if len(df): (A if "astro_" in os.path.basename(f) else Rv).append(df)
    pd.concat(A).to_csv(fa,index=False)
    if Rv: pd.concat(Rv).to_csv(fr,index=False)
A=pd.read_csv(fa); Rv=pd.read_csv(fr) if os.path.exists(fr) else None
a=gf.prewhiten(gf.bin_astro(A)); r=gf.clean_rv(Rv); t=a["t"]; N=len(t)
pb=float(row.tentative_parallax_bias) if np.isfinite(row.tentative_parallax_bias) else 0.0
po=gf.posterior(a,r,(row.P,row.e,row.Tp),unclosed=bool(row.is_unclosed),plx_bias=pb,M1=row.M1,seed=sid%2**31,ess_min=200)
q=lambda k:[round(float(po[f"{k}_p{x}"]),3) for x in (16,50,84)]
res.update(M2=q("M2"),Ppost=q("P"),epost=q("e"),a0post=q("a0"),a0_signif_post=round(float(po["a0_p50"]/max((po["a0_p84"]-po["a0_p16"])/2,1e-9)),2),ess=float(po["ess"]))
# full-range periodogram, competing minima (astrometry only)
Pg=np.exp(np.linspace(np.log(10),np.log(4000),3000)); eg=np.arange(0,1.0,0.1); ph=np.linspace(0,1,24,endpoint=False)
best=np.full(len(Pg),np.inf); be=np.zeros(len(Pg))
for e in eg:
    th=np.array([(P,e,p*P) for P in Pg for p in ph]); ch=gf.chi2_batch(a,None,th,False)["chi"].reshape(len(Pg),len(ph)).min(1)
    m=ch<best; best[m]=ch[m]; be[m]=e
mins=sorted([i for i in range(1,len(Pg)-1) if best[i]<=best[i-1] and best[i]<=best[i+1]],key=lambda i:best[i])
comp=[]; shown=[]
for i in mins:
    if any(abs(np.log(Pg[i]/p))<0.03 for p in shown): continue
    shown.append(Pg[i]); comp.append(dict(P=round(float(Pg[i]),2),chi2=round(float(best[i]),2),e=float(be[i])))
    if len(shown)>=8: break
# chi2 at the fit period from the same grid
i0=int(np.argmin(np.abs(np.log(Pg/row.P)))); lo,hi=max(0,i0-3),min(len(Pg),i0+4); c_fit=float(best[lo:hi].min())
bad_comp=[]
for c in comp:
    c["dchi2_vs_fit"]=round(c["chi2"]-c_fit,2)
    if c["dchi2_vs_fit"]<10 and abs(np.log(c["P"]/row.P))>0.05:
        try:
            phs=np.linspace(0,1,48,endpoint=False); ths=[(c["P"],c["e"],p*c["P"]) for p in phs]
            j=int(np.argmin(gf.chi2_batch(a,None,ths,False)["chi"])); th,chv=gf.refine(a,None,[c["P"],c["e"],ths[j][2]],False)
            pc=gf.posterior(a,None,th,unclosed=bool(th[0]>t.max()-t.min()),plx_bias=pb,M1=row.M1,seed=sid%2**31,ess_min=200)
            c["M2_p16_50_84"]=[round(float(pc[f"M2_p{x}"]),3) for x in (16,50,84)]; c["refined_P"]=float(th[0]); c["refined_chi2"]=float(chv)
            if c["M2_p16_50_84"][0]<2: bad_comp.append(c["P"])
        except Exception as ex: c["err"]=repr(ex)[:100]; bad_comp.append(c["P"])
res["competing"]=comp; res["bad_competing"]=bad_comp
# bootstrap over the full 10-4000 d range: GPU result (stage3_gpu.py full400, identical algorithm, verified equal on 14 stars) when S3CSV is set
S3=os.environ.get("S3CSV")
if S3:
    s3=pd.read_csv(S3,dtype={"source_id":str}); s3=s3[s3.source_id==str(sid)].iloc[0]
    res["boot_n"]=400; res["boot_src"]="gpu"; res["boot_frac"]=round(float(s3.full400_frac),4); res["boot_P16_50_84"]=[round(float(s3.full400_P16),2),round(float(s3.full400_P50),2),round(float(s3.full400_P84),2)]
    res["boot1000_frac"]=float(s3.boot1000_frac)
else:
    rng=np.random.default_rng(3); mult=np.stack([np.bincount(rng.integers(0,N,N),minlength=N) for _ in range(NB)])
    grid,nP=gf.make_grid(10,4000,600); Pb=[]
    for c0 in range(0,NB,20):
        mc=mult[c0:c0+20]; Ap,Rp=gf.pack([a]*len(mc),[None]*len(mc),"cpu",torch.float64)
        m=torch.zeros_like(Ap["W"]); m[:,:N]=torch.tensor(mc,dtype=torch.float64)
        Pb.append(gf.scan(Ap,Rp,grid,nP,chunk_rows=4,mult=m,use_rv=False)["best_theta"][:,0])
    Pb=np.concatenate(Pb); np.savetxt(f"out/revet_boot_{sid}.csv",Pb)
    res["boot_n"]=NB; res["boot_frac"]=round(float(np.mean(np.abs(Pb/row.P-1)<=0.05)),4); res["boot_P16_50_84"]=[round(float(x),2) for x in np.percentile(Pb,[16,50,84])]
# RV check
rvok=None
if r is not None and len(r["t"])>=3:
    vv=np.asarray(r["v"]); s=np.asarray(r["sig"]); w=s**-2; vm=np.average(vv,weights=w); tt=np.asarray(r["t"])
    chi_c=float(np.sum(((vv-vm)/s)**2)); Kp=float(row.K_pred)
    M=2*np.pi*(tt-row.Tp)/row.P; E=gf.kepler(torch.tensor(M),torch.tensor(float(row.e))).numpy(); nu=2*np.arctan2(np.sqrt(1+row.e)*np.sin(E/2),np.sqrt(1-row.e)*np.cos(E/2))
    out=[]
    for om in [row.omega,row.omega+180]:
        if not np.isfinite(om): continue
        shape=np.cos(nu+np.radians(om))+row.e*np.cos(np.radians(om)); mod=Kp*shape; g=np.average(vv-mod,weights=w); cp=float(np.sum(((vv-mod-g)/s)**2))
        X=np.c_[np.ones_like(shape),shape]; Wm=np.diag(w); b=np.linalg.solve(X.T@Wm@X,X.T@Wm@vv); cf=float(np.sum((vv-X@b)**2*w))
        out.append(dict(omega=float(om),chi2_pred=cp,K_free=float(b[1]),chi2_free=cf))
    o=min(out,key=lambda d:d["chi2_pred"]); Kr=o["K_free"]/Kp if Kp else np.nan
    rvok=bool(0.6<=Kr<=2.0 and chi_c-o["chi2_pred"]>=25)
    res["rv"]=dict(n=int(len(vv)),std=round(float(np.std(vv)),2),med_err=round(float(np.median(s)),2),K_pred=round(Kp,2),K_free=round(o["K_free"],2),K_ratio=round(float(Kr),3),
                   chi2_const=round(chi_c,1),chi2_pred=round(o["chi2_pred"],1),dchi2=round(chi_c-o["chi2_pred"],1),chi2_free=round(o["chi2_free"],1),dof=int(len(vv)-1),pass_=rvok)
fails=[]
if res["a0_signif_post"]<5: fails.append(f"posterior a0 signif {res['a0_signif_post']}<5")
if res["M2"][0]<2: fails.append(f"M2 p16 {res['M2'][0]}<2")
if res["boot_frac"]<0.8: fails.append(f"bootstrap {res['boot_frac']*100:.1f}%<80%")
if bad_comp: fails.append(f"competing period(s) {bad_comp} with dchi2<10 give M2 p16<2")
if rvok is False: fails.append("RV test failed")
if res["ess"]<200: fails.append(f"ESS {res['ess']:.0f}<200")
res["fails"]=fails; res["verdict"]="SURVIVES" if not fails else "KILLED"
json.dump(res,open(os.environ.get("OUTDIR","out")+f"/revet_{sid}.json","w"),default=str,indent=1)
print(json.dumps(res,default=str))
