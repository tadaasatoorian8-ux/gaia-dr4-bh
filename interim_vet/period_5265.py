
import sys, sqlite3, numpy as np, pandas as pd, torch, json
sys.path.insert(0,"code"); import vetting as vt, gpu_fit as gf
torch.set_num_threads(4)
sid=5265756559188781312
A=pd.read_csv("out/astro_5265.csv")
a=gf.prewhiten(gf.bin_astro(A)); N=len(a["t"])
db=sqlite3.connect("file:row_5265756559188781312.sqlite?mode=ro",uri=True); R=pd.read_sql_query("select * from results",db).iloc[0]; db.close()
T=pd.read_csv("target_5265756559188781312.csv").iloc[0]
s2=max(1.0,R.s2_astro)
lad=gf.accel_chi2(a); print("N",N,"span",a["t"].max()-a["t"].min(),"ladder",{k:round(v,2) for k,v in lad.items()}, "s2",s2)
t=a["t"]; print("time span days", t.max()-t.min(), "n epochs", N)
# (1) dense periodogram: for each P, min chi2 over e grid and phase grid
Pg=np.exp(np.linspace(np.log(10),np.log(4000),3000))
eg=np.array([0,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9]); ph=np.linspace(0,1,24,endpoint=False)
best=np.full(len(Pg),np.inf); be=np.zeros(len(Pg))
for e in eg:
    th=np.array([(P,e,p*P) for P in Pg for p in ph])
    ch=gf.chi2_batch(a,None,th,False)["chi"].reshape(len(Pg),len(ph)).min(1)
    m=ch<best; best[m]=ch[m]; be[m]=e
np.savetxt("out/periodogram_5265.csv",np.c_[Pg,best,be],delimiter=",",header="P,chi2,e",comments="")
# local minima
mins=[i for i in range(1,len(Pg)-1) if best[i]<=best[i-1] and best[i]<=best[i+1]]
mins=sorted(mins,key=lambda i:best[i])
print("deepest periodogram minima (P, chi2, e):")
shown=[]
for i in mins:
    if any(abs(np.log(Pg[i]/p))<0.03 for p in shown): continue
    shown.append(Pg[i]); print(f"  {Pg[i]:8.2f}  {best[i]:8.2f}  e={be[i]:.1f}")
    if len(shown)>=12: break
# (2) refined fits around the three periods
res={}
for name,P0,e0 in [("86.75",R.P,R.e),("916",916.05,0.3),("49.3",49.30,0.3)]:
    # start from best phase on grid
    phs=np.linspace(0,1,48,endpoint=False); ths=[(P0,e0,p*P0) for p in phs]
    j=int(np.argmin(gf.chi2_batch(a,None,ths,False)["chi"]))
    th,ch=gf.refine(a,None,[P0,e0,ths[j][2]],False)
    # also try a few e starts
    for ee in (0.0,0.3,0.6,0.85):
        for p in phs[::4]:
            th2,ch2=gf.refine(a,None,[P0,ee,p*P0],False)
            if ch2<ch-1e-6 and abs(np.log(th2[0]/P0))<0.25: th,ch=th2,ch2
    d=gf.derive(a,None,th,False)
    res[name]=dict(theta=th,chi2=ch,derive=d)
    print(name,"refined theta",[round(x,3) for x in th],"chi2",round(ch,2),"a0",round(d["a0"],4),"a0sig_lin",round(d["a0_signif"],2),"inc",round(d["inc"],1))
json.dump({k:{"theta":v["theta"],"chi2":v["chi2"]} for k,v in res.items()},open("out/fits_5265.json","w"))
# BIC
lnN=np.log(N)
print("BIC comparison (s2 = %.3f):"%s2)
for k,v in res.items():
    bic=v["chi2"]/s2+12*lnN; print(f"  {k}: chi2 {v['chi2']:.2f} BIC {bic:.2f}")
for k,npar in (("chi2_5p",5),("chi2_7p",7),("chi2_9p",9)):
    print(f"  {k}: chi2 {lad[k]:.2f} BIC {lad[k]/s2+npar*lnN:.2f}")
# posteriors
M1=T.mass_flame; bias=T.tentative_parallax_bias
for name in res:
    th=res[name]["theta"]; unc = th[0] > (t.max()-t.min())
    outs=[]
    for seed in (sid%2**31, 7):
        po=gf.posterior(a,None,th,unclosed=bool(unc),plx_bias=float(bias),M1=M1,seed=seed,ess_min=200)
        outs.append(po)
    po=outs[0]
    print(f"POST {name}: unclosed={unc} P {[round(po[f'P_p{q}'],1) for q in (16,50,84)]} e {[round(po[f'e_p{q}'],3) for q in (16,50,84)]} a0 {[round(po[f'a0_p{q}'],3) for q in (16,50,84)]} a0sig {po['a0_p50']/max((po['a0_p84']-po['a0_p16'])/2,1e-9):.2f} M2 {[round(po[f'M2_p{q}'],2) for q in (16,50,84)]} p05 {po['M2_p05']:.2f} ess {po['ess']:.0f} ess2 {outs[1]['ess']:.0f} M2 seed2 {[round(outs[1][f'M2_p{q}'],2) for q in (16,50,84)]}")
# (4) bootstrap 400 resamples, classify best period
n=len(a["t"]); rng=np.random.default_rng(3); nb=400
mult=np.stack([np.bincount(rng.integers(0,n,n),minlength=n) for _ in range(nb)])
grid,nP=gf.make_grid(5,4000,600)
Pb=[]
for c0 in range(0,nb,20):
    mc=mult[c0:c0+20]; Ap,Rp=gf.pack([a]*len(mc),[None]*len(mc),"cpu",torch.float64)
    m=torch.zeros_like(Ap["W"]); m[:,:n]=torch.tensor(mc,dtype=torch.float64)
    Pb.append(gf.scan(Ap,Rp,grid,nP,chunk_rows=4,mult=m,use_rv=False)["best_theta"][:,0]); del Ap,Rp,m
Pb=np.concatenate(Pb); np.savetxt("out/bootstrap_5265.csv",Pb,header="P_best")
def frac(lo,hi): return float(np.mean((Pb>=lo)&(Pb<hi)))
print("bootstrap n",nb,"median",np.median(Pb))
for lo,hi,lab in [(75,100,"~87 d"),(700,1200,"~916 d"),(42,58,"~49 d"),(40,42,"40-42"),(150,200,"150-200")]:
    print(f"  {lab}: {frac(lo,hi):.3f}")
h,b=np.histogram(np.log10(Pb),bins=30); top=np.argsort(h)[::-1][:8]
print("  top bootstrap log-bins:",[(round(10**((b[i]+b[i+1])/2),1),int(h[i])) for i in top])
