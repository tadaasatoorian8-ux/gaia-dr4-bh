import sys, sqlite3, numpy as np, pandas as pd, torch, json
sys.path.insert(0,"code"); import vetting as vt, gpu_fit as gf
torch.set_num_threads(6)
sid=5930618424411645952
A=pd.read_csv("out/astro_5930.csv"); a=gf.prewhiten(gf.bin_astro(A)); N=len(a["t"]); t=a["t"]
db=sqlite3.connect("file:row_5930618424411645952.sqlite?mode=ro",uri=True); R=pd.read_sql_query("select * from results",db).iloc[0]; db.close()
T=pd.read_csv("target_5930618424411645952.csv").iloc[0]
print("N",N,"span",t.max()-t.min())
Pg=np.exp(np.linspace(np.log(10),np.log(4000),3000))
eg=np.array([0,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9]); ph=np.linspace(0,1,24,endpoint=False)
best=np.full(len(Pg),np.inf); be=np.zeros(len(Pg))
for e in eg:
    th=np.array([(P,e,p*P) for P in Pg for p in ph])
    ch=gf.chi2_batch(a,None,th,False)["chi"].reshape(len(Pg),len(ph)).min(1)
    m=ch<best; best[m]=ch[m]; be[m]=e
mins=sorted([i for i in range(1,len(Pg)-1) if best[i]<=best[i-1] and best[i]<=best[i+1]],key=lambda i:best[i])
shown=[]; comp=[]
print("deepest minima P chi2 e")
for i in mins:
    if any(abs(np.log(Pg[i]/p))<0.03 for p in shown): continue
    shown.append(Pg[i]); print(f"  {Pg[i]:8.2f} {best[i]:8.2f} e={be[i]:.1f}")
    comp.append(dict(P=round(float(Pg[i]),2),chi2=round(float(best[i]),2),e=float(be[i])))
    if len(shown)>=10: break
th0=(R.P,R.e,R.Tp)
c0=best.min(); print("grid min chi2",c0)
# posterior at each competing period within dchi2<10
import json
out=[]
for c in comp:
    d=c["chi2"]-comp[0]["chi2"]; c["dchi2"]=round(d,2)
    if d<10 and abs(np.log(c["P"]/R.P))>0.05:
        phs=np.linspace(0,1,48,endpoint=False); ths=[(c["P"],c["e"],p*c["P"]) for p in phs]
        j=int(np.argmin(gf.chi2_batch(a,None,ths,False)["chi"])); th,ch=gf.refine(a,None,[c["P"],c["e"],ths[j][2]],False)
        po=gf.posterior(a,None,th,unclosed=bool(th[0]>t.max()-t.min()),plx_bias=float(T.tentative_parallax_bias),M1=float(T.mass_flame),seed=sid%2**31,ess_min=200)
        c["post_M2_p16_50_84"]=[round(po[f"M2_p{q}"],3) for q in (16,50,84)]; c["refined_theta"]=[float(x) for x in th]; c["refined_chi2"]=float(ch)
        print("COMP",c)
json.dump(comp,open("out/competing_5930.json","w"))
n=N; rng=np.random.default_rng(3); nb=400
mult=np.stack([np.bincount(rng.integers(0,n,n),minlength=n) for _ in range(nb)])
grid,nP=gf.make_grid(10,4000,600); Pb=[]
for c0_ in range(0,nb,20):
    mc=mult[c0_:c0_+20]; Ap,Rp=gf.pack([a]*len(mc),[None]*len(mc),"cpu",torch.float64)
    m=torch.zeros_like(Ap["W"]); m[:,:n]=torch.tensor(mc,dtype=torch.float64)
    Pb.append(gf.scan(Ap,Rp,grid,nP,chunk_rows=4,mult=m,use_rv=False)["best_theta"][:,0])
Pb=np.concatenate(Pb); np.savetxt("out/bootstrap_5930.csv",Pb)
# reference period: grid-best period & fit-row period
for name,P0 in (("fit_row",R.P),("posterior_med",1577.3)):
    print("bootstrap frac within 5% of",name,P0,float(np.mean(np.abs(Pb/P0-1)<=0.05)))
print("bootstrap pct16/50/84",np.percentile(Pb,[16,50,84]))
h,b=np.histogram(np.log10(Pb),bins=30); top=np.argsort(h)[::-1][:6]
print("top bins",[(round(10**((b[i]+b[i+1])/2),1),int(h[i])) for i in top])
