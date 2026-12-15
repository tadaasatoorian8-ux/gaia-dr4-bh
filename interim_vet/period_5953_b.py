import sys, sqlite3, numpy as np, pandas as pd, torch, json
sys.path.insert(0,"code"); import vetting as vt, gpu_fit as gf
torch.set_num_threads(6)
sid=5953500012917549824
A=pd.read_csv("out/astro_5953.csv"); a=gf.prewhiten(gf.bin_astro(A)); N=len(a["t"]); t=a["t"]
db=sqlite3.connect("file:row_5953500012917549824.sqlite?mode=ro",uri=True); R=pd.read_sql_query("select * from results",db).iloc[0]; db.close()
T=pd.read_csv("target_5953500012917549824.csv").iloc[0]
print("N",N,"span",t.max()-t.min())
db=sqlite3.connect('file:row_5953500012917549824.sqlite?mode=ro',uri=True); R=pd.read_sql_query('select * from results',db).iloc[0]; db.close()
n=N; rng=np.random.default_rng(11); nb=600
mult=np.stack([np.bincount(rng.integers(0,n,n),minlength=n) for _ in range(nb)])
grid,nP=gf.make_grid(10,4000,600); Pb=[]
for c0_ in range(0,nb,20):
    mc=mult[c0_:c0_+20]; Ap,Rp=gf.pack([a]*len(mc),[None]*len(mc),"cpu",torch.float64)
    m=torch.zeros_like(Ap["W"]); m[:,:n]=torch.tensor(mc,dtype=torch.float64)
    Pb.append(gf.scan(Ap,Rp,grid,nP,chunk_rows=4,mult=m,use_rv=False)["best_theta"][:,0])
Pb=np.concatenate(Pb); np.savetxt("out/bootstrap_5953_b.csv",Pb)
# reference period: grid-best period & fit-row period
for name,P0 in (("fit_row",R.P),("posterior_med",0)):
    print("bootstrap frac within 5% of",name,P0,float(np.mean(np.abs(Pb/P0-1)<=0.05)))
print("bootstrap pct16/50/84",np.percentile(Pb,[16,50,84]))
h,b=np.histogram(np.log10(Pb),bins=30); top=np.argsort(h)[::-1][:6]
print("top bins",[(round(10**((b[i]+b[i+1])/2),1),int(h[i])) for i in top])
