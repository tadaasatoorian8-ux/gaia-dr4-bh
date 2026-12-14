"""Stage 3 on the GPU: vetting.bootstrap (n_boot=1000, P/3-3P grid, rng default_rng(3) drawn sequentially in id order as vetting.vet does)
plus the tightened-rule full-range bootstrap (400 resamples, 10-4000 d grid, frac within +-5% of P). Reads final_out/state_final DB copy (read-only)."""
import sys, os, time, json, sqlite3, numpy as np, pandas as pd, torch
sys.path.insert(0, r"C:\gaia-dr4-bh"); import vetting as vt, gpu_fit as gf
from run_hunt import load_epochs
ids=[int(x) for x in open(sys.argv[1]).read().split()]; out=sys.argv[2]
db=sqlite3.connect("file:C:/gaia-dr4-bh/final_out/state_final_20261214.sqlite?mode=ro",uri=True)
R=pd.read_sql_query("select source_id,P,e,Tp,t_span from results where source_id in (%s)"%",".join(map(str,ids)),db).set_index("source_id"); db.close()
t0=time.time(); AST,RV=load_epochs(r"C:\gaia-dr4-bh\data",ids=ids); print("loaded",len(AST),"in",round(time.time()-t0),"s",flush=True)
done=set()
if os.path.exists(out): done=set(pd.read_csv(out,dtype={"source_id":str}).source_id.astype("int64"))
rng=np.random.default_rng(3); dev="cuda"; dt=torch.float32
for sid in ids:
    if sid in done or sid not in AST: continue
    row=R.loc[sid]; unc=bool(row.P>row.t_span); a=gf.prewhiten(gf.bin_astro(AST[sid])); r=gf.clean_rv(RV.get(sid)); t=time.time()
    bf,pc=vt.bootstrap(a,r,float(row.P),unc,1000,dev,dt,rng)
    N=len(a["t"]); rg=np.random.default_rng(3); mult=np.stack([np.bincount(rg.integers(0,N,N),minlength=N) for _ in range(400)])
    grid,nP=gf.make_grid(10,4000,600); Pb=[]
    for c0 in range(0,400,50):
        mc=mult[c0:c0+50]; Ap,Rp=gf.pack([a]*len(mc),[None]*len(mc),dev,dt)
        m=torch.zeros_like(Ap["W"]); m[:,:N]=torch.tensor(mc,dtype=dt,device=dev)
        Pb.append(gf.scan(Ap,Rp,grid,nP,chunk_rows=4,mult=m,use_rv=False)["best_theta"][:,0])
    Pb=np.concatenate(Pb); ff=float(np.mean(np.abs(Pb/row.P-1)<=0.05))
    rec=dict(source_id=str(sid),P=row.P,boot1000_frac=bf,boot1000_P16=pc[0],boot1000_P50=pc[1],boot1000_P84=pc[2],full400_frac=ff,full400_P16=np.percentile(Pb,16),full400_P50=np.percentile(Pb,50),full400_P84=np.percentile(Pb,84),sec=round(time.time()-t,1))
    pd.DataFrame([rec]).to_csv(out,mode="a",header=not os.path.exists(out),index=False); print(rec,flush=True)
print("done")
