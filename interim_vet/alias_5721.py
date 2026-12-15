
import sys, sqlite3, json, numpy as np, pandas as pd, torch
sys.path.insert(0,"code"); import vetting as vt, gpu_fit as gf
torch.set_num_threads(4)
sid=5721956474857982080
A=pd.read_csv("out/astro_5721.csv"); a=gf.prewhiten(gf.bin_astro(A)); N=len(a["t"]); t=np.asarray(a["t"])
db=sqlite3.connect("file:row_5721956474857982080.sqlite?mode=ro",uri=True); R=pd.read_sql_query("select * from results",db).iloc[0]; db.close()
print("N",N,"span",round(t.max()-t.min(),1),"fit P",round(R.P,3),"e",round(R.e,3),"a0",round(R.a0,4),"chi2",round(R.chi2_astro,2),"s2",round(R.s2_astro,3))
lad=gf.accel_chi2(a); print("ladder",{k:round(v,1) for k,v in lad.items()})
th_best=(R.P,R.e,R.Tp)
o=gf.chi2_batch(a,None,[th_best],False); p=o["pa"][0]
def orbit_signal(th):
    o=gf.chi2_batch(a,None,[th],False); p=o["pa"][0]
    P,e,Tp=th; M=2*np.pi*(a["t"]-Tp)/P; E=gf.kepler(torch.tensor(M),torch.tensor(e)).numpy()
    X=np.cos(E)-e; Y=np.sqrt(1-e*e)*np.sin(E)
    return np.c_[X*a["s"],Y*a["s"],X*a["c"],Y*a["c"]]@p[5:9]
sig=orbit_signal(th_best)
print("orbit AL signal rms %.3f mas, peak-to-peak %.3f; residual rms of data %.3f; median sig %.3f"%(sig.std(),np.ptp(sig),a["w"].std(),np.median(a["sig"])))
# window functions
f=np.linspace(1/4000,1/5,40000)
E=np.exp(2j*np.pi*np.outer(f,t))
W=np.abs(E.mean(1))**2
s=np.asarray(a["s"]); c=np.asarray(a["c"])
Ws=np.abs((s*E).mean(1))**2+np.abs((c*E).mean(1))**2
def peaks(Y,thr=0.0,k=12):
    idx=[i for i in range(1,len(f)-1) if Y[i]>Y[i-1] and Y[i]>=Y[i+1] and Y[i]>thr]
    idx=sorted(idx,key=lambda i:-Y[i])[:k]; return [(round(1/f[i],2),round(float(Y[i]),3)) for i in idx]
print("sampling window peaks:",peaks(W,0.03))
print("scan-direction window peaks:",peaks(Ws,0.0))
np.savetxt("out/window_5721.csv",np.c_[1/f,W,Ws],delimiter=",",header="P,W,Ws",comments="")
for P0 in (44.24,):
    i=np.argmin(abs(1/f-P0)); print(f"window power at {P0} d: sampling {W[i]:.4f}, scan {Ws[i]:.4f}; median scan-window power {np.median(Ws):.4f}")
# periodogram helper
Pg=np.exp(np.linspace(np.log(8),np.log(2000),1600)); eg=np.array([0,0.15,0.3,0.45,0.6,0.75,0.9]); ph=np.linspace(0,1,16,endpoint=False)
def periodogram(y, base=None):
    b=dict(a); w=y.copy()
    if base is not None: w=w-base
    b["w"]=w; best=np.full(len(Pg),np.inf)
    for e in eg:
        th=np.array([(P,e,q*P) for P in Pg for q in ph]); ch=gf.chi2_batch(b,None,th,False)["chi"].reshape(len(Pg),len(ph)).min(1); best=np.minimum(best,ch)
    return best
def top(best,k=5):
    mins=[i for i in range(1,len(Pg)-1) if best[i]<=best[i-1] and best[i]<=best[i+1]]
    mins=sorted(mins,key=lambda i:best[i]); shown=[]
    for i in mins:
        if any(abs(np.log(Pg[i]/q))<0.03 for q in shown): continue
        shown.append(Pg[i])
        if len(shown)>=k: break
    return [(round(q,2),round(float(best[np.argmin(abs(Pg-q))]),1)) for q in shown]
real=periodogram(a["w"]); print("real data periodogram minima:",top(real,6))
chi_real_best=real.min()
# scan angle psi from s,c
psi=np.arctan2(s,c)
rng=np.random.default_rng(5)
def orbit_stats(y):
    b=dict(a); b["w"]=y
    best=periodogram(y); Pbest=Pg[np.argmin(best)]
    # refined fit at best and chi2 improvement over 5p, and orbit a0 at best
    th,ch=gf.refine(b,None,[Pbest,0.3,0.0],False)
    d=gf.derive(b,None,th,False)
    # chi2 at 44.24 specifically
    c44=min(gf.chi2_batch(b,None,[(44.24,e,q*44.24) for e in eg for q in ph],False)["chi"])
    return Pbest, ch, d["a0"], d["a0_signif"], c44
res=[]
nsim=60
tests={}
# noise only
tests["noise_only"]=lambda: rng.normal(0,a["sig"])
# scan-angle offsets: AL offset = A*sin(psi)+B*cos(psi) constant; plus harmonics of scan angle
for amp in (0.05,0.1,0.2,0.5):
    tests[f"scan_offset_{amp}"]=lambda amp=amp: amp*np.sin(psi+0.7)+rng.normal(0,a["sig"])
    tests[f"scan_harm2_{amp}"]=lambda amp=amp: amp*np.sin(2*psi+0.3)+rng.normal(0,a["sig"])
# periodic systematic at Gaia precession 63 d and 1 yr in AL, amplitude 0.05-0.2 mas
for Psys in (62.97,365.25,45.6,31.4):
    for amp in (0.1,0.3):
        tests[f"periodic_{Psys}_{amp}"]=lambda Psys=Psys,amp=amp: amp*np.sin(2*np.pi*t/Psys+1.0)+rng.normal(0,a["sig"])
summary={}
for name,gen in tests.items():
    hits44=0; strong=0; Ps=[]; a0s=[]; dchi=[]
    for k in range(nsim):
        y=gen(); Pbest,ch,a0,a0s_,c44=orbit_stats(y)
        Ps.append(Pbest); a0s.append(a0)
        if 42<=Pbest<=47: hits44+=1
        # "strong" spurious: best period in 42-47 and improvement comparable to real (real chi2 78.9 vs 5p)
        if 42<=Pbest<=47 and a0>0.2: strong+=1
    summary[name]=dict(frac_best_42_47=hits44/nsim, frac_42_47_and_a0_gt_0p2=strong/nsim, median_best_P=float(np.median(Ps)), median_a0=float(np.median(a0s)), max_a0=float(np.max(a0s)))
    print(name, summary[name], flush=True)
json.dump(summary,open("out/alias_5721_sims.json","w"),indent=1)
