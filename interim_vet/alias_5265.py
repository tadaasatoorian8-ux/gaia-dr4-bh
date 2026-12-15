
import sys, numpy as np, pandas as pd, torch
sys.path.insert(0,"code"); import gpu_fit as gf
torch.set_num_threads(4)
A=pd.read_csv("out/astro_5265.csv"); a=gf.prewhiten(gf.bin_astro(A))
t=np.asarray(a["t"]); span=t.max()-t.min()
print("columns", list(A.columns)[:30])
# distinct epochs
tu=np.unique(np.round(t,3)); print("rows",len(t),"distinct times",len(tu))
gaps=np.diff(np.sort(tu)); print("gap percentiles (d):",np.percentile(gaps,[10,25,50,75,90]).round(2))
# spectral window of the sampling: |sum exp(2pi i f t)|^2 / N^2 over frequency, and window incl. scan angle: use AL parallax/scan direction weights
f=np.linspace(1/4000,1/10,20000)
W=np.abs(np.exp(2j*np.pi*np.outer(f,t)).mean(1))**2
pk=[i for i in range(1,len(f)-1) if W[i]>W[i-1] and W[i]>=W[i+1] and W[i]>0.05]
pk=sorted(pk,key=lambda i:-W[i])[:15]
print("spectral window peaks (period d, power):",[(round(1/f[i],2),round(W[i],3)) for i in pk])
np.savetxt("out/window_5265.csv",np.c_[1/f,W],delimiter=",",header="P,W",comments="")
# scan-direction weighted window: AL signal of a constant offset ~ sin/cos(scan angle). Use columns s,c (sin/cos of scan angle)
s=np.asarray(a["s"]); c=np.asarray(a["c"])
Ws=np.abs((s*np.exp(2j*np.pi*np.outer(f,t))).mean(1))**2 + np.abs((c*np.exp(2j*np.pi*np.outer(f,t))).mean(1))**2
pks=[i for i in range(1,len(f)-1) if Ws[i]>Ws[i-1] and Ws[i]>=Ws[i+1]]
pks=sorted(pks,key=lambda i:-Ws[i])[:15]
print("scan-projected window peaks:",[(round(1/f[i],2),round(Ws[i],4)) for i in pks])
# alias test: is f_short = f_long + f_window ?
P1,P2=86.746,916.036
for lab,fa,fb in [("diff",abs(1/P1-1/P2),None),("sum",1/P1+1/P2,None)]:
    print(lab,"beat period",round(1/fa,2),"d")
for Pw in [63.0,62.97,365.25,182.6,95.8]:
    for sgn in (1,-1):
        fa=abs(1/P2+sgn/Pw); print(f"  916d {'+' if sgn>0 else '-'} 1/{Pw}: alias period {1/fa:.2f} d")
# Inject synthetic signals: fit a pure 916d circular orbit model? Instead: simulate noiseless AL signal of best 916 orbit, run periodogram, see peaks
fits=__import__("json").load(open("out/fits_5265.json"))
def signal(th):
    o=gf.chi2_batch(a,None,[th],False); p=o["pa"][0]
    P,e,Tp=th; M=2*np.pi*(a["t"]-Tp)/P; E=gf.kepler(torch.tensor(M),torch.tensor(e)).numpy()
    X=np.cos(E)-e; Y=np.sqrt(1-e*e)*np.sin(E)
    return np.c_[X*a["s"],Y*a["s"],X*a["c"],Y*a["c"]]@p[5:9], p
Pg=np.exp(np.linspace(np.log(10),np.log(4000),1500)); eg=np.array([0,0.15,0.3,0.45,0.6,0.75,0.9]); ph=np.linspace(0,1,20,endpoint=False)
def periodogram(y):
    b=dict(a); b["w"]=y; best=np.full(len(Pg),np.inf)
    for e in eg:
        th=np.array([(P,e,p*P) for P in Pg for p in ph]); ch=gf.chi2_batch(b,None,th,False)["chi"].reshape(len(Pg),len(ph)).min(1); best=np.minimum(best,ch)
    return best
rng=np.random.default_rng(1)
for name in ("916","86.75"):
    sig,_=signal(fits[name]["theta"])
    best=periodogram(sig)   # noiseless model sampled at the real times
    mins=[i for i in range(1,len(Pg)-1) if best[i]<=best[i-1] and best[i]<=best[i+1]]
    mins=sorted(mins,key=lambda i:best[i]); shown=[]
    for i in mins:
        if any(abs(np.log(Pg[i]/p))<0.03 for p in shown): continue
        shown.append(Pg[i])
        if len(shown)>=6: break
    print(f"noiseless {name}-d orbit injected -> periodogram minima:",[(round(p,1),round(best[np.argmin(abs(Pg-p))],1)) for p in shown])
    # plus realistic noise, 50 realizations: which minimum wins
    wins={"87":0,"916":0,"other":0}
    for k in range(50):
        y=sig+rng.normal(0,a["sig"])
        bb=periodogram(y); Pbest=Pg[np.argmin(bb)]
        if 75<Pbest<100: wins["87"]+=1
        elif 700<Pbest<1200: wins["916"]+=1
        else: wins["other"]+=1
    print("   with noise, best-period counts:",wins)
# real data residuals of each fit
for name in ("916","86.75"):
    sig,_=signal(fits[name]["theta"])
