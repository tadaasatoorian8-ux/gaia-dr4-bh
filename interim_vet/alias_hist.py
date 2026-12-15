
import numpy as np, pandas as pd
S = pd.read_pickle("out/stage1_all.pkl"); ok = S[S.status.eq("ok") & ~S.is_unclosed & (S.P>=20) & (S.P<=1000)]
def peaks(sub, label):
    lf = np.log10(sub.P); bins = np.arange(np.log10(20), np.log10(1000)+0.005, 0.005)
    h,_ = np.histogram(lf, bins); cen = 10**((bins[1:]+bins[:-1])/2)
    # smooth background with a running median over 41 bins; significance = (h-bg)/sqrt(bg)
    bg = pd.Series(h).rolling(41, center=True, min_periods=5).median().values; bg = np.maximum(bg, 1)
    z = (h-bg)/np.sqrt(bg); idx = [i for i in range(1,len(h)-1) if z[i]>5 and h[i]>=h[i-1] and h[i]>=h[i+1]]
    print(f"== {label}: n={len(sub)}  peaks (z>5):")
    for i in sorted(idx, key=lambda i:-z[i])[:25]: print(f"  P~{cen[i]:7.2f} d  count {h[i]:4d}  bg {bg[i]:6.1f}  z {z[i]:5.1f}")
    return cen,h,bg
c1=peaks(ok, "all fitted closed orbits")
strong = ok[(ok.a0_signif>5)&(ok.dBIC_vs_single>20)&(ok.dBIC_vs_accel>20)]
c2=peaks(strong, "significant orbits (a0_signif>5, dBIC>20)")
pre = ok[ok.pre_ok]; c3=peaks(pre, "stage-1 pre_ok closed orbits")
for lo,hi in [(23,24.5),(42,51.5),(53.5,56),(95,103),(60,66),(175,190),(355,375)]:
    print(f"window {lo}-{hi} d: all {((ok.P>=lo)&(ok.P<hi)).sum()}  sig {((strong.P>=lo)&(strong.P<hi)).sum()}  pre_ok {((pre.P>=lo)&(pre.P<hi)).sum()}  per-log-width density all {((ok.P>=lo)&(ok.P<hi)).sum()/np.log10(hi/lo):.0f}")
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
fig,ax=plt.subplots(3,1,figsize=(12,10))
for a,(cen,h,bg),t in zip(ax,[c1,c2,c3],["all","significant","pre_ok"]):
    a.step(cen,h,where="mid"); a.plot(cen,bg,"r-"); a.set_xscale("log"); a.set_title(t)
    for p in [23.5,46,54.7,63,99,121.75,182.6,365.25]: a.axvline(p,color="g",ls=":")
fig.tight_layout(); fig.savefig("out/period_histogram.png",dpi=90)
