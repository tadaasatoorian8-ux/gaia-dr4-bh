
import json, glob, os, numpy as np, pandas as pd
from xlib import m2_dark, REPO
BIAS = {"5721956474857982080":-0.064055,"4056610153216979328":-0.051675,"4104189869561306752":-0.047987,"466229424522231296":-0.054296,
        "5854501021078538496":-0.057499,"5953500012917549824":-0.054139,"5977135497163587712":-0.055538,"475814314053968768":-0.061305,
        "3119591397430544512":-0.060854,"BH1":-0.053846,"BH3":-0.046244}
M1C = {"BH1":0.9994,"BH3":0.849244}
cand = pd.read_csv(f"{REPO}/candidates_v1.csv", dtype={'gaia_dr4_source_id': str}).set_index('gaia_dr4_source_id')
def q(x): return [float(v) for v in np.nanpercentile(x,[16,50,84])]
rows=[]
for f in sorted(glob.glob("results/*_flat.json")):
    d=json.load(open(f)); n=d["name"]; z=np.load(f.replace(".json","_post.npz"))
    M1=d["M1"]; rng=np.random.default_rng(0)
    P=z["period"]; e=z["eccentricity"]; a0=np.abs(z["semi_major_axis"]); plx=z["parallax"]-BIAS[n]
    inc=np.rad2deg(z["inclination"])
    fM=(a0/np.clip(plx,1e-3,None))**3/(P/365.25)**2
    M2=m2_dark(fM, np.clip(rng.normal(M1,0.1*M1,len(P)),0.08,None))
    r=dict(name=n,M1=M1,P=q(P),e=q(e),a0=q(a0),inc=q(inc),plx=q(plx),M2=q(M2),M2_p05=float(np.nanpercentile(M2,5)),frac_ge2=float(np.mean(M2>=2)),
           frac_inc_lt90=float(np.mean(inc<90)),s2=d["s2"],N=d["N"],modes=d["modes"],map_P=d["map_P"],pgram_top=d["pgram_top"][:2],
           rhat=[d["summary"].get(k) for k in ("P_rhat","e_rhat","a0_rhat")], time_s=d["time_s"])
    if n in cand.index:
        c=cand.loc[n]; r["ours"]=dict(P=[c.P_post_p16_d,c.P_post_p50_d,c.P_post_p84_d],e=[c.e_post_p16,c.e_post_p50,c.e_post_p84],
              a0=[c.a0_post_p16_mas,c.a0_post_p50_mas,c.a0_post_p84_mas],M2=[c.M2_p16_Msun,c.M2_p50_Msun,c.M2_p84_Msun],M2_bestfit=c.M2_bestfit_Msun)
    rows.append(r)
json.dump(rows,open("results_all.json","w"),indent=1,default=float)
def sg(t): return (t[2]-t[0])/2
for r in rows:
    print(r["name"], "P",np.round(r["P"],3),"e",np.round(r["e"],3),"a0",np.round(r["a0"],3),"inc",np.round(r["inc"],1),"M2",np.round(r["M2"],2),"p05",round(r["M2_p05"],2),"rhat",r["rhat"])
    if "ours" in r:
        o=r["ours"]
        for k in ("P","e","a0","M2"):
            h=r[k]; dd=abs(h[1]-o[k][1])/np.hypot(sg(h),sg(o[k])); print("    ",k,"ours",np.round(o[k],3),"delta/sigma",round(dd,2), "FLAG" if dd>1 else "")
