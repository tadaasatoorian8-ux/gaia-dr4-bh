
import sys, sqlite3, json, numpy as np, pandas as pd
sys.path.insert(0,"code"); import vetting as vt
db=sqlite3.connect("file:state_snapshot_20261214_032434.sqlite?mode=ro",uri=True); R=pd.read_sql_query("select * from results",db); db.close()
T=pd.read_csv("targets_subset_20261214_032434.csv"); D=R.merge(T,on="source_id",how="left")
S=vt.stage1(D, vt.load_cal("code/crowd_calibration.csv")); S["pre_ok"]=~S[vt.PRE].fillna(False).any(axis=1)
ok=S[S.status.eq("ok") & ~S.is_unclosed]
strong=ok[(ok.a0_signif>7)&(ok.dBIC_vs_single>50)&(ok.dBIC_vs_accel>50)]
pre=strong[strong.pre_ok]
me=S[S.source_id==5721956474857982080].iloc[0]
print("stars",len(S),"strong",len(strong),"strong+pre_ok",len(pre))
def band(X,lo,hi): return int(((X.P>=lo)&(X.P<hi)).sum())
for nm,X in [("all ok",ok),("strong",strong),("strong+pre_ok",pre)]:
    print(f"{nm}: 42-47 d {band(X,42,47)}  43.2-45.3 {band(X,43.2,45.3)}  total {len(X)}  frac 42-47 {band(X,42,47)/len(X):.4f}")
# sky neighbourhood: angular separation
def sep(df):
    r1=np.radians(df.ra.values); d1=np.radians(df.dec.values); r0=np.radians(me.ra); d0=np.radians(me.dec)
    return np.degrees(np.arccos(np.clip(np.sin(d1)*np.sin(d0)+np.cos(d1)*np.cos(d0)*np.cos(r1-r0),-1,1)))
for rad in (5,10,20):
    for nm,X in [("all ok",ok),("strong+pre_ok",pre)]:
        Y=X[sep(X)<rad]
        print(f"within {rad} deg, {nm}: n={len(Y)}, 42-47 d: {band(Y,42,47)}, 43.2-45.3: {band(Y,43.2,45.3)}; expected 42-47 if uniform-in-sky rate: {len(Y)*band(X,42,47)/len(X):.1f}")
# ecliptic latitude
import astropy.units as u
from astropy.coordinates import SkyCoord
def eclip_lat(df):
    return SkyCoord(df.ra.values*u.deg, df.dec.values*u.deg, frame="icrs").barycentrictrueecliptic.lat.deg
S_lat=eclip_lat(pre); me_lat=eclip_lat(pd.DataFrame({"ra":[me.ra],"dec":[me.dec]}))[0]
print("target ecliptic lat", round(me_lat,1), "galactic b", round(me.b,1))
for lo,hi in [(-90,-45),(-45,-20),(-20,20),(20,45),(45,90)]:
    m=(S_lat>=lo)&(S_lat<hi); Y=pre[m]
    print(f"ecliptic lat {lo}..{hi}: strong+pre_ok n={len(Y)}, 42-47 d {band(Y,42,47)} ({band(Y,42,47)/max(len(Y),1):.3f})")
m=np.abs(S_lat-me_lat)<10; Y=pre[m]
print(f"ecliptic lat within 10 deg of target: n={len(Y)}, 42-47 d {band(Y,42,47)}")
# histogram 38-52
h,_=np.histogram(pre.P,bins=np.arange(38,52.01,0.5)); print("strong+pre_ok 38-52 d, 0.5 d bins:",h.tolist())
h,_=np.histogram(strong.P,bins=np.arange(38,52.01,0.5)); print("strong 38-52 d:",h.tolist())
# pending hits near 44
P=[]
for l in open("pending_hits.jsonl"):
    try: d=json.loads(l)
    except: continue
    p=d.get("P_days",d.get("P")); P.append((d.get("source_id"),p))
P=[(s,p) for s,p in P if p is not None]
near=[x for x in P if 42<=x[1]<=47]
print("pending_hits entries",len(P),"with P 42-47:",len(near), near[:30])
