
import sys, json, sqlite3, numpy as np, pandas as pd
sys.path.insert(0, "code"); import vetting as vt
TS="20261213_113517"
db = sqlite3.connect(f"file:state_snapshot_{TS}.sqlite?mode=ro", uri=True)
R = pd.read_sql_query("select * from results", db); db.close()
T = pd.read_csv(f"targets_subset_{TS}.csv")
D = R.merge(T, on="source_id", how="left")
S = vt.stage1(D.copy(), vt.load_cal("code/crowd_calibration.csv"))
S["pre_ok"] = ~S[vt.PRE].fillna(False).any(axis=1)
S.to_pickle("out/stage1_all.pkl")
watch = S.pre_ok & ~S.is_unclosed & (S.a0_signif>7) & (S.dBIC_vs_single>50) & (S.dBIC_vs_accel>50) & (S.e<0.90) & S.M2_dark.between(2,15) & (S.evolved | (S.AMRF>S.A_triple))
rep = set(json.load(open("reported_hits_copy.json")))
known = [171493409861177984,185858701077519744,1805379680292296448,50034346069352960,191138487196828544,2135232687585814272,225056874725550336,2186709451179457536,2194577178427615104,2475757863974085504,1439602089055673216,1759382264171876224,71447025783876736,1807469096004889600,205646062089225600,1866712912796241152,2032028609255455488,2275202751181143808,1731969515146037760,20147421003262336,1820964055055408256,1826210542252011520,1947144696621719296,2017992170733421312,2080122690902913024,2107064848944709248,2157016315031146880,236845529159334528,2261857738036894336,2554794608069191680,2543818939404448768,2592755659334843008,2571066418087366272,2566096861752858112]
ids = set(S.source_id[watch]) | rep | set(known)
print("rows", len(S), "status", S.status.value_counts().to_dict(), "pre_ok", int(S.pre_ok.sum()))
print("watch filter", int(watch.sum()), "reported", len(rep), "known", len(known), "union", len(ids), "missing from snapshot", [i for i in ids if i not in set(S.source_id)])
C = S[S.source_id.isin(ids)].copy(); C["in_watch"]=C.source_id.isin(set(S.source_id[watch])); C["in_reported"]=C.source_id.isin(rep)
C.to_pickle("out/cands_stage1.pkl")
cols=["source_id","phot_g_mean_mag","M1","M1_src","evolved","M2_dark","P","e","a0","a0_signif","dBIC_vs_single","dBIC_vs_accel","AMRF","A_triple","n_rv","pre_ok","is_unclosed","in_watch","in_reported"]
pd.set_option("display.width",250); pd.set_option("display.max_columns",30)
print(C[cols].sort_values("M2_dark").to_string(index=False, float_format=lambda x:f"{x:.3g}"))
v = C[vt.PRE].fillna(False).astype(bool)
for i,r in C.iterrows():
    f=[c for c in vt.PRE if v.loc[i,c]]
    if f: print("PRE veto", r.source_id, f)
