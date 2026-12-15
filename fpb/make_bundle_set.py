import pandas as pd, pickle, os, numpy as np
P="/workspace/gaia-dr4-bh/blind_rerun_2/package/"
M=pd.read_csv(P+"targets_meta.csv",dtype={"source_id":"int64"}).set_index("source_id")
S=[]
for s in M.index:
    m=M.loc[s].to_dict(); m["evolved"]=bool((m.get("logg_gspphot",9)<3.8) or (m.get("evolstage_flame",0)>=420))
    fr=P+f"epoch/rv_{s}.csv"
    S.append((int(s),pd.read_csv(P+f"epoch/astro_{s}.csv"),pd.read_csv(fr) if os.path.exists(fr) else None,m))
pickle.dump(S,open("/workspace/gaia-dr4-bh-sealed/round2_work/set_bundle.pkl","wb")); print(len(S))
