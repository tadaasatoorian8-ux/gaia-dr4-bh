
import pandas as pd, glob, os, subprocess, sys
C = pd.read_pickle("out/cands_stage1.pkl"); ids = [int(x) for x in C.source_id]
open("out/ids_pat.txt","w").write("\n".join(f",{i}," for i in ids)+"\n")
out = subprocess.run("ls ../data_cdn/epoch/*.csv | xargs -P 8 -n 4 grep -lF -f out/ids_pat.txt", shell=True, capture_output=True, text=True).stdout.split()
print("files with hits", len(out))
A=[];R=[]
for f in out:
    df = pd.read_csv(f); df = df[df.source_id.isin(ids)]
    (A if os.path.basename(f).startswith("astro") else R).append(df)
A = pd.concat(A); R = pd.concat(R) if R else pd.DataFrame(columns=["source_id"])
A.to_csv("out/epoch_astro_cands.csv", index=False); R.to_csv("out/epoch_rv_cands.csv", index=False)
print("astro stars", A.source_id.nunique(), "rows", len(A), "rv stars", R.source_id.nunique(), "rows", len(R))
print("missing astro", sorted(set(ids)-set(A.source_id)))
