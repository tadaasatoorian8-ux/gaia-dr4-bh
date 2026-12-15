import urllib.request, urllib.parse, json, pandas as pd, time
C=pd.read_pickle("out/cands_stage1.pkl"); T=pd.read_csv("targets_subset_20261213_113517.csv",usecols=["source_id","ra","dec"]); T=T[T.source_id.isin(C.source_id)]
URL="https://simbad.cds.unistra.fr/simbad/sim-tap/sync"
def q(adql):
    d=urllib.parse.urlencode({"REQUEST":"doQuery","LANG":"ADQL","FORMAT":"json","QUERY":adql}).encode()
    return json.load(urllib.request.urlopen(URL,d,timeout=60))
ids=",".join(f"'Gaia DR3 {s}'" for s in T.source_id)
r=q(f"SELECT i.id, b.main_id, b.otype, b.sp_type FROM ident AS i JOIN basic AS b ON i.oidref=b.oid WHERE i.id IN ({ids})")
print("by-id matches:", r["data"])
out={"by_id":r["data"],"cone":{}}
for _,t in T.iterrows():
    rr=q(f"SELECT main_id, otype, sp_type, DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',{t.ra},{t.dec}))*3600 AS sep FROM basic WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{t.ra},{t.dec},{5/3600}))=1")
    out["cone"][str(int(t.source_id))]=rr["data"]
    if rr["data"]: print(int(t.source_id), rr["data"])
    time.sleep(0.2)
json.dump(out,open("out/simbad_tap.json","w"),indent=1); print("done", sum(1 for v in out["cone"].values() if v), "with cone hits")
