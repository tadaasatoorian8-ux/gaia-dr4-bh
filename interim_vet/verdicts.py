
import json, glob, numpy as np, datetime
R=[x for f in glob.glob("out/batch_?.json") for x in json.load(open(f))]
R.sort(key=lambda x:[4121419491661562880,3607746763132154240,3768465470140403072,4041844296114744064,4050746040982762624,4055453226379066752,4056610153216979328,4062030328818379648,4069908677544774400,4065047766687078912,4095870036853458048,4092877196255351680,4092490894098575360,4094386486447797248,4104189869561306752,4092720550208916352].index(x["source_id"]))
now=datetime.datetime.now().strftime("%Y-%m-%dT%H:%M-08:00")
final=[]
for x in R:
    why=[]; m=x["M2_p16_50_84"]; a=x["post_a0_signif"]; b=x["boot_frac"]; n=int(x.get("n_rv") or 0); nc=x.get("rv_n_clean",0)
    if a<5: why.append(f"post a0 signif {a:.2f}<5")
    if m[0]<2: why.append(f"M2 p16 {m[0]:.2f}<2")
    if b<0.8: why.append(f"bootstrap period recovery {b:.2f}<0.8")
    kr=x.get("K_ratio"); 
    if nc>=1 and "chi2_pred_orbit" in x:
        if kr is not None and kr==kr and kr<0.6 and nc>=3: why.append(f"K_obs/K_pred {kr:.2f}<0.6")
        if x["chi2_pred_orbit"]>x["chi2_const"]: why.append(f"predicted orbit fits RVs worse than constant (chi2 {x['chi2_pred_orbit']:.1f} vs {x['chi2_const']:.1f}, {nc} usable RVs)")
    x["why"]=why; x["verdict"]="KILLED" if why else "SURVIVES"
    if not why and x["P"]>x["t_span"]: x["note"]="P>baseline"
    print(f"{x['source_id']}|{x['verdict']}|M1 {x['M1']:.2f}|M2 {m[1]:.2f} [{m[0]:.2f}-{m[2]:.2f}]|P {x['P']:.1f} (post {x['P_p16_50_84'][1]:.1f})|e {x['e']:.2f}|a0s {x['a0_signif']:.1f}/{a:.1f}|boot {b:.2f}|n_rv {n}/{nc}|K {x.get('K_ratio')}|chi2 const {x.get('chi2_const')} pred {x.get('chi2_pred_orbit')}|ess {x['post_ess']:.0f}|tspan {x['t_span']:.0f}|unclosed {x['is_unclosed']}|{'; '.join(why)}")
    rec=dict(source_id=str(x["source_id"]),verdict=x["verdict"],post_a0_signif=round(a,2),post_M2_p16_50_84=[round(v,3) for v in m],boot_frac=b,n_rv=n,K_ratio=None if kr is None or kr!=kr else round(kr,3),K_pred=x.get("K_pred"),K_obs=x.get("K_obs"),chi2_pred_orbit=x.get("chi2_pred_orbit"),chi2_const=x.get("chi2_const"),P=x["P"],e=x["e"],post_ess=round(x["post_ess"]),reason="; ".join(why) if why else "passes all survival criteria (interim, single-star)",vetted_at=now)
    final.append(rec)
ids={r["source_id"] for r in final}
old=[json.loads(l) for l in open("strong_vetted.jsonl") if l.strip()]
keep=[o for o in old if str(o["source_id"]) not in ids]
import shutil; shutil.copy("strong_vetted.jsonl","strong_vetted.jsonl.bak_pre_174559")
with open("strong_vetted.jsonl","w") as f:
    for o in keep+final: f.write(json.dumps(o)+"\n")
print(len(keep),"kept",len(final),"written")
