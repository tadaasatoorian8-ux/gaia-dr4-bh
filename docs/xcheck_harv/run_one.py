
import sys, json, traceback
from runharv import *
name, eprior = sys.argv[1], sys.argv[2]
REPO_C = f"{REPO}/candidates/epoch/astro_{{}}.csv"
cand = pd.read_csv(f"{REPO}/candidates_v1.csv", dtype={'gaia_dr4_source_id': str}).set_index('gaia_dr4_source_id')
CTRL = {"BH1": dict(f=f"{REPO}/samples/GaiaBH1_EPOCH_ASTROMETRY.csv", plx=2.058429, M1=0.9994, bias=-0.053846, pmax=4000),
        "BH3": dict(f=f"{REPO}/samples/GaiaBH3_EPOCH_ASTROMETRY.csv", plx=1.659897, M1=0.849244, bias=-0.046244, pmax=12000),
        "BH3_p4000": dict(f=f"{REPO}/samples/GaiaBH3_EPOCH_ASTROMETRY.csv", plx=1.659897, M1=0.849244, bias=-0.046244, pmax=4000)}
if name in CTRL:
    c = CTRL[name]; df = pd.read_csv(c['f']); plx, M1, bias, pmax = c['plx'], c['M1'], c['bias'], c['pmax']
else:
    r = cand.loc[name]; df = pd.read_csv(REPO_C.format(name)); plx, M1, bias, pmax = float(r.parallax_catalog_mas), float(r.M1_Msun), 0.0, 4000
a = bin_fov(df)
tag = f"{name}_{eprior}"
try:
    out, post, data = run_star(name, a, plx, M1, pmax=pmax, eprior=eprior, n_prior=3_000_000, top_k=128, n_warm=250, n_samp=400, n_chains=3, seed=1)
    out["summary"] = post_summary(post, M1, plx_bias=bias); out["summary_nobias"] = post_summary(post, M1, plx_bias=0.0)
    out["M1"] = M1; out["plx_cat"] = plx; out["bias"] = bias
    np.savez(f"results/{tag}_post.npz", **{k: np.array(post[k].value) for k in ["period","eccentricity","semi_major_axis","parallax","inclination","arg_peri","lon_asc_node"]})
    json.dump(out, open(f"results/{tag}.json","w"), indent=1, default=float)
    print("DONE", tag)
except Exception as ex:
    traceback.print_exc(); json.dump(dict(name=name, error=str(ex)), open(f"results/{tag}.err.json","w"))
