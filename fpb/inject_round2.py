"""Round-2 blind-bundle injector (separate from the FP-budget injection set; fresh OS-entropy seed, recorded only in the sealed truth).
Hosts: reserved null-control stars (RUWE<1.2, no NSS solution) that would not be vetoed by metadata alone (crowding p99, scan-angle, EB/LPV),
so that recovery tests the signal, not the host (the round-1 miss 4083587794508476871 was a host-metadata crowding veto).
Writes injected epoch tables + truth to /workspace/gaia-dr4-bh-sealed/round2_work (outside the repo)."""
import os, sys, json, glob, pickle, secrets, numpy as np, pandas as pd
sys.path.insert(0, "/workspace/gaia-dr4-bh/fpb"); import inject_lib as IL
os.chdir("/workspace/gaia-dr4-bh/fpb"); OUT = "/workspace/gaia-dr4-bh-sealed/round2_work"; os.makedirs(OUT, exist_ok=True)
seed = secrets.randbits(63); rng = np.random.default_rng(seed)
M = pd.read_csv("null_meta.csv", dtype={"source_id": "int64"}).set_index("source_id")
C = pd.read_csv("/workspace/gaia-dr4-bh/crowd_calibration.csv"); C["g_mid"] = (C.g_lo + C.g_hi) / 2
def meta_clean(m):
    G = m["phot_g_mean_mag"]; hg = np.interp(G, C.g_mid, C.hg_p99); mp = np.interp(G, C.g_mid, C.mp_p99); ow = max(np.interp(G, C.g_mid, C.ow_p99), 1)
    return (m["ipd_gof_harmonic_amplitude"] <= hg) and (m["ipd_frac_multi_peak"] <= mp) and (m["ipd_frac_odd_win"] <= ow) and \
           not (m.get("astro_scanangle_ampl35_over_error", 0) >= 5) and not bool(m.get("c_eb")) and not bool(m.get("c_lpv"))
reserve = [int(s) for s in json.load(open("bundle_reserve.json"))["reserve"]]
clean = [s for s in reserve if meta_clean(M.loc[s].to_dict())]
hosts = clean[:36]; nulls = [s for s in reserve if s not in hosts][:34]
print("reserve", len(reserve), "metadata-clean", len(clean), "hosts", len(hosts), "nulls", len(nulls))
A = pd.concat([pd.read_csv(f, dtype={"source_id": "int64"}) for f in glob.glob("nulldata/epoch/astro_*.csv")])
R = pd.concat([pd.read_csv(f, dtype={"source_id": "int64"}) for f in glob.glob("nulldata/epoch/rv_*.csv")])
AST = {s: g for s, g in A.groupby("source_id") if s in set(hosts) | set(nulls)}; RV = {s: g for s, g in R.groupby("source_id") if s in set(hosts) | set(nulls)}
spec = []
for _ in range(18): spec.append(("general", float(np.exp(rng.uniform(np.log(30), np.log(1500)))), float(rng.uniform(0, 0.85)), float(np.exp(rng.uniform(np.log(2.5), np.log(15))))))
for _ in range(6): spec.append(("alias_0.5yr", float(182.625*rng.uniform(0.95, 1.05)), float(rng.uniform(0, 0.6)), float(np.exp(rng.uniform(np.log(2.5), np.log(15))))))
for _ in range(6): spec.append(("alias_1yr", float(365.25*rng.uniform(0.9, 1.1)), float(rng.uniform(0, 0.6)), float(np.exp(rng.uniform(np.log(2.5), np.log(15))))))
for _ in range(6): spec.append(("high_e", float(np.exp(rng.uniform(np.log(50), np.log(1500)))), float(rng.uniform(0.95, 0.98)), float(np.exp(rng.uniform(np.log(2.5), np.log(15))))))
inj = []; truth = []
for k, ((cls, P, e, M2), h) in enumerate(zip(spec, hosts)):
    m = M.loc[h].to_dict(); p = IL.orbit_params(m, P, e, M2, rng); tag = f"inj{k:02d}"
    inj.append(dict(tag=tag, host=h, astro=IL.inject_astro(AST[h], p, -1), rv=IL.inject_rv(RV.get(h), p, -1), meta=m))
    exp = "should be rejected (alias / edge rules)" if cls != "general" else "should pass if detectable (M2 p16>=2)"
    truth.append(dict(tag=tag, category="injection", injection_class=cls, host_source_id=str(h), expected=exp, **p))
pickle.dump(dict(inj=inj, nulls=[dict(sid=s, astro=AST[s], rv=RV.get(s), meta=M.loc[s].to_dict()) for s in nulls]), open(OUT + "/round2_inj_nulls.pkl", "wb"))
json.dump(dict(seed=str(seed), injector="fpb/inject_round2.py + fpb/inject_lib.py", entries=truth), open(OUT + "/inj_truth_partial.json", "w"), indent=1)
print("injections", len(inj), pd.Series([t["injection_class"] for t in truth]).value_counts().to_dict())
print("a0 mas range", round(min(t["a0_mas"] for t in truth), 3), round(max(t["a0_mas"] for t in truth), 3))
