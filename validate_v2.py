"""Re-validation of the v2 pipeline on Gaia BH1, Gaia BH3, Gaia-BHOI-123 and the unsolved high-RUWE star 3781778490072996480.
Everything is re-fit from raw epoch files (no NSS flags: same path as unsolved stars). Writes validation_v2.csv / .md"""
import os, sys, io, glob, numpy as np, pandas as pd, torch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gpu_fit as gf, gaia_tap as T, fetch_targets as FT, vetting as V, run_hunt as RH
S = "samples/"
SRC = {"Gaia BH1": ("GaiaBH1", 4373465352415301632), "Gaia BH3": ("GaiaBH3", 4318465066420528000),
       "BHOI-123": ("BHOI123_gapcand", 6907829587034411520), "highRUWE": ("highRUWE_noorbit_3781778490072996480", 3781778490072996480)}
AST, RV = {}, {}
for nm, (pre, sid) in SRC.items():
    AST[sid] = pd.read_csv(f"{S}{pre}_EPOCH_ASTROMETRY.csv"); RV[sid] = pd.read_csv(f"{S}{pre}_EPOCH_PARAMETERS_RVS_SINGLE.csv")
ids = [v[1] for v in SRC.values()]
meta = FT.fetch_meta(ids)
cat = pd.read_csv(io.StringIO(T.sync("SELECT source_id, semi_major_axis AS cat_a0_bh, parallax AS cat_plx_bh, tentative_parallax_bias AS cat_bias, period AS cat_p, eccentricity AS cat_e, m1 AS cat_m1, m2 AS cat_m2, "
    "mass_function_astro AS cat_fm_astro, mass_function_astro_lower AS cat_fm_lo, mass_function_astro_upper AS cat_fm_hi, m2_lower AS cat_m2_lo, m2_upper AS cat_m2_hi FROM gaiadr4.bh_two_body_orbit WHERE source_id IN (%s)" % ",".join(map(str, ids)))))
nss = pd.read_csv(io.StringIO(T.sync("SELECT source_id, semi_major_axis AS cat_a0_nss, parallax AS cat_plx_nss FROM gaiadr4.nss_two_body_orbit WHERE source_id IN (%s)" % ",".join(map(str, ids)))))
dev = "cpu"; dt = torch.float32; grid, nP = gf.make_grid()
rows = RH.fit_sources(ids, AST, RV, dev, dt, grid, nP, 4)
R = pd.DataFrame(rows); D = R.merge(meta, on="source_id", how="left")
D = V.vet(D, AST, RV, V.load_cal(), dev, n_boot=200, max_post=10, max_boot=10, outdir="validation_v2", bootstrap_on=True)
D = D.merge(cat, on="source_id", how="left").merge(nss, on="source_id", how="left"); D["name"] = D.source_id.map({v[1]: k for k, v in SRC.items()})
D["cat_M2_from_fM"] = gf.m2_dark(D.cat_fm_astro.fillna(1e-6).values, D.cat_m1.fillna(1).values)
D.to_csv("validation_v2_full.csv", index=False)
vetos = V.PRE + V.PHYS
for _, r in D.iterrows():
    print(f"\n=== {r['name']}  survivor={r.survivor}  vetoes={[v for v in vetos if r[v]]}  flags: unclosed={r.is_unclosed} multimodal={r.multimodal} evolved={r.evolved} optpair={r.c_optpair}")
    print(f"  fit: P={r.P:.1f} (cat {r.cat_p:.1f}) e={r.e:.3f} (cat {r.cat_e:.3f}) chi2={r.chi2:.1f} n_fov={r.n_fov:.0f}  omega={r.omega:.1f} omega_RV={r.omega_rv:.1f} diff180={r.omega_diff180:.1f}")
    print(f"  a0 lin {r.a0:.3f}+-{r.a0_err_lin:.3f}; posterior p05/p50/p95 = {r.a0_p05:.3f}/{r.a0_p50:.3f}/{r.a0_p95:.3f}  cat a0: nss {r.cat_a0_nss:.3f}  bh {r.cat_a0_bh:.3f}")
    print(f"  fM post {r.fM_p05:.2f}/{r.fM_p50:.2f}/{r.fM_p95:.2f}  cat fM_astro {r.cat_fm_astro:.2f} [{r.cat_fm_lo:.2f},{r.cat_fm_hi:.2f}] ; M2 post {r.M2_p05:.2f}/{r.M2_p50:.2f}/{r.M2_p95:.2f} (M1={r.M1:.2f}) ; cat M2 from fM_astro {r.cat_M2_from_fM:.2f}, cat published M2 {r.cat_m2:.2f}")
    print(f"  plx fit {r.plx_fit:.3f}+-{r.plx_fit_err:.3f} vs ref ({r.plx_shift_sigma:.1f} sigma, {100*r.plx_shift_frac:.0f}%) ; AMRF {r.AMRF:.3f}/p05 {r.AMRF_p05:.3f} vs A_triple {r.A_triple:.3f} ; K_obs/K_pred {r.K_ratio:.2f} ; boot {r.boot_frac}")
