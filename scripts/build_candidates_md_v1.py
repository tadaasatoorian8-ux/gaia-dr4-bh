import pandas as pd
d = pd.read_csv("candidates_v1.csv", dtype={"gaia_dr4_source_id": str})
def f(x, n=2): return f"{x:.{n}f}"
L = []
L.append("""# Candidate list v1.0.1 (2026-12-14)

**These are candidates, not claims.** Each star passed the automated vetoes, the strong-lead rules and the manual alias and physicality checks of this pipeline (rules listed in [README.md](README.md)). No spectrum, independent orbit or follow-up observation exists for any of them. The independent blind rerun, round 2, is still running and can remove stars from this list.

A companion mass M2 from the Gaia astrometric orbit says the companion is massive. It does not say the companion is dark. For an evolved or massive primary, a luminous companion can hide in the primary's light.

Changes from v1.0.0: added the best-fit companion mass (M2 best fit), renamed the parallax columns to say which parallax is which, corrected the RV status of stars whose epoch RVs are all flagged invalid, softened the RV wording, and marked 475814314053968768 and 3119591397430544512 as weaker candidates.

Machine-readable table with all columns: [candidates_v1.csv](candidates_v1.csv). Built by [scripts/build_candidates_v1.py](scripts/build_candidates_v1.py) from `interim_vet/final/stage3_merged.csv`, `interim_vet/out3/revet_<id>.json`, the final hunt database and the target table (SHA-256 in [DATA_MANIFEST.md](DATA_MANIFEST.md)); the script cross-checks every overlapping quantity. Public Gaia DR4 epoch data: [candidates/epoch/](candidates/epoch/).

Columns: P and e are the best-fit values; "post" values are the posterior median with the 16th to 84th percentile range. "Catalog parallax" is the Gaia DR4 catalogue value. "Re-vet fit parallax" is the parallax fitted in the per-star re-vet (`interim_vet/out3/revet_<id>.json`); the final hunt database fit (`plx_fit`) differs from it for all nine stars and is given in the CSV column `parallax_final_db_fit_mas` and in the per-star notes. M2 best fit is the dark-companion mass from the best-fit orbit (`M2_dark_pt` in the re-vet output). M2 p16 / p50 / p84 is the posterior dark-companion mass. a0 sigma post is the posterior a0 median over its half 68% width. Boot is the fraction of 400 full-range (10 to 4000 d) bootstrap resamples with a period within 5% of the best period.

| Gaia DR4 source_id | G | RUWE | catalog parallax (mas) | re-vet fit parallax (mas) | M1 (Msun) | P fit (d) | e fit / post | a0 post (mas) | a0 sigma | M2 best fit (Msun) | M2 p16 / p50 / p84 (Msun) | boot | RV check | primary |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|""")
for _, r in d.iterrows():
    if r.n_rv == 0:
        rv = "none valid" if "flagged invalid" in r.rv_status else "none"
    else:
        rv = r.rv_status.replace("; pass","").replace("K_obs/K_pred","K ratio").replace("dchi2 vs constant","dchi2")
    prim = {"HD 18352":"HD 18352 (B1V)","HD 154385":"HD 154385 (B1Ib)","HD 124314":"HD 124314 (multiple O stars)","TYC 5702-1285-1":"TYC 5702-1285-1"}.get(r.simbad_id, "no SIMBAD object" if r.simbad_id=="none found" else "not checked")
    L.append(f"| {r.gaia_dr4_source_id} | {f(r.G_mag)} | {f(r.ruwe)} | {f(r.parallax_catalog_mas,3)} | {f(r.parallax_revet_fit_mas,3)} | {f(r.M1_Msun)} ({r.M1_source}{', evolved' if r.primary_evolved else ''}) | {f(r.P_fit_d)} | {f(r.e_fit)} / {f(r.e_post_p50)} | {f(r.a0_post_p50_mas,3)} | {f(r.a0_sigma_post,1)} | {r.M2_bestfit_Msun:.2f} | {r.M2_p16_Msun:.2f} / {r.M2_p50_Msun:.2f} / {r.M2_p84_Msun:.2f} | {r.bootstrap_frac_within_5pct*100:.1f}% | {rv} | {prim} |")
L.append("""
## Per-star notes and risks
""")
for _, r in d.iterrows():
    L.append(f"### {r.gaia_dr4_source_id}\n- RA {r.ra_deg}, Dec {r.dec_deg}; BP-RP {r.bp_rp}; G {r.G_mag}; catalog parallax {r.parallax_catalog_mas} +- {r.parallax_catalog_error_mas} mas (re-vet fit {r.parallax_revet_fit_mas}; final-DB fit {r.parallax_final_db_fit_mas}); {int(r.n_fov)} field-of-view transits over {r.t_span_d} d.\n- Best fit P {r.P_fit_d} d, e {r.e_fit}, a0 {r.a0_fit_mas} mas, M2 {r.M2_bestfit_Msun} Msun. Posterior P {r.P_post_p16_d} / {r.P_post_p50_d} / {r.P_post_p84_d} d, e {r.e_post_p16} / {r.e_post_p50} / {r.e_post_p84}, a0 {r.a0_post_p16_mas} / {r.a0_post_p50_mas} / {r.a0_post_p84_mas} mas, M2 {r.M2_p16_Msun} / {r.M2_p50_Msun} / {r.M2_p84_Msun} Msun; posterior effective sample size {r.posterior_ess}.\n- RV: {r.rv_status}.\n- Risks: {r.risk_notes}\n")
L.append("""## Overall assessment (from the vetting records)

- Ranking after vetting and the novelty cross-match (`interim_vet/out/novelty_survivors.md`): 5721956474857982080 first, 4056610153216979328 second, the luminous-primary stars (4104189869561306752, 466229424522231296, 5977135497163587712, 5854501021078538496) last. Of these, HD 124314 (5854501021078538496) is a known multiple O-star system and not novel.
- The three Stage 3 additions (475814314053968768, 5953500012917549824, 3119591397430544512) have not been through the novelty cross-match; two of them have posterior eccentricities (0.95 and 0.97) far from the best fit (0.68, 0.67) and low posterior effective sample size (544, 258). For these two, 475814314053968768 and 3119591397430544512, the best-fit orbit gives M2 about 1.26 and 1.14 Msun, below 2 Msun, so they are weaker candidates.
- 5953500012917549824 sits exactly on the 80% bootstrap threshold.
- Posterior masses may be biased high: for Gaia BH1 the posterior M2 interval (9.20 to 12.75 Msun) excludes the published 8.69 Msun ([docs/PIPELINE_V2_1.md](docs/PIPELINE_V2_1.md), Validation). The posterior masses of the candidates may be biased high by a similar amount.
- Checked for novelty only for the first six stars: Gaia DR3/DR4 NSS tables, the DR4 black-hole list and SIMBAD (Harvard mirror; VizieR and CDS were down). Literature, X-ray and radio catalogues were not searched.
- Expected number of false strong leads from the false-positive budget: <= 0.84 at 95% upper limit across the whole list ([docs/false_positive_budget_results.md](docs/false_positive_budget_results.md)), with the caveats stated there.

## Status

Round 2 blind rerun: in progress. Next steps: score round 2, then spectroscopy. Version 2 of this list will follow the round-2 result.

Licence of this table: CC-BY-4.0 (see [LICENSE-DATA.md](LICENSE-DATA.md)).
""")
open("CANDIDATES.md","w").write("\n".join(L))
print("written")
