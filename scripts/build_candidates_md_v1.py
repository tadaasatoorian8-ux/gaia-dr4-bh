import pandas as pd, math
d = pd.read_csv("candidates_v1.csv", dtype={"gaia_dr4_source_id": str})
BT = chr(96)
def f(x, n=2): return f"{x:.{n}f}"
def fo(x, n=2): return "-" if pd.isna(x) else f"{x:.{n}f}"
L = []
L.append(f"""# Candidate list v1.0.1 (2026-12-14)

**These are candidates, not claims.** Each star passed the automated vetoes, the strong-lead rules and the manual alias and physicality checks of this pipeline (rules listed in [README.md](README.md)). No spectrum, independent orbit or follow-up observation exists for any of them.

A companion mass M2 from the Gaia astrometric orbit says the companion is massive. It does not say the companion is dark. For an evolved or massive primary, a luminous companion can hide in the primary's light.

**Round 2 of the independent blind rerun has been scored** ([docs/blind_rerun_2_results.md](docs/blind_rerun_2_results.md)): 5 of the 9 passed, and the rerun failed two of its pre-registered acceptance rules (injection recovery 67% < 80%; survivor set not identical). The list is therefore split into tiers. After the v1.0.1 checks ([docs/v101_checks.md](docs/v101_checks.md)) **only 5721956474857982080 and 4056610153216979328 remain tier A**: for both, no luminous main-sequence companion or main-sequence triple can reproduce the photocentre orbit, and M2 p16 stays above 2 Msun even after scaling the masses down by the Gaia BH1 bias.

Changes from v1.0.0: tiers from the round-2 result and from the v1.0.1 checks; independent round-2 masses; RV columns recomputed from the stored final fits (the v1.0.0 "K ratio" was a different quantity, see below); fit of the flagged-invalid RVs of HD 18352; luminous-companion (AMRF) triage; BH1-scaled masses and primary-mass sensitivity; crowding check for 4056610153216979328; best-fit companion mass; parallax columns renamed; RV status of stars whose epoch RVs are all flagged invalid corrected.

Machine-readable table with all columns: [candidates_v1.csv](candidates_v1.csv). Built by [scripts/build_candidates_v1.py](scripts/build_candidates_v1.py) from {BT}interim_vet/final/stage3_merged.csv{BT}, {BT}interim_vet/out3/revet_<id>.json{BT}, the final hunt database and the target table (SHA-256 in [DATA_MANIFEST.md](DATA_MANIFEST.md)) and the check outputs in [docs/v101_checks/](docs/v101_checks/); the script cross-checks every overlapping quantity. Public Gaia DR4 epoch data: [candidates/epoch/](candidates/epoch/).

Columns: **Tier (R2)** is the tier from the round-2 result: A passed round 2 unchanged; B passed only after a post-hoc sampler change or was rejected on a threshold it sat at in our run too; demoted means round 2 found M2 p16 near 1 Msun. **Tier now** applies the v1.0.1 checks: a tier-A star moves to B if a luminous main-sequence companion or triple can reproduce the orbit in any tested parameter combination, or if its BH1-scaled M2 p16 is below 2 Msun. M1 is the FLAME or GSP-Phot primary mass; the adopted uncertainty is 10% for FGK primaries and 25% for hot (Teff > 10,000 K) primaries, whose catalogue formal errors (1-2%) are model-internal and not realistic. P and e are best-fit values; "post" values are posterior medians. M2 best fit is the dark-companion mass of the best-fit orbit. M2 p16 / p50 / p84 is our posterior; **indep. M2** is the independent round-2 posterior (p50 and p84 were not reported for stars it rejected); **BH1-scaled** divides our posterior by 10.56/8.69 = 1.215 (our Gaia BH1 posterior median over the published mass), a conservative lower bound, since injections show no such bias (median recovered/true M2 1.005 for 35 recovered FP-budget injections, 1.01 for 12 in round 2). **K_obs/K_pred**: RV semi-amplitude fitted with P, e, Tp fixed to the stored final fit and omega_RV free, over the semi-amplitude predicted for a dark companion from the same fit. **Lum. MS / triple** is the number of tested parameter combinations (out of 24) in which a luminous main-sequence companion, or a main-sequence triple, reproduces the photocentre orbit (0/24: excluded). Boot is the fraction of 400 full-range bootstrap resamples with a period within 5% of the best period.

| Gaia DR4 source_id | tier (R2) | tier now | G | RUWE | M1 (Msun) | P fit (d) | e fit / post | a0 post (mas) | a0 sigma | M2 best fit | M2 p16 / p50 / p84 | indep. M2 p16 / p50 / p84 | BH1-scaled M2 p16 / p50 / p84 | boot | K_obs/K_pred | lum. MS / triple | primary |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|""")
for _, r in d.iterrows():
    prim = {"HD 18352":"HD 18352 (B1V)","HD 154385":"HD 154385 (B1Ib)","HD 124314":"HD 124314 (multiple O stars)","TYC 5702-1285-1":"TYC 5702-1285-1"}.get(r.simbad_id, "no SIMBAD object" if r.simbad_id=="none found" else "not checked")
    kr = "no valid RVs" if pd.isna(r.K_ratio) else f"{r.K_ratio:.2f}"
    if r.gaia_dr4_source_id == "466229424522231296": kr = "1.23 (flagged RVs)"
    if r.n_rv == 0 and "no epoch RVs" in r.rv_status: kr = "no RVs"
    L.append(f"| {r.gaia_dr4_source_id} | {r.tier} | {r.tier_after_v101_checks} | {f(r.G_mag)} | {f(r.ruwe)} | {f(r.M1_Msun)} +- {int(round(r.M1_adopted_sigma_frac*100))}% ({r.M1_source}{', evolved' if r.primary_evolved else ''}) | {f(r.P_fit_d)} | {f(r.e_fit)} / {f(r.e_post_p50)} | {f(r.a0_post_p50_mas,3)} | {f(r.a0_sigma_post,1)} | {r.M2_bestfit_Msun:.2f} | {r.M2_p16_Msun:.2f} / {r.M2_p50_Msun:.2f} / {r.M2_p84_Msun:.2f} | {r.M2_indep_p16_Msun:.2f} / {fo(r.M2_indep_p50_Msun)} / {fo(r.M2_indep_p84_Msun)} | {r.M2_bh1scaled_p16_Msun:.2f} / {r.M2_bh1scaled_p50_Msun:.2f} / {r.M2_bh1scaled_p84_Msun:.2f} | {r.bootstrap_frac_within_5pct*100:.1f}% | {kr} | {r.luminous_MS_companion_fits} / {r.luminous_MS_triple_fits} | {prim} |")
L.append("""
## Per-star notes and risks
""")
for _, r in d.iterrows():
    L.append(f"### {r.gaia_dr4_source_id}\n- Tier (round 2): {r.tier} ({r.tier_reason}). Tier after the v1.0.1 checks: {r.tier_after_v101_checks}.\n- RA {r.ra_deg}, Dec {r.dec_deg}; BP-RP {r.bp_rp}; G {r.G_mag}; catalog parallax {r.parallax_catalog_mas} +- {r.parallax_catalog_error_mas} mas (re-vet fit {r.parallax_revet_fit_mas}; final-DB fit {r.parallax_final_db_fit_mas}); {int(r.n_fov)} field-of-view transits over {r.t_span_d} d.\n- Best fit P {r.P_fit_d} d, e {r.e_fit}, a0 {r.a0_fit_mas} mas, M2 {r.M2_bestfit_Msun} Msun. Posterior P {r.P_post_p16_d} / {r.P_post_p50_d} / {r.P_post_p84_d} d, e {r.e_post_p16} / {r.e_post_p50} / {r.e_post_p84}, a0 {r.a0_post_p16_mas} / {r.a0_post_p50_mas} / {r.a0_post_p84_mas} mas, M2 {r.M2_p16_Msun} / {r.M2_p50_Msun} / {r.M2_p84_Msun} Msun; posterior effective sample size {r.posterior_ess}.\n- Independent round 2: {r.round2_verdict}; M2 p16 / p50 / p84 {r.M2_indep_p16_Msun} / {fo(r.M2_indep_p50_Msun)} / {fo(r.M2_indep_p84_Msun)} Msun.\n- Mass checks: M1 {r.M1_Msun} Msun ({r.M1_source}), adopted uncertainty {int(round(r.M1_adopted_sigma_frac*100))}%; at M1 -/+ that, M2 (posterior a0 median) is {r.M2_at_M1_minus_sigma_Msun} / {r.M2_at_M1_plus_sigma_Msun} Msun. BH1-scaled M2 {r.M2_bh1scaled_p16_Msun} / {r.M2_bh1scaled_p50_Msun} / {r.M2_bh1scaled_p84_Msun} Msun. AMRF A = {r.amrf_A}; luminous main-sequence companion fits in {r.luminous_MS_companion_fits} and main-sequence triple in {r.luminous_MS_triple_fits} parameter combinations.\n- RV: {r.rv_status}.\n- Risks: {r.risk_notes}\n")
L.append("""## Overall assessment

- **Tier A after all checks: 5721956474857982080 and 4056610153216979328.** Both passed round 2 unchanged, both have dwarf or subgiant primaries for which a luminous companion of the required mass would dominate the light, and both keep M2 p16 above 2 Msun after BH1 scaling (7.66 and 2.63 Msun). 4056610153216979328 sits in a crowded bulge field; the crowding check does not reproduce its orbit with static neighbours, but an unresolved close blend is not tested. Neither has RVs.
- 4104189869561306752 and 466229424522231296 passed round 2 but have B-type primaries for which a fainter main-sequence B or late-B companion reproduces the photocentre orbit, and their BH1-scaled M2 p16 falls below 2 Msun. They are tier B now. For HD 18352 the flagged-invalid RVs independently show an orbit at the astrometric period.
- HD 124314 (5854501021078538496) is a known multiple O-star system and not novel. HD 154385 (5977135497163587712) has an RV curve whose shape does not match the astrometric orbit well.
- 475814314053968768 and 3119591397430544512 are demoted: best-fit and independent masses are near 1 Msun.
- RV amplitude ratios K_obs/K_pred are 1.21 to 1.70 for all five stars with valid RVs. A ratio above 1 is what a luminous companion diluting the photocentre orbit produces; errors in sin i, parallax or e also produce it.
- The v1.0.0 "K ratio" column was the amplitude with the RV-curve shape fixed to the astrometric orbit, over K_pred computed with the re-vet parallax (the RV gate of interim_vet/revet2.py). Those values (kept in the CSV column rv_gate_K_ratio_v100) differ from K_obs/K_pred of the stored fits; for HD 154385 they are 0.67 and 1.53. All stars pass the 0.6 to 2.0 gate under either definition.
- Checked for novelty: Gaia DR3/DR4 NSS tables, the DR4 black-hole list and SIMBAD (first six stars), and an arXiv and Zenodo literature check (all nine, December 2026) that found none of the nine in a published black-hole or dark-companion list. X-ray and radio catalogues were not searched systematically.
- Expected number of false strong leads from the false-positive budget: <= 0.84 at 95% upper limit across the whole list ([docs/false_positive_budget_results.md](docs/false_positive_budget_results.md)), with the caveats stated there; round 2 showed 4 of 18 should-reject injections passing, so this bound does not cover alias and high-e systematics fully.

## Status

Round 2 scored. Next step: spectroscopy of the two tier-A stars (5721956474857982080 first).

Licence of this table: CC-BY-4.0 (see [LICENSE-DATA.md](LICENSE-DATA.md)).
""")
open("CANDIDATES.md","w").write("\n".join(L))
print("written")
