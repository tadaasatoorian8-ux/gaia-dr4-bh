# Candidate list v1.0.1 (2026-12-14)

**These are candidates, not claims.** Each star passed the automated vetoes, the strong-lead rules and the manual alias and physicality checks of this pipeline (rules listed in [README.md](README.md)). No spectrum, independent orbit or follow-up observation exists for any of them. The independent blind rerun, round 2, is still running and can remove stars from this list.

A companion mass M2 from the Gaia astrometric orbit says the companion is massive. It does not say the companion is dark. For an evolved or massive primary, a luminous companion can hide in the primary's light.

Changes from v1.0.0: added the best-fit companion mass (M2 best fit), renamed the parallax columns to say which parallax is which, corrected the RV status of stars whose epoch RVs are all flagged invalid, softened the RV wording, and marked 475814314053968768 and 3119591397430544512 as weaker candidates.

Machine-readable table with all columns: [candidates_v1.csv](candidates_v1.csv). Built by [scripts/build_candidates_v1.py](scripts/build_candidates_v1.py) from `interim_vet/final/stage3_merged.csv`, `interim_vet/out3/revet_<id>.json`, the final hunt database and the target table (SHA-256 in [DATA_MANIFEST.md](DATA_MANIFEST.md)); the script cross-checks every overlapping quantity. Public Gaia DR4 epoch data: [candidates/epoch/](candidates/epoch/).

Columns: P and e are the best-fit values; "post" values are the posterior median with the 16th to 84th percentile range. "Catalog parallax" is the Gaia DR4 catalogue value. "Re-vet fit parallax" is the parallax fitted in the per-star re-vet (`interim_vet/out3/revet_<id>.json`); the final hunt database fit (`plx_fit`) differs from it for all nine stars and is given in the CSV column `parallax_final_db_fit_mas` and in the per-star notes. M2 best fit is the dark-companion mass from the best-fit orbit (`M2_dark_pt` in the re-vet output). M2 p16 / p50 / p84 is the posterior dark-companion mass. a0 sigma post is the posterior a0 median over its half 68% width. Boot is the fraction of 400 full-range (10 to 4000 d) bootstrap resamples with a period within 5% of the best period.

| Gaia DR4 source_id | G | RUWE | catalog parallax (mas) | re-vet fit parallax (mas) | M1 (Msun) | P fit (d) | e fit / post | a0 post (mas) | a0 sigma | M2 best fit (Msun) | M2 p16 / p50 / p84 (Msun) | boot | RV check | primary |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 5721956474857982080 | 14.51 | 1.44 | 0.659 | 0.693 | 1.12 (flame, evolved) | 44.24 | 0.51 / 0.50 | 0.355 | 12.4 | 10.53 | 9.31 / 11.20 / 14.15 | 100.0% | none valid | no SIMBAD object |
| 4056610153216979328 | 15.51 | 1.69 | 2.054 | 2.435 | 0.79 (flame) | 48.33 | 0.52 / 0.45 | 0.871 | 11.0 | 3.89 | 3.20 / 3.81 / 4.82 | 92.5% | none | no SIMBAD object |
| 4104189869561306752 | 11.24 | 1.11 | 0.574 | 0.648 | 6.58 (flame, evolved) | 74.50 | 0.43 / 0.44 | 0.129 | 9.8 | 2.35 | 2.18 / 2.50 / 2.89 | 84.5% | 23 RVs; K ratio 1.097; dchi2 179.1 | TYC 5702-1285-1 |
| 466229424522231296 | 6.78 | 1.24 | 1.165 | 1.202 | 9.98 (flame, evolved) | 116.95 | 0.76 / 0.71 | 0.286 | 6.3 | 2.93 | 2.37 / 2.77 / 3.47 | 100.0% | none valid | HD 18352 (B1V) |
| 5977135497163587712 | 7.30 | 1.23 | 0.888 | 0.923 | 17.49 (gspphot, evolved) | 84.24 | 0.82 / 0.84 | 0.327 | 5.4 | 7.43 | 6.78 / 8.23 / 10.94 | 100.0% | 42 RVs; K ratio 0.672; dchi2 907.3 | HD 154385 (B1Ib) |
| 5854501021078538496 | 6.78 | 1.08 | 0.547 | 0.617 | 30.34 (gspphot, evolved) | 217.50 | 0.84 / 0.84 | 0.205 | 9.0 | 4.99 | 4.43 / 5.08 / 5.87 | 100.0% | 87 RVs; K ratio 1.558; dchi2 1096.6 | HD 124314 (multiple O stars) |
| 475814314053968768 | 14.00 | 1.30 | 0.861 | 0.920 | 1.86 (flame, evolved) | 132.77 | 0.68 / 0.95 | 0.532 | 5.5 | 1.26 | 2.59 / 3.57 / 4.98 | 100.0% | 46 RVs; K ratio 1.308; dchi2 62.1 | not checked |
| 5953500012917549824 | 15.98 | 1.48 | 1.068 | 1.124 | 0.89 (flame) | 143.92 | 0.61 / 0.55 | 0.826 | 10.7 | 3.57 | 3.01 / 3.77 / 4.97 | 80.0% | none valid | not checked |
| 3119591397430544512 | 11.33 | 1.12 | 0.524 | 0.585 | 3.88 (flame, evolved) | 315.15 | 0.67 / 0.97 | 0.440 | 5.7 | 1.14 | 2.42 / 3.20 / 4.09 | 98.5% | 67 RVs; K ratio 1.526; dchi2 34.9 | not checked |

## Per-star notes and risks

### 5721956474857982080
- RA 126.517173, Dec -15.958133; BP-RP 0.965; G 14.507723; catalog parallax 0.6588 +- 0.0206 mas (re-vet fit 0.6932; final-DB fit 0.6292); 66 field-of-view transits over 1862.4 d.
- Best fit P 44.241 d, e 0.514, a0 0.3476 mas, M2 10.53 Msun. Posterior P 44.22 / 44.242 / 44.264 d, e 0.395 / 0.498 / 0.604, a0 0.331 / 0.355 / 0.388 mas, M2 9.307 / 11.196 / 14.147 Msun; posterior effective sample size 10487.6.
- RV: 31 DR4 epoch RVs, all flagged invalid; not tested.
- Risks: Top lead. No SIMBAD object within 5 arcsec; no DR3/DR4 two-body orbit. 42-51 d suspicious window but no alias peak match. No usable RVs (all 31 DR4 epoch RVs flagged invalid) and no archival spectra found.

### 4056610153216979328
- RA 268.538453, Dec -28.85766; BP-RP 1.672; G 15.507248; catalog parallax 2.0545 +- 0.0471 mas (re-vet fit 2.4352; final-DB fit 2.3836); 65 field-of-view transits over 1660.7 d.
- Best fit P 48.328 d, e 0.517, a0 0.8795 mas, M2 3.89 Msun. Posterior P 48.288 / 48.336 / 48.389 d, e 0.294 / 0.45 / 0.627, a0 0.805 / 0.871 / 0.963 mas, M2 3.196 / 3.805 / 4.815 Msun; posterior effective sample size 11298.3.
- RV: no epoch RVs (not tested).
- Risks: Crowded bulge field (RA 268.5, Dec -28.9) blend risk. P 48.33 d lies in the 42-51 d suspicious window, 1.1 d from the 47.2 d alias peak. Bootstrap 92.5%. Fitted parallax 2.435 mas vs catalog 2.054 mas. No RVs.

### 4104189869561306752
- RA 276.45433, Dec -14.919313; BP-RP 1.28; G 11.243178; catalog parallax 0.5736 +- 0.0129 mas (re-vet fit 0.6476; final-DB fit 0.5996); 85 field-of-view transits over 1819.1 d.
- Best fit P 74.496 d, e 0.433, a0 0.1225 mas, M2 2.35 Msun. Posterior P 74.242 / 74.378 / 74.493 d, e 0.358 / 0.436 / 0.526, a0 0.117 / 0.129 / 0.144 mas, M2 2.18 / 2.5 / 2.893 Msun; posterior effective sample size 15208.5.
- RV: 23 RVs; K_obs/K_pred 1.097; dchi2 vs constant 179.1; pass.
- Risks: Luminous-companion risk HIGH: M1 6.6 Msun giant could hide a 2.5 Msun A star. RV amplitude consistent with the astrometric orbit (K ratio 1.10); fit quality poor (chi2_pred 91.2 for 22 dof). The RVs do not show the companion is dark. Bootstrap margin thin (84.5%).

### 466229424522231296
- RA 44.947337, Dec 61.289943; BP-RP 0.318; G 6.778732; catalog parallax 1.1649 +- 0.0124 mas (re-vet fit 1.2023; final-DB fit 1.148); 113 field-of-view transits over 1818.1 d.
- Best fit P 116.955 d, e 0.764, a0 0.2998 mas, M2 2.93 Msun. Posterior P 116.797 / 116.957 / 117.114 d, e 0.561 / 0.713 / 0.869, a0 0.253 / 0.286 / 0.343 mas, M2 2.372 / 2.775 / 3.472 Msun; posterior effective sample size 15661.8.
- RV: 76 DR4 epoch RVs, all flagged invalid (reason 2); not tested.
- Risks: Luminous-companion risk HIGH: HD 18352 (B1V), M1 ~10 Msun; a 2.4-3.5 Msun main-sequence companion could be hidden in the glare. All 76 DR4 epoch RVs are flagged invalid.

### 5977135497163587712
- RA 256.670782, Dec -36.077923; BP-RP 0.53; G 7.298662; catalog parallax 0.8883 +- 0.0168 mas (re-vet fit 0.9231; final-DB fit 0.8676); 69 field-of-view transits over 1826.8 d.
- Best fit P 84.239 d, e 0.822, a0 0.3023 mas, M2 7.43 Msun. Posterior P 84.22 / 84.24 / 84.26 d, e 0.786 / 0.838 / 0.899, a0 0.283 / 0.327 / 0.404 mas, M2 6.777 / 8.231 / 10.942 Msun; posterior effective sample size 3916.1.
- RV: 42 RVs; K_obs/K_pred 0.672; dchi2 vs constant 907.3; pass.
- Risks: Luminous-companion risk HIGH: HD 154385 (B1Ib supergiant), M1 17.5 Msun from GSP-Phot; RV scatter 13 km/s vs 2 km/s errors suggests pulsation or extra stars. K_obs/K_pred 0.67 is near the 0.6 lower limit.

### 5854501021078538496
- RA 213.75665, Dec -61.706793; BP-RP 0.342; G 6.775284; catalog parallax 0.5469 +- 0.0093 mas (re-vet fit 0.6166; final-DB fit 0.5591); 177 field-of-view transits over 1869.2 d.
- Best fit P 217.501 d, e 0.839, a0 0.2021 mas, M2 4.99 Msun. Posterior P 217.287 / 217.502 / 217.754 d, e 0.815 / 0.841 / 0.874, a0 0.185 / 0.205 / 0.23 mas, M2 4.433 / 5.081 / 5.871 Msun; posterior effective sample size 1044.8.
- RV: 87 RVs; K_obs/K_pred 1.558; dchi2 vs constant 1096.6; pass.
- Risks: Luminous-companion risk HIGH: HD 124314, a known multiple O-star system (M1 30 Msun from GSP-Phot). Not novel. High eccentricity (e 0.84); FP-budget doc section 3 reports unreliable M2 intervals at high e.

### 475814314053968768
- RA 67.642044, Dec 63.150123; BP-RP 1.729; G 14.001707; catalog parallax 0.8613 +- 0.0146 mas (re-vet fit 0.9204; final-DB fit 0.8591); 104 field-of-view transits over 1742.2 d.
- Best fit P 132.77 d, e 0.676, a0 0.277 mas, M2 1.26 Msun. Posterior P 131.452 / 131.548 / 131.635 d, e 0.93 / 0.95 / 0.964, a0 0.443 / 0.532 / 0.638 mas, M2 2.591 / 3.566 / 4.984 Msun; posterior effective sample size 543.8.
- RV: 46 RVs; K_obs/K_pred 1.308; dchi2 vs constant 62.1; pass.
- Risks: Evolved primary (M1 1.86 Msun); companion is more massive than the primary so it cannot be an unevolved main-sequence star. Weakest on posterior a0 sigma (5.5). RV amplitude consistent with the astrometric orbit (K ratio 1.31); fit quality poor (chi2_pred 691.7 for 45 dof). Posterior e (median 0.95, ESS 544) differs strongly from the best-fit e (0.68); the M2 interval comes from that high-e posterior, which the FP-budget doc (section 3) flags as unreliable. Weaker candidate: the best-fit orbit gives M2 about 1.26 Msun, below 2 Msun; the posterior mass M2 p16/p50/p84 of 2.59/3.57/4.98 Msun comes from a high-e posterior mode (e about 0.95, ESS 544).

### 5953500012917549824
- RA 259.17329, Dec -43.789279; BP-RP 1.401; G 15.98199; catalog parallax 1.0681 +- 0.0477 mas (re-vet fit 1.1239; final-DB fit 1.0698); 51 field-of-view transits over 1690.0 d.
- Best fit P 143.921 d, e 0.615, a0 0.7954 mas, M2 3.57 Msun. Posterior P 143.113 / 143.743 / 144.358 d, e 0.348 / 0.548 / 0.759, a0 0.756 / 0.826 / 0.91 mas, M2 3.014 / 3.772 / 4.967 Msun; posterior effective sample size 15216.6.
- RV: 1 DR4 epoch RV, flagged invalid (reason 2048); not tested.
- Risks: Faint (G 16.0) dwarf primary, M1 0.89 Msun; a 3 Msun main-sequence companion would be about 100x brighter than the primary, so it must be dark if real. Bootstrap exactly 80.0% (threshold), RUWE 1.48, no valid RVs (1 DR4 epoch RV, flagged invalid), P 143.9 d is 1.5% from 0.4 yr.

### 3119591397430544512
- RA 99.196018, Dec -0.401287; BP-RP 0.713; G 11.332413; catalog parallax 0.5238 +- 0.0121 mas (re-vet fit 0.5847; final-DB fit 0.5239); 118 field-of-view transits over 1734.7 d.
- Best fit P 315.15 d, e 0.666, a0 0.2052 mas, M2 1.14 Msun. Posterior P 313.951 / 315.768 / 317.53 d, e 0.958 / 0.966 / 0.969, a0 0.362 / 0.44 / 0.517 mas, M2 2.419 / 3.199 / 4.094 Msun; posterior effective sample size 258.1.
- RV: 67 RVs; K_obs/K_pred 1.526; dchi2 vs constant 34.9; pass.
- Risks: M2 (2.4-4.1 Msun) is below the primary's 3.9 Msun and a main-sequence companion at p16 would carry about 7% of the primary's light, so light alone does not prove it dark. RV amplitude consistent with the astrometric orbit (K ratio 1.53, dchi2 vs constant 34.9); fit quality poor (chi2_pred 255.9 for 66 dof). Needs a spectrum. Posterior e (median 0.97, ESS 258) differs strongly from the best-fit e (0.67); the M2 interval comes from that high-e posterior. Weaker candidate: the best-fit orbit gives M2 about 1.14 Msun, below 2 Msun; the posterior mass M2 p16/p50/p84 of 2.42/3.20/4.09 Msun comes from a high-e posterior mode (e about 0.97, ESS 258).

## Overall assessment (from the vetting records)

- Ranking after vetting and the novelty cross-match (`interim_vet/out/novelty_survivors.md`): 5721956474857982080 first, 4056610153216979328 second, the luminous-primary stars (4104189869561306752, 466229424522231296, 5977135497163587712, 5854501021078538496) last. Of these, HD 124314 (5854501021078538496) is a known multiple O-star system and not novel.
- The three Stage 3 additions (475814314053968768, 5953500012917549824, 3119591397430544512) have not been through the novelty cross-match; two of them have posterior eccentricities (0.95 and 0.97) far from the best fit (0.68, 0.67) and low posterior effective sample size (544, 258). For these two, 475814314053968768 and 3119591397430544512, the best-fit orbit gives M2 about 1.26 and 1.14 Msun, below 2 Msun, so they are weaker candidates.
- 5953500012917549824 sits exactly on the 80% bootstrap threshold.
- Posterior masses may be biased high: for Gaia BH1 the posterior M2 interval (9.20 to 12.75 Msun) excludes the published 8.69 Msun ([docs/PIPELINE_V2_1.md](docs/PIPELINE_V2_1.md), Validation). The posterior masses of the candidates may be biased high by a similar amount.
- Checked for novelty only for the first six stars: Gaia DR3/DR4 NSS tables, the DR4 black-hole list and SIMBAD (Harvard mirror; VizieR and CDS were down). Literature, X-ray and radio catalogues were not searched.
- Expected number of false strong leads from the false-positive budget: <= 0.84 at 95% upper limit across the whole list ([docs/false_positive_budget_results.md](docs/false_positive_budget_results.md)), with the caveats stated there.

## Status

Round 2 blind rerun: in progress. Next steps: score round 2, then spectroscopy. Version 2 of this list will follow the round-2 result.

Licence of this table: CC-BY-4.0 (see [LICENSE-DATA.md](LICENSE-DATA.md)).
