# Candidate list v1.0.1 (2026-12-14)

**These are candidates, not claims.** Each star passed the automated vetoes, the strong-lead rules and the manual alias and physicality checks of this pipeline (rules listed in [README.md](README.md)). No spectrum, independent orbit or follow-up observation exists for any of them.

A companion mass M2 from the Gaia astrometric orbit says the companion is massive. It does not say the companion is dark. For an evolved or massive primary, a luminous companion can hide in the primary's light.

**Round 2 of the independent blind rerun has been scored** ([docs/blind_rerun_2_results.md](docs/blind_rerun_2_results.md)): 5 of the 9 passed, and the rerun failed two of its pre-registered acceptance rules (injection recovery 67% < 80%; survivor set not identical). The list is therefore split into tiers. After the v1.0.1 checks ([docs/v101_checks.md](docs/v101_checks.md)) **only 5721956474857982080 and 4056610153216979328 remain tier A**: for both, no luminous main-sequence companion or main-sequence triple can reproduce the photocentre orbit, and M2 p16 stays above 2 Msun even after scaling the masses down by the Gaia BH1 bias.

Changes from v1.0.0: tiers from the round-2 result and from the v1.0.1 checks; independent round-2 masses; RV columns recomputed from the stored final fits (the v1.0.0 "K ratio" was a different quantity, see below); fit of the flagged-invalid RVs of HD 18352; luminous-companion (AMRF) triage; BH1-scaled masses and primary-mass sensitivity; crowding check for 4056610153216979328; best-fit companion mass; parallax columns renamed; RV status of stars whose epoch RVs are all flagged invalid corrected.

Machine-readable table with all columns: [candidates_v1.csv](candidates_v1.csv). Built by [scripts/build_candidates_v1.py](scripts/build_candidates_v1.py) from `interim_vet/final/stage3_merged.csv`, `interim_vet/out3/revet_<id>.json`, the final hunt database and the target table (SHA-256 in [DATA_MANIFEST.md](DATA_MANIFEST.md)) and the check outputs in [docs/v101_checks/](docs/v101_checks/); the script cross-checks every overlapping quantity. Public Gaia DR4 epoch data: [candidates/epoch/](candidates/epoch/).

Columns: **Tier (R2)** is the tier from the round-2 result: A passed round 2 unchanged; B passed only after a post-hoc sampler change or was rejected on a threshold it sat at in our run too; demoted means round 2 found M2 p16 near 1 Msun. **Tier now** applies the v1.0.1 checks: a tier-A star moves to B if a luminous main-sequence companion or triple can reproduce the orbit in any tested parameter combination, or if its BH1-scaled M2 p16 is below 2 Msun. M1 is the FLAME or GSP-Phot primary mass; the adopted uncertainty is 10% for FGK primaries and 25% for hot (Teff > 10,000 K) primaries, whose catalogue formal errors (1-2%) are model-internal and not realistic. P and e are best-fit values; "post" values are posterior medians. M2 best fit is the dark-companion mass of the best-fit orbit. M2 p16 / p50 / p84 is our posterior; **indep. M2** is the independent round-2 posterior (p50 and p84 were not reported for stars it rejected); **BH1-scaled** divides our posterior by 10.56/8.69 = 1.215 (our Gaia BH1 posterior median over the published mass), a conservative lower bound, since injections show no such bias (median recovered/true M2 1.005 for 35 recovered FP-budget injections, 1.01 for 12 in round 2). **K_obs/K_pred**: RV semi-amplitude fitted with P, e, Tp fixed to the stored final fit and omega_RV free, over the semi-amplitude predicted for a dark companion from the same fit. **Lum. MS / triple** is the number of tested parameter combinations (out of 24) in which a luminous main-sequence companion, or a main-sequence triple, reproduces the photocentre orbit (0/24: excluded). Boot is the fraction of 400 full-range bootstrap resamples with a period within 5% of the best period.

| Gaia DR4 source_id | tier (R2) | tier now | G | RUWE | M1 (Msun) | P fit (d) | e fit / post | a0 post (mas) | a0 sigma | M2 best fit | M2 p16 / p50 / p84 | indep. M2 p16 / p50 / p84 | BH1-scaled M2 p16 / p50 / p84 | boot | K_obs/K_pred | lum. MS / triple | primary |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 5721956474857982080 | A | A | 14.51 | 1.44 | 1.12 +- 10% (flame, evolved) | 44.24 | 0.51 / 0.50 | 0.355 | 12.4 | 10.53 | 9.31 / 11.20 / 14.15 | 9.50 / 11.66 / 15.55 | 7.66 / 9.21 / 11.64 | 100.0% | no valid RVs | 0/24 / 0/24 | no SIMBAD object |
| 4056610153216979328 | A | A | 15.51 | 1.69 | 0.79 +- 10% (flame) | 48.33 | 0.52 / 0.45 | 0.871 | 11.0 | 3.89 | 3.20 / 3.81 / 4.82 | 3.18 / 3.74 / 4.49 | 2.63 / 3.13 / 3.96 | 92.5% | no RVs | 0/24 / 0/24 | no SIMBAD object |
| 4104189869561306752 | A | B | 11.24 | 1.11 | 6.58 +- 25% (flame, evolved) | 74.50 | 0.43 / 0.44 | 0.129 | 9.8 | 2.35 | 2.18 / 2.50 / 2.89 | 2.15 / 2.47 / 2.84 | 1.79 / 2.06 / 2.38 | 84.5% | 1.49 | 19/24 / 24/24 | TYC 5702-1285-1 |
| 466229424522231296 | A | B | 6.78 | 1.24 | 9.98 +- 25% (flame, evolved) | 116.95 | 0.76 / 0.71 | 0.286 | 6.3 | 2.93 | 2.37 / 2.77 / 3.47 | 2.44 / 2.89 / 3.62 | 1.95 / 2.28 / 2.86 | 100.0% | 1.23 (flagged RVs) | 24/24 / 24/24 | HD 18352 (B1V) |
| 5977135497163587712 | B | B | 7.30 | 1.23 | 17.49 +- 25% (gspphot, evolved) | 84.24 | 0.82 / 0.84 | 0.327 | 5.4 | 7.43 | 6.78 / 8.23 / 10.94 | 6.93 / - / - | 5.58 / 6.77 / 9.00 | 100.0% | 1.53 | 5/24 / 20/24 | HD 154385 (B1Ib) |
| 5854501021078538496 | B | B | 6.78 | 1.08 | 30.34 +- 25% (gspphot, evolved) | 217.50 | 0.84 / 0.84 | 0.205 | 9.0 | 4.99 | 4.43 / 5.08 / 5.87 | 4.48 / 5.13 / 5.95 | 3.65 / 4.18 / 4.83 | 100.0% | 1.37 | 24/24 / 24/24 | HD 124314 (multiple O stars) |
| 475814314053968768 | demoted | demoted | 14.00 | 1.30 | 1.86 +- 10% (flame, evolved) | 132.77 | 0.68 / 0.95 | 0.532 | 5.5 | 1.26 | 2.59 / 3.57 / 4.98 | 1.13 / - / - | 2.13 / 2.93 / 4.10 | 100.0% | 1.21 | 0/24 / 6/24 | not checked |
| 5953500012917549824 | B | B | 15.98 | 1.48 | 0.89 +- 10% (flame) | 143.92 | 0.61 / 0.55 | 0.826 | 10.7 | 3.57 | 3.01 / 3.77 / 4.97 | 3.10 / - / - | 2.48 / 3.10 / 4.09 | 80.0% | no valid RVs | 0/24 / 0/24 | not checked |
| 3119591397430544512 | demoted | demoted | 11.33 | 1.12 | 3.88 +- 25% (flame, evolved) | 315.15 | 0.67 / 0.97 | 0.440 | 5.7 | 1.14 | 2.42 / 3.20 / 4.09 | 1.04 / - / - | 1.99 / 2.63 / 3.37 | 98.5% | 1.70 | 7/24 / 18/24 | not checked |

## Per-star notes and risks

### 5721956474857982080
- Tier (round 2): A (passed round 2 unchanged). Tier after the v1.0.1 checks: A.
- RA 126.517173, Dec -15.958133; BP-RP 0.965; G 14.507723; catalog parallax 0.6588 +- 0.0206 mas (re-vet fit 0.6932; final-DB fit 0.6292); 66 field-of-view transits over 1862.4 d.
- Best fit P 44.241 d, e 0.514, a0 0.3476 mas, M2 10.53 Msun. Posterior P 44.22 / 44.242 / 44.264 d, e 0.395 / 0.498 / 0.604, a0 0.331 / 0.355 / 0.388 mas, M2 9.307 / 11.196 / 14.147 Msun; posterior effective sample size 10487.6.
- Independent round 2: PASS; M2 p16 / p50 / p84 9.5 / 11.66 / 15.55 Msun.
- Mass checks: M1 1.124 Msun (flame), adopted uncertainty 10%; at M1 -/+ that, M2 (posterior a0 median) is 10.93 / 11.27 Msun. BH1-scaled M2 7.66 / 9.21 / 11.64 Msun. AMRF A = 2.012; luminous main-sequence companion fits in 0/24 and main-sequence triple in 0/24 parameter combinations.
- RV: 31 DR4 epoch RVs, all flagged invalid; not used by the pipeline.
- Risks: Top lead. No SIMBAD object within 5 arcsec; no DR3/DR4 two-body orbit; no DR4 source within 5 arcsec. P 44.24 d lies in the 42-51 d suspicious window but matches no alias peak. No usable RVs (all 31 DR4 epoch RVs flagged invalid) and no archival spectra found. A luminous main-sequence companion or main-sequence triple cannot reproduce the photocentre orbit (AMRF check).

### 4056610153216979328
- Tier (round 2): A (passed round 2 unchanged). Tier after the v1.0.1 checks: A.
- RA 268.538453, Dec -28.85766; BP-RP 1.672; G 15.507248; catalog parallax 2.0545 +- 0.0471 mas (re-vet fit 2.4352; final-DB fit 2.3836); 65 field-of-view transits over 1660.7 d.
- Best fit P 48.328 d, e 0.517, a0 0.8795 mas, M2 3.89 Msun. Posterior P 48.288 / 48.336 / 48.389 d, e 0.294 / 0.45 / 0.627, a0 0.805 / 0.871 / 0.963 mas, M2 3.196 / 3.805 / 4.815 Msun; posterior effective sample size 11298.3.
- Independent round 2: PASS; M2 p16 / p50 / p84 3.18 / 3.74 / 4.49 Msun.
- Mass checks: M1 0.787 Msun (flame), adopted uncertainty 10%; at M1 -/+ that, M2 (posterior a0 median) is 3.71 / 3.9 Msun. BH1-scaled M2 2.63 / 3.13 / 3.96 Msun. AMRF A = 1.4919; luminous main-sequence companion fits in 0/24 and main-sequence triple in 0/24 parameter combinations.
- RV: no epoch RVs (not tested).
- Risks: Crowded bulge field (RA 268.5, Dec -28.9). P 48.33 d lies in the 42-51 d suspicious window, 1.1 d from the 47.2 d alias peak. Bootstrap 92.5%. Fitted parallax 2.435 mas vs catalog 2.054 mas. No RVs. BP-RP 1.67 (red; DR4 epoch errors may be underestimated for red stars). Crowding check: DR4 lists 2 faint neighbours (dG 4.6-5.0) at 0.63 and 0.86 arcsec that fall inside the Gaia window on 83% and 59% of transits, plus neighbours at 3.45 and 3.59 arcsec (the latter with its own acceleration solution) outside the window; a static-blend model of all 17 neighbours within 3.7 arcsec does not reproduce the orbit (orbit still preferred by dchi2 834-1134, best period 48.32 d, a0 0.84-0.89 vs 0.88 mas), and the full naive photocentre pull is excluded by the data; an unconstrained fit with one free coefficient per neighbour (17 parameters, unphysical coefficients) still prefers an orbit (dchi2 189) but no longer picks 48 d uniquely (34.1 d and 48.4 d within dchi2 8). An unresolved neighbour closer than about 0.6 arcsec is not tested. A luminous main-sequence companion or triple cannot reproduce the photocentre orbit (AMRF check).

### 4104189869561306752
- Tier (round 2): A (passed round 2 unchanged). Tier after the v1.0.1 checks: B.
- RA 276.45433, Dec -14.919313; BP-RP 1.28; G 11.243178; catalog parallax 0.5736 +- 0.0129 mas (re-vet fit 0.6476; final-DB fit 0.5996); 85 field-of-view transits over 1819.1 d.
- Best fit P 74.496 d, e 0.433, a0 0.1225 mas, M2 2.35 Msun. Posterior P 74.242 / 74.378 / 74.493 d, e 0.358 / 0.436 / 0.526, a0 0.117 / 0.129 / 0.144 mas, M2 2.18 / 2.5 / 2.893 Msun; posterior effective sample size 15208.5.
- Independent round 2: PASS; M2 p16 / p50 / p84 2.15 / 2.47 / 2.84 Msun.
- Mass checks: M1 6.584 Msun (flame), adopted uncertainty 25%; at M1 -/+ that, M2 (posterior a0 median) is 2.11 / 2.86 Msun. BH1-scaled M2 1.79 / 2.06 / 2.38 Msun. AMRF A = 0.3067; luminous main-sequence companion fits in 19/24 and main-sequence triple in 24/24 parameter combinations.
- RV: 23 valid RVs; K_obs 42.7 +- 5.9 km/s vs K_pred 28.7 km/s from the stored fit (ratio 1.49); omega_RV differs from the astrometric omega by 44 deg; orbit beats a constant by dchi2 222.6 (free omega_RV) and 180.5 with the astrometric RV curve (chi2_pred 89.8 for 22 dof); passed the RV gate.
- Risks: Luminous-companion risk HIGH: M1 6.6 Msun B-type giant (Teff 15,000-17,500 K). AMRF check: a main-sequence companion of 3.4 Msun or more, about 2.8 mag fainter than the primary, or a main-sequence triple of 2.6 Msun or more, reproduces the photocentre orbit, so a luminous companion is not excluded. RV: K_obs/K_pred 1.49; a ratio above 1 is what a luminous companion diluting the photocentre orbit produces, but sin i, parallax or e errors also produce it. Bootstrap margin thin (84.5%). BH1-scaled M2 p16 1.79 Msun is below 2.

### 466229424522231296
- Tier (round 2): A (passed round 2 unchanged). Tier after the v1.0.1 checks: B.
- RA 44.947337, Dec 61.289943; BP-RP 0.318; G 6.778732; catalog parallax 1.1649 +- 0.0124 mas (re-vet fit 1.2023; final-DB fit 1.148); 113 field-of-view transits over 1818.1 d.
- Best fit P 116.955 d, e 0.764, a0 0.2998 mas, M2 2.93 Msun. Posterior P 116.797 / 116.957 / 117.114 d, e 0.561 / 0.713 / 0.869, a0 0.253 / 0.286 / 0.343 mas, M2 2.372 / 2.775 / 3.472 Msun; posterior effective sample size 15661.8.
- Independent round 2: PASS; M2 p16 / p50 / p84 2.44 / 2.89 / 3.62 Msun.
- Mass checks: M1 9.977 Msun (flame), adopted uncertainty 25%; at M1 -/+ that, M2 (posterior a0 median) is 2.33 / 3.18 Msun. BH1-scaled M2 1.95 / 2.28 / 2.86 Msun. AMRF A = 0.2361; luminous main-sequence companion fits in 24/24 and main-sequence triple in 24/24 parameter combinations.
- RV: 76 DR4 epoch RVs, all flagged invalid (reason 2); not used by the pipeline. Fit of the 76 flagged RVs (caveat: flagged invalid, median error 1.9 km/s): K 37.9 +- 1.2 km/s vs K_pred 30.9 (ratio 1.23), omega_RV within 9 deg of the astrometric omega, dchi2 vs constant 1032.7 (chi2 273.5 for 73 dof); free-period scan (e fixed at 0.764) peaks at 116.8 d (dchi2 1030.6; next peak 174.6 d, dchi2 588.0) vs astrometric P 116.955 d.
- Risks: Luminous-companion risk HIGH: HD 18352 (B1V in SIMBAD; FLAME radius 10.8 Rsun, logg 3.36), M1 about 10 Msun. AMRF check: a 3.05 Msun main-sequence star 4.4 mag fainter (1.8% of the light) reproduces the photocentre orbit, so a fainter B or late-B companion is not excluded. All 76 DR4 epoch RVs are flagged invalid; a fit to these flagged RVs (caveat: flagged invalid) gives an orbit at the astrometric period with K about 1.23 times the predicted value (see RV column), independent support for the orbit but not for a dark companion. BH1-scaled M2 p16 1.95 Msun is below 2.

### 5977135497163587712
- Tier (round 2): B (rejected in round 2 on posterior a0 sigma (3.40 < 5)). Tier after the v1.0.1 checks: B.
- RA 256.670782, Dec -36.077923; BP-RP 0.53; G 7.298662; catalog parallax 0.8883 +- 0.0168 mas (re-vet fit 0.9231; final-DB fit 0.8676); 69 field-of-view transits over 1826.8 d.
- Best fit P 84.239 d, e 0.822, a0 0.3023 mas, M2 7.43 Msun. Posterior P 84.22 / 84.24 / 84.26 d, e 0.786 / 0.838 / 0.899, a0 0.283 / 0.327 / 0.404 mas, M2 6.777 / 8.231 / 10.942 Msun; posterior effective sample size 3916.1.
- Independent round 2: REJECT posterior a0 sigma 3.40; M2 p16 / p50 / p84 6.93 / - / - Msun.
- Mass checks: M1 17.486 Msun (gspphot), adopted uncertainty 25%; at M1 -/+ that, M2 (posterior a0 median) is 6.96 / 9.33 Msun. BH1-scaled M2 5.58 / 6.77 / 9.0 Msun. AMRF A = 0.3629; luminous main-sequence companion fits in 5/24 and main-sequence triple in 20/24 parameter combinations.
- RV: 42 valid RVs; K_obs 62.7 +- 4.5 km/s vs K_pred 40.8 km/s from the stored fit (ratio 1.53); omega_RV differs from the astrometric omega by 62 deg; orbit beats a constant by dchi2 1833.0 (free omega_RV) and 786.0 with the astrometric RV curve (chi2_pred 1225.7 for 41 dof); passed the RV gate.
- Risks: Luminous-companion risk HIGH: HD 154385 (B1Ib supergiant), M1 17.5 Msun from GSP-Phot. RV scatter 13 km/s vs 2 km/s errors suggests pulsation or extra stars. The RV curve fitted with free omega_RV has K_obs/K_pred 1.53, but with the RV-curve shape fixed to the astrometric orbit the amplitude is only 0.63 of K_pred with chi2_pred 1225.7 for 41 dof, so the RV curve shape does not match the astrometric orbit well. AMRF check: a single main-sequence companion is excluded at the nominal values but allowed in 5 of 24 parameter combinations, and a main-sequence triple (inner pair of B stars, 10.5 Msun total, 2.9 mag fainter) reproduces the orbit.

### 5854501021078538496
- Tier (round 2): B (passed round 2 only after a post-hoc sampler swap; visual multiple (companion at 2.8 arcsec)). Tier after the v1.0.1 checks: B.
- RA 213.75665, Dec -61.706793; BP-RP 0.342; G 6.775284; catalog parallax 0.5469 +- 0.0093 mas (re-vet fit 0.6166; final-DB fit 0.5591); 177 field-of-view transits over 1869.2 d.
- Best fit P 217.501 d, e 0.839, a0 0.2021 mas, M2 4.99 Msun. Posterior P 217.287 / 217.502 / 217.754 d, e 0.815 / 0.841 / 0.874, a0 0.185 / 0.205 / 0.23 mas, M2 4.433 / 5.081 / 5.871 Msun; posterior effective sample size 1044.8.
- Independent round 2: PASS after sampler swap; M2 p16 / p50 / p84 4.48 / 5.13 / 5.95 Msun.
- Mass checks: M1 30.34 Msun (gspphot), adopted uncertainty 25%; at M1 -/+ that, M2 (posterior a0 median) is 4.23 / 5.83 Msun. BH1-scaled M2 3.65 / 4.18 / 4.83 Msun. AMRF A = 0.1506; luminous main-sequence companion fits in 24/24 and main-sequence triple in 24/24 parameter combinations.
- RV: 87 valid RVs; K_obs 40.9 +- 4.6 km/s vs K_pred 29.9 km/s from the stored fit (ratio 1.37); omega_RV differs from the astrometric omega by 22 deg; orbit beats a constant by dchi2 1340.8 (free omega_RV) and 1150.6 with the astrometric RV curve (chi2_pred 1419.7 for 86 dof); passed the RV gate.
- Risks: Luminous-companion risk HIGH: HD 124314, a known multiple O-star system (WDS 14150-6142, AB at 2.8 arcsec; O6V/O6IV; eRASS1 X-ray source; M1 30 Msun from GSP-Phot). Not novel. High eccentricity (e 0.84); FP-budget doc section 3 reports unreliable M2 intervals at high e. AMRF check: a 5.6 Msun main-sequence B star 4.7 mag fainter reproduces the photocentre orbit. DR4 also lists a neighbour at 0.23 arcsec (dG 6.1).

### 475814314053968768
- Tier (round 2): demoted (rejected in round 2 on mass (independent M2 p16 1.13 Msun); likely neutron star or white dwarf if dark). Tier after the v1.0.1 checks: demoted.
- RA 67.642044, Dec 63.150123; BP-RP 1.729; G 14.001707; catalog parallax 0.8613 +- 0.0146 mas (re-vet fit 0.9204; final-DB fit 0.8591); 104 field-of-view transits over 1742.2 d.
- Best fit P 132.77 d, e 0.676, a0 0.277 mas, M2 1.26 Msun. Posterior P 131.452 / 131.548 / 131.635 d, e 0.93 / 0.95 / 0.964, a0 0.443 / 0.532 / 0.638 mas, M2 2.591 / 3.566 / 4.984 Msun; posterior effective sample size 543.8.
- Independent round 2: REJECT mass gate; M2 p16 / p50 / p84 1.13 / - / - Msun.
- Mass checks: M1 1.859 Msun (flame), adopted uncertainty 10%; at M1 -/+ that, M2 (posterior a0 median) is 3.31 / 3.6 Msun. BH1-scaled M2 2.13 / 2.93 / 4.1 Msun. AMRF A = 0.9229; luminous main-sequence companion fits in 0/24 and main-sequence triple in 6/24 parameter combinations.
- RV: 46 valid RVs; K_obs 36.8 +- 16.9 km/s vs K_pred 30.3 km/s from the stored fit (ratio 1.21); omega_RV differs from the astrometric omega by 10 deg; orbit beats a constant by dchi2 67.7 (free omega_RV) and 63.6 with the astrometric RV curve (chi2_pred 690.2 for 45 dof); passed the RV gate.
- Risks: Demoted. Evolved primary (M1 1.86 Msun). Weakest on posterior a0 sigma (5.5). Posterior e (median 0.95, ESS 544) differs strongly from the best-fit e (0.68); the M2 interval comes from that high-e posterior, which the FP-budget doc (section 3) flags as unreliable. The best-fit orbit gives M2 about 1.26 Msun and the independent round-2 run gives M2 p16 1.13 Msun: if dark, more likely a neutron star or white dwarf. A luminous main-sequence companion cannot reproduce the orbit at the best fit (AMRF), but a triple can.

### 5953500012917549824
- Tier (round 2): B (rejected in round 2 on bootstrap (0.78 < 0.80)). Tier after the v1.0.1 checks: B.
- RA 259.17329, Dec -43.789279; BP-RP 1.401; G 15.98199; catalog parallax 1.0681 +- 0.0477 mas (re-vet fit 1.1239; final-DB fit 1.0698); 51 field-of-view transits over 1690.0 d.
- Best fit P 143.921 d, e 0.615, a0 0.7954 mas, M2 3.57 Msun. Posterior P 143.113 / 143.743 / 144.358 d, e 0.348 / 0.548 / 0.759, a0 0.756 / 0.826 / 0.91 mas, M2 3.014 / 3.772 / 4.967 Msun; posterior effective sample size 15216.6.
- Independent round 2: REJECT bootstrap 0.78; M2 p16 / p50 / p84 3.1 / - / - Msun.
- Mass checks: M1 0.891 Msun (flame), adopted uncertainty 10%; at M1 -/+ that, M2 (posterior a0 median) is 3.76 / 3.97 Msun. BH1-scaled M2 2.48 / 3.1 / 4.09 Msun. AMRF A = 1.421; luminous main-sequence companion fits in 0/24 and main-sequence triple in 0/24 parameter combinations.
- RV: 1 DR4 epoch RV, flagged invalid (reason 2048); not used by the pipeline.
- Risks: Faint (G 16.0) dwarf primary, M1 0.89 Msun; a 3 Msun main-sequence companion would be far brighter than the primary, and the AMRF check excludes a luminous main-sequence companion or triple in all 24 parameter combinations. Bootstrap exactly 80.0% (threshold; round 2 got 0.78), RUWE 1.48, no valid RVs (1 DR4 epoch RV, flagged invalid), P 143.9 d is 1.5% from 0.4 yr. Three DR4 neighbours of similar brightness at 2.21 (dG -0.32), 2.46 and 2.96 arcsec, outside the Gaia window; a PSF-wing blend model does not reproduce the orbit (dchi2 of the orbit 479 with blend terms).

### 3119591397430544512
- Tier (round 2): demoted (rejected in round 2 on mass (independent M2 p16 1.04 Msun); likely neutron star or white dwarf if dark). Tier after the v1.0.1 checks: demoted.
- RA 99.196018, Dec -0.401287; BP-RP 0.713; G 11.332413; catalog parallax 0.5238 +- 0.0121 mas (re-vet fit 0.5847; final-DB fit 0.5239); 118 field-of-view transits over 1734.7 d.
- Best fit P 315.15 d, e 0.666, a0 0.2052 mas, M2 1.14 Msun. Posterior P 313.951 / 315.768 / 317.53 d, e 0.958 / 0.966 / 0.969, a0 0.362 / 0.44 / 0.517 mas, M2 2.419 / 3.199 / 4.094 Msun; posterior effective sample size 258.1.
- Independent round 2: REJECT mass gate; M2 p16 / p50 / p84 1.04 / - / - Msun.
- Mass checks: M1 3.884 Msun (flame), adopted uncertainty 25%; at M1 -/+ that, M2 (posterior a0 median) is 2.59 / 3.39 Msun. BH1-scaled M2 1.99 / 2.63 / 3.37 Msun. AMRF A = 0.5282; luminous main-sequence companion fits in 7/24 and main-sequence triple in 18/24 parameter combinations.
- RV: 67 valid RVs; K_obs 28.8 +- 9.0 km/s vs K_pred 16.9 km/s from the stored fit (ratio 1.70); omega_RV differs from the astrometric omega by 15 deg; orbit beats a constant by dchi2 44.8 (free omega_RV) and 36.7 with the astrometric RV curve (chi2_pred 254.1 for 66 dof); passed the RV gate.
- Risks: Demoted. M2 (2.4-4.1 Msun posterior) is below the primary's 3.9 Msun. Posterior e (median 0.97, ESS 258) differs strongly from the best-fit e (0.67); the M2 interval comes from that high-e posterior. The best-fit orbit gives M2 about 1.14 Msun and the independent round-2 run gives M2 p16 1.04 Msun: if dark, more likely a neutron star or white dwarf. AMRF check: at the best fit a 1.17 Msun main-sequence companion reproduces the orbit, so a luminous companion is not excluded. Needs a spectrum.

## Overall assessment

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
