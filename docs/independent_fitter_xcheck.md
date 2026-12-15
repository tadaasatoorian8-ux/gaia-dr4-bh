# Independent orbit-fitter cross-check (harv) of the Gaia DR4 dark-companion candidates

Date: 2026-12-14 (PT). Work dir: /workspace/gaia-dr4-bh-xcheck/ (repo left untouched, nothing committed or pushed).

## Fitter
- **harv 0.2.0** (Price-Whelan, arXiv:2611.35085), public on PyPI (https://pypi.org/project/harv/) and GitHub (https://github.com/adrn/harv). Independently written; not our code.
- Procedure per star: harv Fourier periodogram (10-4000 d; BH3 10-12000 d) -> peak-informed interim period prior -> rejection sampling, 3,000,000 prior draws, top 128 -> BFGS refinement -> NUTS MCMC in harv's NumpyroSampler (3 chains, 250 warmup + 400 samples). Only the flat-e variant (Uniform(0, 0.97), matching our e cap) was run; harv's default half-normal e prior was not run (time).
- Data: the same FOV-transit-binned epoch astrometry as our pipeline (binning re-implemented in numpy). Period search and linear-parameter marginalisation are harv's own.
- Mass: M2 from the dark-companion mass function using the fitted parallax minus the per-star tentative_parallax_bias (as our pipeline does), M1 from candidates_v1.csv with 10% scatter. Error inflation s2 = max(1, chi2/(N-12)) as in our pipeline.
- Percentiles are p16/p50/p84. "delta/sigma" = |median difference| / sqrt(sigma_ours^2 + sigma_harv^2), sigma = (p84-p16)/2.

## Controls
| control | harv P (d) | harv e | harv a0 (mas) | harv M2 | published |
|---|---|---|---|---|---|
| Gaia BH1 | 185.31 / 185.44 / 185.56 | 0.45 / 0.50 / 0.55 | 2.661 / 2.758 / 2.855 | 9.49 / 10.41 / 11.43 | P 185.6, e 0.45, M2 9.6 (El-Badry 2023); repo catalogue value 8.69 |
| Gaia BH3 | 4046.7 / 4146.1 / 4248.1 | 0.72 / 0.73 / 0.73 | 26.41 / 26.93 / 27.45 | 31.30 / 31.92 / 32.59 | P 4253, e 0.73, M2 32.7 (Gaia Collab 2024); DR4 nss P 4142.9 |
- **BH1 period is recovered; its mass is overestimated.** 8.69 lies below harv's p05 (9.00). The median 10.41 is +8% above 9.6 and +20% above 8.69, the same direction and size as our pipeline (10.56). Without the parallax-bias correction harv gives 10.14 / 11.13 / 12.23. So the BH1 upward mass bias is shared by an independent fitter run on astrometry alone; it is not specific to our code.
- **BH3 is recovered.** P agrees with the DR4 nss value 4142.9 (below the 4253 d Gaia Collaboration value, which our pipeline also did not reproduce exactly). M2 31.92 is about 2.5% below 32.7 and 2.6% above the repo catalogue 31.1; 32.7 is just above p84 (32.59). Without the bias correction: 33.83 / 34.52 / 35.26.
- Caveat on both controls: they were fitted from **astrometry only**. The published BH1 mass comes from joint RV + astrometry. Both controls had usable RVs in our pipeline; the candidates mostly do not.

## Per-star comparison (ours vs harv)
| star | P d (ours p16/50/84) | P d (harv) | e ours | e harv | a0 mas ours | a0 mas harv | M2 ours | M2 harv | harv M2 p05 | harv P(M2>=2) | flags (>1 sigma, median diff / combined sigma) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| A1 5721956474857982080 | 44.22 / 44.24 / 44.26 | 44.22 / 44.24 / 44.26 | 0.40 / 0.50 / 0.60 | 0.40 / 0.50 / 0.60 | 0.331 / 0.355 / 0.388 | 0.324 / 0.345 / 0.373 | 9.31 / 11.20 / 14.15 | 8.80 / 10.40 / 12.78 | 7.89 | 1.000 | agree |
| A2 4056610153216979328 | 48.29 / 48.34 / 48.39 | 48.29 / 48.33 / 48.38 | 0.29 / 0.45 / 0.63 | 0.32 / 0.50 / 0.71 | 0.805 / 0.871 / 0.963 | 0.799 / 0.874 / 0.992 | 3.20 / 3.81 / 4.82 | 3.17 / 3.87 / 5.15 | 2.86 | 1.000 | agree |
| 4104189869561306752 | 74.24 / 74.38 / 74.49 | 74.60 / 74.96 / 75.32 | 0.36 / 0.44 / 0.53 | 0.08 / 0.26 / 0.57 | 0.117 / 0.129 / 0.144 | 0.115 / 0.129 / 0.151 | 2.18 / 2.50 / 2.89 | 2.11 / 2.49 / 3.12 | 1.94 | 0.919 | P 1.5 |
| 466229424522231296 (HD 18352) | 116.80 / 116.96 / 117.11 | 116.82 / 116.97 / 117.13 | 0.56 / 0.71 / 0.87 | 0.63 / 0.80 / 0.93 | 0.253 / 0.286 / 0.343 | 0.260 / 0.307 / 0.369 | 2.37 / 2.77 / 3.47 | 2.47 / 2.99 / 3.78 | 2.25 | 0.992 | agree |
| 5854501021078538496 | 217.29 / 217.50 / 217.75 | 220.98 / 221.80 / 222.62 | 0.81 / 0.84 / 0.87 | 0.29 / 0.41 / 0.53 | 0.185 / 0.205 / 0.230 | 0.130 / 0.142 / 0.155 | 4.43 / 5.08 / 5.87 | 2.97 / 3.34 / 3.75 | 2.74 | 1.000 | P 5.0, e 3.5, a0 2.4, M2 2.1 |
| 5953500012917549824 | 143.11 / 143.74 / 144.36 | 143.21 / 143.81 / 144.39 | 0.35 / 0.55 / 0.76 | 0.41 / 0.64 / 0.87 | 0.756 / 0.826 / 0.910 | 0.748 / 0.820 / 0.937 | 3.01 / 3.77 / 4.97 | 2.99 / 3.80 / 5.49 | 2.64 | 1.000 | agree |
| 5977135497163587712 | 84.22 / 84.24 / 84.26 | 84.12 / 84.25 / 84.39 | 0.79 / 0.84 / 0.90 | 0.60 / 0.72 / 0.83 | 0.283 / 0.327 / 0.404 | 0.231 / 0.270 / 0.323 | 6.78 / 8.23 / 10.94 | 5.25 / 6.42 / 8.13 | 4.75 | 1.000 | agree |
| 475814314053968768 | 131.45 / 131.55 / 131.63 | 132.98 / 133.27 / 133.60 | 0.93 / 0.95 / 0.96 | 0.20 / 0.36 / 0.50 | 0.443 / 0.532 / 0.638 | 0.214 / 0.233 / 0.254 | 2.59 / 3.57 / 4.98 | 0.89 / 1.01 / 1.15 | 0.81 | 0.000 | P 5.4, e 3.9, a0 3.0, M2 2.1 |
| 3119591397430544512 | 313.95 / 315.77 / 317.53 | 313.91 / 316.26 / 318.58 | 0.96 / 0.97 / 0.97 | 0.61 / 0.78 / 0.92 | 0.362 / 0.440 / 0.517 | 0.186 / 0.229 / 0.296 | 2.42 / 3.20 / 4.09 | 1.00 / 1.29 / 1.77 | 0.85 | 0.108 | e 1.2, a0 2.2, M2 2.1 |
| Gaia BH1 (control) | - | 185.31 / 185.44 / 185.56 | - | 0.45 / 0.50 / 0.55 | - | 2.661 / 2.758 / 2.855 | - | 9.49 / 10.41 / 11.43 | 9.00 | 1.000 | agree |
| Gaia BH3 (control) | - | 4046.70 / 4146.07 / 4248.09 | - | 0.72 / 0.73 / 0.73 | - | 26.406 / 26.931 / 27.452 | - | 31.30 / 31.92 / 32.59 | 30.82 | 1.000 | agree |

Notes on flagged rows:
- **5854 (P 217.5)**: real disagreement. harv prefers P 221.8 d, e 0.41, a0 0.142 mas and M2 3.34 (ours: 217.5, 0.84, 0.205, 5.08). harv's Fourier periodogram ranks 220.8 d above 217.6 d. M2 still >= 2 at p16 (2.97) and p05 (2.74), but the orbit solution itself is not reproduced.
- **4758 (demoted)**: harv finds P 133.3 d, e 0.36, a0 0.233 vs ours 131.5 d, e 0.95, a0 0.53. harv M2 0.89 / 1.01 / 1.15, P(M2>=2) = 0. Confirms demotion.
- **3119 (demoted)**: period agrees, but harv gives lower e (0.78 vs 0.97) and a0 (0.229 vs 0.440). harv M2 1.00 / 1.29 / 1.77, p05 0.85, P(M2>=2) = 0.11. Confirms demotion.
- **4104**: small P offset (74.96 vs 74.38, 1.5 sigma) and lower, less certain e (0.27 vs 0.44). a0 and M2 agree; harv M2 p16 2.11 >= 2, p05 1.94 < 2, P(M2>=2) = 0.92.
- 5977 agrees within 1 sigma on all four, though harv's medians are lower (e 0.72 vs 0.84, M2 6.42 vs 8.23).

## Parallax and M2 for the tier-A stars
Parallax values (mas):
| star | raw harv fit p16/50/84 | our revet fit | our final-DB fit | catalog | bias correction |
|---|---|---|---|---|---|
| A1 5721956474857982080 | 0.6095 / 0.6273 / 0.6460 | 0.6932 | 0.6292 | 0.6588 | -0.064055 |
| A2 4056610153216979328 | 2.3082 / 2.3751 / 2.4458 | 2.4352 | 2.3836 | 2.0545 | -0.051675 |
- **A2**: harv's raw parallax (2.375) matches our final-DB fitted parallax (2.384), not the catalog value (2.0545). So harv does not differ from our fit; both differ from the catalog by about 0.3 mas (about 16%). The M2 values above use the fitted parallax.
  - Corrected harv M2: p05 / p16 / p50 / p84 = 2.86 / 3.20 / 3.85 / 5.21. **Above 2 at both p16 and p05.** P(M2>=2) = 1.0.
  - If the catalog parallax were forced instead (with bias correction), M2 would be 3.88 / 4.35 / 5.36 / 7.30: higher, not lower. The larger fitted parallax lowers M2, so the fitted value is the conservative choice.
- **A1**: harv raw 0.627 agrees with our final-DB fit 0.629. Corrected harv M2 p05 / p16 / p50 / p84 = 7.89 / 8.80 / 10.50 / 12.77 (the table shows 8.80 / 10.40 / 12.78 with a different random draw of M1). **Far above 2.** With the catalog parallax (bias-corrected): 7.25 / 7.98 / 9.32 / 11.31.

## Verdict
- **A1 5721 (44.2 d): survives.** Every parameter agrees within 0.3 sigma. harv M2 8.80 / 10.40 / 12.78 vs ours 9.31 / 11.20 / 14.15; p16 well above 2. harv shares the BH1-style upward bias, so a corrected mass is roughly 8-9 Msun, still black-hole range.
- **A2 4056 (48.3 d): survives the fit cross-check.** Agreement within 0.2 sigma. harv M2 3.17 / 3.87 / 5.15 vs ours 3.20 / 3.81 / 4.82; above 2 at p16 and p05. But if the ~20% BH1 mass bias applies, the median falls to about 3.1, still above 2. Crowding and the 42-51 d alias window are not addressed by this check.
- Other stars:
  - HD 18352, 5953: agree; harv M2 p16 >= 2.
  - 4104: M2 agrees, p16 2.11 >= 2, but p05 1.94 and a 1.5-sigma P offset.
  - 5977: agrees; harv gives lower M2 (p16 5.25).
  - 5854: **disagrees** in P, e, a0 and M2 (2.1-5.0 sigma); harv still gives M2 p16 2.97.
  - 4758 and 3119: harv M2 below 2, consistent with demotion.
- Limitations:
  - Same input data binning and same parallax-bias and error-inflation conventions as our pipeline, so shared systematics in those steps would not show up.
  - Astrometry only, no RVs.
  - Only one eccentricity prior was run.
  - Single seed, short chains (rhat about 1.00 for all, so sampling converged).

## Failures during the run
- Several fits failed with JAX/LLVM "Cannot allocate memory" errors. The cause was memory-map exhaustion and memory pressure from parallel runs on the 15 GB box, not bad data. All were rerun one at a time and finished. The BFGS step was also trimmed (top 12 starts, 4 passes, no second optimisation) for the later serial runs.
- The rejection-sampling prior had to be periodogram-informed, because plain rejection sampling over 10-4000 d was under-resolved.
