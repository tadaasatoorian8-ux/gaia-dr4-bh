# False-positive budget: null controls + injection recovery (box CPU, 2026-12-14)

Supersedes the 91-star pilot budget in docs/false_positive_budget.md. Pipeline = the frozen hunt code (interim_vet/code/gpu_fit.py a0a53387..., vetting.py 448059fd..., crowd_calibration.csv) driven end to end by fpb/pipeline.py:
fit (2500-point 20-12000 d grid, top-48 float64 rescoring, refine) -> vetting.stage1 -> vetting.vet stage 2 (posterior, v_signif / v_triple / v_rv / v_ess) -> the strong-lead gates of interim_vet/revet2.py
(posterior a0 sigma >= 5, M2 p16 >= 2, ESS >= 200, RV test, competing periods with dchi2 < 10, 400-resample 10-4000 d bootstrap >= 80% within +-5%).
Gates run cheapest first and stop at the first failure (same verdict, fewer computations). The bootstrap scan runs in float32 as on the PC GPU and stops once > 20% of resamples have missed. Box CPU only; the PC was not touched.
The manual alias rule (list of spurious periods) is NOT part of the automated verdict: a "strong" result below is the automated verdict before that manual rule.

## 1. Null controls
| set | n | what | stage-1 pass | stage-2 survivors | strong (all gates) |
|---|---|---|---|---|---|
| A. quiet nulls | 467 | real DR4 stars, RUWE < 1.2, parallax_over_error > 5, G 9.4-15.8, in none of the NSS / orbit / contaminant tables (incl. nss_acceleration_astro, nss_non_linear_spectro), 13 random HEALPix-6 cells; epoch astrometry + RV rows from the CDN golden sample | 2 (0.43%) | 0 | 0 |
| B. scrambled hunt targets | 420 | random real hunt targets (acceleration-solution stars; median RUWE 1.37, median G 14.2); the 5-parameter residuals permuted across FOV transits (times, scan angles, parallax factors, errors and the 5p solution unchanged), which destroys any coherent orbit or acceleration signal and keeps the noise amplitude and outliers | 0 | 0 | 0 |
| A+B | 887 | | 2 | 0 | 0 |

Both stage-1 passers in A (P 150.8 d, a0 sigma 9.9; P 281.1 d, a0 sigma 8.6) were removed by v_triple in stage 2. Every other null fit was removed in stage 1 (v_spike 876/887, v_edge 788, v_alias 212, v_crowding 84, v_scanangle 89, v_parallax 14).
For comparison the real hunt passed 55,878 of 224,756 stars through stage 1 (24.9%) and 8,160 through stage 2 (3.6%).
Epoch data was sufficient (887 stars, 2 sets), so no extra scrambling beyond set B was needed.

**False-pass rates (Clopper-Pearson, one-sided 95% upper limits)**
- Strong lead (all gates): 0 / 887, UL 0.34% (A alone 0/467: 0.64%; B alone 0/420: 0.71%).
- Stage-2 survivor: 0 / 887, UL 0.34%.
- Stage-1 pass: 2 / 887 (0.23%), UL 0.71%.
A direct count cannot certify the budget: bounding the expected number of false strong leads below 9 over 224,756 stars by counting alone needs about 75,000 null stars with zero passes (and 673,000 for below 1). Direct UL: 0.34% x 224,756 = 758 false strong leads, which says nothing about 9.

**Factorized bound (the number to use).** E[false strong] <= N x P(false star survives stage 2) x P(strong gates | stage-2 survivor).
P(survive stage 2 | no orbit) <= 0.34% (95% UL above). P(strong gates | stage-2 survivor) <= 9 / 8,160 = 0.110% in the real hunt (9 strong among 8,160 stage-2 survivors, which includes true signals, so this is an upper bound for false survivors; the bootstrap, M2 p16 and competing-period gates are not independently measured on nulls because no null reached them).
=> **E[false strong leads] <= 224,756 x 0.0034 x 0.00110 = 0.84 (95% UL); point estimate 0.** Against 9 survivors that is at most ~9% of the list.
Caveats: (i) the second factor is borrowed from the real run, not measured on nulls; (ii) the nulls are quiet or scrambled stars, so correlated systematics (crowded fields, scan-law beats) that survive scrambling are not represented; (iii) the real stage-2 rate (3.6%) is above the null UL (0.34%), consistent with real signal or with noise structure the nulls do not reproduce.

### Alias-killed periods (Stage 3 list: 27.1, 34.2, 42.5, 45.6, 47.2, 52.5-55, 96.3, 98.5 d)
Windows: +-1 d (96.3 and 98.5 d: +-2%; 52.5-55 d: 51.5-56 d). Null best-fit periods fall in these windows 2.5-3x more often than a uniform-in-ln P expectation:
| window | A (467) fits / expected | B (420) fits / expected | passed stage 1 |
|---|---|---|---|
| 27.1 | 20 / 5.4 | 26 / 4.8 | 0 |
| 34.2 | 13 / 4.3 | 12 / 3.8 | 0 |
| 42.5 | 11 / 3.4 | 3 / 3.1 | 0 |
| 45.6 | 16 / 3.2 | 7 / 2.9 | 0 |
| 47.2 | 12 / 3.1 | 5 / 2.8 | 0 |
| 52.5-55 | 20 / 6.1 | 15 / 5.5 | 0 |
| 96.3 | 6 / 2.9 | 5 / 2.6 | 0 |
| 98.5 | 3 / 2.9 | 6 / 2.6 | 0 |
| all 8 | 92 / 31.4 | 76 / 28.2 | 0 |
Of the 168 null fits in these windows, 0 passed stage 1: all 168 carry v_spike (24 of the A fits also v_alias). So the spurious-period excess is real in signal-free stars (this supports the manual alias list), and the false passes in these windows are zero, i.e. the 14 alias-killed Stage 3 stars would also have been caught by the automated vetoes in the null population. The windows are empirical (the hunt's own spurious-period list), not independently derived.

## 2. Injection recovery (130 injections)
Injector: fpb/inject_lib.py, written separately from the hunt code (its own Halley Kepler solver, Thiele-Innes convention of the spec, per-CCD along-scan shift using each CCD's own scan angle and time; RV curve added to the host's real RVs). Hosts: 130 distinct real null-control stars (set A, G 9.4-15.8), fresh ids, seed 5150. Classes: 100 general (P log-uniform 10-2000 d, e uniform 0-0.9, M2 log-uniform 1.5-20 Msun), 10 near 0.5 yr (P = 182.6 x U(0.95,1.05), 5 more general ones fall in 173-192 d), 10 near 1 yr (365.25 x U(0.9,1.1)), 10 with e in 0.95-0.98 (P 30-1500 d, M2 2-20). Counted as recovered = automated verdict "strong" and best-fit P within 5% of truth.

| class | n | recovered | main losses |
|---|---|---|---|
| general | 100 | 33 | stage-2 not run (posterior crash) 13, v_signif 12, M2 p16 < 2 11 (mostly true M2 < 2.5), v_alias 10, v_ess 9, v_edge 6, bootstrap 2, crowding 2, scan angle 1, spike 1 |
| near 0.5 yr | 10 | 1 | v_alias 9 (the 1 pass: P 176.0 d, 23 RVs, RV-rescued, as designed) |
| near 1 yr | 10 | 0 | v_alias 7, v_parallax 3 |
| e >= 0.95 | 10 | 1 | v_edge 7, v_alias 1, M2 p16 < 2 1 (the 1 pass was fitted at e = 0.83, truth 0.956, and its M2 p16-p84 2.3-5.0 excludes the true 7.5) |

Completeness of the general class (strong and P within 5%; 95% Clopper-Pearson):
- vs P: 10-22 d 0/6 (0-46%); 22-50 d 8/17 (47%, 23-72%); 50-100 d 5/17 (29%, 10-56%); 100-300 d 8/26 (31%, 14-52%); 300-1000 d 8/19 (42%, 20-67%); 1000-2000 d 4/15 (27%, 8-55%).
- vs e: 0-0.3 9/27 (33%); 0.3-0.6 13/36 (36%); 0.6-0.9 11/37 (30%).
- vs M2: 1.5-2.5 4/24 (17%); 2.5-4 7/16 (44%); 4-7 11/25 (44%); 7-12 6/21 (29%); 12-20 5/14 (36%).
- vs a0: 0.1-0.2 mas 1/7; 0.2-0.4 3/15; 0.4-1 12/31; 1-3 11/26; > 3 6/20.
- Overall 33/100 (33%); on the subset where recovery is physically possible (true M2 >= 2.5, 22 <= P <= 1700 d, a0 >= 0.2 mas) 27/66 (41%). In that subset the losses are v_signif 10, posterior crash 9, v_ess 7, v_alias 5, v_edge 5, crowding 1, bootstrap 1, M2 p16 1.
- No injection with true M2 < 2 passed as a strong lead (0 low-mass false passes), and no strong result had a wrong period.
- The true M2 lies inside the reported p16-p84 interval for 19 of the 33 recovered general injections (it is a 68% interval, so ~22 expected).

Completeness is low and flat: the pipeline misses about 60% of detectable injected dark companions, mostly through stage-2 behaviour (posterior sampler failures and v_signif) and not through the astrometric signal.

## 3. Findings that affect the hunt
1. **Posterior sampler crash.** gpu_fit.posterior raises IndexError ("list index out of range", chi2_batch receives an empty proposal) for 13 of 130 injections (10%) and for 29 real stars in final_vet/vetted.csv (post_error column; a0 sigma 6.5-45, all stage-1 survivors). Stage 2 was therefore skipped silently for them. Re-run with the identical pipeline and posterior seeds retried (seed+1..+5): 23 ran on the first seed (crash not reproduced), 6 needed 1-4 retries; **0 of 29 is a strong lead** (fpb/res_posterr.jsonl; failures: v_signif / v_ess / v_rv / v_triple / M2 p16 < 2). Nothing is lost for the 9-survivor list, but the crash costs completeness.
2. **ESS gate.** 18 of 130 injections fail v_ess (ESS < 200 after 24 rounds), 9 in the detectable subset.
3. **High-e bias.** e >= 0.95 injections are mostly removed by v_edge; the single survivor was fitted at e = 0.83 with M2 underestimated (true 7.5, p16-p84 2.3-5.0), so M2 intervals for high-e systems are not reliable.
4. **Round-1 miss (4083587794508476871, P 60 d, e 0.6, M2 3.5)** was a host selection error, not a sensitivity failure. The pipeline recovered the orbit (P 60.02 d, e 0.621, a0 sigma 10.6, K_obs/K_pred 0.95, 33 RVs) and then vetoed it with v_crowding: the host star (real source 4083587770411968256, G 11.16) has ipd_gof_harmonic_amplitude 1.045 against the calibrated p99 of 0.831 for its G bin. Round-1 hosts were screened on ipd_frac_multi_peak only. The fit also sat 0.73 d from the 60.75 d spurious-period list entry (informational flag). The injection was effectively on a host that the pipeline would have rejected anyway; the rerunner and the original pipeline rejecting it are consistent. Round-2 hosts are screened on every metadata veto (crowding p99, scan angle, EB, LPV).

## 4. Verdict on the FP gate
- Direct null counting: 0 / 887 strong, UL 0.34% -> cannot show the budget by itself (needs ~75,000 nulls).
- Factorized bound: E[false strong leads over 224,756 stars] <= 0.84 (95% UL), point estimate 0, versus 9 survivors. **This meets "well below 9" under the stated assumptions** (conditional probability of passing the strong gates taken from the real run; null populations quiet or scrambled).
- Not shown: the false-positive rate of the bootstrap / M2 p16 / competing-period gates on nulls (no null reached them); correlated systematics; the quality of vetting for evolved primaries (v_triple is not applied to them, and none of the 9 are ruled out as luminous companions without spectra).
- Recommendation: the FP gate passes for "internal leads -> blind round 2 -> spectra", with the factorized bound and its caveats written into the paper; do not quote a population false-positive rate.

## 5. Provenance (all in fpb/)
select_nulls.py (null selection, seed 91214, TAP), make_fpb_sets.py (injection design, seed 5150, null/injection pickles; withheld from v1.0.1 until the blind reruns are scored, see docs/blind_rerun_2_commitment.txt), make_scr_set.py (scrambles, seed 20261214), inject_lib.py (injector), pipeline.py (pipeline driver), run_set.py (7-process runner), analyze.py (statistics), rerun_posterr.py; results in res_nulls.jsonl, res_scr.jsonl, res_inj.jsonl, res_posterr.jsonl, inj_truth_fpb.json, inj_joined.csv, fpb_summary.json. Epoch data for the nulls came from the ESA CDN (fpb/nulldata, not committed).
