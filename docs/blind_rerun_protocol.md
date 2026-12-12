# Independent blind rerun - handoff protocol

Gate (POLICY.md section 4): **no external outreach of any kind until an independent blind rerun, on a separate software stack, by someone outside the loop, has passed.**
"Outside the loop" = not the CTO, not the Methods & Results Red-Teamer, not the Literature & Gap Auditor, and not the author of any file in this repository.
"Separate software stack" = the re-implementation shares **no code** with this repository (it may share the Gaia archive and generic numerical libraries).
Status of this document: protocol only. Nothing here has been executed by a third party yet.

## 0. Freeze (done by us, before the handoff; nothing may change afterwards)
1. Tag the code: git tag blind-rerun-<N> on the exact commit; record the tag's full SHA.
2. python make_manifest.py data   -> data/epoch_checksums.sha256 (SHA-256 of every raw epoch CSV) + data/env_snapshot.txt (git SHA, Python, PyTorch, CUDA, pip freeze, SHA-256 of every code file).
3. Publish (commit-reveal) the SHA-256 of our own result files BEFORE the rerunner reports: sha256sum data/results.csv data/vetted.csv data/candidates.csv > RESULT_HASHES.txt, signed/dated, and given to a neutral third party (Tada) - **not** to the rerunner.
4. Unblinded results (results.csv, vetted.csv, candidates.csv, any candidate source_id, the funnel counts, the pilot) stay private from the rerunner until step 5.

## 1. What the rerunner receives (the "blind bundle")
| item | content | note |
|---|---|---|
| raw epoch files | data/epoch/*.csv exactly as downloaded (EPOCH_ASTROMETRY and EPOCH_PARAMETERS_RVS_SINGLE, DATA_STRUCTURE=DATAMODEL_GAIA, FORMAT=csv) | plus data/epoch_checksums.sha256; the rerunner MUST run sha256sum -c before use. The rerunner may instead re-download from the Gaia archive with their own account and must report whether every hash matches |
| id list | one source_id per line, shuffled, plus **decoy ids** (section 3) | source_id are 64-bit integers (> 2^53): store as int64 / strings, never float |
| method specification | docs/method_spec.md - **NOT YET WRITTEN; required before any handoff** (to be written from the code by the Literature Auditor and reviewed by the Red-Teamer: equations and thresholds only, no code, no results) | see section 2 for the required content |
| crowding calibration | crowd_calibration.csv (24,577 clean DR4 stars binned by G; p99 thresholds) | data, not code |
| output schema | the CSV columns in section 4 | |
Not given: any file under pilot/ other than raw epochs, vetted.csv, funnel.txt, candidates.csv, validation_*.csv, the e-pileup diagnosis, the false-positive budget, or any statement about which stars are interesting.

## 2. What the method specification must pin down (so a rerun is possible without our code)
- Data selection per star: one row per FOV transit; per-CCD arrays obs_time_tcb (ns since J2010.0 TCB), scan_pos_angle (deg), centroid_pos_al, centroid_pos_error_al, used_by_agis_al, parallax_factor_al. CCD selection = used_by_agis_al, then a 3-sigma robust per-transit clip (|w - median| <= 3 sqrt(e^2 + MAD^2), MAD scaled 1.4826, only when >= 4 CCDs remain). FOV binning = inverse-variance weighted mean of CCD time and position; scan angle by **circular** weighted mean; at least 12 FOV transits.
- Time: REF = 2739.375 d between J2010.0 and J2017.5; DR4 t_periastron is relative to J2017.5; RV epochs obs_time_rv are in days from J2010.0.
- 1-D along-scan model with Thiele-Innes constants, 5 astrometric + 4 TI + RV (gamma, K sqrt(1-e^2) sin/cos omega) linear parameters profiled out; Kepler equation to machine precision; e capped at 0.97; period grid 20-12000 d, log-spaced.
- Fit: global search, then float64 polish with no ridge; the rerunner picks their own optimizer but must report the chi2 of their best orbit and its (P, e, Tp).
- Vetoes (names and numeric rules exactly as in vetting.py of the frozen tag, including the calibrated crowding table and the frequency-resolution alias rule |1/P - 1/P_s| < 0.5 / t_span for P_s in {1 yr, 0.5 yr, 1/3 yr, 0.25 yr, 62.97 d}).
- Mass inference: bias-corrected parallax (plx_fit - tentative_parallax_bias), mass function f_M = (a0/plx)^3 / P_yr^2, dark-companion M2 from M2^3/(M1+M2)^2 = f_M, M1 = FLAME mass, else GSP-Phot mass, else main-sequence M_G relation.
- Candidate rule: survivor of all vetoes, bootstrap-stable (>= 0.8), closed orbits M2_p50 in [2, 7] Msun and M2_min >= 1.4; unclosed orbits (P > data span) M2_min >= 2 Msun (lower bound only).
- Anything the specification leaves open is recorded by the rerunner as a free choice; a disagreement caused by a spec ambiguity is a spec bug, fixed in the spec and logged in docs/blind_rerun_log.md (never silently).

## 3. Blinding and controls (added by a person who is not the rerunner)
- Shuffle ids; do not tell the rerunner which stars are BH1 / BH3 / BHOI-123 / the pilot survivor. BH1, BH3, BHOI-123 and the unsolved high-RUWE control are included as **unlabelled** controls: BH1 and BH3 must be recovered (a0, P, f_M, M2 brackets), BHOI-123 must be rejected.
- Injection controls: take >= 30 real epoch-astrometry stars, inject Keplerian dark-companion signals with known (P, e, a0, i, omega, Omega, Tp) by modifying centroid_pos_al with the star's own scan angles and parallax factors (injector written by the neutral third party, not by us or the rerunner), including >= 5 injections at P within +-5% of 0.5 yr and >= 5 within +-10% of 1 yr (alias channel) and >= 5 with e >= 0.95. The third party keeps the truth table sealed (publish its SHA-256 first).
- Null controls: >= 30 real stars with RUWE < 1.2 and no NSS solution; every orbit-looking result there is a false positive and is counted.

## 4. What the rerunner returns (one CSV, sha256 reported by email/chat BEFORE the file is read by anyone)
source_id (int64), status, P, e, Tp (days rel. J2017.5), chi2, n_fov, a0, plx_fit, K_obs, omega, Omega_node, inc, is_unclosed, each veto as 0/1 (v_parallax, v_alias, v_scanangle, v_crowding, v_edge, v_spike, v_signif, v_triple, v_rv), a0 / f_M / M2 5-50-95 percentiles, ESS and the method used to get it, survivor (0/1), candidate (0/1), boot_frac, software versions, wall time. Free-text notes about every place the spec was ambiguous.

## 5. Unblinding and acceptance (all must hold; checked by the neutral third party with a script committed before the comparison)
1. Hash order: both result hashes (ours from step 0.3, theirs) are on record, then both files are opened.
2. Controls: BH1 and BH3 recovered (catalog P and a0 inside the rerunner's 90% intervals; M2 interval overlaps the published value); BHOI-123 vetoed; injected truth recovered within the reported 90% interval for >= 80% of non-alias injections, and the alias/e >= 0.95 injections rejected at the same rate +-binomial 95% CI by both stacks; null-control false-positive count <= ours + 1.
3. Per-star agreement on the real targets: identical survivor set; veto agreement >= 98% per veto; for every survivor and every star either side flags as candidate: P within the larger 1-sigma interval, a0 within 2 sigma, M2 90% intervals overlap, chi2 within 1% of ours or lower.
4. Every disagreement has a root cause written in docs/blind_rerun_log.md (code bug / spec ambiguity / numerical degeneracy). Stars whose period is unconstrained (flat chi2) are compared on chi2 and the veto outcome, not on P. Note: our own fits are not bit-reproducible across --batch-size (flat-chi2 stars change period between batch sizes 10 and 20, chi2 equal to <=1%); identical within any --cpu-workers count (verified).
5. If any criterion fails: fix, tag a new blind-rerun-<N+1>, and repeat with a **new** blind bundle (new shuffle, new injections). Passing requires a clean round.
6. Sign-off: signoff/BLIND_RERUN_SIGNOFF.md containing the tag SHA, both result hashes, the rerunner's name/affiliation and stack (language, libraries and versions), the acceptance script SHA-256, and the date. Without that file, no external outreach.

## 6. Hygiene
- Only public Gaia DR4 data and our own code are in the bundle. Nothing from SpaceX or any employer is used or shared (standing instruction), and no personal data.
- The rerunner's account / archive credentials are theirs; ours (GAIA_PASS) are never shared.
- Time stamps in this protocol are America/Los_Angeles.
