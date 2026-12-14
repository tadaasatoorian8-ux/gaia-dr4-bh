# Gaia DR4 dark-companion orbit search: independent blind rerun, round 1 (blind-rerun-1)

You are the independent rerunner. Reimplement the method in method_spec.md from scratch in your own code. No code from the original pipeline
is provided, and you must not look for it. Then run it on every id in target_list.txt and return the deliverable below.

## Contents
| file | what |
|---|---|
| method_spec.md | complete method: data access, binning, model, search grid, posterior, masses, vetoes, gates, verdict |
| target_list.txt | 56 Gaia DR4 source_ids, one per line, in random order. Store them as int64 or strings, never as float |
| targets_meta.csv | per-star metadata columns needed by the spec (parallax, acceleration-solution parallax, G, IPD crowding stats, FLAME/GSP-Phot masses, ...) |
| crowd_calibration.csv | G-binned 99th-percentile crowding thresholds used by the v_crowding veto (data, not code) |
| epoch/astro_<id>.csv, epoch/rv_<id>.csv | Gaia DR4 EPOCH_ASTROMETRY and EPOCH_PARAMETERS_RVS_SINGLE rows for every listed id (CDN column set) |
| SHA256SUMS | SHA-256 of every file above. Run sha256sum -c SHA256SUMS first |

## Rules
1. Every star is supplied as files. Some ids are real Gaia DR4 sources, and some are synthetic test stars with a planted signal. Synthetic
   stars exist only in these files.
2. For every id, also fetch the epoch data yourself from the public archive (method_spec.md, sections 1.2 and 1.3) and compare it with the
   supplied files value by value (the text formatting may differ). Report per id: archive_match = 1 (identical values), 0 (different values) or
   NA (id not found in the archive). Fit every id from the supplied files.
3. Do not try to work out what any star is before you submit your results. That means no SIMBAD, VizieR, literature or NSS/orbit catalog
   lookups, no cone searches around a star's position, and no attempt to find the real star behind a synthetic one. Treat every id the same way.
4. Where the spec leaves a choice open, make it, then write it down. Do not ask anyone about the stars.
5. Commit-reveal: when finished, first report the SHA-256 of results.csv. The file itself is opened only after that hash is on record.

## Deliverable (commit to this repository under rerun/)
* rerun/code/: your complete implementation, with a README that gives the exact commands, language and library versions, and hardware.
* rerun/results.csv: one row per id in target_list.txt. Columns:
  source_id, status, archive_match, n_fov, n_rv, t_span, P, e, Tp, chi2, chi2_astro, chi2_rv, plx_fit, a0, a0_signif, inc, omega, Omega,
  P_alt1, dchi2_alt1, P_alt2, dchi2_alt2, is_unclosed, M1, M1_src, evolved,
  P_p16, P_p50, P_p84, e_p16, e_p50, e_p84, a0_p16, a0_p50, a0_p84, fM_p16, fM_p50, fM_p84, M2_p05, M2_p16, M2_p50, M2_p84, M2_p95,
  a0_signif_post, ess, sampler,
  v_fit, v_parallax, v_alias, v_scanangle, v_eclipsing, v_lpv, v_crowding, v_edge, v_spike,
  boot_n, boot_frac, competing_periods (semicolon list of P:dchi2:M2_p16), K_pred, K_free, K_ratio, dchi2_const_vs_pred,
  gate1_signif, gate2_mass, gate3_boot, gate4_competing, gate5_rv (NA without RVs), gate6_ess,
  verdict (PASS or REJECT), failed (semicolon list), dBIC_vs_single, dBIC_vs_accel, alias_list_hit, flag_42_51, triple_flag, wall_seconds
* rerun/NOTES.md: every ambiguity in the spec and the choice you made, every deviation, and anything that looked wrong.
* rerun/RESULTS_SHA256.txt: sha256 of results.csv.

The minimum per star: best P, e, a0 significance, M2 p16/p50/p84, bootstrap fraction and verdict, plus your code.
