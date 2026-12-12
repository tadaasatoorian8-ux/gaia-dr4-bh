# Gaia DR4 mass-gap dark-companion hunt (v2.1; RTX 5070 Ti package)

Goal: find 2.3-6.4 Msun dark companions (the NS-BH "mass gap") among Gaia DR4 stars that the consortium did NOT give an orbit, by fitting Keplerian orbits directly to DR4 epoch astrometry + RVS epoch RVs. Gaia DR4 released 2026-12-02. Project rules: POLICY.md. Verification status of every claim: docs/false_positive_budget.md.

## Pipeline
| step | script | what it does |
|---|---|---|
| 0 | calibrate_crowding.py | clean-DR4 sample by G bin -> crowd_calibration.csv (p99 of ipd_gof_harmonic_amplitude, ipd_frac_multi_peak, ipd_frac_odd_win) |
| 1 | fetch_targets.py | ADQL target slice (acceleration solutions, parallax > 0.5, parallax/sigma > 5); excludes stars in nss_two_body_orbit(+_supp), nss_multiple_orbits(+_supp), rvs_two_body_orbit, rv_combined_orbital_solutions, nss_vim_fl, nss_resolved_pair(+_supp); contaminant flags; giant stream; then resumable DataLink download of EPOCH_ASTROMETRY + EPOCH_PARAMETERS_RVS_SINGLE shards |
| 2 | run_hunt.py | streams shard by shard (peak RAM = one shard + one batch); circular-mean scan angle, 3 sigma CCD clip, 5-par pre-whitening; float32 coarse GPU scan; float64 no-ridge top-48 rescoring + zoom + Powell on **--cpu-workers** processes; per-star spike statistics; SQLite (WAL) checkpoint per batch |
| 3 | vetting.py | stage 1 vetoes: parallax, alias (frequency-resolution width |1/P - 1/P_s| < 0.5/t_span for 1 yr, 0.5 yr, 1/3 yr, 0.25 yr, 63 d; RV-confirmation rescue for non-1-yr periods), scan-angle, eclipsing, LPV, crowding (calibrated), grid/e-cap edge, **spike** (detection must survive without its 3 most influential transits). Stage 2 for ALL stage-1 survivors (--max-post 0): adaptive importance-sampling posterior (pooled ESS gate >= 200, v_ess), AMRF vs A_triple (MS only), K_obs/K_pred. Unclosed orbits (P > span) use the lower bound M2_min only. Bootstrap in RAM-bounded chunks (--boot-chunk, default <= ~1.8 GB peak). |
| lib | gpu_fit.py, gaia_tap.py | model, TAP/DataLink client |
| QA | validate_v2.py, test_mixed_batch_f32.py, test_bootstrap_chunking.py, positive_control.py, diagnose_e_pileup.py, fp_budget.py, bench_workers.py | see below |
| repro | make_manifest.py, run_rtx5070ti.ps1, docs/blind_rerun_protocol.md | SHA-256 manifests, environment snapshot, Windows launch script, independent-rerun handoff |

## v2.1 changes (audit round 2)
1. Alias width: frequency resolution (was fixed 0.7%). Catches BHOI-123 (369.6 d, 1 yr) and 7 pilot stars; Gaia BH1 (185.5 d, 0.5-yr neighbour) is kept only through the RV-confirmation rescue.
2. float32 / CUDA NaN fix: Jacobi scale uses finfo(dtype).tiny and maps zero-diagonal columns to 1.0 (the old clamp_min(1e-300) underflows to 0 in float32 -> 0/0 for no-RV stars in a mixed batch: 9 of 9 entries NaN in the repro). test_mixed_batch_f32.py: zero NaN/Inf in ATA, scaling, Cholesky, chi2 for float32 and float64 plus CPU parity.
3. Posterior: kernel-mixture adaptive importance sampling, pooled ESS >= 200 gate (BH3 ESS 980 / 292 at seeds 0 / 7, previously 18-102); exact bisection bracket in m2_dark (no 1000 cap; M2_gt1000_frac recorded); unclosed orbits are selected on M2_min >= 2 only; failed posteriors are recorded in post_error.
4. e >= 0.95 pile-up diagnosed: pilot/e_pileup_diagnosis.md; new v_spike veto.
5. Scale: --cpu-workers (default min(8, cores - 1)); results identical for any worker count; workers pin BLAS/OpenMP/torch to 1 thread and never touch CUDA; --max-post 0 = unlimited; NaN-safe bool merges; streaming epoch loader; bootstrap chunking.

## Validation (raw epoch files, no DPAC flags; posterior p05/p50/p95)
| star | outcome | P (d) | a0 (mas) | M2 (Msun) |
|---|---|---|---|---|
| Gaia BH1 | survivor, boot 1.0, ESS 12,470 / 12,175 (seeds 0 / 7) | 185.28-185.48-185.68 (nss 185.33, bh 185.42: both inside) | 2.627 / 2.767 / 2.970 (nss 2.696, bh 2.651 inside) | 9.20 / 10.56 / 12.75 (published 8.69: outside; the published value comes from a joint RV + astrometry fit with inclination) |
| Gaia BH3 | survivor, unclosed, boot 1.0, ESS 980 / 292 | 4009-4167-4332 (seed 0), 4006-4184-4349 (seed 7); nss 4142.9 inside, bh-table 4399.6 outside | 26.22 / 27.03 / 27.87 (seed 0), 26.20 / 27.12 / 27.95 (seed 7); nss 26.885 inside, bh-table 28.153 outside | 30.94 / 31.98 / 33.07 (seed 0), 30.96 / 32.03 / 33.14 (seed 7); published 31.107 inside |
| BHOI-123 | vetoed: v_alias, v_parallax, v_triple | best P 369.6 (catalog 125.1 not recovered) | | |
| high-RUWE 3781778490072996480 | vetoed: crowding, edge, spike, signif, rv | | | |
Mixed RV/no-RV float32 + float64 test: PASS on CPU. **Not yet run on CUDA (no GPU on the dev box).**

## v2.1 pilot (91 stars; pilot/funnel.txt, pilot/vetted.csv, pilot/fp_budget_counts.json, docs/false_positive_budget.md)
v_parallax 1, v_alias 9, v_scanangle 11, v_eclipsing 0, v_lpv 0, v_crowding 14, v_edge 61, v_spike 24, v_signif 47, v_triple 43, v_rv 9, v_ess 5. 24 pass stage 1; 0 survivors; 0 candidates. (v2: 1 survivor, an M2 ~ 0.6 Msun evolved star, now vetoed by the ESS gate.)

## Windows 11 + RTX 5070 Ti
Use run_rtx5070ti.ps1 (untested on Windows; run with -DryRun first). It enforces: ErrorActionPreference Stop, nvidia-smi + torch + pip freeze + SHA-256 logging, the sm_120 check, the mixed-batch CUDA test (python test_mixed_batch_f32.py --device cuda --require-cuda --require-arch sm_120), BH1 recovery, manifest, resumable fetch, optional -Bench (cpu-workers 1/8/12/16), and starts the hunt only after -RedTeamSignedOff or signoff\RED_TEAM_SIGNOFF.txt. Manual route:
```
py -3.12 -m venv .venv ; .\.venv\Scripts\Activate.ps1
pip install torch --index-url https://download.pytorch.org/whl/cu128 ; pip install -r requirements.txt
python test_mixed_batch_f32.py --device cuda --require-cuda --require-arch sm_120
python make_manifest.py samples data
python fetch_targets.py --out data --gaia-user YOURID --workers 4       # password in $env:GAIA_PASS
python run_hunt.py --data data --device cuda --batch-size 256 --cpu-workers 8
python vetting.py --data data --device cuda --n-boot 1000
```
Anonymous Gaia access is slow (about 10-25 s per source); register your own archive account.

## Caveats
- A_triple uses an approximate main-sequence G-band mass-luminosity table, not the exact Shahaf+2023 limits; the AMRF exponents must be checked against arXiv:2612.15148 (see docs/false_positive_budget.md).
- Parallax is fitted jointly, not independently re-derived. M2_min for unclosed orbits is a posterior-based approximation of Cetin's certified lower bound.
- No jitter term / robust likelihood yet (pilot/e_pileup_diagnosis.md). No MCMC fallback below ESS 200 (5 of 24 pilot posteriors fail the gate).
- Source ids exceed 2^53: never pass them through float.
- pilot/ fits are float32-coarse, np = 1000, batch 10 on CPU; fits of flat-chi2 stars depend on the coarse dtype (float32 vs float64 coarse scan gave different periods for 21 of 91 stars at equal chi2).
