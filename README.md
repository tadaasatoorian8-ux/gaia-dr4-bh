# Gaia DR4 mass-gap dark-companion hunt (v2, audited; RTX 5070 Ti package)

Goal: find 2.3-6.4 Msun dark companions (the NS-BH "mass gap") among Gaia DR4 stars that the consortium did NOT give an orbit,
by fitting Keplerian orbits directly to DR4 epoch astrometry + RVS epoch RVs. Gaia DR4 released 2026-12-02.

## Pipeline
| step | script | what it does |
|---|---|---|
| 0 | calibrate_crowding.py | clean-DR4 sample binned by G -> crowd_calibration.csv (p99 of ipd_gof_harmonic_amplitude, ipd_frac_multi_peak, ipd_frac_odd_win). The DR3 cutoff 0.1 is invalid for DR4. |
| 1 | fetch_targets.py | ADQL target slice (acceleration solutions, parallax>0.5, parallax/sigma>5) in equal-area source_id chunks. Excludes stars in nss_two_body_orbit(+_supp), nss_multiple_orbits(+_supp), rvs_two_body_orbit, rv_combined_orbital_solutions, nss_vim_fl, nss_resolved_pair(+_supp). Contaminant flags: vari_eclipsing_binary, vari_long_period_variable, vari_compact_companion, optical_pair, nss_non_linear_spectro, bh_two_body_orbit, spurious_signal. Records rv_nb_transits, G_RVS, per-epoch rv_validity_flag. Separate giant stream (logg_gspphot<3.8 or evolstage_flame>=420). Then DataLink EPOCH_ASTROMETRY + EPOCH_PARAMETERS_RVS_SINGLE (resumable, parallel). |
| 2 | run_hunt.py | FOV binning (circular-mean scan angle, 3 sigma CCD clip), float64 5-param pre-whitening, float32 coarse GPU scan over (P,e,phase), float64 no-ridge rescoring of the top 48 peaks, float64 zoom + Powell polish on top 3, Thiele-Innes -> Campbell, omega/Omega fold fix (omega mod 180 vs RV), 5/7/9-param acceleration ladder, alias peaks, grid/clip edge flags, unclosed flag. SQLite (WAL) checkpoint per batch. |
| 3 | vetting.py | Stage 1 vetoes: parallax consistency, aliases (1 yr, 0.5 yr, ~63 d precession, beat frequencies, periodogram), scan-angle, eclipsing, LPV, crowding (calibrated), grid/e-cap edge. Stage 2 (shortlist): nonlinear (P,e,Tp,plx) posterior by importance sampling -> a0, f_M, M2 5/50/95; vetoes on posterior a0 significance, AMRF vs A_triple (main sequence only, not giants), K_obs vs K_pred. omega is diagnostic only. Unclosed orbits (P>span) are flagged with M2_min (posterior 5th percentile) instead of vetoed. Then bootstrap + plots. Candidate = survivor, boot_frac>=0.8, M2_p50 in [2,7], M2_min>=1.4. |
| lib | gpu_fit.py, gaia_tap.py | model + TAP/DataLink client |
| val | validate_v2.py, positive_control.py | re-fits BH1, BH3, BHOI-123 and a high-RUWE star from raw epoch files |

## v2 validation (raw epoch files, no DPAC flags; p05/p50/p95 of posterior)
| star | result | a0 mas | f_M Msun | M2 Msun | notes |
|---|---|---|---|---|---|
| Gaia BH1 | survivor, boot 1.0 | 2.624/2.768/2.964 (cat 2.696 nss, 2.651 bh) | 7.48/8.81/10.87 (cat 7.66) | 9.17/10.58/12.68 (published 8.69, joint RV+astrometry+inclination) | brackets catalog |
| Gaia BH3 | survivor, unclosed, giant stream, boot 0.995 | 26.265/26.953/27.832 (nss 26.885, bh table 28.153) | 29.36/30.33/31.38 (cat 30.04) | 30.95/31.98/33.03 (published 31.11) | float32+float64 top-k matches full float64 to 0.05% in P |
| BHOI-123 | vetoed (v_parallax, v_triple) | - | - | - | plx_fit 3.175 mas, 18.9 sigma off reference; period 125.1 d not recovered (best 369.6 d) |
| high-RUWE star | vetoed (crowding, edge, signif, RV) | - | - | - | |
BH3 a0: catalog bh_two_body_orbit value 28.153 lies outside p95 (27.83); nss_two_body_orbit value is inside.

## v2 pilot (91 stars after new exclusions; pilot/funnel.txt, pilot/vetted.csv, pilot/pilot_summary.json)
v_parallax 1, v_alias 4, v_scanangle 11, v_eclipsing 0, v_lpv 0, v_crowding 14, v_edge 61 (52 at the e=0.97 cap, 15 at the P grid edge), then 25 pass stage 1; v_signif 48, v_triple 43, v_rv 9 (all vetoes counted on all stars); 1 survivor, 0 candidates. Survivor 5911901472253903360 is an evolved star with M2 about 0.5-0.75 Msun (not a candidate).

## Windows 11 + RTX 5070 Ti setup
1. Install Python 3.12 (64-bit) and an NVIDIA driver >= 570 (Blackwell). Check with nvidia-smi.
2. In PowerShell:
```
cd C:\path\to\gaia-dr4-bh
py -3.12 -m venv .venv
.\.venv\Scripts\Activate.ps1
pip install torch --index-url https://download.pytorch.org/whl/cu128
pip install -r requirements.txt
python -c "import torch;print(torch.cuda.get_device_name(0), torch.cuda.get_arch_list())"   # must list sm_120
```
3. Validate: python validate_v2.py (needs samples\ and network), or python gpu_fit.py samples\GaiaBH1_EPOCH_ASTROMETRY.csv samples\GaiaBH1_EPOCH_PARAMETERS_RVS_SINGLE.csv --device cuda
4. Fetch (resumable). Anonymous access is slow (about 10-25 s per source), so register your own free Gaia archive account:
```
python fetch_targets.py --out data --workers 8                       # anonymous, 50-ID batches
python fetch_targets.py --out data --gaia-user YOURID --workers 4    # password from $env:GAIA_PASS; 5000-ID batches
```
5. Hunt: python run_hunt.py --data data --batch-size 256 (lower --batch-size or --chunk-rows on CUDA OOM). Coarse scan is float32; top-k rescoring and refinement are float64.
6. Vet: python vetting.py --data data --n-boot 1000 --device cuda -> data\vetted.csv, data\candidates.csv, data\plots. Memory: bootstrap with 1000 resamples on long-baseline stars used >12 GB on the box; use --n-boot 300 on low-RAM machines.

## Caveats
- A_triple uses an approximate main-sequence G-band mass-luminosity table, not the exact Shahaf+2023 limits.
- Parallax is fitted jointly, not independently re-derived; bias correction uses the catalog tentative_parallax_bias.
- M2_min for unclosed orbits is a posterior-based approximation of Cetin's certified lower bound.
- Edge flags: most noise fits in the pilot run to the e=0.97 cap; real BH1/BH3 do not.
- Any candidate needs independent spectroscopy (luminous-companion and triple tests) before any claim.
- Source IDs exceed 2^53: never pass them through float.
