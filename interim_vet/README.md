# Interim vetting (internal leads only)
Snapshot: C:\gaia-dr4-bh\snapshots\state_snapshot_20261213_113517.sqlite (sqlite3 backup API, source opened mode=ro), taken 2026-12-13 11:35:17 PT
- rows 49,408 (all status=ok); SHA-256 1acdfd404153665e09b69840563f5604976705f136d0cbf3f3f0c8c972c83406
- targets subset (49,408 rows) SHA-256 84cb8bae65434398064c4898630cbe62a08fcd64fe7360d22f21c63f89fd1c44
- vetting.py SHA-256 448059fd... (identical PC/box); gpu_fit.py = PC copy a0a53387... (has empty_cache edit; box HEAD c801cd3 copy differs only there); crowd_calibration.csv f197e2f6...
Epochs: box CDN copy data_cdn/epoch (filtered to 43 candidates -> out/epoch_*_cands.csv)
Scripts: s1_select.py (Stage 1 all stars + candidate union), run_stage2.py (vetting.vet Stage 2, bootstrap off), run_boot.py (Stage 3 bootstrap, n_boot=100, per-shard rng), post16_rv_alias.py (posterior 16/50/84 same seeds + RV vs astrometric-orbit check), alias_hist.py (period histogram peaks), novelty.py / simbad_tap.py (DR3 TAP; CDS SIMBAD/VizieR returned 404 'Page unavailable' at 11:4x PT), assemble.py
Pending: 2645736211234869248 (not in snapshot).
