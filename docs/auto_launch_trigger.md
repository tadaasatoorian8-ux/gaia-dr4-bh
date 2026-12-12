# Automatic Full-Search Launch Trigger (v2.1 → RTX 5070 Ti)

*Logged 2026-12-12 (America/Los_Angeles) alongside `POLICY.md` per Tada's standing instruction.*

## 1. Trigger Condition
Evaluate every 10 minutes (bounded self-expiring routine `gaia-dr4-v2-1-auto-launch-trigger`, expires `2026-12-13T00:00:00-08:00`) once the v2.1 executor (`validate_v2.py` + `git commit`) finishes.

## 2. Exact Pass Criteria (ALL must pass; zero manual approval step)
1. **v2.1 commit clean:** v2.1 patches (`gpu_fit.py`, `run_hunt.py`, `vetting.py`, `validate_v2.py`, `diagnose_e_pileup.py`, `make_manifest.py`, `fp_budget.py`, `run_rtx5070ti.ps1`, `test_mixed_batch_f32.py`, `test_bootstrap_chunking.py`) are committed on `main` with SHA-256 epoch manifests (`pilot/epoch_checksums.sha256`, `samples/epoch_checksums.sha256`) and pinned environment snapshot (`pilot/env_snapshot.txt`).
2. **Float32 pilot refit passes:** `pilot/results.csv` completes with all 91 non-excluded pilot stars fitted, zero NaN/Inf outputs, and float32/float64 top-period ranking agreement logged.
3. **Vetting chain passes:** `vetting.py` (`pilot/vetted.csv`, `pilot/funnel.txt`) completes cleanly with v2.1 vetoes (`v_spike`, `v_ess`, updated `v_alias`) and reproducible false-positive budget (`pilot/fp_budget_counts.json`).
4. **Eccentricity ≥ 0.95 pile-up diagnosis passes:** `diagnose_e_pileup.py` (`pilot/e_pileup_table.csv`) completes cleanly with no unhandled errors.
5. **BH1 & BH3 verification passes:** `validate_v2.py` and `test_mixed_batch_f32.py` pass with zero NaNs and exact positive-control recovery of Gaia-BH1 and Gaia-BH3 (including directly on the RTX 5070 Ti CUDA device with `allow_tf32 = False` before full launch).

## 3. Failure Rule (Autonomous CTO Resolution)
If **any** check in §2 fails (non-zero exit code, missing artifact, NaN/Inf, BH1/BH3 recovery failure, or CUDA parity failure on the RTX 5070 Ti):
- **DO NOT auto-launch** the full search on a failing build, and **DO NOT** post a failure card or decision point waiting on Tada.
- CTO autonomously diagnoses the failure, applies and tests the fix, logs the reasoning and outcome in the repo, and re-runs the verification chain—surfacing only a concise summary in chat for when Tada wakes.

## 4. Launch Command (On Full Pass)
1. Sync v2.1 repo + `pilot/` + `samples/` to Windows RTX 5070 Ti desktop (`machineId: 26582c1e-e325-49f6-b9a0-d50374e33e84`, `C:\gaia-dr4-bh`).
2. Run live CUDA smoke test on RTX 5070 Ti (`allow_tf32 = False`):
   ```powershell
   cd C:\gaia-dr4-bh
   .\.venv\Scripts\python.exe test_mixed_batch_f32.py --device cuda
   ```
3. Launch the full `gaia-dr4-bh` Slice A search (`accel_noorb`) with 7 CPU prep/vetting workers + RTX 5070 Ti CUDA GPU offload:
   ```powershell
   $env:OMP_NUM_THREADS="1"; $env:MKL_NUM_THREADS="1"; $env:OPENBLAS_NUM_THREADS="1"
   .\run_rtx5070ti.ps1 -Workers 7 -Dtype float32
   ```
   *(Note: on the box side, Slice A epoch fetching uses 7 workers; on the Windows desktop, `run_rtx5070ti.ps1` runs CUDA fitting on the RTX 5070 Ti with `allow_tf32 = False` and 1 thread per CPU worker. Note that remote shell execution on the registered Windows desktop may still require a one-click local-tool approval on the desktop if not pre-approved.)*
