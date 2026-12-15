# Gaia DR4 acceleration-only dark-companion search

**Status: CANDIDATES, NOT CLAIMS.** Nine stars passed every automated and manual vetting rule of this pipeline. None has a spectrum, an independent orbit or a confirmed dark companion. Four of the nine have luminous, partly known primaries and are most likely ordinary luminous binaries. In the independent blind rerun (round 2) only 5 of the 9 passed and the rerun failed two of its pre-registered acceptance rules ([docs/blind_rerun_2_results.md](docs/blind_rerun_2_results.md)); the list is now split into tiers. After the v1.0.1 checks (luminous-companion triage, BH1 mass scaling, RV audit, crowding; [docs/v101_checks.md](docs/v101_checks.md)) two stars remain tier A: 5721956474857982080 and 4056610153216979328.

Author: Tada Asatoorian, independent researcher, Los Angeles. Candidate list v1.0.1, 2026-12-14.

## What this is

A search for dark companions (neutron stars, mass-gap objects of about 2.3 to 5 Msun, black holes) in Gaia DR4 (released 2026-12-02) among stars that carry only a Gaia *acceleration* solution (`nss_acceleration_astro`) and no published orbit. Gaia did not publish a Keplerian orbit for these stars. This pipeline fits one directly to the public epoch astrometry and epoch radial velocities.

## Method summary

Full description: [docs/PIPELINE_V2_1.md](docs/PIPELINE_V2_1.md) (pipeline), [docs/method_spec.md](docs/method_spec.md) (method as handed to an independent rerunner), [docs/false_positive_budget_results.md](docs/false_positive_budget_results.md).

1. **Selection.** 224,756 Gaia DR4 stars with an acceleration solution, parallax > 0.5 mas, parallax/error > 5, and no entry in the NSS two-body, multiple-orbit, spectroscopic-orbit, resolved-pair or variability-induced-mover tables. Contaminant flags (eclipsing, long-period variable, optical pair) are carried as vetoes.
2. **Orbit fit.** GPU (PyTorch, RTX 5070 Ti) Keplerian fit to field-of-view-binned epoch astrometry plus epoch RVs where present. Float32 coarse period scan, float64 top-48 rescoring, Powell refinement. Code: `gpu_fit.py`, `run_hunt.py`.
3. **Stage 1 vetoes** (`vetting.py`): parallax, alias (frequency-resolution width around 1 yr, 0.5 yr, 1/3 yr, 0.25 yr, 63 d, with RV rescue), scan angle, eclipsing, long-period variable, crowding (calibrated per G bin), period/eccentricity grid edge, spike (the detection must survive without its three most influential transits).
4. **Stage 2.** Adaptive importance-sampling posterior (effective sample size >= 200), companion mass M2 from the mass function with the FLAME or GSP-Phot primary mass, main-sequence luminous-companion test (v_triple), RV amplitude test.
5. **Stage 3 strong-lead rules** (`interim_vet/revet2.py`, `interim_vet/final/build_stage3.py`):
   - posterior a0 sigma >= 5 and M2 p16 >= 2 Msun;
   - bootstrap: at least 80% of 400 resamples over the full 10 to 4000 d grid return a period within 5% of the best period;
   - no competing period with delta chi2 < 10 that gives M2 p16 < 2 Msun;
   - with RVs: K_obs/K_pred between 0.6 and 2.0 and the orbit beats a constant by delta chi2 >= 25;
   - manual alias rule (empirical spurious-period list: 27.1, 34.2, 42.5, 45.6, 47.2, 52.5 to 55, 96.3, 98.5 d) and a physicality check.
6. **Result.** Stage 1 passed 55,878 stars, Stage 2 8,160. Stage 3 processed 436 stars: 14 were killed as aliases, 1 as unphysical (M2 about 85 Msun), and 9 are strong leads (see [CANDIDATES.md](CANDIDATES.md)).

### Validation

- **Gaia BH1** is recovered from raw epoch data: P 185.48 d, e 0.53 (posterior P 185.28 to 185.68 d; the NSS and black-hole-table periods, 185.33 and 185.42 d, fall inside). It passes only through the RV-confirmation rescue of the 0.5-yr alias veto. Caveats ([docs/PIPELINE_V2_1.md](docs/PIPELINE_V2_1.md), Validation): the posterior M2 interval, 9.20 to 12.75 Msun, excludes the published 8.69 Msun, so the posterior masses may be biased upward by about 20%; the fitted e is 0.53, against the catalogue value 0.432.
- **Gaia BH3** is recovered (unclosed orbit, P about 4170 d, M2 about 32 Msun; published 31.1 Msun inside the interval). Caveat ([docs/PIPELINE_V2_1.md](docs/PIPELINE_V2_1.md), Validation): the NSS period, 4142.9 d, is inside the posterior interval, but the black-hole-table period, 4399.6 d, is outside it.
- **Gaia-BHOI-123** is rejected (alias, parallax, triple vetoes).

### False-positive budget (docs/false_positive_budget_results.md)

- 887 null stars (467 quiet real stars, 420 scrambled hunt targets): 2 passed Stage 1, 0 passed Stage 2, 0 passed the strong-lead gates. One-sided 95% upper limit on the false strong-lead rate by counting: 0.34%.
- Factorized bound on false strong leads over 224,756 stars: <= 0.84 (95% upper limit; point estimate 0), against 9 candidates. The second factor is taken from the real run, and the nulls are quiet or scrambled stars, so correlated systematics are not covered. Do not read this as a population false-positive rate.
- 130 injections: 33/100 recovered in the general class (41%, 27/66, where recovery is physically possible). The pipeline misses about 60% of detectable injected companions, mostly through posterior-sampler failures and the significance veto. No injection with true M2 < 2 Msun passed. Posterior intervals for e >= 0.95 systems are unreliable.

### Independent blind reruns

- **Round 1** (tag `blind-rerun-1`): 56 targets supplied as files, including synthetic injections, rerun from the method specification. The one documented miss was a host-selection error on our side, not a sensitivity failure ([false_positive_budget_results.md](docs/false_positive_budget_results.md), section 3, item 4).
- **Round 2** (tag `blind-rerun-2`, scored 2026-12-14): an independent cloud agent reimplemented the method from the specification on 82 blinded targets. Package, truth table (SHA-256 matches the published commitment) and bundle scripts are in `blind_rerun_2/`, `docs/blind_rerun_2_manifest.txt` and `fpb/`. Results ([docs/blind_rerun_2_results.md](docs/blind_rerun_2_results.md)): 5 of 9 candidates passed; Gaia BH1 and BH3 recovered (BH3 only after a post-hoc sampler swap and a hand-edited cached row) and Gaia-BHOI-123 rejected; 0 of 34 nulls passed; 12 of 18 general injections recovered (67%, below the pre-registered 80% bar: FAIL); 4 of 18 should-reject injections passed; the survivor-set criterion FAILS. The agent applied a sampler swap to 5 stars after seeing the verdicts. Its results-file hash (b496a152...03c31) is agent-reported only.
- **Round 2 blindness.** The round-2 null/injection host pool became reconstructible from public files when this repository was published at 2026-12-14 18:26 PST, after the package was handed to the independent run at 17:23 PST. The run's transcript shows no web, archive or repository access (only a clone of and push to its own empty private repository and a pip install of numba and scipy), so there was no unblinding. The planned round 2b is dropped.

### Independent fitter cross-check (harv)

The nine candidates and the controls Gaia BH1 and BH3 were refitted with harv 0.2.0, an independently written orbit fitter, using astrometry only ([docs/independent_fitter_xcheck.md](docs/independent_fitter_xcheck.md), outputs in [docs/xcheck_harv/](docs/xcheck_harv/)). Controls: the BH1 period is recovered and its mass is about 8% above the published 9.6 Msun, the same direction as our pipeline; BH3 is recovered. The two tier-A stars, 5721956474857982080 and 4056610153216979328, agree with harv within 0.3 and 0.2 sigma (0.3 for the period, eccentricity, a0 and M2 of 5721956474857982080; the largest offset for 4056610153216979328 is 0.21 sigma in eccentricity). 4104189869561306752 is marginal (harv M2 p05 1.94 Msun, period 1.5 sigma off). 5854501021078538496 disagrees (harv P 221.8 d, e 0.41, M2 3.34 Msun vs ours 217.5 d, 0.84, 5.08 Msun); it stays tier B but is weakened. For 475814314053968768 and 3119591397430544512 harv gives M2 below 2 Msun, supporting their demotion. Limitations: the same binned input data and the same parallax-bias and error-inflation conventions, astrometry only, one eccentricity prior, and a trimmed BFGS refinement in the later serial runs (the tier-A stars were fitted before the trim).

## Candidates

[CANDIDATES.md](CANDIDATES.md) and [candidates_v1.csv](candidates_v1.csv) (9 stars, all values traceable to `interim_vet/final/stage3_merged.csv`, `interim_vet/out3/revet_*.json`, the final hunt database and `docs/v101_checks/` by `scripts/build_candidates_v1.py`). Tiers: A = 5721956474857982080, 4056610153216979328 (no luminous main-sequence companion or triple fits the photocentre orbit; BH1-scaled M2 p16 above 2 Msun); B = 4104189869561306752 and 466229424522231296 (passed round 2, but a fainter B-type companion fits), 5854501021078538496, 5953500012917549824, 5977135497163587712; demoted = 475814314053968768, 3119591397430544512 (masses near 1 Msun). The CSV also keeps the round-2 tier (column `tier`), the independent round-2 masses and the BH1-scaled masses. Public Gaia DR4 epoch data for the nine are in [candidates/epoch/](candidates/epoch/).

What the candidates are not: detections of black holes. A massive companion on an astrometric orbit is also produced by a luminous companion hidden in the light of an evolved or massive primary. Spectroscopy (a second set of lines or an RV orbit of the right amplitude) is the discriminating test, and none has been done. No spectroscopy has been scheduled.

## Repository layout

| path | content |
|---|---|
| `gpu_fit.py`, `run_hunt.py`, `vetting.py`, `gaia_tap.py`, `fetch_targets.py`, `fetch_cdn_parquet.py` | fitting, hunt driver, vetoes, Gaia TAP/DataLink client, target and epoch download |
| `interim_vet/` | re-vet scripts, per-star vetting outputs (`out/`, `out3/`), Stage 3 tables (`final/`), frozen hunt code (`code/`) |
| `final_vet/` | Stage 2/3 scripts and summary outputs (large tables are not in git) |
| `fpb/` | false-positive budget: null selection, injector, pipeline driver, results |
| `candidates/epoch/` | public Gaia DR4 epoch astrometry and RVs of the nine candidates |
| `blind_rerun_1/`, `blind_rerun_2/` | round-1 and round-2 blind packages (public Gaia data and synthetic injections); round-2 truth table |
| `docs/` | method specs, FP budget, blind-rerun protocol and manifests, Keck/VLT target notes |
| `paper/` | LaTeX preprint draft (results section not yet written) |
| `pilot/`, `validation_v2*`, `samples/` | pilot run, BH1/BH3/BHOI-123 validation, sample epoch files |
| `figures/` | figure scripts and outputs |
| `scripts/build_candidates_v1.py`, `scripts/build_candidates_md_v1.py` | build `candidates_v1.csv` and `CANDIDATES.md` from the recorded outputs |
| `scripts/v101_*.py`, `docs/v101_checks/` | v1.0.1 checks: RV audit, luminous-companion and mass checks, crowding ([docs/v101_checks.md](docs/v101_checks.md)) |
| `DATA_MANIFEST.md` | SHA-256 of the large artifacts that are not in git |
| `POLICY.md` | project operating rules |

## How to reproduce

Needs Python 3.12, PyTorch with CUDA (developed on an RTX 5070 Ti, sm_120), `pip install -r requirements.txt`. Gaia archive access is public; a free archive account speeds up the epoch downloads (password in `$GAIA_PASS`, never on the command line).

```
python test_mixed_batch_f32.py --device cuda --require-cuda --require-arch sm_120
python make_manifest.py samples data
python fetch_targets.py --out data --gaia-user YOURID --workers 4
python run_hunt.py --data data --device cuda --batch-size 256 --cpu-workers 8
python vetting.py --data data --device cuda --n-boot 1000
# strong-lead re-vet and Stage 3: see interim_vet/README.md, interim_vet/revet2.py, interim_vet/final/build_stage3.py
python scripts/v101_rv_audit.py; python scripts/v101_amrf_bias.py   # v1.0.1 checks (crowding: scripts/v101_crowding*.py, needs torch)
python scripts/build_candidates_v1.py       # needs interim_vet/final/targets.csv (see DATA_MANIFEST.md)
python scripts/build_candidates_md_v1.py
```

Windows launcher with environment logging: `run_rtx5070ti.ps1`. The final hunt state database (224,756 rows, 92 MB) is not in git; its SHA-256 is in `DATA_MANIFEST.md`. Source ids exceed 2^53: never pass them through floating point.

## Licence

Code: MIT ([LICENSE](LICENSE)). Candidate tables and other data products produced here (`candidates_v1.csv`, `CANDIDATES.md`, `fpb/res_*.jsonl`, `interim_vet/out*/`): CC-BY-4.0 ([LICENSE-DATA.md](LICENSE-DATA.md)). Gaia data are © ESA/Gaia/DPAC and are used under the Gaia archive terms.

## Process note

Code and analysis were produced with AI assistant tooling under the author's direction (see POLICY.md). Verification claims are documented in the docs listed above; where a number is not verified against a primary source, the document says so.

## Citation

See [CITATION.cff](CITATION.cff). Cite the Zenodo DOI of the release you use.
