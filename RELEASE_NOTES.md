# Release notes

## v1.0.1 (2026-12-14)

Corrections and checks on top of v1.0.0 (DOI 10.5281/zenodo.25219281). Candidates, not claims.

**Blind rerun round 2 (tag `blind-rerun-2`).** Package, truth table (SHA-256 213d4451...cc817, matching the commitment published before scoring), freeze manifest and bundle scripts are now in the repository. Results ([docs/blind_rerun_2_results.md](docs/blind_rerun_2_results.md)): 5 of 9 candidates passed; Gaia BH1 and BH3 recovered (BH3 only after a post-hoc sampler swap and a hand-edited cached row) and Gaia-BHOI-123 rejected; 0 of 34 nulls passed; 12 of 18 general injections recovered (67%, below the pre-registered 80%: FAIL); 4 of 18 should-reject injections passed; survivor-set criterion FAILS; the agent's results hash (b496a152...03c31) is agent-reported only. The host pool became reconstructible when the repository was published, but the run made no web or repository access, so there was no unblinding and round 2b is dropped.

**Tiers.** Round 2: A = 5721956474857982080, 4056610153216979328, 4104189869561306752, 466229424522231296; B = 5854501021078538496, 5953500012917549824, 5977135497163587712; demoted = 475814314053968768, 3119591397430544512. After the v1.0.1 checks only 5721956474857982080 and 4056610153216979328 remain tier A (4104189869561306752 and 466229424522231296 move to B: a fainter B-type companion fits, and their BH1-scaled M2 p16 is below 2 Msun).

**Checks ([docs/v101_checks.md](docs/v101_checks.md)).**
- RV audit: K_obs/K_pred recomputed from the stored final fits (1.21 to 1.70 for the five stars with valid RVs). The v1.0.0 ratio was the fixed-shape amplitude from the re-vet gate; HD 154385 is 1.53, not 0.67, but its RV curve shape does not match the astrometric orbit well.
- HD 18352: its 76 flagged-invalid RVs show an orbit at the astrometric period (scan peak 116.8 d, dchi2 1031; K 1.23 x predicted). Caveated: the RVs are flagged invalid.
- Luminous-companion (AMRF) triage: no luminous main-sequence companion or triple fits 5721956474857982080, 4056610153216979328 or 5953500012917549824; one does fit the B and O primaries.
- Mass bias: BH1-scaled masses (divided by 1.215) added as a conservative lower bound; injections show no bias (median ratio 1.005). Primary-mass uncertainty 25% adopted for hot primaries.
- Crowding of 4056610153216979328: static DR4 neighbours (including two faint ones at 0.63 and 0.86 arcsec inside the window) do not reproduce the 48.33 d orbit under physically scaled models.

**Other corrections (first v1.0.1 commit):** best-fit companion masses; 475814314053968768 and 3119591397430544512 marked weaker; softened RV wording; RV status of stars whose epoch RVs are all flagged invalid; parallax column names; Gaia BH1 and BH3 validation caveats; licence split (LICENSE MIT, LICENSE-DATA.md CC-BY-4.0).

**Independent fitter cross-check (harv 0.2.0)** ([docs/independent_fitter_xcheck.md](docs/independent_fitter_xcheck.md), outputs in [docs/xcheck_harv/](docs/xcheck_harv/); harv masses added to `candidates_v1.csv` as M2_harv_*). Controls: the Gaia BH1 period is recovered and its mass is about 8% above the published 9.6 Msun (same direction as our pipeline); Gaia BH3 is recovered. Tier-A stars 5721956474857982080 and 4056610153216979328 agree with harv within 0.3 and 0.2 sigma. 4104189869561306752 is marginal (harv M2 p05 1.94 Msun, period 1.5 sigma off). 5854501021078538496 disagrees (harv P 221.8 d, e 0.41, M2 3.34 Msun vs ours 217.5 d, 0.84, 5.08 Msun); it stays tier B but is weakened. 475814314053968768 and 3119591397430544512 have harv M2 below 2 Msun, supporting their demotion. No tiers changed. Limitations: same binned input data and same parallax-bias and error-inflation conventions; astrometry only; one eccentricity prior; later serial runs trimmed the BFGS refinement (the tier-A stars were fitted before the trim).
