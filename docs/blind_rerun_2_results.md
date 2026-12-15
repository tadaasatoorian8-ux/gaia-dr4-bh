# Blind rerun round 2: results (scored 2026-12-14, PST)

Round 2 was a blind rerun of this pipeline's method by an independent cloud agent. The agent rebuilt the method from the specification ([method_spec_round2.md](method_spec_round2.md)) and ran it on a blinded package of 82 targets. Package, manifest and truth table are committed under tag `blind-rerun-2`:

- package: [blind_rerun_2/package/](../blind_rerun_2/package/) (SHA256SUMS c48feb02169d5734210a3ffa06455974d4b8208d7942e35cc5a997ef823c5b66; the tarball itself, f6fb43f9...f4d10b, is not in git);
- truth table: [blind_rerun_2/round2_truth.json](../blind_rerun_2/round2_truth.json), SHA-256 213d4451355dc865aedd3b95a21965cba05b4716adc864ac0f7d691e6b9cc817, matching the hash-only commitment published before scoring ([blind_rerun_2_commitment.txt](blind_rerun_2_commitment.txt));
- freeze manifest: [blind_rerun_2_manifest.txt](blind_rerun_2_manifest.txt); bundle scripts: `fpb/build_round2.py`, `fpb/inject_round2.py`, `fpb/make_bundle_set.py`, `fpb/make_fpb_sets.py` (byte-identical to the hashes in the manifest).

Composition: 82 = 34 nulls + 36 injections (18 general, 6 at the 0.5-yr alias, 6 at the 1-yr alias, 6 at e >= 0.95) + the 9 candidates + 3 controls (Gaia BH1, Gaia BH3, Gaia-BHOI-123).

**Overall: round 2 does not pass the pre-registered acceptance rules.** Injection recovery (67%) is below the 80% bar, 4 of 18 should-reject injections passed, and only 5 of the 9 candidates survived.

## Limits of this scoring

- The agent's results file could not be recovered as a file. It reported SHA-256 b496a152...03c31 (82 rows, 23 PASS, 59 REJECT) with its own `sha256sum`, and pushed it to a private repository that is not reachable from here. The full hash and the file are not available, so the hash is **agent-reported and not checkable**.
- Scoring uses the 23 PASS rows (complete), gate-failure lines for 10 stage-2 rejects and stage-1 verdict counts. Verdicts are exact; parameters of rejected stars are partial (M2 p50 and p84 of rejects were not reported).
- **Post-hoc sampler swap.** The agent's first full run gave 18 PASS. It then re-ran 5 ESS failures with a Laplace independence sampler, after seeing the verdicts but not the truth, and all 5 became PASS: the candidate 5854501021078538496, Gaia BH3, general injection inj10 and two should-reject injections (inj18, inj34). For BH3 it also hand-edited the cached row (gate4 set to pass). Without the swap the result would be 18 PASS and 64 REJECT.

## Blindness

The round-2 host pool became reconstructible from public files when this repository was published (2026-12-14 18:26 PST), after the package had been handed over (17:23 PST). The agent's transcript shows no web, archive or repository access: its only outside actions were a clone of and a push to its own empty private repository and a `pip install` of numba and scipy. No curl, GitHub, Zenodo, Gaia archive, SIMBAD or VizieR access. There is no evidence of unblinding, so the planned round 2b is dropped.

## Candidates: 5 of 9 pass

| Gaia DR4 source_id | independent verdict | independent M2 p16 / p50 / p84 (Msun) | ours (v1.0.0) |
|---|---|---|---|
| 5721956474857982080 | PASS | 9.50 / 11.66 / 15.55 | 9.31 / 11.20 / 14.15 |
| 4056610153216979328 | PASS | 3.18 / 3.74 / 4.49 | 3.20 / 3.81 / 4.82 |
| 4104189869561306752 | PASS | 2.15 / 2.47 / 2.84 | 2.18 / 2.50 / 2.89 |
| 466229424522231296 | PASS | 2.44 / 2.89 / 3.62 | 2.37 / 2.78 / 3.47 |
| 5854501021078538496 | PASS only after the sampler swap (first run ESS 71) | 4.48 / 5.13 / 5.95 | 4.43 / 5.08 / 5.87 |
| 475814314053968768 | REJECT, mass gate | p16 1.13 | 2.59 / 3.57 / 4.98 |
| 3119591397430544512 | REJECT, mass gate | p16 1.04 | 2.42 / 3.20 / 4.09 |
| 5953500012917549824 | REJECT, bootstrap 0.78 < 0.80 | p16 3.10 | 3.01 / 3.77 / 4.97 |
| 5977135497163587712 | REJECT, posterior a0 sigma 3.40 < 5 (ours 5.38) | p16 6.93 | 6.78 / 8.23 / 10.94 |

- P agrees to 3 significant figures or better and e to 0.001 for all nine.
- For 475814314053968768 and 3119591397430544512 the independent posterior reaches below 1.4 Msun. Our own best-fit masses (1.26, 1.14 Msun) lie outside our reported 68% intervals, so our intervals for these two were optimistic. Both are demoted in v1.0.1.
- 5953500012917549824 (ours 0.80) and 5977135497163587712 (ours 5.38) were at the gate edges in our run too.
- The pre-registered criterion "identical survivor set" **fails** (5 of 9).

## Controls: 3 of 3 correct, with caveats

- **Gaia BH1: recovered.** P 185.476 d, e 0.530, M2 9.45 / 10.31 / 11.47 Msun. The published 8.69 Msun is below the whole interval and e is about 0.10 above the catalogue 0.432: the same upward bias as our pipeline, so it is a shared method bias. Passes only through the RV rescue of the 0.5-yr alias veto.
- **Gaia BH3: recovered only after post-hoc changes.** First result REJECT (competing-period gate and ESS 17). PASS after the sampler swap and a hand-edited cached row. P 4156.5 d (beyond the 4000 d grid), e 0.727, M2 31.36 / 31.99 / 32.66 Msun (published 31.1).
- **Gaia-BHOI-123: rejected** at stage 1, as required (veto set inferred from the stage-1 summary).

## Nulls: 0 of 34 passed

All 34 were rejected at stage 1, mostly by the e-edge, spike and alias vetoes. None reached the posterior gates, so this is not a stringent test of gates 1 to 6.

## Injections

- **General (should pass): 12 of 18 recovered (67%)**, below the pre-registered 80% bar: **FAIL**. For the 12 recovered, P is within 0.13% of truth, e within 0.06, M2 p50 / truth median 1.01 (range 0.98 to 1.26), and the true M2 is inside p16 to p84 in 10 of 12. Missed: inj08 and inj12 (RV gate, P recovered), inj15 (significance gate, P recovered), inj00, inj01 and inj05 (stage-1 vetoes).
- **Should reject: 4 of 18 false passes.** Alias 1 yr: 0 of 6. Alias 0.5 yr: 2 of 6 (inj18, inj20), both through the RV rescue of the 0.5-yr veto (the injected RV curve makes the rescue fire as designed). e >= 0.95: 2 of 6 (inj34 fitted e 0.905 vs true 0.955; inj35 fitted e 0.942 vs true 0.957), so the edge veto missed them, and their M2 p50 was 0.73 and 0.82 of truth. inj18 and inj34 passed only after the sampler swap.

## Against the protocol acceptance rules ([blind_rerun_protocol.md](blind_rerun_protocol.md), section 5)

| criterion | result |
|---|---|
| BH1 and BH3 recovered, BHOI-123 rejected | yes, BH3 only after post-hoc changes |
| >= 80% of non-alias injections recovered | no: 12 of 18 (67%), FAIL |
| alias and e >= 0.95 injections rejected | 14 of 18; 4 false passes |
| null false positives <= ours + 1 | yes: 0 of 34 |
| identical survivor set | no: 5 of 9, FAIL |
| results file with a checkable hash | no: hash b496a152...03c31 is agent-reported only |

## What changes in the candidate list

Tiers were added in v1.0.1 (see [CANDIDATES.md](../CANDIDATES.md)): from the round-2 result, tier A for the four stars that passed without changes, tier B for 5854501021078538496 (passed only after the sampler swap; also a visual multiple with a companion at 2.8 arcsec), 5953500012917549824 and 5977135497163587712, and demoted for 475814314053968768 and 3119591397430544512 (likely neutron star or white dwarf if real). After the v1.0.1 checks ([v101_checks.md](v101_checks.md)) 4104189869561306752 and 466229424522231296 also move to tier B, leaving 5721956474857982080 and 4056610153216979328 in tier A. The independent M2 quantiles are in `candidates_v1.csv`.
