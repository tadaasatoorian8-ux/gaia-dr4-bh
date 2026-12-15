# v1.0.1 checks (2026-12-14)

Five checks run before v1.0.1 shipped. All scripts are in `scripts/` and write their outputs to [docs/v101_checks/](v101_checks/); `scripts/build_candidates_v1.py` reads those outputs into [candidates_v1.csv](../candidates_v1.csv). No orbit was refitted: every check uses the stored final fits (`interim_vet/final/state_final_20261214.sqlite`, SHA-256 in [DATA_MANIFEST.md](../DATA_MANIFEST.md)), the re-vet posteriors and the public epoch data in `candidates/epoch/`. Total compute about 10 minutes on the box CPU.

## 1. RV columns audited against the stored fits (`scripts/v101_rv_audit.py`, `rv_audit.json`)

v1.0.0 printed a "K ratio" from the re-vet RV gate (`interim_vet/revet2.py`): the amplitude of an RV curve whose shape is fixed to the astrometric orbit (omega or omega+180), divided by K_pred computed with the re-vet parallax. That is not the K_obs of the stored fit, which leaves omega_RV free (`gpu_fit.derive`). The audit refits the valid epoch RVs with P, e and Tp fixed to the stored fit and reproduces the stored K_obs and omega_RV to 0.01 km/s and 0.2 deg for all five stars. K_pred = 2 pi (a0/plx) sin i / (P sqrt(1-e^2)) from the stored fit.

| star | n RV | K_obs (km/s) | K_pred (km/s) | K_obs/K_pred | omega_RV - omega (deg) | dchi2 vs const (free omega_RV) | chi2_pred / dof (astrometric shape) | fixed-shape ratio | v1.0.0 printed |
|---|---|---|---|---|---|---|---|---|---|
| 4104189869561306752 | 23 | 42.67 +- 5.89 | 28.73 | 1.485 | 44.4 | 222.6 | 89.8 / 22 | 1.016 | 1.10 |
| 5977135497163587712 (HD 154385) | 42 | 62.67 +- 4.49 | 40.84 | 1.535 | 62.3 | 1833.0 | 1225.7 / 41 | 0.632 | 0.67 |
| 5854501021078538496 (HD 124314) | 87 | 40.91 +- 4.58 | 29.93 | 1.367 | 21.5 | 1340.8 | 1419.7 / 86 | 1.413 | 1.56 |
| 475814314053968768 | 46 | 36.77 +- 16.87 | 30.31 | 1.213 | 9.9 | 67.7 | 690.2 / 45 | 1.221 | 1.31 |
| 3119591397430544512 | 67 | 28.77 +- 8.98 | 16.95 | 1.697 | 15.4 | 44.8 | 254.1 / 66 | 1.367 | 1.53 |

K_obs errors are the stored bootstrap errors (the formal errors are 3.7, 2.0, 1.1, 4.5 and 4.5 km/s). The fixed-shape ratios here use the stored-fit K_pred, so they differ slightly from the v1.0.0 values, which used the re-vet parallax. Corrections in v1.0.1: HD 154385 is not "near the 0.6 lower limit" (that was the fixed-shape value; K_obs/K_pred is 1.53, but the RV curve shape does not match the astrometric orbit well); the K ratio and dchi2 numbers in the notes of 4104189869561306752, 475814314053968768 and 3119591397430544512 are replaced with the stored-fit values. Every star still passes the 0.6 to 2.0 gate under both definitions. All ratios are above 1, which is what photocentre dilution by a luminous companion produces; errors in sin i, parallax or e can also produce it.

## 2. HD 18352 (466229424522231296): fit of its 76 flagged-invalid DR4 epoch RVs

All 76 epoch RVs carry rv_validity_flag false (reason 2), so the pipeline never used them. Fitted anyway, with P, e and Tp fixed to the stored astrometric fit:
- K = 37.89 +- 1.24 km/s (formal) against K_pred 30.90 km/s: ratio 1.23; omega_RV within 9.3 deg of the astrometric omega;
- chi2 drops from 1306.2 (constant) to 273.5 (73 dof): dchi2 1032.7; with the RV curve fixed to the astrometric shape and K_pred, chi2_pred 497.4 for 75 dof (dchi2 808.8);
- free-period scan (20 to 1000 d, e fixed at 0.764, free Tp): best period 116.80 d (dchi2 1030.6) against the astrometric 116.955 d; the next peak, 174.61 d, is at dchi2 588.0.

This is independent support that the 117 d orbit is real, from a different instrument channel. **Caveat:** Gaia flagged these RVs invalid, and the fit says nothing about whether the companion is dark.

## 3. Luminous-companion triage (AMRF; `scripts/v101_amrf_bias.py`, `amrf_bias.json`)

Method: Shahaf et al. 2019 (MNRAS 487, 5610) and 2023 (MNRAS 518, 2991). For a companion of mass M2 contributing a fraction beta of the G-band light, the photocentre semi-major axis is alpha = a_rel (M2/(M1+M2) - beta). The published class boundaries assume a main-sequence primary, which most of these primaries are not, so the check uses the **observed** total luminosity (G, catalog parallax, DR4 GSP-Phot A_G) and a main-sequence companion from the Pecaut and Mamajek table (v2022.04.16; not redistributed, URL and SHA-256 in DATA_MANIFEST.md). A scenario fits if some M2 gives alpha >= the observed a0/plx with the companion fainter than the whole system. Scenarios: single main-sequence companion, main-sequence triple (inner pair of two equal stars), dark companion. Tested on 24 combinations: posterior a0 p16/p50/p84 and best fit, M1 at -sigma/0/+sigma, and raw or BH1-scaled orbit size. For the hot primaries this includes a fainter B-star companion.

| star | A (AMRF) | total M_G | single MS fits | MS triple fits | nominal luminous solution |
|---|---|---|---|---|---|
| 5721956474857982080 | 2.01 | 3.46 | 0/24 | 0/24 | none: excluded |
| 4056610153216979328 | 1.49 | 5.99 | 0/24 | 0/24 | none: excluded |
| 4104189869561306752 | 0.31 | -2.86 | 19/24 | 24/24 | MS star >= 3.4 Msun, 2.8 mag fainter (7.3% of light); triple >= 2.6 Msun |
| 466229424522231296 | 0.24 | -4.12 | 24/24 | 24/24 | MS star >= 3.05 Msun (B9/late-B), 4.4 mag fainter (1.8%); triple >= 2.8 Msun |
| 5977135497163587712 | 0.36 | -4.81 | 5/24 | 20/24 | single excluded at nominal values; triple of two B stars, 10.5 Msun total, 2.9 mag fainter |
| 5854501021078538496 | 0.15 | -5.99 | 24/24 | 24/24 | MS B star >= 5.6 Msun, 4.7 mag fainter (1.3%) |
| 5953500012917549824 | 1.42 | 5.63 | 0/24 | 0/24 | none: excluded |
| 475814314053968768 | 0.92 | 1.58 | 0/24 | 6/24 | single excluded; triple only in some combinations |
| 3119591397430544512 | 0.53 | -1.76 | 7/24 | 18/24 | at the best fit a 1.17 Msun MS companion fits |

**Cannot be explained by a luminous main-sequence companion or triple in any tested combination: 5721956474857982080, 4056610153216979328, 5953500012917549824.** For the B and O primaries (4104189869561306752, 466229424522231296, 5854501021078538496, and 5977135497163587712 through a triple) a fainter B-type companion reproduces the orbit, so these remain luminous-binary candidates until a spectrum says otherwise. Limits: main-sequence companions only (an evolved or stripped companion is not covered), M1 held at the single-star catalogue value, single-band (G) light ratio.

## 4. Mass bias and primary masses (`amrf_bias.json`)

- **BH1 scaling:** our Gaia BH1 posterior median is 10.56 Msun against the published 8.69 Msun, a factor 1.215 (the independent round-2 run got 10.31, factor 1.19). Dividing our posteriors by 1.215 (CSV columns M2_bh1scaled_*) gives p16 below 2 Msun for 4104189869561306752 (1.79), 466229424522231296 (1.95) and 3119591397430544512 (1.99). 5721956474857982080 becomes 7.66 / 9.21 / 11.64 and 4056610153216979328 2.63 / 3.13 / 3.96 Msun.
- **Injection calibration:** the 35 recovered FP-budget injections (`fpb/inj_joined.csv`) give median posterior-median/true M2 1.005 (interquartile 0.95 to 1.08), and the 12 recovered round-2 injections 1.01 (range 0.98 to 1.26). Injections therefore show no upward bias. The BH1 offset (and the e offset 0.53 vs 0.432) may be specific to BH1 or to real-data systematics; the BH1-scaled masses are reported as a conservative lower bound, the unscaled ones as the injection-calibrated estimate.
- **Primary masses:** M1 comes from DR4 FLAME (5721956474857982080, 4056610153216979328, 4104189869561306752, 466229424522231296, 475814314053968768, 5953500012917549824, 3119591397430544512) or GSP-Phot (5977135497163587712, 5854501021078538496, which have no FLAME mass). The catalogue formal ranges are 1 to 4% (for example HD 18352 9.94 to 9.99 Msun, HD 154385 17.30 to 17.68 Msun), which is model-internal and not realistic for hot stars. Adopted: 10% for FGK primaries (as in the pipeline posterior) and 25% for the five primaries hotter than 10,000 K. M2 at M1 -/+ 25%: 4104189869561306752 2.11 / 2.86; 466229424522231296 2.33 / 3.18; 5977135497163587712 6.96 / 9.33; 5854501021078538496 4.23 / 5.83; 3119591397430544512 2.59 / 3.39 Msun. At M1 -/+ 10%: 5721956474857982080 10.93 / 11.27; 4056610153216979328 3.71 / 3.90 Msun.

## 5. Crowding of 4056610153216979328 (`scripts/v101_crowding.py`, `scripts/v101_crowding_physical.py`, `crowding*.json`)

DR4 `gaia_source` (queried 2026-12-14) lists 32 other sources within 5 arcsec of this G 15.51 star in a bulge field: two faint ones (dG 4.99 and 4.64, flux ratios 1.0% and 1.4%) at 0.63 and 0.86 arcsec, which fall inside the Gaia window (AL +-0.53, AC +-1.06 arcsec) on 83% and 59% of transits; 13 more of dG 4.1 to 5.4 between 1.1 and 3.7 arcsec; the two optical-pair neighbours at 3.45 (dG 3.67) and 3.59 arcsec (dG 2.03, the one with its own acceleration solution); and one at 4.99 arcsec (dG 0.91). None of the 67 transits is flagged blended; 4 are flagged multi-peak.

A static neighbour inside the window pulls the along-scan centroid by up to f/(1+f) times its along-scan offset, which changes with scan angle. Models tested on the 65 field-of-view transits:
- one blend column built from the DR4 flux ratios (hard window, or with PSF wings exp(-d/0.3 arcsec) outside it) with a free scale: blend alone improves chi2 by only 37.9 (hard) / 355.2 (soft, with an unphysical negative scale), against 1164.1 for the orbit; with the blend included the orbit still improves chi2 by 1134.4 / 833.7, a0 is 0.885 / 0.840 mas against 0.880, and a period scan with the blend included still peaks at 48.32 d;
- the full naive pull (scale fixed at 1) is excluded by the data (chi2 17,531 for the single-star model against 1345 without it), so the neighbours do not pull the centroid at that level;
- one free coefficient per window neighbour (2 columns): orbit dchi2 1131.8, best period 48.32 d;
- an unconstrained fit with a free coefficient for all 17 neighbours within 3.7 arcsec (soft) absorbs much of the signal with unphysical coefficients (up to 117): the orbit still improves chi2 by 189, but the period scan no longer picks 48 d uniquely (34.1 d at dchi2 205.6, 48.4 d at 197.5).

Assessment: static DR4 neighbours do not reproduce the 48.33 d orbit under any physically scaled model; the risk that remains is an unresolved blend closer than about 0.6 arcsec, the red-star (BP-RP 1.67) epoch-error issue, and the 42 to 51 d suspicious period window. The 3.59 arcsec neighbour's own acceleration solution is more likely contamination from this 2-mag-brighter star than the reverse; it was not modelled.

The same blend test on 5953500012917549824 (neighbours at 2.21, 2.46 and 2.96 arcsec, two of similar brightness, all outside the window) and 5854501021078538496 (0.23 arcsec, dG 6.1) leaves their orbits at dchi2 479 and 539 to 556.
