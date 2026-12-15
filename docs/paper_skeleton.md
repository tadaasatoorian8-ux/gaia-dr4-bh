# Paper Skeleton — [CANDIDATE_ID]: a dark companion in the lower mass gap from Gaia DR4 epoch astrometry and RVS velocities

*Draft skeleton, ApJ / MNRAS / A&A style. Generated 2026-12-12 (America/Los_Angeles) under the `gaia-dr4-bh` primary-source mandate (POLICY.md §3). **No candidate exists yet:** the v2 pilot funnel (91 stars) ended with 1 survivor (an evolved star, M2 ≈ 0.5–0.75 M☉, not a candidate) and 0 candidates (`pilot/pilot_summary.json`, `README.md`). Everything in `[BRACKETS]` is a placeholder. Nothing in this file may be submitted or sent outside before the independent blind rerun gate (POLICY.md §4) is passed.*

**Reading guide.** Pipeline statements are verified against `README.md`, `fetch_targets.py`, `gpu_fit.py`, `vetting.py` in this repo (v2 = commit `4300dc0`; the *v2.1 spike veto* `v_spike` is present in the working-tree `vetting.py` but **uncommitted** at the time of writing). Literature statements are verified against arXiv abstracts/full texts fetched 2026-12-12 and cited by arXiv ID. Items that could not be verified are tagged **⚠ UNVERIFIED** and collected in Appendix C.

---

## Title

**[CANDIDATE_ID]: a [M2_p50] M☉ dark companion in the lower mass gap orbiting a [SPECTRAL_TYPE] star, found in Gaia DR4 epoch astrometry and RVS radial velocities**

*(alternate)* **A candidate lower-mass-gap black hole in a [PERIOD] d orbit around Gaia DR4 [SOURCE_ID]**

---

## Abstract (draft)

We report [CANDIDATE_ID] (Gaia DR4 [SOURCE_ID]), a [SPECTRAL_TYPE] primary of mass [M1] ± [M1_ERR] M☉ and apparent magnitude G = [G_MAG] at a distance of [DISTANCE] ± [DIST_ERR] pc, in a [PERIOD] ± [PERIOD_ERR] d orbit of eccentricity e = [ECC] ± [ECC_ERR] with an unseen companion. We fit Keplerian orbits directly to Gaia DR4 epoch astrometry and Radial Velocity Spectrometer (RVS) epoch velocities, binned by field-of-view transit, and recover the orbit with an importance-sampling posterior over (P, e, T_p, ϖ). The RV semi-amplitude is K = [K_KMS] ± [K_ERR] km s⁻¹ and the mass function is f(M) = [F_M_P50] ([F_M_P05]–[F_M_P95], 5th–95th percentile) M☉. The companion mass is M2 = [M2_P50] M☉ ([M2_P05] 5th, [M2_P50] 50th, [M2_P95] 95th percentile), placing it [IN / OUTSIDE] the [GAP_DEFINITION] mass gap. High-resolution spectra from [FOLLOWUP_TELESCOPE/INSTRUMENT] ([N_EPOCHS] epochs) show no second set of lines down to a flux ratio of [FLUX_RATIO_LIMIT], and the system passes our spike, alias, parallax-shift, crowding, astrometric-mass-ratio (AMRF) and RV vetoes and a [N_BOOT]-resample bootstrap (stable fraction [BOOT_FRAC]). A blind re-analysis by [INDEPENDENT_TEAM] on [SEPARATE_SOFTWARE_STACK] [reproduces / does not reproduce] the solution. We estimate a false-positive probability of [FP_BUDGET_TOTAL] (Section 5.2). If confirmed, [CANDIDATE_ID] would be [one of N] Gaia-discovered compact objects in the [GAP_RANGE] M☉ range.

*(All numbers above are placeholders. The abstract must not be finalised until Section 4 is filled from `data/candidates.csv` and independent spectroscopy.)*

---

## 1. Introduction

**1.1 The lower mass gap.** Dynamical masses of black holes in low-mass X-ray binaries show a paucity of objects between the heaviest neutron stars and ~5 M☉: Özel et al. ([arXiv:1006.2834](https://arxiv.org/abs/1006.2834)) found a narrow distribution at 7.8 ± 1.2 M☉ and an absence of black holes in the 2–5 M☉ range that a selection effect could not explain; Farr et al. ([arXiv:1011.1459](https://arxiv.org/abs/1011.1459)) modelled the mass distribution of 20 X-ray-binary black holes. A quiet-binary mass-gap candidate was proposed from Gaia DR3 + radial velocities ([arXiv:2409.06352](https://arxiv.org/abs/2409.06352), Gaia DR3 3425577610762832384, a red giant with an ~880 d, near-circular orbit; that abstract states the X-ray-binary paucity "in the mass range of 3 to 5 solar masses"), and a 3.3 (+2.8/−0.7) M☉ black-hole candidate with a red giant was reported by Thompson et al. ([arXiv:1806.02751](https://arxiv.org/abs/1806.02751)). Gravitational waves from GW230529 constrain a compact object of 2.5–4.5 M☉ merging with a neutron star ([arXiv:2404.04248](https://arxiv.org/abs/2404.04248)). *Define the gap used in this paper:* **[GAP_DEFINITION]** — literature definitions found: 2–5 M☉ (Özel+2010), 3–5 M☉ (Wang+2024 abstract), 2.5–4.5 M☉ (GW230529 primary), and an *empirical* empty region ≈ 2.3–6.4 M☉ in Gaia DR4 (Shui+2026, below). The pipeline's own windows are M2_p50 ∈ [2, 7] M☉ and "in_gap" ∈ [2.3, 6.4] M☉ (`vetting.py`, `README.md`) — **the request's "3–5 M☉" does not match either; the manuscript must state one definition and use it consistently.**

**1.2 Gaia dormant black holes.** Gaia BH1 (a Sun-like star, M2 = 9.62 ± 0.18 M☉, P = 185.6 d, d ≈ 480 pc; [arXiv:2209.06833](https://arxiv.org/abs/2209.06833)), Gaia BH2 (a ~1 M☉ red giant, M2 = 8.9 ± 0.3 M☉, P = 1277 d, e = 0.52; [arXiv:2302.07880](https://arxiv.org/abs/2302.07880)) and Gaia BH3 (M = 32.70 ± 0.82 M☉, found in pre-release DR4 astrometry; [arXiv:2404.10486](https://arxiv.org/abs/2404.10486)) established astrometric detection of non-interacting black holes; see also Tanikawa et al. ([arXiv:2209.05632](https://arxiv.org/abs/2209.05632)). Gaia DR3 follow-up of compact-object candidates ([arXiv:2608.06453](https://arxiv.org/abs/2608.06453); [arXiv:2603.20371](https://arxiv.org/abs/2603.20371)) found many DR3 mass-function-selected candidates to be spurious or luminous (2608.06453: ~60 % of the astrometric candidates host compact objects, ~50 % of the spectroscopic candidates have spurious solutions; 2603.20371: apart from BH1, BH2 and NS1 "the Gaia orbits are incorrect for all of the stars with candidate dark companions above 2 M☉").

**1.3 Gaia DR4 (released 2 December 2026).** The Gaia Collaboration reports 26 high-confidence BH binaries selected with companion masses > 5 M☉ and > 2× the luminous star ([arXiv:2612.04279](https://arxiv.org/abs/2612.04279)); an independent RV re-assessment counts 126 DR4 BH candidates (26 solid, 29 uncertain, 71 refuted; [arXiv:2612.09953](https://arxiv.org/abs/2612.09953)); OB + BH systems are catalogued in [arXiv:2612.10109](https://arxiv.org/abs/2612.10109) and [arXiv:2612.13669](https://arxiv.org/abs/2612.13669); the archive is described in [arXiv:2612.02808](https://arxiv.org/abs/2612.02808). A calibrated lower-limit method for partial orbits is in [arXiv:2612.02630](https://arxiv.org/abs/2612.02630). *(DR4 release date: the arXiv DR4 papers are stamped 2 Dec 2026 and the ESA DR4 page says the data "is now available", but the exact release date was not stated in the ESA page text retrieved — **⚠ UNVERIFIED** to primary-source standard; README.md states 2026-12-02.)*

**1.4 What is already known about the gap in DR4 — novelty check required.** Two DR4 papers already address the gap directly and must be engaged, not ignored:
- Shui et al. ([arXiv:2612.15148](https://arxiv.org/abs/2612.15148), 9 Dec 2026): a vetted sample of 1,899 binaries with main-sequence primaries shows "a clear and empty gap from ~2.3 to ~6.4 solar masses".
- Shahaf et al. ([arXiv:2612.15890](https://arxiv.org/abs/2612.15890), 9 Dec 2026): within 2 kpc "we find no credible source in the mass range between these [NS] candidates and the systems with black-hole companions".

Any discovery claim for [CANDIDATE_ID] must be positioned against these results (e.g., **[WHY_THIS_OBJECT_IS_NOT_IN_THEIR_SAMPLES: wider distance? giant primary? unclosed orbit?]**). The pipeline's distinguishing selection is Slice A: acceleration-only stars *without* a DR4 orbit (Section 2.2).

**1.5 This work.** [One paragraph: object, why it escaped the consortium catalogues, headline result, structure of the paper.]

---

## 2. Data

### 2.1 Gaia DR4 products
- **Epoch astrometry** (DataLink `EPOCH_ASTROMETRY`): along-scan centroid positions with errors, scan position angles, observation times; per-CCD usage flags (`EPOCH_FLAGS_NSS` where available).
- **RVS epoch RVs** (DataLink `EPOCH_PARAMETERS_RVS_SINGLE`): per-transit RVs with `rv_validity_flag`. RV usability is **not** inferred from `has_epoch_rv` (≈99.8 % "true" in the pilot); we count valid epoch RVs after download (`rv_usable` = ≥ 8 valid RVs; `needs_ground_rv` otherwise).
- Source IDs exceed 2⁵³ and are never passed through floating point.

### 2.2 Target slice (`fetch_targets.py`)
**Slice A ("prime")**: `gaiadr4.nss_acceleration_astro` solutions with `parallax > 0.5` mas, `parallax_over_error > 5`, `has_epoch_astrometry = 'true'`, retrieved in equal-area `source_id` chunks (default 3000), joined to `all_source_flags`, `spurious_signal`, `ap_xp` (FLAME/GSP-Phot masses, `logg_gspphot`, `evolstage_flame`) and `all_source_rvs`.

| Table | Value |
|---|---|
| Base stars, parallax > 0.5 & parallax/σ > 5 (all-sky estimate, `count_estimate.log`) | 153,793,826 |
| Acceleration-only with no orbit (`accel_noorb`) | **361,925** |
| …of which with epoch astrometry + RV (`accel_noorb_ea_rv`) | 361,303 |
| Slice A after exclusions (`selection_log.csv`) | **[N_SLICE_A]** *(full-sky run not yet done; pilot-derived estimate must not be quoted as measured)* |
| Slice B (extended high-RUWE / anomalous pool, optional) | [N_SLICE_B] |
| Giant stream (`logg_gspphot < 3.8` or `evolstage_flame ≥ 420`) | [N_GIANTS] |

**Exclusion table** (stars in any of these tables are dropped; `EXCLUDE` in `fetch_targets.py`):

| Table | N removed |
|---|---|
| `nss_two_body_orbit`, `nss_two_body_orbit_supp` | [N] |
| `nss_multiple_orbits`, `nss_multiple_orbits_supp` | [N] |
| `rvs_two_body_orbit` | [N] |
| `rv_combined_orbital_solutions` | [N] |
| `nss_vim_fl` | [N] |
| `nss_resolved_pair`, `nss_resolved_pair_supp` | [N] |

**Contaminant flags** (recorded; not all are vetoes — `CONTAM`): `vari_eclipsing_binary` (`c_eb`), `vari_long_period_variable` (`c_lpv`), `vari_compact_companion` (`c_cc`), `optical_pair` (`c_optpair`), `nss_non_linear_spectro` (`c_nlspectro`), `bh_two_body_orbit` (`c_bhcat`), and the `spurious_signal` columns.

| Flag | N flagged | Used as veto? |
|---|---|---|
| `c_eb` | [N] | yes (`v_eclipsing`) |
| `c_lpv` | [N] | yes (`v_lpv`) |
| `c_cc`, `c_optpair`, `c_nlspectro`, `c_bhcat` | [N] | flags only |

### 2.3 Pilot and validation samples
91-star pilot (100 fetched, 9 excluded under the v2 exclusions) and four validation sources fitted from *raw epoch files with no DPAC flags*: Gaia BH1, Gaia BH3, BHOI-123 (vetoed: `v_parallax`, `v_triple`) and one high-RUWE star (vetoed).

### 2.4 Follow-up high-resolution spectroscopy (placeholders)
| Epoch | Date (UTC) | Telescope / instrument | R | S/N | Exposure | RV [km s⁻¹] | Programme ID |
|---|---|---|---|---|---|---|---|
| 1 | [DATE] | [e.g., Keck I/HIRES, VLT/UVES, VLT/X-shooter, FEROS] | [R] | [SNR] | [s] | [RV ± err] | [PROGRAMME_ID] |

Instrument availability at the time of writing (official pages, 2026-12-12): Keck HIRES, LRIS, KCWI, NIRC2 offered in 2027A; **ESI hibernated after 26A**; VLT UVES, X-shooter, FLAMES, GRAVITY, MUSE, ESPRESSO offered in P118 (see `keck_vlt_targets.md`).

### 2.5 Data and code availability
Raw epoch-file SHA-256 checksums **[CHECKSUM_MANIFEST]**, pinned environment (git SHA, Python, PyTorch, CUDA, lockfile) **[ENV_SNAPSHOT]**, and the blind-rerun package **[BLIND_RERUN_PACKAGE]** (POLICY.md §4).

---

## 3. Methods

### 3.1 FOV-transit binning
Epoch rows of one source are binned to field-of-view transits (`gpu_fit.bin_astro`). The scan angle ψ of a bin is a **circular** weighted mean. Per-CCD selection follows `EPOCH_FLAGS_NSS` (`al_used`, `al_ccd_used`) when present; otherwise `used_by_agis_al` plus a robust 3σ clip, |w − median| ≤ 3·√(σ² + MAD²) with MAD scaled by 1.4826.

### 3.2 Model and five-parameter pre-whitening
For θ = (P, e, T_p) the along-scan model is
w_k = Δα* s_k + Δδ c_k + ϖ f_k + μ_α* τ_k s_k + μ_δ τ_k c_k + (B X + G Y) s_k + (A X + F Y) c_k,
with X = cos E − e, Y = √(1−e²) sin E, and, for RVs, v_j = γ + c₁Ẋ_j + c₂Ẏ_j. Linear parameters (including parallax) are profiled out by batched weighted normal equations. A 5-parameter single-star solution is first subtracted ("pre-whitening", `gpu_fit.prewhiten`), and the single / acceleration / jerk (5/7/9-parameter) ladder is retained for ΔBIC tests (`accel_chi2`). T_p is relative to J2017.5 (REF_DAYS = 2739.375 d from J2010.0).

### 3.3 GPU float32 coarse scan → float64 top-k → Powell refinement
1. **Coarse scan (float32, GPU).** Grid P = 20–12,000 d (2,500 log-spaced values), e ∈ {0, 0.15, 0.30, 0.45, 0.60, 0.75, 0.90}, 16 phase offsets; Jacobi-scaled normal equations with ridge 10⁻⁵ (speed only).
2. **Top-k rescoring (float64, no ridge).** The 48 best distinct periodogram peaks (log-period separation 0.03) are rescored in float64 with ridge ≈ 0.
3. **Local refinement (float64).** For the best 3 distinct peaks: a zoom grid (21 P-values × 9 e-values × 11 T_p-values around the current best, halved over 5 iterations) followed by a Powell polish in (ln P, e, T_p/P), with e capped at 0.97. Alias peaks (Δχ²_alt1/2), grid-edge flags (`edge_P`, `edge_e`) and an "unclosed" flag (P > data span) are recorded.
4. Thiele–Innes → Campbell elements, with an ω/Ω fold fix against the RV ω (ω mod 180°).

Validation: BH3 float32+float64 top-k matches a full float64 fit to 0.05 % in P (README). *(Mixed-batch float32 test: `test_mixed_batch_f32.py`.)*

### 3.4 Nonlinear importance-sampling posterior
`gpu_fit.posterior`: population-Monte-Carlo importance sampling over (P, e, T_p, ϖ) with the linear parameters drawn from their conditional Gaussian, yielding a₀, ϖ, f(M) and M2 percentiles (5/50/95). Parallax bias uses the catalogue `tentative_parallax_bias`. Effective sample size must be ≥ 200 (`v_ess`). For unclosed orbits (P > span) M2_p50 is prior-driven, so only the lower bound **M2_min = M2_p05** is used.

### 3.5 Calibrated DR4 crowding cut
DR3's fixed cutoff (0.1) is invalid for DR4. `calibrate_crowding.py` bins a clean DR4 sample by G and stores the 99th percentile of `ipd_gof_harmonic_amplitude`, `ipd_frac_multi_peak` and `ipd_frac_odd_win` in `crowd_calibration.csv`; `v_crowding` flags any star exceeding at least one interpolated p99 threshold (`vetting.crowd_thresholds`).

### 3.6 Vetoes (`vetting.py`)
**Stage 1 (all stars):**
| Veto | Definition |
|---|---|
| `v_fit` | fit status ≠ ok |
| `v_parallax` | |ϖ_fit − ϖ_ref| > 5σ (σ² includes a 0.03 mas floor) or > 30 % |
| `v_alias` | best period within 0.5/t_span (in frequency) of 365.25, 182.625, 62.97, 121.75 or 91.31 d, or a Gaia-year/precession beat of an alternative peak with Δχ² < 16; non-1-yr special-period matches are rescued only by an independent RV orbit (≥ 8 RVs, K/σ_K ≥ 3, K_obs/K_pred ∈ [0.6, 1.6], ω within 45° mod 180°) |
| `v_scanangle` | P < 365.25 d and `astro_scanangle_ampl35_over_error` ≥ 5 |
| `v_eclipsing`, `v_lpv` | contaminant cross-matches |
| `v_crowding` | Section 3.5 |
| `v_edge` | best fit on the P-grid edge or the e = 0.97 cap |
| `v_spike` *(v2.1; uncommitted)* | ΔBIC after removing the 3 most influential transits ≤ 10 — introduced after the pilot showed an e ≥ 0.95 pile-up of fits driven by a handful of outlier transits (`diagnose_e_pileup.py`, `pilot/e_pileup_diagnosis.md`) |

**Stage 2 (shortlist, posterior):**
| Veto | Definition |
|---|---|
| `v_signif` | not (a₀ significance > 5 and ΔBIC > 10 vs single-star and vs acceleration models) |
| `v_triple` | AMRF_p05 ≤ A_triple (main-sequence primaries only; giants are not given a MS-triple test) |
| `v_rv` | ≥ 8 valid RVs and K_obs/K_pred outside [0.6, 1.6] and |K_obs − K_pred| > 3σ |
| `v_ess` | posterior ESS < 200 |

*Caveat (README):* A_triple uses an approximate main-sequence G-band mass–luminosity table (Pecaut & Mamajek-based interpolation), **not** the exact Shahaf+ limits; ω vs ω_RV is diagnostic only.

### 3.7 Bootstrap
Resample FOV transits with replacement ([N_BOOT], default 1000; 300 on low-RAM machines) and rescan around P; stability = fraction whose best period stays within ±10 % of P (closed orbits) or ±40 % (unclosed). **Candidate** = survivor ∧ boot_frac ≥ 0.8 ∧ M2_p50 ∈ [2, 7] M☉ ∧ M2_min ≥ 1.4 M☉ (README).

### 3.8 Validation on known systems
BH1 recovered with M2 p05/p50/p95 = 9.17/10.58/12.68 M☉ (published joint-fit value 9.62 ± 0.18 M☉; arXiv:2209.06833); BH3 recovered as an unclosed giant-stream survivor with M2 = 30.95/31.98/33.03 M☉ (published 32.70 ± 0.82 M☉; arXiv:2404.10486). **⚠ The README quotes "published 8.69" for BH1 and "published 31.11" for BH3; these do not match the discovery-paper abstracts above and must be traced to their source (possibly DR4 catalogue values) before this table is used.**

### 3.9 Independent blind rerun on a separate software stack
[Describe: raw-file package + frozen protocol handed to **[INDEPENDENT_GROUP]**, who implement the fit **[LANGUAGE / LIBRARY, e.g., JAX / Julia / emcee / orbitize / Gaia's own NSS code]** without access to our outputs; agreement criteria **[|ΔP|/P, Δe, ΔM2 thresholds]**; result **[PASS/FAIL]**.] Hard gate before any external outreach (POLICY.md §4).

### 3.10 Reproducibility
SHA-256 manifest of raw epoch files; pinned lockfile and commit SHA; Gaia archive access mode (anonymous 50-ID batches vs authenticated 5,000-ID batches). Float32 coarse scan and float64 refinement settings above are part of the manifest.

---

## 4. Results

### 4.1 Selection funnel
| Stage | Pilot (v2, 91 stars; `pilot/pilot_summary.json`) | Full run |
|---|---|---|
| Fitted | 91 | [N] |
| Pass Stage 1 | 25 (v2) / 23 (v2.1 working tree, `pilot/funnel.txt`) | [N] |
| Posterior run | 25 / 23 | [N] |
| Survivors | 1 (evolved; M2 ≈ 0.5–0.75 M☉) | [N] |
| Bootstrap-stable | 1 | [N] |
| **Candidates** | **0** | **[N]** |

Veto counts, pilot v2 (every veto counted on all 91 stars): parallax 1, alias 4, scan-angle 11, eclipsing 0, LPV 0, crowding 14, edge 61 (52 at e = 0.97 cap; 15 at P-grid edge), signif 48, triple 43, rv 9. (v2.1 working tree adds `v_spike` = 24; alias 9, signif 47, triple 44, rv 10.)

### 4.2 Astrometric + RV orbital solution — [CANDIDATE_ID]
| Parameter | Value (p50, 5th–95th) | Source |
|---|---|---|
| Period P [d] | [P] ([P05]–[P95]) | astrometry + RV |
| Eccentricity e | [E] ([E05]–[E95]) | |
| Periastron T_p [d relative to J2017.5] | [TP] | |
| Photocentre semi-major axis a₀ [mas] | [A0] | |
| Inclination i [deg] | [INC] | |
| ω, Ω [deg] | [OMEGA_w], [OMEGA_W] | ω mod 180° vs RV (diagnostic) |
| Parallax ϖ [mas] (fitted; bias-corrected) | [PLX] | |
| Distance [pc] | [DISTANCE] | |
| RV semi-amplitude K [km s⁻¹] | [K] | RVS + ground |
| Systemic velocity γ [km s⁻¹] | [GAMMA] | |
| Mass function f(M) [M☉] | [FM_P50] ([FM_P05]–[FM_P95]) | |
| AMRF | [AMRF] (A_triple = [A_TRIPLE]) | |
| K_obs / K_pred | [KRATIO] | |
| **Companion mass M2 [M☉]** | **[M2_P05] / [M2_P50] / [M2_P95]** | closed orbit; or **M2_min = [M2_MIN]** if unclosed |
| Bootstrap stable fraction | [BOOT_FRAC] | |
| Posterior ESS | [ESS] | |

### 4.3 Primary star
| Property | Value | Method |
|---|---|---|
| Gaia G, BP − RP | [G_MAG], [BP_RP] | DR4 |
| T_eff, log g, [Fe/H] | [TEFF], [LOGG], [FEH] | [GSP-Phot / spectra] |
| Mass M1 (FLAME → GSP-Phot → MS M_G fallback, `M1_src`) | [M1] | |
| Stream | [ms / giant] | |
| Spectral type | [SPECTRAL_TYPE] | |
| Variability / activity | [TESS / ZTF / Gaia photometry result] | |

### 4.4 Dark-companion constraints
- **Luminous companion limit** from [FOLLOWUP_TELESCOPE] spectra: no second spectrum to a flux ratio of [FLUX_RATIO] in [BAND]; method [disentangling / CCF / TODCOR].
- **Hierarchical triple (unresolved MS+MS pair) limit:** AMRF_p05 = [X] vs A_triple = [Y] (approximate M-L; Section 3.6).
- **Photometric / SED limit** on a luminous companion: [UV/optical/IR SED, SED-fit].
- **Alternative companions** (WD, NS, stripped star, binary BH): [limits].

### 4.5 Robustness
Bootstrap [BOOT_FRAC]; alias peaks [P_alt1/P_alt2, Δχ²]; with/without RVs; with/without top-3 transits (v_spike); blind-rerun comparison [TABLE].

---

## 5. Discussion

### 5.1 Formation channels for 3–5 M☉ ("gap") black holes
Discuss, with citations to be completed after reading each primary paper: (i) fallback/ delayed-explosion models that set the gap and the alternative of strong natal kicks that unbind lower-mass BHs from binaries — Shui et al. 2612.15148 conclude "either stellar evolution only produces black holes above ~5 solar masses, or lower-mass black holes are produced but receive strong natal kicks that unbind them from binaries" (verified from abstract); Wang et al. 2409.06352 invoke the same kick argument; (ii) mass-ratio constraints from the Gaia BH sample (Rowan et al., [arXiv:2612.16140](https://arxiv.org/abs/2612.16140): 21 Gaia BH binaries with q ≈ 0.01–0.1); (iii) merger / accretion-induced collapse and WD-merger products ([arXiv:2612.11420](https://arxiv.org/abs/2612.11420) on Gaia BH21, **title-only verified**); (iv) BH vs NS discrimination at the 2–3 M☉ boundary (GAMS: ~300 NS candidates with 1.2–2.5 M☉ companions, 2612.15890; the 1.90 ± 0.04 M☉ neutron-star candidate of 2402.06722). **[NARRATIVE: place [CANDIDATE_ID] relative to these.]** Papers [2612.11908](https://arxiv.org/abs/2612.11908) (Olejak+), [2612.10168](https://arxiv.org/abs/2612.10168) (Gholamhoseinian & Wadekar) and [2612.09223](https://arxiv.org/abs/2612.09223) (Vijaykumar+) were seen by title only — **read before citing**.

### 5.2 False-positive budget (summary — full table in the written budget)
| Channel | Mechanism | Mitigation in this pipeline | Quantified rate / limit |
|---|---|---|---|
| Crowding / IPD blends | image-parameter-determination errors mimic orbital motion | calibrated DR4 p99 cuts (3 indicators, by G) | [FP_CROWD] (pilot: 14/91 flagged) |
| Period / scan-angle aliases | Gaia-year, half-year and ~62.97 d precession beats; scanning-law structure | `v_alias`, `v_scanangle`, alias peaks | [FP_ALIAS] (pilot v2: alias 4/91, scan-angle 11/91) |
| Correlated / red noise | non-white residuals inflate significance | ΔBIC vs single & acceleration models, a₀ significance from posterior, bootstrap | [FP_RED] |
| Parallax-shift fakes | fitted ϖ differs from catalogue ϖ | `v_parallax` (5σ or 30 %) | [FP_PLX] |
| Grid-edge / e-cap fits | noise fits run to e = 0.97 or the P-grid edge | `v_edge`, `v_spike` | [FP_EDGE] (pilot: 61/91 flagged — dominant noise mode) |
| Outlier-driven fits | a handful of transits dominate χ² | leave-top-3-transits ΔBIC (v2.1) | [FP_SPIKE] |
| Hierarchical triple / luminous companion | unresolved MS+MS pair mimics a dark mass | AMRF vs A_triple (approximate M-L), RV amplitude ratio, spectra | [FP_TRIPLE] |
| Photocentre dilution | luminous companion biases a₀ and K | K_obs/K_pred, flux-ratio limit | [FP_DILUTION] |
| Systematics outside the model | scanning-law, calibration | independent blind rerun | [FP_SYS] |
| **Total** | | | **[FP_BUDGET_TOTAL]** |

Look-elsewhere correction: [N_TRIALS = number of fitted stars] → [GLOBAL_SIGNIFICANCE]. (Cf. Çetin 2612.02630, who sets Δχ² ≥ 53 for a per-star false-detection probability ≲ 10⁻⁶ at 1.5 × 10⁸ stars; this pipeline uses ΔBIC > 10 and a₀ significance > 5 and therefore needs its own calibration — **[SIMULATION_STUDY]**.)

### 5.3 Implications for the mass-gap population
[If [CANDIDATE_ID] is confirmed: number of known Gaia-discovered gap objects; compare with the empty gap reported in DR4 binaries (2612.15148, 2612.15890); selection-function discussion (distance, G, P, unclosed orbit); expected yield for the full Slice A (**[N_EXPECTED]** — the project's current extrapolation from the 91-star pilot predicts few mass-gap objects; pilot had 0).]

### 5.4 Limitations
Pipeline approximations (A_triple M-L table; parallax fitted jointly, not re-derived independently; M2_min is a posterior-based approximation of Çetin's certified lower bound — README "Caveats"); RV coverage (`needs_ground_rv` for most pilot stars: 53/91); no independent spectroscopy yet **[UPDATE]**.

---

## 6. Conclusion
[Two-to-four sentences: object, mass with percentiles, independent confirmation status, false-positive budget, and what DR4 follow-up (spectroscopy, DR5) would settle.]

---

## Acknowledgements
This work has made use of data from the European Space Agency mission Gaia (<https://www.cosmos.esa.int/gaia>), processed by the Gaia DPAC. [Follow-up facility acknowledgements: Keck, ESO programme IDs — required wording per facility.]

## Appendix A — Pipeline summary (repo)
`calibrate_crowding.py` → `fetch_targets.py` → `run_hunt.py` → `vetting.py`; libraries `gpu_fit.py`, `gaia_tap.py`; validation `validate_v2.py`, `positive_control.py`. SQLite (WAL) checkpoint per batch; resumable fetch. Windows 11 + RTX 5070 Ti (driver ≥ 570, sm_120, PyTorch cu128) is the documented GPU target.

## Appendix B — Sign-off checklist (Red-Teamer acknowledged 2026-12-12)
- [ ] Raw DR4 epoch-file SHA-256 manifest + pinned environment snapshot (git SHA, Python, PyTorch, CUDA, lockfile)
- [ ] Written, quantitative false-positive budget (crowding/IPD blends, period/scan-angle aliases, correlated/red noise, parallax-shift fakes, grid-edge fits, hierarchical-triple/luminous-companion impostors)
- [ ] Independent blind rerun on a separate software stack by someone outside the loop — **hard gate before external outreach**
- [ ] Every number, paper title, arXiv ID, PI affiliation, telescope access and deadline re-verified against a primary source

## Appendix C — Unverified items and discrepancies in this skeleton
1. **Mass-gap definition**: request says 3–5 M☉; pipeline uses [2, 7] / [2.3, 6.4] M☉; literature varies (Section 1.1). Choose one.
2. **README "published" masses** (BH1 8.69, BH3 31.11 M☉) disagree with discovery-paper abstracts (9.62 ± 0.18; 32.70 ± 0.82 M☉).
3. **DR4 release date (2 Dec 2026)**: stamped on arXiv DR4 papers, but not stated in the ESA DR4 page text retrieved.
4. **Slice A size after exclusions**: not yet measured on the full sky; only the pre-exclusion `accel_noorb` = 361,925 is in `count_estimate.log`.
5. **v2.1 results** (`v_spike`, pilot refit) are uncommitted/in progress; Section 3.6/4.1 v2.1 numbers come from the working tree (`pilot/funnel.txt`).
6. **A_triple** uses an approximate M-L table, not published Shahaf+ limits.
7. Papers cited by title only: 2612.11420, 2612.11908, 2612.10168, 2612.09223.
8. **Novelty**: the DR4 gap is already reported as empty (2612.15148; 2612.15890). A discovery claim needs an explicit explanation of how [CANDIDATE_ID] escapes those samples.
