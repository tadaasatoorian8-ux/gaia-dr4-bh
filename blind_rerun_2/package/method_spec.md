# Method specification: dark-companion orbit search in Gaia DR4 epoch astrometry (blind rerun 2)

This document specifies the method completely enough to reimplement it from scratch without seeing any of the original code.
It contains equations, grids and thresholds only. It deliberately contains no results.
Any place where the spec is ambiguous is a free choice: record what you chose in your notes (see README.md, "Notes").

Conventions: times in days; angles in degrees unless stated; astrometric quantities in mas; masses in solar masses; RVs in km/s.
Gaia source_id values exceed 2^53. Always store them as 64-bit integers or strings, never as floating point.

---------------------------------------------------------------------------------------------------------------------------------
## 1. Data

### 1.1 Products (public Gaia DR4, released 2026-12-02)
* EPOCH_ASTROMETRY: one row per field-of-view (FOV) transit. Per-CCD arrays (list-valued columns) include
  obs_time_tcb (ns since J2010.0, TCB), scan_pos_angle (deg), centroid_pos_al (mas), centroid_pos_error_al (mas) and used_by_agis_al (bool).
  Scalar per-transit columns include parallax_factor_al and transit_id.
* EPOCH_PARAMETERS_RVS_SINGLE: one row per RVS transit: obs_time_rv (days since J2010.0), radial_velocity, radial_velocity_error,
  rv_validity_flag, rv_outlier_probability, and others.
* Per-star metadata from gaiadr4.gaia_source, gaiadr4.nss_acceleration_astro (acceleration-solution parallax), gaiadr4.spurious_signal,
  gaiadr4.ap_xp (FLAME / GSP-Phot masses, extinction, logg, evolutionary stage), and the variability tables. For this rerun the
  needed columns are supplied in targets_meta.csv (section 1.5).

### 1.2 Access route A: ESA bulk Parquet CDN (anonymous, no login)
* Base URL: https://cdn.gea.esac.esa.int/Gaia/gdr4/
* Epoch astrometry: <base>Golden_sample/EpochAstrometryGoldenSample/   (only the "golden sample" exists on the CDN, roughly G < 16)
* Epoch RVs:       <base>Spectroscopy/RvsEpochParametersSingle/
* Each product directory has a listing: <dir>/_data_file_sizes.txt, lines of "<relative path><TAB><size in bytes>", for example
  ./data/region=000/sector_001/EpochAstrometryGoldenSample_000_001_001.parquet<TAB>314786060
* Layout: <dir>/data/region=<R>/sector_001/<ProductName>_<R>_001_<NNN>.parquet. Rows are sorted by source_id.
* Region code R: take hp = source_id >> 35 (HEALPix level-12, nested). For level L = 0, 1, 2, ...: idx = hp >> (2*(12-L));
  R_L = one character for the base pixel (idx >> 2L), written in "0123456789AB", followed by L base-4 digits of idx (most significant first).
  The directory depth varies: use the deepest R_L that appears in the listing.
* The files are large (about 300 MB). Use HTTP Range requests and the Parquet footer's per-row-group source_id min/max statistics so that
  only the row groups that contain your ids are read. Adjacent row groups can share a boundary source_id: de-duplicate on (source_id, transit_id).

### 1.3 Access route B: Gaia archive DataLink (anonymous works; slow)
  https://gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE=EPOCH_ASTROMETRY&ID=<id>[,<id>...]&RELEASE=Gaia%20DR4&FORMAT=csv&DATA_STRUCTURE=DATAMODEL_GAIA&VALID_DATA=false
  Same with RETRIEVAL_TYPE=EPOCH_PARAMETERS_RVS_SINGLE. GET or POST both work. Anonymous use: keep about 50 ids per request or fewer.
  DATA_STRUCTURE=RAW returns HTTP 500; use DATAMODEL_GAIA. DataLink CSV has more columns than the CDN Parquet. Only the columns in 1.1 are used.
* Metadata: ADQL via TAP at https://gea.esac.esa.int/tap-server/tap (sync or async).

### 1.4 Files supplied in this package
**Round 2: every id in this package is a blinded label, not a Gaia source_id** (all values are above the largest possible DR4 source_id).
Routes A and B (1.2, 1.3) therefore cannot be used to re-download these stars; they are kept for completeness only. Fit every star from the
supplied files. ra0 and dec0 are blanked (NaN) in the epoch files; they are not used by the method. Integrity: sha256sum -c SHA256SUMS.

epoch/astro_<source_id>.csv and epoch/rv_<source_id>.csv for every id in target_list.txt, in the CDN column set. List columns are written
as "(v1, v2, ...)" strings with NaN for missing values; booleans are true/false. An rv_ file may be missing or contain only invalid epochs.

### 1.5 targets_meta.csv columns used
parallax, parallax_error, tentative_parallax_bias, acc_parallax, acc_parallax_error (acceleration-solution parallax), phot_g_mean_mag, ruwe,
ipd_frac_multi_peak, ipd_gof_harmonic_amplitude, ipd_frac_odd_win, astro_scanangle_ampl35_over_error, mass_flame, mass_gspphot, ag_gspphot,
evolstage_flame, logg_gspphot, c_eb (in vari_eclipsing_binary), c_lpv (in vari_long_period_variable), c_optpair (flag only).

---------------------------------------------------------------------------------------------------------------------------------
## 2. Per-star preprocessing

### 2.1 FOV binning of the epoch astrometry
For each transit row:
1. CCD selection: keep CCDs with used_by_agis_al true, finite centroid_pos_al, finite centroid_pos_error_al > 0, finite time and scan angle.
2. Robust clip (only if at least 4 CCDs remain): med = median(w), MAD = 1.4826 * median(|w - med|); keep CCDs with
   |w - med| <= 3 * sqrt(err^2 + MAD^2) (err = that CCD's centroid_pos_error_al).
3. With weights u = err^-2 over the kept CCDs:
   t   = weighted mean of obs_time_tcb, converted to days, minus REF, where REF = 2739.375 d (J2017.5 - J2010.0). So t is in days relative to J2017.5.
   w   = weighted mean of centroid_pos_al;  sigma = (sum u)^(-1/2)
   psi = circular weighted mean of scan_pos_angle: atan2(sum u sin psi_i, sum u cos psi_i)
   f   = parallax_factor_al of the transit.
4. A star needs at least 12 FOV transits, otherwise status "no_astro".
N = number of FOV transits. t_span = max(t) - min(t).

### 2.2 RV cleaning
Keep epochs with rv_validity_flag true, rv_outlier_probability <= 0.5 (or missing), finite radial_velocity, finite radial_velocity_error > 0.
Fewer than 3 kept epochs means the star has no RVs. RV epoch time: obs_time_rv - 2739.375 (days relative to J2017.5). n_rv = number kept.

---------------------------------------------------------------------------------------------------------------------------------
## 3. Model

### 3.1 Along-scan astrometry (1-D)
With s = sin(psi), c = cos(psi), tau = t / 365.25:
  w = da* s + dd c + plx f + mua* tau s + mud tau c + (B X + G Y) s + (A X + F Y) c
Keplerian part: mean anomaly M = 2 pi (t - Tp) / P; solve E - e sin E = M to machine precision;
  X = cos E - e,  Y = sqrt(1 - e^2) sin E.
A, B, F, G are the Thiele-Innes constants of the photocentre orbit (mas). For fixed (P, e, Tp) the model is linear in the 9 parameters
(5 astrometric + 4 Thiele-Innes). Solve them by weighted least squares (weights sigma^-2). chi2_astro(P, e, Tp) is the profiled chi2.
Before searching, the 5-parameter single-star model may be subtracted (pre-whitening). That is optional, since the full fit re-estimates all 9.
Reported parallax plx_fit = the fitted parallax of the 9-parameter model at the best orbit.

### 3.2 RVs (if the star has RVs)
  v = gamma + K [cos(nu + omega) + e cos(omega)],  nu = true anomaly.
This is linear in (gamma, K cos omega, K sin omega). Profile them out the same way. chi2_rv is added to chi2_astro, giving total chi2.
The period search uses astrometry + RV jointly when RVs exist.

### 3.3 Reference chi2 ladder (no orbit)
chi2_5p: 5-parameter model. chi2_9p: 5 parameters + acceleration (0.5 tau^2 s, 0.5 tau^2 c) + jerk (tau^3/6 s, tau^3/6 c). Astrometry only.

### 3.4 Thiele-Innes to Campbell
u = (A^2 + B^2 + F^2 + G^2) / 2,  v = A G - B F,  a0 = sqrt(u + sqrt(u^2 - v^2)),  cos i = v / a0^2,
omega + Omega = atan2(B - F, A + G),  omega - Omega = atan2(-B - F, A - G).
(omega, Omega) and (omega + 180, Omega + 180) give the same astrometric signal. Fold Omega into [0, 180).

---------------------------------------------------------------------------------------------------------------------------------
## 4. Orbit search (per star)
1. Grid: P log-uniform from 20 d to 12000 d with 2500 points; e in {0, 0.15, 0.30, 0.45, 0.60, 0.75, 0.90}; 16 periastron phases
   Tp = (k/16) P, k = 0..15. Evaluate the profiled chi2 on every grid node (a coarse single-precision pass is acceptable).
   Periodogram = min over (e, phase) of chi2 at each P.
2. Keep up to 48 distinct periodogram minima (lowest chi2 first; each at least 0.03 apart in ln P from those already kept), and rescore all
   (e, phase) nodes at those periods exactly in double precision.
3. From those, take the 3 best distinct periods (more than 0.1 apart in ln P) and refine each locally in (P, e, Tp) to the chi2 minimum
   (any optimizer; e is constrained to [0, 0.97]). The best of the three is the solution (P, e, Tp, chi2).
   The other two are P_alt1 and P_alt2, with dchi2_alt = |chi2_alt - chi2_best|, sorted by dchi2.
4. Report chi2 at your best orbit. Our acceptance test checks that it is equal to or lower than the reference value.
5. is_unclosed = P > t_span.
Linear-only uncertainty for screening: s2 = max(1, chi2_astro / (N - 12)); covariance of (A, B, F, G) times s2 propagated to a0 (Monte Carlo);
a0_signif = a0 / sigma(a0).

---------------------------------------------------------------------------------------------------------------------------------
## 5. Masses
* Bias-corrected parallax: plx_corr = plx_fit - tentative_parallax_bias (use 0 if missing).
* Mass function: f_M = (a0 / plx_corr)^3 / P_yr^2, P_yr = P / 365.25.
* Dark-companion mass M2 solves M2^3 / (M1 + M2)^2 = f_M. The companion contributes no light, so the photocentre orbit is the primary's orbit.
* M1 (primary mass), in priority order: mass_flame; else mass_gspphot; else from the main-sequence absolute magnitude
  M_G0 = G + 5 log10(plx_corr / 100) - ag_gspphot (ag = 0 if missing), interpolated in this table (Pecaut and Mamajek 2013, approximate):
  M  : 0.10 0.15 0.20 0.30 0.40 0.50 0.60 0.70 0.80 0.90 1.00 1.10 1.20 1.40 1.60 1.80 2.00 2.20 2.50
  M_G: 13.9 12.6 11.6 10.4 9.4  8.5  7.6  6.8  6.0  5.3  4.7  4.3  3.9  3.1  2.5  2.0  1.5  1.1  0.6
* Evolved primary: logg_gspphot < 3.8 or evolstage_flame >= 420.

---------------------------------------------------------------------------------------------------------------------------------
## 6. Posterior
Sample (ln P, e, Tp) (any correct sampler: importance sampling, MCMC or nested sampling). Priors are flat in ln P, flat in e on [0, 0.97] and flat in
periastron phase. Likelihood is proportional to exp(-0.5 [chi2_astro / s2 + chi2_rv]), where s2 is computed once from the best-fit chi2_astro as in section 4.
For each (P, e, Tp) draw, also draw the 9 astrometric linear parameters from their conditional Gaussian (WLS solution and covariance times s2).
Then for each draw compute a0, plx = parallax draw - tentative_parallax_bias, f_M, and M2, using M1 ~ Normal(M1, 0.10 M1) truncated at 0.08.
Report the 5/16/50/84/95 percentiles of P, e, a0, f_M and M2, and an effective sample size (ESS; for MCMC, the ESS of ln P).
Posterior a0 significance: a0_signif_post = a0_p50 / ((a0_p84 - a0_p16) / 2).
ESS must be at least 200, otherwise the percentiles are not trusted (gate 6 in section 8).

---------------------------------------------------------------------------------------------------------------------------------
## 7. Stage-1 vetoes (from the best fit; report each as 0/1)
* v_fit: no valid fit.
* v_parallax: ref = acc_parallax if present, else parallax (with its error); sigma = sqrt(plx_fit_err^2 + ref_err^2 + 0.03^2);
  veto if |plx_fit - ref| / sigma > 5 or |plx_fit - ref| / ref > 0.30.
* v_alias:
  - Special periods P_s in {365.25, 182.625, 121.75, 91.31, 62.97} d: match if |1/P - 1/P_s| < 0.5 / max(t_span, 30).
    A match at any P_s except 365.25 is rescued (not vetoed) if all of the following hold: n_rv >= 8, K_obs / sigma(K_obs) >= 3,
    0.6 <= K_obs / K_pred <= 1.6, and omega_astrometric vs omega_RV differ by < 45 deg modulo 180. K_pred is defined in 8.5.
  - Beat aliases: veto if P_alt1 or P_alt2 has dchi2_alt < 16 and is related to P by |f_alt - |f + s y|| / f_alt < 0.03 for some
    y in {1/365.25, 2/365.25, 1/62.97} and s = +1 or -1 (f = 1/P).
* v_scanangle: P < 365.25 and astro_scanangle_ampl35_over_error >= 5.
* v_eclipsing: c_eb.  v_lpv: c_lpv.
* v_crowding: thresholds by G from crowd_calibration.csv (columns g_lo, g_hi, hg_p99, mp_p99, ow_p99; linear interpolation in G at the bin
  midpoints). Veto if ipd_gof_harmonic_amplitude > hg_p99, or ipd_frac_multi_peak > mp_p99, or ipd_frac_odd_win > max(ow_p99, 1).
* v_edge: P < 1.1 x 20 d, or P > 0.9 x 12000 d, or e >= 0.95.
* v_spike: per-transit gain g_k = r5_k^2 - rorb_k^2, where r5 are the normalized residuals of the 5-parameter fit and rorb those of the orbit fit
  (astrometry only). dBIC_wo_top3 = (sum g - sum of the 3 largest g) / s2 - 7 ln N. Veto unless dBIC_wo_top3 > 10.
A star with any stage-1 veto is verdict REJECT (stage1). Report the vetoes anyway.
Stage 2 (sections 6 and 8) is required for every star with no stage-1 veto and a0_signif > 3. You may run it on all stars.

Informational (report, does not change the verdict):
* dBIC_vs_single = (chi2_5p - chi2_astro)/s2 - 7 ln N; dBIC_vs_accel = (chi2_9p - chi2_astro)/s2 - 3 ln N.
* Known-spurious-period list: flag alias_list_hit if P is within +-1 d of any of {23.4, 25.0, 27.1, 30.8, 31.5, 34.2, 42.5, 45.6, 47.2, 60.75, 76.5}
  or within 2% of any of {90.9, 96.3, 98.5, 183.5, 366, 378.9}, or within 51.5-56 d. Also flag P in [42, 51] d (a window with excess spurious periods).
* AMRF = (a0 / plx_corr) P_yr^(-2/3) M1^(-1/3), with AMRF_p05 taken from the posterior. Triple-system flag (main-sequence primaries only): AMRF_p05 <= A_triple(M1), where
  A_triple(M1) is the maximum over q in linspace(0.05, 2, 160), q2 in linspace(0.05, 1, 40) of (1+q)^(1/3) [q/(1+q) - S/(1+S)] with
  ma = q M1/(1+q2), mb = q2 ma (skip if ma > M1 or ma < 0.08), S = 10^(-0.4 (M_G(ma) - M_G(M1))) + 10^(-0.4 (M_G(max(mb,0.08)) - M_G(M1)))
  (skip if S > 1); M_G(m) is the table in section 5; M1 is clipped to [0.15, 2.4].

---------------------------------------------------------------------------------------------------------------------------------
## 8. Strong-lead gates (all must pass; applied to stars with no stage-1 veto)
1. Posterior significance: a0_signif_post >= 5.
2. Mass: M2_p16 >= 2.0 Msun.
3. Period stability (bootstrap): draw at least 200 resamples (we use 400) of the FOV transits with replacement (equivalently, multinomial
   multiplicity weights on the N transits). For each, run an astrometry-only coarse search over P log-uniform from 10 to 4000 d (600 points),
   the e grid of section 4 and 16 phases, and keep the best grid period P_b. boot_frac = fraction with |P_b / P - 1| <= 0.05. Pass if boot_frac >= 0.80.
4. No competing period: astrometry-only periodogram on P log-uniform from 10 to 4000 d (3000 points), e in {0, 0.1, ..., 0.9},
   24 phases; take local minima, keep the 8 lowest that are at least 0.03 apart in ln P. chi2_fit = the periodogram minimum within +-3 grid points
   of the best-fit P. Every minimum with chi2 - chi2_fit < 10 and |ln(P_c / P)| > 0.05 is refined (as in section 4, astrometry only)
   and gets its own posterior (section 6). Fail if any such competing period has M2_p16 < 2.0 (or its posterior fails).
5. RVs (only when the star has RVs): K_pred = 2 pi (a0 / plx_corr) sin(i) / (P_yr sqrt(1 - e^2)) x 4.740470446 km/s. Using the best-fit
   P, e, Tp, shape s(t) = cos(nu + omega) + e cos(omega), evaluated for omega and omega + 180 (keep the one with lower chi2_pred):
   chi2_pred = chi2 of v = gamma + K_pred s(t) with gamma fitted; K_free = least-squares K of v = gamma + K s(t);
   chi2_const = chi2 of a constant (weighted mean). Pass if 0.6 <= K_free / K_pred <= 2.0 and chi2_const - chi2_pred >= 25.
6. Posterior ESS >= 200.
Verdict: PASS if no stage-1 veto and gates 1-6 pass; otherwise REJECT, with the failed gates listed.
