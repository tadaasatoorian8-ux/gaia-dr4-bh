# Archival spectra / RVs for Gaia 5721956474857982080 (internal), 2026-12-14 PT

**Verdict: the archival data say nothing about the ~11 M☉ orbit.** No ground-based spectrum or radial velocity of this star was found in any archive that responded. The only spectroscopic data are Gaia's own RVS measurements. All 31 DR4 epoch RVs are flagged invalid, and the valid-looking subset does not track the predicted orbit. That subset is low quality, so it is a mild caution, not a contradiction. No archival RV could be phased against the orbit because none exists.

Star: Gaia DR3 ID = DR4 ID = 5721956474857982080. RA 126.51717, Dec -15.95813. 2MASS 08260411-1557292, AllWISE J082604.11-155729.3. G 14.5, G_RVS 13.70. Searches used a 5" box (about 3.5" radius) around the position, plus the Gaia ID where the catalogue has one.

## Archives checked

| Archive | Route | Result |
|---|---|---|
| CDS VizieR (CDS, Harvard, NAOJ, IUCAA mirrors) and VizieR TAP | asu-tsv / TAP | **Service down**: CDS returns a 404 "Page unavailable" page; mirrors time out or return empty replies. A saved DR3 VizieR record from earlier today (out/dr3_vizier_5721.tsv) was used instead. |
| SIMBAD | sim-tap | **Service down** (CDS 404 page) |
| Gaia DR3/DR4 | ESA TAP gea.esac.esa.int | Worked. See Gaia section. |
| LAMOST DR9 LRS/MRS | ESA Gaia TAP external.lamost_dr9_* | No match within 36". No LAMOST LRS within 0.5° or MRS within 1°. |
| LAMOST DR11 LRS/MRS | lamost.org DR11 TAP | No match by position or Gaia ID. 0 spectra within 1°. **No coverage.** |
| RAVE DR6 | ESA TAP external.ravedr6; DR3 ravedr6 neighbour tables | No match within 60". 14 RAVE stars within 0.5°, so the field is covered but this star was not observed. |
| Gaia-ESO | ESA TAP external.gaia_eso_survey | No match; 0 within 0.5°. |
| SDSS DR13 cross-match | ESA TAP gaiadr3.sdssdr13 neighbour tables | No match. |
| SDSS/SEGUE DR17, APOGEE DR17, MaStar | SDSS SkyServer DR17 | No specobjall, apogeeVisit or MaStar entries. 0 specobjall within 0.1°. **No coverage.** |
| SDSS-V / DR19 (MWM BOSS, MWM APOGEE, allspec, MaStar) | SDSS SkyServer DR19 | No entries at the star; 0 within 0.2°. **No coverage.** |
| GALAH DR3 and DR4 | AAO Data Central TAP | No match by position or Gaia ID; 0 GALAH stars within 1°. **No coverage.** |
| 6dFGS | AAO Data Central TAP | No match within 5"; 3 spectra within 1°. Not observed. |
| 2dFGRS, 2dFLenS | AAO Data Central TAP | No match; 0 within 1°. |
| ESO archive (raw, SSA, ObsCore; includes FEROS/UVES/HARPS/GIRAFFE/X-shooter) | archive.eso.org/tap_obs | No science data within about 3'. The only hit within 0.5° is a UVES calibration lamp. |
| Keck KOA (HIRES, ESI, LRIS, DEIMOS, NIRSPEC, NIRES, MOSFIRE, KCWI, OSIRIS, KPF, LWS) | KOA TAP | No entries within 5"; none within 0.3° for HIRES/ESI/LRIS/DEIMOS. |
| NOIRLab Astro Data Archive | astroarchive API | No files with pointing centre within about 60". Within 1° there are DECam images and CHIRON spectra, the nearest CHIRON about 1050" away. |
| NOIRLab Data Lab TAP (DESI DR1, SDSS DR17 copies) | datalab TAP | **Service down**: availability=false, database connection pool timeout. DESI DR1 not checked. |
| MAST | CAOM cone, 5" | Only photometry/imaging: TESS FFIs and HLSP light curves (TGLC, eleanor, T16), Pan-STARRS. No spectra. |
| Literature | arXiv full-text search, Crossref, web search on Gaia and 2MASS IDs | No papers mention the Gaia ID or the 2MASS ID. |

## Gaia RVs (the only spectroscopic data)

- **DR3 gaia_source**: RV 2.52 ± 5.47 km/s, 19 transits (method 2), rv_time_duration 925 d. DR3 has no epoch RVs (has_epoch_rv = false) and no rv_amplitude_robust.
- **DR4 all_source_rvs**: radial_velocity_single -1.03 ± 4.28 km/s, flagged valid, 27 transits, 22 visibility periods. rv_chisq_pvalue = 0.0. rv_amplitude_robust 288 km/s (robust min -52, max +236). rv_std_dev_robust 67 km/s. Median robust RV +3.7 km/s. fraction_double_lined 0. rv_assumed_sb2 false.
- **DR4 NSS**: acceleration/jerk solution only (JerkColour). No entry in nss_two_body_orbit, rvs_two_body_orbit, nss_non_linear_spectro, bh_two_body_orbit or the rv_combined/rv_constrained tables.
- **DR3 variability tables**: no entries in vari_summary, vari_rad_vel_statistics, vari_epoch_radial_velocity, vari_eclipsing_binary or vari_classifier_result. DR4 vari_rad_vel_statistics: no entry. DR4 vari_summary query timed out.

### DR4 epoch RVs (31 rows, all invalid)
- 27 rows have rv_invalid_reason 512 = bit 9, "too high probability of being an outlier". 4 rows have 2048 = bit 11, no RV produced (RV empty). Bit meanings are from the DR4 epoch-RVS paper, arXiv:2612.04042.
- Time: obs_time_rv is days since J2010.0 (JD 2455197.5), so MJD = obs_time_rv + 55197.0, and t relative to J2017.5 = obs_time_rv - 2739.375. The first epoch falls on 2014-10-29, matching the known start.
- Of the 27 finite RVs, 11 have |RV| > 100 km/s (146.8, 925.1, 235.9, 862.7, 654.2, -532.2, -491.1, -935.1, -495.0, -850.3, -102.4). Most have outlier probability near 1-2, consistent with the spurious high-velocity wings described in the DR4 paper. These are not usable.
- 16 finite RVs have |RV| < 100 km/s. They range from -52.2 to +32.8 km/s, with errors of 9-24 km/s.

## Predicted RV curve from our astrometric orbit

Inputs: P 44.2411 d, e 0.5140, Tp 113.4288 d (J2017.5), TI constants A 0.33496, B -0.07038, F 0.05275, G 0.33086 mas, fit parallax 0.6292 mas.
Derived: a0 0.3476 mas, i 18.57°, ω 213.23° (DB value; the alternative is 33.23°, and astrometry alone cannot tell the two apart).

**K_pred = 50.4 km/s** with the fit parallax (48.3 with the DR4 acceleration parallax 0.657; 45.8 with 0.693). Because e = 0.51, the curve is asymmetric. The full range is 2K ≈ **101 km/s peak to peak**. With ω = 213°, the star reaches about +0.57K above and -1.43K below the systemic velocity, so roughly +29 to -72 km/s. With ω = 33° it is the mirror image. An edge-on orbit would give K ≈ 158 km/s. The earlier "100-300 km/s peak to peak" range assumed inclinations we have not measured; the astrometric inclination of 18.6° fixes the prediction near 100 km/s.

The RV model is v = γ + K [cos(ν + ω) + e cos ω]. Per-epoch orbit shape values are in the table below.

## Test of the Gaia epoch RVs against the orbit (uncertain, low quality)

| Subset | n | Constant fit χ²/dof | Free-K fit at astrometric ω | Fixed K = 50.4 km/s, χ²/dof |
|---|---|---|---|---|
| \|RV\| < 100 | 16 | 56.3/15 | K = -4.0 ± 4.4 (ω=213°), χ² 55.5/14 | 210/15 (ω=213°), 168/15 (ω=33°) |
| \|RV\| < 100 and outlier prob ≤ 0.8 | 11 | 52.5/10 | K = -5.0 ± 4.9 | 179/11 (ω=213°), 137/11 (ω=33°) |
| all 27 finite | 27 | 19600/26 | dominated by spurious ±500-900 km/s values | not meaningful |

Permutation test on the |RV|<100 subset (best of the two ω): p = 0.65, so no orbit signal.

Read carefully:
- Taken at face value, the 16 low-velocity epochs are flat. A free fit gives K consistent with 0, with a 95% upper limit of about 5-13 km/s depending on subset, far below 50 km/s. The fixed predicted curve fits much worse than a constant.
- **Why this is not solid:** every epoch is flagged invalid for high outlier probability. Each has 9-24 km/s errors. The |RV|<100 cut could remove real extremes if the amplitude were large. The DR4 paper notes that at G_RVS ≈ 13.7 a large share of flagged epochs are actually reliable, but also that contamination by unreliable values rises toward G_RVS 14. The earlier internal check (out/rv_amplitude_5721.md) reached the same qualitative conclusion, with slightly different numbers because it used different errors.
- The DR3 median RV (2.5 ± 5.5 km/s over 19 transits) and the DR4 single-star RV (-1.0 ± 4.3 km/s over 27 transits) are small and precise. That fits a constant velocity better than a ~100 km/s swing, but the pipeline medians can be skewed by outlier rejection, so this is weak evidence.
- Against that, DR4 rv_chisq_pvalue = 0.0 formally says the RVs are not constant. That statistic includes the spurious ±500-900 km/s values, so it cannot be read as orbital motion.

## Bottom line
- **Solid:** no archival ground-based spectrum or RV of 5721 was found in LAMOST DR9/DR11, RAVE DR6, GALAH DR3/DR4, SDSS/SEGUE/APOGEE DR17, SDSS-V DR19, MaStar, 6dF, 2dF, Gaia-ESO, ESO, Keck KOA, NOIRLab archive or MAST. DESI DR1, VizieR and SIMBAD could not be checked because those services were down.
- **Uncertain:** Gaia's own invalid epoch RVs lean toward a constant velocity and against K ≈ 50 km/s, but they are too unreliable to confirm or kill the candidate.
- **Verdict:** archival data say nothing decisive. They neither support nor firmly contradict the ~11 M☉ orbit. Confirmation still needs new spectra spread over the 44-day orbit.

## DR4 epoch RV table with orbit phase and predicted shape
Phase = ((t - Tp) mod P)/P. Shape = cos(ν+ω) + e cos ω, so predicted RV = γ + K × shape, with K ≈ 50.4 km/s.

| date (UTC) | MJD | t (d, J2017.5) | phase | invalid reason | RV (km/s) | err | outlier prob | orbit shape, ω=213° | orbit shape, ω=33° |
|---|---|---|---|---|---|---|---|---|---|
| 2014-10-29 | 56959.306 | -977.069 | 0.351 | 512 (bit 9: high outlier probability) | -15.8 | 8.9 | 2.00 | +0.547 | -0.547 |
| 2014-11-29 | 56990.219 | -946.156 | 0.050 | 512 (bit 9: high outlier probability) | -1.5 | 14.7 | 0.77 | -0.414 | +0.414 |
| 2014-11-29 | 56990.293 | -946.082 | 0.051 | 512 (bit 9: high outlier probability) | -52.2 | 9.7 | 0.69 | -0.387 | +0.387 |
| 2014-12-21 | 57012.047 | -924.328 | 0.543 | 512 (bit 9: high outlier probability) | 146.8 | 16.1 | 2.00 | +0.347 | -0.347 |
| 2014-12-21 | 57012.223 | -924.152 | 0.547 | 2048 (bit 11: no RV produced) |  |  |  | +0.341 | -0.341 |
| 2015-05-23 | 57165.514 | -770.861 | 0.012 | 512 (bit 9: high outlier probability) | 12.7 | 22.0 | 0.71 | -1.088 | +1.088 |
| 2015-10-03 | 57298.559 | -637.816 | 0.019 | 512 (bit 9: high outlier probability) | 6.5 | 14.5 | 0.64 | -0.961 | +0.961 |
| 2015-10-03 | 57298.633 | -637.742 | 0.021 | 2048 (bit 11: no RV produced) |  |  |  | -0.930 | +0.930 |
| 2015-12-15 | 57371.264 | -565.111 | 0.663 | 512 (bit 9: high outlier probability) | 925.1 | 18.7 | 2.00 | +0.124 | -0.124 |
| 2015-12-15 | 57371.338 | -565.037 | 0.664 | 512 (bit 9: high outlier probability) | 11.1 | 12.6 | 0.84 | +0.120 | -0.120 |
| 2015-12-30 | 57386.771 | -549.604 | 0.013 | 2048 (bit 11: no RV produced) |  |  |  | -1.068 | +1.068 |
| 2015-12-30 | 57386.845 | -549.530 | 0.015 | 512 (bit 9: high outlier probability) | -5.3 | 24.2 | 0.97 | -1.040 | +1.040 |
| 2016-03-08 | 57455.277 | -481.098 | 0.562 | 512 (bit 9: high outlier probability) | 235.9 | 11.8 | 0.92 | +0.318 | -0.318 |
| 2016-03-22 | 57469.857 | -466.518 | 0.891 | 512 (bit 9: high outlier probability) | 862.7 | 15.0 | 2.00 | -0.858 | +0.858 |
| 2016-03-23 | 57470.033 | -466.342 | 0.895 | 512 (bit 9: high outlier probability) | 31.8 | 17.1 | 0.76 | -0.889 | +0.889 |
| 2016-06-06 | 57545.303 | -391.072 | 0.597 | 512 (bit 9: high outlier probability) | 654.2 | 15.6 | 2.00 | +0.259 | -0.259 |
| 2016-06-21 | 57560.482 | -375.893 | 0.940 | 512 (bit 9: high outlier probability) | -21.4 | 10.4 | 0.79 | -1.262 | +1.262 |
| 2016-09-28 | 57659.171 | -277.204 | 0.170 | 512 (bit 9: high outlier probability) | -532.2 | 14.7 | 1.00 | +0.475 | -0.475 |
| 2016-11-19 | 57711.153 | -225.222 | 0.345 | 512 (bit 9: high outlier probability) | -10.2 | 9.8 | 0.49 | +0.551 | -0.551 |
| 2017-03-17 | 57829.882 | -106.493 | 0.029 | 512 (bit 9: high outlier probability) | -491.1 | 13.2 | 2.00 | -0.781 | +0.781 |
| 2017-04-08 | 57851.708 | -84.667 | 0.522 | 512 (bit 9: high outlier probability) | 0.8 | 18.7 | 0.79 | +0.377 | -0.377 |
| 2017-05-11 | 57884.190 | -52.185 | 0.257 | 512 (bit 9: high outlier probability) | -28.7 | 9.6 | 0.59 | +0.567 | -0.567 |
| 2017-06-21 | 57925.575 | -10.800 | 0.192 | 512 (bit 9: high outlier probability) | -935.1 | 14.2 | 2.00 | +0.516 | -0.516 |
| 2017-06-21 | 57925.649 | -10.726 | 0.194 | 512 (bit 9: high outlier probability) | -495.0 | 12.9 | 0.87 | +0.518 | -0.518 |
| 2017-06-30 | 57934.579 | -1.796 | 0.396 | 512 (bit 9: high outlier probability) | 18.5 | 9.9 | 0.40 | +0.516 | -0.516 |
| 2017-06-30 | 57934.653 | -1.722 | 0.397 | 512 (bit 9: high outlier probability) | 0.3 | 16.5 | 0.96 | +0.515 | -0.515 |
| 2018-11-14 | 58436.738 | 500.363 | 0.746 | 2048 (bit 11: no RV produced) |  |  |  | -0.107 | +0.107 |
| 2018-12-10 | 58462.985 | 526.610 | 0.339 | 512 (bit 9: high outlier probability) | 6.6 | 19.8 | 0.91 | +0.554 | -0.554 |
| 2019-06-02 | 58636.207 | 699.832 | 0.255 | 512 (bit 9: high outlier probability) | -850.3 | 14.9 | 2.00 | +0.567 | -0.567 |
| 2019-11-11 | 58798.716 | 862.341 | 0.928 | 512 (bit 9: high outlier probability) | 32.8 | 12.4 | 0.23 | -1.164 | +1.164 |
| 2019-12-04 | 58821.678 | 885.303 | 0.447 | 512 (bit 9: high outlier probability) | -102.4 | 18.1 | 0.91 | +0.469 | -0.469 |
