Page image: https://arxiv.org/abs/2612.09953v1/BH6_SED_corner.png

Reassessing Gaia DR4 Dormant Black Hole Candidates with Independent Radial Velocities and Stellar Characterization

# Reassessing Gaia DR4 Dormant Black Hole Candidates with Independent Radial Velocities and Stellar Characterization Facilities: Gaia, LAMOST, SDSS, DESI, RAVE, GALAH, SALT (HRS), ESO:VLT (ESPRESSO, UVES, X-SHOOTER, CRIRES), ESO:2.2m (FEROS), ESO:3.6m (HARPS), NTT (EMMI), Mercator:1.2m (HERMES), Ondřejov:2m, APASS, 2MASS, WISE

astropy [1, 2, 3], numpy [43], scipy [82], matplotlib [50], pandas [61], emcee [31], XTGRID [65], TLUSTY/ SYNSPEC [48, 56, 49], VOSA [5], extinction [4], PyAstronomy [16], PyReduce [68]

 Qian-Yu An Alternate Affiliation: These authors contributed equally to this work. Affiliation: Department of Astronomy, Xiamen University, Xiamen, Fujian 361005, People’s Republic of China Email: anqianyu@stu.xmu.edu.cn Zhi-Xiang Zhang Alternate Affiliation: These authors contributed equally to this work. Affiliation: College of Physics and Information Engineering, Quanzhou Normal University, Quanzhou, Fujian 362000, China Email: [ Junxing Zhou Affiliation: Department of Astronomy, Xiamen University, Xiamen, Fujian 361005, People’s Republic of China Email: jxzhou@stu.xmu.edu.cn Hao-Bin Liu Affiliation: Department of Astronomy, Xiamen University, Xiamen, Fujian 361005, People’s Republic of China Email: liuhaobin@stu.xmu.edu.cn Jiangxinxin Zhuang Affiliation: Department of Astronomy, Xiamen University, Xiamen, Fujian 361005, People’s Republic of China Email: zhuangjxx@stu.xmu.edu.cn Wei-Min Gu Affiliation: Department of Astronomy, Xiamen University, Xiamen, Fujian 361005, People’s Republic of China Email: [ 

###### Abstract

Gaia Data Release 4 (DR4) presents 126 dormant stellar-mass black-hole (BH) candidates: 26 solid, 29 uncertain (confidence-level-2), and 71 refuted systems. Independent radial-velocity (RV) and stellar-characterization assessments are essential to test astrometric orbits against photocentric dilution, multiplicity, and systematics. We combine 2822 Gaia RVS epoch RVs (1820 with valid flags) with 438 archival optical spectra of 37 targets. Validating our pipeline on the eight solid AstroSpectroSB1 BH systems recovers Gaia’s published RV amplitudes ($K_{\rm cat}$) to within $0.0$–$1.9\%$ ($K_{\rm RVS}/K_{\rm cat}=0.981$–$1.012$). Applying MCMC Keplerian fits to the 7 best-sampled purely astrometric (Orbital) confidence-level-2 candidates—projecting Gaia’s inclination-free astrometric mass function by $|\sin i|$ to predict $K_{\rm pred}$—we confirm the astrometric orbits of four systems (Gaia-BHOI-042, 043, 098/LSS 1922 exclusively from SALT/HRS spectra, and 109). For Gaia-BHOI-104, both flagged Gaia epoch RVs and UVES spectra are consistent with the astrometric orbit. The other three fitted systems show amplitude discrepancies of distinct signs: Gaia-BHOI-107 ($K_{\rm RV}/K_{\rm pred}=1.97$, $+4.9\sigma$) indicates photocentric dilution by a luminous secondary (its six DR4 double-lined rows are spurious Ca ii–Paschen aliases), Gaia-BHOI-096 shows a mild excess ($1.16$), and Gaia-BHOI-085 shows an RV deficit ($0.62$). Among 12 confidence-level-2 AstroSpectroSB1/ SB1 systems, seven are consistent, whereas Gaia-BHOI-075 shows photocentric dilution ($F_{2}/F_{1}=0.31$) and Gaia-BHOI-027 and 123 show internal tension. Moreover, LAMOST spectroscopy reclassifies the luminous star in Gaia BH6 from sdB to sdO; combining its spectroscopic surface gravity with the radius from broadband spectral energy distribution (SED) fitting gives $M_{\star}=0.23\pm 0.01\,M_{\odot}$, slightly revises the BH mass to $M_{\rm BH}=9.39^{+1.65}_{-1.53}\,M_{\odot}$, and shows no significant infrared excess attributable to an additional cool star.

show]zzx@qztc.edu.cn

show]guwm@xmu.edu.cn

## I Introduction

Stellar-mass black holes (BHs) in binary systems are key probes of massive-star evolution, core-collapse supernovae, natal kicks, and binary interactions [69, 62, e.g.,]. Up to now, most stellar-mass BHs with dynamical confirmation were discovered as X-ray binaries [73, 12], which mainly probe the short-period, interacting corner of binary parameter space. Population synthesis models predict a much larger population of detached, non-interacting “dormant” BH binaries [59, 8, 11], yet only a handful of systems have been identified through ground-based radial velocities [38, 53, 39, 57, 77, e.g.,].

The Gaia mission [32] has transformed this landscape by combining microarcsecond astrometry with multi-epoch spectroscopy from the Radial Velocity Spectrometer [14, RVS;]. Gaia DR3 [37] yielded the first three astrometrically discovered dormant BH binaries, Gaia BH1, BH2, and BH3 [28, 27, 36], as well as broader astrometric searches for compact-object candidates [64, e.g.,]. Gaia DR4 [32, 34] spans roughly twice the observational baseline of DR3 and makes epoch astrometry, radial velocities (RVs), and RVS spectra publicly available for the first time, expanding the sample of solid astrometrically discovered dormant BH systems from three to 26. The DR4 dormant BH catalogue (bh_two_body_orbit; 35) lists 126 candidates: 26 classified as solid (confidence level 1, requiring a robust orbit with $M_{2}>5\,M_{\odot}$ and $M_{2,\min}>2\,M_{1}$), 29 as uncertain (confidence level 2), and 71 as refuted or unreliable (confidence level 3).

An astrometric orbit alone can leave the nature of the companion uncertain. The companion mass inferred from an astrometric orbit depends sensitively on the adopted primary mass $M_{1}$, the parallax zero point, and the assumption that the unseen component contributes negligible optical flux [41, 33, 35]. Purely astrometric orbits can be mimicked or biased by partially resolved companions, scan-angle-dependent systematics [47, 7, 6], or photocentric dilution by a luminous secondary, including the case of an unresolved inner binary in a hierarchical triple [76, 75, 24]. The 29 confidence-level-2 systems represent precisely the subset for which Gaia data alone leave the orbital or companion interpretation ambiguous, and Gaia Collaboration et al. [35] explicitly encouraged independent orbital reanalysis and spectroscopic follow-up.

In this paper, we present a systematic RV assessment of the Gaia DR4 BH-candidate catalogue, focusing on the 29 confidence-level-2 targets. We combine all public Gaia DR4 RVS epoch RVs with an extensive archival compilation of optical (and supplementary near-infrared) spectra measured with a uniform pipeline, validate our end-to-end ephemeris and RV recovery on the solid DR4 BH sample, and perform independent Markov Chain Monte Carlo (MCMC) Keplerian fits for every confidence-level-2 purely astrometric (Orbital) target with sufficient RV coverage—including 16 newly incorporated SALT/HRS spectra of Gaia-BHOI-098 (LSS 1922). A central goal of this work is a rigorous quantitative comparison between measured RV semi-amplitudes $K_{\rm RV}$ and the inclination-projected astrometric predictions $K_{\rm pred}$, which immediately separates confirmed dark-companion orbits from photocenter-diluted systems hosting luminous secondaries ($K_{\rm RV}>K_{\rm pred}$) and from RV-amplitude deficits ($K_{\rm RV}<K_{\rm pred}$). While comprehensive per-source atmospheric-parameter and SED modelling for all 29 confidence-level-2 systems is deferred to future work, we include a complete non-LTE spectroscopic and broadband SED characterisation of the solid hot-subdwarf BH binary Gaia BH6 using archival LAMOST [15] spectroscopy (reclassifying its visible star from sdB to sdO and revising its component masses).

Section II summarizes the DR4 sample; Section III describes the Gaia RVS and archival external spectroscopic datasets; Section IV details our RV measurement, time-frame, Keplerian fitting, and mass-function comparison methods; Section V presents the solid-sample validation, the independent Keplerian fits, individual verification summaries for all 29 confidence-level-2 targets, and the global amplitude comparison; Section VI discusses the physical interpretation of the confirmed and discrepant systems; and Section VII summarizes our findings.

## II The Gaia DR4 Black-Hole Candidate Sample

### II.1 Catalogue composition and naming

Table 1 summarises the composition of the Gaia DR4 bh_two_body_orbit catalogue [35] and our compiled RV coverage. Of the 126 entries, 26 are solid (confidence level 1), 29 are uncertain (confidence level 2), and 71 are refuted or unreliable (confidence level 3, typically owing to inconsistent RVs, bad bootstrap tests, eclipses, or non-Keplerian variability such as the RV Tauri binary DY Ori = Gaia-BHOI-067; 58). Figure 1 displays the colour–magnitude diagram (CMD) and period–mass-function distribution of the full catalogue.

Throughout this paper we use the DR4 candidate designations Gaia-BHOI-0NN together with Gaia DR4 <source_id>, and refer to named solid systems by their published designations (e.g. Gaia BH1, BH6, BH10). All baseline orbital parameters, inclinations, astrometric and spectroscopic mass functions, flux ratios, and distances are taken directly from the Gaia DR4 bh_two_body_orbit table unless explicitly labelled as derived in this work.

Table 1: Sample composition and radial-velocity data coverage.

| Quantity | Value |
| --- | --- |
| Entries in the Gaia DR4 BH-candidate catalogue | 126 |
| solid (confidence level 1) | 26 |
| uncertain (confidence level 2; primary focus) | 29 |
| refuted / unreliable (confidence level 3) | 71 |
| Uncertain candidates with published $M_{2}$ | 15 |
| of which $M_{2}>5\,M_{\odot}$ | 12 |
| Catalogue sources with measured Gaia RVS epoch RVs | 90 |
| Total Gaia RVS epoch RVs compiled (valid flag) | 2822 (1820) |
| Catalogue sources with external optical spectra | 37 (438 spectra) |
| solid, confidence level 1 (validation set) | 4 (96 spectra) |
| uncertain, confidence level 2 (Table 3) | 10 (47 spectra) |
| refuted / unreliable, confidence level 3 | 23 (295 spectra) |
| Uncertain Orbital targets with primary Keplerian RV fits | 7 |
| Uncertain Orbital targets with exploratory RV fits | 3 |

Note. — Counts refer to the Gaia DR4 bh_two_body_orbit catalogue and the combined Gaia RVS and external spectroscopic compilation analysed in this work. For the RVS epoch row, the value in parentheses gives the subset carrying rv_validity_flag=True; for the external-spectrum rows, the leading number gives the count of catalogue targets and the parenthetical value gives the number of archival optical spectra with measured RVs (excluding Gaia RVS mean-spectrum rows; BHOI-104 also has six archival NIR CRIRES spectra discussed in Appendix A).

Figure 1: Overview of the 126 Gaia DR4 BH candidates [35]. Left: dereddened Gaia colour–magnitude diagram using the extinction-corrected photometry from Gaia Collaboration et al. [35] (available for 125 of the 126 sources; the single target lacking a catalogue extinction estimate, Gaia-BHOI-046 at observed $G_{\rm BP}-G_{\rm RP}=5.08$, $M_{G}=2.90$, is plotted as an open orange triangle). Grey circles are confidence-level-3 (refuted/unreliable) entries, blue squares are confidence-level-1 (solid) BH systems (including the two hot-subdwarf systems Gaia BH6, reclassified here as sdO, and Gaia BH10, plus the white-dwarf system Gaia BH21), orange triangles are confidence-level-2 (uncertain) targets, and red stars highlight the 7 confidence-level-2 Orbital targets with primary Keplerian RV fits in this work. Right: Orbital period $P$ versus Gaia inclination-free astrometric mass function $f_{\rm M,a}$, with the 7 primary fitted targets labelled.

### II.2 The 29 confidence-level-2 candidates

Table 2 lists the basic Gaia DR4 parameters and our RV verification verdict for all 29 confidence-level-2 candidates. The subsample is heterogeneous: 17 have purely astrometric solutions (Orbital, with no published $K_{1}$ or $\gamma$), 10 have combined astrometric–spectroscopic solutions (AstroSpectroSB1), and 2 have spectroscopic-only solutions (SB1). Their periods span $27.0$–$2546.6$ d and eccentricities reach $e=0.990$ (Gaia-BHOI-027). Fifteen candidates have a published NSS companion mass $M_{2}$ (12 with $M_{2}>5\,M_{\odot}$), while 14 lack a published $M_{2}$ because the primary lies outside the NSS isochrone grid (mostly luminous O/B/A/F/M supergiants or chemically peculiar stars) or because the companion was not assumed dark. Seven are flagged as long-period variables (LPVs) by the Gaia variability pipeline, and one (Gaia-BHOI-107) has six rows in the Gaia RVS double-lined table (rvs_epoch_parameters_double, which we show in Sect. VI.3 to be spurious Ca ii–Paschen CCF aliases rather than a genuine SB2).

Table 2: Properties and RV verification summary of the 29 Gaia DR4 confidence-level-2 (“uncertain”) black-hole candidates.

| ID | Gaia DR4 source_id | $G$ | $P$ | $e$ | $i$ | $f_{\rm M,a}$ | $M_{1}$ | $M_{2}$ | $d$ | Type/Flag | RV status |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| | | (mag) | (d) | | ( ∘) | ($M_{\odot}$) | ($M_{\odot}$) | ($M_{\odot}$) | (kpc) | | |
| Gaia-BHOI-027 | 1375023957225438976 | 14.22 | 417.7 | 0.990 | 88.1 | 6.02 | 0.95 | 3.65 | 1.08 | ASB1 | Tension ($e=0.99$) |
| Gaia-BHOI-037 | 1825519537883374080 | 11.20 | 2546.6 | 0.287 | 115.7 | 2.46 | 12.47 | 12.57 | 4.44 | ASB1,LPV | Consistent (ASB1) |
| Gaia-BHOI-039 | 2008025716301531392 | 12.32 | 2324.4 | 0.472 | 53.3 | 2.42 | 6.04 | 7.69 | 2.59 | Orb | Noisy/inconclusive |
| Gaia-BHOI-041 | 2008602689332951808 | 11.60 | 745.1 | 0.092 | 57.7 | 2.10 | 7.68 | 10.10 | 3.16 | ASB1 | Consistent (ASB1) |
| Gaia-BHOI-042 | 2013448099637948672 | 8.01 | 2093.0 | 0.054 | 71.0 | 3.50 | $\cdots$ | $\cdots$ | 3.17 | Orb,LPV | Confirmed (LPV) |
| Gaia-BHOI-043 | 2018257256114218752 | 12.73 | 1149.6 | 0.320 | 167.1 | 2.02 | 6.44 | $\cdots$ | 4.21 | Orb | Confirmed (face-on) |
| Gaia-BHOI-044 | 2027584142692981504 | 13.36 | 550.0 | 0.044 | 47.0 | 2.75 | 7.90 | 11.41 | 3.43 | ASB1 | Consistent (ASB1) |
| Gaia-BHOI-045 | 2068093312135791744 | 12.47 | 232.0 | 0.173 | 134.8 | 2.16 | 6.45 | 7.41 | 2.08 | Orb,LPV | Flagged RVS (LPV) |
| Gaia-BHOI-046 | 2069473267946643200 | 14.78 | 2400.4 | 0.142 | 97.9 | 2.28 | $\cdots$ | $\cdots$ | 2.38 | ASB1 | Consistent (ASB1) |
| Gaia-BHOI-057 | 2164495910384216064 | 12.65 | 1352.7 | 0.418 | 121.6 | 3.34 | 7.56 | 12.00 | 5.75 | ASB1,LPV | Consistent (ASB1) |
| Gaia-BHOI-059 | 2232326539342829056 | 11.57 | 141.6 | 0.359 | 27.0 | 3.62 | 3.92 | 8.09 | 1.86 | Orb | 1 ext. RV; unverified |
| Gaia-BHOI-065 | 2922533968571295488 | 10.77 | 42.5 | 0.007 | $\cdots$ | $\cdots$ | 2.42 | $\cdots$ | 1.52 | SB1 | SB1 only |
| Gaia-BHOI-072 | 4060423843624457728 | 13.31 | 1466.4 | 0.106 | 23.5 | 2.12 | 5.77 | $\cdots$ | 3.95 | Orb | Exploratory (noisy) |
| Gaia-BHOI-074 | 4104288482014341760 | 9.53 | 546.6 | 0.442 | 144.7 | 2.41 | $\cdots$ | $\cdots$ | 1.99 | Orb | Exploratory (noisy) |
| Gaia-BHOI-075 | 4156798541685865984 | 13.53 | 873.5 | 0.006 | 83.3 | 2.07 | 9.86 | 18.21 | 2.65 | ASB1,LPV | Dilution ($F_{2}/F_{1}=0.31$) |
| Gaia-BHOI-085 | 5241913370370766848 | 11.71 | 1031.0 | 0.328 | 117.5 | 3.47 | 4.44 | 8.32 | 5.65 | Orb | RV deficit ($-2.8\sigma$) |
| Gaia-BHOI-094 | 5308892530675338752 | 11.72 | 186.2 | 0.003 | 79.5 | 3.05 | 5.59 | 9.84 | 3.79 | ASB1 | Consistent (ASB1) |
| Gaia-BHOI-096 | 5334418414698679936 | 6.16 | 1186.3 | 0.007 | 121.0 | 7.10 | 33.03 | $\cdots$ | 3.03 | Orb | Mild excess ($+2.9\sigma$) |
| Gaia-BHOI-097 | 5336782399021286784 | 8.79 | 70.0 | 0.220 | 99.7 | 2.15 | 4.13 | 6.06 | 1.46 | Orb | Flagged RVS; tentative |
| Gaia-BHOI-098 | 5350445548988371456 | 10.14 | 221.9 | 0.609 | 131.2 | 2.93 | $\cdots$ | $\cdots$ | 3.54 | Orb,LPV | Confirmed (SALT/HRS) |
| Gaia-BHOI-099 | 5476577876477650944 | 19.08 | 101.2 | 0.282 | 145.3 | 2.36 | 0.17 | 2.67 | 0.21 | Orb | No RV ($G=19.1$) |
| Gaia-BHOI-104 | 5523827331394385536 | 7.35 | 1888.6 | 0.751 | 115.1 | 4.10 | $\cdots$ | $\cdots$ | 2.35 | Orb | Consistent (hot RVS) |
| Gaia-BHOI-107 | 5858879379518839168 | 10.40 | 243.0 | 0.399 | 53.3 | 2.55 | 10.94 | $\cdots$ | 3.93 | Orb,LPV,dbl | Dilution ($+4.9\sigma$) |
| Gaia-BHOI-108 | 5864966688135985920 | 10.05 | 27.0 | 0.075 | $\cdots$ | $\cdots$ | 2.91 | $\cdots$ | 1.94 | SB1 | SB1 only |
| Gaia-BHOI-109 | 5865791558052015872 | 8.39 | 1695.2 | 0.021 | 142.2 | 3.31 | 13.09 | $\cdots$ | 2.65 | Orb | Confirmed |
| Gaia-BHOI-110 | 5865969992511202048 | 11.70 | 517.6 | 0.312 | 156.4 | 2.20 | 8.75 | $\cdots$ | 3.92 | Orb | No usable RV |
| Gaia-BHOI-111 | 5876932703214903296 | 11.78 | 1044.1 | 0.806 | 21.3 | 2.01 | 12.27 | $\cdots$ | 2.70 | Orb | Exploratory (noisy) |
| Gaia-BHOI-123 | 6907829587034411520 | 11.06 | 125.1 | 0.712 | 88.0 | 2.56 | 1.45 | 4.46 | 0.51 | ASB1 | RV deficit (ASB1) |
| Gaia-BHOI-126 | 4050270953275933440 | 12.63 | 183.7 | 0.390 | 75.1 | 2.50 | 3.07 | 6.64 | 2.55 | ASB1 | Consistent (ASB1) |

Note. — Catalogue parameters are from Gaia DR4 bh_two_body_orbit: $G$ magnitude, orbital period $P$, eccentricity $e$, orbital inclination $i$, astrometric mass function $f_{\rm M,a}$ (Eq. 5, inclination-free), NSS component masses $M_{1}$ and $M_{2}$, and distance $d$ from the bias-corrected parallax. Type/Flag: Orb = purely astrometric Orbital, ASB1 = AstroSpectroSB1, SB1 = spectroscopic-only SB1, LPV = Gaia long-period variable, dbl = rows present in rvs_epoch_parameters_double (shown in Sect. VI.3 to be spurious Ca ii–Paschen CCF aliases rather than a genuine SB2). The final column summarises the RV consistency assessment from Sect. V.

### II.3 Solid-sample validation set and hot subdwarf systems

We use the eight solid confidence-level-1 systems that have AstroSpectroSB1 solutions (Gaia BH1, BH2, BH3, BH4, BH12, BH15, BH17, and BH26) to validate our BJD-to-MJD time conversion, Keplerian ephemeris conventions, and external spectroscopic RV zero points (Sect. V.1). In addition, Gaia Collaboration et al. [35] identified two solid BH candidates whose luminous components are hot subdwarf B (sdB) stars based on their CMD positions—Gaia BH6 (Gaia-BHOI-006) and Gaia BH10 (Gaia-BHOI-010)—for which a canonical mass $M_{1}=0.45\pm 0.10\,M_{\odot}$ [44, 42, 17] was assumed. In Sect. V.9, we present our LAMOST non-LTE spectroscopic and broadband SED analysis of Gaia BH6 (reclassifying it as an sdO star and revising $M_{1}$ and $M_{\rm BH}$), whereas no archival optical spectrum is currently available for Gaia BH10 ($G=16.44$ mag), whose spectroscopic characterisation therefore awaits dedicated ground-based follow-up.

## III Data

### III.1 Gaia DR4 RVS epoch velocities and epoch spectra

For all 126 entries of the DR4 BH-candidate catalogue, we retrieved the epoch radial velocities from rvs_epoch_parameters_single and rvs_epoch_parameters_double, as well as the epoch RVS spectra ($846$–$870$ nm, $R\approx 11\,500$) for 125 of the 126 sources (4561 epoch spectra in total; only Gaia-BHOI-099 at $G=19.08$ lacks RVS spectra). Across the catalogue, 90 sources have at least one finite RVS epoch velocity, totalling 2822 measured single-lined epochs (1820 carrying rv_validity_flag=True), plus five targets (Gaia-BHOI-066, 068, 107, 114, and 116) with entries in rvs_epoch_parameters_double.

We visually inspected the RVS epoch spectra for all six primary RVS-fitted targets (237 epoch spectra across BHOI-042, 043, 085, 096, 107, and 109) with overplotted Doppler-shifted Ca ii triplet (850.036, 854.444, 866.453 nm vacuum) and hydrogen Paschen Pa13–Pa16 (850.487, 854.778, 860.081, 866.745 nm vacuum) line positions. This inspection is vital for distinguishing true SB2 line splitting from intrinsic Ca ii+Paschen blending in A/F/G supergiants (Sect. VI.3).

### III.2 Archival external spectroscopy

To extend the temporal baseline, check zero points, and supply velocities for targets lacking valid Gaia RVS epochs, we searched public observatory and survey archives for all 126 entries of the DR4 BH-candidate catalogue, compiling and measuring RVs from 438 archival optical spectra across 37 catalogue sources (excluding Gaia RVS mean-spectrum rows). Because bright, previously studied variable stars and already-published BHs have much denser archival coverage than typical confidence-level-2 targets, the bulk of these 438 spectra belong to confidence-level-1 and confidence-level-3 sources (Table 1): specifically, 96 spectra of 4 solid (confidence-level-1) systems (used to validate our RV pipeline in Sect. V.1), 47 optical spectra of 10 confidence-level-2 candidates (detailed per target in Table 3), and 295 spectra of 23 refuted (confidence-level-3) sources (dominated by well-studied variable stars such as the RV Tauri binary DY Ori = Gaia-BHOI-067). Broken down by instrument (quoting the full-catalogue count followed by the confidence-level-2 subset):

- •

Mercator/HERMES ($R\approx 85\,000$; 71) and GALAH/HERMES [19, 9]: 144 Mercator/HERMES spectra (1 for confidence-level-2 BHOI-042; 143 for level-3 sources, including 135 of DY Ori / BHOI-067) plus 2 GALAH spectra (level-3).
- •

LAMOST [15, 85]: 83 medium-resolution (MRS, $R\approx 7500$; 6 for level-2 BHOI-027, 77 for level-3) and 13 low-resolution (LRS, $R\approx 1800$; 1 for level-2 BHOI-027, 1 for Gaia BH1, 11 for level-3) spectra from DR11 in the RV compilation, plus the LAMOST DR12 LRS spectrum of Gaia BH6 analysed separately in Sect. V.9.1.
- •

ESO Science Archive: 58 FEROS ($R\approx 48\,000$; 51; 48 for Gaia BH2, 7 for level-2 BHOI-096/097/098, 3 for level-3), 34 ESPRESSO ($R\approx 140\,000$; 67; all for Gaia BH1), 22 X-SHOOTER ($R\approx 5000$–$18\,000$; 81; 8 for Gaia BH1, 14 for level-3), 17 UVES ($R\approx 80\,000$; 21; 4 for Gaia BH2/BH3, 4 for level-2 BHOI-104, 9 for level-3), 8 HARPS/HARPSPOL ($R\approx 115\,000$; 60; level-3), and 2 locally reduced NTT/EMMI [20] red-arm spectra (both for level-2 BHOI-096). For BHOI-104 we additionally inspected 6 archival near-infrared VLT/CRIRES ($R\approx 50\,000$–$100\,000$; 52) spectra in the $J$ and $H$ bands (Appendix A).
- •

SALT/HRS ($R\approx 40\,000$ medium-resolution mode; 13): 16 official MIDAS pipeline reduced spectra (all for level-2 Gaia-BHOI-098 / LSS 1922; 8 nights, 2 exposures per night in 2019 April–July, program 2019-1-MLT-003), obtained via the SALT Data Archive and newly incorporated into our orbital fit.
- •

SDSS-V/BOSS ($R\approx 2000$; 18, 54) and DESI DR1 [22]: 18 BOSS spectra (1 for Gaia BH21, 4 for level-2 BHOI-039/059, 13 for level-3) and 6 DESI spectra (level-3).
- •

RAVE ($R\approx 7500$; 80, 55) and Ondřejov 2-m/CCD700 [79]: 11 RAVE spectra (2 for level-2 BHOI-065/123, 9 for level-3) and 4 Ondřejov spectra (all for level-2 BHOI-042).

Table 3 gives the exact RVS and external spectroscopic inventory for each of the 29 confidence-level-2 targets (totalling 47 optical spectra across 10 targets, plus 6 NIR CRIRES spectra of BHOI-104). Provenance of the few locally reduced products versus official archive pipelines is documented in Appendix A.

Table 3: Radial-velocity data inventory for the 29 confidence-level-2 candidates.

| ID | $N_{\rm RVS,tot}$ | $N_{\rm RVS,val}$ | $N_{\rm ext}$ | Baseline | External instruments | Notes |
| --- | --- | --- | --- | --- | --- | --- |
| | (measured) | (valid flag) | (spectra) | (yr) | | |
| Gaia-BHOI-027 | 49 | 6 | 7 | 6.4 | LAMOST/MRS (6), LAMOST/LRS (1) | extreme $e=0.99$ |
| Gaia-BHOI-037 | 19 | 19 | 0 | 4.9 | – | LPV |
| Gaia-BHOI-039 | 24 | 18 | 3 | 9.1 | SDSS-V/BOSS (3) | – |
| Gaia-BHOI-041 | 34 | 34 | 0 | 5.2 | – | – |
| Gaia-BHOI-042 | 47 | 47 | 5 | 10.2 | Ondřejov (4), Mercator/HERMES (1) | LPV |
| Gaia-BHOI-043 | 46 | 46 | 0 | 4.8 | – | – |
| Gaia-BHOI-044 | 57 | 57 | 0 | 5.1 | – | – |
| Gaia-BHOI-045 | 40 | 0 | 0 | 5.2 | – | LPV; all RVS flagged |
| Gaia-BHOI-046 | 50 | 50 | 0 | 5.2 | – | – |
| Gaia-BHOI-057 | 26 | 26 | 0 | 5.0 | – | LPV |
| Gaia-BHOI-059 | 39 | 0 | 1 | 10.0 | SDSS-V/BOSS (1) | – |
| Gaia-BHOI-065 | 80 | 80 | 1 | 7.9 | RAVE (1) | – |
| Gaia-BHOI-072 | 10 | 10 | 0 | 4.9 | – | – |
| Gaia-BHOI-074 | 19 | 19 | 0 | 2.9 | – | – |
| Gaia-BHOI-075 | 27 | 27 | 0 | 4.5 | – | $F_{2}/F_{1}=0.31$ |
| Gaia-BHOI-085 | 20 | 20 | 0 | 5.3 | – | – |
| Gaia-BHOI-094 | 22 | 22 | 0 | 5.2 | – | – |
| Gaia-BHOI-096 | 53 | 53 | 7 | 22.8 | FEROS (5), NTT/EMMI (2) | EMMI local red. |
| Gaia-BHOI-097 | 10 | 0 | 1 | 6.4 | FEROS (1) | – |
| Gaia-BHOI-098 | 1 | 0 | 17 | 14.4 | SALT/HRS (16), FEROS (1) | 16 HRS (2019), 1 FEROS (2005) |
| Gaia-BHOI-099 | 0 | 0 | 0 | – | – | $G=19.1$, no RVS |
| Gaia-BHOI-104 | 58 | 0 | 4 | 5.2 | UVES (4), CRIRES (6, NIR) | hot-star RVS flag |
| Gaia-BHOI-107 | 20 | 20 | 0 | 4.3 | – | +6 dbl epochs (alias); LPV |
| Gaia-BHOI-108 | 23 | 23 | 0 | 5.1 | – | – |
| Gaia-BHOI-109 | 45 | 45 | 0 | 5.1 | – | – |
| Gaia-BHOI-110 | 5 | 0 | 0 | 4.1 | – | 5 flagged RVS only |
| Gaia-BHOI-111 | 16 | 16 | 0 | 4.5 | – | – |
| Gaia-BHOI-123 | 14 | 14 | 1 | 10.1 | RAVE (1) | – |
| Gaia-BHOI-126 | 29 | 28 | 0 | 4.6 | – | – |

Note. — $N_{\rm RVS,tot}$ is the number of Gaia RVS single-lined epochs with a finite velocity; $N_{\rm RVS,val}$ is the subset with rv_validity_flag=True; $N_{\rm ext}$ is the number of external optical spectra measured by our RV pipeline. Baseline spans the earliest to latest usable epoch (RVS plus external).

## IV Methods

### IV.1 External radial-velocity measurements

External optical spectra were measured using a uniform pipeline with two instrument- and spectral-type-appropriate modes:

1. 1.

Cross-correlation against MARCS templates (cool/FGK–M stars, 304 spectra): spectra are continuum-normalised in $\sim 1200$ Å segments via iterative $\sigma$-clipped polynomials after median-filter rejection of cosmic rays and sky residuals, with major telluric bands (6860–6940, 7590–7700, 8100–8400, 8900–9200 Å) and strong Balmer cores masked. Normalised cross-correlation (CCF) is evaluated over a small grid of MARCS synthetic templates [40, $T_{\rm eff}=3000$–$8000$ K;] broadened by $\mathrm{FWHM}=5$, $15$, and $35$ km s -1.
2. 2.

Strong-line Gaussian fitting (hot O/B/A stars, supergiants, and emission-line objects, 134 spectra): photospheric absorption lines (H$\beta$, H$\gamma$, H$\delta$, He i $\lambda\lambda 4471,5876,6678$, or Ca ii triplet where appropriate) are fitted locally with Gaussian profiles and combined via weighted medians. For the SALT/HRS spectra of BHOI-098 (LSS 1922), circumstellar H$\alpha$ emission is explicitly excluded and only photospheric absorption lines are fitted, yielding $1$–$2$ km s -1 intra-night repeatability.

Strict care was taken with wavelength scales and barycentric frames (Appendix A): FEROS, UVES, HARPS, X-SHOOTER, HERMES, RAVE, CCD700, SALT/HRS, and NTT/EMMI are treated on an air wavelength scale, while ESPRESSO, LAMOST, SDSS, DESI, and Gaia RVS are on vacuum wavelengths (converted consistently via PyAstronomy.vactoair2; 16; confusing air and vacuum introduces an $\sim 80$ km s -1 velocity bias). Barycentric corrections are applied only to topocentric products (SPECSYS=TOPOCENT), avoiding double-correction of already heliocentric/barycentric survey products (LAMOST, SDSS, DESI, RAVE, GALAH, Ondřejov). Measurements are assigned quality grades A ($r_{\max}\geq 0.30$), B ($r_{\max}\geq 0.15$), C ($r_{\max}\geq 0.07$), or D (unreliable; excluded from orbital fits). Spectra whose header pointing deviates by $>10^{\prime\prime}$ from the Gaia target (checked via OBJECT names for offset sky fibres) are rejected.

### IV.2 Gaia RVS time convention and validity flags

Gaia DR4 publishes RVS transit times obs_time_rv as barycentric TCB days since JD 2455197.5, whereas orbital periastron times t_periastron in bh_two_body_orbit are given relative to the DR4 reference epoch J2017.5 ($\mathrm{JD}=2451545.0+17.5\times 365.25=2457936.875$). Converting both to $\mathrm{MJD}=\mathrm{JD}-2400000.5$ therefore requires

$\displaystyle\mathrm{MJD}_{\rm RVS}$

$\displaystyle=\texttt{obs\_time\_rv}+55197.0,$

(1)

$\displaystyle T_{\rm peri}~[\mathrm{MJD}]$

$\displaystyle=\texttt{t\_periastron}+57936.375.$

(2)

Using $55197.5$ instead of $55197.0$ introduces a $0.5$ d phase error that is negligible for $P>200$ d systems ($\Delta\phi<0.0025$) but catastrophic for short-period binaries: on Gaia BH4 ($P=1.878$ d), Eq. (1) reduces the RVS residual RMS from $367$ km s -1 to $23.6$ km s -1 and recovers $K_{\rm RVS}/K_{\rm cat}=1.000$ (Table 4).

In our primary MCMC Keplerian fits (Table 5), we include only single-lined RVS epochs with rv_validity_flag=True. However, because Gaia’s RVS pipeline systematically flags hot stars (and some LPVs) invalid due to template mismatch even when the relative velocities track the true orbit [74], we also perform separate diagnostic fixed-orbit checks on flagged RVS time series (most notably BHOI-104) and clearly distinguish them from validated fits.

### IV.3 Keplerian orbit fitting

For each purely astrometric (Orbital) target with sufficient valid RVS or external RV coverage, we fit the standard single-line Keplerian model

$V(t)=\gamma+K\left[\cos\left(\nu(t)+\omega\right)+e\cos\omega\right],$

(3)

where the true anomaly $\nu(t)$ is obtained by solving Kepler’s equation from mean anomaly $M(t)=2\pi(t-T_{0})/P$. The free parameters are $(P,T_{0},e,\omega,K,\gamma,\ln\sigma_{\rm jit})$, where $\sigma_{\rm jit}$ is an intrinsic/systematic RV jitter added in quadrature to the formal velocity uncertainties. When external RVs are fitted jointly with Gaia RVS (Gaia-BHOI-042), one constant instrumental zero-point offset $\Delta v_{\rm ext}$ is included.

Gaussian priors from Gaia’s astrometric solution are placed on $(P,T_{0},e,\omega)$ when well constrained by astrometry; for near-circular orbits (BHOI-096, BHOI-109), where $T_{0}$ and $\omega$ are strongly degenerate in astrometry, priors are placed only on $(P,e)$; for the LPV BHOI-042, only $P$ carries a Gaussian prior (allowing $\omega$ to select the correct branch of the astrometric $180^{\circ}$ degeneracy in $\omega$). We verified via fixed-orbit linear fits on both $\omega$ and $\omega+180^{\circ}$ that every fitted target lies on the physically correct $\omega$ branch. Posteriors are sampled with an affine-invariant Goodman–Weare ensemble MCMC sampler [31, 32 walkers, 1000–1500 burn-in steps, 3000–3500 production steps, thinned by 5;]. We report posterior medians and 16–84% credible intervals, and also perform linear fixed-orbit fits for $(K,\gamma)$ holding $(P,T_{0},e,\omega)$ at Gaia’s values as a direct check.

### IV.4 Mass functions, inclination projection, and consistency criteria

The spectroscopic RV mass function is

$f_{\rm RV}=\frac{PK^{3}(1-e^{2})^{3/2}}{2\pi G}=\frac{M_{2}^{3}\sin^{3}i}{(M_{1}+M_{2})^{2}}.$

(4)

In contrast, the Gaia DR4 astrometric mass function published in bh_two_body_orbit [35, Eq. 1 of] is inclination-free:

$\begin{split}f_{\rm M,a}&=\left(\frac{a_{0}}{\varpi_{\rm corr}}\right)^{3}P_{\rm yr}^{-2}\\
&=\frac{M_{2}^{3}}{(M_{1}+M_{2})^{2}}\left|1-\frac{F_{2}/F_{1}}{q}\right|^{3}\left(1+\frac{F_{2}}{F_{1}}\right)^{-3},\end{split}$

(5)

where $a_{0}$ is the photocentric semi-major axis, $\varpi_{\rm corr}$ is the bias-corrected parallax, $q=M_{2}/M_{1}$, and $F_{2}/F_{1}$ is the $G$-band secondary-to-primary flux ratio. For a completely dark companion ($F_{2}/F_{1}=0$), $f_{\rm RV}=f_{\rm M,a}\sin^{3}i$ (and Gaia’s published mass_function_spectro in AstroSpectroSB1 solutions is likewise already deprojected by $\sin^{3}i$, which we verified directly on all solid systems).

Therefore, the RV semi-amplitude predicted by a purely astrometric Gaia orbit under the dark-companion hypothesis is

$K_{\rm pred}=\left[\frac{2\pi G\,f_{\rm M,a}}{P(1-e^{2})^{3/2}}\right]^{1/3}|\sin i|.$

(6)

Including the $|\sin i|$ projection factor in Eq. (6) is critical: omitting it overpredicts $K_{\rm pred}$ by $1/|\sin i|$ and creates spurious amplitude tensions for face-on or moderately inclined binaries (e.g. Gaia-BHOI-109 at $i=142.2^{\circ}$ and BHOI-043 at $i=167.1^{\circ}$). We propagate asymmetric uncertainties on $K_{\rm pred}$ via Monte Carlo sampling of Gaia’s $(f_{\rm M,a},i,P,e)$ error intervals, and quantify agreement using both the amplitude ratio $K_{\rm RV}/K_{\rm pred}$ (or $K_{s}/K_{a}=(f_{\rm M,s}/f_{\rm M,a})^{1/3}$ for AstroSpectroSB1 systems) and the signed tension $z=(K_{\rm RV}-K_{\rm pred})/\sigma_{\rm comb}$ computed with the appropriate one-sided combined $1\sigma$ uncertainty. We classify orbits with $|z|<2\sigma$ and no contradicting evidence as consistent/confirmed, systems with $2\sigma\leq|z|<3\sigma$ as mild tension, and systems with $|z|\geq 3\sigma$ (or high-$F_{2}/F_{1}$ photocentric-dilution evidence) as discrepant.

### IV.5 Non-LTE spectroscopy and broadband SED fitting of hot subdwarfs

For the hot-subdwarf primary of Gaia BH6, which has an archival LAMOST LRS spectrum ($R\simeq 1800$), atmospheric parameters ($T_{\rm eff}$, $\log g$, and $\log[n(\mathrm{He})/n(\mathrm{H})]$) are derived by fitting the blue optical spectrum ($3700$–$5500$ Å) with the XTGRID package [65], which computes synthetic non-LTE model atmospheres and spectra using TLUSTY and SYNSPEC [48, 56, 49]. To determine the stellar radius $R$ and visual extinction $A_{V}$, we fit the broadband optical-to-mid-infrared spectral energy distribution (SED) built from Gaia DR4 [32, 34, $G$, $G_{\rm BP}$, and $G_{\rm RP}$;], APASS [46, $g,r,i,B,V$;], 2MASS [78, $J,H,K_{s}$;], and WISE [84, $W1,W2$;]. We set an additional systematic photometric uncertainty of $0.03$ mag as an uncertainty floor for each band. Holding $(T_{\rm eff},\log g,\log[n(\mathrm{He})/n(\mathrm{H})])$ fixed at the spectroscopic best-fit values, we interpolate the hydrogen–helium Tübingen NLTE Model Atmosphere Package grid [83, 72, TMAP Grid 4;] via the Virtual Observatory SED Analyzer [5, VOSA;], scale the flux by $(R/D)^{2}$, and redden with the E. L. Fitzpatrick [30] extinction law ($R_{V}=3.1$; 10) implemented in extinction [4]. A Gaussian prior on distance $D$ is set from the bias-corrected Gaia DR4 parallax, with flat positive priors on $R$ and $A_{V}$. Combining $\log g$ and $R$ yields the spectroscopic primary mass $M_{\star}=gR^{2}/G$, which is then propagated with Gaia’s astrometric mass function to update $M_{\rm BH}$.

## V Results

### V.1 Validation on the solid DR4 sample

Before evaluating the uncertain candidates, we tested our ephemeris convention (Eqs. 1– 2) and external RV pipeline on all eight solid confidence-level-1 systems that have AstroSpectroSB1 solutions. Table 4 reports the recovered RV semi-amplitudes $K_{\rm RVS}$ and $K_{\rm ext}$ obtained by fitting $(K,\gamma)$ with $(P,T_{0},e,\omega)$ fixed to Gaia’s catalogue values.

Across nearly four orders of magnitude in period ($P=1.88$ to $4400$ d) and over an order of magnitude in amplitude ($K_{\rm cat}=25.2$ to $318.1$ km s -1), our pipeline recovers Gaia’s published $K_{\rm cat}$ from the epoch RVS data to within $0.0$–$1.9\%$ ($K_{\rm RVS}/K_{\rm cat}=0.981$–$1.012$). For Gaia BH1 (39 quality-A/B ESPRESSO and X-SHOOTER spectra) and Gaia BH2 (47 FEROS spectra), our external RV pipeline independently recovers $K_{\rm cat}$ to within $2.4\%$ and $4.0\%$, with median systemic-velocity offsets of only $-0.08$ and $-0.11$ km s -1, respectively; the single quality-B UVES spectrum of Gaia BH3 agrees within $+1.4$ km s -1. This confirms that our time conventions, Keplerian solver, and cross-correlation zero points are accurate and unbiased.

Table 4: Validation of the RV and ephemeris pipeline on the eight solid (AstroSpectroSB1) Gaia DR4 BH systems.

| Name | $P$ | $K_{\rm cat}$ | $\gamma_{\rm cat}$ | $N_{\rm RVS}$ | $K_{\rm RVS}$ | $K_{\rm RVS}/K_{\rm cat}$ | RMS RVS | $N_{\rm ext}$ | $K_{\rm ext}/K_{\rm cat}$ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| | (d) | (km s -1) | (km s -1) | | (km s -1) | | (km s -1) | (A/B) | |
| Gaia-BH1 | 185.42 | 65.42 | 48.35 | 24 | $65.82\pm 6.98$ | 1.006 | 15.35 | 39 | 1.024 |
| Gaia-BH2 | 1276.85 | 25.21 | -4.28 | 22 | $24.75\pm 0.93$ | 0.981 | 1.31 | 47 | 1.040 |
| Gaia-BH3 | 4399.63 | 55.94 | -356.95 | 17 | $56.61\pm 0.63$ | 1.012 | 1.52 | 1 | $\Delta v=+1.4$ |
| Gaia-BH4 | 1.88 | 318.06 | -6.54 | 26 | $318.03\pm 2.96$ | 1.000 | 23.58 | 0 | $\cdots$ |
| Gaia-BH12 | 1790.25 | 37.83 | -5.57 | 60 | $37.71\pm 0.67$ | 0.997 | 3.44 | 0 | $\cdots$ |
| Gaia-BH15 | 2620.75 | 56.81 | -81.67 | 16 | $56.91\pm 0.69$ | 1.002 | 1.85 | 0 | $\cdots$ |
| Gaia-BH17 | 21.65 | 114.94 | 6.72 | 40 | $114.18\pm 2.48$ | 0.993 | 46.34 | 0 | $\cdots$ |
| Gaia-BH26 | 1984.44 | 27.16 | 41.74 | 34 | $27.18\pm 1.11$ | 1.001 | 5.99 | 0 | $\cdots$ |

Note. — Fixed-orbit recovery tests using the exact Gaia DR4 time convention ($\mathrm{MJD}_{\rm RVS}=\texttt{obs\_time\_rv}+55197.0$, $T_{\rm peri}=t_{\rm peri}+57936.375$). $K_{\rm RVS}$ and $K_{\rm ext}$ are linear fits for $(K,\gamma)$ with $(P,T_{0},e,\omega)$ fixed to the Gaia solution. Across all eight systems ($P=1.88$–$4400$ d), $K_{\rm RVS}/K_{\rm cat}$ lies within 0.981–1.012. For Gaia BH1 (ESPRESSO/X-SHOOTER) and BH2 (FEROS), our external RV pipeline recovers $K_{\rm cat}$ within 2.4–4.0% with median zero-point offsets of $-0.1$ km s -1; for Gaia BH3, the single quality-B UVES spectrum agrees within $+1.4$ km s -1.

### V.2 Independent Keplerian RV fits to Orbital candidates

Among the 17 purely astrometric (Orbital) confidence-level-2 candidates, 7 have well-sampled, validated RV curves suitable for full MCMC Keplerian fitting: six from valid Gaia RVS epochs (Gaia-BHOI-042, 043, 085, 096, 107, and 109, with 5 external spectra added for BHOI-042) and one from our newly incorporated 16 SALT/HRS spectra (Gaia-BHOI-098 / LSS 1922). Three additional targets (Gaia-BHOI-072, 074, and 111) have 10–19 valid RVS epochs with high noise or poor phase coverage; we report them separately as exploratory fits. Table 5 presents all ten fits, and Figure 2 displays the phase-folded RV curves for the 7 primary targets plus our diagnostic fit to the hot-star-flagged RVS epochs and UVES spectra of Gaia-BHOI-104.

Table 5: Independent Keplerian RV fits for confidence-level-2 purely astrometric (Orbital) candidates, compared against the inclination-projected Gaia prediction $K_{\rm pred}$ (Eq. 6).

| ID | $N_{\rm RVS}/N_{\rm ext}$ | $P$ | $e$ | $K_{\rm RV}$ | $\gamma$ | Jitter | $i$ | $K_{\rm pred}$ | $K_{\rm RV}/K_{\rm pred}$ | $z$ | $f_{\rm RV}/\sin^{3}i$ ($f_{\rm M,a}$) | RMS |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| | | (d) | | (km s -1) | (km s -1) | (km s -1) | ( ∘) | (km s -1) | | ($\sigma$) | ($M_{\odot}$) | (km s -1) |
| Primary fits (well-sampled RV curves) | | | | | | | | | | | | |
| Gaia-BHOI-042 | 47/5 | $1929.2\pm 33.1$ | $0.036\pm 0.031$ | $25.25\pm 0.93$ | $-63.0\pm 0.7$ | 4.39 | $71.0\pm 2.2$ | $23.9\pm 3.1$ | 1.05 | $+0.4$ | 3.81 (3.50) | 4.13 |
| Gaia-BHOI-043 | 46/0 | $1153.3\pm 6.4$ | $0.318\pm 0.026$ | $8.85\pm 0.58$ | $22.3\pm 0.3$ | 0.06 | $167.1\pm 8.7$ | $6.1\pm 3.8$ | 1.46 | $+0.7$ | 6.22 (2.02) | 0.97 |
| Gaia-BHOI-085 | 20/0 | $1030.8\pm 9.7$ | $0.318\pm 0.068$ | $18.66\pm 2.55$ | $1.3\pm 1.6$ | 6.74 | $117.5\pm 2.2$ | $30.0\pm 3.4$ | 0.62 | $-2.8$ | 0.84 (3.47) | 6.31 |
| Gaia-BHOI-096 | 53/0 | $1184.3\pm 3.9$ | $0.020\pm 0.013$ | $38.33\pm 1.05$ | $-8.7\pm 0.7$ | 4.89 | $121.0\pm 0.8$ | $33.1\pm 1.4$ | 1.16 | $+2.9$ | 10.96 (7.10) | 4.71 |
| Gaia-BHOI-098 | 0/16 | $221.9\pm 0.8$ | $0.659\pm 0.130$ | $61.29^{+29.05}_{-17.28}$ | $3.4\pm 4.3$ | 5.48 | $131.2\pm 5.9$ | $47.7\pm 11.2$ | 1.29 | $+0.6$ | 5.31 (2.93) | 5.52 |
| Gaia-BHOI-107 | 20/0 | $242.1\pm 0.4$ | $0.507\pm 0.040$ | $80.25\pm 7.93$ | $-36.5\pm 2.1$ | 2.13 | $53.3\pm 3.6$ | $40.7\pm 3.7$ | 1.97 | $+4.9$ | 16.28 (2.55) | 2.10 |
| Gaia-BHOI-109 | 45/0 | $1673.6\pm 14.4$ | $0.020\pm 0.013$ | $16.70\pm 0.34$ | $-30.6\pm 0.2$ | 1.49 | $142.2\pm 1.8$ | $16.3\pm 0.9$ | 1.02 | $+0.4$ | 3.51 (3.31) | 1.42 |
| Exploratory fits (sparse or high-noise RVS epochs; $K_{\rm RV}$ weakly constrained) | | | | | | | | | | | | |
| Gaia-BHOI-072 | 10/0 | $1464.2\pm 41.7$ | $0.110\pm 0.050$ | $6.43^{+7.22}_{-4.56}$ | $60.9\pm 5.8$ | 16.80 | $23.5\pm 7.4$ | $9.7\pm 3.1$ | 0.67 | $-0.4$ | 0.68 (2.12) | 15.10 |
| Gaia-BHOI-074 | 19/0 | $546.8\pm 1.4$ | $0.462\pm 0.034$ | $27.77\pm 3.52$ | $47.4\pm 2.4$ | 8.76 | $144.7\pm 3.1$ | $22.5\pm 2.0$ | 1.23 | $+1.3$ | 4.38 (2.41) | 9.07 |
| Gaia-BHOI-111 | 16/0 | $1044.0\pm 5.4$ | $0.815\pm 0.050$ | $25.66^{+29.16}_{-16.75}$ | $11.4\pm 6.8$ | 17.41 | $21.3\pm 15.1$ | $16.2\pm 10.8$ | 1.58 | $+0.5$ | 9.58 (2.01) | 24.23 |

Note. — Posterior medians and $1\sigma$ (16–84%) uncertainties from MCMC fits with Gaussian priors on the Gaia astrometric orbital elements ($P$, $e$, $K_{\rm RV}$, $\gamma$; see Sect. IV.3); the inclination $i$ and its $1\sigma$ uncertainty are taken from the Gaia DR4 astrometric solution. Jitter and RMS denote the posterior-median nuisance scatter term and the best-fit residual RMS, respectively. $K_{\rm pred}$ is the RV semi-amplitude implied by Gaia’s inclination-free astrometric mass function $f_{\rm M,a}$ multiplied by $|\sin i|$ (Eq. 6), with 16–84% uncertainties propagated via Monte Carlo sampling of $(f_{\rm M,a},i,P,e)$. $z=(K_{\rm RV}-K_{\rm pred})/\sigma_{\rm comb}$ measures the signed tension using the one-sided combined uncertainty. $f_{\rm RV}/\sin^{3}i$ is the deprojected spectroscopic mass function directly comparable to $f_{\rm M,a}$ (in parentheses). For Gaia-BHOI-098 (16 SALT/HRS spectra), the fixed-orbit fit gives $K_{\rm fix}=46.1\pm 4.9$ km s -1 ($K_{\rm fix}/K_{\rm pred}=0.97\pm 0.10$). For Gaia-BHOI-107, only the 20 single-lined RVS epochs (verified on both Ca ii and isolated Pa14) are fitted, while the 6 rows in rvs_epoch_parameters_double are excluded as spurious Ca ii–Paschen CCF aliases (Sect. VI.3); the $+4.9\sigma$ excess $K_{\rm RV}/K_{\rm pred}=1.97$ indicates photocentric dilution by a luminous secondary (or astrometric bias).

Figure 2: Phase-folded Keplerian RV fits for the 7 primary confidence-level-2 Orbital targets plus the diagnostic hot-star RVS + UVES check on Gaia-BHOI-104 (bottom right). Black stars show valid Gaia RVS epochs, blue squares show external spectra (Ondřejov/HERMES for BHOI-042; SALT/HRS for BHOI-098; UVES for BHOI-104), and open grey circles in BHOI-104 show hot-star-flagged RVS epochs. In BHOI-107, orange triangles and open green squares mark the 6 rvs_epoch_parameters_double RVS entries (excluded from the single-lined fit as spurious Ca ii–Paschen aliases; Sect. VI.3). Red solid curves and shaded bands show the MCMC median and 16–84% credible intervals; blue dashed curves show the inclination-projected Gaia astrometric prediction $K_{\rm pred}$ (Eq. 6). Lower sub-panels show residuals (O$-$ C).

Once the $|\sin i|$ projection factor is applied, the 7 primary fits separate cleanly into two groups:

- •

Four confirmed orbits ($|z|<1\sigma$): Gaia-BHOI-042 ($K_{\rm RV}/K_{\rm pred}=1.05$, $+0.4\sigma$), Gaia-BHOI-109 ($1.02$, $+0.4\sigma$, RMS $1.42$ km s -1), Gaia-BHOI-043 ($1.46$, $+0.7\sigma$, RMS $0.97$ km s -1, nearly face-on at $i=167.1^{\circ}\pm 8.7^{\circ}$), and Gaia-BHOI-098 / LSS 1922 ($1.29$, $+0.6\sigma$ from MCMC; fixed-orbit $K_{\rm fix}/K_{\rm pred}=0.97\pm 0.10$, RMS $5.5$ km s -1 from 16 SALT/HRS spectra). In addition, the 58 hot-star-flagged RVS epochs and 4 UVES spectra of Gaia-BHOI-104 independently trace its $1889$ d orbit with $K_{\rm fix}/K_{\rm pred}=1.05$ (RMS $6.6$ km s -1).
- •

Three amplitude discrepancies with physically distinct signs: Gaia-BHOI-107 exhibits $K_{\rm RV}=80.3^{+8.7}_{-7.1}$ vs. $K_{\rm pred}=40.7^{+3.8}_{-3.6}$ km s -1 ($K_{\rm RV}/K_{\rm pred}=1.97$, $+4.9\sigma$) from its 20 verified single-lined RVS epochs, indicating strong astrometric photocentric dilution by a luminous companion (while its 6 rvs_epoch_parameters_double rows are spurious CCF aliases; Sect. VI.3); Gaia-BHOI-096 ($G=6.16$, HD 100198) shows a modest $+2.9\sigma$ excess ($K_{\rm RV}/K_{\rm pred}=1.16$); and Gaia-BHOI-085 exhibits a $-2.8\sigma$ RV deficit ($K_{\rm RV}/K_{\rm pred}=0.62$, jitter $6.7$ km s -1).

### V.3 Global consistency across the catalogue

Figure 3 synthesises the spectroscopic-to-astrometric amplitude ratio across the entire verifiable DR4 sample: the 8 solid AstroSpectroSB1 validation targets, the 10 confidence-level-2 AstroSpectroSB1 targets (plotted via $K_{s}/K_{a}=(f_{\rm M,s}/f_{\rm M,a})^{1/3}$), our 7 primary and 3 exploratory Keplerian fits, and the BHOI-104 diagnostic.

The solid validation systems cluster tightly around unity ($K_{s}/K_{a}=0.97$–$1.04$, with only Gaia BH17 slightly lower at $0.92$). Among the 10 confidence-level-2 AstroSpectroSB1 systems, seven (BHOI-037, 041, 044, 046, 057, 094, and 126) likewise sit cleanly within $K_{s}/K_{a}=1.00$–$1.16$ with small RVS residuals ($0.4$–$3.9$ km s -1), while three stand out: Gaia-BHOI-075 lies at $K_{s}/K_{a}=1.55$ alongside a high NSS flux ratio ($F_{2}/F_{1}=0.31$), matching BHOI-107 in the photocentric-dilution regime ($K_{\rm RV}>K_{\rm pred}$); whereas Gaia-BHOI-027 ($e=0.990$, $K_{s}/K_{a}=0.73$, LAMOST offset $-25$ km s -1) and Gaia-BHOI-123 ($K_{s}/K_{a}=0.31$) fall in the RV-deficit regime alongside BHOI-085.

Figure 3: Spectroscopic-to-astrometric RV amplitude ratio $K_{\rm RV}/K_{\rm pred}$ (including the $|\sin i|$ factor) versus orbital period $P$. Blue squares show the eight solid AstroSpectroSB1 systems; orange triangles show the ten confidence-level-2 AstroSpectroSB1 systems; red stars with propagated $1\sigma$ error bars show our 7 primary MCMC fits to confidence-level-2 Orbital targets; open red diamonds show the 3 noisy exploratory fits; and the purple cross marks the hot-star RVS + UVES diagnostic for BHOI-104. The green band marks $\pm 20\%$ around unity. Systems well above unity (BHOI-107, BHOI-075, and mildly BHOI-096) lie in the astrometric photocentric-dilution regime ($F_{2}/F_{1}>0$), whereas systems below unity (BHOI-085, BHOI-123, BHOI-027) show RV-amplitude deficits.

### V.4 Primary Keplerian RV fits to purely astrometric candidates

These seven confidence-level-2 Orbital candidates have well-sampled RV curves (six from valid Gaia RVS epochs, one from SALT/HRS) that permit an independent MCMC Keplerian fit (Table 5; Fig. 2).

#### V.4.1 Gaia-BHOI-042 (Gaia DR4 2013448099637948672)

Gaia solution. Gaia DR4 lists an Orbital solution with $P=2092.96$ d and $e=0.054$. The astrometric mass function is $f_{\rm M,a}=3.50$ $M_{\odot}$ (2.32–4.90, orbit significance 5.1$\sigma$), with inclination $i=71.0^{\circ}\pm 2.2^{\circ}$. The star lies at $d=3.17$ kpc with $G=8.01$. No NSS component masses are published. Classified as long period variable by the Gaia variability pipeline.

RV verification. The 47 Gaia RVS epochs plus 5 external spectra (4 Ondřejov/CCD700 and 1 Mercator/HERMES in 2024) clearly trace the $\sim 1929$ d orbit with $K_{\rm RV}=25.25\pm 0.93$ km s -1, agreeing closely with $K_{\rm pred}=23.9^{+3.1}_{-3.2}$ km s -1 ($K_{\rm RV}/K_{\rm pred}=1.05$, $+0.4\sigma$; $f_{\rm RV}/\sin^{3}i=3.81$ vs. $f_{\rm M,a}=3.50\,M_{\odot}$). Because the star is flagged as an LPV and exhibits a jitter of $4.4$ km s -1, stellar pulsation contributes to the scatter, but the large coherent RV amplitude confirms the Gaia astrometric orbit.

#### V.4.2 Gaia-BHOI-109 (Gaia DR4 5865791558052015872)

Gaia solution. Gaia DR4 lists an Orbital solution with $P=1695.20$ d and $e=0.021$. The astrometric mass function is $f_{\rm M,a}=3.31$ $M_{\odot}$ (2.92–3.76, orbit significance 39.4$\sigma$), with inclination $i=142.2^{\circ}\pm 1.8^{\circ}$. The star lies at $d=2.65$ kpc with $G=8.39$. The NSS table gives $M_{1}=13.09$ $M_{\odot}$ without an $M_{2}$ estimate.

RV verification. The 45 Gaia RVS epochs define an exceptionally clean circular orbit (RMS $1.42$ km s -1, jitter $1.49$ km s -1) with $K_{\rm RV}=16.70\pm 0.34$ km s -1. Once the Gaia inclination $i=142.2^{\circ}$ ($\sin i=0.613$) is properly applied, $K_{\rm pred}=16.32^{+0.96}_{-0.93}$ km s -1, yielding $K_{\rm RV}/K_{\rm pred}=1.02$ ($+0.4\sigma$) and $f_{\rm RV}/\sin^{3}i=3.51$ vs. $f_{\rm M,a}=3.31\,M_{\odot}$. This is the cleanest RV confirmation among the newly fitted Orbital targets; with $M_{1}=13.1\,M_{\odot}$, the inferred unseen mass is $M_{2}\approx 13.5\,M_{\odot}$, so optical spectroscopy to test for a luminous massive companion is high priority.

#### V.4.3 Gaia-BHOI-043 (Gaia DR4 2018257256114218752)

Gaia solution. Gaia DR4 lists an Orbital solution with $P=1149.64$ d and $e=0.320$. The astrometric mass function is $f_{\rm M,a}=2.02$ $M_{\odot}$ (1.63–2.53, orbit significance 34.3$\sigma$), with inclination $i=167.1^{\circ}\pm 8.7^{\circ}$. The star lies at $d=4.21$ kpc with $G=12.73$. The NSS table gives $M_{1}=6.44$ $M_{\odot}$ without an $M_{2}$ estimate.

RV verification. The 46 Gaia RVS epochs yield a razor-sharp Keplerian curve (RMS $0.97$ km s -1, jitter $0.06$ km s -1) with $K_{\rm RV}=8.85\pm 0.58$ km s -1 and $e=0.318$. Because the orbit is nearly face-on ($i=167.1^{\circ}\pm 8.7^{\circ}$, $\sin i=0.223$), the astrometric prediction is $K_{\rm pred}=6.06^{+3.92}_{-3.74}$ km s -1, so the RV amplitude lies comfortably within $+0.7\sigma$ of the Gaia orbit ($K_{\rm RV}/K_{\rm pred}=1.46$). Combining the precise $K_{\rm RV}$ with $f_{\rm M,a}=2.02\,M_{\odot}$ tightens the inclination to $i\approx 161^{\circ}$ ($\sim 0.7\sigma$ from the astrometric median) and supports a massive companion ($M_{2}\sim 10$–$14\,M_{\odot}$ for $M_{1}=6.4\,M_{\odot}$).

#### V.4.4 Gaia-BHOI-098 (Gaia DR4 5350445548988371456)

Gaia solution. Gaia DR4 lists an Orbital solution with $P=221.94$ d and $e=0.609$. The astrometric mass function is $f_{\rm M,a}=2.93$ $M_{\odot}$ (1.74–4.62, orbit significance 6.6$\sigma$), with inclination $i=131.2^{\circ}\pm 5.9^{\circ}$. The star lies at $d=3.54$ kpc with $G=10.14$. No NSS component masses are published. Classified as long period variable by the Gaia variability pipeline.

RV verification. Gaia-BHOI-098 is the known hydrogen-deficient / extreme helium supergiant binary LSS 1922 (CPD$-58^{\circ}2721$; 63). Its Gaia RVS data contain only a single flagged outlier ($-569$ km s -1), but our compilation adds 16 official MIDAS-reduced SALT/HRS spectra obtained over 8 nights in 2019 April–July (phase $\phi=0.40$–$0.73$, inside the Gaia DR4 baseline), plus one 2005 FEROS spectrum. The HRS photospheric velocities decrease smoothly from $+20$ km s -1 to $-27$ km s -1, matching the Gaia phase and slope: a fixed-orbit fit gives $K_{\rm fix}=46.1\pm 4.9$ km s -1 ($K_{\rm fix}/K_{\rm pred}=0.97\pm 0.10$, RMS $6.3$ km s -1), while the full MCMC with Gaia priors gives $K_{\rm RV}=61.3^{+29.1}_{-17.3}$ km s -1 ($+0.6\sigma$ from $K_{\rm pred}=47.7^{+12.7}_{-9.7}$ km s -1, RMS $5.5$ km s -1). The single 2005 FEROS epoch ($-47.1$ km s -1, 23.5 cycles earlier) is consistent with the periastron RV minimum if $P\approx 220.2$ d ($-2.3\sigma$ from Gaia’s $221.94\pm 0.76$ d). Thus the Gaia orbit is independently confirmed, though as an evolved stripped/HdB system (like $\upsilon$ Sgr) a luminous accreting or Be companion must be tested before claiming a BH.

#### V.4.5 Gaia-BHOI-096 (Gaia DR4 5334418414698679936)

Gaia solution. Gaia DR4 lists an Orbital solution with $P=1186.28$ d and $e=0.007$. The astrometric mass function is $f_{\rm M,a}=7.10$ $M_{\odot}$ (6.29–8.04, orbit significance 111.8$\sigma$), with inclination $i=121.0^{\circ}\pm 0.8^{\circ}$. The star lies at $d=3.03$ kpc with $G=6.16$. The NSS table gives $M_{1}=33.03$ $M_{\odot}$ without an $M_{2}$ estimate.

RV verification. This brightest candidate in the sample ($G=6.16$, HD 100198, A3 Ia supergiant) has 53 valid RVS epochs (plus 5 archival FEROS and 2 locally reduced NTT/EMMI spectra). Fitting the 53 RVS epochs yields $P=1184.3\pm 3.9$ d, $e=0.020$, and $K_{\rm RV}=38.33\pm 1.05$ km s -1 (RMS $4.71$ km s -1). Accounting for $i=121.0^{\circ}\pm 0.8^{\circ}$ ($\sin i=0.857$), the Gaia astrometric prediction is $K_{\rm pred}=33.14^{+1.43}_{-1.36}$ km s -1, so $K_{\rm RV}$ is $16\%$ ($+2.9\sigma$) larger than predicted ($f_{\rm RV}/\sin^{3}i=10.96$ vs. $f_{\rm M,a}=7.10\,M_{\odot}$). In our Gaia RVS epoch spectra (Fig. 4), both Ca ii and Paschen lines are present (their $100$–$160$ km s -1 spacing produces apparent double troughs at $R\approx 11\,500$, not an SB2). A $16\%$ excess of $K_{\rm RV}$ over $K_{\rm pred}$ is naturally explained by either mild photocentric dilution ($F_{2}/F_{1}\sim 0.1$ from a luminous massive companion around this $M_{1}\approx 33\,M_{\odot}$ supergiant) or a $\sim 15\%$ parallax/astrometric-amplitude systematic at $G=6.2$.

#### V.4.6 Gaia-BHOI-085 (Gaia DR4 5241913370370766848)

Gaia solution. Gaia DR4 lists an Orbital solution with $P=1031.03$ d and $e=0.328$. The astrometric mass function is $f_{\rm M,a}=3.47$ $M_{\odot}$ (2.54–4.81, orbit significance 17.3$\sigma$), with inclination $i=117.5^{\circ}\pm 2.2^{\circ}$. The star lies at $d=5.65$ kpc with $G=11.71$. The NSS mass table gives $M_{1}=4.44$ $M_{\odot}$ and $M_{2}=8.32$ $M_{\odot}$ (7.02–9.95).

RV verification. The 20 Gaia RVS epochs yield $K_{\rm RV}=18.66\pm 2.55$ km s -1 with substantial scatter (jitter $6.74$ km s -1, RMS $6.31$ km s -1). Compared against $K_{\rm pred}=30.0^{+3.7}_{-3.0}$ km s -1 ($i=117.5^{\circ}$, $\sin i=0.887$), the RV amplitude is $38\%$ lower ($K_{\rm RV}/K_{\rm pred}=0.62$, $-2.8\sigma$; $f_{\rm RV}/\sin^{3}i=0.84$ vs. $f_{\rm M,a}=3.47\,M_{\odot}$). Unlike BHOI-096 and BHOI-107, this is a true RV-amplitude deficit that cannot be explained by photocentric dilution alone; it points to line blending by a luminous companion, intrinsic variability/noise in the 20 RVS epochs, or an overestimated astrometric orbit, making BHOI-085 a prime target for high-resolution follow-up.

#### V.4.7 Gaia-BHOI-107 (Gaia DR4 5858879379518839168)

Gaia solution. Gaia DR4 lists an Orbital solution with $P=243.04$ d and $e=0.399$. The astrometric mass function is $f_{\rm M,a}=2.55$ $M_{\odot}$ (2.06–3.15, orbit significance 19.9$\sigma$), with inclination $i=53.3^{\circ}\pm 3.6^{\circ}$. The star lies at $d=3.93$ kpc with $G=10.40$. The NSS table gives $M_{1}=10.94$ $M_{\odot}$ without an $M_{2}$ estimate. Classified as long period variable by the Gaia variability pipeline.

RV verification. Gaia-BHOI-107 is a luminous hot star ($(G_{\rm BP}-G_{\rm RP})_{0}=-0.08$, $M_{G,0}=-5.68$) with 20 valid single-lined RVS epochs plus 6 entries in rvs_epoch_parameters_double (all with rv_assumed_sb2=False). Direct inspection of the 20 single-lined epoch spectra confirms that both the Ca ii triplet and the isolated hydrogen Pa14 ($860.08$ nm) line move coherently across $\sim 120$ km s -1 peak-to-peak; fitting these 20 epochs yields $P=242.1\pm 0.4$ d, $e=0.507\pm 0.040$, and $K_{\rm RV}=80.3^{+8.7}_{-7.1}$ km s -1 (RMS $2.10$ km s -1; fixed-orbit $K_{\rm fix}=63.6$ km s -1). This is nearly twice the Gaia astrometric prediction $K_{\rm pred}=40.7^{+3.8}_{-3.6}$ km s -1 ($K_{\rm RV}/K_{\rm pred}=1.97$, $+4.9\sigma$), a strong excess characteristic of astrometric photocentric dilution by a luminous companion (shrinking $a_{0}$ relative to $a_{1}$ by a factor of $\sim 2$) or an underestimated astrometric semi-major axis. Importantly, however, the 6 rvs_epoch_parameters_double rows do not represent a genuine antiphased SB2: their two reported velocities are positively correlated ($r=+0.55$), violating linear momentum conservation ($\Delta v_{2}/\Delta v_{1}=-M_{1}/M_{2}<0$), with erratic splittings $\Delta v=\{-121,+11,-14,+127,+140,-110\}$ km s -1. At all four wide-splitting epochs, one velocity tracks the true $243$ d orbit while the other is a spurious Ca ii–Paschen CCF alias ($\pm 110$–$140$ km s -1) with no corresponding absorption line at isolated Pa14 (Fig. 4; Sect. VI.3). High-resolution optical spectroscopy is therefore needed to identify the putative luminous companion responsible for the $+4.9\sigma$ photocentric dilution.

Figure 4: Diagnostic comparison of Gaia DR4 RVS epoch spectra around the Ca ii $854.44$ nm + Pa15 $854.78$ nm blend (top) and the isolated hydrogen Pa14 $860.08$ nm line (bottom; no adjacent Ca ii line, vacuum wavelengths; vertical dotted lines mark rest wavelengths). Light grey curves show raw RVS fluxes and dark curves show lightly 3-point smoothed fluxes, vertically offset by orbital phase. Left: Gaia-BHOI-096 (A3 Ia supergiant) at three high-S/N epochs spanning its full RV excursion ($-48.8$ to $+36.7$ km s -1); Ca ii (red solid) and H Paschen (orange dashed) remain locked at fixed separation and move together, producing an apparent double-trough profile at $854$ nm while isolated Pa14 shows a single trough, confirming it is not an SB2. Right: Gaia-BHOI-107 at three epochs from rvs_epoch_parameters_double, demonstrating that the automated double-lined pipeline is tricked by the same Ca ii–Paschen coexistence: one velocity ($v_{\rm orb}$, green solid) tracks the true $243$ d orbit (matching both Ca ii and Pa15 at orange dashed), whereas the second velocity ($v_{\rm alias}$, red dotted, offset by $\pm 121$–$127$ km s -1) aligns with Pa15 at $\phi=0.73$ and shows no corresponding absorption trough at isolated Pa14 (bottom right), ruling out genuine antiphased SB2 splitting at these velocities.

### V.5 Exploratory RV fits on sparse or noisy RVS curves

Three additional Orbital targets have 10–19 valid Gaia RVS epochs, but large single-epoch uncertainties or sparse phase coverage prevent tight constraints on $K_{\rm RV}$. We include their exploratory MCMC fits in the lower block of Table 5.

#### V.5.1 Gaia-BHOI-074 (Gaia DR4 4104288482014341760)

Gaia solution. Gaia DR4 lists an Orbital solution with $P=546.63$ d and $e=0.442$. The astrometric mass function is $f_{\rm M,a}=2.41$ $M_{\odot}$ (2.18–2.68, orbit significance 55.4$\sigma$), with inclination $i=144.7^{\circ}\pm 3.1^{\circ}$. The star lies at $d=1.99$ kpc with $G=9.53$. No NSS component masses are published.

RV verification. Nineteen valid RVS epochs yield $K_{\rm RV}=27.8\pm 3.5$ km s -1 against $K_{\rm pred}=22.5\pm 2.0$ km s -1 ($K_{\rm RV}/K_{\rm pred}=1.23$, $+1.3\sigma$), but the residuals show structured deviations with RMS $9.07$ km s -1 and jitter $8.76$ km s -1. The RV curve broadly follows the 547 d orbit but requires ground-based spectroscopy to separate orbital motion from intrinsic scatter.

#### V.5.2 Gaia-BHOI-072 (Gaia DR4 4060423843624457728)

Gaia solution. Gaia DR4 lists an Orbital solution with $P=1466.40$ d and $e=0.106$. The astrometric mass function is $f_{\rm M,a}=2.12$ $M_{\odot}$ (1.50–3.10, orbit significance 22.0$\sigma$), with inclination $i=23.5^{\circ}\pm 7.4^{\circ}$. The star lies at $d=3.95$ kpc with $G=13.31$. The NSS table gives $M_{1}=5.77$ $M_{\odot}$ without an $M_{2}$ estimate.

RV verification. Only 10 valid RVS epochs are available, with an RMS of $15.1$ km s -1 and jitter $16.8$ km s -1 that exceeds the predicted amplitude ($K_{\rm pred}=9.7\pm 3.1$ km s -1 at $i=23.5^{\circ}$). The fitted $K_{\rm RV}=6.4^{+7.2}_{-4.6}$ km s -1 is formally within $-0.4\sigma$ of $K_{\rm pred}$ only because the uncertainty is huge; the orbit remains unverified by RVs.

#### V.5.3 Gaia-BHOI-111 (Gaia DR4 5876932703214903296)

Gaia solution. Gaia DR4 lists an Orbital solution with $P=1044.05$ d and $e=0.806$. The astrometric mass function is $f_{\rm M,a}=2.01$ $M_{\odot}$ (1.56–2.60, orbit significance 20.1$\sigma$), with inclination $i=21.3^{\circ}\pm 15.1^{\circ}$. The star lies at $d=2.70$ kpc with $G=11.78$. The NSS table gives $M_{1}=12.27$ $M_{\odot}$ without an $M_{2}$ estimate.

RV verification. Sixteen valid RVS epochs exist, but individual epoch uncertainties exceed $20$ km s -1 and the high eccentricity ($e=0.806$) plus low inclination ($i=21.3^{\circ}$) leave $K_{\rm RV}=25.7^{+29.2}_{-16.8}$ km s -1 (RMS $24.2$ km s -1) effectively unconstrained relative to $K_{\rm pred}=16.2^{+11.4}_{-10.2}$ km s -1.

### V.6 Candidates with published Gaia spectroscopic orbits (AstroSpectroSB1 and SB1)

Twelve confidence-level-2 targets already have Gaia spectroscopic solutions (ten AstroSpectroSB1 and two SB1). Here we verify their epoch RVS residuals, cross-check external archival RVs where available, and compare Gaia’s own deprojected spectroscopic and astrometric mass functions via $K_{s}/K_{a}=(f_{\rm M,s}/f_{\rm M,a})^{1/3}$.

#### V.6.1 Gaia-BHOI-027 (Gaia DR4 1375023957225438976)

Gaia solution. Gaia DR4 lists an AstroSpectroSB1 solution with $P=417.67$ d and $e=0.990$. The published RVS parameters are $K_{1}=260.23$ km s -1 and $\gamma=21.07$ km s -1. The astrometric mass function is $f_{\rm M,a}=6.02$ $M_{\odot}$ (3.24–10.12, orbit significance 5.4$\sigma$), with inclination $i=88.1^{\circ}\pm 0.7^{\circ}$. The star lies at $d=1.08$ kpc with $G=14.22$. The NSS mass table gives $M_{1}=0.95$ $M_{\odot}$ and $M_{2}=3.65$ $M_{\odot}$ (1.78–6.93).

RV verification. We compiled 49 measured Gaia RVS epochs (6 with valid flag), which match the published Gaia RV ephemeris with RMS $=20.71$ km s -1 (Appendix C, Fig. C). We also measured 7 external archival spectra (LAMOST/MRS, LAMOST/LRS), which show a median offset of $-25.4$ km s -1 (RMS $22.2$ km s -1) relative to the Gaia curve. Only 6 of 49 RVS epochs pass the validity flag, the published orbit has an extreme eccentricity ($e=0.990$, $K_{1}=260$ km s -1), and the astrometric and spectroscopic mass functions disagree ($f_{\rm M,a}=6.02$ vs. $f_{\rm M,s}=2.30\,M_{\odot}$, $K_{s}/K_{a}=0.73$). Our 7 LAMOST (6 MRS + 1 LRS) spectra cluster tightly near $+18$–$23$ km s -1 (LRS $0.2$ km s -1) with a $-25$ km s -1 offset from the Gaia model, indicating that the extreme-eccentricity solution is fragile and requires high-resolution monitoring around periastron.

#### V.6.2 Gaia-BHOI-037 (Gaia DR4 1825519537883374080)

Gaia solution. Gaia DR4 lists an AstroSpectroSB1 solution with $P=2546.57$ d and $e=0.287$. The published RVS parameters are $K_{1}=21.53$ km s -1 and $\gamma=26.07$ km s -1. The astrometric mass function is $f_{\rm M,a}=2.46$ $M_{\odot}$ (1.92–3.19, orbit significance 16.7$\sigma$), with inclination $i=115.7^{\circ}\pm 3.9^{\circ}$. The star lies at $d=4.44$ kpc with $G=11.20$. The NSS mass table gives $M_{1}=12.47$ $M_{\odot}$ and $M_{2}=12.57$ $M_{\odot}$ (9.56–16.42). Classified as long period variable by the Gaia variability pipeline.

RV verification. We compiled 19 measured Gaia RVS epochs (19 with valid flag), which match the published Gaia RV ephemeris with RMS $=0.41$ km s -1 (Appendix C, Fig. C). The Gaia deprojected spectroscopic and astrometric mass functions are mutually consistent ($f_{\rm M,s}=3.17$ vs. $f_{\rm M,a}=2.46\,M_{\odot}$, $K_{s}/K_{a}=1.09$), confirming internal orbital consistency. Note, however, that the star is an LPV with nearly equal NSS masses ($M_{1}\approx 12.5\,M_{\odot}$, $M_{2}\approx 12.6\,M_{\odot}$), so a luminous massive companion cannot be excluded without high-resolution spectroscopy.

#### V.6.3 Gaia-BHOI-041 (Gaia DR4 2008602689332951808)

Gaia solution. Gaia DR4 lists an AstroSpectroSB1 solution with $P=745.09$ d and $e=0.092$. The published RVS parameters are $K_{1}=29.54$ km s -1 and $\gamma=-61.35$ km s -1. The astrometric mass function is $f_{\rm M,a}=2.10$ $M_{\odot}$ (1.87–2.36, orbit significance 67.7$\sigma$), with inclination $i=57.7^{\circ}\pm 1.4^{\circ}$. The star lies at $d=3.16$ kpc with $G=11.60$. The NSS mass table gives $M_{1}=7.68$ $M_{\odot}$ and $M_{2}=10.10$ $M_{\odot}$ (9.28–10.96).

RV verification. We compiled 34 measured Gaia RVS epochs (34 with valid flag), which match the published Gaia RV ephemeris with RMS $=0.41$ km s -1 (Appendix C, Fig. C). The Gaia deprojected spectroscopic and astrometric mass functions are mutually consistent ($f_{\rm M,s}=3.26$ vs. $f_{\rm M,a}=2.10\,M_{\odot}$, $K_{s}/K_{a}=1.16$), confirming internal orbital consistency.

#### V.6.4 Gaia-BHOI-044 (Gaia DR4 2027584142692981504)

Gaia solution. Gaia DR4 lists an AstroSpectroSB1 solution with $P=550.04$ d and $e=0.044$. The published RVS parameters are $K_{1}=30.14$ km s -1 and $\gamma=-7.83$ km s -1. The astrometric mass function is $f_{\rm M,a}=2.75$ $M_{\odot}$ (2.31–3.29, orbit significance 49.0$\sigma$), with inclination $i=47.0^{\circ}\pm 2.4^{\circ}$. The star lies at $d=3.43$ kpc with $G=13.36$. The NSS mass table gives $M_{1}=7.90$ $M_{\odot}$ and $M_{2}=11.41$ $M_{\odot}$ (9.56–13.59).

RV verification. We compiled 57 measured Gaia RVS epochs (57 with valid flag), which match the published Gaia RV ephemeris with RMS $=2.27$ km s -1 (Appendix C, Fig. C). The Gaia deprojected spectroscopic and astrometric mass functions are mutually consistent ($f_{\rm M,s}=3.98$ vs. $f_{\rm M,a}=2.75\,M_{\odot}$, $K_{s}/K_{a}=1.13$), confirming internal orbital consistency.

#### V.6.5 Gaia-BHOI-046 (Gaia DR4 2069473267946643200)

Gaia solution. Gaia DR4 lists an AstroSpectroSB1 solution with $P=2400.39$ d and $e=0.142$. The published RVS parameters are $K_{1}=21.05$ km s -1 and $\gamma=-27.96$ km s -1. The astrometric mass function is $f_{\rm M,a}=2.28$ $M_{\odot}$ (1.64–3.17, orbit significance 8.8$\sigma$), with inclination $i=97.9^{\circ}\pm 2.8^{\circ}$. The star lies at $d=2.38$ kpc with $G=14.78$. No NSS component masses are published.

RV verification. We compiled 50 measured Gaia RVS epochs (50 with valid flag), which match the published Gaia RV ephemeris with RMS $=3.91$ km s -1 (Appendix C, Fig. C). The Gaia deprojected spectroscopic and astrometric mass functions are mutually consistent ($f_{\rm M,s}=2.31$ vs. $f_{\rm M,a}=2.28\,M_{\odot}$, $K_{s}/K_{a}=1.00$), confirming internal orbital consistency.

#### V.6.6 Gaia-BHOI-057 (Gaia DR4 2164495910384216064)

Gaia solution. Gaia DR4 lists an AstroSpectroSB1 solution with $P=1352.67$ d and $e=0.418$. The published RVS parameters are $K_{1}=29.83$ km s -1 and $\gamma=-59.97$ km s -1. The astrometric mass function is $f_{\rm M,a}=3.34$ $M_{\odot}$ (2.80–4.04, orbit significance 57.3$\sigma$), with inclination $i=121.6^{\circ}\pm 1.3^{\circ}$. The star lies at $d=5.75$ kpc with $G=12.65$. The NSS mass table gives $M_{1}=7.56$ $M_{\odot}$ and $M_{2}=12.00$ $M_{\odot}$ (10.57–13.60). Classified as long period variable by the Gaia variability pipeline.

RV verification. We compiled 26 measured Gaia RVS epochs (26 with valid flag), which match the published Gaia RV ephemeris with RMS $=2.03$ km s -1 (Appendix C, Fig. C). The Gaia deprojected spectroscopic and astrometric mass functions are mutually consistent ($f_{\rm M,s}=4.52$ vs. $f_{\rm M,a}=3.34\,M_{\odot}$, $K_{s}/K_{a}=1.11$), confirming internal orbital consistency. As an LPV with $M_{1}=7.6\,M_{\odot}$ and $M_{2}=12.0\,M_{\odot}$, spectroscopic checks for a luminous companion remain necessary.

#### V.6.7 Gaia-BHOI-065 (Gaia DR4 2922533968571295488)

Gaia solution. Gaia DR4 lists a SB1 solution with $P=42.53$ d and $e=0.007$. The published RVS parameters are $K_{1}=84.42$ km s -1 and $\gamma=37.03$ km s -1. No astrometric mass function is published (solution significance 184.4$\sigma$). The star lies at $d=1.52$ kpc with $G=10.77$. The NSS table gives $M_{1}=2.42$ $M_{\odot}$ without an $M_{2}$ estimate.

RV verification. We compiled 80 measured Gaia RVS epochs (80 with valid flag), which match the published Gaia RV ephemeris with RMS $=3.41$ km s -1 (Appendix C, Fig. C). We also measured 1 external archival spectrum (RAVE), which shows an offset of $-12.9$ km s -1 (RMS $12.9$ km s -1) relative to the Gaia curve. Because this is a spectroscopic-only SB1 solution with no astrometric inclination ($f_{\rm M,s}=2.65\,M_{\odot}$), the RVS time series confirms the spectroscopic period and amplitude, but external spectroscopy and/or astrometry is required to rule out a luminous massive companion.

#### V.6.8 Gaia-BHOI-075 (Gaia DR4 4156798541685865984)

Gaia solution. Gaia DR4 lists an AstroSpectroSB1 solution with $P=873.53$ d and $e=0.006$. The published RVS parameters are $K_{1}=43.61$ km s -1 and $\gamma=37.95$ km s -1. The astrometric mass function is $f_{\rm M,a}=2.07$ $M_{\odot}$ (1.68–2.57, orbit significance 32.7$\sigma$), with inclination $i=83.3^{\circ}\pm 1.2^{\circ}$. The star lies at $d=2.65$ kpc with $G=13.53$. The NSS mass table gives $M_{1}=9.86$ $M_{\odot}$ and $M_{2}=18.21$ $M_{\odot}$ (15.98–20.34). Classified as long period variable by the Gaia variability pipeline.

RV verification. We compiled 27 measured Gaia RVS epochs (27 with valid flag), which match the published Gaia RV ephemeris with RMS $=1.88$ km s -1 (Appendix C, Fig. C). Crucially, Gaia’s spectroscopic mass function ($f_{\rm M,s}=7.66\,M_{\odot}$) greatly exceeds its astrometric mass function ($f_{\rm M,a}=2.07\,M_{\odot}$), giving $K_{s}/K_{a}=1.55$, while the NSS solution simultaneously reports a high flux ratio $F_{2}/F_{1}=0.31$. Together these mirror BHOI-107 and strongly indicate photocentric dilution by a luminous companion rather than a dark BH.

#### V.6.9 Gaia-BHOI-094 (Gaia DR4 5308892530675338752)

Gaia solution. Gaia DR4 lists an AstroSpectroSB1 solution with $P=186.23$ d and $e=0.003$. The published RVS parameters are $K_{1}=58.20$ km s -1 and $\gamma=28.26$ km s -1. The astrometric mass function is $f_{\rm M,a}=3.05$ $M_{\odot}$ (2.58–3.60, orbit significance 25.3$\sigma$), with inclination $i=79.5^{\circ}\pm 2.8^{\circ}$. The star lies at $d=3.79$ kpc with $G=11.72$. The NSS mass table gives $M_{1}=5.59$ $M_{\odot}$ and $M_{2}=9.84$ $M_{\odot}$ (9.23–10.60).

RV verification. We compiled 22 measured Gaia RVS epochs (22 with valid flag), which match the published Gaia RV ephemeris with RMS $=1.30$ km s -1 (Appendix C, Fig. C). The Gaia deprojected spectroscopic and astrometric mass functions are mutually consistent ($f_{\rm M,s}=4.00$ vs. $f_{\rm M,a}=3.05\,M_{\odot}$, $K_{s}/K_{a}=1.10$), confirming internal orbital consistency.

#### V.6.10 Gaia-BHOI-108 (Gaia DR4 5864966688135985920)

Gaia solution. Gaia DR4 lists a SB1 solution with $P=27.03$ d and $e=0.075$. The published RVS parameters are $K_{1}=102.31$ km s -1 and $\gamma=-8.61$ km s -1. No astrometric mass function is published (solution significance 52.3$\sigma$). The star lies at $d=1.94$ kpc with $G=10.05$. The NSS table gives $M_{1}=2.91$ $M_{\odot}$ without an $M_{2}$ estimate.

RV verification. We compiled 23 measured Gaia RVS epochs (23 with valid flag), which match the published Gaia RV ephemeris with RMS $=3.82$ km s -1 (Appendix C, Fig. C). Because this is a spectroscopic-only SB1 solution with no astrometric inclination ($f_{\rm M,s}=2.97\,M_{\odot}$), the RVS time series confirms the spectroscopic period and amplitude, but external spectroscopy and/or astrometry is required to rule out a luminous massive companion.

#### V.6.11 Gaia-BHOI-123 (Gaia DR4 6907829587034411520)

Gaia solution. Gaia DR4 lists an AstroSpectroSB1 solution with $P=125.11$ d and $e=0.712$. The published RVS parameters are $K_{1}=25.52$ km s -1 and $\gamma=-32.97$ km s -1. The astrometric mass function is $f_{\rm M,a}=2.56$ $M_{\odot}$ (2.05–3.16, orbit significance 15.8$\sigma$), with inclination $i=88.0^{\circ}\pm 0.9^{\circ}$. The star lies at $d=0.51$ kpc with $G=11.06$. The NSS mass table gives $M_{1}=1.45$ $M_{\odot}$ and $M_{2}=4.46$ $M_{\odot}$ (3.85–5.14).

RV verification. We compiled 14 measured Gaia RVS epochs (14 with valid flag), which match the published Gaia RV ephemeris with RMS $=4.94$ km s -1 (Appendix C, Fig. C). We also measured 1 external archival spectrum (RAVE), which shows an offset of $+48.0$ km s -1 (RMS $48.0$ km s -1) relative to the Gaia curve. However, Gaia’s own spectroscopic and astrometric mass functions are in severe conflict ($f_{\rm M,s}=0.07\,M_{\odot}$ vs. $f_{\rm M,a}=2.56\,M_{\odot}$, $K_{s}/K_{a}=0.31$), and the single 2009 RAVE spectrum ($+0.7\pm 1.5$ km s -1) lies far above the RVS range ($-52$ to $-23$ km s -1). High-resolution multi-epoch spectroscopy is essential to resolve this discrepancy.

#### V.6.12 Gaia-BHOI-126 (Gaia DR4 4050270953275933440)

Gaia solution. Gaia DR4 lists an AstroSpectroSB1 solution with $P=183.71$ d and $e=0.390$. The published RVS parameters are $K_{1}=57.34$ km s -1 and $\gamma=-3.82$ km s -1. The astrometric mass function is $f_{\rm M,a}=2.50$ $M_{\odot}$ (1.39–4.11, orbit significance 5.7$\sigma$), with inclination $i=75.1^{\circ}\pm 3.7^{\circ}$. The star lies at $d=2.55$ kpc with $G=12.63$. The NSS mass table gives $M_{1}=3.07$ $M_{\odot}$ and $M_{2}=6.64$ $M_{\odot}$ (4.82–8.78).

RV verification. We compiled 29 measured Gaia RVS epochs (28 with valid flag), which match the published Gaia RV ephemeris with RMS $=1.39$ km s -1 (Appendix C, Fig. C). The Gaia deprojected spectroscopic and astrometric mass functions are mutually consistent ($f_{\rm M,s}=3.10$ vs. $f_{\rm M,a}=2.50\,M_{\odot}$, $K_{s}/K_{a}=1.07$), confirming internal orbital consistency.

### V.7 Purely astrometric candidates with external or flagged RVS data

Four Orbital candidates lack well-behaved valid RVS curves but possess archival external spectra and/or formally flagged RVS epoch velocities.

#### V.7.1 Gaia-BHOI-104 (Gaia DR4 5523827331394385536)

Gaia solution. Gaia DR4 lists an Orbital solution with $P=1888.57$ d and $e=0.751$. The astrometric mass function is $f_{\rm M,a}=4.10$ $M_{\odot}$ (3.77–4.46, orbit significance 57.4$\sigma$), with inclination $i=115.1^{\circ}\pm 0.7^{\circ}$. The star lies at $d=2.35$ kpc with $G=7.35$. No NSS component masses are published.

RV verification. This luminous B-type supergiant ($G=7.35$, HD 75860, $T_{\rm eff}\approx 14\,400$ K) has 58 Gaia RVS epochs that are all formally flagged invalid because of the cool-star RVS template, plus 4 VLT/UVES spectra from 2017 April ($20.4$–$21.1$ km s -1 over 0.1 d) and 6 archival CRIRES NIR spectra (Appendix A). Remarkably, when tested against the Gaia astrometric orbit ($P=1888.6$ d, $e=0.751$, $i=115.1^{\circ}$, $K_{\rm pred}=37.8$ km s -1) on the $\omega+180^{\circ}$ branch, the 58 flagged RVS epochs drop from a raw dispersion of $20.1$ km s -1 to RMS $6.59$ km s -1 and recover $K_{\rm fix}=39.5\pm 0.6$ km s -1 ($K_{\rm fix}/K_{\rm pred}=1.05$; Fig. 2, bottom-right). Moreover, the 2017 UVES velocity ($21.0$ km s -1) agrees with the RVS orbital curve at that epoch ($23.5$ km s -1) within $2.5$ km s -1. Although formally unvalidated by the Gaia RVS flag, this provides compelling evidence that the Gaia orbit is real.

#### V.7.2 Gaia-BHOI-039 (Gaia DR4 2008025716301531392)

Gaia solution. Gaia DR4 lists an Orbital solution with $P=2324.44$ d and $e=0.472$. The astrometric mass function is $f_{\rm M,a}=2.42$ $M_{\odot}$ (2.22–2.65, orbit significance 17.7$\sigma$), with inclination $i=53.3^{\circ}\pm 1.2^{\circ}$. The star lies at $d=2.59$ kpc with $G=12.32$. The NSS mass table gives $M_{1}=6.04$ $M_{\odot}$ and $M_{2}=7.69$ $M_{\odot}$ (7.37–8.01).

RV verification. Although 18 of 24 RVS epochs carry valid flags, the velocities jump wildly between $-697$ and $+634$ km s -1 (dispersion $294$ km s -1) at low S/N (2–6). Three SDSS-V/BOSS spectra span 28 d in late 2023 with one quality-A velocity ($-45.1\pm 9.9$ km s -1) and two quality-C points ($-61.7$ and $+282$ km s -1). Neither dataset constrains the $P=2324$ d orbit ($K_{\rm pred}=19.6$ km s -1).

#### V.7.3 Gaia-BHOI-059 (Gaia DR4 2232326539342829056)

Gaia solution. Gaia DR4 lists an Orbital solution with $P=141.57$ d and $e=0.359$. The astrometric mass function is $f_{\rm M,a}=3.62$ $M_{\odot}$ (3.31–3.96, orbit significance 43.9$\sigma$), with inclination $i=27.0^{\circ}\pm 3.3^{\circ}$. The star lies at $d=1.86$ kpc with $G=11.57$. The NSS mass table gives $M_{1}=3.92$ $M_{\odot}$ and $M_{2}=8.09$ $M_{\odot}$ (7.60–8.57).

RV verification. All 39 measured RVS epochs are flagged invalid and show large scatter (dispersion $91$ km s -1, no coherent reduction when fitted to the $141.6$ d orbit, RMS $89$ km s -1). A single SDSS-V/BOSS spectrum (2024 December) gives $-27.2\pm 6.6$ km s -1, which cannot yet verify $K_{\rm pred}=30.5$ km s -1.

#### V.7.4 Gaia-BHOI-097 (Gaia DR4 5336782399021286784)

Gaia solution. Gaia DR4 lists an Orbital solution with $P=69.97$ d and $e=0.220$. The astrometric mass function is $f_{\rm M,a}=2.15$ $M_{\odot}$ (1.79–2.56, orbit significance 17.2$\sigma$), with inclination $i=99.7^{\circ}\pm 2.2^{\circ}$. The star lies at $d=1.46$ kpc with $G=8.79$. The NSS mass table gives $M_{1}=4.13$ $M_{\odot}$ and $M_{2}=6.06$ $M_{\odot}$ (5.53–6.68).

RV verification. The 10 RVS epochs (HD 98410, $P=70.0$ d, $K_{\rm pred}=67.4$ km s -1) are all flagged invalid; after rejecting one $-488$ km s -1 outlier, the remaining 9 points show a tentative correlation with the Gaia orbit ($K_{\rm fix}=72.6\pm 3.4$ km s -1, $K_{\rm fix}/K_{\rm pred}=1.08$, RMS $17.0$ km s -1). One 2013 FEROS spectrum yields $+131.6\pm 6.2$ km s -1. Multi-epoch high-resolution RVs are needed.

### V.8 Candidates without validated RV curves

Three Orbital targets have no validated RVS velocities and no archival optical spectra in our compilation.

#### V.8.1 Gaia-BHOI-045 (Gaia DR4 2068093312135791744)

Gaia solution. Gaia DR4 lists an Orbital solution with $P=232.05$ d and $e=0.173$. The astrometric mass function is $f_{\rm M,a}=2.16$ $M_{\odot}$ (1.91–2.43, orbit significance 30.4$\sigma$), with inclination $i=134.8^{\circ}\pm 3.0^{\circ}$. The star lies at $d=2.08$ kpc with $G=12.47$. The NSS mass table gives $M_{1}=6.45$ $M_{\odot}$ and $M_{2}=7.41$ $M_{\odot}$ (6.99–7.86). Classified as long period variable by the Gaia variability pipeline.

RV verification. All 40 measured RVS epochs are flagged invalid (LPV). Interestingly, a diagnostic fixed-orbit check against the Gaia $232.0$ d orbit ($K_{\rm pred}=32.3$ km s -1) reduces the dispersion of the 40 flagged epochs from $39.8$ to $10.1$ km s -1 with $K_{\rm fix}=54.3\pm 1.2$ km s -1 ($|K|/K_{\rm pred}=1.68$, on the $\omega+180^{\circ}$ branch). Because the RVS epochs are unvalidated and the star is an LPV, we classify it as unverified pending ground-based spectroscopy.

#### V.8.2 Gaia-BHOI-099 (Gaia DR4 5476577876477650944)

Gaia solution. Gaia DR4 lists an Orbital solution with $P=101.18$ d and $e=0.282$. The astrometric mass function is $f_{\rm M,a}=2.36$ $M_{\odot}$ (1.65–3.25, orbit significance 9.6$\sigma$), with inclination $i=145.3^{\circ}\pm 10.9^{\circ}$. The star lies at $d=0.21$ kpc with $G=19.08$. The NSS mass table gives $M_{1}=0.17$ $M_{\odot}$ and $M_{2}=2.67$ $M_{\odot}$ (1.97–3.57).

RV verification. At $G=19.08$, Gaia-BHOI-099 lies far below the Gaia RVS faint limit and has zero RVS epochs and no archival spectra. With $M_{1}=0.17\,M_{\odot}$ and $M_{2}=2.67\,M_{\odot}$ in a $101.2$ d orbit ($K_{\rm pred}=36.1$ km s -1), it is an intriguing neutron-star/low-mass-BH boundary candidate requiring 8-m-class spectroscopic follow-up.

#### V.8.3 Gaia-BHOI-110 (Gaia DR4 5865969992511202048)

Gaia solution. Gaia DR4 lists an Orbital solution with $P=517.63$ d and $e=0.312$. The astrometric mass function is $f_{\rm M,a}=2.20$ $M_{\odot}$ (1.82–2.66, orbit significance 31.6$\sigma$), with inclination $i=156.4^{\circ}\pm 5.0^{\circ}$. The star lies at $d=3.92$ kpc with $G=11.70$. The NSS table gives $M_{1}=8.75$ $M_{\odot}$ without an $M_{2}$ estimate.

RV verification. Only 5 of 33 RVS transit rows have finite velocities, none of which passes the validity flag, and no archival external spectra were found. The $517.6$ d orbit ($K_{\rm pred}=14.5$ km s -1) remains unverified.

### V.9 Hot subdwarf companions: Gaia BH6 and Gaia BH10

Among the 26 solid BH candidates in Gaia DR4, Gaia Collaboration et al. [35] identified two systems whose luminous primaries occupy the hot-subdwarf locus in the Gaia CMD: Gaia BH6 (Gaia-BHOI-006, Gaia DR4 482419939396318208, $G=14.81$, $P=2951$ d, $M_{2}=9.80\,M_{\odot}$) and Gaia BH10 (Gaia-BHOI-010, Gaia DR4 2047645660063606144, $G=16.44$, $P=1820$ d, $M_{2}=8.88\,M_{\odot}$, coincident with the Swift X-ray source 2SXPS J195054.5+354149; 29). Because hot subdwarfs fall outside the standard Gaia NSS isochrone grids, Gaia Collaboration et al. [35] adopted a canonical $M_{1}=0.45\pm 0.10\,M_{\odot}$ for both stars.

#### V.9.1 Gaia BH6: Reclassification as an sdO Star and Revised Masses

Only one low-resolution LAMOST DR12 spectrum ($R\simeq 1800$) is available for Gaia BH6. It displays relatively weak Balmer absorption together with pronounced He II absorption—including $\lambda 4686$ and $\lambda 5411$—and no detectable He I lines. On the basis of these diagnostic features, we reclassify the luminous component of Gaia BH6 from sdB to an sdO star. Fitting the blue region ($3700$–$5500$ Å) with XTGRID [65], using non-LTE TLUSTY/ SYNSPEC models [48, 56, 49, Sect. IV.5], yields $T_{\rm eff}=50{,}620$ K, $\log(g/\mathrm{cm\,s^{-2}})=5.759$, and $\log[n(\mathrm{He})/n(\mathrm{H})]=-1.478$ (Figure 5).

Figure 5: Blue portion of the normalized LAMOST LRS spectrum of Gaia BH6 (black solid line) and the best-fitting non-LTE XTGRID model (red solid line), spanning $3700$–$4300$, $4300$–$4900$, and $4900$–$5500$ Å from top to bottom. Black dashed curves show the residuals (offset vertically for clarity) around the red dashed zero lines. Strong He II $\lambda 4686$ and $\lambda 5411$ absorption with absent He I confirms an sdO classification.

For the broadband SED fit combining Gaia DR4 [32, 34], APASS [46], 2MASS [78], and WISE [84] photometry, we subtract the source-specific Gaia parallax zero-point offset of $-0.05748$ mas (tentative_parallax_bias in bh_two_body_orbit; 35) to obtain $\varpi_{\rm corr}=1.25\pm 0.02$ mas, defining a Gaussian distance prior. Sampling the reddened TMAP model grid accessed via VOSA [83, 72, 5, 30, 10, 4] yields $D=799.3^{+12.4}_{-12.6}$ pc, $R=0.105\pm 0.002\,R_{\odot}$, and $A_{V}=0.676^{+0.036}_{-0.038}$ mag (Figures 6 and 7). Importantly, the single-star TMAP sdO spectrum reproduces the entire optical-to-mid-infrared SED within $\pm 2\sigma$ with no infrared excess, effectively excluding a luminous cool companion (such as a giant or cool main-sequence star) in the system.

Figure 6: Posterior distributions of the broadband SED fitting parameters ($R$, $D$, and $A_{V}$) for Gaia BH6. Diagonal panels show 1D marginalized posteriors with medians and $1\sigma$ intervals (dashed lines); off-diagonal panels show joint contours with red crosses at the marginal medians.

Figure 7: Broadband SED fit of Gaia BH6. Red circles show observed Gaia DR4, APASS, 2MASS, and WISE fluxes (horizontal bars indicate effective filter widths), the orange curve shows the best-fitting reddened TMAP spectrum, and open squares show synthetic photometry. The lower panel shows the residuals in units of photometric uncertainty ($\sigma$), revealing no infrared excess.

Combining the spectroscopic surface gravity ($\log g=5.759$) with the SED radius ($R=0.105\pm 0.002\,R_{\odot}$) via $M_{\star}=gR^{2}/G$ yields a revised hot-subdwarf mass of $M_{\star}=0.23\pm 0.01\,M_{\odot}$ (propagating the formal radius uncertainty at fixed $\log g$; systematic $\log g$ uncertainty from a single $R\simeq 1800$ spectrum would modestly enlarge the error on $M_{\star}$). Because Gaia BH6 already has a large astrometric mass function ($f_{\rm M,a}=8.96\,M_{\odot}$, which requires a massive unseen companion even in the negligible-primary-mass limit), replacing Gaia’s assumed $0.45\pm 0.10\,M_{\odot}$ with $M_{\star}=0.23\pm 0.01\,M_{\odot}$ shifts the inferred black-hole mass only modestly from $9.80\,M_{\odot}$ to $M_{\rm BH}=9.39^{+1.65}_{-1.53}\,M_{\odot}$ (Table 6). The principal constraints provided by our LAMOST+SED analysis are thus the sdO reclassification, the substantially lower primary mass, and the absence of any infrared excess from a cool luminous companion.

#### V.9.2 Gaia BH10

No archival optical spectrum is currently available for Gaia BH10 ($G=16.44$ mag, $\mathrm{RA}=19^{\rm h}51^{\rm m}$, $\mathrm{Dec}=+35.7^{\circ}$), and all 19 of its Gaia RVS epochs lack valid velocity measurements. Its baseline Gaia DR4 parameters are listed alongside Gaia BH6 in Table 6 for comparison; spectroscopic classification and atmospheric modelling of Gaia BH10 will require dedicated ground-based follow-up once the target becomes observable in the night sky.

Table 6: Hot subdwarf black-hole systems in Gaia DR4: catalogue values for both systems and spectroscopic/SED parameters for Gaia BH6.

| Name (ID) | Gaia DR4 source_id | Class | $P$ | $M_{1,\rm Gaia}$ | $M_{2,\rm Gaia}$ | $T_{\rm eff}$ | $\log g$ | $\log(n_{\rm He}/n_{\rm H})$ | $R$ | $A_{V}$ | $M_{1,\rm spec}$ | $M_{2,\rm rev}$ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| | | | (d) | ($M_{\odot}$) | ($M_{\odot}$) | (K) | (cgs) | (dex) | ($R_{\odot}$) | (mag) | ($M_{\odot}$) | ($M_{\odot}$) |
| Gaia BH6 (BHOI-006) | 482419939396318208 | sdO | 2950.7 | $0.45\pm 0.10$ | $9.80^{+1.67}_{-1.57}$ | $50\,620$ | 5.759 | $-1.478$ | $0.105\pm 0.002$ | $0.676^{+0.036}_{-0.038}$ | $0.23\pm 0.01$ | $9.39^{+1.65}_{-1.53}$ |
| Gaia BH10 (BHOI-010) | 2047645660063606144 | sdB | 1820.1 | $0.45\pm 0.10$ | $8.88^{+1.97}_{-1.50}$ | $\cdots$ | $\cdots$ | $\cdots$ | $\cdots$ | $\cdots$ | $\cdots$ | $\cdots$ |

Note. — Catalogue parameters are from Gaia Collaboration et al. [35], who classified both primaries as sdB stars from their Gaia CMD positions and adopted $M_{1}=0.45\pm 0.10\,M_{\odot}$. For Gaia BH6, our LAMOST LRS XTGRID (TLUSTY/ SYNSPEC) fit reclassifies the primary as an sdO star, and our TMAP broadband SED fit (at zero-point-corrected $\varpi_{\rm corr}=1.25\pm 0.02$ mas, $D=799.3^{+12.4}_{-12.6}$ pc) yields $R=0.105\pm 0.002\,R_{\odot}$, $M_{1,\rm spec}=gR^{2}/G=0.23\pm 0.01\,M_{\odot}$ (formal radius uncertainty at fixed $\log g$), and a revised BH mass $M_{2,\rm rev}=9.39^{+1.65}_{-1.53}\,M_{\odot}$ (Sect. V.9). No archival optical spectrum is currently available for Gaia BH10 ($G=16.44$ mag), whose spectroscopic and SED columns therefore await dedicated ground-based follow-up.

## VI Discussion

### VI.1 Orbital confirmation versus black-hole confirmation

Our RV analysis independently confirms the Gaia DR4 orbital solutions for four of the 7 newly fitted Orbital targets (BHOI-042, 043, 098, and 109), supports a fifth via hot-star-flagged RVS plus UVES data (BHOI-104), and verifies internal RV–astrometry consistency for seven of the ten confidence-level-2 AstroSpectroSB1 targets (BHOI-037, 041, 044, 046, 057, 094, and 126).

We stress, however, that confirming the binary orbit is a necessary but not sufficient condition for confirming a dormant black hole. Most of the confidence-level-2 systems host luminous massive stars ($M_{1}\sim 4$–$33\,M_{\odot}$; supergiants, LPVs, or evolved stripped stars such as the HdB binary BHOI-098 / LSS 1922). In such systems, a massive main-sequence B/A/O companion can remain much fainter than an evolved supergiant primary in the optical $G$ band while still having $M_{2}\sim 6$–$15\,M_{\odot}$ [24, 35, e.g.], and around bloated stripped stars (such as BHOI-098 / LSS 1922) a rapidly rotating accreting Be companion can similarly mimic a dark massive companion [26, e.g.]. For example, Gaia-BHOI-037 has $M_{1}\approx 12.5\,M_{\odot}$ and $M_{2}\approx 12.6\,M_{\odot}$, and Gaia-BHOI-096 has $M_{1}\approx 33\,M_{\odot}$. Confirming that these unseen companions are genuinely compact objects—rather than faint luminous stars or hierarchical inner binaries—will require high-resolution optical/UV spectroscopy to search for secondary absorption/emission lines and broad-band SED constraints on third light.

### VI.2 Two physical regimes of $K_{\rm RV}/K_{\rm pred}$ tension

A key physical insight emerging from our corrected inclination projection (Eq. 6 and Fig. 3) is that the amplitude discrepancies among Gaia DR4 candidates split cleanly into two opposite regimes with distinct physical origins:

1. 1.

Astrometric photocentric dilution ($K_{\rm RV}>K_{\rm pred}$). When an unresolved binary contains a luminous secondary with flux ratio $l=F_{2}/F_{1}>0$ and mass ratio $q=M_{2}/M_{1}$, the photocenter orbit $a_{0}$ is shrunk relative to the primary’s true orbit $a_{1}$ by

$\frac{a_{0}}{a_{1}}=\frac{|1-l/q|}{1+l}<1\quad(\text{for }l<q),$

(7)

causing the astrometrically predicted RV amplitude $K_{\rm pred}\propto a_{0}$ to underestimate the true primary amplitude $K_{1}$ by $K_{\rm RV}/K_{\rm pred}=a_{1}/a_{0}>1$. Gaia-BHOI-107 ($K_{\rm RV}/K_{\rm pred}=1.97$, $+4.9\sigma$, from 20 single-lined RVS epochs verified on both Ca ii and Pa14) and Gaia-BHOI-075 ($K_{s}/K_{a}=1.55$, NSS $F_{2}/F_{1}=0.31$) provide textbook demonstrations of Eq. (7): for $l\approx 0.3$–$0.5$ and $q\approx 1$–$2$, $a_{1}/a_{0}$ naturally reaches $1.5$–$2.0$. Gaia-BHOI-096 ($K_{\rm RV}/K_{\rm pred}=1.16$, $+2.9\sigma$) also sits in this regime: a modest $l\approx 0.08$–$0.12$ companion around this $M_{1}\approx 33\,M_{\odot}$ A3 Ia supergiant (or a $\sim 15\%$ parallax systematic at $G=6.16$) readily accounts for the $16\%$ excess.
2. 2.

RV-amplitude deficits ($K_{\rm RV}<K_{\rm pred}$). Conversely, Gaia-BHOI-085 ($K_{\rm RV}/K_{\rm pred}=0.62$, $-2.8\sigma$, jitter $6.7$ km s -1), Gaia-BHOI-123 ($K_{s}/K_{a}=0.31$), and Gaia-BHOI-027 ($e=0.990$, $K_{s}/K_{a}=0.73$) display measured RV amplitudes significantly below the astrometric expectation. Photocentric dilution cannot produce $K_{\rm RV}<K_{\rm pred}$ unless the secondary dominates the RVS lines while staying optically blended, pulling the single-lined CCF toward $\gamma$ (line-blending RV dilution). Alternatively, an underestimated parallax $\varpi_{\rm corr}$ inflates $f_{\rm M,a}\propto\varpi_{\rm corr}^{-3}$ and hence $K_{\rm pred}\propto\varpi_{\rm corr}^{-1}$, or the astrometric orbit itself may be corrupted by scan-angle systematics or partially resolved multiplicity [47, 6]. Disentangling these explanations requires high-resolution line-profile monitoring and epoch-astrometry re-fitting.

### VI.3 RVS spectral diagnostics: Ca ii–Paschen blending and spurious SB2 aliases

Our systematic inspection of 237 RVS epoch spectra for the six primary RVS-fitted targets highlights an important observational pitfall in the 846–870 nm RVS window, illustrated directly in Figure 4. In hot A/B and F-type supergiants (such as BHOI-096 and BHOI-107), the Ca ii triplet lines (850.036, 854.444, 866.453 nm vacuum) lie within $0.29$–$0.45$ nm ($\approx 101$–$159$ km s -1, or $\sim 4$ RVS resolution elements at $R\approx 11\,500$) of the hydrogen Paschen lines Pa16, Pa15, and Pa13 (850.487, 854.778, 866.745 nm vacuum). Their coexistence produces asymmetric or double-troughed absorption profiles that superficially mimic a double-lined binary, yet the two troughs maintain a constant wavelength separation and shift together in phase while the isolated Pa14 line (860.081 nm, with no adjacent Ca ii transition) remains single (Figure 4, left).

Crucially, this same Ca ii–Paschen coexistence can also trigger false double-lined solutions in Gaia DR4’s automated rvs_epoch_parameters_double pipeline. In a genuine two-body SB2, conservation of linear momentum requires the velocity excursions of the two components about the systemic velocity $\gamma$ to be strictly antiphased with a constant negative ratio $\Delta v_{2}/\Delta v_{1}=-M_{1}/M_{2}<0$. By contrast, the six rvs_epoch_parameters_double entries for Gaia-BHOI-107 (all carrying rv_assumed_sb2=False) exhibit a positive velocity correlation ($r=+0.55$) and erratic separations $\Delta v=v_{1}-v_{2}=\{-121,+11,-14,+127,+140,-110\}$ km s -1. At all four wide-splitting epochs, one component accurately tracks the true $243$ d orbital velocity (matching the 20 single-lined epochs), while the other is offset by precisely $\pm 110$–$140$ km s -1 —the Ca ii–Paschen spacing—where template Paschen lines alias onto stellar Ca ii lines (or vice versa) and no secondary absorption feature exists at isolated Pa14 (Figure 4, right). In fact, across all five catalogue sources with rows in rvs_epoch_parameters_double (BHOI-066, 068, 107, 114, and 116), every target displays positive $v_{1}$–$v_{2}$ correlation ($r=+0.30$ to $+0.95$) and near-constant $\pm 110$–$230$ km s -1 CCF-sidelobe offsets rather than momentum-conserving antiphased motion. Entries in rvs_epoch_parameters_double therefore must not be treated as confirmed SB2 detections without verifying momentum conservation and inspecting the epoch spectra around isolated transitions such as Pa14. Conversely, our check of BHOI-104 shows that rv_validity_flag=False on hot stars should not be treated as an automatic rejection: its 58 flagged RVS epochs cleanly trace the $1889$ d orbit and agree with VLT/UVES to $2.5$ km s -1.

### VI.4 Evolutionary implications for the hot-subdwarf BH binaries Gaia BH6 and Gaia BH10

Our spectroscopic reclassification of Gaia BH6 as a low-mass sdO star ($M_{\star}=0.23\pm 0.01\,M_{\odot}$) orbiting a $9.39^{+1.65}_{-1.53}\,M_{\odot}$ BH with $P=2951$ d and $e=0.49$—together with the second hot-subdwarf system Gaia BH10 ($P=1820$ d, $e=0.15$, $M_{\rm BH}=8.88\,M_{\odot}$)—poses an acute evolutionary puzzle. Low-mass hot subdwarfs are generally produced through binary interaction (common-envelope ejection, stable Roche-lobe overflow in relatively short-period binaries, or double helium white-dwarf mergers; 42, 45). In contrast, the wide, eccentric outer orbits of Gaia BH6 and Gaia BH10 argue strongly against envelope stripping via direct interaction with the black hole:

- •

For a $1\,M_{\odot}$ progenitor, the outer semi-major axis and periastron distance are $a\approx 8.8$ AU, $r_{\rm peri}\approx 4.5$ AU for Gaia BH6 and $a\approx 6.3$ AU, $r_{\rm peri}\approx 5.3$ AU for Gaia BH10, corresponding to periastron Roche-lobe radii [23] of $R_{L}(r_{\rm peri})\approx 203\,R_{\odot}$ and $245\,R_{\odot}$, respectively.
- •

A red giant whose degenerate helium core has grown to only $M_{c}\approx 0.23\,M_{\odot}$ (as inferred for Gaia BH6) has a radius of only $\sim 10$–$20\,R_{\odot}$, an order of magnitude smaller than $R_{L}(r_{\rm peri})$, and lies far below the core-mass–orbital-period relation expected from stable giant-branch mass transfer at $P\sim 2950$ d [70]. Moreover, stable Roche-lobe overflow onto the BH on the red giant branch would tidally circularize the orbit, in stark tension with the high eccentricity $e=0.49$ of Gaia BH6 (and $e=0.15$ of Gaia BH10).

It therefore appears very unlikely that the hot subdwarfs in Gaia BH6 and Gaia BH10 were formed through interaction with their BH companions. Instead, both systems are compelling candidates for a hierarchical triple-star origin: the hot subdwarf may currently reside in a much shorter-period inner binary (e.g. with a faint white dwarf or low-mass M-dwarf companion; note that 35 already suggested an inner companion as a possible origin for the Swift X-ray source associated with Gaia BH10, and for Gaia BH6 the clean optical-to-WISE SED rules out a bright cool inner star). Alternatively, the inner binary may have already merged to form a single hot subdwarf, although a canonical double-He-WD merger typically produces a more massive remnant ($\gtrsim 0.4$–$0.7\,M_{\odot}$; 42), so the low inferred mass of Gaia BH6 ($0.23\,M_{\odot}$, subject to future higher-S/N $\log g$ confirmation) particularly favours an unmerged short-period inner binary.

Intriguingly, this triple-star scenario closely parallels the wide white-dwarf + BH system Gaia BH27 ($P=16.3$ yr, $M_{\rm BH}\approx 8.9\,M_{\odot}$) just reported by K. El-Badry [25], whose massive, rapidly rotating, magnetic carbon-atmosphere white dwarf is a clear WD+WD merger product implying a triple-star ancestry. Wide hot-subdwarf + BH binaries such as Gaia BH6 and Gaia BH10 and wide merger-WD + BH binaries such as Gaia BH27 may thus share a common hierarchical-triple evolutionary channel, in which a close inner binary evolves (or merges) independently while orbiting a distant stellar-mass BH. If an unresolved inner companion of mass $M_{\rm in}$ is still present in Gaia BH6 or Gaia BH10, the total inner-binary mass $M_{\star}+M_{\rm in}$ enters Gaia’s outer mass function in place of $M_{1}$, slightly increasing the inferred BH mass. Dedicated time-series spectroscopic monitoring of both Gaia BH6 and Gaia BH10 on timescales of hours to weeks is therefore urgently needed to search for short-period RV variations, determine the dynamical parameters of any inner binary, and establish the true total mass of the luminous component.

### VI.5 Caveats and future work

This study represents an initial RV-focused verification of the Gaia DR4 confidence-level-2 sample, and several open tasks remain for future follow-up:

1. 1.

Per-source spectroscopic parameters and SED fitting: we have not yet derived independent $T_{\rm eff}$, $\log g$, [M/H], $v\sin i$, or third-light SED limits for the individual confidence-level-2 primaries; these are needed to revise $M_{1}$ and test for faint luminous companions.
2. 2.

Unverified and sparse targets: eleven confidence-level-2 candidates (nine purely astrometric Orbital systems—BHOI-039, 045, 059, 072, 074, 097, 099, 110, and 111—plus the two SB1-only systems BHOI-065 and 108) still lack decisive multi-epoch RV confirmation and merit targeted ground-based spectroscopic follow-up.
3. 3.

Hot subdwarf spectroscopy (Gaia BH6 and Gaia BH10): Our LAMOST + TMAP analysis of Gaia BH6 (Sect. V.9) reclassifies the primary from sdB to a lower-mass sdO star ($0.23$ vs. $0.45\,M_{\odot}$, updating $M_{\rm BH}$ from $9.80$ to $9.39^{+1.65}_{-1.53}\,M_{\odot}$), while most importantly showing a clean optical-to-WISE SED with no infrared excess that rules out a luminous cool companion. Because no archival optical spectrum is currently available for Gaia BH10, analogous ground-based spectroscopy of Gaia BH10 (once observable) and of the massive confidence-level-2 primaries remains an important goal for future observing campaigns.

## VII Summary and Conclusions

We have carried out an independent radial-velocity verification of the Gaia DR4 dormant BH candidate catalogue, focusing on the 29 confidence-level-2 (“uncertain”) systems by combining 2822 Gaia RVS epoch velocities with 438 archival optical spectra across 37 targets. Our main conclusions are:

1. 1.

End-to-end pipeline validation: Using the exact Gaia DR4 time conversion ($\mathrm{MJD}_{\rm RVS}=\texttt{obs\_time\_rv}+55197.0$, $T_{\rm peri}=t_{\rm peri}+57936.375$), our pipeline recovers the published RV semi-amplitudes of all eight solid AstroSpectroSB1 BH systems (Gaia BH1, BH2, BH3, BH4, BH12, BH15, BH17, and BH26) to within $0.0$–$1.9\%$ ($K_{\rm RVS}/K_{\rm cat}=0.981$–$1.012$), with external spectroscopic zero-point agreement of $\sim 0.1$ km s -1 on Gaia BH1 and BH2.
2. 2.

Importance of inclination projection: Because Gaia DR4’s astrometric mass function $f_{\rm M,a}$ is inclination-free, predicting the expected RV semi-amplitude requires multiplying by $|\sin i|$ (Eq. 6). Properly accounting for $|\sin i|$ resolves apparent amplitude discrepancies in inclined/face-on orbits such as Gaia-BHOI-109 ($i=142.2^{\circ}$) and Gaia-BHOI-043 ($i=167.1^{\circ}$).
3. 3.

Four confirmed purely astrometric orbits (plus BHOI-104): Independent MCMC Keplerian fits confirm the Gaia astrometric orbits of Gaia-BHOI-042 ($K_{\rm RV}/K_{\rm pred}=1.05$, $+0.4\sigma$), Gaia-BHOI-109 ($1.02$, $+0.4\sigma$), Gaia-BHOI-043 ($1.46$, $+0.7\sigma$), and Gaia-BHOI-098 / LSS 1922 ($1.29$, $+0.6\sigma$ from 16 SALT/HRS spectra; fixed-orbit $0.97\pm 0.10$). In addition, 58 hot-star-flagged RVS epochs and 4 UVES spectra of Gaia-BHOI-104 independently recover its $1889$ d orbit ($K_{\rm fix}/K_{\rm pred}=1.05$).
4. 4.

Photocentric dilution versus RV deficits: Gaia-BHOI-107 ($K_{\rm RV}/K_{\rm pred}=1.97$, $+4.9\sigma$ from 20 single-lined RVS epochs verified on Ca ii and Pa14; its 6 rvs_epoch_parameters_double rows are shown to be spurious Ca ii–Paschen CCF aliases violating momentum conserv

...[172 lines truncated]