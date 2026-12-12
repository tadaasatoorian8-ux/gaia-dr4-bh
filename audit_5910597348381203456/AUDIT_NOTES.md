# Audit: Gaia DR4 5910597348381203456 (Literature & Gap Auditor, 2026-12-12)
Raw per-table query outputs are in this folder (*.csv, vizier_hits.json).
- DR4 tables with a row: gaia_source, all_source_{astrometry,flags,photometry,rvs}, ap_xp, ap_xp_supp, ap_class, ap_class_ir, xp_summary, spurious_signal, nss_acceleration_astro (JerkColour), dr3_neighbourhood, rvs_transit_description.
- No row in any of the other 103 source_id-bearing gaiadr4 tables (all NSS orbit/_supp, bh_two_body_orbit, nss_masses, nss_multiplicity, every vari_* table, optical_pair, resolved pair, rv_* orbit tables).
- DR3: gaia_source only (RUWE 1.426, AEN 0.294 mas, sig 14.8, plx 0.803+/-0.049); no NSS, no vari.
- spurious_signal: astro_circ_freq 9.620e-4 c/d (P~1040 d), log10 FAP -22.7; scan-angle ampl35/err 2.69; phot_g_freq log FAP 0 (=not significant).
- GAMS (tap.gams-triage.org): 0 rows in all 20 gams_dr3/gams_dr4 tables.
- SIMBAD: every endpoint returned HTTP 404 (TAP, sim-id, sim-coo, sim-script). CDS VizieR/XMatch/TAPVizieR also failed; used CfA VizieR mirror.
- VizieR 5": hits only in 2MASS, AllWISE, CatWISE, unWISE, TIC 306458880, UCAC4 140-186714, SkyMapper DR4, VHS, Gaia DR3. Zero hits: WDS, SB9, VSX, ASAS-SN V, TESS EB, El-Badry21, MSC, Kervella22, HGCA, APOGEE17, GALAH3, RAVE6, LAMOST5, GDR3 NSS/vari/FPR, ATLAS var, WISE var, eRASS1, 4XMM, 2RXS, Milliquas, Hipparcos, Tycho-2, GALEX.
- v1 fit: e=0.945 sits 0.005 below the v_ecc veto (0.95); fit parallax 0.854 vs 5p 0.591 / accel 0.673 / DR3 0.803; all 42 epoch RVs invalid (reason 2048).
