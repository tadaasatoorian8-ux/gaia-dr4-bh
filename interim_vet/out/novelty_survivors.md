# Novelty cross-match, 6 re-vet survivors (2026-12-14 ~13:30 PT)

Sources queried: Gaia TAP (gea.esac.esa.int) was UP; SIMBAD CDS mirror returned 404, Harvard mirror (simbad.cfa.harvard.edu) used (by DR3 id and 5" cone). Raw: final_vet/novelty14.json, script final_vet/novelty_final.py.
Gaia tables checked (all 14 re-vet stars): DR4 nss_two_body_orbit, nss_acceleration_astro, nss_non_linear_spectro, rvs_two_body_orbit, nss_multiple_orbits, nss_masses, bh_two_body_orbit (the 126 DR4 BH-candidate list); DR3 (via dr3_neighbourhood) nss_two_body_orbit, nss_acceleration_astro, nss_non_linear_spectro, vari_classifier_result, gaia_source.non_single_star.
Common result: every star has only a DR4 nss_acceleration_astro 'JerkColour' solution (the selection channel); none has a DR4 or DR3 two-body orbit, spectroscopic NSS, multiple-orbit, mass table row, or entry in the DR4 BH list; DR3 non_single_star = 0 for all. Not checked: VizieR (CDS down), literature search by name, X-ray/radio catalogs.

| source_id | SIMBAD | DR3 / DR4 NSS | Novelty | Luminous-companion risk |
|---|---|---|---|---|
| 5721956474857982080 | nothing within 5" | none | not found in checked sources (candidate novel). G 14.5, BP-RP 0.96, RUWE DR4 1.44 | Low-moderate: 11 M☉ companion on a ~1.1 M☉ evolved primary would be a bright B star if luminous; none visible in G/colour. A close pair of lower-mass stars cannot reach 11 M☉. No epoch RVs to test; DR4 gaia_source RV -1.0 km/s. |
| 4056610153216979328 | nothing within 5" | none | not found. G 15.5, BP-RP 1.67 (red; near Galactic centre, RA 268.5 Dec -28.9) | Low for luminosity (3.8 M☉ star would outshine 0.8 M☉ primary), but crowded-bulge blend risk and P 48.33 d in suspicious 42-51 d window, bootstrap 92%. |
| 466229424522231296 | HD 18352, B1V star | none | known bright star, no known orbit found in checked sources | HIGH: M1 ~10 M☉; a 2.4-3.5 M☉ main-sequence companion would be hidden in the glare. |
| 5854501021078538496 | HD 124314 (A: O6IV(n)((f)), B: O9.2IV(n), flagged ** multiple) | none | known multiple O-star system; not novel | HIGH: 30 M☉ O star, known luminous companion(s); 5.1 M☉ companion consistent with a B star. |
| 5977135497163587712 | HD 154385, B1Ib | none | known bright supergiant; no known orbit found in checked sources | HIGH: 17.5 M☉ supergiant hides an 8 M☉ B star; RV scatter 13 km/s vs 2 km/s errors suggests extra stars or pulsation. |
| 4104189869561306752 | TYC 5702-1285-1, no spectral type | none | not found as a binary | HIGH: M1 6.6 M☉ giant (G 11.2) hides a 2.5 M☉ A star; RVs confirm the orbit (K ratio 1.10) but a luminous companion is the default explanation. |

Ranking after vetting and novelty: 5721 (top lead) > 4056 (weaker, window/crowding caveats) > the four luminous-primary stars (4104, 466, 5977, 5854), which are probably luminous binaries.
