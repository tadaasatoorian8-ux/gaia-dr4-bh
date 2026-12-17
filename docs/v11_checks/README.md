# v1.1 checks (preprint version 1.1, 2026-12-17)

Inputs for Section 5.7 (field-period test) and Figure 1 of the v1.1 preprint.

- `field_period.py`, `fp_small.py`, `fp2.py`, `fp3.py`: ADQL queries of `gaiadr4.spurious_signal` joined to `gaiadr4.gaia_source` for field stars around 4056610153216979328 (0.15 deg, 14<G<17), 5721956474857982080 (0.8 deg, 14<G<17) and 5953500012917549824 (0.12 deg, 14.5<G<17). Strong peak: `astro_circ_scanangle_freq_fap` < -5 (log10). Expectation: strong peaks uniform in ln P over 1.5-3000 d.
- `field_period_{A2,A1,B5953}.csv`: query outputs (A2 = 4056610153216979328, A1 = 5721956474857982080, B5953 = 5953500012917549824). `field_period.log`: log of an earlier run with different radii.
- Results: 4056610153216979328: 1,847 strong peaks among 9,973 sources; 27 within 3% of 48.3 d (about 15 expected); 119 at 42-51 d (about 47 expected). 5721956474857982080: 463 strong among 8,495; 3 within 3% of 44.24 d (3.7 expected). 5953500012917549824: 20 strong among 355; 1 within 3% of 143.9 d or 146.1 d (the star itself), 0.2 expected.
- `posterior_samples.py` / `posterior_samples_5953.npz`: posterior draws of 5953500012917549824 from the pipeline's importance sampler. `orbit_arrays.py` / `orbit_arrays_5953.npz`, `rvpred.py`, `make_figures.py`: orbit-fit arrays, predicted RV curve and figure scripts (paths in the scripts point to the original working directories).
