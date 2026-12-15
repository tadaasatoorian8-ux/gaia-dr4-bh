harv independent-fitter cross-check (2026-12-14). Report: ../independent_fitter_xcheck.md

- results/*_flat.json: per-star harv output as written by run_one.py. For the nine candidates the parallax-bias correction was NOT applied in these files (bias 0.0), so their M2 values are higher than the report. The controls BH1 and BH3 have the bias applied.
- results_all.json: recomputed by post.py from the posterior samples, with the per-star parallax-bias correction applied to all eleven targets. These are the values in the report and in candidates_v1.csv (columns M2_harv_*).
- post.py, runharv.py, run_one.py, xlib.py: the scripts used, copied for reference. They read the posterior samples (results/*_flat_post.npz, about 69 kB each), which are not included, and xcheck paths point to the original work directory.
