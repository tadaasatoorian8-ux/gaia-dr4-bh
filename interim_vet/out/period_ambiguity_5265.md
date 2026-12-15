# 5265756559188781312 period ambiguity (internal), 2026-12-13 ~23:5x PT
Epoch astrometry already on box: out/astro_5265.csv (60 CCD rows, span 1881 d). Scripts: period_5265.py, alias_5265.py. Logs: out/period_5265.log, out/alias_5265.log. Data: out/periodogram_5265.csv, out/bootstrap_5265.csv, out/window_5265.csv, out/fits_5265.json.

Periodogram minima: 86.68 d (chi2 54.1), 915.7 d (55.6), 49.35 d (76.4), 30.4 d (98.8).
Refined: 86.75 d chi2 53.61 BIC 97.13 | 916.0 d chi2 55.62 BIC 98.93 | 49.3 d chi2 75.39 BIC 116.63 (s2 1.117). 5p chi2 407.9, 7p accel 328.9, 9p jerk 325.8.
Posteriors: 86.75 d M2 7.4 [6.1-9.1], e 0.18, a0sig 14.4 | 916 d M2 0.44 [0.39-0.49], e 0.08, a0sig 12.5 | 49.3 d M2 14.3 [11.0-18.6], e 0.14, a0sig 11.9.
Bootstrap 400: 916 d 68.2%, 87 d 31.0%, 49 d 0.7%.
Alias: 1/86.75 - 1/916 = 1/95.8 d. Noiseless injection of the 916 d orbit gives a secondary minimum at 86.9 d (and 49.3); injection of 86.75 d gives a secondary at 915 d. With noise the true injected period is recovered 46-47 of 50 times.
