# Re-vet summary (tightened rules), 2026-12-14

Rules: posterior a0σ >= 5; M2 p16 >= 2; >= 80% of 400 bootstrap resamples (full 10-4000 d grid, rng seed 3) within ±5% of best period; no competing period with Δχ² < 10 giving M2 p16 < 2; if RVs: K_obs/K_pred 0.6-2.0 and orbit beats constant by Δχ² >= 25; posterior ESS >= 200. Final DB SHA-256 6fce10c5cb4255de313bb5a15528e278fa1c2dbdb0a74175b3e0fa3596cec40b. Script: interim_vet/revet.py, per-star JSON in out/revet_<id>.json.

| source_id | verdict | G | M1 (src) | M2 p16/50/84 | P d | e | a0σ post | boot ±5% | competing P (Δχ²<10, M2 p16<2) | RV (n, K ratio, Δχ² vs const) | fail reasons |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 5721956474857982080 | SURVIVES | 14.51 | 1.12 (FLAME, evolved) | 9.31/11.20/14.15 | 44.24 | 0.514 | 12.4 | 100% | none | no epoch RVs | none (P is in the 42-51 d suspicious window; no alias peak match) |
| 5265756559188781312 | KILLED | 15.33 | 1.02 (FLAME) | 6.12/7.47/9.12 | 86.75 | 0.257 | 13.9 | 52.2% | 915.7 d | no epoch RVs | bootstrap < 80%; competing 915.7 d |
| 4056610153216979328 | SURVIVES | 15.51 | 0.79 (FLAME) | 3.20/3.81/4.82 | 48.33 | 0.517 | 11.0 | 92.3% | none | no epoch RVs | none (P 48.33 d is 42-51 d window; 1.1 d from 47.2 d alias peak, just outside ±1 d) |
| 4146389057091954304 | KILLED | 14.84 | 1.27 (FLAME) | 2.28/2.76/3.43 | 58.38 | 0.549 | 9.9 | 39.3% | 236.3 d | no epoch RVs | bootstrap; competing 236.3 d; ESS 64 < 200 |
| 2186709451179457536 | KILLED | 14.52 | 1.43 (FLAME) | 2.95/3.89/5.42 | 54.74 | 0.514 | 6.1 | 69.0% | none | 4 RVs, K ratio 0.61, Δχ² 11 | bootstrap; RV Δχ² < 25; P on 52.5-55 d alias band |
| 2592755659334843008 | KILLED | 15.71 | 0.82 (FLAME) | 7.40/9.81/14.11 | 48.13 | 0.440 | 9.1 | 76.3% | none | no epoch RVs | bootstrap < 80%; P within ±1 d of 47.2 d alias |
| 20147421003262336 | KILLED | 14.56 | 0.97 (FLAME) | 6.40/9.26/16.91 | 42.95 | 0.566 | 5.1 | 57.5% | none | no epoch RVs | bootstrap; P within ±1 d of 42.5 d alias |
| 466229424522231296 | SURVIVES | 6.78 | 9.98 (FLAME, evolved) | 2.37/2.78/3.47 | 116.96 | 0.764 | 6.4 | 100% | none | no epoch RVs | none; HD 18352 (B1V), luminous-companion risk HIGH |
| 5313672451309953664 | KILLED | 14.94 | 1.36 (FLAME) | 2.72/3.64/5.61 | 41.21 | 0.227 | 5.3 | 0% (goes to ~346-348 d) | 346.8 d | 22 RVs, K ratio 2.43 | bootstrap; competing 346.8 d; RV fails |
| 5854501021078538496 | SURVIVES | 6.78 | 30.3 (GSP-Phot, evolved) | 4.43/5.08/5.87 | 217.5 | 0.839 | 9.0 | 100% | none | 87 RVs, K ratio 1.56, Δχ² 1097 | none; HD 124314 known multiple O-star system, risk HIGH |
| 5977135497163587712 | SURVIVES | 7.30 | 17.5 (GSP-Phot, evolved) | 6.78/8.23/10.94 | 84.24 | 0.822 | 5.4 | 100% | none | 42 RVs, K ratio 0.67, Δχ² 907 (RV scatter 13 km/s vs 2 km/s error) | none; HD 154385 (B1Ib), risk HIGH |
| 4069908677544774400 | KILLED | 14.58 | 3.58 (FLAME, evolved) | 2.29/2.66/3.25 | 240.0 | 0.550 | 10.2 | 96.8% | none | 22 RVs, K ratio 2.54, Δχ² 9.6 | RV fails (ratio > 2.0, Δχ² < 25) |
| 4104189869561306752 | SURVIVES | 11.24 | 6.58 (FLAME, evolved) | 2.18/2.50/2.89 | 74.50 | 0.433 | 9.8 | 84.5% | none | 23 RVs, K ratio 1.10, Δχ² 179 | none; boot margin thin (84.5%), luminous-companion risk HIGH |
| 4124822377093676416 | KILLED | 13.88 | 1.57 (FLAME, evolved) | 4.53/6.10/8.89 | 44.23 | 0.805 | 6.2 | 35.0% | none | 7 RVs, K ratio 2.98, Δχ² 21 | bootstrap; RV fails |

Note: the 1000-resample vetting.bootstrap (P/3-3P grid) is much more lenient than the full-range 400 test (e.g. 5313: 97% vs 0%, 4146: 99% vs 39%). The tightened full-range test is the gating one.
