# Stage 3 merged vet (Dec 14, 2026, ~4:20 PM PT)

## Job status
- s3_a: 328 IDs in ids_s3_a.txt, 328 unique IDs in s3_a.csv, 0 missing; log ends "done"; stderr empty. s3_b: 99/99, log ends "done", stderr empty. Both finished cleanly; no restart was needed. (The ~525 figure was wrong; the lists total 427.)
- Gap found: 5 Stage-2 survivors in vetted.csv were in neither list (6823473096445020160, 6849062580316588672, 6865575526981822976, 6868171164695977472, 6878810107926094848). Ran them with stage3_gpu.py on the PC (1 GPU job, s3_c.csv, finished "done"). None passes the full-range bootstrap (≥80%) test.
- 4 test-set IDs only in s3_test.csv (5265756559188781312, 4146389057091954304, 5313672451309953664, 5977135497163587712) were added to the merge.
- Merge: 436 unique stars. PC CSV SHA-256: s3_a 866477ab…, s3_b 1ab9d7dc… (interim_vet/final/s3pc_*.csv).

## Counts
- processed 436; numeric gate: full-range bootstrap ≥80% fails for 273; passes for 163 (all 163 also have posterior a0σ≥5)
- 129 of the 163 have M2 p50<1.8 in the Stage 2 posterior, so p16<2: killed. The other 34 were run through revet2.py (S3CSV merged): 24 passed every numeric rule (a0σ≥5, M2 p16≥2, bootstrap, competing periods, RV where present, ESS); 10 failed (8 on the RV test, 5 on M2 p16<2, some both)
- Killed by alias rules: 14 (empirical spurious-period list ±1 d: 27.1, 34.2, 42.5, 45.6, 47.2, 52.5–55 window; 96.3, 98.5 at ±2%)
- Killed by physicality: 1 (4099017938641979904: M2 p16 58 Msun, p50 85 Msun, e 0.83 — not credible as a stellar BH, RUWE missing)
- Strong leads: 9 = the 6 existing (all reproduced) + 3 new
- No survivor has P > data span; none is within ±5% of 0.5 yr, 1 yr or 62.97 d / 31.5 d.

## NEW survivors (3)
| ID | P (d) | e | M2 p16/p50/p84 | a0σ | G | RUWE | boot | RVs |
|---|---|---|---|---|---|---|---|---|
| 475814314053968768 | 132.77 | 0.68 | 2.59/3.57/4.98 | 5.46 | 14.00 | 1.30 | 100% | 46 RVs, K_obs/K_pred 1.31, Δχ² vs constant 62 |
| 5953500012917549824 | 143.92 | 0.61 | 3.01/3.77/4.97 | 10.70 | 15.98 | 1.48 | 80.0% (borderline) | none |
| 3119591397430544512 | 315.15 | 0.67 | 2.42/3.20/4.09 | 5.68 | 11.33 | 1.12 | 98.5% | 67 RVs, K ratio 1.53, Δχ² 34.9 |

Why credible:
- 475814314053968768: evolved primary (M1 1.86, M_G 1.7). The companion is more massive than the evolved primary, so it cannot be an unevolved MS star; RV orbit agrees with the astrometric K. Weakest on a0σ (5.5). Best of the new three.
- 5953500012917549824: faint dwarf primary (M1 0.89). A 3+ Msun MS companion would be ~100× brighter than the primary, so it must be dark (neutron star/mass-gap object or BH). Caveats: bootstrap exactly 80.0% (threshold), RUWE 1.48, no RVs (G 16), 143.9 d is 1.5% from 0.4 yr (not a recognised alias).
- 3119591397430544512: RV orbit matches the astrometric prediction (K ratio 1.53, Δχ² 35). Caveat: M2 (2.4–4.1) is below the primary's 3.9 Msun and a MS companion at p16 would be only ~7% of the primary's light, so light alone does not prove it dark (same caveat as the evolved existing survivors 466229…, 4104189…, 5977135…, 5854501…). Needs a spectrum.

## Not blocked
Nothing blocked. PC was unreachable for short periods mid-run; all jobs finished. No emails, outreach or power-setting changes.

## Files
- interim_vet/final/stage3_merged.csv (436 rows, final_status per star), final/build_stage3.py, final/s3pc_*.csv, final/s3_merged_raw.csv, out3/revet_*.json (34 revet2 outputs)
