"""Calibrate DR4 crowding/blending cutoffs from a CLEAN DR4 field sample (RUWE<1.2, parallax_over_error>5),
binned in G. DR3 cutoffs (ipd_gof_harmonic_amplitude>0.1) are invalid in DR4: the clean-star median is ~0.13.
Writes crowd_calibration.csv (per G bin: median, p95, p99, robust 3-sigma for each statistic)."""
import sys, io, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import gaia_tap as T
RI = int(sys.argv[1]) if len(sys.argv) > 1 else 400000
q = f"""SELECT TOP 50000 phot_g_mean_mag AS g, ruwe, ipd_gof_harmonic_amplitude AS hg, ipd_frac_multi_peak AS mp, ipd_frac_odd_win AS ow
FROM gaiadr4.gaia_source WHERE random_index < {RI} AND ruwe < 1.2 AND parallax_over_error > 5 AND phot_g_mean_mag BETWEEN 8 AND 18"""
d = pd.read_csv(io.StringIO(T.sync(q, timeout=170)))
print("clean sample rows", len(d))
edges = np.arange(8, 19, 1.0); rows = []
for lo, hi in zip(edges[:-1], edges[1:]):
    s = d[(d.g >= lo) & (d.g < hi)]
    if len(s) < 50: continue
    row = dict(g_lo=lo, g_hi=hi, n=len(s))
    for c in ("hg", "mp", "ow"):
        x = s[c].dropna(); med = x.median(); mad = 1.4826 * (x - med).abs().median()
        row.update({f"{c}_med": med, f"{c}_p95": x.quantile(.95), f"{c}_p99": x.quantile(.99), f"{c}_rob3": med + 3 * mad})
    rows.append(row)
C = pd.DataFrame(rows); C.to_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)), "crowd_calibration.csv"), index=False)
print(C.round(3).to_string())
