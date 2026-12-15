"""Select null-control stars (RUWE < 1.2, no NSS solution of any kind, golden-sample G range) for the FP budget + round-2 bundle.
Stars are drawn from 14 random HEALPix level-6 cells (so CDN row groups are shared), then every NSS / contaminant table is checked."""
import sys, os, io, numpy as np, pandas as pd
sys.path.insert(0, "/workspace/gaia-dr4-bh"); os.chdir("/workspace/gaia-dr4-bh")
import gaia_tap as T, fetch_targets as FT
rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 91214)
W6 = 2**35 * 4**6; NPIX6 = 12 * 4**6
cells = rng.choice(NPIX6, 40, replace=False)
rows = []
for c in cells:
    lo, hi = int(c) * W6, (int(c) + 1) * W6 - 1
    q = f"""SELECT g.source_id, g.phot_g_mean_mag, g.ruwe, g.b FROM gaiadr4.gaia_source AS g JOIN gaiadr4.all_source_flags AS f ON f.source_id = g.source_id
WHERE g.source_id BETWEEN {lo} AND {hi} AND g.ruwe < 1.2 AND g.parallax > 0.5 AND g.parallax_over_error > 5 AND g.phot_g_mean_mag BETWEEN 9 AND 15.8
AND f.has_epoch_astrometry = 'true'"""
    try: X = pd.read_csv(io.StringIO(T.sync(q, timeout=170)))
    except Exception as ex: print("cell", c, "failed", str(ex)[:100], flush=True); continue
    print("cell", c, len(X), flush=True)
    if len(X) >= 20: rows.append(X.sample(min(40, len(X)), random_state=int(c) % 2**31).assign(cell=int(c)))
    if sum(len(r) for r in rows) >= 520: break
S = pd.concat(rows, ignore_index=True)
ids = S.source_id.astype("int64").tolist()
# every NSS table incl. acceleration + non-linear-spectro
ALLT = FT.EXCLUDE + ["nss_acceleration_astro", "nss_non_linear_spectro"] + list(FT.CONTAM)
hit = set()
for k in range(0, len(ids), 300):
    il = ",".join(str(i) for i in ids[k:k+300])
    q = " UNION ALL ".join(f"SELECT source_id, '{t}' AS tbl FROM gaiadr4.{t} WHERE source_id IN ({il})" for t in ALLT)
    txt = T.sync(q, timeout=170)
    if txt.count("\n") > 1: hit |= set(pd.read_csv(io.StringIO(txt)).source_id.astype("int64"))
S = S[~S.source_id.isin(hit)]
print("after NSS/contaminant exclusion", len(S), "excluded", len(hit))
M = FT.fetch_meta(S.source_id.astype("int64").tolist())
M = M[~M.excl_any & M.acc_parallax.isna()]
M.to_csv("withheld/fpb/null_meta.csv", index=False)
M[["source_id"]].to_csv("withheld/fpb/null_ids.csv", index=False)
print("final nulls", len(M), "G", M.phot_g_mean_mag.describe()[["min","50%","max"]].round(2).to_dict())
