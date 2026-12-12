"""Sky-area systematic-sampling estimate of DR4 target counts (anonymous TAP 60 s limit forbids a full-sky COUNT).
source_id // 2**35 = HEALPix level-12 nested pixel, so equal source_id widths = equal sky areas."""
import sys, io, json, random, concurrent.futures as cf, pandas as pd
sys.path.insert(0, "/workspace/gaia-dr4-bh"); import gaia_tap as T
SMAX = 12 * 4**12 * 2**35
NCH = int(sys.argv[1]) if len(sys.argv) > 1 else 100
WIDTH = int(float(sys.argv[2])) if len(sys.argv) > 2 else int(1e15)
random.seed(42)
step = SMAX // NCH
chunks = [(k*step + random.randrange(0, step - WIDTH), WIDTH) for k in range(NCH)]
CUT = "g.parallax > 0.5 AND g.parallax_over_error > 5"
def one(c):
    lo, w = c; hi = lo + w
    rng = f"g.source_id BETWEEN {lo} AND {hi}"
    for attempt in range(3):
        try:
            nb = pd.read_csv(io.StringIO(T.sync(f"SELECT COUNT(*) AS n FROM gaiadr4.gaia_source AS g WHERE {rng} AND {CUT}"))).n[0]
            q = (f"SELECT g.source_id, g.ruwe, g.phot_g_mean_mag, f.has_epoch_astrometry AS ea, f.has_epoch_rv AS erv, "
                 f"n.source_id AS orb_id, a.source_id AS acc_id FROM gaiadr4.gaia_source AS g "
                 f"JOIN gaiadr4.all_source_flags AS f ON f.source_id = g.source_id "
                 f"LEFT OUTER JOIN gaiadr4.nss_two_body_orbit AS n ON n.source_id = g.source_id "
                 f"LEFT OUTER JOIN gaiadr4.nss_acceleration_astro AS a ON a.source_id = g.source_id "
                 f"WHERE {rng} AND {CUT} AND (g.ruwe > 1.4 OR a.source_id IS NOT NULL OR n.source_id IS NOT NULL)")
            d = pd.read_csv(io.StringIO(T.sync(q)))
            return lo, int(nb), d
        except Exception as e:
            err = str(e)[-200:]
    return lo, None, err
rows, frames = [], []
with cf.ThreadPoolExecutor(6) as ex:
    for lo, nb, d in ex.map(one, chunks):
        if nb is None: print("FAIL", lo, d, flush=True); continue
        d = d.drop_duplicates("source_id"); frames.append(d)
        rows.append(dict(lo=lo, n_base=nb, n_sel=len(d)))
D = pd.concat(frames) if frames else pd.DataFrame()
D.to_csv("/workspace/gaia-dr4-bh/count_sample_rows.csv", index=False)
tb = lambda s: s.astype(str).str.lower().eq("true")
noorb = D.orb_id.isna(); ruwe = D.ruwe > 1.4; acc = D.acc_id.notna(); ep = tb(D.ea) & tb(D.erv)
counts = dict(n_base=sum(r["n_base"] for r in rows), orb=int((~noorb).sum()), ruwe=int(ruwe.sum()), ruwe_noorb=int((ruwe&noorb).sum()),
  ruwe_noorb_ea=int((ruwe&noorb&tb(D.ea)).sum()), ruwe_noorb_ea_rv=int((ruwe&noorb&ep).sum()),
  accel_noorb=int((acc&noorb).sum()), accel_noorb_ea_rv=int((acc&noorb&ep).sum()),
  anomalous_noorb_ea_rv=int(((ruwe|acc)&noorb&ep).sum()), anomalous_noorb_ea_rv_G16=int(((ruwe|acc)&noorb&ep&(D.phot_g_mean_mag<=16)).sum()))
frac = len(rows) * WIDTH / SMAX
print(json.dumps(dict(chunks_ok=len(rows), sky_fraction=frac, sample=counts, allsky_estimate={k: round(v/frac) for k, v in counts.items()}), indent=1))
