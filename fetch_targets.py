"""Fetch the target slice + metadata + epoch data from Gaia DR4 (resumable).   (v2, audited)

Slice A (prime): acceleration-only stars, parallax > 0.5, parallax_over_error > 5, in nss_acceleration_astro,
  has_epoch_astrometry = 'true', and NOT in ANY NSS/RV orbital table:
  nss_two_body_orbit(+_supp), nss_multiple_orbits(+_supp), rvs_two_body_orbit, rv_combined_orbital_solutions,
  nss_vim_fl, nss_resolved_pair(+_supp).
RV usability is NOT inferred from has_epoch_rv (99.8% 'true'): we record rv_nb_transits, grvs_mag (G_RVS) and,
after the epoch download, the number of VALID epoch RVs (rv_validity_flag) -> rv_usable / needs_ground_rv.
Evolved primaries (logg_gspphot<3.8 or evolstage_flame>=420) are tagged (stream='giant'); long-period variables are
excluded downstream; contaminant cross-match flags are recorded (c_eb, c_lpv, c_cc, c_optpair, c_nlspectro, c_bhcat).

  python fetch_targets.py --out data                        # full sky
  python fetch_targets.py --out pilot2 --max-targets 100    # pilot slice
  python fetch_targets.py --out pilot --ids-from pilot/targets.csv --skip-epoch   # v2 metadata for fixed ids
  python fetch_targets.py --out data --gaia-user U          # password from $GAIA_PASS: 5000-ID DataLink batches
"""
import argparse, io, os, random, sqlite3, sys, time
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gaia_tap as T

SMAX = 12 * 4**12 * 2**35
EXCLUDE = ["nss_two_body_orbit", "nss_two_body_orbit_supp", "nss_multiple_orbits", "nss_multiple_orbits_supp", "rvs_two_body_orbit",
           "rv_combined_orbital_solutions", "nss_vim_fl", "nss_resolved_pair", "nss_resolved_pair_supp"]
CONTAM = {"vari_eclipsing_binary": "c_eb", "vari_long_period_variable": "c_lpv", "vari_compact_companion": "c_cc",
          "optical_pair": "c_optpair", "nss_non_linear_spectro": "c_nlspectro", "bh_two_body_orbit": "c_bhcat"}
COLS = """g.source_id, g.ra, g.dec, g.l, g.b, g.parallax, g.parallax_error, g.parallax_over_error, g.tentative_parallax_bias,
 g.ruwe, g.astrometric_excess_noise, g.phot_g_mean_mag, g.bp_rp, g.radial_velocity, g.grvs_mag, g.ipd_frac_multi_peak,
 g.ipd_gof_harmonic_amplitude, g.ipd_frac_odd_win, g.visibility_periods_used, f.has_epoch_astrometry, f.has_epoch_rv AS has_epoch_rv_flag,
 a.solution_type AS acc_solution_type, a.significance AS acc_significance, a.parallax AS acc_parallax, a.parallax_error AS acc_parallax_error, a.gof AS acc_gof,
 s.astro_scanangle_ampl35_over_error, s.astro_circ_freq_fap,
 x.mass_flame, x.mass_gspphot, x.evolstage_flame, x.logg_gspphot, x.teff_gspphot, x.ag_gspphot, x.ebpminrp_gspphot,
 r.rv_amplitude_robust, r.rv_chisq_pvalue, r.rv_nb_transits, r.rv_renormalised_gof"""
FROM_JOINS = """FROM gaiadr4.gaia_source AS g
JOIN gaiadr4.all_source_flags AS f ON f.source_id = g.source_id
{acc_join} JOIN gaiadr4.{acc} AS a ON a.source_id = g.source_id
LEFT OUTER JOIN gaiadr4.spurious_signal AS s ON s.source_id = g.source_id
LEFT OUTER JOIN gaiadr4.ap_xp AS x ON x.source_id = g.source_id
LEFT OUTER JOIN gaiadr4.all_source_rvs AS r ON r.source_id = g.source_id"""

def flag_query(ids):
    """One query: which of ids appear in the exclusion + contaminant tables."""
    il = ",".join(str(int(i)) for i in ids)
    parts = [f"SELECT source_id, '{t}' AS tbl FROM gaiadr4.{t} WHERE source_id IN ({il})" for t in EXCLUDE + list(CONTAM)]
    return " UNION ALL ".join(parts)

def add_flags(D, log=None):
    """Adds excl_any + c_* contaminant flags (queries the small flag tables for the ids only)."""
    ids = D.source_id.astype("int64").tolist(); rows = []
    for k in range(0, len(ids), 400):
        txt = T.sync(flag_query(ids[k:k + 400]), timeout=170)
        if txt.count("\n") > 1: rows.append(pd.read_csv(io.StringIO(txt)))
    F = pd.concat(rows) if rows else pd.DataFrame(columns=["source_id", "tbl"])
    for t in EXCLUDE: D["x_" + t] = D.source_id.isin(F[F.tbl == t].source_id)
    for t, c in CONTAM.items(): D[c] = D.source_id.isin(F[F.tbl == t].source_id)
    D["excl_any"] = D[["x_" + t for t in EXCLUDE]].any(axis=1)
    return D

def finish(D):
    D = D.copy()
    D["evolved"] = (D.logg_gspphot < 3.8) | (D.evolstage_flame >= 420)
    D["stream"] = np.where(D.evolved, "giant", "ms")
    return D

def chunk_query(lo, hi, acc):
    return f"SELECT {COLS} " + FROM_JOINS.format(acc_join="", acc=acc) + f"""
LEFT OUTER JOIN gaiadr4.nss_two_body_orbit AS n ON n.source_id = g.source_id
WHERE a.source_id BETWEEN {lo} AND {hi} AND g.parallax > 0.5 AND g.parallax_over_error > 5
 AND n.source_id IS NULL AND f.has_epoch_astrometry = 'true'"""

def meta_query(ids, acc):
    il = ",".join(str(int(i)) for i in ids)
    return f"SELECT {COLS} " + FROM_JOINS.format(acc_join="LEFT OUTER", acc=acc) + f" WHERE g.source_id IN ({il})"

def fetch_meta(ids, acc="nss_acceleration_astro", flags=True):
    """Metadata + flags for arbitrary source ids (any star; acc_* columns are NaN if not an acceleration solution)."""
    fr = [pd.read_csv(io.StringIO(T.sync(meta_query(ids[k:k + 100], acc), timeout=170))) for k in range(0, len(ids), 100)]
    D = pd.concat(fr, ignore_index=True)
    if flags: D = add_flags(D)
    return finish(D)

def fetch_targets(out, n_chunks, max_targets, seed, acc):
    d = f"{out}/target_chunks_v2"; os.makedirs(d, exist_ok=True)
    step = SMAX // n_chunks; order = list(range(n_chunks))
    if max_targets: random.Random(seed).shuffle(order)
    got = 0
    for k in order:
        fn = f"{d}/{acc}_{k:05d}.csv"
        if not os.path.exists(fn):
            t0 = time.time()
            try:
                C = pd.read_csv(io.StringIO(T.sync(chunk_query(k * step, (k + 1) * step - 1, acc), timeout=170)))
                if len(C): C = add_flags(C)
            except Exception as ex:
                print(f"chunk {k} failed ({str(ex)[:120]}); rerun later or raise --n-chunks", flush=True); continue
            C.to_csv(fn, index=False); print(f"chunk {k}: {len(C)} rows in {time.time() - t0:.1f}s", flush=True)
        n_ok = int((~pd.read_csv(fn).get("excl_any", pd.Series(dtype=bool))).sum()) if os.path.getsize(fn) > 5 else 0
        got += n_ok
        if max_targets and got >= max_targets: break
    fr = [pd.read_csv(f"{d}/{f}") for f in sorted(os.listdir(d)) if f.endswith(".csv") and os.path.getsize(f"{d}/{f}") > 5]
    D = pd.concat([f for f in fr if len(f)], ignore_index=True).drop_duplicates("source_id")
    return D

def fetch_epochs(out, ids, batch, workers=1):
    import concurrent.futures as cf, threading
    os.makedirs(f"{out}/epoch", exist_ok=True)
    db = sqlite3.connect(f"{out}/state.sqlite", check_same_thread=False); lock = threading.Lock()
    db.execute("CREATE TABLE IF NOT EXISTS fetched(source_id INTEGER PRIMARY KEY, batch TEXT)")
    done = {r[0] for r in db.execute("SELECT source_id FROM fetched")}
    todo = [int(i) for i in ids if int(i) not in done]
    print(f"epoch data: {len(done)} cached, {len(todo)} to fetch, batch={batch}, workers={workers}", flush=True)
    def one(b0):
        ids_b = todo[b0:b0 + batch]; tag = f"b{b0:07d}_{int(time.time())}"; t0 = time.time()
        T.datalink(ids_b, "EPOCH_ASTROMETRY", out=f"{out}/epoch/astro_{tag}.csv")
        T.datalink(ids_b, "EPOCH_PARAMETERS_RVS_SINGLE", out=f"{out}/epoch/rv_{tag}.csv")
        with lock:
            db.executemany("INSERT OR REPLACE INTO fetched VALUES (?,?)", [(i, tag) for i in ids_b]); db.commit()
        print(f"  batch {b0 // batch}: {len(ids_b)} sources in {time.time() - t0:.1f}s", flush=True)
    with cf.ThreadPoolExecutor(workers) as ex: list(ex.map(one, range(0, len(todo), batch)))

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="data"); ap.add_argument("--n-chunks", type=int, default=3000)
    ap.add_argument("--max-targets", type=int, default=0); ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--acc-table", default="nss_acceleration_astro"); ap.add_argument("--ids-from")
    ap.add_argument("--gaia-user"); ap.add_argument("--batch", type=int, default=0)
    ap.add_argument("--skip-epoch", action="store_true"); ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--keep-excluded", action="store_true", help="keep rows in NSS/RV orbit tables (default: drop)")
    o = ap.parse_args(); os.makedirs(o.out, exist_ok=True)
    if o.gaia_user: T.login(o.gaia_user, os.environ.get("GAIA_PASS", ""))
    batch = o.batch or (5000 if T.AUTH["on"] else 50)
    if o.ids_from: D = fetch_meta(pd.read_csv(o.ids_from).source_id.astype("int64").tolist(), o.acc_table)
    else: D = finish(fetch_targets(o.out, o.n_chunks, o.max_targets, o.seed, o.acc_table))
    n0 = len(D); log = {"fetched": n0, "excluded_total": int(D.excl_any.sum())}
    for t in EXCLUDE: log["excl_" + t] = int(D["x_" + t].sum())
    for c in CONTAM.values(): log[c] = int(D[c].sum())
    log["evolved"] = int(D.evolved.sum()); log["has_epoch_rv_flag_true"] = int(D.has_epoch_rv_flag.astype(str).str.lower().eq("true").sum())
    D.to_csv(f"{o.out}/targets_all.csv", index=False)
    if not o.keep_excluded: D = D[~D.excl_any]
    if o.max_targets: D = D.head(o.max_targets)
    D.to_csv(f"{o.out}/targets_v2.csv", index=False); log["kept"] = len(D)
    pd.Series(log).to_csv(f"{o.out}/selection_log.csv", header=["n"]); print(pd.Series(log).to_string())
    pd.read_csv(f"{o.out}/targets_v2.csv").to_csv(f"{o.out}/targets.csv", index=False)
    if not o.skip_epoch: fetch_epochs(o.out, D.source_id.values, batch, o.workers)
