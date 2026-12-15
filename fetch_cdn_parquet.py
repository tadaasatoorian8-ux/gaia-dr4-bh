"""Fetch Gaia DR4 epoch data for targets.csv from ESA's public bulk Parquet CDN (no login, no DataLink) -> the same
astro_<tag>.csv / rv_<tag>.csv shards + state.sqlite that fetch_targets.fetch_epochs() writes, so run_hunt.py works unchanged.

  python fetch_cdn_parquet.py --out data                       # all of data/targets.csv (resumable)
  python fetch_cdn_parquet.py --out /tmp/t --ids 4373465352415301632   # Gaia BH1 test

CDN facts (verified 2026-12-12): only the *Golden sample* of EPOCH_ASTROMETRY exists there (G < 16, 3.6 TB); EPOCH_PARAMETERS_RVS_SINGLE
is complete (323 GB). Stars with no golden-sample epoch astrometry are recorded in state.sqlite table cdn_missing and in
<out>/cdn_missing_ids.csv; they are NOT marked fetched, so fetch_targets.fetch_epochs (DataLink) will pick them up later.

Layout: files are  <product>/data/region=<R>/sector_001/<Name>_<R>_001_NNN.parquet,  sorted by source_id; R = HEALPix cell of
source_id>>35 (level 12 nested): first char = base pixel 0..B (12 chars 0-9,A,B), then one base-4 digit per level, variable depth.
Reads use HTTP Range requests: only the needed column chunks of only the row groups whose source_id range holds a target.
"""
import argparse, concurrent.futures as cf, io, os, sqlite3, sys, threading, time
import numpy as np, pandas as pd, pyarrow as pa, pyarrow.compute as pc, pyarrow.csv as pacsv, pyarrow.parquet as pq, requests

BASE = "https://cdn.gea.esac.esa.int/Gaia/gdr4/"
PROD = {
    "astro": dict(dir="Golden_sample/EpochAstrometryGoldenSample", cols=[
        "solution_id", "source_id", "transit_id", "ra0", "dec0", "agis_source_excess_noise", "obs_time_tcb", "obs_time_bary_corr", "scan_pos_angle",
        "zeta", "parallax_factor_al", "parallax_factor_ac", "centroid_pos_al", "centroid_pos_error_al", "used_by_agis_al", "multipeak", "blended", "g_mag"]),
    "rv": dict(dir="Spectroscopy/RvsEpochParametersSingle", cols=[
        "solution_id", "source_id", "transit_id", "rv_validity_flag", "rv_invalid_reason", "grvs_validity_flag", "radial_velocity", "radial_velocity_error",
        "radial_velocity_status", "obs_time_rv", "raw_radial_velocity_error", "rv_outlier_probability",
        "rv_outlier_condition", "outlier_status", "grvs_mag"]),
}
HEX = "0123456789AB"
STATS = {"bytes": 0, "requests": 0}; _slock = threading.Lock()
_sess = threading.local()

def session():
    if not hasattr(_sess, "s"):
        _sess.s = requests.Session(); a = requests.adapters.HTTPAdapter(pool_connections=4, pool_maxsize=4); _sess.s.mount("https://", a)
    return _sess.s

def get(url, rng=None, tries=8):
    for k in range(tries):
        try:
            r = session().get(url, headers={"Range": "bytes=%d-%d" % rng} if rng else {}, timeout=(15, 120))
            if r.status_code in (200, 206): 
                with _slock: STATS["bytes"] += len(r.content); STATS["requests"] += 1
                return r.content
            if r.status_code in (404, 403): raise FileNotFoundError(url)
        except FileNotFoundError: raise
        except Exception: pass
        time.sleep(min(2 ** k, 30))
    raise IOError("giving up on " + url)

class RangeFile(io.RawIOBase):
    """Read-only seekable file over HTTP Range requests (pyarrow reads footer + only the requested column chunks)."""
    def __init__(self, url, size): self.url, self.size, self.pos = url, size, 0
    def readable(self): return True
    def seekable(self): return True
    def tell(self): return self.pos
    def seek(self, off, whence=0):
        self.pos = off if whence == 0 else self.pos + off if whence == 1 else self.size + off; return self.pos
    def read(self, n=-1):
        if n is None or n < 0: n = self.size - self.pos
        n = min(n, self.size - self.pos)
        if n <= 0: return b""
        b = get(self.url, (self.pos, self.pos + n - 1)); self.pos += len(b); return b
    def readinto(self, buf):
        b = self.read(len(buf)); buf[:len(b)] = b; return len(b)

def region_of(sid, regions):
    """source_id -> region string present in regions (longest prefix of its HEALPix path); None if not covered."""
    hp = int(sid) >> 35
    for L in range(0, 9):
        idx = hp >> (2 * (12 - L)); s = HEX[idx >> (2 * L)] + "".join(str((idx >> (2 * (L - 1 - j))) & 3) for j in range(L))
        if s in regions: return s
    return None

def load_listing(out, prod):
    os.makedirs(f"{out}/cdn_index", exist_ok=True); fn = f"{out}/cdn_index/{prod}_files.txt"
    if not os.path.exists(fn) or os.path.getsize(fn) < 1000:
        txt = get(BASE + PROD[prod]["dir"] + "/_data_file_sizes.txt"); open(fn, "wb").write(txt)
    R = {}
    for line in open(fn):
        if "\t" not in line: continue
        p, s = line.rstrip("\n").split("\t"); reg = p.split("region=")[1].split("/")[0]
        R.setdefault(reg, []).append((p[2:] if p.startswith("./") else p, int(s)))
    return R

def read_file(prod, rel, size, ids):
    """One parquet file: rows of the requested ids (np.int64 array) -> pa.Table or None. Footer + needed column chunks only."""
    pf = pq.ParquetFile(RangeFile(BASE + PROD[prod]["dir"] + "/" + rel, size), pre_buffer=True)
    md = pf.metadata; names = [md.row_group(0).column(i).path_in_schema for i in range(md.num_columns)]; si = names.index("source_id")
    cols = PROD[prod]["cols"]; parts = []
    for g in range(pf.num_row_groups):
        st = md.row_group(g).column(si).statistics
        sel = ids[(ids >= st.min) & (ids <= st.max)]
        if not len(sel): continue
        vs = pa.array(sel, pa.int64())
        s = pf.read_row_group(g, columns=["source_id"]).column(0)
        if not pc.any(pc.is_in(s, value_set=vs)).as_py(): continue
        t = pf.read_row_group(g, columns=cols); parts.append(t.filter(pc.is_in(t["source_id"], value_set=vs)))
    return pa.concat_tables(parts) if parts else None

def fetch_product(out, prod, listing, ids, workers):
    """ids: sorted np.int64. -> pa.Table (possibly empty) with all rows of those ids."""
    regs = set(listing); by_reg = {}
    for i in ids:
        r = region_of(i, regs)
        if r: by_reg.setdefault(r, []).append(i)
    jobs = [(rel, size, np.array(v, dtype=np.int64)) for r, v in by_reg.items() for rel, size in listing[r]]
    with cf.ThreadPoolExecutor(workers) as ex: res = list(ex.map(lambda j: read_file(prod, *j), jobs))
    res = [t for t in res if t is not None]
    if not res: return None
    t = pa.concat_tables(res); s_ = t["source_id"].to_numpy(); r_ = t["transit_id"].to_numpy(); order = np.lexsort((r_, s_)); s_, r_ = s_[order], r_[order]
    keep = np.ones(len(order), bool); keep[1:] = (s_[1:] != s_[:-1]) | (r_[1:] != r_[:-1])     # row groups can share a boundary source_id
    return t.take(pa.array(order[keep]))

def to_datalink_csv(t, path):
    """Arrow table -> CSV in DataLink style: list columns as '(a, b, c)' with NaN, bools as true/false (gpu_fit._arr parses these)."""
    cols = {}
    for n in t.column_names:
        c = t[n].combine_chunks()
        if pa.types.is_list(c.type):
            v = pc.cast(c.values, pa.string()); v = pc.fill_null(pc.replace_substring_regex(v, "^nan$", "NaN"), "NaN")
            j = pc.binary_join(pa.ListArray.from_arrays(c.offsets, v), ", ")
            cols[n] = pc.binary_join_element_wise(pa.scalar("("), j, pa.scalar(")"), "")
        else: cols[n] = c
    pacsv.write_csv(pa.table(cols), path)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="data"); ap.add_argument("--ids-from"); ap.add_argument("--ids", nargs="*", type=int)
    ap.add_argument("--shard", type=int, default=2000, help="targets per output shard (resume unit)"); ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--max-shards", type=int, default=0)
    o = ap.parse_args(); os.makedirs(f"{o.out}/epoch", exist_ok=True)
    ids = np.array(o.ids, dtype=np.int64) if o.ids else pd.read_csv(o.ids_from or f"{o.out}/targets.csv").source_id.astype("int64").values
    db = sqlite3.connect(f"{o.out}/state.sqlite", check_same_thread=False)
    db.execute("CREATE TABLE IF NOT EXISTS fetched(source_id INTEGER PRIMARY KEY, batch TEXT)"); db.execute("CREATE TABLE IF NOT EXISTS cdn_missing(source_id INTEGER PRIMARY KEY)")
    done = {r[0] for r in db.execute("SELECT source_id FROM fetched UNION SELECT source_id FROM cdn_missing")}
    todo = np.array(sorted(set(int(i) for i in ids) - done), dtype=np.int64)
    L = {p: load_listing(o.out, p) for p in PROD}
    print(f"{len(ids)} targets, {len(done)} already done, {len(todo)} to fetch (shard={o.shard}, workers={o.workers})", flush=True)
    t00 = time.time(); n_ok = n_miss = 0
    for k, b0 in enumerate(range(0, len(todo), o.shard)):
        if o.max_shards and k >= o.max_shards: break
        sid = todo[b0:b0 + o.shard]; t0 = time.time(); b_before = STATS["bytes"]; tag = f"b{int(sid[0])}_{int(time.time())}"
        A = fetch_product(o.out, "astro", L["astro"], sid, o.workers)
        have = np.unique(A["source_id"].to_numpy()) if A is not None else np.array([], dtype=np.int64)
        V = fetch_product(o.out, "rv", L["rv"], have, o.workers) if len(have) else None
        miss = np.setdiff1d(sid, have)
        if A is not None: to_datalink_csv(A, f"{o.out}/epoch/.tmp_astro_{tag}.csv")
        else: open(f"{o.out}/epoch/.tmp_astro_{tag}.csv", "w").write("source_id\n")
        if V is not None: to_datalink_csv(V, f"{o.out}/epoch/.tmp_rv_{tag}.csv")
        else: open(f"{o.out}/epoch/.tmp_rv_{tag}.csv", "w").write("source_id\n")
        os.replace(f"{o.out}/epoch/.tmp_rv_{tag}.csv", f"{o.out}/epoch/rv_{tag}.csv"); os.replace(f"{o.out}/epoch/.tmp_astro_{tag}.csv", f"{o.out}/epoch/astro_{tag}.csv")
        db.executemany("INSERT OR REPLACE INTO fetched VALUES (?,?)", [(int(i), tag) for i in have])
        db.executemany("INSERT OR REPLACE INTO cdn_missing VALUES (?)", [(int(i),) for i in miss]); db.commit()
        n_ok += len(have); n_miss += len(miss); el = time.time() - t00
        print(f"shard {k}: {len(have)} found, {len(miss)} not in golden sample, {(STATS['bytes'] - b_before) / 1e6:.0f} MB in {time.time() - t0:.1f}s | "
              f"total {n_ok + n_miss}/{len(todo)} ({STATS['bytes'] / 1e9:.1f} GB, {STATS['bytes'] / el / 1e6:.0f} MB/s avg)", flush=True)
    pd.Series([int(r[0]) for r in db.execute("SELECT source_id FROM cdn_missing ORDER BY 1")], name="source_id").to_csv(f"{o.out}/cdn_missing_ids.csv", index=False)

if __name__ == "__main__": main()
