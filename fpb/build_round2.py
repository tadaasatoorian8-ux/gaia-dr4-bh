"""Assemble the round-2 blind bundle (blind_rerun_2/package). Every star gets a blinded 19-digit id in [7.0e18, 9.2e18) - above the largest
possible Gaia DR4 source_id (12*4^12*2^35 = 6.9e18), so no blinded id can be a real source. ra0/dec0 are blanked in the epoch files.
Sealed truth (blind id -> real source / category / injected orbit) goes to /workspace/gaia-dr4-bh-sealed/round2_truth.json."""
import os, sys, io, csv, json, glob, pickle, shutil, hashlib, secrets, numpy as np, pandas as pd
sys.path.insert(0, "/workspace/gaia-dr4-bh"); os.chdir("/workspace/gaia-dr4-bh")
import fetch_targets as FT
PKG = "blind_rerun_2/package"; SEALED = "/workspace/gaia-dr4-bh-sealed"; W = SEALED + "/round2_work"
shutil.rmtree(PKG, ignore_errors=True); os.makedirs(PKG + "/epoch")
rng = np.random.default_rng(secrets.randbits(63))
X = pickle.load(open(W + "/round2_inj_nulls.pkl", "rb")); TI = json.load(open(W + "/inj_truth_partial.json"))
MC = ["parallax","parallax_error","tentative_parallax_bias","acc_parallax","acc_parallax_error","phot_g_mean_mag","bp_rp","ruwe","ipd_frac_multi_peak","ipd_gof_harmonic_amplitude",
      "ipd_frac_odd_win","astro_scanangle_ampl35_over_error","mass_flame","mass_gspphot","ag_gspphot","evolstage_flame","logg_gspphot","teff_gspphot","c_eb","c_lpv","c_optpair"]
SURV = [5721956474857982080,4056610153216979328,4104189869561306752,466229424522231296,5977135497163587712,5854501021078538496,475814314053968768,5953500012917549824,3119591397430544512]
CTRL = {4373465352415301632: "Gaia BH1 (must be recovered)", 4318465066420528000: "Gaia BH3 (must be recovered)", 6907829587034411520: "Gaia-BHOI-123 (must be rejected)"}
T = pd.read_csv("interim_vet/final/targets.csv", dtype={"source_id": "int64"}).set_index("source_id")
CM = FT.fetch_meta(list(CTRL)).set_index("source_id")
CA = pd.concat([pd.read_csv(f, dtype={"source_id": "int64"}) for f in glob.glob("fpb/ctrldata/epoch/astro_*.csv")])
CR = pd.concat([pd.read_csv(f, dtype={"source_id": "int64"}) for f in glob.glob("fpb/ctrldata/epoch/rv_*.csv")])
stars = []   # (category, real_id or None, astro df, rv df or None, meta dict, truth extra)
for s, nm in CTRL.items():
    stars.append(("control", s, CA[CA.source_id == s], CR[CR.source_id == s] if (CR.source_id == s).any() else None, CM.loc[s].to_dict(), dict(name=nm)))
for s in SURV:
    fa, fr = f"interim_vet/out/astro_{s}.csv", f"interim_vet/out/rv_{s}.csv"
    stars.append(("survivor", s, pd.read_csv(fa, dtype={"source_id": "int64"}), pd.read_csv(fr, dtype={"source_id": "int64"}) if os.path.exists(fr) else None, T.loc[s].to_dict(), {}))
for n in X["nulls"]: stars.append(("null", n["sid"], n["astro"], n["rv"], n["meta"], dict(expected="no orbit: any PASS is a false positive")))
tmap = {t["tag"]: t for t in TI["entries"]}
for j in X["inj"]: stars.append(("injection", None, j["astro"], j["rv"], j["meta"], tmap[j["tag"]]))
used = set(); entries = []; meta_rows = []
def fmt_cell(v):
    if isinstance(v, (float, np.floating)): return "NaN" if not np.isfinite(v) else repr(float(v))
    if isinstance(v, (bool, np.bool_)): return "true" if v else "false"
    return str(v)
for cat, real, A, R, m, extra in stars:
    while True:
        bid = int(rng.integers(7_000_000_000_000_000_000, 9_200_000_000_000_000_000))
        if bid not in used: used.add(bid); break
    A = A.copy(); A["source_id"] = bid; A["ra0"] = np.nan; A["dec0"] = np.nan
    A.to_csv(f"{PKG}/epoch/astro_{bid}.csv", index=False, quoting=csv.QUOTE_NONNUMERIC if False else csv.QUOTE_MINIMAL, na_rep="NaN")
    if R is not None and len(R): R = R.copy(); R["source_id"] = bid; R["radial_velocity"] = [("NaN" if not np.isfinite(float(v)) else str(np.float32(v))) for v in R.radial_velocity.astype(float)]; R.to_csv(f"{PKG}/epoch/rv_{bid}.csv", index=False, na_rep="NaN")
    row = {"source_id": str(bid)}; row.update({c: m.get(c, np.nan) for c in MC}); meta_rows.append(row)
    e = dict(id=str(bid), category=cat, real_source_id=None if real is None else str(real)); e.update(extra); entries.append(e)
order = rng.permutation(len(entries)); entries = [entries[i] for i in order]
for i, e in enumerate(entries): e["list_position"] = i + 1
ids = [e["id"] for e in entries]
Mdf = pd.DataFrame(meta_rows).set_index("source_id").loc[ids]
for c in ("c_eb", "c_lpv", "c_optpair"): Mdf[c] = Mdf[c].fillna(False).astype(bool)
Mdf.to_csv(PKG + "/targets_meta.csv")
open(PKG + "/target_list.txt", "w").write("\n".join(ids) + "\n")
shutil.copy("crowd_calibration.csv", PKG + "/crowd_calibration.csv")
TT = dict(blind_rerun="blind-rerun-2", created="2026-12-14 (America/Los_Angeles)", injection_seed=TI["seed"], injector=TI["injector"],
          blinding="all ids blinded (values in [7.0e18, 9.2e18), not valid Gaia source_ids); ra0/dec0 blanked; list order shuffled",
          n=len(entries), counts=pd.Series([e["category"] for e in entries]).value_counts().to_dict(), entries=entries)
js = json.dumps(TT, indent=1, default=str); open(SEALED + "/round2_truth.json", "w").write(js)
h = hashlib.sha256(js.encode()).hexdigest(); open(SEALED + "/round2_truth.sha256", "w").write(f"{h}  round2_truth.json\n")
print("n", len(entries), TT["counts"], "truth sha256", h)
