#!/usr/bin/env python3
"""Build candidates_v1.csv from the recorded vetting outputs (no new fitting).
Sources (all in this repo):
  interim_vet/out3/revet_<id>.json   per-star re-vet output (posterior quantiles, bootstrap, competing periods, RV test)
  interim_vet/final/stage3_merged.csv   Stage 3 merged table (final_status, RUWE, G, M1)
  interim_vet/final/targets.csv   (not in git; SHA-256 in DATA_MANIFEST.md) position, parallax, BP-RP
  interim_vet/final/state_final_20261214.sqlite   (not in git; SHA-256 in DATA_MANIFEST.md) final-DB fitted parallax plx_fit
  candidates/epoch/rv_<id>.csv   public epoch RVs, used for the RV status of stars without valid RVs
Every overlapping quantity is cross-checked; the script stops on a mismatch."""
import json, sys, csv, sqlite3
import pandas as pd

IDS = ["5721956474857982080", "4056610153216979328", "4104189869561306752", "466229424522231296", "5977135497163587712",
       "5854501021078538496", "475814314053968768", "5953500012917549824", "3119591397430544512"]
S3 = pd.read_csv("interim_vet/final/stage3_merged.csv", dtype={"source_id": str}).set_index("source_id")
T = {}
for ch in pd.read_csv("interim_vet/final/targets.csv", dtype={"source_id": str}, usecols=["source_id", "ra", "dec", "parallax", "parallax_error", "bp_rp", "ruwe", "phot_g_mean_mag"], chunksize=500000):
    ch = ch[ch.source_id.isin(IDS)]
    for _, r in ch.iterrows(): T[r.source_id] = r
assert set(T) == set(IDS), set(IDS) - set(T)
DB = sqlite3.connect("file:interim_vet/final/state_final_20261214.sqlite?mode=ro", uri=True)

# risk notes: taken from interim_vet/final/stage3_summary.md, interim_vet/out/novelty_survivors.md and interim_vet/out/revet_summary.md
NOTES = {
 "5721956474857982080": ("Top lead. No SIMBAD object within 5 arcsec; no DR3/DR4 two-body orbit. 42-51 d suspicious window but no alias peak match. No usable RVs (all 31 DR4 epoch RVs flagged invalid) and no archival spectra found.", "none found"),
 "4056610153216979328": ("Crowded bulge field (RA 268.5, Dec -28.9) blend risk. P 48.33 d lies in the 42-51 d suspicious window, 1.1 d from the 47.2 d alias peak. Bootstrap 92.5%. Fitted parallax 2.435 mas vs catalog 2.054 mas. No RVs.", "none found"),
 "4104189869561306752": ("Luminous-companion risk HIGH: M1 6.6 Msun giant could hide a 2.5 Msun A star. RV amplitude consistent with the astrometric orbit (K ratio 1.10); fit quality poor (chi2_pred 91.2 for 22 dof). The RVs do not show the companion is dark. Bootstrap margin thin (84.5%).", "TYC 5702-1285-1"),
 "466229424522231296": ("Luminous-companion risk HIGH: HD 18352 (B1V), M1 ~10 Msun; a 2.4-3.5 Msun main-sequence companion could be hidden in the glare. All 76 DR4 epoch RVs are flagged invalid.", "HD 18352"),
 "5977135497163587712": ("Luminous-companion risk HIGH: HD 154385 (B1Ib supergiant), M1 17.5 Msun from GSP-Phot; RV scatter 13 km/s vs 2 km/s errors suggests pulsation or extra stars. K_obs/K_pred 0.67 is near the 0.6 lower limit.", "HD 154385"),
 "5854501021078538496": ("Luminous-companion risk HIGH: HD 124314, a known multiple O-star system (M1 30 Msun from GSP-Phot). Not novel. High eccentricity (e 0.84); FP-budget doc section 3 reports unreliable M2 intervals at high e.", "HD 124314"),
 "475814314053968768": ("Evolved primary (M1 1.86 Msun); companion is more massive than the primary so it cannot be an unevolved main-sequence star. Weakest on posterior a0 sigma (5.5). RV amplitude consistent with the astrometric orbit (K ratio 1.31); fit quality poor (chi2_pred 691.7 for 45 dof). Posterior e (median 0.95, ESS 544) differs strongly from the best-fit e (0.68); the M2 interval comes from that high-e posterior, which the FP-budget doc (section 3) flags as unreliable. Weaker candidate: the best-fit orbit gives M2 about 1.26 Msun, below 2 Msun; the posterior mass M2 p16/p50/p84 of 2.59/3.57/4.98 Msun comes from a high-e posterior mode (e about 0.95, ESS 544).", "not checked in SIMBAD (Stage 3 star)"),
 "5953500012917549824": ("Faint (G 16.0) dwarf primary, M1 0.89 Msun; a 3 Msun main-sequence companion would be about 100x brighter than the primary, so it must be dark if real. Bootstrap exactly 80.0% (threshold), RUWE 1.48, no valid RVs (1 DR4 epoch RV, flagged invalid), P 143.9 d is 1.5% from 0.4 yr.", "not checked in SIMBAD (Stage 3 star)"),
 "3119591397430544512": ("M2 (2.4-4.1 Msun) is below the primary's 3.9 Msun and a main-sequence companion at p16 would carry about 7% of the primary's light, so light alone does not prove it dark. RV amplitude consistent with the astrometric orbit (K ratio 1.53, dchi2 vs constant 34.9); fit quality poor (chi2_pred 255.9 for 66 dof). Needs a spectrum. Posterior e (median 0.97, ESS 258) differs strongly from the best-fit e (0.67); the M2 interval comes from that high-e posterior. Weaker candidate: the best-fit orbit gives M2 about 1.14 Msun, below 2 Msun; the posterior mass M2 p16/p50/p84 of 2.42/3.20/4.09 Msun comes from a high-e posterior mode (e about 0.97, ESS 258).", "not checked in SIMBAD (Stage 3 star)"),
}
rows = []
for sid in IDS:
    j = json.load(open(f"interim_vet/out3/revet_{sid}.json"))
    s = S3.loc[sid]; t = T[sid]
    assert j["verdict"] == "SURVIVES" and s.final_status == "STRONG_LEAD", sid
    assert abs(j["P"] - s.P) < 1e-6 and abs(j["e"] - s.e) < 1e-6, sid
    assert abs(j["G"] - s.phot_g_mean_mag) < 1e-5 and abs(t.phot_g_mean_mag - j["G"]) < 1e-5, sid
    assert abs(j["ruwe"] - s.ruwe) < 1e-4 and abs(t.ruwe - j["ruwe"]) < 1e-4, sid
    assert abs(j["M1"] - s.M1) < 1e-5, sid
    M2 = j["M2"]; assert abs(M2[0] - s.M2_p16) < 1e-3 and abs(M2[1] - s.M2_p50) < 1e-3, sid
    assert abs(j["a0_signif_post"] - s.a0_signif_post) < 0.01, sid
    rv = j.get("rv")
    if rv: rvs = f"{rv['n']} RVs; K_obs/K_pred {rv['K_ratio']}; dchi2 vs constant {rv['dchi2']}; pass"
    else:
        try:
            rvd = pd.read_csv(f"candidates/epoch/rv_{sid}.csv")
            nflag = int((~rvd.rv_validity_flag.astype(bool)).sum()); reasons = sorted(set(int(x) for x in rvd.rv_invalid_reason))
            assert nflag == len(rvd) and len(rvd) > 0, sid
            rvs = (f"{len(rvd)} DR4 epoch RV{'s' if len(rvd) != 1 else ''}, {'all ' if len(rvd) != 1 else ''}flagged invalid"
                   + (f" (reason {reasons[0]})" if len(reasons) == 1 else "") + "; not tested")
        except FileNotFoundError:
            rvs = "no epoch RVs (not tested)"
    rows.append(dict(
        gaia_dr4_source_id=sid, ra_deg=round(float(t.ra), 6), dec_deg=round(float(t.dec), 6),
        G_mag=j["G"], bp_rp=round(float(t.bp_rp), 3), parallax_catalog_mas=round(float(t.parallax), 4), parallax_catalog_error_mas=round(float(t.parallax_error), 4), parallax_revet_fit_mas=round(j["plx"], 4), parallax_final_db_fit_mas=round(float(DB.execute("select plx_fit from results where source_id=?", (int(sid),)).fetchone()[0]), 4),
        ruwe=round(float(j["ruwe"]), 3), M1_Msun=round(float(j["M1"]), 3), M1_source=j["M1_src"], primary_evolved=bool(j["evolved"]),
        P_fit_d=round(j["P"], 3), e_fit=round(j["e"], 3), a0_fit_mas=round(j["a0"], 4), a0_sigma_fit=round(j["a0_signif_pt"], 2),
        P_post_p16_d=j["Ppost"][0], P_post_p50_d=j["Ppost"][1], P_post_p84_d=j["Ppost"][2],
        e_post_p16=j["epost"][0], e_post_p50=j["epost"][1], e_post_p84=j["epost"][2],
        a0_post_p16_mas=j["a0post"][0], a0_post_p50_mas=j["a0post"][1], a0_post_p84_mas=j["a0post"][2], a0_sigma_post=j["a0_signif_post"],
        M2_bestfit_Msun=round(float(j["M2_dark_pt"]), 2), M2_p16_Msun=M2[0], M2_p50_Msun=M2[1], M2_p84_Msun=M2[2], posterior_ess=round(j["ess"], 1),
        bootstrap_frac_within_5pct=j["boot_frac"], bootstrap_n=j["boot_n"], n_fov=j["n_fov"], t_span_d=round(j["t_span"], 1), n_rv=int(j["n_rv"]),
        rv_status=rvs, risk_notes=NOTES[sid][0], simbad_id=NOTES[sid][1], stage3_final_status=s.final_status))
out = pd.DataFrame(rows)
out.to_csv("candidates_v1.csv", index=False, quoting=csv.QUOTE_MINIMAL)
print(out[["gaia_dr4_source_id", "P_fit_d", "e_fit", "a0_fit_mas", "M2_p16_Msun", "M2_p50_Msun", "M2_p84_Msun", "a0_sigma_post", "bootstrap_frac_within_5pct", "rv_status"]].to_string())
