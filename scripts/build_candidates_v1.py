#!/usr/bin/env python3
"""Build candidates_v1.csv from the recorded vetting outputs and the v1.0.1 checks (no new orbit fitting).
Sources (all in this repo unless noted):
  interim_vet/out3/revet_<id>.json   per-star re-vet output (posterior quantiles, bootstrap, competing periods, RV gate)
  interim_vet/final/stage3_merged.csv   Stage 3 merged table (final_status, RUWE, G, M1)
  interim_vet/final/targets.csv   (not in git; SHA-256 in DATA_MANIFEST.md) position, parallax, BP-RP
  interim_vet/final/state_final_20261214.sqlite   (not in git; SHA-256 in DATA_MANIFEST.md) final-DB fit (plx_fit, K_obs, omega_rv)
  candidates/epoch/rv_<id>.csv   public epoch RVs
  docs/v101_checks/rv_audit.json   (scripts/v101_rv_audit.py) RV quantities recomputed from the stored fit and the epoch RVs
  docs/v101_checks/amrf_bias.json  (scripts/v101_amrf_bias.py) luminous-companion triage, primary-mass and BH1 bias checks
  docs/blind_rerun_2_results.md    independent (round-2) verdicts and M2 quantiles
  docs/xcheck_harv/results_all.json  harv independent-fitter cross-check (parallax-bias corrected), report docs/independent_fitter_xcheck.md
Every overlapping quantity is cross-checked; the script stops on a mismatch."""
import json, sys, csv, sqlite3, math
import pandas as pd

IDS = ["5721956474857982080", "4056610153216979328", "4104189869561306752", "466229424522231296", "5977135497163587712",
       "5854501021078538496", "475814314053968768", "5953500012917549824", "3119591397430544512"]
S3 = pd.read_csv("interim_vet/final/stage3_merged.csv", dtype={"source_id": str}).set_index("source_id")
T = {}
for ch in pd.read_csv("interim_vet/final/targets.csv", dtype={"source_id": str}, usecols=["source_id", "ra", "dec", "parallax", "parallax_error", "bp_rp", "ruwe", "phot_g_mean_mag"], chunksize=500000):
    ch = ch[ch.source_id.isin(IDS)]
    for _, r in ch.iterrows(): T[r.source_id] = r
assert set(T) == set(IDS), set(IDS) - set(T)
DB = sqlite3.connect("file:interim_vet/final/state_final_20261214.sqlite?mode=ro", uri=True); DB.row_factory = sqlite3.Row
RVA = json.load(open("docs/v101_checks/rv_audit.json"))
AMRF = json.load(open("docs/v101_checks/amrf_bias.json"))["stars"]
HARV = {x["name"]: x for x in json.load(open("docs/xcheck_harv/results_all.json"))}

# round-2 tiers (docs/blind_rerun_2_results.md)
TIER = {"5721956474857982080": "A", "4056610153216979328": "A", "4104189869561306752": "A", "466229424522231296": "A",
        "5854501021078538496": "B", "5953500012917549824": "B", "5977135497163587712": "B",
        "475814314053968768": "demoted", "3119591397430544512": "demoted"}
TIER_REASON = {
 "5721956474857982080": "passed round 2 unchanged", "4056610153216979328": "passed round 2 unchanged",
 "4104189869561306752": "passed round 2 unchanged", "466229424522231296": "passed round 2 unchanged",
 "5854501021078538496": "passed round 2 only after a post-hoc sampler swap; visual multiple (companion at 2.8 arcsec)",
 "5953500012917549824": "rejected in round 2 on bootstrap (0.78 < 0.80)",
 "5977135497163587712": "rejected in round 2 on posterior a0 sigma (3.40 < 5)",
 "475814314053968768": "rejected in round 2 on mass (independent M2 p16 1.13 Msun); likely neutron star or white dwarf if dark",
 "3119591397430544512": "rejected in round 2 on mass (independent M2 p16 1.04 Msun); likely neutron star or white dwarf if dark"}
INDEP = {  # independent round-2 M2 p16, p50, p84 (Msun); p50/p84 not reported for rejected stars
 "5721956474857982080": (9.50, 11.66, 15.55, "PASS"), "4056610153216979328": (3.18, 3.74, 4.49, "PASS"),
 "4104189869561306752": (2.15, 2.47, 2.84, "PASS"), "466229424522231296": (2.44, 2.89, 3.62, "PASS"),
 "5854501021078538496": (4.48, 5.13, 5.95, "PASS after sampler swap"), "475814314053968768": (1.13, None, None, "REJECT mass gate"),
 "3119591397430544512": (1.04, None, None, "REJECT mass gate"), "5953500012917549824": (3.10, None, None, "REJECT bootstrap 0.78"),
 "5977135497163587712": (6.93, None, None, "REJECT posterior a0 sigma 3.40")}

def rvtxt(sid):
    a = RVA[sid]; v = a.get("valid")
    if v and v.get("n", 0) >= 3:
        return (f"{v['n']} valid RVs; K_obs {a['db_K_obs']:.1f} +- {a['db_K_obs_err']:.1f} km/s vs K_pred {a['K_pred_storedfit']:.1f} km/s from the stored fit "
                f"(ratio {v['K_ratio_storedfit']:.2f}); omega_RV differs from the astrometric omega by {v['omega_rv_minus_astro_mod180']:.0f} deg; "
                f"orbit beats a constant by dchi2 {v['dchi2_free_vs_const']:.1f} (free omega_RV) and {v['dchi2_pred_vs_const']:.1f} with the astrometric RV curve "
                f"(chi2_pred {v['chi2_pred']:.1f} for {v['dof_pred']} dof); passed the RV gate")
    return None
NOTES = {
 "5721956474857982080": ("Top lead. No SIMBAD object within 5 arcsec; no DR3/DR4 two-body orbit; no DR4 source within 5 arcsec. P 44.24 d lies in the 42-51 d suspicious window but matches no alias peak. No usable RVs (all 31 DR4 epoch RVs flagged invalid) and no archival spectra found. A luminous main-sequence companion or main-sequence triple cannot reproduce the photocentre orbit (AMRF check).", "none found"),
 "4056610153216979328": ("Crowded bulge field (RA 268.5, Dec -28.9). P 48.33 d lies in the 42-51 d suspicious window, 1.1 d from the 47.2 d alias peak. Bootstrap 92.5%. Fitted parallax 2.435 mas vs catalog 2.054 mas. No RVs. BP-RP 1.67 (red; DR4 epoch errors may be underestimated for red stars). Crowding check: DR4 lists 2 faint neighbours (dG 4.6-5.0) at 0.63 and 0.86 arcsec that fall inside the Gaia window on 83% and 59% of transits, plus neighbours at 3.45 and 3.59 arcsec (the latter with its own acceleration solution) outside the window; a static-blend model of all 17 neighbours within 3.7 arcsec does not reproduce the orbit (orbit still preferred by dchi2 834-1134, best period 48.32 d, a0 0.84-0.89 vs 0.88 mas), and the full naive photocentre pull is excluded by the data; an unconstrained fit with one free coefficient per neighbour (17 parameters, unphysical coefficients) still prefers an orbit (dchi2 189) but no longer picks 48 d uniquely (34.1 d and 48.4 d within dchi2 8). An unresolved neighbour closer than about 0.6 arcsec is not tested. A luminous main-sequence companion or triple cannot reproduce the photocentre orbit (AMRF check).", "none found"),
 "4104189869561306752": ("Luminous-companion risk HIGH: M1 6.6 Msun B-type giant (Teff 15,000-17,500 K). AMRF check: a main-sequence companion of 3.4 Msun or more, about 2.8 mag fainter than the primary, or a main-sequence triple of 2.6 Msun or more, reproduces the photocentre orbit, so a luminous companion is not excluded. RV: K_obs/K_pred 1.49; a ratio above 1 is what a luminous companion diluting the photocentre orbit produces, but sin i, parallax or e errors also produce it. Bootstrap margin thin (84.5%). BH1-scaled M2 p16 1.79 Msun is below 2.", "TYC 5702-1285-1"),
 "466229424522231296": ("Luminous-companion risk HIGH: HD 18352 (B1V in SIMBAD; FLAME radius 10.8 Rsun, logg 3.36), M1 about 10 Msun. AMRF check: a 3.05 Msun main-sequence star 4.4 mag fainter (1.8% of the light) reproduces the photocentre orbit, so a fainter B or late-B companion is not excluded. All 76 DR4 epoch RVs are flagged invalid; a fit to these flagged RVs (caveat: flagged invalid) gives an orbit at the astrometric period with K about 1.23 times the predicted value (see RV column), independent support for the orbit but not for a dark companion. BH1-scaled M2 p16 1.95 Msun is below 2.", "HD 18352"),
 "5977135497163587712": ("Luminous-companion risk HIGH: HD 154385 (B1Ib supergiant), M1 17.5 Msun from GSP-Phot. RV scatter 13 km/s vs 2 km/s errors suggests pulsation or extra stars. The RV curve fitted with free omega_RV has K_obs/K_pred 1.53, but with the RV-curve shape fixed to the astrometric orbit the amplitude is only 0.63 of K_pred with chi2_pred 1225.7 for 41 dof, so the RV curve shape does not match the astrometric orbit well. AMRF check: a single main-sequence companion is excluded at the nominal values but allowed in 5 of 24 parameter combinations, and a main-sequence triple (inner pair of B stars, 10.5 Msun total, 2.9 mag fainter) reproduces the orbit.", "HD 154385"),
 "5854501021078538496": ("Luminous-companion risk HIGH: HD 124314, a known multiple O-star system (WDS 14150-6142, AB at 2.8 arcsec; O6V/O6IV; eRASS1 X-ray source; M1 30 Msun from GSP-Phot). Not novel. High eccentricity (e 0.84); FP-budget doc section 3 reports unreliable M2 intervals at high e. AMRF check: a 5.6 Msun main-sequence B star 4.7 mag fainter reproduces the photocentre orbit. DR4 also lists a neighbour at 0.23 arcsec (dG 6.1).", "HD 124314"),
 "475814314053968768": ("Demoted. Evolved primary (M1 1.86 Msun). Weakest on posterior a0 sigma (5.5). Posterior e (median 0.95, ESS 544) differs strongly from the best-fit e (0.68); the M2 interval comes from that high-e posterior, which the FP-budget doc (section 3) flags as unreliable. The best-fit orbit gives M2 about 1.26 Msun and the independent round-2 run gives M2 p16 1.13 Msun: if dark, more likely a neutron star or white dwarf. A luminous main-sequence companion cannot reproduce the orbit at the best fit (AMRF), but a triple can.", "not checked in SIMBAD (Stage 3 star)"),
 "5953500012917549824": ("Faint (G 16.0) dwarf primary, M1 0.89 Msun; a 3 Msun main-sequence companion would be far brighter than the primary, and the AMRF check excludes a luminous main-sequence companion or triple in all 24 parameter combinations. Bootstrap exactly 80.0% (threshold; round 2 got 0.78), RUWE 1.48, no valid RVs (1 DR4 epoch RV, flagged invalid), P 143.9 d is 1.5% from 0.4 yr. Three DR4 neighbours of similar brightness at 2.21 (dG -0.32), 2.46 and 2.96 arcsec, outside the Gaia window; a PSF-wing blend model does not reproduce the orbit (dchi2 of the orbit 479 with blend terms).", "not checked in SIMBAD (Stage 3 star)"),
 "3119591397430544512": ("Demoted. M2 (2.4-4.1 Msun posterior) is below the primary's 3.9 Msun. Posterior e (median 0.97, ESS 258) differs strongly from the best-fit e (0.67); the M2 interval comes from that high-e posterior. The best-fit orbit gives M2 about 1.14 Msun and the independent round-2 run gives M2 p16 1.04 Msun: if dark, more likely a neutron star or white dwarf. AMRF check: at the best fit a 1.17 Msun main-sequence companion reproduces the orbit, so a luminous companion is not excluded. Needs a spectrum.", "not checked in SIMBAD (Stage 3 star)"),
}
HARV_NOTE = {
 "5721956474857982080": "agree (all parameters within 0.3 sigma)", "4056610153216979328": "agree (all parameters within 0.3 sigma; largest offset e, 0.21 sigma)",
 "4104189869561306752": "marginal: M2 agrees, but period 1.5 sigma off and M2 p05 1.94", "466229424522231296": "agree",
 "5977135497163587712": "agree within 1 sigma; harv M2 lower (6.42 vs 8.23)",
 "5854501021078538496": "disagree: harv P 221.8 d, e 0.41, M2 3.34 vs ours 217.5, 0.84, 5.08",
 "475814314053968768": "disagree: harv M2 1.01, supporting demotion", "5953500012917549824": "agree",
 "3119591397430544512": "period agrees; harv M2 1.29, supporting demotion"}
rows = []
for sid in IDS:
    j = json.load(open(f"interim_vet/out3/revet_{sid}.json"))
    s = S3.loc[sid]; t = T[sid]; db = dict(DB.execute("select * from results where source_id=?", (int(sid),)).fetchone())
    assert j["verdict"] == "SURVIVES" and s.final_status == "STRONG_LEAD", sid
    assert abs(j["P"] - s.P) < 1e-6 and abs(j["e"] - s.e) < 1e-6, sid
    assert abs(j["G"] - s.phot_g_mean_mag) < 1e-5 and abs(t.phot_g_mean_mag - j["G"]) < 1e-5, sid
    assert abs(j["ruwe"] - s.ruwe) < 1e-4 and abs(t.ruwe - j["ruwe"]) < 1e-4, sid
    assert abs(j["M1"] - s.M1) < 1e-5, sid
    M2 = j["M2"]; assert abs(M2[0] - s.M2_p16) < 1e-3 and abs(M2[1] - s.M2_p50) < 1e-3, sid
    assert abs(j["a0_signif_post"] - s.a0_signif_post) < 0.01, sid
    ra = RVA[sid]; v = ra.get("valid")
    # cross-check: audit refit reproduces the stored-fit K_obs and omega_RV
    if db["K_obs"] is not None:
        assert abs(v["K_obs"] - db["K_obs"]) < 0.01 and abs(((v["omega_rv"] - db["omega_rv"] + 180) % 360) - 180) < 0.2, sid
        assert int(db["n_rv"]) == v["n"] == int(j["n_rv"]), sid
    rvs = rvtxt(sid)
    if rvs is None:
        try:
            rvd = pd.read_csv(f"candidates/epoch/rv_{sid}.csv")
            nflag = int((~rvd.rv_validity_flag.astype(bool)).sum()); reasons = sorted(set(int(x) for x in rvd.rv_invalid_reason))
            assert nflag == len(rvd) and len(rvd) > 0, sid
            rvs = (f"{len(rvd)} DR4 epoch RV{'s' if len(rvd) != 1 else ''}, {'all ' if len(rvd) != 1 else ''}flagged invalid"
                   + (f" (reason {reasons[0]})" if len(reasons) == 1 else "") + "; not used by the pipeline")
            fa = ra.get("all_flags")
            if sid == "466229424522231296":
                rvs += (f". Fit of the {fa['n']} flagged RVs (caveat: flagged invalid, median error {float(rvd.radial_velocity_error.median()):.1f} km/s): K {fa['K_obs']:.1f} +- {fa['K_obs_err']:.1f} km/s vs K_pred {ra['K_pred_storedfit']:.1f} "
                        f"(ratio {fa['K_ratio_storedfit']:.2f}), omega_RV within {fa['omega_rv_minus_astro_mod180']:.0f} deg of the astrometric omega, dchi2 vs constant {fa['dchi2_free_vs_const']:.1f} "
                        f"(chi2 {fa['chi2_free']:.1f} for {fa['dof_free']} dof); free-period scan (e fixed at {fa['scan_e_fixed']}) peaks at {fa['scan_best_P']:.1f} d "
                        f"(dchi2 {fa['scan_best_dchi2']:.1f}; next peak {fa['scan_second_P']:.1f} d, dchi2 {fa['scan_second_dchi2']:.1f}) vs astrometric P {db['P']:.3f} d")
        except FileNotFoundError:
            rvs = "no epoch RVs (not tested)"
    am = AMRF[sid]; ip = INDEP[sid]
    lum_ex = am["n_combinations_explained"]["single_MS"] == 0; tri_ex = am["n_combinations_explained"]["triple_MS"] == 0
    bh1 = am["M2_bh1corr_p16_p50_p84"]
    tier = TIER[sid]
    if tier == "A" and not (lum_ex and tri_ex and bh1[0] >= 2): tier2 = "B"
    else: tier2 = tier
    rows.append(dict(
        gaia_dr4_source_id=sid, tier=tier, tier_reason=TIER_REASON[sid], tier_after_v101_checks=tier2,
        ra_deg=round(float(t.ra), 6), dec_deg=round(float(t.dec), 6),
        G_mag=j["G"], bp_rp=round(float(t.bp_rp), 3), parallax_catalog_mas=round(float(t.parallax), 4), parallax_catalog_error_mas=round(float(t.parallax_error), 4), parallax_revet_fit_mas=round(j["plx"], 4), parallax_final_db_fit_mas=round(float(db["plx_fit"]), 4),
        ruwe=round(float(j["ruwe"]), 3), M1_Msun=round(float(j["M1"]), 3), M1_source=j["M1_src"], M1_adopted_sigma_frac=am["M1_adopted_sigma_frac"], primary_evolved=bool(j["evolved"]),
        P_fit_d=round(j["P"], 3), e_fit=round(j["e"], 3), a0_fit_mas=round(j["a0"], 4), a0_sigma_fit=round(j["a0_signif_pt"], 2),
        P_post_p16_d=j["Ppost"][0], P_post_p50_d=j["Ppost"][1], P_post_p84_d=j["Ppost"][2],
        e_post_p16=j["epost"][0], e_post_p50=j["epost"][1], e_post_p84=j["epost"][2],
        a0_post_p16_mas=j["a0post"][0], a0_post_p50_mas=j["a0post"][1], a0_post_p84_mas=j["a0post"][2], a0_sigma_post=j["a0_signif_post"],
        M2_bestfit_Msun=round(float(j["M2_dark_pt"]), 2), M2_p16_Msun=M2[0], M2_p50_Msun=M2[1], M2_p84_Msun=M2[2], posterior_ess=round(j["ess"], 1),
        M2_indep_p16_Msun=ip[0], M2_indep_p50_Msun=ip[1], M2_indep_p84_Msun=ip[2], round2_verdict=ip[3],
        M2_harv_p16_Msun=round(HARV[sid]["M2"][0], 2), M2_harv_p50_Msun=round(HARV[sid]["M2"][1], 2), M2_harv_p84_Msun=round(HARV[sid]["M2"][2], 2),
        M2_harv_p05_Msun=round(HARV[sid]["M2_p05"], 2), harv_P_p50_d=round(HARV[sid]["P"][1], 2), harv_e_p50=round(HARV[sid]["e"][1], 3),
        harv_agreement=HARV_NOTE[sid],
        M2_bh1scaled_p16_Msun=bh1[0], M2_bh1scaled_p50_Msun=bh1[1], M2_bh1scaled_p84_Msun=bh1[2],
        M2_at_M1_minus_sigma_Msun=am["M2_at_M1_minus_plus_sigma"][0], M2_at_M1_plus_sigma_Msun=am["M2_at_M1_minus_plus_sigma"][1],
        amrf_A=am["AMRF_A"], luminous_MS_companion_fits=f"{am['n_combinations_explained']['single_MS']}/{am['n_combinations']}", luminous_MS_triple_fits=f"{am['n_combinations_explained']['triple_MS']}/{am['n_combinations']}",
        bootstrap_frac_within_5pct=j["boot_frac"], bootstrap_n=j["boot_n"], n_fov=j["n_fov"], t_span_d=round(j["t_span"], 1), n_rv=int(j["n_rv"]),
        K_obs_kms=(round(db["K_obs"], 2) if db["K_obs"] is not None else None), K_obs_err_kms=(round(db["K_obs_err"], 2) if db["K_obs_err"] is not None else None),
        K_pred_kms=ra["K_pred_storedfit"], K_ratio=(v["K_ratio_storedfit"] if db["K_obs"] is not None else None),
        omega_rv_minus_astro_deg=(v["omega_rv_minus_astro_mod180"] if db["K_obs"] is not None else None),
        rv_dchi2_free_vs_const=(v["dchi2_free_vs_const"] if db["K_obs"] is not None else None),
        rv_chi2_pred=(v["chi2_pred"] if db["K_obs"] is not None else None), rv_dof_pred=(v["dof_pred"] if db["K_obs"] is not None else None),
        K_ratio_fixed_shape=(v["K_ratio_fixed_shape"] if db["K_obs"] is not None else None),
        rv_gate_K_ratio_v100=(j["rv"]["K_ratio"] if j.get("rv") else None),
        rv_status=rvs, risk_notes=NOTES[sid][0], simbad_id=NOTES[sid][1], stage3_final_status=s.final_status))
out = pd.DataFrame(rows)
for c in ["M2_indep_p50_Msun", "M2_indep_p84_Msun", "K_obs_kms", "K_obs_err_kms", "K_ratio", "omega_rv_minus_astro_deg", "rv_dchi2_free_vs_const", "rv_chi2_pred", "K_ratio_fixed_shape", "rv_gate_K_ratio_v100"]:
    out[c] = out[c].astype("Float64")
out["rv_dof_pred"] = out["rv_dof_pred"].astype("Int64")
out.to_csv("candidates_v1.csv", index=False, quoting=csv.QUOTE_MINIMAL)
print(out[["gaia_dr4_source_id", "tier", "tier_after_v101_checks", "M2_p50_Msun", "M2_indep_p50_Msun", "M2_bh1scaled_p16_Msun", "K_ratio", "luminous_MS_companion_fits", "luminous_MS_triple_fits"]].to_string())
