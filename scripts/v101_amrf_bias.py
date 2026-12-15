#!/usr/bin/env python3
"""v1.0.1 luminous-companion (AMRF) triage and mass-bias / primary-mass checks.
AMRF: Shahaf et al. 2019 (MNRAS 487, 5610) and 2023 (MNRAS 518, 2991): A = (a0/plx) M1^(-1/3) P_yr^(-2/3).
For a companion of mass M2 and G-band flux ratio beta = L2/(L1+L2): photocentre semi-major axis
alpha_model = a_rel (M2/(M1+M2) - beta), a_rel = (M1+M2)^(1/3) P_yr^(2/3) AU.
Adaptation for evolved / hot primaries (the 2019 class boundaries assume a main-sequence primary): beta uses the OBSERVED total
G-band luminosity of the system (G, catalog parallax, DR4 GSP-Phot A_G) and a main-sequence companion from the Pecaut & Mamajek
table (EEM_dwarf_UBVIJHK_colors_Teff.txt v2022.04.16; M_G, or M_V where M_G is not tabulated (O/B stars, G-V ~ 0)).
Scenarios: single MS companion of mass M2; MS triple (inner pair of two equal MS stars, total mass M2); dark companion.
A scenario explains the orbit if some M2 gives alpha_model >= alpha_obs with L2 < L_total.
Evaluated on a0 p16/p50/p84 x M1 (-sigma, 0, +sigma) x (raw, BH1-bias-corrected alpha)."""
import json, math, numpy as np, pandas as pd
d = pd.read_csv("candidates_v1.csv", dtype={"gaia_dr4_source_id": str}).set_index("gaia_dr4_source_id")
ap = pd.read_csv("docs/v101_checks/dr4_ap_xp_subset.csv", dtype={"source_id": str}).set_index("source_id")
# MS mass - M_G relation
rows = []
for line in open("docs/v101_checks/EEM_dwarf_UBVIJHK_colors_Teff.txt"):
    p = line.split()
    if len(p) == 32 and p[0].endswith("V") and not line.startswith("#") and p[0][0] in "OBAFGKM":
        try: m = float(p[-2]); Mv = float(p[7])
        except ValueError: continue
        MG = p[13]
        try: MG = float(MG)
        except ValueError: MG = Mv
        rows.append((m, MG))
    if line.startswith("#SpT") and rows: break
T = np.array(sorted(set(rows))); mass_tab, MG_tab = T[:,0], T[:,1]
# enforce monotonic (brighter with mass)

def L_ms(m):  # G-band luminosity relative to M_G=0
    m = np.clip(m, mass_tab.min(), mass_tab.max()); return 10**(-0.4*np.interp(np.log(m), np.log(mass_tab), MG_tab))
def m2_dark(alpha, M1, Pyr):
    f = alpha**3/Pyr**2; lo, hi = 1e-4, 1e4
    for _ in range(200):
        mid = math.sqrt(lo*hi)
        if mid**3/(M1+mid)**2 > f: hi = mid
        else: lo = mid
    return mid
def scen(alpha, M1, Pyr, Ltot):
    M2 = np.exp(np.linspace(math.log(0.08), math.log(59), 4000)); arel = (M1+M2)**(1/3)*Pyr**(2/3)
    out = {}
    for name, L2 in (("single_MS", L_ms(M2)), ("triple_MS", 2*L_ms(M2/2))):
        ok = L2 < Ltot; beta = np.where(ok, L2/Ltot, np.nan); am = arel*(M2/(M1+M2) - beta)
        am = np.where(ok, am, -np.inf); sol = np.where(am >= alpha)[0]
        out[name] = dict(alpha_max=round(float(np.max(am)),4), explains=bool(len(sol)),
                         M2_min=(round(float(M2[sol[0]]),2) if len(sol) else None), beta_at_M2_min=(round(float(beta[sol[0]]),4) if len(sol) else None),
                         dG_comp_minus_prim_at_M2_min=(round(float(-2.5*math.log10(beta[sol[0]]/(1-beta[sol[0]]))),2) if len(sol) else None))
    return out
IDS = list(d.index); res = {}
BH1 = 10.56/8.69
for sid in IDS:
    r = d.loc[sid]; a = ap.loc[sid]
    hot = float(a.teff_gspphot) > 10000
    M1 = float(r.M1_Msun); sM1 = 0.25 if hot else 0.10
    Pyr = r.P_fit_d/365.25; plx = r.parallax_revet_fit_mas
    MGtot = r.G_mag + 5*math.log10(r.parallax_catalog_mas/100) - float(a.ag_gspphot); Ltot = 10**(-0.4*MGtot)
    al = {k: r[f"a0_post_{k}_mas"]/plx for k in ("p16","p50","p84")}; al["bestfit"] = r.a0_fit_mas/plx
    A_obs = al["p50"]*M1**(-1/3)*Pyr**(-2/3)
    m2chk = m2_dark(al["p50"], M1, Pyr)
    grid = {}; expl_any = {"single_MS": False, "triple_MS": False}; n_expl = {"single_MS": 0, "triple_MS": 0}
    for ka, alpha in al.items():
        for km, m1 in (("M1-", M1*(1-sM1)), ("M1", M1), ("M1+", M1*(1+sM1))):
            for kb in ("raw", "bh1corr"):
                aa = alpha
                if kb == "bh1corr":
                    m2 = m2_dark(alpha, m1, Pyr)/BH1; aa = (m1+m2)**(1/3)*Pyr**(2/3)*m2/(m1+m2)
                s = scen(aa, m1, Pyr, Ltot); grid[f"{ka},{km},{kb}"] = s
                for n in expl_any: expl_any[n] |= s[n]["explains"]; n_expl[n] += int(s[n]["explains"])
    nom = grid["p50,M1,raw"]
    bf = grid["bestfit,M1,raw"]
    # primary-mass sensitivity of M2 (posterior a0 median)
    m2_lo = m2_dark(al["p50"], M1*(1-sM1), Pyr); m2_hi = m2_dark(al["p50"], M1*(1+sM1), Pyr)
    res[sid] = dict(hot_primary=hot, teff_gspphot=round(float(a.teff_gspphot)), M1=M1, M1_source=r.M1_source, M1_formal_lower_upper=[round(float(a.mass_flame_lower if r.M1_source=="flame" else a.mass_gspphot_lower),3), round(float(a.mass_flame_upper if r.M1_source=="flame" else a.mass_gspphot_upper),3)],
                    M1_adopted_sigma_frac=sM1, MG_total=round(MGtot,2), A_G=round(float(a.ag_gspphot),2), alpha_AU=round(al["p50"],4), AMRF_A=round(A_obs,4),
                    M2_dark_from_post_a0_median=round(m2chk,2), M2_p50_csv=float(r.M2_p50_Msun),
                    nominal=nom, bestfit_alpha=bf, explains_in_any_combination=expl_any, n_combinations_explained=n_expl, n_combinations=len(grid),
                    M2_at_M1_minus_plus_sigma=[round(m2_lo,2), round(m2_hi,2)],
                    M2_bh1corr_p16_p50_p84=[round(float(r[f"M2_{k}_Msun"])/BH1,2) for k in ("p16","p50","p84")], M2_bestfit_bh1corr=round(float(r.M2_bestfit_Msun)/BH1,2))
    print(sid, "hot" if hot else "", "A", round(A_obs,3), "MGtot", round(MGtot,2), "M2chk", round(m2chk,2), "vs", r.M2_p50_Msun, "| nominal single", nom["single_MS"], "| triple", nom["triple_MS"]["explains"], nom["triple_MS"]["M2_min"], "| any:", n_expl, "/", len(grid), "| bestfit single", bf["single_MS"]["explains"], bf["single_MS"]["M2_min"])
json.dump(dict(bh1_factor=round(BH1,4), stars=res), open("docs/v101_checks/amrf_bias.json","w"), indent=1)
