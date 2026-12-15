#!/usr/bin/env python3
"""v1.0.1 crowding check: can scan-angle-dependent light from DR4 neighbours mimic the astrometric orbit?
For each neighbour j within 3.7 arcsec (DR4 gaia_source, docs/v101_checks/neighbours_<id>.csv) the along-scan (AL) offset of the
neighbour relative to the target is projected on every transit's scan angle psi. A neighbour inside the Gaia window
(AL half-width 0.53 arcsec for G<=16 (18 px), 0.35 arcsec for G>16 (12 px); AC half-width 1.06 arcsec) pulls the AL centroid by
kappa_j * AL_offset_j(psi); outside the window it does not (hard model) or does with weight exp(-d_out/0.3 arcsec) (soft model, PSF wings).
kappa_j are free linear coefficients. We compare: single star (5p), single star + blend columns, orbit (stored P,e,Tp), orbit + blend,
and a period scan with the blend columns included."""
import sys, json, math, sqlite3, numpy as np, pandas as pd
sys.path.insert(0, "."); import gpu_fit as gf
IDS = sys.argv[1:] or ["4056610153216979328", "5953500012917549824", "5854501021078538496"]
db = sqlite3.connect("file:interim_vet/final/state_final_20261214.sqlite?mode=ro", uri=True)
def wls(D, y, W):
    A = (D*W[:,None]).T@D; p = np.linalg.lstsq(A, (D*W[:,None]).T@y, rcond=None)[0]; r = y - D@p; return p, float(np.sum(W*r*r))
def orbit_cols(a, P, e, Tp):
    M = 2*np.pi*(a["t"]-Tp)/P; E = M.copy()
    for _ in range(60): E = E - (E - e*np.sin(E) - M)/(1 - e*np.cos(E))
    X = np.cos(E) - e; Y = np.sqrt(1-e*e)*np.sin(E)
    return np.c_[X*a["s"], Y*a["s"], X*a["c"], Y*a["c"]]
out = {}
for sid in IDS:
    raw = pd.read_csv(f"candidates/epoch/astro_{sid}.csv")
    nb = pd.read_csv(f"docs/v101_checks/neighbours_{sid}.csv", dtype={"source_id": str})
    t0 = nb.iloc[0]; assert t0.source_id == sid
    nb = nb.iloc[1:]; nb = nb[nb.sep <= 3.7].copy()
    a = gf.bin_astro(raw); N = len(a["t"]); W = a["sig"]**-2
    G = float(t0.phot_g_mean_mag); hal = 0.53 if G <= 16 else 0.35; hac = 1.06
    cols_h = []; cols_s = []; info = []
    for r in nb.itertuples():
        dra = (r.ra - t0.ra)*math.cos(math.radians(t0.dec))*3600; ddec = (r.dec - t0.dec)*3600
        al = dra*a["s"] + ddec*a["c"]; ac = -dra*a["c"] + ddec*a["s"]
        inside = (np.abs(al) <= hal) & (np.abs(ac) <= hac)
        dout = np.hypot(np.clip(np.abs(al)-hal, 0, None), np.clip(np.abs(ac)-hac, 0, None))
        f = 10**(-0.4*(r.phot_g_mean_mag - G))
        cols_h.append(np.where(inside, al*1000, 0.0)); cols_s.append(al*1000*np.exp(-dout/0.3))
        info.append(dict(source_id=r.source_id, sep=round(r.sep,3), dG=round(r.phot_g_mean_mag-G,2), flux_ratio=round(f,4), frac_transits_in_window=round(float(inside.mean()),3),
                         max_naive_shift_mas=round(f/(1+f)*r.sep*1000*float(inside.any()),2)))
    base = gf.base_design(a)
    row = db.execute("select P,e,Tp,a0,chi2_astro from results where source_id=?", (int(sid),)).fetchone(); P, e, Tp, a0db, chiadb = row
    O = orbit_cols(a, P, e, Tp)
    res = dict(N_fov=N, G=round(G,2), window_AL_halfwidth=hal, neighbours=info, raw_transits=len(raw),
               n_blended_flag=int(raw.blended.astype(str).str.lower().isin(["true","1"]).sum()), n_multipeak_flag=int(raw.multipeak.astype(str).str.lower().isin(["true","1"]).sum()))
    for label, B in (("hard", cols_h), ("soft", cols_s)):
        B = [b for b in B if np.any(b != 0)]
        Bm = np.array(B).T if B else np.zeros((N,0))
        _, c5 = wls(base, a["w"], W); _, c5b = wls(np.c_[base, Bm], a["w"], W)
        po, co = wls(np.c_[base, O], a["w"], W); pob, cob = wls(np.c_[base, Bm, O], a["w"], W)
        def a0_of(p):
            A_, B_, F_, G_ = p[-4:]  # columns: X*s, Y*s, X*c, Y*c  -> TI: A (X ra) , F (Y ra), B (X dec), G (Y dec)
            A, F, B2, G2 = A_, B_, F_, G_
            u = (A*A + B2*B2 + F*F + G2*G2)/2; v = A*G2 - B2*F
            return math.sqrt(u + math.sqrt(max(u*u - v*v, 0)))
        res[label] = dict(n_blend_cols=Bm.shape[1], chi2_5p=round(c5,1), chi2_5p_blend=round(c5b,1), dchi2_blend_only=round(c5-c5b,1),
                          chi2_orbit=round(co,1), chi2_orbit_blend=round(cob,1), dchi2_orbit_given_blend=round(c5b-cob,1), dchi2_orbit_no_blend=round(c5-co,1),
                          a0_orbit_mas=round(a0_of(po),4), a0_orbit_blend_mas=round(a0_of(pob),4), kappa=[round(float(k),5) for k in (pob[5:5+Bm.shape[1]] if Bm.shape[1] else [])])
        # period scan with blend columns
        if Bm.shape[1]:
            Ps = np.exp(np.linspace(math.log(10), math.log(4000), 2500)); best = []
            for PP in Ps:
                m = np.inf
                for ee in (0.0, 0.3, 0.5, 0.7, 0.9):
                    for tp in np.linspace(0, PP, 13)[:-1]:
                        _, cc = wls(np.c_[base, Bm, orbit_cols(a, PP, ee, tp)], a["w"], W); m = min(m, cc)
                best.append(m)
            best = np.array(best); j = int(np.argmin(best)); far = np.abs(Ps/Ps[j]-1) > 0.05; j2 = int(np.argmin(np.where(far, best, np.inf)))
            res[label].update(scan_best_P=round(float(Ps[j]),2), scan_best_dchi2_vs_5p_blend=round(c5b-float(best[j]),1), scan_second_P=round(float(Ps[j2]),2), scan_second_dchi2=round(c5b-float(best[j2]),1))
    res["stored_fit"] = dict(P=round(P,3), e=round(e,3), a0=round(a0db,4))
    out[sid] = res
    print(sid, json.dumps(res)[:1800]); sys.stdout.flush()
json.dump(out, open("docs/v101_checks/crowding.json", "w"), indent=1)
