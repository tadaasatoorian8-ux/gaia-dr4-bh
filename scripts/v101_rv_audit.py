#!/usr/bin/env python3
"""v1.0.1 RV audit: recompute every RV-derived number for the 9 candidates from the stored final-DB fits
(interim_vet/final/state_final_20261214.sqlite) and the public epoch RVs (candidates/epoch/rv_<id>.csv).
K_pred = 2 pi a1 sin i / (P sqrt(1-e^2)), a1 = a0/plx_fit (AU), from the stored best fit.
K_obs  = RV semi-amplitude with P, e, Tp fixed to the stored fit and omega_RV, K, gamma free (same definition as gpu_fit.py K_obs).
K_fixed_shape = amplitude with the RV curve shape fixed to the astrometric omega (or omega+180), as in interim_vet/revet2.py (the v1.0.0 'K ratio').
For HD 18352 (466229424522231296) all 76 DR4 epoch RVs are flagged invalid; they are fitted separately and reported as caveated support only."""
import csv, json, math, sqlite3, numpy as np
REF = 2739.375
IDS = ["5721956474857982080","4056610153216979328","4104189869561306752","466229424522231296","5977135497163587712",
       "5854501021078538496","475814314053968768","5953500012917549824","3119591397430544512"]
db = sqlite3.connect("file:interim_vet/final/state_final_20261214.sqlite?mode=ro", uri=True); db.row_factory = sqlite3.Row
def kep(M, e):
    E = M.copy()
    for _ in range(80): E = E - (E - e*np.sin(E) - M)/(1 - e*np.cos(E))
    return E
def nu_of(t, P, e, Tp):
    E = kep(np.mod(2*np.pi*(t-Tp)/P, 2*np.pi), e)
    return 2*np.arctan2(np.sqrt(1+e)*np.sin(E/2), np.sqrt(1-e)*np.cos(E/2))
def free_fit(t, v, s, P, e, Tp):
    nu = nu_of(t, P, e, Tp); X = np.c_[np.ones_like(t), np.cos(nu)+e, -np.sin(nu)]; W = s**-2
    A = X.T@(X*W[:,None]); p = np.linalg.solve(A, X.T@(W*v)); chi = float(np.sum(W*(v-X@p)**2)); C = np.linalg.inv(A)
    # v = g + K cos w (cos nu + e) - K sin w sin nu
    K = math.hypot(p[1], p[2]); w = math.degrees(math.atan2(p[2], p[1])) % 360
    J = np.array([p[1]/K, p[2]/K]); Kerr = float(math.sqrt(J@C[1:,1:]@J))
    return K, Kerr, w, chi
def load(sid, valid_only):
    try: rows = list(csv.DictReader(open(f"candidates/epoch/rv_{sid}.csv")))
    except FileNotFoundError: return None
    t=[]; v=[]; s=[]
    for x in rows:
        try: tv=float(x["obs_time_rv"]); vv=float(x["radial_velocity"]); ss=float(x["radial_velocity_error"])
        except (ValueError, TypeError): continue
        if not (np.isfinite(vv) and np.isfinite(ss) and ss > 0): continue
        if valid_only and x["rv_validity_flag"].strip().lower() != "true": continue
        op = x.get("rv_outlier_probability", "")
        if op not in ("", "nan", "NaN") and float(op) > 0.5: continue
        t.append(tv-REF); v.append(vv); s.append(ss)
    return np.array(t), np.array(v), np.array(s), len(rows)
out = {}
for sid in IDS:
    r = dict(db.execute("select * from results where source_id=?", (int(sid),)).fetchone())
    P, e, Tp, a0, plx, inc, om = (r[k] for k in ("P","e","Tp","a0","plx_fit","inc","omega"))
    Kp = 2*math.pi*(a0/plx)*abs(math.sin(math.radians(inc)))/(P/365.25*math.sqrt(1-e*e))*4.740470446
    res = dict(K_pred_storedfit=round(Kp,2), db_K_obs=r["K_obs"], db_K_obs_err=r["K_obs_err"], db_omega_rv=r["omega_rv"], db_omega=om, db_n_rv=r["n_rv"])
    for label, vo in (("valid", True), ("all_flags", False)):
        L = load(sid, vo)
        if L is None: res[label] = None; continue
        t, v, s, nrows = L
        res["rv_file_rows"] = nrows
        if len(t) < 3: res[label] = dict(n=int(len(t))); continue
        W = s**-2; g = np.sum(W*v)/np.sum(W); chi0 = float(np.sum(W*(v-g)**2))
        K, Kerr, w, chi = free_fit(t, v, s, P, e, Tp)
        # fixed-shape projection (revet2 definition): shape at astrometric omega or omega+180, free K and gamma
        nu = nu_of(t, P, e, Tp); best = None
        for o in (om, om+180):
            sh = np.cos(nu+math.radians(o)) + e*math.cos(math.radians(o)); X = np.c_[np.ones_like(sh), sh]
            b = np.linalg.solve(X.T@(X*W[:,None]), X.T@(W*v)); mod = Kp*sh; gg = np.sum(W*(v-mod))/np.sum(W); cp = float(np.sum(W*(v-mod-gg)**2))
            if best is None or cp < best[0]: best = (cp, float(b[1]), o)
        d = dict(n=int(len(t)), chi2_const=round(chi0,1), K_obs=round(K,2), K_obs_err=round(Kerr,2), omega_rv=round(w,1),
                 omega_rv_minus_astro_mod180=round(abs(((w-om+90) % 180) - 90),1), chi2_free=round(chi,1), dof_free=int(len(t)-3),
                 dchi2_free_vs_const=round(chi0-chi,1), K_ratio_storedfit=round(K/Kp,3),
                 chi2_pred=round(best[0],1), dof_pred=int(len(t)-1), dchi2_pred_vs_const=round(chi0-best[0],1), K_fixed_shape=round(best[1],2), K_ratio_fixed_shape=round(best[1]/Kp,3))
        if sid == "466229424522231296" and not vo:
            Ps = np.exp(np.linspace(math.log(20), math.log(1000), 4000)); bc = []
            for PP in Ps:
                bc.append(min(free_fit(t, v, s, PP, e, tp)[3] for tp in np.linspace(0, PP, 25)[:-1]))
            bc = np.array(bc); j = int(np.argmin(bc)); 
            # second-best peak away from the best (outside +-5%)
            far = np.abs(Ps/Ps[j]-1) > 0.05; j2 = int(np.argmin(np.where(far, bc, np.inf)))
            d.update(scan_best_P=round(float(Ps[j]),2), scan_best_dchi2=round(chi0-float(bc[j]),1), scan_second_P=round(float(Ps[j2]),2), scan_second_dchi2=round(chi0-float(bc[j2]),1), scan_e_fixed=round(e,3))
        res[label] = d
    out[sid] = res
json.dump(out, open("docs/v101_checks/rv_audit.json","w"), indent=1)
for sid, v in out.items():
    print(sid, "Kpred", v["K_pred_storedfit"], "dbK", v["db_K_obs"] and round(v["db_K_obs"],2), "| valid:", v["valid"], "| all:", v["all_flags"] if sid=="466229424522231296" else "")
