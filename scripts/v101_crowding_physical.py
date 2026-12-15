#!/usr/bin/env python3
"""v1.0.1 crowding check, physical blend model for 4056610153216979328: one blend column
b(psi) = sum_j f_j w_j(psi) AL_j(psi) / (1 + sum_j f_j w_j(psi)) [mas], f_j = DR4 G-band flux ratio of neighbour j,
w_j = 1 inside the window (hard) or exp(-d_out/0.3 arcsec) (soft, PSF wings). Fitted with one free scale (expected <= 1),
and with the scale fixed at 1 (full naive photocentre pull). Includes the 3.45 and 3.59 arcsec neighbours."""
import sys, json, math, sqlite3, numpy as np, pandas as pd
sys.path.insert(0, "."); import gpu_fit as gf
sid = "4056610153216979328"
db = sqlite3.connect("file:interim_vet/final/state_final_20261214.sqlite?mode=ro", uri=True)
def wls(D, y, W):
    A = (D*W[:,None]).T@D; p = np.linalg.lstsq(A, (D*W[:,None]).T@y, rcond=None)[0]; r = y - D@p; return p, float(np.sum(W*r*r))
def orbit_cols(a, P, e, Tp):
    M = 2*np.pi*(a["t"]-Tp)/P; E = M.copy()
    for _ in range(60): E = E - (E - e*np.sin(E) - M)/(1 - e*np.cos(E))
    X = np.cos(E) - e; Y = np.sqrt(1-e*e)*np.sin(E); return np.c_[X*a["s"], Y*a["s"], X*a["c"], Y*a["c"]]
def a0_of(p):
    A, F, B, G = p[-4:]; u = (A*A+B*B+F*F+G*G)/2; v = A*G-B*F; return math.sqrt(u+math.sqrt(max(u*u-v*v,0)))
raw = pd.read_csv(f"candidates/epoch/astro_{sid}.csv"); a = gf.bin_astro(raw); W = a["sig"]**-2; N = len(a["t"])
nb = pd.read_csv(f"docs/v101_checks/neighbours_{sid}.csv", dtype={"source_id": str}); t0 = nb.iloc[0]; nb = nb.iloc[1:]; nb = nb[nb.sep <= 3.7]
G = float(t0.phot_g_mean_mag); hal, hac = 0.53, 1.06
num = {"hard": np.zeros(N), "soft": np.zeros(N)}; den = {"hard": np.ones(N), "soft": np.ones(N)}
for r in nb.itertuples():
    dra = (r.ra-t0.ra)*math.cos(math.radians(t0.dec))*3600; ddec = (r.dec-t0.dec)*3600
    al = dra*a["s"]+ddec*a["c"]; ac = -dra*a["c"]+ddec*a["s"]; f = 10**(-0.4*(r.phot_g_mean_mag-G))
    inside = (np.abs(al)<=hal)&(np.abs(ac)<=hac); dout = np.hypot(np.clip(np.abs(al)-hal,0,None), np.clip(np.abs(ac)-hac,0,None))
    for k, w in (("hard", inside.astype(float)), ("soft", np.exp(-dout/0.3))):
        num[k] += f*w*al*1000; den[k] += f*w
base = gf.base_design(a); P, e, Tp = db.execute("select P,e,Tp from results where source_id=?", (int(sid),)).fetchone(); O = orbit_cols(a, P, e, Tp)
out = {}
_, c5 = wls(base, a["w"], W); po, co = wls(np.c_[base, O], a["w"], W)
for k in ("hard", "soft"):
    b = num[k]/den[k]
    pb, c5b = wls(np.c_[base, b], a["w"], W); pob, cob = wls(np.c_[base, b, O], a["w"], W)
    # scale fixed at 1: subtract the full pull
    _, c5f = wls(base, a["w"]-b, W); pof, cof = wls(np.c_[base, O], a["w"]-b, W)
    Ps = np.exp(np.linspace(math.log(10), math.log(4000), 2500)); best = []
    for PP in Ps:
        best.append(min(wls(np.c_[base, b, orbit_cols(a, PP, ee, tp)], a["w"], W)[1] for ee in (0.0,0.3,0.5,0.7,0.9) for tp in np.linspace(0,PP,13)[:-1]))
    best = np.array(best); j = int(np.argmin(best)); far = np.abs(Ps/Ps[j]-1)>0.05; j2 = int(np.argmin(np.where(far,best,np.inf)))
    out[k] = dict(rms_pull_mas=round(float(np.sqrt(np.mean(b**2))),3), max_abs_pull_mas=round(float(np.max(np.abs(b))),3),
                  free_scale_blend_only=round(float(pb[5]),4), dchi2_blend_only=round(c5-c5b,1), free_scale_with_orbit=round(float(pob[5]),4),
                  dchi2_orbit_given_blend=round(c5b-cob,1), a0_with_blend=round(a0_of(pob),4),
                  scale1_chi2_5p=round(c5f,1), scale1_chi2_orbit=round(cof,1), scale1_a0=round(a0_of(pof),4),
                  scan_best_P=round(float(Ps[j]),2), scan_best_dchi2=round(c5b-float(best[j]),1), scan_second_P=round(float(Ps[j2]),2), scan_second_dchi2=round(c5b-float(best[j2]),1))
out["no_blend"] = dict(chi2_5p=round(c5,1), chi2_orbit=round(co,1), a0=round(a0_of(po),4), N_fov=N)
print(json.dumps(out, indent=1)); json.dump(out, open("docs/v101_checks/crowding_physical_4056.json","w"), indent=1)
