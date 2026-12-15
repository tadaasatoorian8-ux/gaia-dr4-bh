"""Stand-alone Keplerian dark-companion injector (does NOT import any hunt code).
Adds the photocentre orbit of the visible star to centroid_pos_al CCD by CCD with each CCD's own scan angle and time,
and the primary's RV curve to radial_velocity. Conventions: t in days rel. J2017.5 (obs_time_tcb ns since J2010.0 minus 2739.375 d);
along-scan signal = (B X + G Y) sin(psi) + (A X + F Y) cos(psi) with X = cos E - e, Y = sqrt(1-e^2) sin E (Gaia DR4 / Halbwachs+2023 TI convention)."""
import numpy as np, pandas as pd
REF = 2739.375; NS_DAY = 86400e9; KMS = 4.740470446; G_AU3_MSUN_YR2 = 1.0
MS_M = np.array([0.10,0.15,0.20,0.30,0.40,0.50,0.60,0.70,0.80,0.90,1.00,1.10,1.20,1.40,1.60,1.80,2.00,2.20,2.50])
MS_G = np.array([13.9,12.6,11.6,10.4,9.4,8.5,7.6,6.8,6.0,5.3,4.7,4.3,3.9,3.1,2.5,2.0,1.5,1.1,0.6])

def primary_mass(m):
    for k in ("mass_flame", "mass_gspphot"):
        v = m.get(k)
        if v is not None and np.isfinite(v): return float(v), k
    plx = m["parallax"] - (m["tentative_parallax_bias"] if np.isfinite(m.get("tentative_parallax_bias", np.nan)) else 0.0)
    ag = m.get("ag_gspphot"); ag = ag if (ag is not None and np.isfinite(ag)) else 0.0
    MG = m["phot_g_mean_mag"] + 5*np.log10(max(plx, 1e-3)/100) - ag
    return float(np.interp(MG, MS_G[::-1], MS_M[::-1])), "MS_MG"

def ecc_anom(M, e):
    """Kepler's equation by Halley iteration to machine precision (independent of the hunt's Newton solver)."""
    M = np.mod(M, 2*np.pi); E = M + e*np.sin(M)/(1 - np.sin(M + e) + np.sin(M)) if e < 0.8 else np.full_like(M, np.pi)
    for _ in range(100):
        f = E - e*np.sin(E) - M; fp = 1 - e*np.cos(E); fpp = e*np.sin(E)
        dE = -f / (fp - 0.5*f*fpp/fp); E = E + dE
        if np.max(np.abs(dE)) < 1e-15: break
    return E

def thiele_innes(a, inc, om, Om):
    i, w, O = np.radians([inc, om, Om])
    A = a*( np.cos(w)*np.cos(O) - np.sin(w)*np.sin(O)*np.cos(i))
    B = a*( np.cos(w)*np.sin(O) + np.sin(w)*np.cos(O)*np.cos(i))
    F = a*(-np.sin(w)*np.cos(O) - np.cos(w)*np.sin(O)*np.cos(i))
    G = a*(-np.sin(w)*np.sin(O) + np.cos(w)*np.cos(O)*np.cos(i))
    return A, B, F, G

def orbit_params(m, P, e, M2, rng):
    M1, src = primary_mass(m)
    plx = float(m["parallax"] - (m["tentative_parallax_bias"] if np.isfinite(m.get("tentative_parallax_bias", np.nan)) else 0.0))
    inc = float(np.degrees(np.arccos(rng.uniform(-1, 1)))); om = float(rng.uniform(0, 360)); Om = float(rng.uniform(0, 180)); Tp = float(rng.uniform(-P/2, P/2))
    Pyr = P/365.25; a_rel = (Pyr**2*(M1+M2))**(1/3); a1 = a_rel*M2/(M1+M2); a0 = a1*plx
    A, B, F, G = thiele_innes(a0, inc, om, Om)
    K = 2*np.pi*a1*np.sin(np.radians(inc))/(Pyr*np.sqrt(1-e*e))*KMS
    return dict(P_d=float(P), e=float(e), M2_Msun=float(M2), M1_Msun=M1, M1_src=src, plx_corr_mas=plx, inc_deg=inc, omega_deg=om, Omega_deg=Om,
                Tp_d_relJ2017p5=Tp, a0_mas=float(a0), a1_AU=float(a1), fM_Msun=float(M2**3/(M1+M2)**2), K_kms=float(K), TI_A=A, TI_B=B, TI_F=F, TI_G=G)

def _parse(s):
    s = str(s).strip()
    return np.array([float(x) if x.strip().lower() not in ("nan", "") else np.nan for x in s[1:-1].split(",")]) if s.startswith("(") else None
def _fmt(v): return "(" + ", ".join("NaN" if not np.isfinite(x) else repr(float(x)) for x in v) + ")"

def inject_astro(A, p, new_id):
    A = A.copy(); A["source_id"] = new_id; out = []
    for t_s, w_s, psi_s in zip(A.obs_time_tcb, A.centroid_pos_al, A.scan_pos_angle):
        t = _parse(t_s); w = _parse(w_s); psi = np.radians(_parse(psi_s))
        n = len(w); t = np.resize(t, n); psi = np.resize(psi, n)
        td = t/NS_DAY - REF; E = ecc_anom(2*np.pi*(np.nan_to_num(td) - p["Tp_d_relJ2017p5"])/p["P_d"], p["e"])
        X = np.cos(E) - p["e"]; Y = np.sqrt(1 - p["e"]**2)*np.sin(E)
        dw = (p["TI_B"]*X + p["TI_G"]*Y)*np.sin(psi) + (p["TI_A"]*X + p["TI_F"]*Y)*np.cos(psi)
        out.append(_fmt(w + dw))
    A["centroid_pos_al"] = out; return A

def inject_rv(R, p, new_id):
    if R is None or len(R) == 0: return None
    R = R.copy(); R["source_id"] = new_id
    t = R.obs_time_rv.astype(float).values - REF; e = p["e"]; om = np.radians(p["omega_deg"])
    E = ecc_anom(2*np.pi*(np.nan_to_num(t) - p["Tp_d_relJ2017p5"])/p["P_d"], e)
    nu = 2*np.arctan2(np.sqrt(1+e)*np.sin(E/2), np.sqrt(1-e)*np.cos(E/2))
    R["radial_velocity"] = R.radial_velocity.astype(float).values + p["K_kms"]*(np.cos(nu+om) + e*np.cos(om))
    return R
