
import sys, json, numpy as np, pandas as pd
sys.path.insert(0,'/workspace/gaia-dr4-bh')
import gpu_fit as gf, torch
torch.set_num_threads(1)
D = pd.read_csv('/workspace/gaia-dr4-bh/validation_v2_full.csv')
out = {}
for nm, tag in (('Gaia BH1','GaiaBH1'),('Gaia BH3','GaiaBH3')):
    r = D[D.name==nm].iloc[0]
    ast = pd.read_csv(f'/workspace/gaia-dr4-bh/samples/{tag}_EPOCH_ASTROMETRY.csv')
    rvd = pd.read_csv(f'/workspace/gaia-dr4-bh/samples/{tag}_EPOCH_PARAMETERS_RVS_SINGLE.csv')
    a = gf.prewhiten(gf.bin_astro(ast)); rv = gf.clean_rv(rvd)
    th = [float(r.P), float(r.e), float(r.Tp)]
    o = gf.chi2_batch(a, rv, th, True, want_cov=False)
    pa = o['pa'][0]; pr = o['pr'][0]
    print(nm, 'N fov', len(a['t']), 'n rv', len(rv['t']), 'chi_a', o['chi_a'][0], 'chi_r', o['chi_r'][0], 'csv chi2_astro', r.chi2_astro, r.chi2_rv, 'P', th[0], 'e', th[1], 'Tp', th[2])
    # orbit-only along-scan signal
    D5 = gf.base_design(a)
    orb_cols = None
    w_orb = a['w'] - D5 @ pa[:5]
    # model on the data epochs
    import math
    t = torch.tensor(a['t']); P,e,Tp = th
    E = gf.kepler(2*math.pi*(t-Tp)/P, torch.tensor(e)).numpy()
    X = np.cos(E)-e; Y = np.sqrt(1-e*e)*np.sin(E)
    model_al = (pa[5]*X + pa[6]*Y)*a['s'] + (pa[7]*X + pa[8]*Y)*a['c']
    # smooth sky orbit
    Eg = np.linspace(0, 2*np.pi, 400); Xg = np.cos(Eg)-e; Yg = np.sqrt(1-e*e)*np.sin(Eg)
    dra = pa[5]*Xg+pa[6]*Yg; dde = pa[7]*Xg+pa[8]*Yg
    tg = Tp + P*(Eg - e*np.sin(Eg))/(2*np.pi)
    # RV model
    vm = np.average(rv['v'], weights=rv['sig']**-2)
    def rvmodel(tt):
        E_ = gf.kepler(2*math.pi*(torch.tensor(tt)-Tp)/P, torch.tensor(e)).numpy()
        den = 1-e*np.cos(E_)
        return vm + pr[0] + pr[1]*(-np.sin(E_)/den) + pr[2]*(np.sqrt(1-e*e)*np.cos(E_)/den)
    tt = np.linspace(min(a['t'].min(), rv['t'].min()), max(a['t'].max(), rv['t'].max()), 1500) if P>3000 else np.linspace(Tp, Tp+P, 800)
    out[nm] = dict(P=P, e=e, Tp=Tp, t=a['t'].tolist(), sig=a['sig'].tolist(), w=w_orb.tolist(), model=model_al.tolist(), psi=a['psi'].tolist(),
        rv_t=rv['t'].tolist(), rv_v=rv['v'].tolist(), rv_s=rv['sig'].tolist(), rv_model=rvmodel(rv['t']).tolist(),
        tt=tt.tolist(), rv_curve=rvmodel(tt).tolist(), dra=dra.tolist(), dde=dde.tolist(), tsky=tg.tolist(),
        chi_a=float(o['chi_a'][0]), chi_r=float(o['chi_r'][0]), N=len(a['t']), nrv=len(rv['t']), pa=pa.tolist(), pr=pr.tolist(), vm=float(vm),
        resid_rms=float(np.std(w_orb-model_al)), data_rms=float(np.std(w_orb)))
json.dump(out, open('/workspace/gaia-dr4-bh/figures/bh_fit_arrays.json','w'))
