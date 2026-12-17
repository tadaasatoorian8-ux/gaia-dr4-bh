import sys, json, math, numpy as np, pandas as pd
sys.path.insert(0,'/workspace/gaia-dr4-bh')
import gpu_fit as gf, torch
A = pd.read_csv('/workspace/gaia-dr4-bh/candidates/epoch/astro_5953500012917549824.csv')
a = gf.prewhiten(gf.bin_astro(A))
th=[143.9212672464218, 0.6145844012808862, 174.32868355830897]
o = gf.chi2_batch(a, None, th, False, want_cov=False)
pa=o['pa'][0]
D5=gf.base_design(a)
w_orb=a['w']-D5@pa[:5]
P,e,Tp=th
t=torch.tensor(a['t'])
E=gf.kepler(2*math.pi*(t-Tp)/P, torch.tensor(e)).numpy()
X=np.cos(E)-e; Y=np.sqrt(1-e*e)*np.sin(E)
model=(pa[5]*X+pa[6]*Y)*a['s']+(pa[7]*X+pa[8]*Y)*a['c']
Eg=np.linspace(0,2*np.pi,400); Xg=np.cos(Eg)-e; Yg=np.sqrt(1-e*e)*np.sin(Eg)
dra=pa[5]*Xg+pa[6]*Yg; dde=pa[7]*Xg+pa[8]*Yg
chi5=float(((a['w']/a['sig'])**2).sum())
print('N',len(a['t']),'chi2 orbit',o['chi_a'][0],'chi2 5p',chi5,'resid rms',np.std(w_orb-model),'data rms',np.std(w_orb))
np.savez('orbit_arrays_5953.npz',t=a['t'],sig=a['sig'],w=w_orb,model=model,psi=a['psi'],dra=dra,dde=dde,Eg=Eg)
