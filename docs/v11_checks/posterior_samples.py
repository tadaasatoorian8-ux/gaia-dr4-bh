import sys, numpy as np, pandas as pd, torch, inspect
sys.path.insert(0, '/workspace/gaia-dr4-bh'); import gpu_fit as gf
torch.set_num_threads(6)
A = pd.read_csv('/workspace/gaia-dr4-bh/candidates/epoch/astro_5953500012917549824.csv')
a = gf.prewhiten(gf.bin_astro(A))
print('n fov', len(a['t']), a['t'].min(), a['t'].max())
P0,e0,Tp0 = 143.9212672464218, 0.6145844012808862, 174.32868355830897
src = inspect.getsource(gf.posterior)
src = src.replace('def posterior(', 'def posterior_s(')
src = src.replace('    out["_a0"] = a0;', '    out["_th_idx"]=th[idx]; out["_dr"]=dr\n    out["_a0"] = a0;')
exec(src, gf.__dict__)
po = gf.__dict__['posterior_s'](a, None, (P0,e0,Tp0), plx_bias=-0.05413922230402647, M1=0.8912184, seed=5953500012917549824 % 2**31, ess_min=200)
print('ESS', po['ess'], 'P', [po[f'P_p{q}'] for q in (16,50,84)], 'e', [po[f'e_p{q}'] for q in (16,50,84)], 'M2', [po[f'M2_p{q}'] for q in (16,50,84)])
th=po['_th_idx']; dr=po['_dr']
a0, inc, w, O = gf.ti_to_campbell(dr[:,3], dr[:,1], dr[:,4], dr[:,2])
np.savez('posterior_samples_5953.npz', P=th[:,0], e=th[:,1], Tp=th[:,2], a0=a0, inc=inc, omega=w, Omega=O, plx=po['_plx'], t_fov=a['t'])
print('Tp pct', np.percentile(th[:,2],[16,50,84]))
print('omega pct', np.percentile(w%360,[16,50,84]))
