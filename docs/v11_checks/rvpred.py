import numpy as np
from astropy.time import Time
d=np.load('posterior_samples_5953.npz')
ref=Time(2017.5,format='jyear').jd
def kepler(M,e):
    E=M.copy()
    for _ in range(60): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return E
def shape(t,P,e,Tp,om):
    M=2*np.pi*((t-Tp)/P % 1.0); E=kepler(M,e)
    nu=2*np.arctan2(np.sqrt(1+e)*np.sin(E/2), np.sqrt(1-e)*np.cos(E/2))
    return np.cos(nu+om)+e*np.cos(om)
def K_of(a0,plx,P,e,inc):
    return 2*np.pi*(a0/plx)*1.495978707e8/(P*86400)/np.sqrt(1-e*e)*np.sin(np.radians(inc))
Ks=K_of(d['a0'],d['plx'],d['P'],d['e'],d['inc'])
print('K posterior pct', np.percentile(Ks,[5,16,50,84,95]))
from itertools import combinations
Pb,eb,Tb,wb=143.9212672464218,0.6145844012808862,174.32868355830897,np.radians(208.8808869854011)
def day(s): return Time(s).jd-ref
# nominal periastra in 2027
for n in range(23,26): print('periastron', n, Time(ref+Tb+n*Pb,format='jd').iso[:16])
def windows(starts, width):
    return [(day(s), day(s)+width) for s in starts]
def eval_windows(W, nsamp=400, seed=1, draws=None):
    rng=np.random.default_rng(seed)
    idx=np.arange(len(d['P'])) if draws is None else draws
    spreads=[];
    # sample visit times uniformly in windows, nsamp per posterior draw subset
    sub=rng.choice(idx, size=min(len(idx),1500), replace=False)
    for i in sub:
        for k in range(3):
            ts=np.array([rng.uniform(a,b) for a,b in W])
            for sgn in (0,np.pi):
                K=Ks[i]
                v=K*shape(ts,d['P'][i],d['e'][i],d['Tp'][i],np.radians(d['omega'][i])+sgn)
                spreads.append(v.max()-v.min())
    return np.array(spreads)
