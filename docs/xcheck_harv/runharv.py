
import os, sys, time, json, warnings
os.environ["JAX_ENABLE_X64"]="1"
import jax
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp, numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from xlib import *
from unxt import Q
import harv, numpyro.distributions as dist
import harv.models as hm
import harv.periodogram as hp
from harv import GaiaAstrometryData, GaiaAstrometryModel, StandardGaiaAstrometry, RejectionSampler, NumpyroSampler

def make_data(a, infl=1.0):
    return GaiaAstrometryData(time=Q(a['t'],"day"), al_position=Q(a['w'],"mas"), al_position_err=Q(a['sig']*infl,"mas"),
        scan_angle=Q(a['psi'],"rad"), parallax_factor=jnp.array(a['pf']), time_ref=Q(0.0,"day"))

def make_prior(plx, pmax, eprior, period=None):
    kw = {}
    if eprior == "flat": kw["eccentricity"] = dist.Uniform(0.0, 0.97)
    if period is not None: kw["period"] = period
    if period is None: kw["period_min"]=Q(10,"day"); kw["period_max"]=Q(pmax,"day")
    return StandardGaiaAstrometry().default_prior(sigma_a0=Q(20.,"AU"),
        sigma_parallax=Q(10.,"mas"), sigma_pos=Q(100.,"mas"), sigma_vtan=Q(100.,"km/s"), scale_parallax=Q(plx,"mas"), **kw)

def fourier_peaks(data, plx, pmax):
    fp = hm.FourierGaiaAstrometry(n_terms=2).default_prior(period_min=Q(10,"day"), period_max=Q(pmax,"day"), sigma_a0=Q(20.,"AU"),
        sigma_parallax=Q(10.,"mas"), sigma_pos=Q(100.,"mas"), sigma_pm=Q(200.,"mas/yr"), period_ref=Q(1.0,"yr"))
    res = hp.periodogram(data, prior=fp, period_min=Q(10,"day"), period_max=Q(pmax,"day"), samples_per_peak=8, n_terms=2,
                         prior_params=dict(parallax=Q(plx,"mas")))
    return res

def summarize(smp, w=None):
    pass
import math


def run_star(name, a, plx, M1, pmax=4000, eprior="halfnormal", n_prior=6_000_000, top_k=256, plx_bias=0.0, seed=0,
             n_warm=800, n_samp=1500, n_chains=4, log=print):
    t0=time.time(); key=jax.random.key(seed); out=dict(name=name, eprior=eprior, pmax=pmax)
    N=len(a['t']); model=GaiaAstrometryModel()
    data0=make_data(a)
    pg=fourier_peaks(data0,plx,pmax)
    dd=np.array(pg.delta_ln_likelihood); PP=np.array(1/pg.frequency.value); o=np.argsort(-dd)[:3]
    out["pgram_top"]=[(float(PP[i]),float(dd[i])) for i in o]
    ipr=hp.peak_period_prior(pg, height_drop=15., max_peaks=10, floor=0.2)
    prior_i=make_prior(plx,pmax,eprior,period=ipr)
    s1=RejectionSampler(prior_i, model, batch_size=20_000)
    rs=s1.run(data0,key=key,n_prior_samples=n_prior,top_k=top_k,return_evidence_stats=True,return_logprobs=True)
    log(name,"rej done",round(time.time()-t0,1))
    # BFGS refine each of the top-k to local MAPs under the *true* (log-uniform-P) prior
    s_true=NumpyroSampler(make_prior(plx,pmax,eprior), model)
    top=rs[:12]
    opt=s_true.optimize(top,data0,key=jax.random.key(seed+1),max_passes=4); jax.clear_caches()
    lp=np.array(opt.ln_posterior); P=np.array(opt['period'].value)
    ib=int(np.nanargmax(lp)); out["map_P"]=float(P[ib]); out["map_lnpost"]=float(lp[ib])
    # distinct modes: by period within 2%
    order=np.argsort(-lp); modes=[]
    for i in order:
        if not np.isfinite(lp[i]): continue
        if all(abs(P[i]/m[0]-1)>0.02 for m in modes): modes.append((float(P[i]),float(lp[i]),int(i)))
        if len(modes)>=6: break
    out["modes"]=[(m[0],m[1]-lp[ib]) for m in modes]
    # error inflation as in repo pipeline: s2 = max(1, chi2/(N-12))
    best=opt[ib:ib+1]
    chi2=float(np.array(best.chi2(data0,model))[0]); s2=max(1.0,chi2/max(N-12,1)); out["chi2_map"]=chi2; out["s2"]=s2; out["N"]=N
    data=make_data(a,infl=np.sqrt(s2))
    opt2=opt
    lp2=np.array(opt2.ln_posterior); P2=np.array(opt2['period'].value)
    # start chains from the best-lnpost optimum (main mode), jittered by refit from top few within 2% of the best period
    ib2=int(np.nanargmax(lp2)); Pbest=P2[ib2]
    ok=np.where(np.isfinite(lp2)&(np.abs(P2/Pbest-1)<0.02)&(lp2>lp2[ib2]-10))[0]
    ok=ok[np.argsort(-lp2[ok])][:n_chains]
    init=opt2[np.array(ok)]
    # pad to n_chains
    if len(ok)<n_chains: init=opt2[np.array(list(ok)+[ok[0]]*(n_chains-len(ok)))]
    mc=NumpyroSampler(make_prior(plx,pmax,eprior), model)
    post=mc.run(data,key=jax.random.key(seed+3),init_samples=init.wrap_angles(),num_chains=n_chains,num_warmup=n_warm,num_samples=n_samp,progress_bar=False,chain_method="parallel")
    log(name,"mcmc done",round(time.time()-t0,1), post.n_samples)
    out["time_s"]=time.time()-t0
    return out, post, data

def post_summary(post, M1, plx_bias=0.0, seed=0):
    rng=np.random.default_rng(seed)
    P=np.array(post['period'].value); e=np.array(post['eccentricity'].value)
    a0=np.array(post['semi_major_axis'].value); a0=np.abs(a0)
    plx=np.array(post['parallax'].value)-plx_bias
    inc=np.array(post['inclination'].value)
    unit_inc=str(post['inclination'].unit)
    if unit_inc.startswith('rad'): inc=np.rad2deg(inc)
    fM=(a0/np.clip(plx,1e-3,None))**3/(P/365.25)**2
    M1d=np.clip(rng.normal(M1,0.1*M1,len(P)),0.08,None); M2=m2_dark(fM,M1d)
    q=lambda x:[float(v) for v in np.nanpercentile(x,[16,50,84])]
    # harv's own mass function code (fixed M1) as a cross-check
    try:
        m2h=np.array(post.companion_mass(Q(M1,"Msun")).value)
    except Exception as ex: m2h=np.array([np.nan])
    d=dict(P=q(P),e=q(e),a0=q(a0),inc=q(inc),plx=q(plx),fM=q(fM),M2=q(M2),M2_harvfn_fixedM1=q(m2h),M2_p05=float(np.nanpercentile(M2,5)),
           frac_M2_ge2=float(np.mean(M2>=2)), frac_M2_ge2_3=float(np.mean(M2>=2.3)), n=len(P), inc_unit=unit_inc)
    # convergence: split chains
    try:
        nch=4; Pc=P.reshape(nch,-1)
        d["P_rhat"]=float(rhat(Pc)); d["e_rhat"]=float(rhat(e.reshape(nch,-1))); d["a0_rhat"]=float(rhat(a0.reshape(nch,-1)))
    except Exception as ex: d["rhat_err"]=str(ex)
    return d

def rhat(x):
    m,n=x.shape; h=n//2; x=np.concatenate([x[:,:h],x[:,h:2*h]],0); m,n=x.shape
    W=x.var(1,ddof=1).mean(); B=n*x.mean(1).var(ddof=1); v=(n-1)/n*W+B/n
    return math.sqrt(v/W)

