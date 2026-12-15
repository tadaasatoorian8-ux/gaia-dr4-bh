
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
plt.rcParams['font.family'] = 'Lato'
plt.rcParams['axes.unicode_minus'] = False
INK='#14213d'; MUTE='#5c677d'; BG='#ffffff'

import json, numpy as np
J = json.load(open('/workspace/gaia-dr4-bh/figures/bh_fit_arrays.json'))
def kep(M,e):
    M=np.mod(M,2*np.pi); E=np.where(e>0.8,np.pi,M+e*np.sin(M))
    for _ in range(60): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return E
def sky(j,tgrid):
    P,e,Tp=j['P'],j['e'],j['Tp']; pa=j['pa']; E=kep(2*np.pi*(np.asarray(tgrid)-Tp)/P,e)
    X=np.cos(E)-e; Y=np.sqrt(1-e*e)*np.sin(E); return pa[5]*X+pa[6]*Y, pa[7]*X+pa[8]*Y
fig = plt.figure(figsize=(15,11.2), dpi=220, facecolor=BG)
fig.text(0.04,0.965,'Proof of concept: our solver re-discovers Gaia BH1 and BH3 from raw DR4 epoch data',fontsize=21,fontweight='bold',color=INK)
fig.text(0.04,0.935,'Same inputs a blind search gets (per-transit along-scan astrometry + epoch radial velocities, no DPAC orbit used). Dots = Gaia data, orange = our fitted orbit.',fontsize=12,color=MUTE)
rows = [('Gaia BH1','#e63946',0.57,
   'Our fit (gpu_fit.py, RTX 5070 Ti):  P = 185.476 d,  M$_2$ = 10.56 M$_\\odot$  [9.20$-$12.75, 90%]   fit time 3.7 s\nPublished Gaia DR4 Table 1:  M$_2$ = 8.69 $\\pm$ 0.20 M$_\\odot$,  P = 185.425 d   (our M$_2$ interval does not contain 8.69; our P does bracket it)'),
        ('Gaia BH3','#0a9396',0.175,
   'Our fit (gpu_fit.py, RTX 5070 Ti):  P = 4,148 d [4,009$-$4,332, 90%],  M$_2$ = 31.98 M$_\\odot$  [30.94$-$33.07, 90%]\nPublished Gaia DR4 Table 1:  M$_2$ = 31.11 (+0.62/$-$0.60) M$_\\odot$,  P = 4,399.6 d   (published M$_2$ lies inside our interval; orbit not closed: Gaia saw about 45% of it)')]
for name,col,y0,txt in rows:
    j = J[name]; P,e,Tp = j['P'],j['e'],j['Tp']
    t=np.array(j['t']); closed = P < 1900
    fig.text(0.04,y0+0.315,name,fontsize=17,fontweight='bold',color=col)
    fig.text(0.04,y0+0.283,txt,fontsize=10.8,color=INK,linespacing=1.55,va='top')
    h=0.185; yb=y0+0.025
    a1=fig.add_axes([0.065,yb,0.27,h]); a2=fig.add_axes([0.42,yb,0.27,h]); a3=fig.add_axes([0.775,yb,0.2,h])
    # astrometry
    if closed: xd=((t-Tp)/P)%1.0; xl='Orbital phase'
    else: xd=2017.5+t/365.25; xl='Observation epoch (year)'
    w=np.array(j['w']); m=np.array(j['model']); s=np.array(j['sig'])
    a1.errorbar(xd,w,yerr=s,fmt='o',ms=4.5,color='#2b6cb0',ecolor='#9bbfe6',elinewidth=1,capsize=0,label='Gaia along-scan data (%d transits)'%j['N'],zorder=2)
    a1.plot(xd,m,'D',ms=4.2,color='#f28c28',mec='white',mew=.5,label='our orbit model',zorder=3)
    a1.set_xlabel(xl,fontsize=11,color=INK); a1.set_ylabel('Along-scan displacement (mas)',fontsize=11,color=INK)
    a1.set_title('Astrometric wobble (1D, along scan)',fontsize=12,fontweight='bold',color=INK,loc='left')
    a1.legend(fontsize=8.8,loc='upper center',bbox_to_anchor=(0.5,-0.2),ncol=2,frameon=False)
    # RV
    rt=np.array(j['rv_t']); rv=np.array(j['rv_v']); rs=np.array(j['rv_s'])
    if closed:
        a2.errorbar(((rt-Tp)/P)%1.0,rv,yerr=rs,fmt='o',ms=5,color='#2b6cb0',ecolor='#9bbfe6',label='Gaia RVS epoch RVs (%d)'%j['nrv'],zorder=2)
        tt=np.array(j['tt']); ph=((tt-Tp)/P)%1.0; o=np.argsort(ph); a2.plot(ph[o],np.array(j['rv_curve'])[o],color='#f28c28',lw=2.2,label='our orbit model',zorder=3)
        a2.set_xlabel('Orbital phase',fontsize=11,color=INK)
    else:
        a2.errorbar(2017.5+rt/365.25,rv,yerr=rs,fmt='o',ms=5,color='#2b6cb0',ecolor='#9bbfe6',label='Gaia RVS epoch RVs (%d)'%j['nrv'],zorder=2)
        a2.plot(2017.5+np.array(j['tt'])/365.25,j['rv_curve'],color='#f28c28',lw=2.2,label='our orbit model',zorder=3)
        a2.set_xlabel('Observation epoch (year)',fontsize=11,color=INK)
    a2.set_ylabel('Radial velocity (km/s)',fontsize=11,color=INK)
    a2.set_title('Radial-velocity curve',fontsize=12,fontweight='bold',color=INK,loc='left')
    a2.legend(fontsize=8.8,loc='upper center',bbox_to_anchor=(0.5,-0.2),ncol=2,frameon=False)
    # sky orbit
    ph=np.linspace(0,1,600); tf=Tp+ph*P; dra,dde=sky(j,tf)
    a3.plot(dra,dde,color='#f28c28',lw=1.8,zorder=2,label='full fitted orbit')
    tobs=np.linspace(t.min(),t.max(),1200) 
    if closed: tobs=t
    dro,deo=sky(j,tobs)
    if not closed: a3.plot(dro,deo,color='#b03a00',lw=4,zorder=3,label='arc Gaia observed')
    a3.plot(*sky(j,t),'o',ms=3.2,color='#2b6cb0',zorder=4,label='transit epochs (model)')
    a3.plot([0],[0],marker='*',ms=15,color='#14213d',zorder=5,label='barycentre (focus)')
    a3.set_aspect('equal'); a3.invert_xaxis()
    a3.set_xlabel('$\\Delta\\alpha^*$ (mas)',fontsize=11,color=INK); a3.set_ylabel('$\\Delta\\delta$ (mas)',fontsize=11,color=INK)
    a3.set_title('Orbit on the sky (visible star)',fontsize=12,fontweight='bold',color=INK,loc='left')
    a3.legend(fontsize=8.5,loc='upper center',bbox_to_anchor=(0.5,-0.32),ncol=2,frameon=False)
    for a in (a1,a2,a3):
        a.tick_params(labelsize=10,colors=MUTE); a.grid(alpha=.25)
        for sp in ('top','right'): a.spines[sp].set_visible(False)
fig.text(0.04,0.075,'STATUS: this is a validation on two known black holes. The full 307,203-star RTX 5070 Ti scan is in progress. No new black hole or mass-gap object is claimed.',fontsize=12.2,fontweight='bold',color='#c0392b')
fig.text(0.04,0.012,'Data: local Gaia DR4 EPOCH_ASTROMETRY + EPOCH_PARAMETERS_RVS_SINGLE for Gaia BH1 (4373465352415301632) and Gaia BH3 (4318465066420528000).\nBest-fit (P, e, Tp) from validation_v2_full.csv; curves re-evaluated with gpu_fit.chi2_batch\n'
   '(chi2_astro / chi2_RV: BH1 37.3 / 47.8 for 64 transits / 24 RVs; BH3 118.1 / 15.9 for 63 transits / 17 RVs). M$_2$ intervals: 5th$-$95th percentiles of the posterior (seed 0; M$_1$ = 1.00, 0.85 M$_\\odot$).\nPublished values: Gaia Collaboration DR4 (arXiv:2612.04279).',fontsize=8.6,color=MUTE,linespacing=1.5)
fig.savefig('/workspace/gaia-dr4-bh/figures/bh1_bh3_validation_proof.png',dpi=220,facecolor=BG)
print('ok')
