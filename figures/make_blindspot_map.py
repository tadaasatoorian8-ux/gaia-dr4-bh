
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
plt.rcParams['font.family'] = 'Lato'
plt.rcParams['axes.unicode_minus'] = False
INK='#14213d'; MUTE='#5c677d'; BG='#ffffff'

import numpy as np, pandas as pd
from matplotlib.patches import Rectangle
d = pd.read_csv('/workspace/gaia-dr4-bh/bh_two_body_orbit.csv')
b = d[d.gaia_black_hole_name.notna()].copy()
b['n'] = b.gaia_black_hole_name.str.extract(r'(\d+)').astype(int); b = b.sort_values('n')
assert len(b)==26
fig = plt.figure(figsize=(14,9.6), dpi=220, facecolor=BG)
ax = fig.add_axes([0.075,0.20,0.90,0.60])
ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlim(1,25000); ax.set_ylim(1,60)
ax.axhspan(1,2.1,color='#cfe3f7',alpha=.8,lw=0,zorder=0)
ax.axhspan(2.3,5,color='#ffe3a3',alpha=.85,lw=0,zorder=0)
ax.axvspan(2000,12000,color='#c9f0d8',alpha=.75,lw=0,zorder=0)
ax.axvspan(12000,25000,color='#eef1f4',alpha=.9,lw=0,zorder=0)
ax.add_patch(Rectangle((1,2.5),2000-1,7.0-2.5,fill=False,hatch='///',edgecolor=(0.75,0.22,0.17,0.35),lw=0,zorder=1))
ax.add_patch(Rectangle((1,2.5),2000-1,7.0-2.5,fill=False,edgecolor='#c0392b',lw=1.4,ls='--',zorder=1))
ax.axvline(2000,color='#c0392b',ls='--',lw=2,zorder=2)
for y in (2.3,6.4): ax.axhline(y,color='#7f5539',ls=':',lw=1.3,zorder=1)
ax.errorbar(b.period,b.m2,yerr=[b.m2-b.m2_lower,b.m2_upper-b.m2],fmt='none',ecolor='#6d3fb5',elinewidth=1.2,alpha=.55,zorder=3)
rest = b[~b.n.isin([1,2,3])]
ax.scatter(rest.period,rest.m2,s=70,color='#6d3fb5',edgecolor='white',lw=1,zorder=4,label='Gaia DR4 dormant black holes (26)')
for n,c in ((1,'#e63946'),(2,'#f77f00'),(3,'#0a9396')):
    r = b[b.n==n].iloc[0]
    ax.scatter([r.period],[r.m2],s=190,color=c,edgecolor='white',lw=1.6,zorder=6)
off = {1:(-60,40),2:(-55,-62),3:(0,-62)}
for n in (1,2,3):
    r = b[b.n==n].iloc[0]
    ax.annotate(f'Gaia BH{n}\n{r.m2:.2f} M$_\\odot$,  P = {r.period:,.0f} d',(r.period,r.m2),xytext=off[n],textcoords='offset points',fontsize=11,fontweight='bold',color=INK,
                arrowprops=dict(arrowstyle='-',color=MUTE,lw=1),ha='center',zorder=7,bbox=dict(boxstyle='round,pad=0.25',fc='white',ec='none',alpha=.9))
Pb=7.4478966582
ax.plot([Pb,Pb],[2.09,2.71],color='#1d3557',lw=7,solid_capstyle='round',zorder=5)
ax.annotate('PSR J0514$-$4002E companion\n(Barr et al. 2024, NGC 1851 cluster)\n2.09$-$2.71 M$_\\odot$ (95%),  P$_b$ = 7.448 d',(Pb,2.2),xytext=(22,-64),textcoords='offset points',
            fontsize=10.5,color='#1d3557',arrowprops=dict(arrowstyle='-',color='#1d3557',lw=1),zorder=7,bbox=dict(boxstyle='round,pad=0.3',fc='white',ec='#1d3557',lw=.8))
ax.text(1.12,1.03,'NEUTRON-STAR REGIME  ($\\lesssim$2.1 M$_\\odot$)',fontsize=11,color='#2a5d8f',fontweight='bold',va='bottom')
ax.text(1.12,4.8,'LOWER MASS GAP  (2.3$-$5 M$_\\odot$)',fontsize=11.5,color='#8a5a00',fontweight='bold',va='top')
ax.text(1.12,6.8,'Shahaf+26: empty 2.5$-$7.0 M$_\\odot$ (dashed box)\nP < 2,000 d, < 2 kpc, MS primary 0.2$-$2.0 M$_\\odot$',fontsize=9.8,color='#c0392b',va='top',
        bbox=dict(boxstyle='round,pad=0.2',fc='white',ec='none',alpha=.8))
ax.text(1880,56,'Shahaf+26 wall: P < 2,000 d',fontsize=10,color='#c0392b',fontweight='bold',ha='right',va='top',rotation=90)
ax.text(24000,6.65,'Shui+26: empty 2.3$-$6.4 M$_\\odot$',fontsize=9.5,color='#7f5539',ha='right',va='bottom')
ax.text(2150,1.07,'scan grid 20$-$12,000 d',fontsize=10,color='#16794a',fontweight='bold',va='bottom')
ax.text(13000,1.07,'beyond\nscan grid',fontsize=9.5,color=MUTE,va='bottom')
ax.text(4900,1.025,'UNEXPLORED:  acceleration-only pool,  P $\\gtrsim$ 2,000 d  (+ poorly covered shorter orbits)',transform=ax.get_xaxis_transform(),fontsize=11.5,color='#16794a',fontweight='bold',ha='center',va='bottom') if False else None
ax.annotate('UNEXPLORED: acceleration-only pool\nP $\\gtrsim$ 2,000 d (+ poorly covered shorter orbits)',xy=(4900,1),xycoords=ax.get_xaxis_transform(),xytext=(4900,1.0),textcoords=ax.get_xaxis_transform(),
            fontsize=11.5,color='#16794a',fontweight='bold',ha='center',va='bottom')
ax.set_xlabel('Orbital period  P  (days, log scale)',fontsize=13,color=INK,labelpad=8)
ax.set_ylabel('Companion mass  M$_2$  (M$_\\odot$, log scale)',fontsize=13,color=INK,labelpad=8)
ax.set_xticks([1,10,100,1000,10000]); ax.set_xticklabels(['1','10','100','1,000','10,000'])
ax.set_yticks([1,2,3,5,10,20,50]); ax.set_yticklabels(['1','2','3','5','10','20','50'])
ax.minorticks_off(); ax.tick_params(labelsize=11,colors=MUTE)
for s in ('top','right'): ax.spines[s].set_visible(False)
ax.legend(loc='upper left',bbox_to_anchor=(0.005,0.99),fontsize=10.5,frameon=True,facecolor='white',edgecolor='#dddddd')
fig.text(0.075,0.945,'Where the Gaia DR4 black holes are, and where nobody has looked yet',fontsize=22,fontweight='bold',color=INK,ha='left')
fig.text(0.075,0.905,'All 26 published Gaia DR4 dormant black holes have M$_2$ > 5 M$_\\odot$. Catalogue-level studies find nothing in the 2.3$-$7 M$_\\odot$ mass gap, but they start from published orbits.\n'
         'Long-period "acceleration-only" stars have no published orbit, and a blind catalogue-wide joint epoch-astrometry + RV search of them is untested.',fontsize=11.5,color=MUTE,ha='left',va='top',linespacing=1.5)
fig.text(0.075,0.098,'STATUS: the full 307,203-star RTX 5070 Ti scan is in progress. No new black hole or mass-gap object has been found or is claimed here.',fontsize=12.5,fontweight='bold',color='#c0392b',ha='left')
fig.text(0.075,0.045,'Data: Gaia DR4 bh_two_body_orbit table (26 named black holes; error bars = tabulated m2_lower / m2_upper). PSR J0514$-$4002E: Barr et al. 2024, Science 383, 275 (arXiv:2401.09872).\n'
         'Shui et al. 2026 (arXiv:2612.15148); Shahaf et al. 2026 (arXiv:2612.15890); Gaia Collaboration DR4 black holes (arXiv:2612.04279).',fontsize=9,color=MUTE,ha='left',linespacing=1.5)
fig.savefig('/workspace/gaia-dr4-bh/figures/mass_gap_blindspot_map.png',dpi=220,facecolor=BG)
print('ok')
