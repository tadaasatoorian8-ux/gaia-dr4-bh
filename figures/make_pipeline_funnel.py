
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
plt.rcParams['font.family'] = 'Lato'
plt.rcParams['axes.unicode_minus'] = False
INK='#14213d'; MUTE='#5c677d'; BG='#ffffff'

from matplotlib.patches import FancyBboxPatch, Polygon

import textwrap
ST = {'done':('#1b9e5a','DONE'),'prog':('#e08a00','IN PROGRESS'),'ready':('#2b6cb0','BUILT + TESTED, NOT YET RUN AT SCALE'),'plan':('#8a94a6','PLANNED, NOT STARTED')}
stages = [
 ('1','353,872','Gaia DR4 acceleration catalogue','Stars whose sky motion is curved but have no published orbit: table nss_acceleration_astro, parallax > 0.5 mas, parallax / error > 5.','done','#e8f1fb'),
 ('2','307,203','Clean unsolved target pool','Removed 46,669 stars that already have an orbit, a multiple-star solution or a resolved-pair solution.','done','#e1ecf8'),
 ('3','224,756  +  82,447','Raw epoch data pull','224,756 bright stars (G < 16) from the ESA bulk Parquet CDN: download running now.\n82,447 faint stars (G >= 16) wait for ESA DataLink backfill: not fetched yet.','prog','#d8e6f5'),
 ('4','P = 20 - 12,000 d','Batched GPU orbit solver (RTX 5070 Ti)','Fits a Keplerian orbit to the raw epoch astrometry and radial velocities of each star together. Gaia BH1 refit in 3.7 s on the RTX 5070 Ti.','ready','#cfe0f2'),
 ('5','13 automated vetoes','False-positive filter (9 + 4)','Significance > 5 sigma and BIC gain > 10, parallax consistency, scan-angle / alias (with RV rescue), crowding, grid edge, spike, triple-star, RV and posterior-sampling checks; bootstrap stability >= 0.8; < 5% of mass draws above 1,000 Msun.\n91-star pilot: 0 survivors.','ready','#c6dbef'),
 ('6','Independent blind gate','External checks + blind rerun','2MASS / WISE / GALEX excess-light test, TESS / ZTF light curves, 3D dust, then a rerun by an outside person on a separate codebase. No outreach or claim before this passes.','plan','#bcd4ea'),
 ('7','Real mass','Telescope confirmation','High-resolution spectroscopy (Keck / VLT / FLWO) to measure the true dynamical mass of any survivor.','plan','#b2cde6'),
]
widths=[94,90,86,82,78,74,70]; gap=4.5
lay=[]
for i,st in enumerate(stages):
    wr=[]
    for p in st[3].split('\n'): wr+=textwrap.wrap(p,int(widths[i]*1.2))
    lay.append(wr)
Hs=[16.2+2.45*len(w) for w in lay]
total=24+sum(Hs)+gap*(len(stages)-1)+13
fig = plt.figure(figsize=(12,total*0.1), dpi=220, facecolor=BG)
ax = fig.add_axes([0,0,1,1]); ax.set_xlim(0,100); ax.set_ylim(0,total); ax.axis('off')
ax.text(3,total-3,'How the hunt works: from 353,872 stars to a confirmed mass-gap black hole',fontsize=21,fontweight='bold',color=INK,va='top')
ax.text(3,total-9.5,'Seven stages. Each can only remove stars or add evidence; nothing is claimed until the last two gates pass.',fontsize=12.2,color=MUTE,va='top')
y=total-19
for i,(n,big,title,desc,stt,col) in enumerate(stages):
    h=Hs[i]; w=widths[i]; x0=(100-w)/2; y0=y-h
    ax.add_patch(FancyBboxPatch((x0,y0),w,h,boxstyle='round,pad=0,rounding_size=2.2',fc=col,ec='white',lw=2,zorder=2))
    sc,slab=ST[stt]
    ax.add_patch(FancyBboxPatch((x0,y0),1.4,h,boxstyle='round,pad=0,rounding_size=0.6',fc=sc,ec='none',zorder=3))
    ax.text(x0+3.6,y-2.2,'STAGE '+n,fontsize=9.5,fontweight='bold',color=sc,va='top',zorder=4)
    ax.text(x0+3.6,y-5.6,big,fontsize=22,fontweight='bold',color=INK,va='top',zorder=4)
    ax.text(x0+w-2.2,y-2.2,slab,fontsize=8.6,fontweight='bold',color='white',ha='right',va='top',zorder=4,bbox=dict(boxstyle='round,pad=0.35',fc=sc,ec='none'))
    ax.text(x0+3.6,y-10.8,title,fontsize=14,fontweight='bold',color=INK,va='top',zorder=4)
    ax.text(x0+3.6,y-15.2,'\n'.join(lay[i]),fontsize=11.5,color='#2f3b52',va='top',linespacing=1.45,zorder=4)
    if i<len(stages)-1:
        ax.add_patch(Polygon([[50-3.2,y0-0.5],[50+3.2,y0-0.5],[50,y0-gap+0.6]],closed=True,fc='#9fb3c8',ec='none',zorder=1))
    y=y0-gap
ax.text(3,y+gap-2.5,'Box widths narrow for effect only; they are not drawn to scale.',fontsize=9,color=MUTE,va='top')
ax.text(3,y+gap-6.5,'STATUS: the full 307,203-star scan is in progress. No new black hole or mass-gap object has been found or is claimed.',fontsize=11.6,fontweight='bold',color='#c0392b',va='top')
ax.text(3,y+gap-10.8,'Source: paper/main.tex, vetting.py, gpu_fit.py, docs/blind_rerun_protocol.md (local gaia-dr4-bh repository); counts from the Stage 1 selection log.',fontsize=8.8,color=MUTE,va='top')
fig.savefig('/workspace/gaia-dr4-bh/figures/pipeline_funnel.png',dpi=220,facecolor=BG)
print('total',total,'end',y+gap-10.8)
