import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from astropy.time import Time
from astropy.io import fits
from astropy.wcs import WCS
plt.rcParams.update({'font.size':9,'axes.labelsize':9,'legend.fontsize':7.5})
ref=Time(2017.5,format='jyear').jd
def day(s): return Time(s).jd-ref
Pb,eb,Tb=143.9212672464218,0.6145844012808862,174.32868355830897
wb=np.radians(208.8808869854011); Kb=71.1665
def kepler(M,e):
    E=M.copy()
    for _ in range(60): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return E
def shape(t,P,e,Tp,om):
    M=2*np.pi*(((t-Tp)/P)%1.0); E=kepler(M,e)
    nu=2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2))
    return np.cos(nu+om)+e*np.cos(om)

# ---------- Figure 1: RV prediction with visit windows ----------
W=[('V1','2027-04-01','2027-04-09'),('V2','2027-05-05','2027-05-13'),('V3','2027-06-04','2027-06-12'),('V4','2027-06-25','2027-07-03')]
t0=day('2027-03-15'); t1=day('2027-07-20')
tt=np.linspace(t0,t1,3000)
d=np.load('posterior_samples_5953.npz')
def K_of(a0,plx,P,e,inc): return 2*np.pi*(a0/plx)*1.495978707e8/(P*86400)/np.sqrt(1-e*e)*np.sin(np.radians(inc))
Ks=K_of(d['a0'],d['plx'],d['P'],d['e'],d['inc'])
rng=np.random.default_rng(3); sub=rng.choice(len(Ks),300,replace=False)
fig,ax=plt.subplots(figsize=(7.2,3.9))
curves1=[];curves2=[]
for i in sub:
    for s,L in ((0,curves1),(np.pi,curves2)):
        L.append(Ks[i]*shape(tt,d['P'][i],d['e'][i],d['Tp'][i],np.radians(d['omega'][i])+s))
curves1=np.array(curves1); curves2=np.array(curves2)
ax.fill_between(tt-t0,np.percentile(curves1,16,0),np.percentile(curves1,84,0),color='C0',alpha=0.18,lw=0,label='posterior 16-84%, astrometric $\\omega$')
ax.fill_between(tt-t0,np.percentile(curves2,16,0),np.percentile(curves2,84,0),color='C1',alpha=0.18,lw=0,label='posterior 16-84%, $\\omega+180^\\circ$')
ax.plot(tt-t0,Kb*shape(tt,Pb,eb,Tb,wb),color='C0',lw=1.6,label='best fit, astrometric $\\omega=209^\\circ$')
ax.plot(tt-t0,Kb*shape(tt,Pb,eb,Tb,wb+np.pi),color='C1',lw=1.6,ls='--',label='best fit, $\\omega+180^\\circ$ (unresolved)')
for n in (24,):
    tp=Tb+n*Pb
    ax.axvline(tp-t0,color='k',ls=':',lw=0.9)
    ax.text(tp-t0-1.5,118,'periastron Jun 8',fontsize=7.5,va='top',ha='right')
for k,a,b in W:
    ax.axvspan(day(a)-t0,day(b)+1-t0,color='0.6',alpha=0.35,lw=0)
    ax.text(0.5*(day(a)+day(b)+1)-t0,128,k,ha='center',fontsize=9,fontweight='bold')
# month ticks
ticks=[];labs=[]
for m in ['2027-04-01','2027-05-01','2027-06-01','2027-07-01']:
    ticks.append(day(m)-t0); labs.append(Time(m).datetime.strftime('%b %d'))
ax.set_xticks(ticks); ax.set_xticklabels(labs)
ax.set_xlim(0,t1-t0); ax.set_ylim(-135,135)
ax.axhline(0,color='0.5',lw=0.5)
ax.set_xlabel('Date (UT), 2027'); ax.set_ylabel(r'primary RV $-\ \gamma$ (km s$^{-1}$)')
ax.legend(loc='lower left',ncol=2,framealpha=0.9)
fig.tight_layout(); fig.savefig('fig1_rv_prediction.pdf'); fig.savefig('fig1_rv_prediction.png',dpi=150)

# ---------- Figure 2: orbit fit ----------
o=np.load('orbit_arrays_5953.npz')
fig,axs=plt.subplots(1,3,figsize=(7.4,2.9),gridspec_kw={'width_ratios':[1,1.25,1]})
ax=axs[0]
ax.plot(o['dra'],o['dde'],color='C0',lw=1)
# epoch positions on sky: reconstruct RA*/Dec offsets from AL = dra* sin psi + ddec cos psi -> not invertible per epoch; show sky orbit only
Ep=2*np.pi*((Tb-Tb)/Pb)
ax.plot(0,0,marker='+',color='k',ms=7)
ax.set_xlabel(r'$\Delta\alpha^*$ photocentre (mas)'); ax.set_ylabel(r'$\Delta\delta$ photocentre (mas)')
ax.set_aspect('equal'); ax.set_title('Photocentre orbit',fontsize=9)
ax=axs[1]
ph=((o['t']-Tb)/Pb)%1
ax.errorbar(ph,o['w'],yerr=o['sig'],fmt='o',ms=3,color='0.25',elinewidth=0.6,label='DR4 epoch (orbit part)')
k=np.argsort(ph)
ax.plot(ph[k],o['model'][k],'o',ms=3,mfc='none',mec='C3',label='orbit model')
ax.set_xlabel('orbital phase'); ax.set_ylabel('along-scan offset (mas)')
ax.legend(loc='upper right'); ax.set_title('51 field-of-view transits',fontsize=9)
ax=axs[2]
ax.errorbar(ph,o['w']-o['model'],yerr=o['sig'],fmt='o',ms=3,color='0.25',elinewidth=0.6)
ax.axhline(0,color='C3',lw=0.8)
ax.set_xlabel('orbital phase'); ax.set_ylabel('residual (mas)')
ax.set_title('rms %.2f mas'%np.std(o['w']-o['model']),fontsize=9)
fig.tight_layout(); fig.savefig('fig2_orbit_fit.pdf'); fig.savefig('fig2_orbit_fit.png',dpi=150)

# ---------- Figure 3: field ----------
h=fits.open('img/dss.fits')[0]; w=WCS(h.header)
fig=plt.figure(figsize=(4.6,4.4)); ax=fig.add_subplot(111,projection=w)
im=h.data.astype(float)
ax.imshow(im,origin='lower',cmap='gray_r',vmin=np.percentile(im,3),vmax=np.percentile(im,99.8))
from astropy.coordinates import SkyCoord
import astropy.units as u
stars=[('target',259.1732903530419,-43.789273795319,'$G=15.96$'),
       ('N1',259.17398043026265,-43.78891611027739,'N1: $2.21\prime\prime$, $G=15.63$'),
       ('N2',259.1728522504709,-43.78867235999045,'N2: $2.46\prime\prime$, $G=16.39$'),
       ('N3',259.1729788399321,-43.79006691981597,'N3: $2.96\prime\prime$, $G=16.08$')]
# propagate to plate epoch 1997.3
pm={'target':(-1.3900,-12.2717),'N1':(-6.9489,-1.6830),'N2':(2.9355,-0.9580),'N3':(6.7584,-6.8451)}
dt=1997.32-2016.0
pos={}
for nm,ra,dec,lab in stars:
    p_,m_=pm[nm]
    ra_e=ra+p_*dt/3.6e6/np.cos(np.radians(dec)); dec_e=dec+m_*dt/3.6e6
    pos[nm]=(ra_e,dec_e)
    x,y=w.world_to_pixel_values(ra_e,dec_e)
    col='C3' if nm=='target' else 'C0'
    ax.add_patch(plt.Circle((x,y),1.8/1.008,fill=False,ec=col,lw=1.0))
# IFU circle 1.2 arcsec diameter
x,y=w.world_to_pixel_values(*pos['target'])
ax.add_patch(plt.Circle((x,y),0.6/1.008,fill=False,ec='lime',lw=1.2,ls='-'))
ax.annotate('target',xy=(x+1.2,y-1.4),xytext=(x+9,y-12),color='C3',fontsize=8,arrowprops=dict(arrowstyle='-',color='C3',lw=0.7))
off={'N1':(3.0,-0.5),'N2':(-9,2.0),'N3':(-9,-3.0)}
for nm in ('N1','N2','N3'):
    x,y=w.world_to_pixel_values(*pos[nm]); dx,dy=off[nm]
    lab=[s[3] for s in stars if s[0]==nm][0]
    ax.text(x+dx,y+dy,lab,color='navy',fontsize=7.5,bbox=dict(fc='white',ec='none',alpha=0.75,pad=0.5))
ax.text(0.02,0.02,'green: GHOST SR IFU (1.2$\prime\prime$ diameter)',transform=ax.transAxes,color='green',fontsize=7.5,bbox=dict(fc='white',ec='none',alpha=0.8))
x,y=w.world_to_pixel_values(*pos['target']); ax.set_xlim(x-20,x+24); ax.set_ylim(y-20,y+20)
ax.set_xlabel('RA (ICRS)'); ax.set_ylabel('Dec (ICRS)')
ax.coords.grid(color='0.7',alpha=0.4,ls=':')
fig.tight_layout(); fig.savefig('fig3_field.pdf'); fig.savefig('fig3_field.png',dpi=150)
print('done')
