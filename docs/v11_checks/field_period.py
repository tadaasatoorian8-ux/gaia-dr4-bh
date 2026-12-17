import sys; sys.path.insert(0,'/workspace/gaia-dr4-bh')
import gaia_tap as g, io, pandas as pd, numpy as np
for name,ra,dec,sid,P,R in [('A2',268.538453,-28.85766,4056610153216979328,48.33,0.12),('B5953',259.17329,-43.789279,5953500012917549824,143.9,0.4),('A1',126.517173,-15.958133,5721956474857982080,44.24,0.6)]:
    q=f"""select s.source_id,s.phot_g_mean_mag,p.astro_circ_freq,p.astro_circ_freq_fap,p.astro_circ_scanangle_freq_fap from gaiadr4.gaia_source s join gaiadr4.spurious_signal p on s.source_id=p.source_id
    where 1=contains(point('ICRS',s.ra,s.dec),circle('ICRS',{ra},{dec},{R})) and s.phot_g_mean_mag between 14 and 17.5"""
    d=pd.read_csv(io.StringIO(g.sync(q,timeout=200))); d['P']=1/d.astro_circ_freq
    d.to_csv(f'field_period_{name}.csv',index=False)
    near=(abs(d.P/P-1)<0.03)
    sig=d.astro_circ_scanangle_freq_fap<-5
    print(name,'N',len(d),'all near P %',round(near.mean()*100,2),'| strong N',int(sig.sum()),'strong & near P',int((sig&near).sum()),flush=True)
    s=d[sig]; h=np.histogram(np.log10(s.P),bins=np.linspace(0,3.5,36))
    top=np.argsort(h[0])[::-1][:5]; print('   top strong-period bins (d):',[(round(10**h[1][i],1),round(10**h[1][i+1],1),int(h[0][i])) for i in top],flush=True)
    print('   strong near P:', s[abs(s.P/P-1)<0.03][['source_id','phot_g_mean_mag','P','astro_circ_scanangle_freq_fap']].to_string(),flush=True)
