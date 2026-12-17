import requests, io, pandas as pd, numpy as np
q="""select s.source_id,s.phot_g_mean_mag,p.astro_circ_freq,p.astro_circ_scanangle_freq_fap from gaiadr4.gaia_source s join gaiadr4.spurious_signal p on s.source_id=p.source_id
where 1=contains(point('ICRS',s.ra,s.dec),circle('ICRS',268.538453,-28.85766,0.15)) and s.phot_g_mean_mag between 14 and 17"""
t=requests.post("https://gea.esac.esa.int/tap-server/tap/sync",data=dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=q),timeout=90).text
d=pd.read_csv(io.StringIO(t)); d['P']=1/d.astro_circ_freq; d.to_csv('field_period_A2.csv',index=False)
near=abs(d.P/48.33-1)<0.03; sig=d.astro_circ_scanangle_freq_fap<-5
print('N',len(d),'near48 all %.2f%%'%(near.mean()*100),'strong',int(sig.sum()),'strong&near',int((sig&near).sum()))
s=d[sig]; print('strong near 42-51d:',int(((s.P>42)&(s.P<51)).sum()),'of',len(s))
print(s[abs(s.P/48.33-1)<0.03][['source_id','phot_g_mean_mag','P','astro_circ_scanangle_freq_fap']].to_string())
