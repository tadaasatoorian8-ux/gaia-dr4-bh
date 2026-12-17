import requests, io, pandas as pd, numpy as np
q="""select s.source_id,s.phot_g_mean_mag,p.astro_circ_freq,p.astro_circ_scanangle_freq_fap from gaiadr4.gaia_source s join gaiadr4.spurious_signal p on s.source_id=p.source_id
where 1=contains(point('ICRS',s.ra,s.dec),circle('ICRS',259.17329,-43.789279,0.12)) and s.phot_g_mean_mag between 14.5 and 17"""
t=requests.post("https://gea.esac.esa.int/tap-server/tap/sync",data=dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=q),timeout=110).text
d=pd.read_csv(io.StringIO(t)); d['P']=1/d.astro_circ_freq; d.to_csv('field_period_B5953.csv',index=False)
s=d[d.astro_circ_scanangle_freq_fap<-5]
for P in (143.9,146.1):
    n=int((abs(s.P/P-1)<0.03).sum()); print('P',P,'N',len(d),'strong',len(s),'within3%',n,'expected',round(len(s)*0.06/np.log(2000),1))
print('5953 row', d[d.source_id==5953500012917549824][['P','astro_circ_scanangle_freq_fap']].to_string())
print(s[abs(s.P/145-1)<0.04][['source_id','phot_g_mean_mag','P','astro_circ_scanangle_freq_fap']].to_string())
