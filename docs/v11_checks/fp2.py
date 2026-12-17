import requests, io, pandas as pd, numpy as np, sys
name,ra,dec,R,P,sid=sys.argv[1],float(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]),float(sys.argv[5]),int(sys.argv[6])
q=f"""select s.source_id,s.phot_g_mean_mag,p.astro_circ_freq,p.astro_circ_scanangle_freq_fap from gaiadr4.gaia_source s join gaiadr4.spurious_signal p on s.source_id=p.source_id
where 1=contains(point('ICRS',s.ra,s.dec),circle('ICRS',{ra},{dec},{R})) and s.phot_g_mean_mag between 14 and 17"""
t=requests.post("https://gea.esac.esa.int/tap-server/tap/sync",data=dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=q),timeout=100).text
d=pd.read_csv(io.StringIO(t)); d['P']=1/d.astro_circ_freq; d.to_csv(f'field_period_{name}.csv',index=False)
sig=d.astro_circ_scanangle_freq_fap<-5; s=d[sig]; near=abs(s.P/P-1)<0.03
exp=len(s)*0.06/np.log(3000/1.5)
print(name,'N',len(d),'strong',len(s),'strong within 3% of P',int(near.sum()),'expected(uniform logP)',round(exp,1),'| target FAP',float(d[d.source_id==sid].astro_circ_scanangle_freq_fap.iloc[0]) if (d.source_id==sid).any() else 'n/a','| strong 42-51d',int(((s.P>42)&(s.P<51)).sum()))
