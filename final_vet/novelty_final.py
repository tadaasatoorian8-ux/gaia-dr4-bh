import sys, io, json, time, urllib.request, urllib.parse, pandas as pd
ids=[int(x) for x in open(sys.argv[1]).read().split()]; out=sys.argv[2]
G="https://gea.esac.esa.int/tap-server/tap/sync"; SIMS=["https://simbad.cds.unistra.fr/simbad/sim-tap/sync","https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"]
def tap(url,q,tries=3):
    for i in range(tries):
        try:
            d=urllib.parse.urlencode(dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=q)).encode()
            with urllib.request.urlopen(urllib.request.Request(url,data=d),timeout=120) as r: return pd.read_csv(io.StringIO(r.read().decode()),dtype={"source_id":str,"dr3_source_id":str})
        except Exception as ex: err=str(ex)[:150]; time.sleep(5)
    return "ERR "+err
L=",".join(map(str,ids)); res={str(i):{} for i in ids}
q4={"dr4_nss_two_body_orbit":"select source_id,solution_type,period,eccentricity,significance from gaiadr4.nss_two_body_orbit where source_id in (%s)",
    "dr4_nss_acceleration_astro":"select source_id,solution_type from gaiadr4.nss_acceleration_astro where source_id in (%s)",
    "dr4_nss_non_linear_spectro":"select source_id from gaiadr4.nss_non_linear_spectro where source_id in (%s)",
    "dr4_rvs_two_body_orbit":"select source_id,period from gaiadr4.rvs_two_body_orbit where source_id in (%s)",
    "dr4_nss_multiple_orbits":"select source_id from gaiadr4.nss_multiple_orbits where source_id in (%s)",
    "dr4_nss_masses":"select * from gaiadr4.nss_masses where source_id in (%s)",
    "dr4_bh_two_body_orbit":"select source_id,gaia_black_hole_name,period,m2,refute_reason from gaiadr4.bh_two_body_orbit where source_id in (%s)",
    "dr4_gaia_source":"select source_id,ra,dec,phot_g_mean_mag,bp_rp,ruwe,radial_velocity from gaiadr4.gaia_source where source_id in (%s)",
    "dr3_xmatch":"select source_id,dr3_source_id,angular_distance,magnitude_difference,probable_match from gaiadr4.dr3_neighbourhood where source_id in (%s)"}
tabs={}
for k,q in q4.items():
    df=tap(G,q%L); tabs[k]=df
    if isinstance(df,str): print(k,df); continue
    print(k,len(df))
    if k=="dr4_nss_masses": cols=[c for c in df.columns if c!="source_id"][:6]
    for _,r in df.iterrows():
        res[str(r.source_id)].setdefault(k,[]).append({c:(None if pd.isna(v) else (v if not hasattr(v,'item') else v.item())) for c,v in r.items() if c!="source_id"} if k not in("dr4_nss_masses",) else "present")
X=tabs["dr3_xmatch"]
if not isinstance(X,str) and len(X):
    X=X[X.probable_match==1] if "probable_match" in X and X.probable_match.notna().any() else X
    d3=",".join(str(x) for x in X.dr3_source_id.unique()); m=dict(zip(X.dr3_source_id.astype(str),X.source_id.astype(str)))
    for k,q in {"dr3_nss_two_body_orbit":"select source_id,nss_solution_type,period,eccentricity from gaiadr3.nss_two_body_orbit where source_id in (%s)",
                "dr3_nss_acceleration_astro":"select source_id,nss_solution_type from gaiadr3.nss_acceleration_astro where source_id in (%s)",
                "dr3_nss_non_linear_spectro":"select source_id,nss_solution_type from gaiadr3.nss_non_linear_spectro where source_id in (%s)",
                "dr3_vari_classifier":"select source_id,best_class_name from gaiadr3.vari_classifier_result where source_id in (%s)",
                "dr3_gaia_source":"select source_id,non_single_star,ruwe,rv_amplitude_robust,rv_nb_transits from gaiadr3.gaia_source where source_id in (%s)"}.items():
        df=tap(G,q%d3)
        if isinstance(df,str): print(k,df); continue
        print(k,len(df))
        for _,r in df.iterrows():
            s=m.get(str(r.source_id))
            if s is not None: res[str(s)].setdefault(k,[]).append({c:(None if pd.isna(v) else (v.item() if hasattr(v,'item') else v)) for c,v in r.items()})
    for _,r in X.iterrows(): res[str(r.source_id)]["dr3_id"]=str(int(r.dr3_source_id))
# SIMBAD by Gaia DR3 id and 5" cone
GS=tabs["dr4_gaia_source"]
for s in ids:
    rec=res[str(s)]; d3=rec.get("dr3_id")
    for url in SIMS:
        ok=True
        if d3:
            df=tap(url,"select b.main_id,b.otype,b.sp_type from ident i join basic b on b.oid=i.oidref where i.id='Gaia DR3 %s'"%d3,2)
            if isinstance(df,str): ok=False
            else: rec["simbad_id"]=df.to_dict("records")
        if ok and not isinstance(GS,str) and (GS.source_id==str(s)).any():
            r=GS[GS.source_id==str(s)].iloc[0]
            df=tap(url,"select main_id,otype,sp_type,DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',%f,%f))*3600 as sep from basic where CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',%f,%f,%f))=1"%(r.ra,r.dec,r.ra,r.dec,5/3600),2)
            if isinstance(df,str): ok=False
            else: rec["simbad_cone5"]=df.to_dict("records"); rec["G_dr4"]=float(r.phot_g_mean_mag); rec["ruwe_dr4"]=None if pd.isna(r.ruwe) else float(r.ruwe)
        if ok: rec["simbad_server"]=url.split("/")[2]; break
        rec["simbad_err_"+url.split("/")[2]]="failed"
json.dump(res,open(out,"w"),indent=1,default=str); print("done")
