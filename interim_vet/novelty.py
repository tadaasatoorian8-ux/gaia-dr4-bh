
import numpy as np, pandas as pd, json, time, warnings
warnings.filterwarnings("ignore")
import astropy.units as u
from astropy.coordinates import SkyCoord
C = pd.read_pickle("out/cands_stage1.pkl"); ids=[int(x) for x in C.source_id]
out={}
# Gaia DR3 archive TAP
from astroquery.utils.tap.core import TapPlus
g = TapPlus(url="https://gea.esac.esa.int/tap-server/tap")
idl=",".join(map(str,ids))
def q(sql):
    try: return g.launch_job(sql).get_results().to_pandas()
    except Exception as ex: print("TAP err", str(ex)[:200]); return pd.DataFrame()
gs = q(f"select source_id, ra, dec, phot_g_mean_mag, ruwe, non_single_star, radial_velocity, rv_amplitude_robust, rv_nb_transits from gaiadr3.gaia_source where source_id in ({idl})")
print("DR3 gaia_source matches", len(gs))
nss = q(f"select source_id, nss_solution_type, period, period_error, eccentricity, a_thiele_innes, significance, goodness_of_fit from gaiadr3.nss_two_body_orbit where source_id in ({idl})")
acc = q(f"select source_id, nss_solution_type, significance from gaiadr3.nss_acceleration_astro where source_id in ({idl})")
nls = q(f"select source_id, nss_solution_type from gaiadr3.nss_non_linear_spectro where source_id in ({idl})")
vim = q(f"select source_id, nss_solution_type from gaiadr3.nss_vim_fl where source_id in ({idl})")
for n,df in [("gs",gs),("nss",nss),("acc",acc),("nls",nls),("vim",vim)]: df.to_csv(f"out/dr3_{n}.csv", index=False); print(n, len(df))
# SIMBAD by identifier and by 5" cone
from astroquery.simbad import Simbad
S = Simbad(); 
try: S.add_votable_fields("otype","sp")
except Exception: pass
T = pd.read_csv("targets_subset_20261213_113517.csv", usecols=["source_id","ra","dec"]); T=T[T.source_id.isin(ids)].set_index("source_id")
sim={}
for sid in ids:
    rec={}
    try:
        r = S.query_object(f"Gaia DR3 {sid}")
        rec["by_id"] = None if r is None or len(r)==0 else {k:str(r[0][k]) for k in r.colnames if k.lower() in ("main_id","otype","sp_type","otype_s")}
    except Exception as ex: rec["by_id_err"]=str(ex)[:120]
    try:
        c = SkyCoord(T.loc[sid,"ra"]*u.deg, T.loc[sid,"dec"]*u.deg)
        r = S.query_region(c, radius=5*u.arcsec)
        rec["cone5"] = [] if r is None else [{k:str(row[k]) for k in r.colnames if k.lower() in ("main_id","otype","otype_s")} for row in r]
    except Exception as ex: rec["cone_err"]=str(ex)[:120]
    sim[sid]=rec; time.sleep(0.25)
json.dump(sim, open("out/simbad.json","w"), indent=1)
# VizieR: every catalog with an entry within 5"
from astroquery.vizier import Vizier
V = Vizier(columns=["*"], row_limit=5)
viz={}
for sid in ids:
    try:
        c = SkyCoord(T.loc[sid,"ra"]*u.deg, T.loc[sid,"dec"]*u.deg)
        res = V.query_region(c, radius=5*u.arcsec)
        viz[sid] = list(res.keys())
    except Exception as ex: viz[sid]=["ERR "+str(ex)[:100]]
    time.sleep(0.25)
json.dump({str(k):v for k,v in viz.items()}, open("out/vizier_catalogs.json","w"), indent=1)
print("done")
