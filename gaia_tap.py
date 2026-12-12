"""Gaia ESA archive TAP + DataLink client. Anonymous by default; optional login for larger quotas.
Anonymous quotas (Dec 2026): 60 s per query, 50k rows, 50 IDs per DataLink call.
Authenticated: 120 min async, unlimited rows, 5000 IDs per DataLink call."""
import time, sys, requests
TAP = "https://gea.esac.esa.int/tap-server/tap"
DL = "https://gea.esac.esa.int/data-server/data"
S = requests.Session(); S.headers["User-Agent"] = "gaia-dr4-bh-search/0.2"
AUTH = {"on": False}

def login(user, password):
    for url in ("https://gea.esac.esa.int/tap-server/login", "https://gea.esac.esa.int/data-server/login"):
        r = S.post(url, data=dict(username=user, password=password), timeout=60)
        if r.status_code >= 400: raise RuntimeError(f"login failed at {url}: HTTP {r.status_code}")
    AUTH["on"] = True

def _retry(fn, tries=4):
    for k in range(tries):
        try: return fn()
        except Exception as e:
            if k == tries - 1: raise
            time.sleep(3 * (k + 1))

def sync(q, fmt="csv", timeout=120):
    def f():
        r = S.post(TAP + "/sync", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT=fmt, QUERY=q), timeout=timeout)
        r.raise_for_status(); return r.text
    return _retry(f)

def async_(q, fmt="csv", poll=3, maxwait=7200):
    r = S.post(TAP + "/async", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT=fmt, QUERY=q, PHASE="RUN"), allow_redirects=False, timeout=60)
    loc = r.headers.get("Location") or r.url; t0 = time.time()
    while True:
        ph = S.get(loc + "/phase", timeout=60).text.strip()
        if ph in ("COMPLETED", "ERROR", "ABORTED"): break
        if time.time() - t0 > maxwait: raise TimeoutError(loc)
        time.sleep(poll)
    if ph != "COMPLETED": raise RuntimeError(ph + ": " + S.get(loc, timeout=60).text[-1500:])
    return S.get(loc + "/results/result", timeout=600).text

def datalink(ids, retrieval_type, fmt="csv", structure="DATAMODEL_GAIA", out=None):
    """Returns one concatenated CSV for all IDs (verified for multi-ID calls)."""
    params = dict(RETRIEVAL_TYPE=retrieval_type, ID=",".join(str(i) for i in ids), RELEASE="Gaia DR4",
                  FORMAT=fmt, DATA_STRUCTURE=structure, VALID_DATA="false")
    def f():
        r = S.post(DL, data=params, timeout=900); r.raise_for_status(); return r
    r = _retry(f)
    if out: open(out, "wb").write(r.content)
    return r

if __name__ == "__main__":
    print(async_(sys.argv[1]) if len(sys.argv) > 2 and sys.argv[2] == "async" else sync(sys.argv[1]))
