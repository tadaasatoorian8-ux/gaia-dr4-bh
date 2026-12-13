"""Gaia ESA archive TAP + DataLink client. Anonymous by default; optional login for larger quotas.
Anonymous quotas (Dec 2026): 60 s per query, 50k rows, 50 IDs per DataLink call.
Authenticated: 120 min async, unlimited rows, 5000 IDs per DataLink call."""
import time, sys, os, threading, random, requests
TAP = "https://gea.esac.esa.int/tap-server/tap"
DL = "https://gea.esac.esa.int/data-server/data"
_TLS = threading.local()
_CREDS = {"user": None, "password": None}
AUTH = {"on": False}

def _session(reset=False):
    s = getattr(_TLS, "s", None)
    if s is None or reset:
        if s is not None:
            try: s.close()
            except Exception: pass
        s = requests.Session()
        s.headers["User-Agent"] = "gaia-dr4-bh-search/0.2"
        if _CREDS["user"]:
            for url in ("https://gea.esac.esa.int/tap-server/login", "https://gea.esac.esa.int/data-server/login"):
                r = s.post(url, data=dict(username=_CREDS["user"], password=_CREDS["password"]), timeout=60)
                if r.status_code >= 400: raise RuntimeError(f"login failed at {url}: HTTP {r.status_code}")
        _TLS.s = s
    return s

def login(user, password):
    _CREDS["user"], _CREDS["password"] = user, password
    _session(reset=True)
    AUTH["on"] = True

def _retry(fn, tries=8):
    for k in range(tries):
        try: return fn(_session(reset=(k > 0)))
        except Exception as e:
            if k == tries - 1: raise
            time.sleep(min(60.0, 3.0 * (2 ** k)) + random.uniform(0.0, 2.0))

def sync(q, fmt="csv", timeout=120):
    def f(s):
        r = s.post(TAP + "/sync", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT=fmt, QUERY=q), timeout=timeout)
        r.raise_for_status(); return r.text
    return _retry(f)

def async_(q, fmt="csv", poll=3, maxwait=7200):
    s = _session()
    r = s.post(TAP + "/async", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT=fmt, QUERY=q, PHASE="RUN"), allow_redirects=False, timeout=60)
    loc = r.headers.get("Location") or r.url; t0 = time.time()
    while True:
        ph = s.get(loc + "/phase", timeout=60).text.strip()
        if ph in ("COMPLETED", "ERROR", "ABORTED"): break
        if time.time() - t0 > maxwait: raise TimeoutError(loc)
        time.sleep(poll)
    if ph != "COMPLETED": raise RuntimeError(ph + ": " + s.get(loc, timeout=60).text[-1500:])
    return s.get(loc + "/results/result", timeout=600).text

def datalink(ids, retrieval_type, fmt="csv", structure="DATAMODEL_GAIA", out=None):
    """Returns one concatenated CSV for all IDs (verified for multi-ID calls)."""
    params = dict(RETRIEVAL_TYPE=retrieval_type, ID=",".join(str(i) for i in ids), RELEASE="Gaia DR4",
                  FORMAT=fmt, DATA_STRUCTURE=structure, VALID_DATA="false")
    def f(s):
        r = s.post(DL, data=params, timeout=900); r.raise_for_status(); return r
    r = _retry(f)
    if out:
        tmp = f"{out}.tmp.{threading.get_ident()}"
        with open(tmp, "wb") as fp:
            fp.write(r.content)
        os.replace(tmp, out)
    return r

if __name__ == "__main__":
    print(async_(sys.argv[1]) if len(sys.argv) > 2 and sys.argv[2] == "async" else sync(sys.argv[1]))
