"""Round 3 (PAP Amendment 2, A2.3): LE members over HTTPS, same processing as r2_download_cmip6.py."""
from pathlib import Path
import sys, time, shutil, warnings, numpy as np, pandas as pd, xarray as xr
from concurrent.futures import ThreadPoolExecutor
warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "raw" / "cmip6_le"; OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(ROOT / "analysis"))
import importlib.util
WIN = {"historical": (1950, 2014), "ssp245": (2015, 2070), "ssp585": (2015, 2070)}
P = pd.read_csv(ROOT / "data/feasibility/r3_le_plan.csv")
def url(z): return z.replace("gs://cmip6/", "https://storage.googleapis.com/cmip6/")
def open_(z): return xr.open_zarr(url(z), consolidated=True, use_cftime=True)
def tsel(ds, e):
    y = np.array([t.year for t in ds.time.values]); a, b = WIN[e]
    return ds.isel(time=np.where((y >= a) & (y <= b))[0])
def latlon(ds):
    for a, b in [("lat", "lon"), ("latitude", "longitude")]:
        if a in ds.coords or a in ds: return a, b
    raise KeyError(list(ds.coords))
def nino(da, ds):
    la, lo = latlon(ds)
    sub = da.sel({la: slice(-5, 5)}) if ds[la][0] < ds[la][-1] else da.sel({la: slice(5, -5)})
    sub = sub.where((sub[lo] % 360 >= 190) & (sub[lo] % 360 <= 240), drop=True)
    w = np.cos(np.deg2rad(sub[la])); return sub.weighted(w).mean((la, lo))
def job(key):
    m, mem, e = key
    f = OUT / f"{m}_{mem}_{e}.nc"
    if f.exists(): return None
    old = ROOT / "data/raw/cmip6" / f"{m}_{e}.nc"
    if m == "MIROC-ES2L" and mem == "r2i1p1f2" and old.exists():
        shutil.copy2(old, f); return dict(model=m, member=mem, exp=e, secs=0, saved_MB=round(f.stat().st_size/1e6, 2), est_transfer_GB=0.0, note="copied from round 2")
    t0 = time.time(); g = P[(P.model == m) & (P.member == mem) & (P.exp == e)]
    zp = g[g["var"] == "pr"].iloc[0]; zt = g[g["var"] == "ts"].iloc[0]
    for attempt in range(3):
        try:
            d = tsel(open_(zp.zstore), e); la, lo = latlon(d)
            p = d.pr.assign_coords({lo: ((d[lo] + 180) % 360) - 180}).sortby(lo)
            p = p.sel({lo: slice(-20, 30)}); p = p.sel({la: slice(5, 25)}) if p[la][0] < p[la][-1] else p.sel({la: slice(25, 5)})
            p = (p * 86400).astype("float32").load(); p.attrs["units"] = "mm/day"
            dt = tsel(open_(zt.zstore), e); n34 = nino(dt.ts, dt).astype("float32").load()
            o = xr.Dataset({"pr": p.rename({la: "lat", lo: "lon"}) if la != "lat" else p, "nino34_ts": n34.drop_vars([c for c in n34.coords if c != "time"], errors="ignore")})
            o.attrs.update(model=m, member=mem, experiment=e, pr_store=zp.zstore, ts_store=zt.zstore)
            tmp = f.with_suffix(".tmp"); o.to_netcdf(tmp); tmp.rename(f); break
        except Exception as ex:
            if attempt == 2: return dict(model=m, member=mem, exp=e, error=str(ex)[:120])
            time.sleep(5)
    return dict(model=m, member=mem, exp=e, secs=round(time.time()-t0), saved_MB=round(f.stat().st_size/1e6, 2), est_transfer_GB=round((zp.need+zt.need)/1e9, 3))
keys = sorted(set(zip(P.model, P.member, P.exp)))
log = []
with ThreadPoolExecutor(6) as ex:
    for r in ex.map(job, keys):
        if r: log.append(r); print(r, flush=True)
if log:
    L = pd.DataFrame(log); p = OUT / "download_log.csv"; L.to_csv(p, mode="a", header=not p.exists(), index=False)
    print("est transfer GB", L.get("est_transfer_GB", pd.Series(dtype=float)).sum(), "errors", L.get("error", pd.Series(dtype=object)).notna().sum())
print("DONE")
