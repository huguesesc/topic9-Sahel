"""Round 2 (PAP 2026-12-11 11:25): CMIP6 subsets over HTTPS (Pangeo GCS, anonymous).
pr: Sahel box 5-25N, 20W-30E, monthly. ts: Nino-3.4 box (5S-5N, 190-240E) monthly area mean (cos-lat) + box.
Windows: historical 1950-2014, ssp245/ssp585 2015-2070. Plus tos historical Nino-3.4 for MCM-UA-1-0 and GISS-E2-1-G (ts/tos check)."""
from pathlib import Path
import sys, time, warnings, numpy as np, pandas as pd, xarray as xr
warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "raw" / "cmip6"; OUT.mkdir(parents=True, exist_ok=True)
MODELS = ["MIROC-ES2L", "CanESM5-CanOE", "MCM-UA-1-0", "GISS-E2-1-G", "NESM3", "MPI-ESM1-2-LR", "IPSL-CM6A-LR", "FGOALS-g3",
          "IITM-ESM", "INM-CM4-8", "KACE-1-0-G", "ACCESS-CM2", "HadGEM3-GC31-LL", "CNRM-ESM2-1", "FIO-ESM-2-0"]
WIN = {"historical": (1950, 2014), "ssp245": (2015, 2070), "ssp585": (2015, 2070)}
pr = pd.read_csv(ROOT / "data/feasibility/cmip6_store_needed.csv"); ts = pd.read_csv(ROOT / "data/feasibility/cmip6_ts_needed.csv")
def url(z): return z.replace("gs://cmip6/", "https://storage.googleapis.com/cmip6/")
def open_(z):
    return xr.open_zarr(url(z), consolidated=True, use_cftime=True)
def tsel(ds, e):
    y = np.array([t.year for t in ds.time.values]); a, b = WIN[e]
    return ds.isel(time=np.where((y >= a) & (y <= b))[0])
def latlon(ds):
    for a, b in [("lat", "lon"), ("latitude", "longitude"), ("nav_lat", "nav_lon")]:
        if a in ds.coords or a in ds: return a, b
    raise KeyError(list(ds.coords))
def nino(da, ds):
    la, lo = latlon(ds); LA, LO = ds[la], ds[lo] % 360
    if LA.ndim == 1:
        sub = da.sel({la: slice(-5, 5)}) if LA[0] < LA[-1] else da.sel({la: slice(5, -5)})
        sub = sub.where((sub[lo] % 360 >= 190) & (sub[lo] % 360 <= 240), drop=True)
        w = np.cos(np.deg2rad(sub[la])); return sub.weighted(w).mean((la, lo)), sub
    m = ((LA >= -5) & (LA <= 5) & (LO >= 190) & (LO <= 240)).load()
    w = np.cos(np.deg2rad(LA)).where(m).fillna(0)
    dims = [d for d in LA.dims]
    return da.where(m).weighted(w).mean(dims), None
log = []
todo = [(m, e) for m in MODELS for e in WIN]
for m, e in todo:
    f = OUT / f"{m}_{e}.nc"
    if f.exists(): continue
    t0 = time.time()
    zp = pr[(pr.model == m) & (pr["var"] == "pr") & (pr.exp == e)].iloc[0]; zt = ts[(ts.model == m) & (ts.exp == e)].iloc[0]
    d = tsel(open_(zp.zstore), e); la, lo = latlon(d)
    p = d.pr.assign_coords({lo: ((d[lo] + 180) % 360) - 180}).sortby(lo)
    p = p.sel({lo: slice(-20, 30)}); p = p.sel({la: slice(5, 25)}) if p[la][0] < p[la][-1] else p.sel({la: slice(25, 5)})
    p = (p * 86400).astype("float32").load(); p.attrs["units"] = "mm/day"
    dt = tsel(open_(zt.zstore), e); n34, box = nino(dt.ts, dt); n34 = n34.astype("float32").load()
    o = xr.Dataset({"pr": p.rename({la: "lat", lo: "lon"}) if la != "lat" else p, "nino34_ts": n34.drop_vars([c for c in n34.coords if c != "time"], errors="ignore")})
    o.attrs.update(model=m, member=zp.member, experiment=e, pr_store=zp.zstore, ts_store=zt.zstore)
    o.to_netcdf(f)
    log.append(dict(model=m, exp=e, member=zp.member, secs=round(time.time() - t0), saved_MB=round(f.stat().st_size / 1e6, 2), est_transfer_GB=round((zp.need_bytes + zt.need_bytes) / 1e9, 3)))
    print(log[-1], flush=True)
st = pd.read_csv(ROOT / "data/feasibility/cmip6_store_needed.csv")
for m in ["MCM-UA-1-0", "GISS-E2-1-G"]:
    f = OUT / f"{m}_historical_tos.nc"
    if f.exists(): continue
    z = st[(st.model == m) & (st["var"] == "tos") & (st.exp == "historical")].iloc[0]
    d = tsel(open_(z.zstore), "historical"); n34, _ = nino(d.tos, d)
    n34.astype("float32").load().drop_vars([c for c in n34.coords if c != "time"], errors="ignore").to_dataset(name="nino34_tos").to_netcdf(f)
    print("tos", m, round(z.need_bytes / 1e9, 3), "GB est", flush=True)
if log:
    L = pd.DataFrame(log); p = ROOT / "data/raw/cmip6/download_log.csv"
    L.to_csv(p, mode="a", header=not p.exists(), index=False)
print("DONE")
