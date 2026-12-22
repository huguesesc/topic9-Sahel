"""Read a Sahel subset of PHYDA JJA (Zenodo 1198817) by HTTP range requests; write data/raw/phyda/phyda_jja_sahel_subset.nc.
Plan: notes/partB_plan.md §2. Reads only the needed chunks (the full file is 4.07 GB)."""
from pathlib import Path
import fsspec, h5py, numpy as np, xarray as xr
ROOT = Path(__file__).resolve().parents[1]
URL = "https://zenodo.org/api/records/1198817/files/da_hydro_JunAug_r.1-2000_d.05-Jan-2018.nc/content"
OUT = ROOT / "data" / "raw" / "phyda" / "phyda_jja_sahel_subset.nc"
OUT.parent.mkdir(parents=True, exist_ok=True)
f = fsspec.open(URL, block_size=8 * 2**20, cache_type="blockcache").open()
h = h5py.File(f, "r")
lat, lon, time = h["lat"][:], h["lon"][:], h["time"][:]
lon180 = np.where(lon > 180, lon - 360, lon)
iy = np.where((lat >= 5) & (lat <= 25))[0]
ix = np.where((lon180 >= -20) & (lon180 <= 30))[0]
# lon may wrap around 0: read as two contiguous pieces if needed
pieces = np.split(ix, np.where(np.diff(ix) != 1)[0] + 1)
data = {}
for v in ["pdsi_mn", "pdsi_sg", "spei_mn", "spei_sg", "pdsi_pc", "spei_pc"]:
    parts = []
    for p in pieces:
        if v.endswith("_pc"):
            parts.append(h[v][:, :, iy[0]:iy[-1] + 1, p[0]:p[-1] + 1])
        else:
            parts.append(h[v][:, iy[0]:iy[-1] + 1, p[0]:p[-1] + 1])
    data[v] = np.concatenate(parts, axis=-1)
    print(v, data[v].shape, flush=True)
lons = np.concatenate([lon180[p] for p in pieces]); lats = lat[iy]
o = np.argsort(lons)
ds = xr.Dataset(coords=dict(time=time.astype(int), lat=lats, lon=lons[o], prctl=[5, 50, 95]))
for v, a in data.items():
    dims = ("prctl", "time", "lat", "lon") if v.endswith("_pc") else ("time", "lat", "lon")
    ds[v] = (dims, a[..., o])
ds.attrs.update(source=URL, note="Sahel subset of PHYDA JJA reconstruction (Steiger et al. 2018, Sci Data 5:180086)")
ds.to_netcdf(OUT)
print(OUT, OUT.stat().st_size / 1e6, "MB")
