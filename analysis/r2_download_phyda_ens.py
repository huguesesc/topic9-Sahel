"""Round 2 (PAP 2026-12-11 11:25): read the Sahel chunks of the PHYDA 100-member JJA PDSI ensemble over HTTPS byte ranges.
Saves lat idx 50-59 (chunk row 5) x lon idx 140-143,0-12 as float32. PRELIMINARY data handling only."""
from pathlib import Path
import time, fsspec, h5py, numpy as np, xarray as xr
ROOT = Path(__file__).resolve().parents[1]
URL = "https://clifford.ldeo.columbia.edu/nsteiger/recon_output/phyda_ens/phyda_ens_pdsi_JunAug_r.1-2000_d.21-Nov-2018.nc"
OUT = ROOT / "data" / "raw" / "phyda" / "phyda_ens_pdsi_jja_sahel.nc"
class Count:
    def __init__(s, f): s.f = f; s.n = 0
    def read(s, n=-1): b = s.f.read(n); s.n += len(b); return b
    def readinto(s, b): d = s.f.read(len(b)); b[:len(d)] = d; s.n += len(d); return len(d)
    def seek(s, *a): return s.f.seek(*a)
    def tell(s): return s.f.tell()
    def seekable(s): return True
    def readable(s): return True
    def close(s): pass
t0 = time.time()
raw = fsspec.open(URL, block_size=4 * 2**20, cache_type="none").open()
c = Count(raw); h = h5py.File(c, "r")
lat, lon, tm = h["lat"][:], h["lon"][:], h["time"][:]
la = slice(50, 60)
parts = []
for lo in [slice(140, 144), slice(0, 13)]:
    parts.append(h["pdsi_ens"][:, :, la, lo].astype("float32")); print("piece", parts[-1].shape, round(c.n / 1e6, 1), "MB", flush=True)
a = np.concatenate(parts, axis=-1)
lons = np.concatenate([lon[140:144] - 360, lon[0:13]])
ds = xr.Dataset({"pdsi": (("member", "time", "lat", "lon"), a)},
                coords=dict(member=np.arange(1, 101), time=tm.astype(int), lat=lat[la], lon=lons))
ds.attrs.update(source=URL, note="PHYDA JJA PDSI 100-member ensemble, Sahel subset (Steiger et al. 2018, Sci Data 5:180086)", bytes_transferred=int(c.n))
ds.to_netcdf(OUT)
print("saved", OUT, round(OUT.stat().st_size / 1e6, 1), "MB; transferred", round(c.n / 1e6, 1), "MB;", round(time.time() - t0), "s")
