"""Part B: trigger-level drought return periods, CHIRPS (1981-2025) vs PHYDA JJA (raw and variance-corrected).
Implements notes/partB_plan.md (dated 2026-11-23 21:36 CET) exactly. PRELIMINARY."""
import warnings
from pathlib import Path
import geopandas as gpd, numpy as np, pandas as pd, xarray as xr
from shapely.geometry import box
warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[1]; RAW = ROOT / "data" / "raw"
RNG = np.random.default_rng(20261123)
NDRAW = 1000
RS = [3, 4, 5, 10]
DESIGN = {"TCD": [4, 5], "NER": [3], "BFA": [10, 4], "MLI": []}
PRIMARY = ["TCD", "BFA", "NER"]

def aois():
    t = gpd.read_file(f"zip://{RAW}/codab/hdx_tcd_admin_boundaries.geojson.zip!tcd_admin1.geojson")
    t = t[t.adm1_pcode.isin(["TCD07", "TCD06", "TCD19", "TCD01", "TCD17"])]
    b = gpd.read_file(f"zip://{RAW}/codab/fieldmaps_bfa.shp.zip!bfa_adm1.shp")
    b = b[b.ADM1_PCODE.isin(["BF46", "BF54", "BF49", "BF56"])]
    n = gpd.read_file(f"zip://{RAW}/codab/hdx_ner_admin_boundaries.geojson.zip!ner_admin0.geojson")
    m = gpd.read_file(f"zip://{RAW}/codab/fieldmaps_mli.shp.zip!mli_adm0.shp")
    south = box(-30, 0, 40, 17)
    g = {"TCD": t.to_crs(4326).union_all(), "BFA": b.to_crs(4326).union_all(),
         "NER": n.to_crs(4326).union_all().intersection(south), "MLI": m.to_crs(4326).union_all().intersection(south)}
    return g

def chirps_series(geoms):
    ds = xr.open_dataset(RAW / "chirps" / "chirps_jas_sahel.nc", decode_times=False)
    yrs = (1960 + np.floor(ds["T"].values) // 12).astype(int)
    da = ds.precipitation.assign_coords(T=yrs).sel(T=slice(1981, 2025)).transpose("T", "Y", "X")
    X, Y = np.meshgrid(da.X.values, da.Y.values)
    pts = gpd.GeoSeries(gpd.points_from_xy(X.ravel(), Y.ravel()), crs=4326)
    out = {}
    for c, g in geoms.items():
        mask = pts.within(g).values.reshape(X.shape)
        out[c] = pd.Series(da.values[:, mask].mean(axis=1), index=da["T"].values)
    return pd.DataFrame(out)

def phyda_series(geoms):
    ds = xr.open_dataset(RAW / "phyda" / "phyda_jja_sahel_subset.nc")
    lat, lon = ds.lat.values, ds.lon.values
    dlat = np.abs(np.diff(lat)).mean(); dlon = np.abs(np.diff(lon)).mean()
    res, info = {}, {}
    for c, g in geoms.items():
        w = np.zeros((lat.size, lon.size))
        for i, la in enumerate(lat):
            for j, lo in enumerate(lon):
                cell = box(lo - dlon / 2, la - dlat / 2, lo + dlon / 2, la + dlat / 2)
                w[i, j] = 1.0 if g.contains(cell.centroid) else 0.0
        mode = "centre"
        if w.sum() < 2:
            mode = "area-overlap"
            for i, la in enumerate(lat):
                for j, lo in enumerate(lon):
                    cell = box(lo - dlon / 2, la - dlat / 2, lo + dlon / 2, la + dlat / 2)
                    w[i, j] = cell.intersection(g).area / cell.area
        w = w / w.sum()
        def agg(a):
            return np.nansum(a * w, axis=(-2, -1))
        res[c] = dict(mn=agg(ds.pdsi_mn.values), sg=agg(ds.pdsi_sg.values), p05=agg(ds.pdsi_pc.values[0]),
                      p95=agg(ds.pdsi_pc.values[2]), spei_mn=agg(ds.spei_mn.values), spei_sg=agg(ds.spei_sg.values))
        info[c] = dict(n_cells=int((w > 0).sum()), mode=mode)
    return ds.time.values, res, info

def weibull_q(x, p):
    s = np.sort(x); n = s.size; k = p * (n + 1)
    return float(np.interp(k, np.arange(1, n + 1), s))

def map_threshold(thr, inst_ov, pal_ov):
    n = inst_ov.size; pp = np.arange(1, n + 1) / (n + 1)
    p = float(np.interp(thr, np.sort(inst_ov), pp))  # clamps to [1/(n+1), n/(n+1)]
    return float(np.interp(p, pp, np.sort(pal_ov))), p

def block_vm(x, years, sd_target, y0=1001, y1=2000, size=100):
    out = x.copy()
    for b in range(y0, y1 + 1, size):
        m = (years >= b) & (years < b + size)
        mu, sd = x[m].mean(), x[m].std(ddof=1)
        out[m] = mu + (x[m] - mu) * sd_target / sd
    return out

def runs(below, minlen=2):
    n = 0; L = 0
    for v in list(below) + [False]:
        if v: L += 1
        else:
            if L >= minlen: n += 1
            L = 0
    return n

def analyse(years, pal, inst, inst_years, R, ov=(1981, 2000), win=(1001, 2000), correction="block"):
    thr = weibull_q(inst, 1 / R)
    mi = (inst_years >= ov[0]) & (inst_years <= ov[1]); mp = (years >= ov[0]) & (years <= ov[1])
    iov, pov = inst[mi], pal[mp]
    thr_p, p_ov = map_threshold(thr, iov, pov)
    sd_ov = pov.std(ddof=1)
    w = (years >= win[0]) & (years <= win[1])
    raw = pal[w]
    if correction == "block":
        cor = block_vm(pal, years, sd_ov, *win)[w]
    else:
        mu = raw.mean(); cor = mu + (raw - mu) * sd_ov / raw.std(ddof=1)
    return dict(thr_inst=thr, thr_pal=thr_p, p_ov=p_ov, sd_ov=sd_ov, sd_win=raw.std(ddof=1),
                f_raw=float((raw < thr_p).mean()), f_cor=float((cor < thr_p).mean()),
                runs_raw=runs(raw < thr_p) / (w.sum() / 100), runs_cor=runs(cor < thr_p) / (w.sum() / 100))

def main():
    geoms = aois()
    ch = chirps_series(geoms); ch.to_csv(ROOT / "data" / "partB_chirps_jas_aoi.csv")
    years, ph, info = phyda_series(geoms)
    pd.DataFrame({f"{c}_{k}": v for c in ph for k, v in ph[c].items()}, index=years).to_csv(ROOT / "data" / "partB_phyda_aoi.csv")
    iy = ch.index.values
    rows, mrows = [], []
    for c in geoms:
        inst = ch[c].values
        ov = (years >= 1981) & (years <= 2000)
        r_ov = float(np.corrcoef(ph[c]["mn"][ov], ch[c].loc[1981:2000].values)[0, 1])
        r_ov_spei = float(np.corrcoef(ph[c]["spei_mn"][ov], ch[c].loc[1981:2000].values)[0, 1])
        for R in RS:
            k_inst = int((inst <= weibull_q(inst, 1 / R)).sum())
            from scipy.stats import beta
            lo = beta.ppf(0.05, k_inst, 45 - k_inst + 1) if k_inst else 0.0; hi = beta.ppf(0.95, k_inst + 1, 45 - k_inst)
            base = dict(country=c, R=R, design=R in DESIGN[c], r_overlap_pdsi=r_ov, r_overlap_spei=r_ov_spei,
                        phyda_cells=info[c]["n_cells"], cell_mode=info[c]["mode"], inst_count_45y=k_inst,
                        inst_RP_90lo=1 / hi, inst_RP_90hi=(1 / lo if lo > 0 else np.inf),
                        inst_runs_per100=runs(inst <= weibull_q(inst, 1 / R)) / 45 * 100)
            for var, key in [("pdsi", "mn"), ("spei", "spei_mn")]:
                for corr in ["block", "global"]:
                    for win in [(1001, 2000), (1, 2000)]:
                        a = analyse(years, ph[c][key], inst, iy, R, win=win, correction=corr)
                        # uncertainty: pseudo-ensemble + overlap bootstrap
                        sgk = "sg" if var == "pdsi" else "spei_sg"
                        fr, fc, rr, rc = [], [], [], []
                        ovi = np.where((iy >= 1981) & (iy <= 2000))[0]
                        for d in range(NDRAW if (corr == "block" and win == (1001, 2000)) else 0):
                            x = ph[c][key] + ph[c][sgk] * RNG.standard_normal(years.size)
                            bs = RNG.choice(20, 20, replace=True)
                            inst_b = inst.copy()
                            # bootstrap the overlap pairs: replace overlap values by resampled pairs
                            pal_b = x.copy(); po = np.where(ov)[0]
                            iov_b = inst[ovi][bs]; pov_b = x[po][bs]
                            thr = weibull_q(inst, 1 / R)
                            thr_p, _ = map_threshold(thr, iov_b, pov_b)
                            sd_ov = pov_b.std(ddof=1)
                            w = (years >= win[0]) & (years <= win[1])
                            raw = x[w]; cor = block_vm(x, years, sd_ov, *win)[w]
                            fr.append((raw < thr_p).mean()); fc.append((cor < thr_p).mean())
                            rr.append(runs(raw < thr_p) / 10); rc.append(runs(cor < thr_p) / 10)
                        row = dict(base, variable=var, correction=corr, window=f"{win[0]}-{win[1]}", **a,
                                   RP_raw=1 / a["f_raw"] if a["f_raw"] else np.inf, RP_cor=1 / a["f_cor"] if a["f_cor"] else np.inf,
                                   act10_design=10 / R, act10_raw=10 * a["f_raw"], act10_cor=10 * a["f_cor"])
                        if fr:
                            fr, fc = np.array(fr), np.array(fc)
                            row.update(RP_raw_05=1 / np.quantile(fr, 0.95), RP_raw_95=1 / max(np.quantile(fr, 0.05), 1e-9),
                                       RP_cor_05=1 / np.quantile(fc, 0.95), RP_cor_95=1 / max(np.quantile(fc, 0.05), 1e-9),
                                       runs_cor_05=np.quantile(rc, 0.05), runs_cor_95=np.quantile(rc, 0.95),
                                       runs_raw_05=np.quantile(rr, 0.05), runs_raw_95=np.quantile(rr, 0.95))
                        rows.append(row)
            # percentile-field bounds (p05/p95 series), primary spec
            for k in ["p05", "p95"]:
                a = analyse(years, ph[c][k], inst, iy, R)
                mrows.append(dict(country=c, R=R, series=k, RP_raw=1 / a["f_raw"] if a["f_raw"] else np.inf,
                                  RP_cor=1 / a["f_cor"] if a["f_cor"] else np.inf, runs_cor=a["runs_cor"]))
    df = pd.DataFrame(rows); df.to_csv(ROOT / "data" / "partB_return_periods.csv", index=False, float_format="%.4f")
    pd.DataFrame(mrows).to_csv(ROOT / "data" / "partB_pctfield_bounds.csv", index=False, float_format="%.4f")
    p = df[(df.variable == "pdsi") & (df.correction == "block") & (df.window == "1001-2000")]
    pd.set_option("display.width", 250)
    print(pd.DataFrame(info).T)
    print(p[["country", "R", "design", "r_overlap_pdsi", "inst_count_45y", "inst_RP_90lo", "inst_RP_90hi", "sd_ov", "sd_win", "p_ov",
             "RP_raw", "RP_raw_05", "RP_raw_95", "RP_cor", "RP_cor_05", "RP_cor_95", "inst_runs_per100", "runs_raw", "runs_cor", "runs_cor_05", "runs_cor_95"]].round(2).to_string())

if __name__ == "__main__":
    main()
