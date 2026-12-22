"""Topic 09 round 2 — implements notes/pre_analysis_plan.md (dated 2026-12-11 11:25 CET).
All outputs PRELIMINARY. Payout layer is STYLISED (fixed payout when a rainfall/PDSI trigger fires), NOT ARC's WRSI/NDVI model."""
import sys, warnings
from pathlib import Path
import numpy as np, pandas as pd, xarray as xr, geopandas as gpd
from shapely.geometry import box
from scipy import stats
warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[1]; RAW = ROOT / "data" / "raw"
sys.path.insert(0, str(ROOT / "analysis"))
from partB_return_periods import aois, weibull_q, map_threshold, block_vm  # copied topic-03 logic
SEED = 20261211; B = 2000
CELLS = [("TCD", 4, True), ("TCD", 5, False), ("BFA", 4, True), ("BFA", 10, False), ("NER", 3, True)]
MODELS = ["MIROC-ES2L", "CanESM5-CanOE", "MCM-UA-1-0", "GISS-E2-1-G", "NESM3", "MPI-ESM1-2-LR", "IPSL-CM6A-LR", "FGOALS-g3",
          "IITM-ESM", "INM-CM4-8", "KACE-1-0-G", "ACCESS-CM2", "HadGEM3-GC31-LL", "CNRM-ESM2-1", "FIO-ESM-2-0"]
S_SHARES = [0.26, 0.29, 1.0]

def weights(lat, lon, g):
    dlat = np.abs(np.diff(lat)).mean(); dlon = np.abs(np.diff(lon)).mean()
    w = np.zeros((lat.size, lon.size))
    for i, la in enumerate(lat):
        for j, lo in enumerate(lon):
            if g.contains(box(lo - dlon/2, la - dlat/2, lo + dlon/2, la + dlat/2).centroid): w[i, j] = 1.0
    mode = "centre"
    if w.sum() < 2:
        mode = "area-overlap"
        for i, la in enumerate(lat):
            for j, lo in enumerate(lon):
                cell = box(lo - dlon/2, la - dlat/2, lo + dlon/2, la + dlat/2); w[i, j] = cell.intersection(g).area / cell.area
    return w / w.sum(), mode, int((w > 0).sum())

def wmean(a, w):
    """AOI weighted mean over the last two axes; NaN allowed only where weight is 0 (ocean/missing cells)."""
    assert not np.isnan(a[..., w > 0]).any(), "NaN inside AOI"
    return np.einsum("...ij,ij->...", np.nan_to_num(a), w)

def cp(k, n, a=0.10):
    lo = stats.beta.ppf(a/2, k, n-k+1) if k > 0 else 0.0; hi = stats.beta.ppf(1-a/2, k+1, n-k) if k < n else 1.0
    return lo, hi

def pct_events(x, years, y0, y1, R, L=30):
    ev = []
    for t in range(y0, y1 + 1):
        i = np.where(years == t)[0][0]
        ev.append(x[i] < weibull_q(x[i-L:i], 1/R))
    return np.array(ev)

def holm(p):
    p = np.asarray(p); o = np.argsort(p); m = len(p); adj = np.empty(m); run = 0
    for r, i in enumerate(o):
        run = max(run, (m - r) * p[i]); adj[i] = min(1, run)
    return adj

def main():
    rng = np.random.default_rng(SEED)
    G = aois()
    ch = pd.read_csv(ROOT / "data" / "partB_chirps_jas_aoi.csv", index_col=0); iy = ch.index.values
    rows = []; prim = []
    # ---------- Instrumental ----------
    for c, R, primary in CELLS:
        x = ch[c].values; thr = weibull_q(x, 1/R); ev = x < thr; k = int(ev.sum()); n = len(x); p0 = k / n
        lo, hi = cp(k, n)
        bs = []
        for _ in range(B):
            starts = rng.integers(0, n - 4, size=int(np.ceil(n/5))); idx = np.concatenate([np.arange(s, s+5) for s in starts])[:n]; bs.append(ev[idx].mean())
        rows.append(dict(record="I_CHIRPS_1981-2025", trigger="absolute", country=c, R=R, primary=primary, n_years=n, f=p0, p0=p0, EPR=1.0,
                         f_lo=lo, f_hi=hi, f_boot05=np.quantile(bs, .05), f_boot95=np.quantile(bs, .95), k=k))
        evp = pct_events(x, iy, 2011, 2025, R); kp = int(evp.sum()); lo, hi = cp(kp, 15)
        rows.append(dict(record="I_CHIRPS_2011-2025", trigger="percentile", country=c, R=R, primary=primary, n_years=15, f=kp/15, p0=1/R, EPR=(kp/15)*R,
                         f_lo=lo, f_hi=hi, k=kp, note="underpowered (15 y)"))
    # ---------- PHYDA real members ----------
    ds = xr.open_dataset(RAW / "phyda" / "phyda_ens_pdsi_jja_sahel.nc"); yrs = ds.time.values
    lat, lon = ds.lat.values, ds.lon.values; info = {}
    ph = {}
    for c in ["TCD", "BFA", "NER"]:
        w, mode, nc = weights(lat, lon, G[c]); info[c] = (mode, nc)
        ph[c] = wmean(ds.pdsi.values.astype("float64"), w)
    pd.DataFrame({f"{c}_m{m+1:03d}": ph[c][m] for c in ph for m in range(100)}, index=yrs).to_csv(ROOT / "data" / "r2_phyda_aoi_members.csv", float_format="%.4f")
    ov = (yrs >= 1981) & (yrs <= 2000); oi = (iy >= 1981) & (iy <= 2000); win = (yrs >= 1001) & (yrs <= 2000)
    for c, R, primary in CELLS:
        x_i = ch[c].values; thr = weibull_q(x_i, 1/R); p0 = float((x_i < thr).mean())
        f_cor, f_raw = [], []
        for m in range(100):
            xm = ph[c][m]; thr_p, _ = map_threshold(thr, x_i[oi], xm[ov]); sd = xm[ov].std(ddof=1)
            f_cor.append((block_vm(xm, yrs, sd, 1001, 2000)[win] < thr_p).mean()); f_raw.append((xm[win] < thr_p).mean())
        draws = []
        for _ in range(B):
            m = rng.integers(100); bsi = rng.choice(20, 20, replace=True); xm = ph[c][m]
            thr_p, _ = map_threshold(thr, x_i[oi][bsi], xm[ov][bsi]); sd = xm[ov][bsi].std(ddof=1)
            draws.append((block_vm(xm, yrs, sd, 1001, 2000)[win] < thr_p).mean())
        f = float(np.median(f_cor))
        rows.append(dict(record="P_PHYDA_1001-2000", trigger="absolute", country=c, R=R, primary=primary, n_years=1000, f=f, p0=p0, EPR=f/p0,
                         f_lo=np.quantile(draws, .05), f_hi=np.quantile(draws, .95), f_raw_median=float(np.median(f_raw)),
                         f_member05=np.quantile(f_cor, .05), f_member95=np.quantile(f_cor, .95), cells=info[c][1], cell_mode=info[c][0]))
        fp = [pct_events(ph[c][m], yrs, 1001, 2000, R).mean() for m in range(100)]
        rows.append(dict(record="P_PHYDA_1001-2000", trigger="percentile", country=c, R=R, primary=primary, n_years=1000, f=float(np.median(fp)), p0=1/R,
                         EPR=float(np.median(fp))*R, f_lo=np.quantile(fp, .05), f_hi=np.quantile(fp, .95), cells=info[c][1], cell_mode=info[c][0]))
    # ---------- CMIP6 ----------
    mrows = []; ens = {}
    for mod in MODELS:
        H = xr.open_dataset(RAW / "cmip6" / f"{mod}_historical.nc")
        lat, lon = H.lat.values, H.lon.values
        if lat[0] > lat[-1]: pass
        W = {c: weights(lat, lon, G[c]) for c in ["TCD", "BFA", "NER"]}
        ens[mod] = {}
        for ssp in ["ssp245", "ssp585"]:
            S = xr.open_dataset(RAW / "cmip6" / f"{mod}_{ssp}.nc")
            pr = xr.concat([H.pr, S.pr], "time"); n34 = xr.concat([H.nino34_ts, S.nino34_ts], "time")
            y = pr.time.dt.year.values; mo = pr.time.dt.month.values
            jas = (mo >= 7) & (mo <= 9); yy = np.unique(y)
            ser = {}
            for c in W:
                w = W[c][0]; s = wmean(pr.values.astype("float64"), w)
                ser[c] = np.array([s[jas & (y == t)].mean() for t in yy])
            ens[mod][ssp] = dict(years=yy, ser=ser, n34=n34.values.astype("float64"), y=y, mo=mo)
            for c, R, primary in CELLS:
                x = ser[c]; b = (yy >= 1981) & (yy <= 2014)
                thr = weibull_q(x[b], 1/R); k0 = int((x[b] < thr).sum()); n0 = int(b.sum())
                for per, (a1, a2) in {"2041-2070": (2041, 2070), "2015-2040": (2015, 2040)}.items():
                    fw = (yy >= a1) & (yy <= a2); kf = int((x[fw] < thr).sum()); nf = int(fw.sum())
                    mrows.append(dict(model=mod, ssp=ssp, period=per, trigger="absolute", country=c, R=R, primary=primary, k0=k0, n0=n0, kf=kf, nf=nf,
                                      p0=k0/n0, f=kf/nf, EPR=(kf/nf)/(k0/n0), logr=np.log(((kf+.5)/nf)/((k0+.5)/n0)),
                                      cells=W[c][2], cell_mode=W[c][1]))
                    eb = pct_events(x, yy, 1981, 2014, R); ef = pct_events(x, yy, a1, a2, R)
                    k0p, kfp = int(eb.sum()), int(ef.sum())
                    mrows.append(dict(model=mod, ssp=ssp, period=per, trigger="percentile", country=c, R=R, primary=primary, k0=k0p, n0=len(eb), kf=kfp, nf=len(ef),
                                      p0=k0p/len(eb), f=kfp/len(ef), EPR=(kfp/len(ef))/(k0p/len(eb)) if k0p else np.nan,
                                      logr=np.log(((kfp+.5)/len(ef))/((k0p+.5)/len(eb))), cells=W[c][2], cell_mode=W[c][1]))
    M = pd.DataFrame(mrows); M.to_csv(ROOT / "data" / "r2_cmip6_model_level.csv", index=False, float_format="%.5f")
    for (ssp, per, trig, c, R), g in M.groupby(["ssp", "period", "trigger", "country", "R"]):
        primary = bool(g.primary.iloc[0])
        p = stats.wilcoxon(g.logr.values).pvalue if np.any(g.logr.values != 0) else 1.0
        p0bar = g.p0.mean(); mdc = 2 * np.sqrt(p0bar * (1 - p0bar) / 30)
        rows.append(dict(record=f"C_CMIP6_{ssp}_{per}", trigger=trig, country=c, R=R, primary=primary, n_years=int(g.nf.iloc[0]), f=g.f.median(), p0=g.p0.median(),
                         EPR=g.EPR.median(), EPR_mm05=g.EPR.quantile(.05), EPR_mm95=g.EPR.quantile(.95), n_models=len(g), n_EPR_gt1=int((g.EPR > 1).sum()),
                         n_EPR_lt1=int((g.EPR < 1).sum()), wilcoxon_p=p, pooled_f=g.kf.sum()/g.nf.sum(), pooled_p0=g.k0.sum()/g.n0.sum(),
                         model_mdc_abs=mdc))
    Rz = pd.DataFrame(rows)
    fam = Rz.record.str.contains("2041-2070") & Rz.primary & Rz.record.str.startswith("C_")
    Rz.loc[fam, "wilcoxon_p_holm"] = holm(Rz.loc[fam, "wilcoxon_p"].values)
    Rz["sign"] = np.where(Rz.EPR > 1, "+ underpriced", np.where(Rz.EPR < 1, "- overpriced", "0"))
    Rz["delta_per_unit"] = Rz.f - Rz.p0
    for s in S_SHARES: Rz[f"sovereign_share_s{s}"] = s * Rz.delta_per_unit; Rz[f"donor_share_s{s}"] = (1 - s) * Rz.delta_per_unit
    Rz.to_csv(ROOT / "data" / "r2_results.csv", index=False, float_format="%.5f")
    # ---------- ENSO ----------
    e = pd.read_csv(RAW / "enso" / "ersst5.nino.mth.91-20.ascii", sep=r"\s+")
    e.columns = ["YR", "MON", "N12", "A12", "N3", "A3", "N4", "A4", "N34", "A34"]
    oj = e[e.MON.isin([7, 8, 9])].groupby("YR").A34.mean().loc[1981:2025]
    er = []
    for c, R, primary in [x for x in CELLS if x[2]]:
        x = ch[c].loc[1981:2025].values; nv = oj.values
        r, p2 = stats.pearsonr(nv, x); z = np.arctanh(r); se = 1/np.sqrt(len(x)-3)
        rs, ps = stats.spearmanr(nv, x)
        a = (oj.index <= 2002); r1 = stats.pearsonr(nv[a], x[a])[0]; r2 = stats.pearsonr(nv[~a], x[~a])[0]
        zd = (np.arctanh(r1) - np.arctanh(r2)) / np.sqrt(1/(a.sum()-3) + 1/((~a).sum()-3)); pz = 2*(1-stats.norm.cdf(abs(zd)))
        thr = weibull_q(x, 1/R); ev = x < thr; en = nv >= 0.5
        tab = [[int((ev & en).sum()), int((~ev & en).sum())], [int((ev & ~en).sum()), int((~ev & ~en).sum())]]
        fe = stats.fisher_exact(tab)
        p1 = p2/2 if r < 0 else 1 - p2/2
        run = [stats.pearsonr(nv[i:i+21], x[i:i+21])[0] for i in range(len(x)-20)]
        er.append(dict(country=c, R=R, r=r, r90lo=np.tanh(z-1.645*se), r90hi=np.tanh(z+1.645*se), p_two=p2, p_one_neg=p1, spearman=rs, spearman_p=ps,
                       r_1981_2002=r1, r_2003_2025=r2, fisher_z_p=pz, run21_min=min(run), run21_max=max(run), n_elnino=int(en.sum()),
                       trig_rate_elnino=tab[0][0]/max(1, en.sum()), trig_rate_other=tab[1][0]/max(1, (~en).sum()), fisher_exact_p=fe.pvalue,
                       gate_pass=bool(r < 0 and p1 < 0.10)))
    E = pd.DataFrame(er); E.to_csv(ROOT / "data" / "r2_enso_observed.csv", index=False, float_format="%.4f")
    def n34_jas(d, a1, a2):
        y, mo, v = d["y"], d["mo"], d["n34"]; m = (y >= a1) & (y <= a2); yy, mm, vv = y[m], mo[m], v[m]
        tt = np.arange(len(vv)); vv = vv - np.polyval(np.polyfit(tt, vv, 1), tt)
        for k in range(1, 13): vv[mm == k] -= vv[mm == k].mean()
        return np.array([vv[(yy == t) & (mm >= 7) & (mm <= 9)].mean() for t in range(a1, a2+1)])
    mr = []; cond = []
    for mod in MODELS:
        for ssp in ["ssp245", "ssp585"]:
            d = ens[mod][ssp]
            for per, (a1, a2) in {"1981-2014": (1981, 2014), "2041-2070": (2041, 2070)}.items():
                if per == "1981-2014" and ssp == "ssp585": continue
                nj = n34_jas(d, a1, a2); sel = (d["years"] >= a1) & (d["years"] <= a2)
                for c in ["TCD", "BFA", "NER"]:
                    mr.append(dict(model=mod, scenario=("historical" if per == "1981-2014" else ssp), period=per, country=c, r=stats.pearsonr(nj, d["ser"][c][sel])[0]))
            for c, R, primary in [x for x in CELLS if x[2]]:
                x = d["ser"][c]; yy = d["years"]; b = (yy >= 1981) & (yy <= 2014); thr = weibull_q(x[b], 1/R)
                for per, (a1, a2) in {"1981-2014": (1981, 2014), "2041-2070": (2041, 2070)}.items():
                    sel = (yy >= a1) & (yy <= a2); nj = n34_jas(d, a1, a2); ev = x[sel] < thr; en = nj >= 0.5
                    cond.append(dict(model=mod, ssp=ssp, period=per, country=c, R=R, ev_en=int((ev & en).sum()), n_en=int(en.sum()), ev_not=int((ev & ~en).sum()), n_not=int((~en).sum())))
    MR = pd.DataFrame(mr); MR.to_csv(ROOT / "data" / "r2_enso_model_r.csv", index=False, float_format="%.4f")
    C = pd.DataFrame(cond); C.to_csv(ROOT / "data" / "r2_enso_conditional_counts.csv", index=False)
    crow = []
    for c in ["TCD", "BFA", "NER"]:
        if not bool(E.set_index("country").loc[c, "gate_pass"]): crow.append(dict(country=c, status="gate failed")); continue
        for ssp in ["ssp245", "ssp585"]:
            g = C[(C.country == c) & (C.ssp == ssp)]
            def stat(gg):
                bse = gg[gg.period == "1981-2014"]; fut = gg[gg.period == "2041-2070"]
                pb = bse.ev_en.sum()/max(1, bse.n_en.sum()); pf = fut.ev_en.sum()/max(1, fut.n_en.sum())
                qb = bse.ev_not.sum()/max(1, bse.n_not.sum()); qf = fut.ev_not.sum()/max(1, fut.n_not.sum())
                return pb, pf, qb, qf
            pb, pf, qb, qf = stat(g); bs = []
            for _ in range(B):
                ms = rng.choice(MODELS, len(MODELS), replace=True); gg = pd.concat([g[g.model == m] for m in ms]); bs.append(stat(gg))
            bs = np.array(bs); epr_en = bs[:, 1]/np.where(bs[:, 0] > 0, bs[:, 0], np.nan); epr_not = bs[:, 3]/np.where(bs[:, 2] > 0, bs[:, 2], np.nan)
            crow.append(dict(country=c, ssp=ssp, status="run", P_trig_EN_base=pb, P_trig_EN_fut=pf, P_trig_notEN_base=qb, P_trig_notEN_fut=qf,
                             EPR_EN=pf/pb if pb else np.nan, EPR_EN_05=np.nanquantile(epr_en, .05), EPR_EN_95=np.nanquantile(epr_en, .95),
                             EPR_notEN=qf/qb if qb else np.nan, EPR_notEN_05=np.nanquantile(epr_not, .05), EPR_notEN_95=np.nanquantile(epr_not, .95)))
    pd.DataFrame(crow).to_csv(ROOT / "data" / "r2_enso_conditional.csv", index=False, float_format="%.4f")
    # ts/tos check
    chk = []
    for mod in ["MCM-UA-1-0", "GISS-E2-1-G"]:
        a = xr.open_dataset(RAW / "cmip6" / f"{mod}_historical.nc").nino34_ts; b = xr.open_dataset(RAW / "cmip6" / f"{mod}_historical_tos.nc").nino34_tos
        def anom(v):
            v = v.values.astype("float64"); mo = np.arange(len(v)) % 12; t = np.arange(len(v)); v = v - np.polyval(np.polyfit(t, v, 1), t)
            for k in range(12): v[mo == k] -= v[mo == k].mean()
            return v
        chk.append(dict(model=mod, r_monthly_anom=np.corrcoef(anom(a), anom(b))[0, 1], pass_ge_095=bool(np.corrcoef(anom(a), anom(b))[0, 1] >= 0.95)))
    pd.DataFrame(chk).to_csv(ROOT / "data" / "r2_ts_tos_check.csv", index=False, float_format="%.4f")
    pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
    print(Rz[Rz.primary][["record", "trigger", "country", "R", "f", "p0", "EPR", "f_lo", "f_hi", "EPR_mm05", "EPR_mm95", "n_EPR_gt1", "wilcoxon_p", "wilcoxon_p_holm", "sign"]].round(3).to_string())
    print(E.round(3).to_string()); print(MR.groupby(["scenario", "period", "country"]).r.agg(["median", lambda s: int((s < 0).sum())]).round(3))
    print(pd.DataFrame(crow).round(3).to_string()); print(pd.DataFrame(chk))

if __name__ == "__main__":
    main()
