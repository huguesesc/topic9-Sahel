"""Topic 09 round 3 — implements PAP Amendment 2 (notes/pre_analysis_plan.md). All outputs PRELIMINARY.
Payout layer STYLISED (unit payout per triggering country), NOT ARC's WRSI/NDVI model."""
import sys, warnings, itertools
from pathlib import Path
import numpy as np, pandas as pd, xarray as xr
from scipy import stats
warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[1]; RAW = ROOT / "data" / "raw"; OUT = ROOT / "data"
sys.path.insert(0, str(ROOT / "analysis"))
import r2_analysis as r2
from partB_return_periods import aois, weibull_q, map_threshold, block_vm
SEED = 20261211; B = 2000
CELLS = r2.CELLS; PRIM = [(c, R) for c, R, p in CELLS if p]; MODELS = r2.MODELS; CTRY = ["TCD", "BFA", "NER"]
CONV = 92/3  # model pr mm/day -> mm/month (JAS mean); CHIRPS AOI series is mm/month (JAS seasonalAverage)
PERIODS = {"2041-2070": (2041, 2070), "2015-2040": (2015, 2040)}
rng = np.random.default_rng(SEED)
G = aois()
ch = pd.read_csv(OUT / "partB_chirps_jas_aoi.csv", index_col=0); iy = ch.index.values
_wcache = {}
def series(hfile, sfile):
    H = xr.open_dataset(hfile); S = xr.open_dataset(sfile)
    lat, lon = H.lat.values, H.lon.values; key = (lat.tobytes(), lon.tobytes())
    if key not in _wcache: _wcache[key] = {c: r2.weights(lat, lon, G[c])[0] for c in CTRY}
    W = _wcache[key]
    pr = xr.concat([H.pr, S.pr], "time"); n34 = xr.concat([H.nino34_ts, S.nino34_ts], "time")
    y = pr.time.dt.year.values; mo = pr.time.dt.month.values; jas = (mo >= 7) & (mo <= 9); yy = np.unique(y)
    v = pr.values.astype("float64"); ser = {}
    for c in CTRY:
        s = r2.wmean(v, W[c]); ser[c] = np.array([s[jas & (y == t)].mean() for t in yy])
    return dict(years=yy, ser=ser, n34=n34.values.astype("float64"), y=y, mo=mo)
def n34_jas(d, a1, a2):
    y, mo, v = d["y"], d["mo"], d["n34"]; m = (y >= a1) & (y <= a2); yy, mm, vv = y[m], mo[m], v[m].copy()
    tt = np.arange(len(vv)); vv = vv - np.polyval(np.polyfit(tt, vv, 1), tt)
    for k in range(1, 13): vv[mm == k] -= vv[mm == k].mean()
    return np.array([vv[(yy == t) & (mm >= 7) & (mm <= 9)].mean() for t in range(a1, a2 + 1)])
def cell_stats(d, c, R):
    """round-2 per-model quantities for one series (absolute + percentile) — identical definitions to r2."""
    x = d["ser"][c]; yy = d["years"]; b = (yy >= 1981) & (yy <= 2014)
    thr = weibull_q(x[b], 1/R); k0 = int((x[b] < thr).sum()); n0 = int(b.sum()); out = []
    eb = r2.pct_events(x, yy, 1981, 2014, R); k0p = int(eb.sum())
    for per, (a1, a2) in PERIODS.items():
        fw = (yy >= a1) & (yy <= a2); kf = int((x[fw] < thr).sum()); nf = int(fw.sum())
        out.append(dict(period=per, trigger="absolute", country=c, R=R, k0=k0, n0=n0, kf=kf, nf=nf, p0=k0/n0, f=kf/nf, EPR=(kf/nf)/(k0/n0) if k0 else np.nan))
        ef = r2.pct_events(x, yy, a1, a2, R); kfp = int(ef.sum())
        out.append(dict(period=per, trigger="percentile", country=c, R=R, k0=k0p, n0=len(eb), kf=kfp, nf=len(ef), p0=k0p/len(eb), f=kfp/len(ef), EPR=(kfp/len(ef))/(k0p/len(eb)) if k0p else np.nan))
    return out
def events(d, trig, a1, a2):
    """T x 3 bool event matrix at the primary R for a model series."""
    yy = d["years"]; cols = []
    for c, R in PRIM:
        x = d["ser"][c]; b = (yy >= 1981) & (yy <= 2014)
        if trig == "absolute":
            sel = (yy >= a1) & (yy <= a2); cols.append(x[sel] < weibull_q(x[b], 1/R))
        else: cols.append(r2.pct_events(x, yy, a1, a2, R))
    return np.column_stack(cols)
PAIRS = [(0, 1, "TCD-BFA"), (0, 2, "TCD-NER"), (1, 2, "BFA-NER")]
def pool_metrics(E):
    E = np.asarray(E, bool); N = E.sum(1); p = E.mean(0); out = dict(n_years=len(N), P_N_ge1=(N >= 1).mean(), P_N_ge2=(N >= 2).mean(), P_N_eq3=(N == 3).mean(), EN=N.mean(), VarN=N.var())
    for i, c in enumerate(CTRY): out[f"p_{c}"] = p[i]
    for i, j, nm in PAIRS:
        co = (E[:, i] & E[:, j]).mean(); out[f"co_{nm}"] = co; out[f"lift_{nm}"] = co/(p[i]*p[j]) if p[i]*p[j] > 0 else np.nan
    sv = (p*(1-p)).sum(); out["VR"] = N.var()/sv if sv > 0 else np.nan
    a, b_, c_ = p; out["P_N_ge2_indep"] = a*b_*(1-c_) + a*c_*(1-b_) + b_*c_*(1-a) + a*b_*c_
    return out

def main():
    # ---------------- load round-2 model series ----------------
    ens = {m: {s: series(RAW/"cmip6"/f"{m}_historical.nc", RAW/"cmip6"/f"{m}_{s}.nc") for s in ["ssp245", "ssp585"]} for m in MODELS}
    # ---------------- A2.2 delta check + per-model spread ----------------
    chk = []; spread = []
    obs_mean = ch.loc[1981:2014, CTRY].mean()
    for m in MODELS:
        for s in ["ssp245", "ssp585"]:
            d = ens[m][s]; yy = d["years"]; b = (yy >= 1981) & (yy <= 2014)
            for c, R, primary in CELLS:
                x = d["ser"][c]; thr_model = weibull_q(x[b], 1/R); thr_obs = weibull_q(ch[c].values, 1/R)
                for row in cell_stats(d, c, R):
                    fw = (yy >= PERIODS[row["period"]][0]) & (yy <= PERIODS[row["period"]][1])
                    row.update(model=m, ssp=s, primary=primary, thr_model=thr_model, thr_model_mm_month=thr_model*CONV, thr_chirps_mm_month=thr_obs,
                               model_base_mean_mm_month=x[b].mean()*CONV, chirps_base_mean_mm_month=obs_mean[c], mean_bias_pct=100*(x[b].mean()*CONV/obs_mean[c]-1),
                               mean_change_pct=100*(x[fw].mean()/x[b].mean()-1),
                               k0_if_chirps_thr=int((x[b]*CONV < thr_obs).sum()) if row["trigger"] == "absolute" else np.nan)
                    spread.append(row)
    S = pd.DataFrame(spread)
    r2m = pd.read_csv(OUT/"r2_cmip6_model_level.csv")
    mg = S.merge(r2m, on=["model", "ssp", "period", "trigger", "country", "R"], suffixes=("", "_r2"))
    chk = dict(n_rows=len(S), n_matched_r2=len(mg), max_abs_diff_f=float((mg.f-mg.f_r2).abs().max()), max_abs_diff_p0=float((mg.p0-mg.p0_r2).abs().max()),
               abs_trigger_threshold_source="model own 1981-2014 Weibull 1/R quantile (r2_analysis.py line 118: thr = weibull_q(x[b], 1/R), x = model series)")
    S.to_csv(OUT/"r3_per_model_spread.csv", index=False, float_format="%.5f")
    pd.DataFrame([chk]).to_csv(OUT/"r3_delta_check.csv", index=False)
    print("DELTA CHECK", chk)
    # ---------------- A2.3 large ensembles ----------------
    P = pd.read_csv(OUT/"feasibility"/"r3_le_plan.csv")[["model", "member", "exp"]].drop_duplicates()
    le_rows = []; le_ser = {}
    for (m, mem), g in P.groupby(["model", "member"]):
        for s in [e for e in g.exp if e != "historical"]:
            d = series(RAW/"cmip6_le"/f"{m}_{mem}_historical.nc", RAW/"cmip6_le"/f"{m}_{mem}_{s}.nc"); le_ser[(m, mem, s)] = d
            for c, R, primary in CELLS:
                for row in cell_stats(d, c, R): row.update(model=m, member=mem, ssp=s, primary=primary); le_rows.append(row)
    L = pd.DataFrame(le_rows); L["dF"] = L.f - L.p0; L.to_csv(OUT/"r3_le_member_level.csv", index=False, float_format="%.5f")
    S["dF"] = S.f - S.p0
    dec = []
    for (c, R) in PRIM:
        for trig in ["absolute", "percentile"]:
            for s in ["ssp245", "ssp585"]:
                mm = S[(S.country == c) & (S.R == R) & (S.trigger == trig) & (S.ssp == s) & (S.period == "2041-2070")]
                sMM = mm.dF.std(ddof=1); row = dict(country=c, R=R, trigger=trig, ssp=s, period="2041-2070", sigma_MM=sMM, mm_mean_dF=mm.dF.mean(), n_models=len(mm))
                vint = []
                for lm in ["CanESM5", "MIROC-ES2L"]:
                    g = L[(L.model == lm) & (L.country == c) & (L.R == R) & (L.trigger == trig) & (L.ssp == s) & (L.period == "2041-2070")]
                    if len(g) < 2: continue
                    sd = g.dF.std(ddof=1); vint.append(sd**2); pbar = g.p0.mean()
                    row.update({f"{lm}_n": len(g), f"{lm}_mean_dF": g.dF.mean(), f"{lm}_sigma_int": sd, f"{lm}_SNR": abs(g.dF.mean())/sd if sd > 0 else np.nan,
                                f"{lm}_frac_EPR_gt1": (g.EPR > 1).mean(), f"{lm}_frac_EPR_lt1": (g.EPR < 1).mean(), f"{lm}_median_EPR": g.EPR.median(),
                                f"{lm}_binom_sd": np.sqrt(pbar*(1-pbar)/34 + pbar*(1-pbar)/30)})
                    if lm == "MIROC-ES2L":
                        r2v = g[g.member == "r2i1p1f2"].dF
                        if len(r2v): row["MIROC_r2_rank_pct"] = 100*(g.dF < r2v.iloc[0]).mean() + 50*((g.dF == r2v.iloc[0]).sum()-1)/len(g)
                row["sigma_int_pooled"] = np.sqrt(np.mean(vint)) if vint else np.nan
                row["internal_share_raw"] = (np.mean(vint)/sMM**2) if vint and sMM > 0 else np.nan
                dec.append(row)
    D = pd.DataFrame(dec); D.to_csv(OUT/"r3_le_decomposition.csv", index=False, float_format="%.4f")
    # ---------------- A2.4 ENSO-skill weighting ----------------
    e = pd.read_csv(RAW/"enso"/"ersst5.nino.mth.91-20.ascii", sep=r"\s+"); e.columns = ["YR", "MON", "N12", "A12", "N3", "A3", "N4", "A4", "N34", "A34"]
    oj = e[e.MON.isin([7, 8, 9])].groupby("YR").A34.mean()
    MR = pd.read_csv(OUT/"r2_enso_model_r.csv"); MR = MR[MR.scenario == "historical"]
    wrows = []; sig2 = 2/(34-3)
    for c in CTRY:
        robs = stats.pearsonr(oj.loc[1981:2014].values, ch[c].loc[1981:2014].values)[0]
        g = MR[MR.country == c].set_index("model").loc[MODELS]
        w = np.exp(-(np.arctanh(g.r.values) - np.arctanh(robs))**2/(2*sig2)); w = w/w.sum()
        for m, rr, ww in zip(MODELS, g.r.values, w): wrows.append(dict(country=c, model=m, r_model=rr, r_obs_1981_2014=robs, weight=ww, n_eff=1/np.sum(w**2)))
    Wt = pd.DataFrame(wrows); Wt.to_csv(OUT/"r3_enso_weights.csv", index=False, float_format="%.5f")
    def wmedian(v, w):
        ok = ~np.isnan(v); v, w = v[ok], w[ok]; w = w/w.sum(); o = np.argsort(v, kind="mergesort"); cw = np.cumsum(w[o]); return v[o][np.searchsorted(cw, 0.5 - 1e-12)]
    ws = []
    for (c, R) in PRIM:
        wc = Wt[Wt.country == c].set_index("model").weight
        for trig in ["absolute", "percentile"]:
            for s in ["ssp245", "ssp585"]:
                mm = S[(S.country == c) & (S.R == R) & (S.trigger == trig) & (S.ssp == s) & (S.period == "2041-2070")].set_index("model").loc[MODELS]
                w = wc.loc[MODELS].values; epr = mm.EPR.values.astype(float)
                okw = ~np.isnan(epr)
                ws.append(dict(country=c, R=R, trigger=trig, ssp=s, gate_pass=c != "BFA", n_eff=1/np.sum(w**2),
                               unweighted_median_EPR=np.nanmedian(epr), weighted_median_EPR=wmedian(epr, w),
                               unweighted_mean_dF=mm.dF.mean(), weighted_mean_dF=np.sum(w*mm.dF.values),
                               unweighted_frac_EPR_gt1=np.mean(epr[okw] > 1), weighted_frac_EPR_gt1=np.sum(w[okw]*(epr[okw] > 1))/w[okw].sum()))
    WS = pd.DataFrame(ws); WS.to_csv(OUT/"r3_enso_weighted.csv", index=False, float_format="%.4f")
    # ---------------- A2.5 pool co-triggering ----------------
    pool = []
    # I
    EI = np.column_stack([ch[c].values < weibull_q(ch[c].values, 1/R) for c, R in PRIM]); mI = pool_metrics(EI); n = len(EI)
    bs = []
    for _ in range(B):
        st = rng.integers(0, n-4, size=int(np.ceil(n/5))); idx = np.concatenate([np.arange(s0, s0+5) for s0 in st])[:n]; bs.append(pool_metrics(EI[idx]))
    bs = pd.DataFrame(bs)
    pool.append(dict(record="I_CHIRPS_1981-2025", trigger="absolute", subset="all", stat="point", **mI))
    pool.append(dict(record="I_CHIRPS_1981-2025", trigger="absolute", subset="all", stat="boot05", **bs.quantile(.05).to_dict()))
    pool.append(dict(record="I_CHIRPS_1981-2025", trigger="absolute", subset="all", stat="boot95", **bs.quantile(.95).to_dict()))
    en = (oj.loc[1981:2025].values >= 0.5)
    pool.append(dict(record="I_CHIRPS_1981-2025", trigger="absolute", subset="ElNino", stat="point", **pool_metrics(EI[en])))
    pool.append(dict(record="I_CHIRPS_1981-2025", trigger="absolute", subset="notElNino", stat="point", **pool_metrics(EI[~en])))
    # P
    ds = xr.open_dataset(RAW/"phyda"/"phyda_ens_pdsi_jja_sahel.nc"); yrs = ds.time.values; lat, lon = ds.lat.values, ds.lon.values
    ph = {c: r2.wmean(ds.pdsi.values.astype("float64"), r2.weights(lat, lon, G[c])[0]) for c in CTRY}
    ov = (yrs >= 1981) & (yrs <= 2000); oi = (iy >= 1981) & (iy <= 2000); win = (yrs >= 1001) & (yrs <= 2000)
    pm = {"absolute": [], "percentile": []}
    for mbr in range(100):
        ca, cpz = [], []
        for c, R in PRIM:
            x_i = ch[c].values; thr = weibull_q(x_i, 1/R); xm = ph[c][mbr]
            thr_p, _ = map_threshold(thr, x_i[oi], xm[ov]); sd = xm[ov].std(ddof=1)
            ca.append(block_vm(xm, yrs, sd, 1001, 2000)[win] < thr_p); cpz.append(r2.pct_events(xm, yrs, 1001, 2000, R))
        pm["absolute"].append(pool_metrics(np.column_stack(ca))); pm["percentile"].append(pool_metrics(np.column_stack(cpz)))
    for trig in pm:
        Q = pd.DataFrame(pm[trig])
        for st, f in [("median", Q.median()), ("member05", Q.quantile(.05)), ("member95", Q.quantile(.95))]:
            pool.append(dict(record="P_PHYDA_1001-2000", trigger=trig, subset="all", stat=st, **f.to_dict()))
    # C (15 models)
    cm = []; cen = []
    for m in MODELS:
        for trig in ["absolute", "percentile"]:
            for s, per in [("ssp245", "1981-2014"), ("ssp245", "2041-2070"), ("ssp585", "2041-2070")]:
                d = ens[m][s]; a1, a2 = (1981, 2014) if per == "1981-2014" else (2041, 2070)
                E = events(d, trig, a1, a2); cm.append(dict(model=m, trigger=trig, scenario=("historical" if per == "1981-2014" else s), period=per, **pool_metrics(E)))
                nj = n34_jas(d, a1, a2) >= 0.5
                for k in range(len(nj)): cen.append(dict(model=m, trigger=trig, scenario=("historical" if per == "1981-2014" else s), period=per, elnino=bool(nj[k]), N=int(E[k].sum()), **{c: bool(E[k, i]) for i, c in enumerate(CTRY)}))
    CM = pd.DataFrame(cm); CM.to_csv(OUT/"r3_pool_cmip6_model_level.csv", index=False, float_format="%.5f")
    keys = ["P_N_ge1", "P_N_ge2", "P_N_eq3", "EN", "VarN", "VR", "P_N_ge2_indep"] + [f"co_{p[2]}" for p in PAIRS] + [f"lift_{p[2]}" for p in PAIRS]
    for (trig, sc, per), g in CM.groupby(["trigger", "scenario", "period"]):
        for st, f in [("mm_median", g[keys].median()), ("mm05", g[keys].quantile(.05)), ("mm95", g[keys].quantile(.95))]:
            pool.append(dict(record=f"C_CMIP6_{sc}_{per}", trigger=trig, subset="all", stat=st, **f.to_dict()))
    tests = []
    for trig in ["absolute", "percentile"]:
        b0 = CM[(CM.trigger == trig) & (CM.period == "1981-2014")].set_index("model").loc[MODELS]
        for s in ["ssp245", "ssp585"]:
            f1 = CM[(CM.trigger == trig) & (CM.scenario == s)].set_index("model").loc[MODELS]
            for k in ["P_N_ge2", "VR"]:
                dlt = (f1[k] - b0[k]).dropna()
                p = stats.wilcoxon(dlt.values).pvalue if np.any(dlt.values != 0) else 1.0
                tests.append(dict(trigger=trig, ssp=s, metric=k, median_change=dlt.median(), n_models=len(dlt), n_up=int((dlt > 0).sum()), n_down=int((dlt < 0).sum()), wilcoxon_p=p))
    pd.DataFrame(tests).to_csv(OUT/"r3_pool_cmip6_change_tests.csv", index=False, float_format="%.4f")
    CE = pd.DataFrame(cen); CE.to_csv(OUT/"r3_pool_cmip6_enso_years.csv", index=False)
    for (trig, sc, per, enf), g in CE.groupby(["trigger", "scenario", "period", "elnino"]):
        pool.append(dict(record=f"C_CMIP6_{sc}_{per}", trigger=trig, subset=("ElNino" if enf else "notElNino"), stat="pooled_models", **pool_metrics(g[CTRY].values)))
    # LE pool (descriptive)
    lp = []
    for (m, mem, s), d in le_ser.items():
        for trig in ["absolute", "percentile"]:
            for per, (a1, a2) in [("1981-2014", (1981, 2014)), ("2041-2070", (2041, 2070))]:
                lp.append(dict(model=m, member=mem, ssp=s, trigger=trig, period=per, **pool_metrics(events(d, trig, a1, a2))))
    LP = pd.DataFrame(lp); LP.to_csv(OUT/"r3_pool_le_member_level.csv", index=False, float_format="%.5f")
    for (m, s, trig, per), g in LP.groupby(["model", "ssp", "trigger", "period"]):
        pool.append(dict(record=f"LE_{m}_{s}_{per}", trigger=trig, subset="all", stat="member_median", **g[keys].median().to_dict()))
    PO = pd.DataFrame(pool); PO.to_csv(OUT/"r3_pool_summary.csv", index=False, float_format="%.4f")
    pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40)
    print(D.round(3).to_string()); print(WS.round(3).to_string())
    print(PO[["record", "trigger", "subset", "stat", "n_years", "P_N_ge2", "P_N_ge2_indep", "VR", "lift_TCD-BFA", "lift_TCD-NER", "lift_BFA-NER"]].round(3).to_string())
    print(pd.DataFrame(tests).round(3).to_string())

if __name__ == "__main__":
    main()
