"""Topic 09 round 4 — implements PAP Amendment 3. All outputs PRELIMINARY. STYLISED payout layer (NOT ARC WRSI/NDVI).
Expanding-window trigger = 'closest reading of ARC practice (inference, not documented)'."""
import sys, warnings, re
from pathlib import Path
import numpy as np, pandas as pd, xarray as xr
from scipy import stats
warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[1]; RAW = ROOT/"data"/"raw"; OUT = ROOT/"data"
sys.path.insert(0, str(ROOT/"analysis"))
import r2_analysis as r2, r3_analysis as r3
from partB_return_periods import weibull_q
SEED = 20261211; B = 2000; rng = np.random.default_rng(SEED)
CELLS = r2.CELLS; PRIM = r3.PRIM; MODELS = r2.MODELS; CTRY = r3.CTRY
PERIODS = {"2041-2070": (2041, 2070), "2015-2040": (2015, 2040)}
LABEL = "expanding (closest reading of ARC practice; inference, not documented)"
ch = r3.ch; iy = r3.iy

def expanding(x, years, S, a1, a2, R, minlen=30):
    fire, p0 = [], []
    for t in range(a1, a2 + 1):
        w = (years >= S) & (years <= t - 1); assert w.sum() >= minlen, (t, w.sum())
        xw = x[w]; thr = weibull_q(xw, 1/R); i = np.where(years == t)[0][0]
        fire.append(x[i] < thr); p0.append(np.mean(xw < thr))
    return np.array(fire), np.array(p0)

def wmedian(v, w):
    ok = ~np.isnan(v); v, w = v[ok], w[ok]; w = w/w.sum(); o = np.argsort(v, kind="mergesort"); cw = np.cumsum(w[o]); return v[o][np.searchsorted(cw, 0.5 - 1e-12)]

def wpool(E, w):
    E = np.asarray(E, float); w = np.asarray(w, float); P = E @ w; p = E.mean(0)
    den = np.sum(w**2 * p*(1-p))
    return dict(EP=P.mean(), SDP=P.std(), VR_w=P.var()/den if den > 0 else np.nan, P_P_ge05=np.mean(P >= 0.5 - 1e-12))

def main():
    rows = []
    # ---------- A3.1 instrumental ----------
    for c, R, primary in CELLS:
        fi, p0i = expanding(ch[c].values, iy, 1983, 2013, 2025, R); k = int(fi.sum()); n = len(fi); lo, hi = r2.cp(k, n)
        rows.append(dict(record="I_CHIRPS_2013-2025", trigger="expanding", country=c, R=R, primary=primary, n_years=n, kf=k, f=k/n, p0=p0i.mean(),
                         EPR=(k/n)/p0i.mean(), f_lo=lo, f_hi=hi, note="underpowered (13 y)"))
    # ---------- PHYDA ----------
    ds = xr.open_dataset(RAW/"phyda"/"phyda_ens_pdsi_jja_sahel.nc"); yrs = ds.time.values; lat, lon = ds.lat.values, ds.lon.values
    ph = {c: r2.wmean(ds.pdsi.values.astype("float64"), r2.weights(lat, lon, r3.G[c])[0]) for c in CTRY}
    phev = {}
    for c, R, primary in CELLS:
        ff, pp = [], []
        for m in range(100):
            fe, p0e = expanding(ph[c][m], yrs, 971, 1001, 2000, R); ff.append(fe.mean()); pp.append(p0e.mean())
            if primary: phev[(c, m)] = fe
        ff, pp = np.array(ff), np.array(pp); ep = ff/pp
        rows.append(dict(record="P_PHYDA_1001-2000", trigger="expanding", country=c, R=R, primary=primary, n_years=1000, f=np.median(ff), p0=np.median(pp),
                         EPR=np.median(ep), f_lo=np.quantile(ff, .05), f_hi=np.quantile(ff, .95), EPR_member05=np.quantile(ep, .05), EPR_member95=np.quantile(ep, .95)))
    # ---------- CMIP6 15 models ----------
    ens = {m: {s: r3.series(RAW/"cmip6"/f"{m}_historical.nc", RAW/"cmip6"/f"{m}_{s}.nc") for s in ["ssp245", "ssp585"]} for m in MODELS}
    def model_rows(d, extra):
        out = []
        for c, R, primary in CELLS:
            for per, (a1, a2) in PERIODS.items():
                fe, p0e = expanding(d["ser"][c], d["years"], 1983, a1, a2, R); kf = int(fe.sum()); nf = len(fe); p0 = p0e.mean()
                out.append(dict(**extra, period=per, trigger="expanding", country=c, R=R, primary=primary, kf=kf, nf=nf, f=kf/nf, p0=p0, EPR=(kf/nf)/p0,
                                dF=kf/nf - p0, logr=np.log(((kf + .5)/nf)/p0)))
        return out
    mr = []
    for m in MODELS:
        for s in ["ssp245", "ssp585"]: mr += model_rows(ens[m][s], dict(model=m, ssp=s))
    M = pd.DataFrame(mr); M.to_csv(OUT/"r4_cmip6_model_level_expanding.csv", index=False, float_format="%.5f")
    for (s, per, c, R), g in M.groupby(["ssp", "period", "country", "R"]):
        p = stats.wilcoxon(g.logr.values).pvalue if np.any(g.logr.values != 0) else 1.0
        rows.append(dict(record=f"C_CMIP6_{s}_{per}", trigger="expanding", country=c, R=R, primary=bool(g.primary.iloc[0]), n_years=int(g.nf.iloc[0]),
                         f=g.f.median(), p0=g.p0.median(), EPR=g.EPR.median(), EPR_mm05=g.EPR.quantile(.05), EPR_mm95=g.EPR.quantile(.95), n_models=len(g),
                         n_EPR_gt1=int((g.EPR > 1).sum()), n_EPR_lt1=int((g.EPR < 1).sum()), wilcoxon_p=p))
    Rz = pd.DataFrame(rows)
    fam = Rz.record.str.contains("2041-2070") & Rz.primary & Rz.record.str.startswith("C_")
    Rz.loc[fam, "wilcoxon_p_holm"] = r2.holm(Rz.loc[fam, "wilcoxon_p"].values)
    Rz["sign"] = np.where(Rz.EPR > 1, "+ underpriced", np.where(Rz.EPR < 1, "- overpriced", "0"))
    Rz["delta_per_unit"] = Rz.f - Rz.p0
    for sh in r2.S_SHARES: Rz[f"sovereign_share_s{sh}"] = sh*Rz.delta_per_unit; Rz[f"donor_share_s{sh}"] = (1-sh)*Rz.delta_per_unit
    Rz["label"] = LABEL
    Rz.to_csv(OUT/"r4_results_expanding.csv", index=False, float_format="%.5f")
    # ---------- A3.2 ENSO weighting ----------
    Wt = pd.read_csv(OUT/"r3_enso_weights.csv"); ws = []
    for c, R in PRIM:
        w = Wt[Wt.country == c].set_index("model").weight.loc[MODELS].values
        for s in ["ssp245", "ssp585"]:
            g = M[(M.country == c) & (M.R == R) & (M.ssp == s) & (M.period == "2041-2070")].set_index("model").loc[MODELS]; e = g.EPR.values.astype(float)
            ws.append(dict(country=c, R=R, trigger="expanding", ssp=s, gate_pass=c != "BFA", unweighted_median_EPR=np.nanmedian(e), weighted_median_EPR=wmedian(e, w),
                           unweighted_mean_dF=g.dF.mean(), weighted_mean_dF=np.sum(w*g.dF.values), unweighted_frac_EPR_gt1=np.mean(e > 1), weighted_frac_EPR_gt1=np.sum(w*(e > 1))))
    pd.DataFrame(ws).to_csv(OUT/"r4_enso_weighted_expanding.csv", index=False, float_format="%.4f")
    # ---------- A3.3 LE ----------
    P = pd.read_csv(OUT/"feasibility"/"r3_le_plan.csv")[["model", "member", "exp"]].drop_duplicates(); lr = []; le = {}
    for (m, mem), g in P.groupby(["model", "member"]):
        for s in [e for e in g.exp if e != "historical"]:
            d = r3.series(RAW/"cmip6_le"/f"{m}_{mem}_historical.nc", RAW/"cmip6_le"/f"{m}_{mem}_{s}.nc"); le[(m, mem, s)] = d
            lr += model_rows(d, dict(model=m, member=mem, ssp=s))
    L = pd.DataFrame(lr); L.to_csv(OUT/"r4_le_member_level_expanding.csv", index=False, float_format="%.5f")
    dec = []
    for c, R in PRIM:
        for s in ["ssp245", "ssp585"]:
            mm = M[(M.country == c) & (M.R == R) & (M.ssp == s) & (M.period == "2041-2070")]; sMM = mm.dF.std(ddof=1)
            row = dict(country=c, R=R, trigger="expanding", ssp=s, sigma_MM=sMM, mm_mean_dF=mm.dF.mean()); vint = []
            for lm in ["CanESM5", "MIROC-ES2L"]:
                g = L[(L.model == lm) & (L.country == c) & (L.R == R) & (L.ssp == s) & (L.period == "2041-2070")]
                sd = g.dF.std(ddof=1); vint.append(sd**2)
                row.update({f"{lm}_n": len(g), f"{lm}_mean_dF": g.dF.mean(), f"{lm}_sigma_int": sd, f"{lm}_frac_EPR_gt1": (g.EPR > 1).mean(), f"{lm}_frac_EPR_lt1": (g.EPR < 1).mean()})
            row["sigma_int_pooled"] = np.sqrt(np.mean(vint)); row["internal_share_raw"] = np.mean(vint)/sMM**2
            dec.append(row)
    pd.DataFrame(dec).to_csv(OUT/"r4_le_decomposition_expanding.csv", index=False, float_format="%.4f")
    # ---------- A3.4 pool on expanding ----------
    def ev_exp(d, a1, a2): return np.column_stack([expanding(d["ser"][c], d["years"], 1983, a1, a2, R)[0] for c, R in PRIM])
    pool = []
    EIx = np.column_stack([expanding(ch[c].values, iy, 1983, 2013, 2025, R)[0] for c, R in PRIM])
    pool.append(dict(record="I_CHIRPS_2013-2025", trigger="expanding", stat="point", **r3.pool_metrics(EIx)))
    Q = pd.DataFrame([r3.pool_metrics(np.column_stack([phev[(c, m)] for c, R in PRIM])) for m in range(100)])
    for st, f in [("median", Q.median()), ("member05", Q.quantile(.05)), ("member95", Q.quantile(.95))]: pool.append(dict(record="P_PHYDA_1001-2000", trigger="expanding", stat=st, **f.to_dict()))
    cm = []; evC = {}
    for m in MODELS:
        for s in ["ssp245", "ssp585"]:
            for per, (a1, a2) in PERIODS.items():
                E = ev_exp(ens[m][s], a1, a2); evC[(m, s, per)] = E; cm.append(dict(model=m, scenario=s, period=per, trigger="expanding", **r3.pool_metrics(E)))
    CM = pd.DataFrame(cm); CM.to_csv(OUT/"r4_pool_cmip6_model_level_expanding.csv", index=False, float_format="%.5f")
    keys = ["P_N_ge1", "P_N_ge2", "P_N_eq3", "EN", "VarN", "VR", "P_N_ge2_indep"] + [f"co_{p[2]}" for p in r3.PAIRS] + [f"lift_{p[2]}" for p in r3.PAIRS]
    for (s, per), g in CM.groupby(["scenario", "period"]):
        for st, f in [("mm_median", g[keys].median()), ("mm05", g[keys].quantile(.05)), ("mm95", g[keys].quantile(.95))]:
            pool.append(dict(record=f"C_CMIP6_{s}_{per}", trigger="expanding", stat=st, **f.to_dict()))
    pd.DataFrame(pool).to_csv(OUT/"r4_pool_summary_expanding.csv", index=False, float_format="%.4f")
    tests = []
    for s in ["ssp245", "ssp585"]:
        a = CM[(CM.scenario == s) & (CM.period == "2015-2040")].set_index("model").loc[MODELS]; b = CM[(CM.scenario == s) & (CM.period == "2041-2070")].set_index("model").loc[MODELS]
        for k in ["P_N_ge2", "VR"]:
            dl = (b[k] - a[k]).dropna(); p = stats.wilcoxon(dl.values).pvalue if np.any(dl.values != 0) else 1.0
            tests.append(dict(trigger="expanding", ssp=s, metric=k, median_change=dl.median(), n_models=len(dl), n_up=int((dl > 0).sum()), n_down=int((dl < 0).sum()), wilcoxon_p=p))
    pd.DataFrame(tests).to_csv(OUT/"r4_pool_change_tests_expanding.csv", index=False, float_format="%.4f")
    # ---------- A3.5 ARC coverage weights ----------
    A = pd.read_csv(OUT/"arc_risk_pool_rows_TCD_BFA_NER.csv")
    A["cov_usd"] = A.coverage_usd.str.replace(r"[$,]", "", regex=True).astype(float)
    A["season"] = A.season_or_pool.str.slice(0, 4).astype(int)
    def ctry(p):
        p = p.upper()
        return "BFA" if "BURKINA" in p else "NER" if "NIGER" in p else "TCD" if ("TCHAD" in p or "CHAD" in p) else None
    A["country"] = A.programme.map(ctry)
    CS = A.groupby(["season", "country"])["cov_usd"].sum().unstack().reindex(columns=CTRY).fillna(0.0)
    WS = []
    for yr, r in CS.iterrows():
        if (r > 0).sum() >= 2: WS.append(dict(weight_set=f"W1_{yr}/{str(yr+1)[2:]}", **{c: r[c]/r.sum() for c in CTRY}, **{f"cov_{c}": r[c] for c in CTRY}))
    allS = pd.Index(range(2014, 2027)); CSa = CS.reindex(allS).fillna(0.0); mcov = CSa.mean()
    WS.append(dict(weight_set="W2_mean_2014-2026", **{c: mcov[c]/mcov.sum() for c in CTRY}, **{f"cov_{c}": mcov[c] for c in CTRY}))
    npart = (CSa > 0).sum(); WS.append(dict(weight_set="W3_participation", **{c: npart[c]/npart.sum() for c in CTRY}, **{f"cov_{c}": npart[c] for c in CTRY}))
    WS.append(dict(weight_set="equal", **{c: 1/3 for c in CTRY}))
    WSd = pd.DataFrame(WS); WSd.to_csv(OUT/"r4_arc_weight_sets.csv", index=False, float_format="%.5f")
    # event sets
    def abs_ev(d, a1, a2): return r3.events(d, "absolute", a1, a2)
    def pct_ev(d, a1, a2): return r3.events(d, "percentile", a1, a2)
    EIa = np.column_stack([ch[c].values < weibull_q(ch[c].values, 1/R) for c, R in PRIM])
    from partB_return_periods import map_threshold, block_vm
    ov = (yrs >= 1981) & (yrs <= 2000); oi = (iy >= 1981) & (iy <= 2000); win = (yrs >= 1001) & (yrs <= 2000)
    phA, phP = [], []
    for m in range(100):
        ca, cp_ = [], []
        for c, R in PRIM:
            x_i = ch[c].values; thr = weibull_q(x_i, 1/R); xm = ph[c][m]; thr_p, _ = map_threshold(thr, x_i[oi], xm[ov]); sd = xm[ov].std(ddof=1)
            ca.append(block_vm(xm, yrs, sd, 1001, 2000)[win] < thr_p); cp_.append(r2.pct_events(xm, yrs, 1001, 2000, R))
        phA.append(np.column_stack(ca)); phP.append(np.column_stack(cp_))
    wrows = []
    for _, wsr in WSd.iterrows():
        w = np.array([wsr[c] for c in CTRY])
        def add(record, trig, stat, d): wrows.append(dict(weight_set=wsr.weight_set, record=record, trigger=trig, stat=stat, **d))
        add("I_CHIRPS_1981-2025", "absolute", "point", wpool(EIa, w)); add("I_CHIRPS_2013-2025", "expanding", "point", wpool(EIx, w))
        for trig, lst in [("absolute", phA), ("percentile", phP)]: add("P_PHYDA_1001-2000", trig, "member_median", pd.DataFrame([wpool(E, w) for E in lst]).median().to_dict())
        for trig, fn in [("absolute", abs_ev), ("percentile", pct_ev)]:
            add("C_CMIP6_historical_1981-2014", trig, "mm_median", pd.DataFrame([wpool(fn(ens[m]["ssp245"], 1981, 2014), w) for m in MODELS]).median().to_dict())
        for s in ["ssp245", "ssp585"]:
            for trig, fn in [("absolute", abs_ev), ("percentile", pct_ev)]:
                add(f"C_CMIP6_{s}_2041-2070", trig, "mm_median", pd.DataFrame([wpool(fn(ens[m][s], 2041, 2070), w) for m in MODELS]).median().to_dict())
            add(f"C_CMIP6_{s}_2041-2070", "expanding", "mm_median", pd.DataFrame([wpool(evC[(m, s, "2041-2070")], w) for m in MODELS]).median().to_dict())
    WP = pd.DataFrame(wrows); WP.to_csv(OUT/"r4_pool_weighted.csv", index=False, float_format="%.4f")
    # ---------- A3.6 El Nino co-triggering ----------
    oj = r3.pd.read_csv(RAW/"enso"/"ersst5.nino.mth.91-20.ascii", sep=r"\s+"); oj.columns = ["YR", "MON", "N12", "A12", "N3", "A3", "N4", "A4", "N34", "A34"]
    oj = oj[oj.MON.isin([7, 8, 9])].groupby("YR").A34.mean()
    co = []
    for nm, a1, a2 in [("obs_1981-2025", 1981, 2025), ("obs_1981-2014", 1981, 2014)]:
        sel = (iy >= a1) & (iy <= a2); N = EIa[sel].sum(1); en = oj.loc[a1:a2].values >= 0.5
        tab = [[int(((N >= 2) & en).sum()), int(((N < 2) & en).sum())], [int(((N >= 2) & ~en).sum()), int(((N < 2) & ~en).sum())]]
        co.append(dict(source=nm, trigger="absolute", n_en=int(en.sum()), P2_EN=(N[en] >= 2).mean(), P2_not=(N[~en] >= 2).mean(), D=(N[en] >= 2).mean() - (N[~en] >= 2).mean(), fisher_p=stats.fisher_exact(tab).pvalue))
    D_obs = co[0]["D"]
    def cot(d, trig, src, extra):
        E = r3.events(d, trig, 1981, 2014); N = E.sum(1); en = r3.n34_jas(d, 1981, 2014) >= 0.5
        p1 = (N[en] >= 2).mean() if en.any() else np.nan; p2 = (N[~en] >= 2).mean()
        return dict(source=src, trigger=trig, **extra, n_en=int(en.sum()), k2_en=int((N[en] >= 2).sum()), k2_not=int((N[~en] >= 2).sum()), n_not=int((~en).sum()), P2_EN=p1, P2_not=p2, D=p1 - p2)
    for m in MODELS:
        for trig in ["absolute", "percentile"]: co.append(cot(ens[m]["ssp245"], trig, "CMIP6", dict(model=m)))
    for (m, mem, s), d in le.items():
        if s != "ssp245": continue
        for trig in ["absolute", "percentile"]: co.append(cot(d, trig, "LE", dict(model=m, member=mem)))
    CO = pd.DataFrame(co); CO.to_csv(OUT/"r4_elnino_cotrigger.csv", index=False, float_format="%.4f")
    summ = []
    for trig in ["absolute", "percentile"]:
        g = CO[(CO.source == "CMIP6") & (CO.trigger == trig)]
        pooled_en = g.k2_en.sum()/g.n_en.sum(); pooled_not = g.k2_not.sum()/g.n_not.sum()
        r_ = dict(group="CMIP6_15", trigger=trig, n=len(g), median_D=g.D.median(), n_D_pos=int((g.D > 0).sum()), n_D_ge_obs=int((g.D >= D_obs - 1e-12).sum()),
                  pooled_P2_EN=pooled_en, pooled_P2_not=pooled_not, pooled_D=pooled_en - pooled_not, D_obs=D_obs)
        r_["reproduces_obs"] = not ((r_["n_D_pos"] < len(g)/2) and (r_["median_D"] < D_obs/2)); summ.append(r_)
        for lm in ["CanESM5", "MIROC-ES2L"]:
            h = CO[(CO.source == "LE") & (CO.trigger == trig) & (CO.model == lm)]
            summ.append(dict(group=f"LE_{lm}", trigger=trig, n=len(h), median_D=h.D.median(), n_D_pos=int((h.D > 0).sum()), n_D_ge_obs=int((h.D >= D_obs - 1e-12).sum()),
                             pooled_P2_EN=h.k2_en.sum()/h.n_en.sum(), pooled_P2_not=h.k2_not.sum()/h.n_not.sum(), pooled_D=h.k2_en.sum()/h.n_en.sum() - h.k2_not.sum()/h.n_not.sum(), D_obs=D_obs))
    SM = pd.DataFrame(summ); SM.to_csv(OUT/"r4_elnino_cotrigger_summary.csv", index=False, float_format="%.4f")
    pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40)
    print(Rz[["record", "country", "R", "primary", "n_years", "f", "p0", "EPR", "f_lo", "f_hi", "EPR_mm05", "EPR_mm95", "n_EPR_gt1", "wilcoxon_p", "wilcoxon_p_holm", "sign"]].round(3).to_string())
    print(pd.DataFrame(ws).round(3).to_string()); print(pd.DataFrame(dec).round(3).to_string())
    print(pd.DataFrame(pool)[["record", "stat", "n_years", "P_N_ge2", "P_N_ge2_indep", "P_N_eq3", "EN", "VarN", "VR"]].round(3).to_string()); print(pd.DataFrame(tests).round(3).to_string())
    print(WSd.round(3).to_string()); print(WP.round(3).to_string()); print(CO[CO.source.str.startswith("obs")].round(3).to_string()); print(SM.round(3).to_string())

if __name__ == "__main__":
    main()
