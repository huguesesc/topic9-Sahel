"""Blind PAP replication. All outputs PRELIMINARY; STYLISED unit fixed payout."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import xarray as xr
import geopandas as gpd
from shapely.geometry import box, Point
from scipy import stats
from scipy.signal import detrend
from inputs.topic03_partB_return_periods import weibull_q, map_threshold, block_vm

ROOT = Path(__file__).resolve().parent
INPUT = ROOT / 'inputs'
OUT = ROOT / 'out'
SEED = 20261211
B = 2000
RNG = np.random.default_rng(SEED)
DESIGN = {'TCD': [4, 5], 'BFA': [4, 10], 'NER': [3]}
PRIMARY = {'TCD': 4, 'BFA': 4, 'NER': 3}
MODELS = ['MIROC-ES2L', 'CanESM5-CanOE', 'MCM-UA-1-0', 'GISS-E2-1-G', 'NESM3', 'MPI-ESM1-2-LR', 'IPSL-CM6A-LR', 'FGOALS-g3', 'IITM-ESM', 'INM-CM4-8', 'KACE-1-0-G', 'ACCESS-CM2', 'HadGEM3-GC31-LL', 'CNRM-ESM2-1', 'FIO-ESM-2-0']
RESULT_COLS = 'record trigger country R f p0 EPR f_lo f_hi n_EPR_gt1 wilcoxon_p wilcoxon_p_holm'.split()
MODEL_COLS = 'model ssp period trigger country R k0 n0 kf nf p0 f EPR logr'.split()
OBS_COLS = 'country R r p_two p_one_neg spearman r_1981_2002 r_2003_2025 fisher_z_p n_elnino trig_rate_elnino trig_rate_other fisher_exact_p gate_pass'.split()
COND_COLS = 'country ssp status P_trig_EN_base P_trig_EN_fut P_trig_notEN_base P_trig_notEN_fut EPR_EN EPR_notEN'.split()


def save(name, rows, columns=None):
    df = rows if isinstance(rows, pd.DataFrame) else pd.DataFrame(rows, columns=columns)
    if columns is not None:
        df = df.reindex(columns=columns)
    df.to_csv(OUT / name, index=False, float_format='%.12g')
    return df


def aois():
    specs = [('TCD', 'hdx_tcd_admin_boundaries.geojson.zip!tcd_admin1.geojson', 'adm1_pcode', ['TCD07','TCD06','TCD19','TCD01','TCD17']),
             ('BFA', 'fieldmaps_bfa.shp.zip!bfa_adm1.shp', 'ADM1_PCODE', ['BF46','BF54','BF49','BF56']),
             ('NER', 'hdx_ner_admin_boundaries.geojson.zip!ner_admin0.geojson', None, None)]
    out = {}
    for c, path, field, codes in specs:
        d = gpd.read_file(f'zip://{INPUT}/codab/{path}')
        if field:
            d = d[d[field].isin(codes)]
            assert set(d[field]) == set(codes)
        g = d.to_crs(4326).union_all()
        out[c] = g.intersection(box(-30, 0, 40, 17)) if c == 'NER' else g
    return out


WEIGHT_INFO = []

def aggregate(da, geoms, label):
    lat, lon = da.lat.values, da.lon.values
    dy, dx = abs(np.diff(lat)).mean(), abs(np.diff(lon)).mean()
    result = {}
    for c, g in geoms.items():
        w = np.array([[float(g.contains(Point(lo, la))) for lo in lon] for la in lat])
        mode = 'centre'
        if w.sum() < 2:
            mode = 'area-overlap'
            w = np.array([[g.intersection(box(lo-dx/2, la-dy/2, lo+dx/2, la+dy/2)).area/(dx*dy) for lo in lon] for la in lat])
        assert w.sum() > 0
        w /= w.sum()
        a = da.transpose(..., 'lat', 'lon').values.astype(float)
        assert np.isfinite(a[..., w > 0]).all(), (label, c)
        result[c] = np.sum(a[..., w > 0] * w[w > 0], axis=-1)
        WEIGHT_INFO.append(dict(grid=label, country=c, mode=mode, n_cells=int((w > 0).sum()), weight_sum=w.sum()))
    return result


def moving_events(x, R):
    x = np.asarray(x)
    out = np.full(x.shape, np.nan)
    for i in range(30, x.shape[-1]):
        # np.interp equivalent to Weibull helper, vectorized across members.
        s = np.sort(x[..., i-30:i], axis=-1)
        k = 31/R
        lo = int(np.floor(k))
        q = s[..., lo-1] + (k-lo)*(s[..., lo]-s[..., lo-1])
        out[..., i] = x[..., i] < q
    return out


def cp(k,n):
    return (stats.beta.ppf(.05,k,n-k+1) if k else 0., stats.beta.ppf(.95,k+1,n-k) if k<n else 1.)


def boot_freq(events):
    # Circular moving blocks preserve all years and use exactly n observations.
    n = len(events)
    starts = RNG.integers(0,n,(B,int(np.ceil(n/5))))
    inds = ((starts[...,None]+np.arange(5)) % n).reshape(B,-1)[:,:n]
    return np.quantile(events[inds].mean(axis=1), [.05,.95])


def annual(ds, values):
    y, m = ds.time.dt.year.values, ds.time.dt.month.values
    years = np.unique(y)
    assert all(np.sum((y==yr)&np.isin(m,[7,8,9]))==3 for yr in years)
    return pd.Series([values[(y==yr)&np.isin(m,[7,8,9])].mean() for yr in years],index=years)


def monthly_anom(ds, var, start, end):
    y,m = ds.time.dt.year.values, ds.time.dt.month.values
    mask = (y>=start)&(y<=end)
    a = detrend(ds[var].values[mask].astype(float), type='linear')
    months = m[mask]
    for mon in range(1,13):
        a[months==mon] -= a[months==mon].mean()
    return y[mask], months, a


def enso_annual(ds,start,end):
    y,m,a = monthly_anom(ds,'nino34_ts',start,end)
    return pd.Series([a[(y==yr)&np.isin(m,[7,8,9])].mean() for yr in range(start,end+1)],index=range(start,end+1))


def main():
    OUT.mkdir(exist_ok=True)
    geoms = aois()
    ch = pd.read_csv(INPUT/'chirps_jas_aoi_1981_2025.csv',index_col=0)[list(DESIGN)]
    assert list(ch.index)==list(range(1981,2026)) and np.isfinite(ch.values).all()
    rows, uncertainty, thresholds = [], [], []
    abs_p0 = {}
    for c, periods in DESIGN.items():
        for R in periods:
            x = ch[c].values
            thr = weibull_q(x,1/R)
            ev = x < thr
            p0 = ev.mean(); abs_p0[c,R]=p0
            thresholds.append(dict(record='I_CHIRPS_1981-2025',country=c,R=R,threshold=thr))
            lo,hi = cp(ev.sum(),45)
            rows.append(dict(record='I_CHIRPS_1981-2025',trigger='absolute',country=c,R=R,f=p0,p0=p0,EPR=1.,f_lo=lo,f_hi=hi))
            for trigger,e in [('absolute',ev),('percentile',moving_events(x,R)[30:].astype(bool))]:
                bl,bh = boot_freq(e)
                uncertainty.append(dict(record='I_CHIRPS_1981-2025' if trigger=='absolute' else 'I_CHIRPS_2011-2025',trigger=trigger,country=c,R=R,n=len(e),k=e.sum(),cp_lo=cp(e.sum(),len(e))[0],cp_hi=cp(e.sum(),len(e))[1],bootstrap_lo=bl,bootstrap_hi=bh))
                if trigger=='percentile':
                    rows.append(dict(record='I_CHIRPS_2011-2025',trigger=trigger,country=c,R=R,f=e.mean(),p0=1/R,EPR=e.mean()*R,f_lo=bl,f_hi=bh))
    print('PRELIMINARY: instrumental complete',flush=True)
    with xr.open_dataset(INPUT/'phyda_ens_pdsi_jja_sahel.nc') as ds:
        years = ds.time.values
        paleo = aggregate(ds.pdsi,geoms,'PHYDA')
    ov = (years>=1981)&(years<=2000)
    win = (years>=1001)&(years<=2000)
    for c, periods in DESIGN.items():
        x = paleo[c]
        assert x.shape==(100,2000)
        pov=x[:,ov]; iov=ch.loc[1981:2000,c].values
        # Cache block standardized deviations; block_vm is used for point estimates.
        means=np.repeat(x[:,win].reshape(100,10,100).mean(axis=-1),100,axis=-1)
        sd=np.repeat(x[:,win].reshape(100,10,100).std(axis=-1,ddof=1),100,axis=-1)
        z=(x[:,win]-means)/sd
        for R in periods:
            thr=weibull_q(ch[c].values,1/R)
            f_abs=[]
            for member in range(100):
                pt,_=map_threshold(thr,iov,pov[member])
                cor=block_vm(x[member],years,pov[member].std(ddof=1))
                f_abs.append((cor[win]<pt).mean())
                thresholds.append(dict(record='P_PHYDA_1001-2000',country=c,R=R,member=member+1,threshold=pt))
            draws=[]
            for b in range(B):
                member=RNG.integers(100); inds=RNG.integers(20,size=20)
                pt,_=map_threshold(thr,iov[inds],pov[member,inds])
                cor=means[member]+z[member]*pov[member,inds].std(ddof=1)
                draws.append((cor<pt).mean())
            fp=moving_events(x,R)[:,win].mean(axis=1)
            for trigger,fs,dist in [('absolute',np.array(f_abs),draws),('percentile',fp,fp[RNG.integers(100,size=B)])]:
                lo,hi=np.quantile(dist,[.05,.95]); f=float(np.median(fs)); p0=abs_p0[c,R]
                rows.append(dict(record='P_PHYDA_1001-2000',trigger=trigger,country=c,R=R,f=f,p0=p0,EPR=f/p0,f_lo=lo,f_hi=hi))
                uncertainty.append(dict(record='P_PHYDA_1001-2000',trigger=trigger,country=c,R=R,n=1000,member_f_05=np.quantile(fs,.05),member_f_95=np.quantile(fs,.95),bootstrap_lo=lo,bootstrap_hi=hi))
    print('PRELIMINARY: paleo complete',flush=True)
    # Observed gate, independent of model results.
    noaa=pd.read_csv(INPUT/'ersst5.nino.mth.91-20.ascii',sep=r'\s+',skiprows=1,header=None)
    assert noaa.shape[1]==10
    nj=noaa[(noaa[0].between(1981,2025)) & noaa[1].isin([7,8,9])]
    assert nj.groupby(0).size().eq(3).all() and len(nj)==135
    en=nj.groupby(0)[9].mean().reindex(ch.index).values
    observed=[]; obs_ci=[]; running=[]; gate={}
    for c,R in PRIMARY.items():
        rain=ch[c].values
        r,p=stats.pearsonr(en,rain); p1=p/2 if r<0 else 1-p/2
        gate[c]=bool(r<0 and p1<.10)
        r1=stats.pearsonr(en[:22],rain[:22]).statistic; r2=stats.pearsonr(en[22:],rain[22:]).statistic
        zp=2*stats.norm.sf(abs((np.arctanh(r1)-np.arctanh(r2))/np.sqrt(1/19+1/20)))
        event=rain<weibull_q(rain,1/R); el=en>=.5
        table=[[np.sum(event&el),np.sum(~event&el)],[np.sum(event&~el),np.sum(~event&~el)]]
        observed.append(dict(country=c,R=R,r=r,p_two=p,p_one_neg=p1,spearman=stats.spearmanr(en,rain).statistic,r_1981_2002=r1,r_2003_2025=r2,fisher_z_p=zp,n_elnino=int(el.sum()),trig_rate_elnino=event[el].mean(),trig_rate_other=event[~el].mean(),fisher_exact_p=stats.fisher_exact(table).pvalue,gate_pass=gate[c]))
        ci=np.tanh(np.arctanh(r)+np.array([-1,1])*stats.norm.ppf(.95)/np.sqrt(45-3))
        obs_ci.append(dict(country=c,R=R,r_lo=ci[0],r_hi=ci[1]))
        for start in range(1981,2006):
            i=start-1981
            running.append(dict(country=c,start=start,end=start+20,r=stats.pearsonr(en[i:i+21],rain[i:i+21]).statistic))
    save('rep_enso_observed.csv',observed,OBS_COLS)
    save('supp_enso_observed_ci.csv',obs_ci);save('supp_enso_running_r.csv',running)
    models=[]; correlations=[]; tscheck=[]; cond_counts={}
    for model in MODELS:
        with xr.open_dataset(INPUT/f'cmip6/{model}_historical.nc') as ds:
            hist=ds.load()
        hg=aggregate(hist.pr,geoms,model)
        hy={c:annual(hist,hg[c]) for c in DESIGN}
        he=enso_annual(hist,1981,2014)
        for c in DESIGN:
            correlations.append(dict(model=model,scenario='historical',period='1981-2014',country=c,r=stats.pearsonr(he,hy[c].loc[1981:2014]).statistic))
        if model in ['MCM-UA-1-0','GISS-E2-1-G']:
            with xr.open_dataset(INPUT/f'cmip6/{model}_historical_tos.nc') as tos:
                ty,tm,ta=monthly_anom(hist,'nino34_ts',1950,2014)
                oy,om,oa=monthly_anom(tos,'nino34_tos',1950,2014)
                assert np.array_equal(ty,oy) and np.array_equal(tm,om)
                tscheck.append(dict(model=model,r_monthly_anom=stats.pearsonr(ta,oa).statistic))
        for ssp in ['ssp245','ssp585']:
            with xr.open_dataset(INPUT/f'cmip6/{model}_{ssp}.nc') as ds:
                future=ds.load()
            fg=aggregate(future.pr,geoms,model+'_'+ssp)
            fe=enso_annual(future,2041,2070)
            for c,periods in DESIGN.items():
                fy=annual(future,fg[c]); series=pd.concat([hy[c],fy])
                assert list(series.index)==list(range(1950,2071)) and np.isfinite(series).all()
                correlations.append(dict(model=model,scenario=ssp,period='2041-2070',country=c,r=stats.pearsonr(fe,fy.loc[2041:2070]).statistic))
                for R in periods:
                    thr=weibull_q(hy[c].loc[1981:2014].values,1/R)
                    thresholds.append(dict(record='C_CMIP6',model=model,country=c,R=R,threshold=thr)) if ssp=='ssp245' else None
                    for trigger in ['absolute','percentile']:
                        events=pd.Series((series.values<thr).astype(float) if trigger=='absolute' else moving_events(series.values,R),index=series.index)
                        base=events.loc[1981:2014]; k0=int(base.sum()); n0=len(base); p0=k0/n0
                        for start,end in [(2041,2070),(2015,2040)]:
                            ev=events.loc[start:end]; kf=int(ev.sum()); nf=len(ev); f=kf/nf
                            logr=np.log(((kf+.5)/(nf+1))/((k0+.5)/(n0+1)))
                            models.append(dict(model=model,ssp=ssp,period=f'{start}-{end}',trigger=trigger,country=c,R=R,k0=k0,n0=n0,kf=kf,nf=nf,p0=p0,f=f,EPR=(f/p0 if p0 else (np.inf if f else np.nan)),logr=logr))
                        if R==PRIMARY[c] and trigger=='absolute' and gate[c]:
                            b=base.values.astype(bool); f=events.loc[2041:2070].values.astype(bool)
                            be=he.values>=.5; ef=fe.values>=.5
                            cond_counts.setdefault((c,ssp),[]).append([np.sum(b&be),be.sum(),np.sum(f&ef),ef.sum(),np.sum(b&~be),(~be).sum(),np.sum(f&~ef),(~ef).sum()])
        hist.close(); future.close()
        print(f'PRELIMINARY: model {model} complete',flush=True)
    md=save('rep_cmip6_model_level.csv',models,MODEL_COLS)
    sampling=[]
    for a in models:
        lo,hi=cp(a['kf'],a['nf'])
        qlo,qhi=stats.binom.ppf([.025,.975],a['nf'],a['p0'])
        sampling.append(dict(model=a['model'],ssp=a['ssp'],period=a['period'],trigger=a['trigger'],country=a['country'],R=a['R'],future_frequency_cp90_lo=lo,future_frequency_cp90_hi=hi,null_count95_lo=qlo,null_count95_hi=qhi,null_frequency95_lo=qlo/a['nf'],null_frequency95_hi=qhi/a['nf'],lower_null_change=qlo/a['nf']-a['p0'],upper_null_change=qhi/a['nf']-a['p0']))
    save('supp_cmip6_binomial_sampling.csv',sampling)
    model_ranges=[]
    for keys,g in md.groupby(['ssp','period','trigger','country','R'],sort=True):
        ssp,period,trigger,c,R=keys
        p=stats.wilcoxon(g.logr,alternative='two-sided',zero_method='wilcox',method='auto').pvalue if np.any(g.logr!=0) else 1.
        record=f'C_CMIP6_{ssp}_{period}'
        rows.append(dict(record=record,trigger=trigger,country=c,R=R,f=g.f.median(),p0=g.p0.median(),EPR=g.EPR.median(),n_EPR_gt1=int((g.EPR>1).sum()),wilcoxon_p=p))
        vals=np.sort(g.EPR.dropna().values)
        q=np.interp((len(vals)-1)*np.array([.05,.95]),np.arange(len(vals)),vals)
        model_ranges.append(dict(record=record,trigger=trigger,country=c,R=R,EPR_05=q[0],EPR_95=q[1],underpowered=bool(q[0]<=1<=q[1]),baseline_binomial_sd_median=np.median(np.sqrt(g.p0*(1-g.p0)/g.nf)),normal_90_halfwidth_median=stats.norm.ppf(.95)*np.median(np.sqrt(g.p0*(1-g.p0)/g.nf))))
    res=pd.DataFrame(rows).reindex(columns=RESULT_COLS)
    primary=res.index[res.record.str.contains('2041-2070') & res.apply(lambda a: a.R==PRIMARY[a.country],axis=1)]
    assert len(primary)==12
    order=sorted(primary,key=lambda i:res.loc[i,'wilcoxon_p'])
    adjusted=np.maximum.accumulate([(12-j)*res.loc[i,'wilcoxon_p'] for j,i in enumerate(order)])
    for i,p in zip(order,adjusted):res.loc[i,'wilcoxon_p_holm']=min(1,p)
    save('rep_results.csv',res,RESULT_COLS)
    cr=save('rep_enso_model_r.csv',correlations,'model scenario period country r'.split())
    save('supp_enso_model_summary.csv',cr.groupby(['scenario','period','country']).r.agg(r_median='median',n_r_negative=lambda a:int((a<0).sum())).reset_index())
    save('rep_ts_tos_check.csv',tscheck,['model','r_monthly_anom'])
    cond=[]; cond_ci=[]
    def conditional(a):
        sums=a.sum(axis=0).astype(float)
        probs=np.divide(sums[::2],sums[1::2],out=np.full(4,np.nan),where=sums[1::2]>0)
        return np.r_[probs,np.divide(probs[[1,3]],probs[[0,2]],out=np.full(2,np.nan),where=probs[[0,2]]>0)]
    metrics=COND_COLS[3:]
    for c in DESIGN:
        for ssp in ['ssp245','ssp585']:
            row=dict(country=c,ssp=ssp,status='gate failed')
            if gate[c]:
                a=np.array(cond_counts[c,ssp]);assert a.shape==(15,8)
                row.update(status='gate passed',**dict(zip(metrics,conditional(a))))
                draws=np.array([conditional(a[RNG.integers(15,size=15)]) for _ in range(B)])
                for j,metric in enumerate(metrics):
                    lo,hi=np.nanquantile(draws[:,j],[.05,.95]);cond_ci.append(dict(country=c,ssp=ssp,metric=metric,lo=lo,hi=hi))
            cond.append(row)
    save('rep_enso_conditional.csv',cond,COND_COLS)
    save('supp_enso_conditional_ci.csv',cond_ci,['country','ssp','metric','lo','hi'])
    save('supp_uncertainty.csv',uncertainty);save('supp_cmip6_ranges_power.csv',model_ranges)
    save('supp_thresholds.csv',thresholds);save('supp_grid_weights.csv',WEIGHT_INFO)
    incidence=[]
    for _,a in res.iterrows():
        for share in [.26,.29,1.]:
            # CMIP summaries use medians of model-level derived quantities.
            if a.record.startswith('C_'):
                ssp=a.record.split('_')[2];period=a.record.split('_')[3]
                g=md[(md.ssp==ssp)&(md.period==period)&(md.trigger==a.trigger)&(md.country==a.country)&(md.R==a.R)]
                delta=(g.f-g.p0).median(); adequacy=(g.p0/g.f).median()
                loading=(g.EPR-1).median()
            else:
                delta=a.f-a.p0;adequacy=a.p0/a.f if a.f else np.inf;loading=a.EPR-1
            incidence.append(dict(record=a.record,trigger=a.trigger,country=a.country,R=a.R,sovereign_share=share,premium_adequacy=adequacy,required_loading=loading,sign='+' if delta>0 else ('-' if delta<0 else '0'),repricing_increment=delta,pool_increment_if_not_repriced=delta,sovereign_increment=share*delta,donor_increment=(1-share)*delta))
    save('supp_adequacy_incidence.csv',incidence)
    (OUT/'README.md').write_text('All numbers in every CSV in this directory are **PRELIMINARY**. Every payout/pricing table uses a **STYLISED fixed unit payout when the trigger fires**, not ARC’s WRSI/NDVI modelled-response-cost model. See REPORT.md for definitions, ambiguity resolutions and limitations. Numeric CSV columns retain the exact requested schemas.\n')
    validate(res,md,observed,cr,cond,tscheck)
    report(res,md,observed,model_ranges,tscheck)


def validate(res,md,observed,cr,cond,checks):
    assert len(res)==60 and len(md)==600 and len(observed)==3 and len(cr)==135 and len(cond)==6 and len(checks)==2
    assert not res.duplicated(['record','trigger','country','R']).any()
    assert not md.duplicated(['model','ssp','period','trigger','country','R']).any()
    assert np.allclose(md.EPR,md.f/md.p0,equal_nan=True)
    assert np.allclose(md.f,md.kf/md.nf) and np.allclose(md.p0,md.k0/md.n0)
    assert md.groupby(['ssp','period','trigger','country','R']).size().eq(15).all()
    assert res[['f','p0']].apply(lambda a:a.between(0,1).all()).all()
    assert res.wilcoxon_p_holm.notna().sum()==12
    assert not md.drop(columns='EPR').isna().any().any()
    assert ((md.EPR.isna()) == ((md.p0==0)&(md.f==0))).all()
    (OUT/'validation.json').write_text(json.dumps({'label':'PRELIMINARY','status':'passed','results_rows':len(res),'model_rows':len(md),'observed_rows':len(observed),'model_correlation_rows':len(cr),'conditional_rows':len(cond),'ts_tos_rows':len(checks),'primary_holm_tests':12},indent=2)+'\n')


def report(res,md,observed,ranges,checks):
    primary=res[res.record.str.contains('2041-2070') & res.apply(lambda a:a.R==PRIMARY[a.country],axis=1)]
    text='''# PRELIMINARY — blind replication report

All numbers in this report and its linked CSV files are **PRELIMINARY**. The contract is **STYLISED: a fixed unit payout when a rainfall/PDSI trigger fires. It is not ARC's WRSI/NDVI modelled-response-cost model**.

## Implementation and ambiguity resolutions

- Scope: local supplied inputs only; no network, external scripts/results, or outside-directory inspection. MLI excluded. Model list and AOI codes follow the PAP. The supplied topic-03 helper functions `weibull_q`, `map_threshold`, and `block_vm` are reused without modification; AOI construction omits the out-of-scope Mali file and adapts local paths.
- Events use strict `<` throughout: the PAP says “below”. The topic-03 main routine sometimes uses `<=`, but that is not its threshold-mapping helper. No threshold ties were promoted to events.
- AOI centres use geometry.contains; fewer than two centres invokes the topic-03 planar longitude/latitude cell-overlap fraction, normalized to sum to one. No cosine latitude factor is added to this specified rule. Only positive-weight cells enter the sum, avoiding NaN-times-zero ocean contamination. Every positive-weight value must be finite. Grid diagnostics are in supp_grid_weights.csv.
- Seasons are unweighted arithmetic means of July, August and September monthly means, matching “JAS mean”; monthly day weighting is unspecified and was not introduced. Supplied Niño area means are used directly because spatial ts/tos fields are not supplied.
- Instrumental absolute frequency and its pure premium use all available years. Percentile evaluation uses the prescribed final window and nominal premium 1/R. `rep_results` absolute instrumental bounds are exact two-sided Clopper–Pearson bounds. Percentile bounds are block bootstrap bounds. Both CP and circular moving-block bootstrap intervals are in supp_uncertainty.csv; blocks have the specified length, are sampled with replacement, and are truncated to the evaluation length. Percentile-event bootstrap operates on the evaluated event series with its thresholds fixed, rather than inventing a longer calibration record.
- Paleo absolute point estimates: map the fixed full-instrumental threshold using each member’s uncorrected overlap; correct each century about its own mean to that member’s overlap sample SD (ddof=1); compare the corrected series to the mapped threshold. This matches the cited topic-03 analyse helper. Each uncertainty draw samples a real member and paired overlap indices, remaps the unchanged instrumental threshold and recomputes overlap SD. It does not replace the evaluation time series with resampled overlap values.
- Paleo percentile uses raw member series with all preceding years available. Its overlap bootstrap has no effect because neither calibration mapping nor variance correction enters this trigger. Thus its interval draws a member and uses that member’s full-window frequency, without adding an unspecified temporal bootstrap. Paleo premiums for both triggers use the instrumental absolute frequency, as PAP section 4 specifies. No synthetic pseudo-ensemble is used.
- CMIP baseline percentile events use the continuous historical record, and future events use concatenated historical plus the relevant SSP. The baseline has sufficient antecedent years. Absolute thresholds are each model’s own baseline Weibull quantile. Counts, uncorrected frequencies, and uncorrected EPR are distinct from the test statistic: continuity correction is (k+0.5)/(n+1) separately for baseline and future. Wilcoxon is two-sided, zero_method=wilcox, SciPy method=auto; only the declared primary family receives Holm adjustment. Other tests are descriptive. A zero baseline is not smoothed in the reported EPR: positive future frequency / zero is infinity; zero / zero is blank. Medians and inter-model quantiles omit undefined ratios; extended-real interpolation preserves infinite endpoints. n_EPR_gt1 counts strictly greater ratios including infinity. The corrected log statistic remains finite for every model. These cases are explicitly listed below.
- CMIP summary f, p0 and EPR are separate medians; the ratio of median frequencies need not equal median EPR. Inter-model EPR bounds and the specified underpowered flag are in supp_cmip6_ranges_power.csv. The reported binomial noise floor is sqrt(p0*(1-p0)/nf); its normal central interval half-width is also given. supp_cmip6_binomial_sampling.csv additionally gives exact future-frequency Clopper–Pearson bounds and central binomial null count/frequency bounds at a descriptive 95% level, with their distance from baseline frequency. This is sampling noise, not a fully specified significance-and-power minimum detectable effect, which the PAP does not define.
- Observed ENSO uses the last (Niño-3.4 ANOM) NOAA column with the supplied climatology, without detrending the observed rainfall or index. Pearson CI uses the Fisher-z normal approximation. The gate uses the explicitly directional one-sided p-value, not half of a two-sided p-value regardless of sign. The stability test is two-sided and uses independent Fisher-z variances. Running correlations use every complete consecutive window. Observed trigger-rate tests use only the declared primary R per country and are two-sided Fisher exact tests.
- Model ENSO anomalies: within each analysis period, first remove one linear trend from the full monthly Niño series, then subtract each calendar month's climatology, then average JAS. Rainfall is not detrended because the PAP only directs detrending the Niño series. Historical correlations occur once per model with scenario=historical; future correlations have the relevant SSP. The ts/tos check uses the full supplied historical period and the same monthly-anomaly procedure. A failed check flags the ENSO arm; the PAP does not specify substituting tos for other models.
- Conditional pricing pools model-year counts within ENSO states and takes future probability / baseline probability for each state. El Niño uses the observed gate threshold on each model’s period-specific JAS anomalies. Cluster bootstrap resamples whole paired baseline/future model records with replacement, recomputes pooled probabilities, and uses percentile bounds. Gate-failed countries retain rows with blank numeric entries; these are not zero probabilities. Undefined ratios would be blank and excluded from percentile calculation. Intervals, when applicable, are in supp_enso_conditional_ci.csv.
- All derived adequacy/incidence quantities requested by the PAP are provided in supp_adequacy_incidence.csv, including all sovereign-share scenarios. CMIP derived quantities are medians after computing within model, omitting undefined ratios and retaining infinities; donor/sovereign increments retain their sign (negative values represent savings). These are arithmetic scenarios, not estimated fiscal outcomes.
- Exact requested CSV schemas are preserved; the PRELIMINARY and STYLISED labels are attached by this report and README.md rather than inserting strings into numeric columns. Blank inference entries mean not applicable or outside the primary family. CMIP f_lo/f_hi are blank, as the brief permits; inter-model EPR ranges are supplied separately.

## PRELIMINARY primary CMIP results — STYLISED fixed unit payout

'''
    text+=primary[['record','trigger','country','R','f','p0','EPR','n_EPR_gt1','wilcoxon_p','wilcoxon_p_holm']].to_markdown(index=False,floatfmt='.5g')
    text+='\n\n## PRELIMINARY zero-baseline model cells — STYLISED fixed unit payout\n\n'+md[md.p0==0].to_markdown(index=False,floatfmt='.5g')
    text+='\n\n## PRELIMINARY ENSO gate\n\n'+pd.DataFrame(observed)[['country','r','p_one_neg','gate_pass']].to_markdown(index=False,floatfmt='.5g')
    text+='\n\n## PRELIMINARY ts/tos check\n\n'+pd.DataFrame(checks).to_markdown(index=False,floatfmt='.6g')
    text+='\n\nENSO arm flag: '+('FAILED ts/tos check.' if any(a['r_monthly_anom']<.95 for a in checks) else 'both ts/tos correlations meet the predeclared threshold.')
    text+='''

## Delivery and limits

- Main outputs: rep_results.csv, rep_cmip6_model_level.csv, rep_enso_observed.csv, rep_enso_model_r.csv, rep_enso_conditional.csv, rep_ts_tos_check.csv.
- Supplementary outputs: uncertainty, model ranges/power, exact binomial sampling bounds, thresholds, grid weights, observed correlation intervals, running correlations, model correlation summaries, conditional cluster-bootstrap intervals, adequacy/incidence, and validation.json.
- Validation checks row counts, uniqueness, complete model groups, finite weighted inputs, frequency/count identities, EPR identities and primary-family size. Run with `/workspace/.venv-rm/bin/python replicate_r2.py` from this directory. The random generator uses the PAP seed and the specified bootstrap draw count.
- No independent author outputs were supplied or inspected. Cross-implementation agreement cannot be assessed here, so no result is designated a confirmed finding.
- Basis risk remains uncomputed as predeclared. Instrumental percentile results are underpowered because of their short window. Countries are never pooled as independent units. No abstract or causal attribution is supplied. No figures were required by the blind-output brief; numeric diagnostics are delivered as editable tables.
'''
    (OUT/'REPORT.md').write_text(text)


if __name__=='__main__':
    main()
