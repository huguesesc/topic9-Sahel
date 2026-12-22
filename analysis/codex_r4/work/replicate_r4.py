"""PRELIMINARY blind A3 replication. STYLISED fixed trigger payouts, not ARC WRSI/NDVI.
Run from this directory: /workspace/.venv-rm/bin/python replicate_r4.py
All task input and output paths are confined to this directory. No networking.
"""
from pathlib import Path
import hashlib
import json
import platform
import numpy as np
import pandas as pd
import xarray as xr
import geopandas as gpd
from shapely.geometry import box, Point
from scipy import stats, signal
import scipy

ROOT = Path(__file__).resolve().parent
INP, OUT = ROOT / 'inputs', ROOT / 'out'
SEED = 20261211
RNG = np.random.default_rng(SEED)
COUNTRIES = ['TCD', 'BFA', 'NER']
CELLS = [('TCD', 4), ('TCD', 5), ('BFA', 4), ('BFA', 10), ('NER', 3)]
PRIMARY = [('TCD', 4), ('BFA', 4), ('NER', 3)]
SSPS = ['ssp245', 'ssp585']
PERIODS = [(2015, 2040), (2041, 2070)]
MODELS = ['MIROC-ES2L', 'CanESM5-CanOE', 'MCM-UA-1-0', 'GISS-E2-1-G',
          'NESM3', 'MPI-ESM1-2-LR', 'IPSL-CM6A-LR', 'FGOALS-g3', 'IITM-ESM',
          'INM-CM4-8', 'KACE-1-0-G', 'ACCESS-CM2', 'HadGEM3-GC31-LL',
          'CNRM-ESM2-1', 'FIO-ESM-2-0']
AOI_INFO = []

def save(name, rows, columns=None):
    df = rows if isinstance(rows, pd.DataFrame) else pd.DataFrame(rows)
    if columns is not None:
        df = df.reindex(columns=columns)
    df.to_csv(OUT / name, index=False, float_format='%.15g')
    return df

def weibull_q(x, p):
    s = np.sort(np.asarray(x))
    return float(np.interp(p * (len(s) + 1), np.arange(1, len(s) + 1), s))

def map_threshold(thr, inst_ov, pal_ov):
    pp = np.arange(1, len(inst_ov) + 1) / (len(inst_ov) + 1)
    p = np.interp(thr, np.sort(inst_ov), pp)
    return float(np.interp(p, pp, np.sort(pal_ov)))

def block_vm(x, years, sd_target):
    out = x.copy()
    for start in range(1001, 2001, 100):
        m = (years >= start) & (years < start + 100)
        out[m] = x[m].mean() + (x[m] - x[m].mean()) * sd_target / x[m].std(ddof=1)
    return out

def aois():
    t = gpd.read_file(f'zip://{INP}/codab/hdx_tcd_admin_boundaries.geojson.zip!tcd_admin1.geojson')
    b = gpd.read_file(f'zip://{INP}/codab/fieldmaps_bfa.shp.zip!bfa_adm1.shp')
    n = gpd.read_file(f'zip://{INP}/codab/hdx_ner_admin_boundaries.geojson.zip!ner_admin0.geojson')
    return {'TCD': t[t.adm1_pcode.isin(['TCD07','TCD06','TCD19','TCD01','TCD17'])].to_crs(4326).union_all(),
            'BFA': b[b.ADM1_PCODE.isin(['BF46','BF54','BF49','BF56'])].to_crs(4326).union_all(),
            'NER': n.to_crs(4326).union_all().intersection(box(-30, 0, 40, 17))}

WEIGHT_CACHE = {}
def spatial_weights(lat, lon, geoms, label):
    key = (tuple(lat), tuple(lon))
    if key not in WEIGHT_CACHE:
        dlat, dlon = np.abs(np.diff(lat)).mean(), np.abs(np.diff(lon)).mean()
        ww = {}
        for c, g in geoms.items():
            w = np.array([[g.contains(Point(lo, la)) for lo in lon] for la in lat], dtype=float)
            mode = 'centre'
            if w.sum() < 2:
                mode = 'area-overlap'
                w = np.array([[g.intersection(box(lo-dlon/2,la-dlat/2,lo+dlon/2,la+dlat/2)).area / (dlon*dlat)
                               for lo in lon] for la in lat])
            assert w.sum() > 0
            ww[c] = w / w.sum()
            AOI_INFO.append(dict(grid=label,country=c,mode=mode,n_cells=int((w>0).sum())))
        WEIGHT_CACHE[key] = ww
    return WEIGHT_CACHE[key]

def aggregate(da, geoms, label):
    w = spatial_weights(da.lat.values, da.lon.values, geoms, label)
    x = da.values.astype(float)
    ans = {}
    for c in COUNTRIES:
        num = np.nansum(x * w[c], axis=(-2,-1))
        den = np.sum(np.isfinite(x) * w[c], axis=(-2,-1))
        ans[c] = num / den
        assert np.isfinite(ans[c]).all(), (label,c)
    return ans

def load_model(path, geoms):
    with xr.open_dataset(path) as ds:
        yrs, mons = ds.time.dt.year.values, ds.time.dt.month.values
        assert len(np.unique(yrs*12+mons)) == len(yrs)
        pr = aggregate(ds.pr.transpose('time','lat','lon'), geoms, path.stem)
        ii = (mons>=7)&(mons<=9)
        years = np.unique(yrs[ii])
        jas = pd.DataFrame({c:[pr[c][ii & (yrs==y)].mean() for y in years] for c in COUNTRIES},index=years)
        assert all(np.sum(ii & (yrs==y)) == 3 for y in years)
        nino = pd.Series(ds.nino34_ts.values.astype(float),index=pd.MultiIndex.from_arrays([yrs,mons],names=['year','month']))
        return jas, nino

def model_enso(nino, start=1981, end=2014):
    a = nino.loc[start:end].copy()
    assert len(a) == (end-start+1)*12
    # Remove the linear trend from the monthly series within the stated period,
    # then subtract that period's month-specific climatology.
    a[:] = signal.detrend(a.values, type='linear')
    a = a - a.groupby(level='month').transform('mean')
    return a[a.index.get_level_values('month').isin([7,8,9])].groupby(level='year').mean()

def events(series, R, trigger, start=None):
    y, x = series.index.values, series.values.astype(float)
    ev = np.full(len(y),np.nan)
    price = np.full(len(y),np.nan)
    if trigger == 'absolute':
        hist = x[(y>=1981)&(y<=2014)]
        thr = weibull_q(hist,1/R)
        ev[:] = x < thr
        price[:] = (hist < thr).mean()
    else:
        for i,t in enumerate(y):
            m = ((y>=start)&(y<t)) if trigger=='expanding' else ((y>=t-30)&(y<t))
            if m.sum() < 30:
                continue
            assert m.sum() == (t-start if trigger=='expanding' else 30)
            thr = weibull_q(x[m],1/R)
            ev[i] = float(x[i] < thr)
            price[i] = (x[m]<thr).mean() if trigger=='expanding' else np.nan
    return pd.Series(ev,index=y), pd.Series(price,index=y)

def subset_events(ev, a, b):
    z = ev.loc[a:b]
    assert len(z)==b-a+1 and z.notna().all()
    return z.to_numpy(dtype=bool)

def expanding_row(series, c, R, period, start):
    ev,p = events(series,R,'expanding',start)
    a,b = period
    z = subset_events(ev,a,b)
    p0 = float(p.loc[a:b].mean())
    return dict(country=c,R=R,kf=int(z.sum()),nf=len(z),f=z.mean(),p0=p0,EPR=z.mean()/p0), z

def pool_metrics(e):
    e = np.asarray(e,dtype=float)
    n = e.sum(axis=1)
    p = e.mean(axis=0)
    den = np.sum(p*(1-p))
    pind = p[0]*p[1]*(1-p[2])+p[0]*p[2]*(1-p[1])+p[1]*p[2]*(1-p[0])+np.prod(p)
    return dict(P_N_ge1=np.mean(n>=1),P_N_ge2=np.mean(n>=2),P_N_eq3=np.mean(n==3),
                EN=n.mean(),VarN=n.var(),VR=n.var()/den if den>0 else np.nan,P_N_ge2_indep=pind,
                **{'co_TCD-BFA':np.mean(e[:,0]*e[:,1]),'co_TCD-NER':np.mean(e[:,0]*e[:,2]),'co_BFA-NER':np.mean(e[:,1]*e[:,2])},
                **{f'P_{c}':p[i] for i,c in enumerate(COUNTRIES)},
                **{f'lift_{COUNTRIES[i]}-{COUNTRIES[j]}':np.mean(e[:,i]*e[:,j])/(p[i]*p[j]) if p[i]*p[j]>0 else np.nan
                   for i,j in [(0,1),(0,2),(1,2)]})

def weighted_pool(e,w):
    p = e.mean(axis=0)
    payout = e @ w
    den = np.sum(w*w*p*(1-p))
    return dict(EP=payout.mean(),SDP=payout.std(ddof=0),VR_w=payout.var()/den if den>0 else np.nan,P_P_ge05=np.mean(payout>=0.5))

def wilcoxon(x):
    x = np.asarray(x)
    x = x[np.isfinite(x)]
    if np.all(x==0): return 1.0
    return float(stats.wilcoxon(x,alternative='two-sided',zero_method='wilcox',method='auto').pvalue)

def conditional(e,en,source,trigger,model='',member=''):
    hit = e.sum(axis=1)>=2
    en = np.asarray(en,dtype=bool)
    a,b = int(hit[en].sum()),int(hit[~en].sum())
    ne,nn = int(en.sum()),int((~en).sum())
    pe,pn = a/ne if ne else np.nan,b/nn if nn else np.nan
    row = dict(source=source,trigger=trigger,model=model,member=member,n_en=ne,P2_EN=pe,P2_not=pn,D=pe-pn)
    if source.startswith('obs'):
        row['fisher_p'] = stats.fisher_exact([[a,ne-a],[b,nn-b]],alternative='two-sided').pvalue
    return row,dict(en_hits=a,not_hits=b,n_en=ne,n_not=nn)

def weight_sets():
    a = pd.read_csv(INP/'arc_risk_pool_rows_TCD_BFA_NER.csv')
    a['year'] = a.season_or_pool.str.extract(r'(\d{4})')[0].astype(int)
    def country(s):
        s=s.upper()
        if 'BURKINA' in s: return 'BFA'
        if 'NIGER' in s: return 'NER'
        if 'TCHAD' in s or 'CHAD' in s: return 'TCD'
        raise ValueError(s)
    a['country'] = a.programme.map(country)
    a['coverage'] = a.coverage_usd.str.replace(r'[$,]','',regex=True).astype(float)
    assert a.coverage.notna().all() and (a.coverage>=0).all()
    totals = a.groupby(['year','country']).coverage.sum().unstack().reindex(index=range(2014,2027),columns=COUNTRIES).fillna(0)
    listed = a.groupby(['year','country']).size().unstack().reindex(index=range(2014,2027),columns=COUNTRIES).fillna(0)>0
    res = []
    for yr,row in totals.iterrows():
        if listed.loc[yr].sum()>=2:
            res.append(dict(weight_set=f'W1_{yr}/{str(yr+1)[-2:]}',**(row/row.sum()).to_dict()))
    w = totals.mean(); w /= w.sum()
    res.append(dict(weight_set='W2_mean_2014-2026',**w.to_dict()))
    w = listed.sum(); w = w/w.sum()
    res.append(dict(weight_set='W3_participation',**w.to_dict()))
    res.append(dict(weight_set='equal',**{c:1/3 for c in COUNTRIES}))
    save('supp_arc_coverage_totals.csv',totals.rename_axis('season_start').reset_index())
    return save('rep4_arc_weight_sets.csv',res,['weight_set']+COUNTRIES)

def main():
    OUT.mkdir(exist_ok=True)
    validate_fixtures()
    geoms = aois()
    chirps = pd.read_csv(INP/'chirps_jas_aoi_1981_2025.csv',index_col=0)[COUNTRIES]
    assert np.array_equal(chirps.index,np.arange(1981,2026))
    weights = weight_sets()
    exp_summary, mm_rows, le_rows, paleo_rows = [],[],[],[]
    pool_collections = {}  # record -> independent member/model metric dictionaries
    payout_collections = {} # (record,trigger,stat) -> event arrays, one per independent unit
    en_rows,en_counts = [],[]
    pool_boot = []
    # Instrumental.
    obs_abs = np.column_stack([chirps[c].values < weibull_q(chirps[c].values,1/R) for c,R in PRIMARY])
    obs_exp = {}
    for c,R in CELLS:
        r,e = expanding_row(chirps[c],c,R,(2013,2025),1983)
        exp_summary.append(dict(record='I_CHIRPS_2013-2025',country=c,R=R,n_years=r['nf'],f=r['f'],p0=r['p0'],EPR=r['EPR']))
        obs_exp[c,R]=e
    oe = np.column_stack([obs_exp[cell] for cell in PRIMARY])
    pool_collections['I_CHIRPS_2013-2025']=[pool_metrics(oe)]
    payout_collections['I_CHIRPS_1981-2025','absolute','point']=[obs_abs]
    payout_collections['I_CHIRPS_2013-2025','expanding','point']=[oe]
    # Circular moving-block bootstrap: supplementary I pool uncertainty only.
    boot = []
    for _ in range(2000):
        ix = ((RNG.integers(0,len(oe),size=3)[:,None]+np.arange(5))%len(oe)).ravel()[:len(oe)]
        boot.append(pool_metrics(oe[ix]))
    for stat,q in [('bootstrap05',.05),('bootstrap95',.95)]:
        pool_boot.append(dict(record='I_CHIRPS_2013-2025',stat=stat,**pd.DataFrame(boot).quantile(q).to_dict()))
    noaa = pd.read_csv(INP/'ersst5.nino.mth.91-20.ascii',sep=r'\s+',skiprows=1,header=None)
    observed_nino = noaa[noaa[1].isin([7,8,9])].groupby(0)[9].mean()
    obs_d = None
    for end in [2025,2014]:
        en = observed_nino.loc[1981:end].values>=.5
        e = obs_abs[:end-1981+1]
        row,cnt=conditional(e,en,f'obs_1981-{end}','absolute')
        en_rows.append(row); en_counts.append(dict(row,**cnt))
        if end==2025: obs_d=row['D']
    assert en_rows[0]['n_en']==9
    assert np.isclose(obs_d,4/9-6/36)
    obs_r = {c:stats.pearsonr(observed_nino.loc[1981:2014],chirps.loc[1981:2014,c]).statistic for c in COUNTRIES}
    print('PRELIMINARY: instrumental complete; loading PHYDA',flush=True)
    # Paleo: preserve true members and aggregate AOIs before trigger construction.
    with xr.open_dataset(INP/'phyda_ens_pdsi_jja_sahel.nc') as ds:
        py = ds.time.values.astype(int)
        pa = aggregate(ds.pdsi.transpose('member','time','lat','lon'),geoms,'PHYDA')
        members=ds.member.values
    for mi,member in enumerate(members):
        exps, absolutes, percentiles = {},{},{}
        for c,R in CELLS:
            series=pd.Series(pa[c][mi],index=py)
            r,e=expanding_row(series,c,R,(1001,2000),971)
            paleo_rows.append(dict(member=member,**r)); exps[c,R]=e
            if (c,R) in PRIMARY:
                ov=(py>=1981)&(py<=2000)
                thr=map_threshold(weibull_q(chirps[c].values,1/R),chirps.loc[1981:2000,c].values,series.values[ov])
                cor=block_vm(series.values,py,series.values[ov].std(ddof=1))
                absolutes[c,R]=cor[(py>=1001)&(py<=2000)]<thr
                pe,_=events(series,R,'percentile')
                percentiles[c,R]=subset_events(pe,1001,2000)
        record='P_PHYDA_1001-2000'
        e=np.column_stack([exps[cell] for cell in PRIMARY])
        pool_collections.setdefault(record,[]).append(pool_metrics(e))
        for trig,z in [('absolute',absolutes),('percentile',percentiles)]:
            payout_collections.setdefault((record,trig,'member_median'),[]).append(np.column_stack([z[cell] for cell in PRIMARY]))
    pdf=pd.DataFrame(paleo_rows)
    for (c,R),g in pdf.groupby(['country','R'],sort=False):
        exp_summary.append(dict(record='P_PHYDA_1001-2000',country=c,R=R,n_years=1000,**g[['f','p0','EPR']].median().to_dict(),n_EPR_gt1=int((g.EPR>1).sum())))
    save('supp_phyda_member_level_expanding.csv',pdf)
    print('PRELIMINARY: PHYDA complete; processing CMIP6 and LE',flush=True)
    mm_r={}
    baseline_cache={}
    plan=pd.read_csv(INP/'r3_le_plan.csv')
    assert len(plan)==97 and not plan.duplicated().any()
    mm_jobs=[('CMIP6',model,'',SSPS) for model in MODELS]
    le_jobs=[]
    for (model,member),g in plan.groupby(['model','member'],sort=True):
        assert 'historical' in set(g.exp)
        le_jobs.append(('LE',model,member,[s for s in SSPS if s in set(g.exp)]))
    for source,model,member,ssps in mm_jobs+le_jobs:
        folder=INP/('cmip6' if source=='CMIP6' else 'cmip6_le')
        prefix=model if source=='CMIP6' else f'{model}_{member}'
        hist,hn=load_model(folder/f'{prefix}_historical.nc',geoms)
        enso=model_enso(hn)
        if source=='CMIP6':
            mm_r[model]={c:stats.pearsonr(enso,hist.loc[1981:2014,c]).statistic for c in COUNTRIES}
        # Historical events and ENSO evaluated once; rolling history is 1951-1980 for 1981.
        for trig in ['absolute','percentile']:
            es=[]
            for c,R in PRIMARY:
                ev,_=events(hist[c],R,trig)
                es.append(subset_events(ev,1981,2014))
            e=np.column_stack(es)
            row,cnt=conditional(e,enso.values>=.5,source,trig,model,member)
            en_rows.append(row);en_counts.append(dict(row,**cnt))
            if source=='CMIP6':
                payout_collections.setdefault(('C_CMIP6_historical_1981-2014',trig,'mm_median'),[]).append(e)
        for ssp in ssps:
            fut,_=load_model(folder/f'{prefix}_{ssp}.nc',geoms)
            continuous=pd.concat([hist,fut])
            assert continuous.index.is_unique and np.array_equal(continuous.index,np.arange(1950,2071))
            exps={period:{} for period in PERIODS}
            for c,R in CELLS:
                for period in PERIODS:
                    r,e=expanding_row(continuous[c],c,R,period,1983)
                    row=dict(model=model,ssp=ssp,period=f'{period[0]}-{period[1]}',**r)
                    if source=='LE': row['member']=member; le_rows.append(row)
                    else: mm_rows.append(row)
                    exps[period][c,R]=e
            if source=='CMIP6':
                for period in PERIODS:
                    record=f'C_CMIP6_{ssp}_{period[0]}-{period[1]}'
                    e=np.column_stack([exps[period][cell] for cell in PRIMARY])
                    pool_collections.setdefault(record,[]).append(pool_metrics(e))
                    if period==(2041,2070):
                        payout_collections.setdefault((record,'expanding','mm_median'),[]).append(e)
                record=f'C_CMIP6_{ssp}_2041-2070'
                for trig in ['absolute','percentile']:
                    e=np.column_stack([subset_events(events(continuous[c],R,trig)[0],2041,2070) for c,R in PRIMARY])
                    payout_collections.setdefault((record,trig,'mm_median'),[]).append(e)
        print(f'PRELIMINARY: processed {source} {prefix}',flush=True)
    mm=save('rep4_cmip6_model_level_expanding.csv',mm_rows,['model','ssp','period','country','R','kf','nf','f','p0','EPR'])
    le=save('rep4_le_member_level_expanding.csv',le_rows,['model','member','ssp','period','country','R','kf','nf','f','p0','EPR'])
    # Inference: only the six predeclared late-period primary-cell tests enter Holm.
    for (ssp,period,c,R),g in mm.groupby(['ssp','period','country','R'],sort=False):
        lr=np.log(((g.kf+.5)/g.nf)/g.p0)
        exp_summary.append(dict(record=f'C_CMIP6_{ssp}_{period}',country=c,R=R,n_years=int(g.nf.iloc[0]),
                                **g[['f','p0','EPR']].median().to_dict(),n_EPR_gt1=int((g.EPR>1).sum()),wilcoxon_p=wilcoxon(lr)))
    results=pd.DataFrame(exp_summary)
    fam=results.index[results.record.isin([f'C_CMIP6_{s}_2041-2070' for s in SSPS]) & results.apply(lambda r:(r.country,r.R) in PRIMARY,axis=1)]
    assert len(fam)==6
    order=results.loc[fam,'wilcoxon_p'].sort_values().index
    adj=np.maximum.accumulate(results.loc[order,'wilcoxon_p'].values*np.arange(6,0,-1)).clip(0,1)
    results.loc[order,'wilcoxon_p_holm']=adj
    save('rep4_results_expanding.csv',results,['record','country','R','n_years','f','p0','EPR','n_EPR_gt1','wilcoxon_p','wilcoxon_p_holm'])
    # ENSO skill weights and expanding sensitivity.
    skill=[]; ens_weighted=[]; decomp=[]; le_diagnostics=[]
    for c,R in PRIMARY:
        zobs=np.arctanh(obs_r[c]); zm=np.array([np.arctanh(mm_r[m][c]) for m in MODELS])
        w=np.exp(-(zm-zobs)**2/(2*(2/31))); w/=w.sum()
        for model,wm in zip(MODELS,w):
            skill.append(dict(model=model,country=c,R=R,r_obs=obs_r[c],r_model=mm_r[model][c],weight=wm,n_eff=1/np.sum(w*w),gate_failed=c=='BFA'))
        for ssp in SSPS:
            g=mm[(mm.country==c)&(mm.R==R)&(mm.ssp==ssp)&(mm.period=='2041-2070')].set_index('model').loc[MODELS]
            d=g.f-g.p0
            v=g.EPR.to_numpy(); keep=np.isfinite(v); si=np.argsort(v[keep]); vv=v[keep][si]; ww=w[keep][si]; ww/=ww.sum()
            wm=vv[np.searchsorted(np.cumsum(ww),.5,side='left')]
            ens_weighted.append(dict(country=c,R=R,ssp=ssp,unweighted_median_EPR=g.EPR.median(),weighted_median_EPR=wm,
                                     unweighted_mean_dF=d.mean(),weighted_mean_dF=np.sum(w*d.values),weighted_frac_EPR_gt1=np.sum(w*(v>1))))
            row=dict(country=c,R=R,ssp=ssp,sigma_MM=d.std(ddof=1),mm_mean_dF=d.mean())
            variances=[]
            for model in ['CanESM5','MIROC-ES2L']:
                lg=le[(le.model==model)&(le.country==c)&(le.R==R)&(le.ssp==ssp)&(le.period=='2041-2070')]
                ld=lg.f-lg.p0; sd=ld.std(ddof=1); variances.append(sd*sd)
                row.update({f'{model}_mean_dF':ld.mean(),f'{model}_sigma_int':sd,f'{model}_frac_EPR_gt1':(lg.EPR>1).mean()})
                snr=abs(ld.mean())/sd if sd>0 else np.inf if abs(ld.mean())>0 else np.nan
                extra=dict(country=c,R=R,ssp=ssp,model=model,n=len(lg),signal_to_noise=snr,
                           frac_EPR_lt1=(lg.EPR<1).mean(),binomial_SD=np.sqrt(lg.p0.mean()*(1-lg.p0.mean())*(1/34+1/30)))
                if model=='MIROC-ES2L':
                    ref=float((lg.f-lg.p0).loc[lg.member=='r2i1p1f2'].iloc[0]); n=len(ld)
                    extra.update(r2_dF=ref,rank_strict_half_other_ties=100*((ld<ref).sum()+.5*((ld==ref).sum()-1))/n,
                                 rank_scipy=stats.percentileofscore(ld,ref,kind='rank'))
                le_diagnostics.append(extra)
            pooled=np.sqrt(np.mean(variances))
            row.update(sigma_int_pooled=pooled,internal_share_raw=pooled**2/row['sigma_MM']**2)
            decomp.append(row)
    save('rep4_enso_weighted_expanding.csv',ens_weighted)
    save('rep4_le_decomposition_expanding.csv',decomp)
    save('supp_enso_skill_weights.csv',skill)
    save('supp_le_diagnostics.csv',le_diagnostics)
    # Pool summaries: every metric is calculated before any member/model quantile.
    pool_rows=[]
    for record,ms in pool_collections.items():
        f=pd.DataFrame(ms)
        ny=13 if record.startswith('I_') else 1000 if record.startswith('P_') else 26 if record.endswith('2015-2040') else 30
        qq=[('point',None)] if record.startswith('I_') else [('median',.5),('member05',.05),('member95',.95)] if record.startswith('P_') else [('mm_median',.5),('mm05',.05),('mm95',.95)]
        for stat,q in qq:
            vals=f.iloc[0].to_dict() if q is None else f.quantile(q).to_dict()
            pool_rows.append(dict(record=record,stat=stat,n_years=ny,**vals))
    pool_schema=['record','stat','n_years','P_N_ge1','P_N_ge2','P_N_eq3','EN','VarN','VR','P_N_ge2_indep','co_TCD-BFA','co_TCD-NER','co_BFA-NER']
    save('rep4_pool_summary_expanding.csv',pool_rows,pool_schema)
    save('supp_pool_summary_with_lifts.csv',pool_rows)
    pool_units=[]
    for record,ms in pool_collections.items():
        unit_ids=['observation'] if record.startswith('I_') else list(members) if record.startswith('P_') else MODELS
        for unit,metrics in zip(unit_ids,ms):
            pool_units.append(dict(record=record,unit=unit,**metrics))
    save('supp_pool_unit_metrics.csv',pool_units)
    save('supp_instrumental_pool_bootstrap.csv',pool_boot)
    changes=[]
    for ssp in SSPS:
        a=pd.DataFrame(pool_collections[f'C_CMIP6_{ssp}_2015-2040'])
        b=pd.DataFrame(pool_collections[f'C_CMIP6_{ssp}_2041-2070'])
        assert len(a)==len(b)==15
        for metric in ['P_N_ge2','VR']:
            d=b[metric]-a[metric]
            changes.append(dict(ssp=ssp,metric=metric,median_change=d.median(),n_models=d.notna().sum(),n_up=(d>0).sum(),n_down=(d<0).sum(),wilcoxon_p=wilcoxon(d)))
    save('rep4_pool_change_tests_expanding.csv',changes)
    wp=[]
    for wrow in weights.to_dict('records'):
        w=np.array([wrow[c] for c in COUNTRIES])
        assert np.isclose(w.sum(),1)
        for (record,trig,stat),es in payout_collections.items():
            metrics=pd.DataFrame([weighted_pool(e,w) for e in es])
            vals=metrics.iloc[0].to_dict() if stat=='point' else metrics.median().to_dict()
            wp.append(dict(weight_set=wrow['weight_set'],record=record,trigger=trig,stat=stat,**vals))
    save('rep4_pool_weighted.csv',wp,['weight_set','record','trigger','stat','EP','SDP','VR_w','P_P_ge05'])
    en=save('rep4_elnino_cotrigger.csv',en_rows,['source','trigger','model','member','n_en','P2_EN','P2_not','D','fisher_p'])
    ec=pd.DataFrame(en_counts)
    ensum=[]
    for group,source,model in [('CMIP6_15','CMIP6',None),('LE_CanESM5','LE','CanESM5'),('LE_MIROC-ES2L','LE','MIROC-ES2L')]:
        for trig in ['absolute','percentile']:
            g=ec[(ec.source==source)&(ec.trigger==trig)]
            if model: g=g[g.model==model]
            ensum.append(dict(group=group,trigger=trig,n=len(g),median_D=g.D.median(),n_D_pos=(g.D>0).sum(),n_D_ge_obs=(g.D>=obs_d).sum(),
                              pooled_P2_EN=g.en_hits.sum()/g.n_en.sum(),pooled_P2_not=g.not_hits.sum()/g.n_not.sum()))
    ensum=save('rep4_elnino_cotrigger_summary.csv',ensum)
    save('supp_elnino_counts.csv',ec)
    save('supp_aoi_grid_diagnostics.csv',AOI_INFO)
    # Additional A3.1 quantities and ranges omitted from required narrow schemas.
    detail=[]
    for row in results.to_dict('records'):
        record=row['record']; c=row['country']; R=row['R']
        g=pdf[(pdf.country==c)&(pdf.R==R)] if record.startswith('P_') else mm[(mm.country==c)&(mm.R==R)&(mm.ssp==record.split('_')[2])&(mm.period==record.split('_')[3])] if record.startswith('C_') else None
        if g is None: g=pd.DataFrame([dict(f=row['f'],p0=row['p0'],EPR=row['EPR'])])
        d=g.f-g.p0
        detail.append(dict(record=record,country=c,R=R,f05=g.f.quantile(.05),f95=g.f.quantile(.95),p0_05=g.p0.quantile(.05),p0_95=g.p0.quantile(.95),
                           EPR05=g.EPR.quantile(.05),EPR95=g.EPR.quantile(.95),median_dF=d.median(),median_adequacy=(g.p0/g.f).median(),
                           median_loading=(g.EPR-1).median(),sovereign26=(.26*d).median(),donor74=(.74*d).median(),sovereign29=(.29*d).median(),donor71=(.71*d).median(),sovereign100=d.median(),
                           sign='+' if d.median()>0 else '-' if d.median()<0 else '0',
                           n_positive=(d>0).sum(),n_negative=(d<0).sum()))
    detail=save('supp_expanding_ranges_incidence.csv',detail)
    # Integrity checks include the exact row counts implied by the supplied fixed sets.
    assert len(results)==30 and len(mm)==300 and len(le)==610
    assert len(pdf)==500 and len(en)==104 and len(ensum)==6
    assert len(pool_rows)==16 and len(changes)==4
    assert len(wp)==len(weights)*12
    assert all(len(es)==(100 if record.startswith('P_') else 15 if record.startswith('C_') else 1)
               for (record,trig,stat),es in payout_collections.items())
    assert (mm.kf<=mm.nf).all() and (le.kf<=le.nf).all()
    assert np.allclose(mm.f,mm.kf/mm.nf) and np.allclose(le.f,le.kf/le.nf)
    assert np.allclose(mm.EPR,mm.f/mm.p0) and np.allclose(le.EPR,le.f/le.p0)
    # Equal-weight pool: algebraic identity versus unweighted event metrics, per unit.
    for es in payout_collections.values():
        for e in es:
            p=pool_metrics(e); q=weighted_pool(e,np.ones(3)/3)
            assert np.isclose(q['EP'],p['EN']/3)
            assert np.isclose(q['SDP'],np.sqrt(p['VarN'])/3)
            assert np.isclose(q['VR_w'],p['VR'],equal_nan=True)
            assert np.isclose(q['P_P_ge05'],p['P_N_ge2'])
    report(results,detail,ensum,en,weights,decomp,le_diagnostics)
    manifest={'status':'PRELIMINARY','payout_layer':'STYLISED fixed payouts; not ARC WRSI/NDVI',
              'seed':SEED,'validation':'all assertions passed',
              'software':{'python':platform.python_version(),'numpy':np.__version__,'pandas':pd.__version__,
                          'scipy':scipy.__version__,'xarray':xr.__version__,'geopandas':gpd.__version__},
              'code_sha256':hashlib.sha256((ROOT/'replicate_r4.py').read_bytes()).hexdigest(),
              'input_sha256':{str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest()
                              for p in sorted(INP.rglob('*')) if p.is_file()},
              'output_rows':{p.name:len(pd.read_csv(p)) for p in sorted(OUT.glob('*.csv'))}}
    (OUT/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print('PRELIMINARY: all outputs written and validation passed',flush=True)

def validate_fixtures():
    # Independent order-statistic derivation checks annual premium denominators,
    # exact-rank strictness, and a simple trend with no events.
    s=pd.Series(np.arange(43,dtype=float),index=np.arange(1983,2026))
    ev,p=events(s,4,'expanding',1983)
    for year in range(2013,2026):
        n=year-1983
        assert p.loc[year]==(int(np.ceil((n+1)/4))-1)/n and ev.loc[year]==0
    tied=pd.Series([0.]*15+[1.]*15+[0.],index=np.arange(1983,2014))
    ev,p=events(tied,4,'expanding',1983)
    assert p.loc[2013]==0 and ev.loc[2013]==0
    # Exhaustive fair independent joint states have closed-form pool metrics.
    e=np.array([[a,b,c] for a in [0,1] for b in [0,1] for c in [0,1]],dtype=bool)
    m=pool_metrics(e)
    assert m['P_N_ge2']==.5 and m['P_N_eq3']==.125 and m['VR']==1 and m['P_N_ge2_indep']==.5
    assert weighted_pool(e,np.array([.5,.25,.25]))['P_P_ge05']==.625

def report(results,detail,ensum,en,weights,decomp,le_diagnostics):
    lines=['# PRELIMINARY — blind Amendment 3 replication',
           '', 'All numbers in this report and every accompanying CSV/JSON are **PRELIMINARY**. Payouts are **STYLISED fixed payouts when rainfall/PDSI triggers fire; not ARC’s WRSI/NDVI modelled-response-cost payouts**.',
           '', '## Execution and scope', '',
           '- Offline implementation in `replicate_r4.py`; only the supplied files in this directory were inspected. No earlier analysis outputs, external paths, network requests, document searches, or contacts were used.',
           '- Run: `/workspace/.venv-rm/bin/python replicate_r4.py` from this directory. Seed: PRELIMINARY 20261211. Input hashes, CSV row counts, and validation status: `out/manifest.json`.',
           '- The supplied verified Risk Pools rows are the sole coverage evidence, as directed. Their verification is inherited from the brief; no independent document verification was attempted. Premiums and attachment points are absent and are not inferred.',
           '- The expanding trigger is the “closest reading of ARC practice (inference, not documented)”. Absolute, rolling percentile, and expanding triggers have no priority ordering. The expanding CHIRPS window is underpowered.',
           '', '## Calculation choices and ambiguities', '',
           '- All triggers use strict `<`; equality does not trigger. Weibull interpolation is exactly the supplied helper, including endpoint clamping. The year being evaluated never enters its calibration window.',
           '- Expanding starts at PRELIMINARY 1983 for CHIRPS/models and PRELIMINARY 971 for PHYDA. Premium is the arithmetic mean of the annual strict-below fractions, with denominator t−S. No nominal 1/R substitution or frozen initial premium is used.',
           '- Absolute instrumental thresholds use the full supplied CHIRPS record, including for the shorter observed ENSO reference. Historical model absolute thresholds use each model/member’s own PRELIMINARY 1981–2014 rainfall. Rolling thresholds use the preceding PRELIMINARY 30 calendar years, including the available pre-baseline model years.',
           '- PHYDA absolute uses the overlap-quantile mapped instrumental threshold and variance correction separately in PRELIMINARY 100-year blocks; target SD is each raw member’s overlap SD (sample ddof=1). Mapping uses the raw overlap, as in the supplied helper. PHYDA rolling and expanding use raw members.',
           '- AOI means use centre containment with equal weights when at least PRELIMINARY 2 cells qualify; otherwise planar area-overlap fractions in longitude/latitude, as in the helper. Missing cells contribute neither numerator nor denominator. No cosine-latitude factor is added. Only the requested countries are loaded; the helper’s out-of-scope Mali dependency is removed. Grid diagnostics are supplied.',
           '- Monthly model rainfall is already mm/day. JAS is the unweighted mean of the three monthly means. CHIRPS is already a JAS AOI series in mm/month; no cross-unit threshold comparison is made.',
           '- Model ENSO processing follows the order in §6.2: detrend the complete monthly Niño series within PRELIMINARY 1981–2014, subtract each calendar month’s climatology of that detrended series, then average JAS. Linear trend uses equally spaced monthly indices. A per-calendar-month detrend or a detrend after removing seasonal climatology would be a different reading and is not substituted. The observed ERSST reference uses the last ANOM column (Niño-3.4), with no detrending.',
           '- Historical ENSO fidelity is evaluated once per unique historical model/member, avoiding duplication across SSPs. The historical series is identical whichever SSP it is paired with; SSP245 is available for every LE member. Observations report the absolute trigger only, as specified by A3.6; rolling observations lack the required PRELIMINARY 30-year antecedent history for the requested baseline.',
           '- ENSO weighting uses observed and model correlations over PRELIMINARY 1981–2014, Fisher-z Gaussian weights with variance PRELIMINARY 2/31, normalised per country. Weighted median is the first sorted finite EPR reaching cumulative weight PRELIMINARY 0.5. BFA is included as the gate-failed sensitivity stipulated in A2.4; weighting is descriptive and is not used in other outputs.',
           '- EPR, frequency, and premium medians are taken separately across members/models; the median EPR is not the ratio of two marginal medians. Quantile ranges use NumPy/Pandas default linear interpolation. Missing marginal/variance ratios are undefined (empty CSV cells), never zero. All baseline premiums for the expanding analysis are positive.',
           '- Expanding Wilcoxon inputs are log(((kf+0.5)/nf)/p0), exactly A3.1: no continuity correction on p0 or denominator. SciPy two-sided signed-rank uses zero_method=wilcox and method=auto. Descriptive tests are supplied for early periods and secondary cells; Holm is populated only for the separate PRELIMINARY 6-test late-period primary-cell family. No tests are assigned to observation/paleo summary rows.',
           '- Count n_EPR_gt1 for paleo is the number of true members above unity; for CMIP6 it counts models; it is inapplicable to the single observed series. n_years is the length per member/model, not a pooled sample size.',
           '- LE internal SDs and multi-model SD use sample ddof=1. Pooled internal variance is the unweighted mean of the two LE variances, regardless of unequal ensemble sizes. Raw internal share may exceed unity; interpretation caps it at unity. A zero internal SD with a nonzero mean change gives infinite signal/noise, rather than a finite estimate. Supplementary diagnostics supply signal/noise, below-unity fraction, binomial-only comparison, and both pre-existing interpretations of the MIROC reference-member rank on Δf.',
           '- Pool and coverage-weighted metrics are computed for each independent member/model before taking marginal medians/ranges. Population variances/SD use ddof=0. Independence probability uses the product of the three estimated marginals. Pool change tests pair models between the early and late windows, exclude undefined changes, and count strict increases/decreases. Supplementary unit metrics and extended summaries retain the marginal probabilities and pairwise lifts omitted from the required schema; lift is undefined when either marginal is zero.',
           '- Supplemental instrumental uncertainty uses a circular moving-block bootstrap, PRELIMINARY 2000 draws and block length PRELIMINARY 5; three independently selected starts are concatenated and truncated to the observed PRELIMINARY 13 years. The required narrow pool-summary schema retains its point row. No bootstrap changes any point estimate.',
           '- Coverage sums every listed programme row, including repeated country-season names and Replica entries; none are silently deduplicated. Season is the first four digits, country follows the brief’s programme-name rules, and W1 season labels are normalised to YYYY/YY. W1 requires at least two listed countries. W2 averages all PRELIMINARY 13 seasons starting 2014 through 2026 with zeros for absence, including the entirely unlisted 2020 season. W3 counts distinct listed seasons per country, never programme rows. An unlisted country-season is zero for this weight construction, not evidence that no actual policy existed.',
           '- Weighted payout threshold is inclusive P≥0.5, with no rounding of coverage weights or payout before comparison. Equal cover makes it exactly the unweighted two-or-more event. Historical CMIP6 weighted pools are included once, under the requested historical record name, rather than duplicated by SSP.',
           '- The ENSO benchmark D_obs is recomputed at full precision from the observed counts rather than using the rounded value in the plan. Fisher tests are two-sided. Summary n is the number of independent models/members, while pooled probabilities sum successes and denominators (not averages of conditional probabilities). D≥D_obs is inclusive, D>0 is strict. Supplementary counts expose all denominators.',
           '- Schema constraints: status and payout caveats are placed here and in the manifest instead of adding columns to the requested machine-readable CSVs. Blank statistical cells mean inapplicable/undefined. Supplementary CSVs expose quantities and ranges called for by A3 but omitted from its narrow required schemas. No earlier-round deliverables or full new document search are reproduced.',
           '', '## PRELIMINARY expanding estimates', '',
           'All entries below are PRELIMINARY. STYLISED payout layer.', '',
           results[['record','country','R','f','p0','EPR','wilcoxon_p_holm']].to_markdown(index=False,floatfmt='.6g'),
           '', '## PRELIMINARY ENSO fidelity', '',
           en[en.source.str.startswith('obs')].to_markdown(index=False,floatfmt='.6g'), '', ensum.to_markdown(index=False,floatfmt='.6g')]
    obs=float(en.loc[en.source=='obs_1981-2025','D'].iloc[0])
    for row in ensum.to_dict('records'):
        if row['group']=='CMIP6_15':
            failed=row['n_D_pos'] < row['n']/2 and row['median_D'] < obs/2
            lines += ['',f"- PRELIMINARY {row['trigger']}: A3.6 joint failure criterion {'met: models do not reproduce observed El Niño co-triggering' if failed else 'not met'}. " + ('Future conditional probabilities are model properties only; unconditional future pool probabilities carry the caveat that a key observed source of co-triggering is missing.' if failed else 'This does not establish model fidelity; the diagnostic remains descriptive.')]
        else:
            lines += ['',f"- PRELIMINARY {row['group']} {row['trigger']}: share of members with D≥D_obs = {row['n_D_ge_obs']/row['n']:.6g}."]
    lines += ['', '## PRELIMINARY coverage weights', '',weights.to_markdown(index=False,floatfmt='.6g'),
              '', '## Verification', '',
              '- All expected member/model sets, evaluation lengths, unique years, finite AOI series, frequencies, premium ratios, and required row counts are asserted in code. Independent fixtures check order-statistic premium counts, threshold ties, all eight joint binary states, and an exact weighted-payout boundary.',
              '- Every equal-weight member/model weighted pool is checked against E[N]/3, SD[N]/3, unweighted VR, and P(N≥2). Observed full-record El Niño count and co-trigger difference are checked against the exact count-based reference.',
              '- No independent analyst outputs were available or inspected; agreement with another implementation is not claimed. Source hashes permit a later blind comparison.',
              '', '## Output files', '',
              '- Required outputs: the eleven `rep4_*.csv` files in `out/`, this report, and `replicate_r4.py`.',
              '- Supplemental `supp_*.csv` files: PHYDA member counts; ENSO skill weights and denominators; AOI grid diagnostics; LE diagnostics; expanding ranges, adequacy/loading and incidence; instrumental pool bootstrap; seasonal coverage totals; full per-unit pool metrics and summary lifts.',
              '- `out/manifest.json`: PRELIMINARY status, reproducibility seed, input hashes, validation result, and CSV row counts.']
    (OUT/'REPORT.md').write_text('\n'.join(lines)+'\n')

if __name__=='__main__':
    main()
