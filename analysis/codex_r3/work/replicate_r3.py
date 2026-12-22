#!/usr/bin/env python3
"""Independent blind replication. ALL numerical outputs PRELIMINARY.
STYLISED fixed unit payout per triggered country; not ARC WRSI/NDVI.
Run from this directory: /workspace/.venv-rm/bin/python replicate_r3.py
No network, external data, or prior-round outputs are used.
"""
from pathlib import Path
import importlib.util
import json
import os
# Keep all explicitly created caches within the authorised directory.
os.environ['MPLCONFIGDIR'] = str(Path(__file__).resolve().parent / '.mplconfig')
import numpy as np
import pandas as pd
import xarray as xr
import geopandas as gpd
from shapely.geometry import box, Point
from scipy import stats, signal
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
INPUT = ROOT / 'inputs'
OUT = ROOT / 'out'
SEED = 20261211
B = 2000
COUNTRIES = ['TCD', 'BFA', 'NER']
CELLS = [('TCD',4),('TCD',5),('BFA',4),('BFA',10),('NER',3)]
PRIMARY = [('TCD',4),('BFA',4),('NER',3)]
PERIODS = [('2041-2070',2041,2070),('2015-2040',2015,2040)]
SSPS = ['ssp245','ssp585']
TRIGGERS = ['absolute','percentile']
MODELS = ['MIROC-ES2L','CanESM5-CanOE','MCM-UA-1-0','GISS-E2-1-G','NESM3',
          'MPI-ESM1-2-LR','IPSL-CM6A-LR','FGOALS-g3','IITM-ESM','INM-CM4-8',
          'KACE-1-0-G','ACCESS-CM2','HadGEM3-GC31-LL','CNRM-ESM2-1','FIO-ESM-2-0']
METRICS = ['n_years','P_N_ge1','P_N_ge2','P_N_eq3','EN','VarN','VR','P_N_ge2_indep',
           'co_TCD-BFA','co_TCD-NER','co_BFA-NER','lift_TCD-BFA','lift_TCD-NER','lift_BFA-NER']
SPREAD = ['model','ssp','period','trigger','country','R','k0','n0','kf','nf','p0','f','EPR',
          'mean_bias_pct','mean_change_pct']
SPEC = importlib.util.spec_from_file_location('topic03_local', INPUT/'topic03_partB_return_periods.py')
HELP = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(HELP)
weibull_q, map_threshold, block_vm = HELP.weibull_q, HELP.map_threshold, HELP.block_vm
AUDIT, WEIGHT_INFO = [], []
WEIGHT_CACHE = {}


def save(rows, name, columns=None):
    df = rows if isinstance(rows,pd.DataFrame) else pd.DataFrame(rows)
    if columns is not None:
        df = df.reindex(columns=columns)
    df.to_csv(OUT/name,index=False,float_format='%.12g')
    return df


def geometries():
    def read(archive, name):
        return gpd.read_file(f'zip://{INPUT}/codab/{archive}!{name}').to_crs(4326)
    t = read('hdx_tcd_admin_boundaries.geojson.zip','tcd_admin1.geojson')
    t = t[t.adm1_pcode.isin(['TCD07','TCD06','TCD19','TCD01','TCD17'])]
    b = read('fieldmaps_bfa.shp.zip','bfa_adm1.shp')
    b = b[b.ADM1_PCODE.isin(['BF46','BF54','BF49','BF56'])]
    n = read('hdx_ner_admin_boundaries.geojson.zip','ner_admin0.geojson')
    assert len(t)==5 and len(b)==4
    return {'TCD':t.union_all(),'BFA':b.union_all(),
            'NER':n.union_all().intersection(box(-30,0,40,17))}


def weights(lat, lon, geoms):
    key = (tuple(lat),tuple(lon))
    if key in WEIGHT_CACHE:
        return WEIGHT_CACHE[key]
    dlat,dlon = np.abs(np.diff(lat)).mean(),np.abs(np.diff(lon)).mean()
    result=[]
    for c in COUNTRIES:
        g=geoms[c]
        w=np.array([[float(g.contains(Point(lo,la))) for lo in lon] for la in lat])
        mode='centre'
        if w.sum()<2:
            mode='area-overlap'
            w=np.array([[g.intersection(box(lo-dlon/2,la-dlat/2,lo+dlon/2,la+dlat/2)).area/(dlon*dlat)
                         for lo in lon] for la in lat])
        assert w.sum()>0
        WEIGHT_INFO.append(dict(grid_id=len(WEIGHT_CACHE),country=c,n_lat=len(lat),n_lon=len(lon),
                                n_positive_cells=int((w>0).sum()),mode=mode))
        result.append(w/w.sum())
    result=np.array(result)
    WEIGHT_CACHE[key]=result
    return result


def aggregate(a, w):
    # Positive-weight cells must be finite; ocean NaNs carry exactly zero weight.
    assert np.isfinite(a[...,w>0]).all()
    return np.sum(a[...,w>0].astype(np.float64)*w[w>0],axis=-1)


def read_cmip(path, geoms):
    with xr.open_dataset(path) as ds:
        assert ds.pr.attrs['units']=='mm/day'
        y=ds.time.dt.year.values.astype(int)
        m=ds.time.dt.month.values.astype(int)
        w=weights(ds.lat.values,ds.lon.values,geoms)
        pr=ds.pr.transpose('time','lat','lon').values
        vals=np.column_stack([aggregate(pr,wc) for wc in w])
        rain=pd.DataFrame(vals,index=pd.MultiIndex.from_arrays([y,m],names=['year','month']),columns=COUNTRIES)
        assert not rain.index.duplicated().any()
        assert (rain.groupby(level=0).size()==12).all()
        jas=rain.loc[m>=7].loc[lambda d:d.index.get_level_values('month')<=9].groupby(level='year').mean()
        nino=pd.DataFrame({'year':y,'month':m,'ts':ds.nino34_ts.values.astype(float)})
    return jas,nino


def nino_jas(monthly, start, end):
    d=monthly[monthly.year.between(start,end)].copy()
    assert len(d)==12*(end-start+1)
    d['anom']=signal.detrend(d.ts.to_numpy(),type='linear')
    d['anom']-=d.groupby('month').anom.transform('mean')
    s=d[d.month.between(7,9)].groupby('year').anom.mean()
    assert len(s)==end-start+1
    return s


def moving_events(series,R):
    x=series.to_numpy()
    result=np.full(len(x),np.nan)
    for i in range(30,len(x)):
        assert series.index[i]-series.index[i-30]==30
        result[i]=x[i]<weibull_q(x[i-30:i],1/R)
    return pd.Series(result,index=series.index)


def events(series,c,R):
    base=series.loc[1981:2014]
    assert len(base)==34
    threshold=weibull_q(base.to_numpy(),1/R)
    return {'absolute':(series<threshold).astype(float), 'percentile':moving_events(series,R)},threshold


def member_analysis(model,member,folder,exps,geoms,ch):
    prefix=model if member is None else f'{model}_{member}'
    hist,ni=read_cmip(folder/f'{prefix}_historical.nc',geoms)
    assert list(hist.index)==list(range(1950,2015))
    hist_nino=nino_jas(ni,1981,2014)
    model_r={c:stats.pearsonr(hist_nino,hist.loc[1981:2014,c]).statistic for c in COUNTRIES}
    rows,pool_rows,pool_data=[],[],{}
    for ssp in SSPS:
        if ssp not in exps: continue
        fut,nif=read_cmip(folder/f'{prefix}_{ssp}.nc',geoms)
        assert list(fut.index)==list(range(2015,2071))
        full=pd.concat([hist,fut])
        ev={tr:{} for tr in TRIGGERS}
        for c,R in CELLS:
            country_events,threshold=events(full[c],c,R)
            if ssp==exps[0] or ssp=='ssp245':
                AUDIT.append(dict(model=model,member=member or '',country=c,R=R,
                                  baseline='1981-2014',threshold_mm_day=threshold,
                                  baseline_mean_mm_day=hist.loc[1981:2014,c].mean()))
            for tr,e in country_events.items():
                b=e.loc[1981:2014]
                assert b.notna().all()
                if (c,R) in PRIMARY: ev[tr][c]=e
                k0,n0=int(b.sum()),len(b)
                for period,a,z in PERIODS:
                    ff=e.loc[a:z]
                    assert ff.notna().all()
                    kf,nf=int(ff.sum()),len(ff)
                    p0,f=k0/n0,kf/nf
                    row=dict(model=model,ssp=ssp,period=period,trigger=tr,country=c,R=R,
                             k0=k0,n0=n0,kf=kf,nf=nf,p0=p0,f=f,EPR=f/p0 if p0 else np.nan)
                    if member is not None: row['member']=member
                    else:
                        # CHIRPS average monthly totals -> daily-equivalent at 92/3 d/month.
                        obs_daily=ch.loc[1981:2014,c].mean()/(92/3)
                        bm=hist.loc[1981:2014,c].mean()
                        row.update(mean_bias_pct=100*(bm/obs_daily-1),
                                   mean_change_pct=100*(full.loc[a:z,c].mean()/bm-1))
                    rows.append(row)
        for scenario,period,a,z,nino in [('historical','1981-2014',1981,2014,hist_nino),
                                          (ssp,'2041-2070',2041,2070,nino_jas(nif,2041,2070))]:
            for tr in TRIGGERS:
                # Historical pool only once for a member/model, not once per SSP.
                if scenario=='historical' and (tr,scenario) in pool_data: continue
                e=np.column_stack([ev[tr][c].loc[a:z].values for c in COUNTRIES]).astype(bool)
                state=nino.to_numpy()>=0.5
                pool_data[tr,scenario]=(e,state)
                r=dict(model=model,trigger=tr,scenario=scenario,period=period,**pool_metrics(e))
                if member is not None:r['member']=member
                pool_rows.append(r)
    return rows,model_r,pool_rows,pool_data


def pool_metrics(e):
    n=len(e)
    if not n:return dict.fromkeys(METRICS,np.nan)|{'n_years':0}
    p=e.mean(axis=0)
    N=e.sum(axis=1)
    v=float(N.var(ddof=0));den=float(np.sum(p*(1-p)))
    out=dict(n_years=n,P_N_ge1=np.mean(N>=1),P_N_ge2=np.mean(N>=2),P_N_eq3=np.mean(N==3),
             EN=N.mean(),VarN=v,VR=v/den if den else np.nan,
             P_N_ge2_indep=p[0]*p[1]+p[0]*p[2]+p[1]*p[2]-2*np.prod(p))
    for i,j in [(0,1),(0,2),(1,2)]:
        pair=f'{COUNTRIES[i]}-{COUNTRIES[j]}'
        co=np.mean(e[:,i]&e[:,j]);out['co_'+pair]=co
        out['lift_'+pair]=co/(p[i]*p[j]) if p[i]*p[j] else np.nan
    return out


def quantile_summary(df,q):
    # n_years denotes sample length, never a percentile's interpolated sample size.
    return {k:float(np.nanquantile(df[k],q)) if df[k].notna().any() else np.nan for k in METRICS}


def safe_wilcoxon(x):
    x=np.asarray(x);x=x[np.isfinite(x)]
    return float(stats.wilcoxon(x,alternative='two-sided',method='auto').pvalue) if np.any(x) else 1.


def main():
    OUT.mkdir(exist_ok=True)
    rng=np.random.default_rng(SEED)
    geoms=geometries()
    ch=pd.read_csv(INPUT/'chirps_jas_aoi_1981_2025.csv',index_col=0)[COUNTRIES]
    assert list(ch.index)==list(range(1981,2026)) and ch.notna().all().all()
    cpc=pd.read_csv(INPUT/'ersst5.nino.mth.91-20.ascii',sep=r'\s+',skiprows=1,header=None)
    obs=cpc[cpc[1].between(7,9)].groupby(0)[9].mean()
    assert obs.loc[1981:2025].notna().all()
    obs_state=obs.loc[1981:2025].to_numpy()>=.5
    assert obs_state.sum()==9
    plan=pd.read_csv(INPUT/'r3_le_plan.csv')
    assert not plan.duplicated(['model','member','exp']).any()
    print('PRELIMINARY: processing 15 CMIP6 models',flush=True)
    all_rows,rs,pool_rows,pool_cache=[],{},[],{}
    for model in MODELS:
        rows,r,pr,pc=member_analysis(model,None,INPUT/'cmip6',SSPS,geoms,ch)
        all_rows+=rows;rs[model]=r;pool_rows+=pr;pool_cache[model]=pc
    spread=save(all_rows,'rep3_per_model_spread.csv',SPREAD)
    pool_model=save(pool_rows,'rep3_pool_cmip6_model_level.csv',['model','trigger','scenario','period']+METRICS)
    print('PRELIMINARY: processing large ensembles',flush=True)
    le_rows,le_pool=[],[]
    for (model,member),p in plan.groupby(['model','member'],sort=True):
        exps=p.exp.tolist(); assert 'historical' in exps
        rows,_,pr,_=member_analysis(model,member,INPUT/'cmip6_le',exps,geoms,ch)
        le_rows+=rows;le_pool+=pr
    le=save(le_rows,'rep3_le_member_level.csv',['model','member']+SPREAD[1:-2])
    save(le_pool,'rep3_pool_le_member_level.csv',['model','member','trigger','scenario','period']+METRICS)
    decomp,binomial=[],[]
    for c,R in PRIMARY:
        for tr in TRIGGERS:
            for ssp in SSPS:
                m=spread.query('country==@c and R==@R and trigger==@tr and ssp==@ssp and period=="2041-2070"')
                delta=m.f-m.p0
                row=dict(country=c,R=R,trigger=tr,ssp=ssp,sigma_MM=delta.std(ddof=1),mm_mean_dF=delta.mean())
                variances=[]
                for L in ['CanESM5','MIROC-ES2L']:
                    d=le.query('model==@L and country==@c and R==@R and trigger==@tr and ssp==@ssp and period=="2041-2070"')
                    df=d.f-d.p0;sd=df.std(ddof=1);mean=df.mean()
                    variances.append(sd**2)
                    row.update({L+'_n':len(d),L+'_mean_dF':mean,L+'_sigma_int':sd,
                                L+'_SNR':abs(mean)/sd if sd else (np.inf if mean else np.nan),
                                L+'_frac_EPR_gt1':(d.EPR>1).mean(),L+'_frac_EPR_lt1':(d.EPR<1).mean()})
                    p=d.p0.mean()
                    binomial.append(dict(country=c,R=R,trigger=tr,ssp=ssp,model=L,mean_p0=p,
                                         binomial_only_SD_dF=np.sqrt(p*(1-p)/34+p*(1-p)/30)))
                    if L=='MIROC-ES2L':
                        value=delta[m.model=='MIROC-ES2L'].iloc[0]
                        row['MIROC_r2_rank_pct']=stats.percentileofscore(df,value,kind='rank')
                        reuse=d[d.member=='r2i1p1f2'].iloc[0]
                        mm=m[m.model=='MIROC-ES2L'].iloc[0]
                        assert reuse.k0==mm.k0 and reuse.kf==mm.kf
                var=np.mean(variances)
                row['sigma_int_pooled']=np.sqrt(var)
                row['internal_share_raw']=var/row['sigma_MM']**2
                decomp.append(row)
    dc=['country','R','trigger','ssp','sigma_MM','mm_mean_dF']
    for L in ['CanESM5','MIROC-ES2L']:
        dc += [L+'_'+x for x in ['n','mean_dF','sigma_int','SNR','frac_EPR_gt1','frac_EPR_lt1']]
    dc+=['sigma_int_pooled','internal_share_raw','MIROC_r2_rank_pct']
    decomposition=save(decomp,'rep3_le_decomposition.csv',dc)
    save(binomial,'rep3_le_binomial_comparison.csv')
    wrows,weighted,gate_rows=[],[],[]
    for c,R in PRIMARY:
        r_obs=stats.pearsonr(obs.loc[1981:2014],ch.loc[1981:2014,c]).statistic
        gate=stats.pearsonr(obs.loc[1981:2025],ch[c])
        gate_rows.append(dict(country=c,r_1981_2025=gate.statistic,two_sided_p=gate.pvalue,
                              gate_pass=bool(gate.statistic<0 and gate.pvalue<.10),BFA_flag='gate failed' if c=='BFA' else ''))
        rm=np.array([rs[m][c] for m in MODELS])
        z=np.arctanh(np.clip(rm,-1+1e-12,1-1e-12))
        zo=np.arctanh(np.clip(r_obs,-1+1e-12,1-1e-12))
        w=np.exp(-(z-zo)**2/(2*(2/31)));w/=w.sum();neff=1/np.sum(w*w)
        wd=dict(zip(MODELS,w))
        for model,r,weight in zip(MODELS,rm,w):
            wrows.append(dict(country=c,model=model,r_model=r,r_obs_1981_2014=r_obs,weight=weight,n_eff=neff))
        for tr in TRIGGERS:
            for ssp in SSPS:
                d=spread.query('country==@c and R==@R and trigger==@tr and ssp==@ssp and period=="2041-2070"').copy()
                dw=d.model.map(wd).to_numpy();delta=(d.f-d.p0).to_numpy();e=d.EPR.to_numpy()
                mask=~np.isnan(e);order=np.argsort(e[mask]);ew=e[mask][order];ww=dw[mask][order];ww/=ww.sum()
                weighted.append(dict(country=c,R=R,trigger=tr,ssp=ssp,unweighted_median_EPR=d.EPR.median(),
                                     weighted_median_EPR=ew[np.searchsorted(np.cumsum(ww),.5)],
                                     unweighted_mean_dF=delta.mean(),weighted_mean_dF=np.sum(dw*delta),
                                     weighted_frac_EPR_gt1=np.sum(dw[mask]*(e[mask]>1))/dw[mask].sum()))
    save(wrows,'rep3_enso_weights.csv',['country','model','r_model','r_obs_1981_2014','weight','n_eff'])
    save(weighted,'rep3_enso_weighted.csv',['country','R','trigger','ssp','unweighted_median_EPR','weighted_median_EPR',
                                          'unweighted_mean_dF','weighted_mean_dF','weighted_frac_EPR_gt1'])
    save(gate_rows,'rep3_enso_gate_diagnostic.csv')
    print('PRELIMINARY: pool summaries and bootstrap',flush=True)
    summary=[]
    ie=np.column_stack([(ch[c]<weibull_q(ch[c].values,1/R)).values for c,R in PRIMARY])
    for subset in ['all','ElNino','notElNino']:
        mask=np.ones(45,dtype=bool) if subset=='all' else (obs_state if subset=='ElNino' else ~obs_state)
        base=dict(record='I_CHIRPS_1981-2025',trigger='absolute',subset=subset)
        point=pool_metrics(ie[mask]);summary.append(dict(base,stat='point',**point))
        draws=[]
        for b in range(B):
            starts=rng.integers(0,45,size=9)
            idx=((starts[:,None]+np.arange(5))%45).ravel()
            draws.append(pool_metrics(ie[idx][mask[idx]]))
        boot=pd.DataFrame(draws)
        for stat,q in [('boot05',.05),('boot95',.95)]:
            v=quantile_summary(boot,q);v['n_years']=point['n_years']
            summary.append(dict(base,stat=stat,**v))
    with xr.open_dataset(INPUT/'phyda_ens_pdsi_jja_sahel.nc') as ds:
        py=ds.time.values.astype(int)
        pw=weights(ds.lat.values,ds.lon.values,geoms)
        a=ds.pdsi.transpose('member','time','lat','lon').values
        pal=np.stack([aggregate(a,w) for w in pw],axis=-1)
    assert pal.shape==(100,2000,3) and np.isfinite(pal).all()
    pmetrics=[]
    for member in range(100):
        ev={tr:[] for tr in TRIGGERS}
        for ci,(c,R) in enumerate(PRIMARY):
            x=pal[member,:,ci]
            overlap=(py>=1981)&(py<=2000)
            threshold,_=map_threshold(weibull_q(ch[c].values,1/R),ch.loc[1981:2000,c].values,x[overlap])
            corrected=block_vm(x,py,x[overlap].std(ddof=1),1001,2000,100)
            ev['absolute'].append(corrected[py>=1001]<threshold)
            moving=moving_events(pd.Series(x,index=py),R).loc[1001:2000].values
            assert np.isfinite(moving).all()
            ev['percentile'].append(moving.astype(bool))
        for tr in TRIGGERS:
            pmetrics.append(dict(member=member+1,trigger=tr,**pool_metrics(np.column_stack(ev[tr]))))
    pm=save(pmetrics,'rep3_pool_phyda_member_level.csv')
    for tr in TRIGGERS:
        p=pm[pm.trigger==tr]
        for stat,q in [('median',.5),('member05',.05),('member95',.95)]:
            summary.append(dict(record='P_PHYDA_1001-2000',trigger=tr,subset='all',stat=stat,**quantile_summary(p,q)))
    for scenario,period in [('historical','1981-2014'),('ssp245','2041-2070'),('ssp585','2041-2070')]:
        for tr in TRIGGERS:
            d=pool_model.query('scenario==@scenario and trigger==@tr')
            for stat,q in [('mm_median',.5),('mm05',.05),('mm95',.95)]:
                summary.append(dict(record=f'C_CMIP6_{scenario}_{period}',trigger=tr,subset='all',stat=stat,**quantile_summary(d,q)))
            for subset in ['ElNino','notElNino']:
                arrays=[]
                for model in MODELS:
                    e,state=pool_cache[model][tr,scenario]
                    arrays.append(e[state if subset=='ElNino' else ~state])
                summary.append(dict(record=f'C_CMIP6_{scenario}_{period}',trigger=tr,subset=subset,stat='pooled_models',
                                    **pool_metrics(np.concatenate(arrays))))
    pool_summary=save(summary,'rep3_pool_summary.csv',['record','trigger','subset','stat']+METRICS)
    changes=[]
    for tr in TRIGGERS:
        for ssp in SSPS:
            for metric in ['P_N_ge2','VR']:
                base=pool_model.query('trigger==@tr and scenario=="historical"').set_index('model')[metric]
                fut=pool_model.query('trigger==@tr and scenario==@ssp').set_index('model')[metric]
                delta=(fut-base).dropna()
                changes.append(dict(trigger=tr,ssp=ssp,metric=metric,median_change=delta.median(),n_models=len(delta),
                                    n_up=int((delta>0).sum()),n_down=int((delta<0).sum()),wilcoxon_p=safe_wilcoxon(delta)))
    tests=save(changes,'rep3_pool_cmip6_change_tests.csv',['trigger','ssp','metric','median_change','n_models','n_up','n_down','wilcoxon_p'])
    save(AUDIT,'rep3_threshold_audit.csv')
    save(WEIGHT_INFO,'rep3_aoi_weight_audit.csv')
    make_plot(spread)
    validate(spread,le,decomposition,pool_model,pool_summary,plan)
    independent_count_check(geoms,spread)
    write_report(spread,le,decomposition,pool_summary,tests,pd.DataFrame(wrows),pd.DataFrame(gate_rows))
    print('PRELIMINARY: completed; all validation checks passed.',flush=True)


def make_plot(spread):
    fig,axes=plt.subplots(5,2,figsize=(18,16),sharex=True)
    colors={'ssp245':'#286eaa','ssp585':'#bd482e'}
    x=np.arange(len(MODELS))
    for i,(c,R) in enumerate(CELLS):
        for j,(period,_,_) in enumerate(PERIODS):
            ax=axes[i,j]
            for k,(tr,ssp) in enumerate([(t,s) for t in TRIGGERS for s in SSPS]):
                d=spread.query('country==@c and R==@R and trigger==@tr and ssp==@ssp and period==@period').set_index('model').loc[MODELS]
                ax.scatter(x+(k-1.5)*.16,d.EPR,color=colors[ssp],marker='o' if tr=='absolute' else '^',
                           label=f'{tr}, {ssp}',s=22,alpha=.85)
            ax.axhline(1,color='gray',lw=.8)
            ax.set_title(f'{c} R={R} | {period}');ax.set_ylabel('Expected-payout ratio')
            ax.set_xticks(x,MODELS,rotation=70,ha='right',fontsize=8)
            if i==0 and j==0:ax.legend(fontsize=8,ncol=2)
    fig.suptitle('PRELIMINARY — all model / cell / trigger / scenario / period estimates\nSTYLISED unit payout; not ARC WRSI/NDVI',fontsize=14)
    fig.tight_layout(rect=(0,0,1,.95));fig.savefig(OUT/'rep3_per_model_spread.png',dpi=180);plt.close(fig)
    fig,axes=plt.subplots(3,2,figsize=(14,11),sharex=True)
    colors={'ssp245':'#286eaa','ssp585':'#bd482e'}
    for i,(c,R) in enumerate(PRIMARY):
        for j,tr in enumerate(TRIGGERS):
            ax=axes[i,j]
            for ssp in SSPS:
                d=spread.query('country==@c and R==@R and trigger==@tr and ssp==@ssp and period=="2041-2070"')
                ax.scatter(d.mean_change_pct,d.EPR,label=ssp,color=colors[ssp],s=28)
            ax.axhline(1,color='gray',lw=.8);ax.axvline(0,color='gray',lw=.8)
            ax.set_title(f'{c} R={R} | {tr}');ax.set_ylabel('Expected-payout ratio')
            if i==2:ax.set_xlabel('Future rainfall mean change (%)')
            if i==0 and j==0:ax.legend()
    fig.suptitle('PRELIMINARY — model spread, 2041–2070\nSTYLISED unit payout; not ARC WRSI/NDVI',fontsize=14)
    fig.tight_layout(rect=(0,0,1,.94));fig.savefig(OUT/'rep3_mean_change_diagnostic.png',dpi=180);plt.close(fig)


def validate(spread,le,dec,pm,ps,plan):
    assert len(spread)==15*2*2*2*5
    assert len(le)==sum(1 for _ in plan[plan.exp!='historical'].itertuples())*2*2*5
    assert len(dec)==12 and len(pm)==90 and len(ps)==45
    assert not spread.duplicated(SPREAD[:6]).any()
    assert not le.duplicated(['model','member']+SPREAD[1:6]).any()
    for d in [spread,le]:
        assert (d.n0==34).all()
        assert (d.nf==d.period.map({'2041-2070':30,'2015-2040':26})).all()
        assert np.allclose(d.p0,d.k0/d.n0) and np.allclose(d.f,d.kf/d.nf)
        assert d.loc[d.p0==0,'EPR'].isna().all()
        # Own-baseline Weibull quantile implies the same absolute baseline count for each R.
        for R,k in [(3,11),(4,8),(5,6),(10,3)]:
            assert (d.query('trigger=="absolute" and R==@R').k0==k).all()
    assert set(le.model)=={'CanESM5','MIROC-ES2L'}
    assert (spread.query('trigger=="percentile" and p0==0').country=='BFA').all()
    assert (spread.query('trigger=="percentile" and p0==0').R==10).all()
    for (model,ssp),n in {('CanESM5','ssp245'):16,('CanESM5','ssp585'):16,
                         ('MIROC-ES2L','ssp245'):20,('MIROC-ES2L','ssp585'):9}.items():
        assert le.query('model==@model and ssp==@ssp').member.nunique()==n
    for d in [pm,ps]:
        assert (d.P_N_ge1>=d.P_N_ge2-1e-12).all() and (d.P_N_ge2>=d.P_N_eq3-1e-12).all()
    # Analytic independent Bernoulli example tests pool formulas.
    e=np.array([[bool(k&(1<<i)) for i in range(3)] for k in range(8)])
    m=pool_metrics(e)
    assert np.isclose(m['VR'],1) and np.isclose(m['P_N_ge2'],.5) and np.isclose(m['P_N_ge2_indep'],.5)
    # Baseline counts must be independent of SSP.
    for d,keys in [(spread,['model','trigger','country','R']),(le,['model','member','trigger','country','R'])]:
        assert (d.groupby(keys).k0.nunique()==1).all()
    (OUT/'VALIDATION.json').write_text(json.dumps({'status':'PRELIMINARY','all_checks_passed':True,
        'spread_rows':len(spread),'le_rows':len(le),'decomposition_rows':len(dec),
        'pool_model_rows':len(pm),'pool_summary_rows':len(ps),'seed':SEED,'bootstrap_draws':B},indent=2)+'\n')


def independent_count_check(geoms, spread):
    # Independent NumPy quantile implementation and vectorised rolling windows,
    # without the helper or event-building code, check every required model count.
    checked=0
    for model in MODELS:
        h,_=read_cmip(INPUT/'cmip6'/f'{model}_historical.nc',geoms)
        for ssp in SSPS:
            f,_=read_cmip(INPUT/'cmip6'/f'{model}_{ssp}.nc',geoms)
            full=pd.concat([h,f])
            y=full.index.to_numpy()
            for c,R in CELLS:
                x=full[c].to_numpy()
                baseline=x[(y>=1981)&(y<=2014)]
                fixed=np.quantile(baseline,1/R,method='weibull')
                # NumPy's virtual-index arithmetic can round an exact integer
                # anchor upward by one ulp. Strict '<' requires the exact order
                # statistic at those anchors, as in the supplied helper.
                anchor=(len(baseline)+1)/R
                if anchor.is_integer():
                    fixed=np.sort(baseline)[int(anchor)-1]
                rolling=np.quantile(np.lib.stride_tricks.sliding_window_view(x,30)[:-1],1/R,axis=1,method='weibull')
                eabs=x<fixed
                epct=np.concatenate([np.full(30,np.nan),(x[30:]<rolling).astype(float)])
                for tr,e in [('absolute',eabs),('percentile',epct)]:
                    for period,a,z in PERIODS:
                        r=spread.query('model==@model and ssp==@ssp and country==@c and R==@R and trigger==@tr and period==@period').iloc[0]
                        assert np.sum(e[(y>=1981)&(y<=2014)])==r.k0, (model,ssp,c,R,tr,period,'baseline',np.sum(e[(y>=1981)&(y<=2014)]),r.k0)
                        assert np.sum(e[(y>=a)&(y<=z)])==r.kf, (model,ssp,c,R,tr,period,'future',np.sum(e[(y>=a)&(y<=z)]),r.kf)
                        checked+=1
    w=pd.read_csv(OUT/'rep3_enso_weights.csv')
    for c,d in w.groupby('country'):
        assert np.isclose(d.weight.sum(),1)
        assert np.isclose(d.n_eff.iloc[0],1/np.sum(d.weight**2))
    path=OUT/'VALIDATION.json'
    data=json.loads(path.read_text())
    data['independent_numpy_count_rows_checked']=checked
    data['enso_weight_normalisation_checked']=True
    path.write_text(json.dumps(data,indent=2)+'\n')


def md_table(df):
    return df.to_markdown(index=False,floatfmt='.6g')


def write_report(spread,le,dec,ps,tests,ws,gates):
    text='''# PRELIMINARY — blind round-3 replication

- **ALL numerical values in this report, every CSV, the figure, and validation metadata are PRELIMINARY.** CSV schemas are preserved exactly; the label is supplied here and in the output manifest instead of inserting text into numeric cells.
- **STYLISED payout layer:** fixed payout of one per triggering country; pool payout is the number triggering. Not ARC WRSI/NDVI or modelled response costs.
- Scope completed: A2.2–A2.5. Both absolute and percentile triggers are co-headlines. A2.1 document review excluded as instructed. No network used, no prior-round results read, no files outside this directory inspected.
- Run: `/workspace/.venv-rm/bin/python replicate_r3.py` from this directory. Inputs: only `inputs/` and the supplied plan/brief. Seed: 20261211; instrumental bootstrap: 2000 draws.

## Implementation and ambiguity register — PRELIMINARY

| Item | Resolution |
|---|---|
| Absolute CMIP6 threshold | Strictly below the Weibull 1/R quantile of each model/member's own 1981–2014 JAS AOI rainfall. CHIRPS never sets CMIP6 thresholds. See `rep3_threshold_audit.csv`. |
| Weibull / ties | Reused supplied helper: interpolation at p(n+1), clamped to end order statistics. All event comparisons use strict `<`, as PAP §3; helper's separate example `<=` convention is not used. Independent NumPy verification snaps exact integer plotting-position anchors to the observed order statistic: NumPy's generic Weibull quantile otherwise rounded one baseline R5 threshold upward by one floating-point unit and spuriously included the boundary observation. Production uses the supplied helper unchanged. |
| AOIs | Supplied pcodes; Niger clipped south of 17°N. Equal weight for strictly interior cell centres when at least two qualify; otherwise cell-area overlap fractions in geographic degrees, exactly as helper. Longitude already signed in all supplied files. |
| Ocean NaNs / precision | Aggregate only positive-weight cells, all verified finite, with float64 arithmetic; no 0×NaN contamination. Grid rules and cell counts are in `rep3_aoi_weight_audit.csv`. |
| Monthly precipitation | Unweighted mean of July, August, September monthly mm/day values, not a seasonal sum. All 12 months and contiguous complete years checked. |
| CHIRPS units / mean bias | CHIRPS is mean monthly total (mm/month). Divide its JAS climatological mean by 92/3 days/month for daily-equivalent comparison with model JAS mean mm/day. This preserves the specified unweighted model JAS definition; no 30-day approximation or model-calendar-dependent conversion. Future mean change uses model means only. |
| Model calendars | xarray `.dt.year` and `.dt.month` handle datetime64 and cftime; no calendar coercion or daily reweighting. |
| Percentile events | Exact previous 30 calendar years, excluding current year. Historical 1950–1980 supports the 1981 baseline; historical and each SSP are concatenated for future windows. PHYDA uses raw full 1–2000 sequence, then selects 1001–2000. |
| Premium / zero baseline | CMIP6/LE p0 is its own baseline event count/34 for both triggers. Zero-baseline EPR is NaN, following Amendment 1's exclusion reading; no continuity correction on reported EPR. No zero baselines in primary cells. |
| PHYDA absolute | Per member and country, map full CHIRPS 1981–2025 threshold using paired 1981–2000 overlap marginal quantiles. Block correction preserves each 100-year block mean and rescales its sample SD to raw overlap SD; threshold remains in raw overlap units. Reused helper functions. |
| PHYDA uncertainty | Pool metrics are computed for each actual ensemble member, then medians and linear 5th/95th percentiles over 100 members, as A2.5; no pseudo-ensemble or overlap bootstrap. |
| ENSO model processing | For each evaluation period separately, remove OLS linear trend from all monthly Niño-3.4 ts values, subtract each calendar month's period climatology, then average JAS. Historical skill correlates those JAS anomalies with undetrended JAS rainfall over 1981–2014. |
| Observed ENSO | CPC column 10 (zero-based 9), NINO3.4 ANOM. JAS arithmetic mean, no detrending. Observed skill weighting uses 1981–2014; gate diagnostic uses 1981–2025 and §6.1's stated two-sided p<0.10 criterion. El Niño is ≥0.5°C. |
| ENSO weighting | Fisher z kernel with variance 2/(34−3), normalised within country. Weighted median is the first sorted EPR at cumulative weight ≥0.5; NaNs excluded with weights renormalised. BFA weights are computed as requested and flagged gate failed; this is sensitivity, not gate-authorised conditional pricing. |
| LE decomposition | Sample SD (ddof=1) of member Δf; pooled variance is the unweighted average of the two LE variances, regardless of ensemble size. Fraction >1 and <1 use strict comparisons; ties contribute to neither. Raw internal share is reported; cap at 1 only for interpretation. Nonzero signal with zero internal SD gives infinite SNR; zero/zero gives NaN. |
| MIROC member rank | Rank Δf of round-2 single member r2i1p1f2 in the corresponding MIROC ensemble using scipy `percentileofscore(kind="rank")`: average 1-based rank, divided by member count, times 100. Ties use average rank. Reused-member baseline and future counts checked identical. CanESM5 and CanESM5-CanOE are separate configurations. |
| Binomial comparison | Supplemental `rep3_le_binomial_comparison.csv`, sqrt(p(1−p)/34 + p(1−p)/30), p=LE member mean baseline frequency, without covariance adjustment. |
| Pool variance / independence | Population variance (ddof=0); VR denominator is sum of marginal Bernoulli variances; zero denominator gives NaN. Independent P(N≥2) = p1p2+p1p3+p2p3−2p1p2p3. Lift undefined when either marginal is zero. |
| Instrumental bootstrap | Circular moving blocks of five consecutive years, nine blocks to obtain 45 years, 2000 draws; resample all country events and ENSO states jointly. For ENSO subsets, filter the resampled joint series, preserving clustering. Bounds are marginal percentile bounds, not simultaneous confidence bands. |
| n_years in intervals | Retain observed subset sample length on bootstrap-bound rows. PHYDA and model quantile rows retain their common evaluation length. Conditional CMIP6 n_years is number of pooled model-years. |
| CMIP6 ENSO pooling | Concatenate within-model country event triples for selected El Niño/non-El Niño model-years, then compute metrics on the pooled triples; no pooling of countries as independent observations. Historical pooled record appears once, not once per SSP. |
| Pool output schemas | Required model-level pool CSV contains unconditional model rows with scenario historical/ssp245/ssp585. Summary contains all requested I/P/C records and subsets; P has no ENSO subsets. LE descriptive pool rows and PHYDA member metrics are supplemental CSVs. LE not inserted into 15-model summaries. |
| Change tests | Paired future minus historical pool metrics across the 15 institutions; undefined VR pairs are dropped and n_models is the finite pair count. scipy two-sided Wilcoxon, default zero_method=wilcox and method=auto; zero differences omitted from ranks, counted in n_models but neither up nor down. No continuity correction or Holm adjustment for these descriptive A2.5 tests. |
| Round-2 scope | Recomputed baseline/future event frequencies, EPR and historical ENSO skill required by A2.2–A2.5. Standalone original round-2 inference, incidence, overlap uncertainty and 12-test Holm family are not new round-3 deliverables and are not repeated. |
| Missing tos validation | Supplied records contain pr and Niño-3.4 ts, no tos. Original §2 ts/tos ≥0.95 validation cannot be repeated from these inputs; not inferred. |
| Blind replication agreement | No other implementation's outputs available/read; agreement under §7/A2.6 cannot be assessed here. Internal formula, counts, coverage and reused-member checks passed. |

## Output inventory — ALL PRELIMINARY

'''
    for p in sorted(OUT.glob('*.csv')):
        d=pd.read_csv(p)
        text+=f'- `{p.name}`: {len(d)} rows.\n'
    text+='- `rep3_per_model_spread.png`: all five cells, both periods, all 15 named models, both triggers and SSPs.\n- `rep3_mean_change_diagnostic.png`: primary-cell EPR versus model rainfall mean change for both triggers and SSPs.\n- `VALIDATION.json`: numerical consistency, coverage, independent NumPy event-count and ENSO weight checks.\n'
    text+='\n## Numerical checks — ALL PRELIMINARY\n\n'
    text+='- Absolute baseline counts per 34 years, identical across all models/members: R3 = 11; R4 = 8; R5 = 6; R10 = 3. This follows the model-specific Weibull threshold, not CHIRPS units.\n'
    text+=f'- Undefined EPR rows: 15-model table {spread.EPR.isna().sum()}; LE table {le.EPR.isna().sum()}. Excluded from EPR summaries; Δf retained.\n'
    text+='- Instrumental subset counts: 45 total, 9 El Niño, 36 other years. Moving percentile I pool omitted as A2.5 specifies absolute I only.\n'
    text+='\nObserved ENSO gate diagnostic (PRELIMINARY):\n\n'+md_table(gates)+'\n'
    text+='\nENSO skill effective number of models (PRELIMINARY):\n\n'+md_table(ws.groupby('country',sort=False).agg(r_obs_1981_2014=('r_obs_1981_2014','first'),n_eff=('n_eff','first')).reset_index())+'\n'
    text+='\nLE decomposition, primary cells (PRELIMINARY; internal share is raw and may exceed one):\n\n'+md_table(dec[['country','R','trigger','ssp','sigma_MM','sigma_int_pooled','internal_share_raw','MIROC_r2_rank_pct']])+'\n'
    text+='\nPool point/median results (PRELIMINARY):\n\n'+md_table(ps[ps.stat.isin(['point','median','mm_median'])][['record','trigger','subset','n_years','P_N_ge2','VR']])+'\n'
    text+='\nDescriptive pool change tests (PRELIMINARY; outside Holm family):\n\n'+md_table(tests)+'\n'
    text+='\n- Absolute future VR is undefined for 2 SSP2-4.5 models and 3 SSP5-8.5 models where all pool payouts are constant; change-test n_models accordingly falls to 13 and 12. Undefined metrics are excluded from quantiles and paired tests.\n'
    text+='\n## Completion / limitations — PRELIMINARY\n\n- A2.2–A2.5 computations and eight required CSV schemas implemented, with supporting figure and supplemental audits.\n- No requested A2.2–A2.5 computation left unimplemented. A2.1 excluded by brief; external agreement and original ts/tos check cannot be established from supplied inputs.\n- ENSO weighting and pool tests are descriptive. No recalibration-practice claim, basis-risk estimate, or real ARC payout-model inference made.\n'
    (OUT/'REPORT.md').write_text(text)
    (ROOT/'REPORT.md').write_text(text)
    (OUT/'README.md').write_text('# PRELIMINARY\n\nALL numbers in every file in this directory are PRELIMINARY.\n\nSTYLISED fixed unit payout per triggered country, not ARC WRSI/NDVI.\n\nSee REPORT.md for definitions, ambiguity resolutions, validation and limitations. CSV schemas retain numeric values and their required column names.\n')


if __name__=='__main__':
    main()
