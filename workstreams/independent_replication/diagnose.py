"""Post-freeze validation only. Input is the restored regional NetCDF, never copied."""
import argparse,hashlib
from replicate import *
from scipy import signal
def diagnose(src):
    out=HERE/'comparison';out.mkdir(exist_ok=True)
    with src.open('rb') as fh: assert hashlib.file_digest(fh,'sha256').hexdigest()=='0611a8ce59fab840972bed328ac8f4d26a96845fd64278803aec2873de63672c'
    raw=ROOT/'data/raw';g=shapes(raw);cache={};tab=pd.read_csv(ROOT/'data/r2_phyda_aoi_members.csv',index_col=0);ys=tab.index.to_numpy()
    ins=pd.read_csv(ROOT/'data/partB_chirps_jas_aoi.csv',index_col=0)
    results=[];ct=[]
    with Dataset(src) as d:
        assert list(d['pdsi'].dimensions)==['member','time','lat','lon']
        ws=list(gridweights(d['lat'][:].data,d['lon'][:].data,g))
        vals={};batches=[[] for _ in C]
        for i in range(0,100,5):
            ar=d['pdsi'][i:i+5]
            for j,w in enumerate(ws):batches[j].append(weighted(ar,w).T)
        for c,w,bs in zip(C,ws,batches):
            v=np.column_stack(bs);v0=tab.filter(regex=f'^{c}_m').to_numpy();dif=abs(v-v0)
            results.append(dict(country=c,values=v.size,positive_cells=int((w>0).sum()),max_abs_PDSI=dif.max(),rmse_PDSI=np.sqrt(np.mean(dif**2)),exceed_csv_rounding=int((dif>.000051).sum())))
            for cc,r in CELLS:
                if cc!=c:continue
                for kind in ['absolute','rolling','expanding']:
                    def events(x):
                        if kind=='absolute':
                            ref=ins.loc[1981:2000,c].to_numpy();threshold=q(ins[c],r)
                            prob=np.interp(threshold,np.sort(ref),np.arange(1,21)/21);uu=x[-20:];tt=np.quantile(uu,prob,axis=0,method='weibull')
                            bb=x[-1000:].reshape(10,100,100);mu=bb.mean(axis=1,keepdims=True)
                            z=mu+(bb-mu)*uu.std(axis=0,ddof=1)/bb.std(axis=1,ddof=1,keepdims=True)
                            return (z.reshape(1000,100)<tt)
                        return ev(ys,x,r,kind,(1,2000),971)[0][-1000:].astype(bool)
                    a=events(v);b=events(v0);k=a.sum(0)-b.sum(0)
                    ct.append(dict(country=c,R=r,trigger=kind,members_with_k_change=int(np.count_nonzero(k)),max_abs_k=int(np.max(abs(k))),event_indicator_flips=int((a!=b).sum()),delta_median_f=float(np.median(a.mean(0))-np.median(b.mean(0)))))
    write(out,'raw_phyda_aoi_check',results);write(out,'raw_phyda_trigger_check',ct)
    counts=[];rs=[];kref=pd.read_csv(ROOT/'data/r2_enso_conditional_counts.csv');rr=pd.read_csv(ROOT/'data/r2_enso_model_r.csv')
    for record,folder in [('C','cmip6'),('LE','cmip6_le')]:
        for path in sorted((raw/folder).glob('*_historical.nc')):
            name=path.name.removesuffix('_historical.nc');hist=monthly(path,g,cache);base=hist.query('1981<=year<=2014 and 7<=month<=9').groupby('year').TCD.mean().to_numpy()
            a=float(q(base,5));b=float(np.sort(base)[6])
            counts.append(dict(record=record,model=name,library_threshold=a,exact_threshold=b,ulp_difference=(a-b)/np.spacing(b),k_library=int((base<a).sum()),k_exact=int((base<b).sum())))
            if record!='C':continue
            for s in ('ssp245','ssp585'):
                mo=pd.concat([hist,monthly(path.with_name(name+'_'+s+'.nc'),g,cache)],ignore_index=True)
                for lo,hi in [(1981,2014),(2041,2070)]:
                    m=mo.query('@lo<=year<=@hi').copy();m['a']=signal.detrend(m.ts.to_numpy())
                    m['new']=m.a-m.groupby('month').a.transform('mean')
                    ym=m.query('7<=month<=9').groupby('year').mean();el=ym.new>=.5;old=model_enso(m,lo,hi)>=.5
                    for c,r in CELLS[:3]:
                        evs=ym[c]<q(hist.query('1981<=year<=2014 and 7<=month<=9').groupby('year')[c].mean(),r)
                        z=kref.query('model==@name and ssp==@s and country==@c and period==@period',local_dict={'period':f'{lo}-{hi}','name':name,'s':s,'c':c}).iloc[0]
                        cor=stats.pearsonr(ym.new,ym[c]).statistic
                        rr0=rr[(rr.model==name)&(rr.country==c)&(rr.period==f'{lo}-{hi}')&(rr.scenario==('historical' if lo==1981 else s))].iloc[0].r
                        rs.append(dict(model=name,scenario=s,country=c,start=lo,years_reclassified=int((el!=old).sum()),n_en_difference=int(el.sum()-z.n_en),k_en_difference=int((el&evs).sum()-z.ev_en),r_error=cor-rr0))
    write(out,'rank_diagnostic',counts);write(out,'enso_order_diagnostic',rs)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('regional_phyda',type=Path);diagnose(p.parse_args().regional_phyda)
