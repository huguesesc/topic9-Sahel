"""Independent PAP implementation. PRELIMINARY stylised fixed unit payout, not ARC pricing."""
from pathlib import Path
import argparse, json, hashlib, re, zipfile, io
from functools import lru_cache
import numpy as np
import pandas as pd
from scipy import stats, signal
from netCDF4 import Dataset, num2date
import shapely as sh
from shapely.geometry import shape
import shapefile

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
C=['TCD','BFA','NER']
CELLS=[('TCD',4),('BFA',4),('NER',3),('TCD',5),('BFA',10)]
LABEL='PRELIMINARY: stylised rainfall/PDSI trigger, not ARC pricing'
SEED=20261211

def verify(root):
    hashes={}
    for line in (root/'SHA256SUMS').read_text().splitlines():
        h,p=line.split(maxsplit=1); path=root/p
        with path.open('rb') as f: actual=hashlib.file_digest(f,'sha256').hexdigest()
        if actual!=h: raise ValueError('checksum mismatch: '+p)
        hashes.setdefault(h,[]).append(str(Path(p)))
    rows=[]
    for line in (root/'EXCLUDED_INPUTS_SHA256.txt').read_text().splitlines():
        if not line or line.startswith('#'):continue
        h,p,n=line.split()
        matches=hashes.get(h,[])
        rows.append(dict(omitted=p,sha256=h,bytes=int(n),verified_archive_match=';'.join(matches)))
    return pd.DataFrame(rows),sum(map(len,hashes.values()))

def shapes(raw):
    def geo(c,level):
        with zipfile.ZipFile(raw/'codab'/f'hdx_{c}_admin_boundaries.geojson.zip') as z:
            return json.loads(z.read(f'{c}_admin{level}.geojson'))['features']
    tcd=[shape(f['geometry']) for f in geo('tcd',1) if f['properties']['adm1_pcode'] in {'TCD07','TCD06','TCD19','TCD01','TCD17'}]
    with zipfile.ZipFile(raw/'codab/fieldmaps_bfa.shp.zip') as z:
        with shapefile.Reader(**{ext:io.BytesIO(z.read('bfa_adm1.'+ext)) for ext in ['shp','shx','dbf']},encoding='latin1') as sf:
            bfa=[shape(r.shape.__geo_interface__) for r in sf.iterShapeRecords() if r.record['ADM1_PCODE'] in {'BF46','BF54','BF49','BF56'}]
    assert len(tcd)==5 and len(bfa)==4
    ner=sh.union_all([sh.make_valid(shape(f['geometry'])) for f in geo('ner',0)])
    return [sh.union_all([sh.make_valid(p) for p in g]) for g in [tcd,bfa]]+[ner.intersection(sh.box(-180,-90,180,17))]
def edges(v):
    assert np.all(np.diff(v)>0)
    m=(v[1:]+v[:-1])/2
    return np.r_[2*v[0]-m[0],m,2*v[-1]-m[-1]]
def gridweights(lat,lon,geoms):
    x,y=np.meshgrid(lon,lat)
    for g in geoms:
        w=sh.contains_xy(g,x,y).astype(float)
        if w.sum()<2:
            a,b=edges(lon),edges(lat)
            cells=sh.box(a[:-1][None,:],b[:-1][:,None],a[1:][None,:],b[1:][:,None])
            w=sh.area(sh.intersection(cells,g))
        assert w.sum()>0
        yield w/w.sum()
def weighted(data,w):
    x=np.ma.filled(data.astype('float64'),np.nan)
    return np.nansum(x*w,axis=(-2,-1))/np.sum(np.isfinite(x)*w,axis=(-2,-1))
def monthly(path, geoms, cache):
    with Dataset(path) as d:
        la=d['lat'][:].data;lo=((d['lon'][:].data+180)%360)-180
        j=np.argsort(la);k=np.argsort(lo);lat,lon=la[j],lo[k]; key=(tuple(lat),tuple(lon))
        if key not in cache: cache[key]=list(gridweights(lat,lon,geoms))
        raw=d['pr'][:][:,j,:][:,:,k]; assert d['pr'].units=='mm/day'
        t=d['time']; times=num2date(t[:],t.units,getattr(t,'calendar','standard'))
        a=pd.DataFrame({c:weighted(raw,w) for c,w in zip(C,cache[key])})
        a['year']=[i.year for i in times]; a['month']=[i.month for i in times]; a['ts']=np.asarray(d['nino34_ts'][:],dtype=float)
        assert not a.isna().any().any() and not a.duplicated(['year','month']).any()
        return a
def model_enso(monthly,lo,hi):
    m=monthly.query('@lo <= year <= @hi').copy()
    assert len(m)==(hi-lo+1)*12
    # Remove period monthly climatology, then linear trend in residual monthly series.
    x=m.ts-m.groupby('month').ts.transform('mean')
    m['nino']=signal.detrend(x.to_numpy());return m.query('7<=month<=9').groupby('year').nino.mean()
def q(x,r):
    return np.quantile(x,1/r,axis=0,method='weibull')
def ev(y,x,r,kind,base,start):
    """x shape (years, members); thresholds never use the evaluation observation except fixed calibration."""
    x=np.asarray(x); out=np.full(x.shape,np.nan); premium=np.full(x.shape,np.nan)
    if kind=='absolute':
        threshold=q(x[(y>=base[0])&(y<=base[1])],r);out[:]=x<threshold
    else:
        for i,t in enumerate(y):
            b=x[max(0,i-30):i] if kind=='rolling' else x[(y>=start)&(y<t)]
            if len(b)<30: continue
            t0=q(b,r);out[i]=x[i]<t0
            if kind=='expanding':premium[i]=(b<t0).mean(axis=0)
    return out,premium
def pool(a):
    # rows=common years, columns=three countries
    assert a.ndim==2 and a.shape[1]==3 and np.isfinite(a).all()
    m=a.mean(axis=0);N=a.sum(axis=1);den=(m*(1-m)).sum()
    d={'p1':(N>=1).mean(),'p2':(N>=2).mean(),'p3':(N==3).mean(),'EN':N.mean(),'varN':N.var(),'VR':N.var()/den if den else np.nan,
       'p2_ind':m[0]*m[1]+m[0]*m[2]+m[1]*m[2]-2*np.prod(m)}
    for i,j in [(0,1),(0,2),(1,2)]:
        n=C[i]+'_'+C[j];d[n]=(a[:,i]*a[:,j]).mean();d['lift_'+n]=d[n]/(m[i]*m[j]) if m[i]*m[j] else np.nan
    return d
def holm(p):
    order=np.argsort(p);q=np.empty(len(p));q[order]=np.minimum(1,np.maximum.accumulate(np.asarray(p)[order]*np.arange(len(p),0,-1)));return q
def signed(vals):
    v=np.array(vals)
    return 1. if (v==0).all() else stats.wilcoxon(v).pvalue
def coverweights(data):
    t=pd.read_csv(data/'arc_risk_pool_rows_TCD_BFA_NER.csv')
    t['country']=t.programme.map(lambda s: 'TCD' if 'CHAD' in s else ('BFA' if 'BURKINA' in s else ('NER' if 'NIGER' in s else None)))
    assert t.country.notna().all()
    t['y']=t.season_or_pool.str[:4].astype(int);t['usd']=t.coverage_usd.str.replace(r'[^\d]','',regex=True).astype(float)
    p=t.pivot_table(index='y',columns='country',values='usd',aggfunc='sum').reindex(columns=C).fillna(0)
    w={'equal':np.ones(3),'W2':p.sum().to_numpy(),'W3':(p>0).sum().to_numpy()}
    w.update({f'W1_{i}':row.to_numpy() for i,row in p.iterrows() if (row>0).sum()>=2})
    return {k:v/v.sum() for k,v in w.items()}
def weighted_pool(a,w):
    m=a.mean(axis=0);p=a@w;den=np.sum(w*w*m*(1-m));return dict(mean=p.mean(),sd=p.std(),VR_w=p.var()/den if den else np.nan,p_half=(p>=.5).mean())
def write(out,name,rows):
    d=pd.DataFrame(rows);d['interpretation']=LABEL;d.to_csv(out/(name+'.csv'),index=False,float_format='%.10g');return d
def ratios(rows,meta,y,events,prem,window,basefreq,r,c,kind):
    i=(y>=window[0])&(y<=window[1]);a=events[i]
    assert np.isfinite(a).all()
    k=a.sum(axis=0);n=len(a);f=k/n
    p0=prem[i].mean(axis=0) if kind=='expanding' else np.broadcast_to(basefreq,k.shape)
    for j,(kk,ff,pp) in enumerate(zip(k,f,p0)):
        rows.append(dict(**meta,member_id=j+1 if meta['record']=='P' else 0,country=c,R=r,trigger=kind,start=window[0],end=window[1],k=int(kk),n=n,p0=pp,f=ff,EPR=ff/pp if pp else np.nan,delta=ff-pp))
def run(data,out):
    out.mkdir(parents=True,exist_ok=True);raw=data/'raw';rec,nfiles=verify(data.parent);rec.to_csv(out/'excluded_input_map.csv',index=False)
    print('Checksum verification',nfiles,'files;',len(rec),'omitted paths,',int(rec.verified_archive_match.ne('').sum()),'matched.')
    geoms=shapes(raw);cache={};wsets=coverweights(data)
    rows=[];pools=[];wp=[];ec=[];en=[];enso_obs=[];calcounts=[];tschecks=[];obs_boot=[];pb=[]
    chirp=pd.read_csv(data/'partB_chirps_jas_aoi.csv',index_col=0)[C]
    aoidiff=[]
    with Dataset(raw/'chirps/chirps_jas_sahel.nc') as d:
        lat,lon=d['Y'][:].data,d['X'][:].data;j,k=np.argsort(lat),np.argsort(lon)
        gr=d['precipitation'][:][:,j,:][:,:,k];yy=np.floor(d['T'][:].data/12).astype(int)+1960
        for c,w in zip(C,gridweights(lat[j],lon[k],geoms)):
            v=pd.Series(weighted(gr,w),index=yy).reindex(chirp.index)
            aoidiff.append(dict(country=c,n=len(v),max_abs_mm_month=(v-chirp[c]).abs().max(),mean_abs_mm_month=(v-chirp[c]).abs().mean()))
    no=pd.read_csv(next((raw/'enso').glob('*.ascii')),sep=r'\s+')
    oni=no[no.MON.isin([7,8,9])].groupby('YR')[no.columns[-1]].mean().reindex(chirp.index);assert oni.notna().all()
    for c,r in CELLS[:3]:
        v=chirp[c];R=stats.pearsonr(oni,v);ci=R.confidence_interval(.90);hist=stats.pearsonr(oni.loc[:2014],v.loc[:2014]).statistic
        e=v<q(v,r);el=oni>=.5;rx=[np.corrcoef(oni[ix],v[ix])[0,1] for ix in [v.index<=2002,v.index>=2003]]
        z=np.diff(np.arctanh(rx))[0]/np.sqrt(1/(22-3)+1/(23-3))
        tab=[[int((e&el).sum()),int((~e&el).sum())],[int((e&~el).sum()),int((~e&~el).sum())]]
        enso_obs.append(dict(country=c,r=R.statistic,p_two=R.pvalue,lo90=ci.low,hi90=ci.high,spearman=stats.spearmanr(oni,v).statistic,gate=bool(R.statistic<0 and R.pvalue/2<.1),r34=hist,n_el=int(el.sum()),p_el=tab[0][0]/sum(tab[0]),p_other=tab[1][0]/sum(tab[1]),p_fisher=stats.fisher_exact(tab).pvalue,p_stability=2*stats.norm.sf(abs(z))))
    def savepool(meta,a,nino=None):
        pools.append(dict(**meta,**pool(a)))
        for key,w in wsets.items():
            wp.append(dict(**meta,weight=key,**weighted_pool(a,w)))
        if nino is not None:
            isel=np.asarray(nino)>=.5
            hit=a.sum(axis=1)>=2
            if isel.any() and (~isel).any():
                ec.append(dict(**meta,n_el=int(isel.sum()),n_other=int((~isel).sum()),k_el=int(hit[isel].sum()),k_other=int(hit[~isel].sum()),D=hit[isel].mean()-hit[~isel].mean()))
    for kind,beg in [('absolute',1981),('rolling',2011),('expanding',2013)]:
        events=[];y=chirp.index.to_numpy()
        for c,r in CELLS:
            a,p=ev(y,chirp[[c]].to_numpy(),r,kind,(1981,2025),1983);f0=a.mean(axis=0) if kind=='absolute' else 1/r
            ratios(rows,dict(record='I',model='CHIRPS',scenario='observed'),y,a,p,(beg,2025),f0,r,c,kind)
            if (c,r) in CELLS[:3]:events.append(a[:,0])
            if kind=='absolute':
                k=int(a.sum());ci=stats.binomtest(k,len(a)).proportion_ci(.9,method='exact')
                rg=np.random.default_rng(SEED);ix=(rg.integers(0,len(a),(2000,9,1))+np.arange(5))%len(a)
                v=a[ix.reshape(2000,45)].mean(axis=(1,2));obs_boot.append(dict(country=c,R=r,k=k,n=len(a),cp_lo=ci.low,cp_hi=ci.high,boot_lo=np.quantile(v,.05),boot_hi=np.quantile(v,.95)))
        ix=y>=beg
        savepool(dict(record='I',model='CHIRPS',scenario='observed',trigger=kind,start=beg,end=2025),np.column_stack(events)[ix],oni[ix])
    # Read only the member-level AOI series, not prior threshold/event tables.
    paleo=pd.read_csv(data/'r2_phyda_aoi_members.csv',index_col=0);y=paleo.index.to_numpy()
    assert np.array_equal(y,np.arange(1,2001))
    for kind in ['absolute','rolling','expanding']:
        primary=[]
        for c,r in CELLS:
            vals=paleo.filter(regex=f'^{c}_m').to_numpy();assert vals.shape==(2000,100) and np.isfinite(vals).all()
            fixed=q(chirp[c],r);ref=chirp.loc[1981:2000,c].to_numpy();ov=vals[-20:]
            if kind=='absolute':
                prob=np.interp(fixed,np.sort(ref),np.arange(1,21)/21)
                pth=np.quantile(ov,prob,axis=0,method='weibull')
                blocks=vals.reshape(20,100,100);mu=blocks.mean(axis=1,keepdims=True)
                corrected=mu+(blocks-mu)*ov.std(axis=0,ddof=1)/blocks.std(axis=1,keepdims=True,ddof=1)
                a=(corrected.reshape(vals.shape)<pth).astype(float);p=np.zeros_like(a);f0=(chirp[c]<fixed).mean()
                # Bootstrap pairs jointly; recalibrate both mapping and overlap SD per draw.
                rg=np.random.default_rng(SEED);bs=[]
                for m,ii in zip(rg.integers(0,100,2000),rg.integers(0,20,(2000,20))):
                    uu=ov[ii,m];pp=np.interp(fixed,np.sort(ref[ii]),np.arange(1,21)/21)
                    tt=np.quantile(uu,pp,method='weibull')
                    base=blocks[10:,:,m];mm=base.mean(axis=1,keepdims=True)
                    bb=mm+(base-mm)*uu.std(ddof=1)/base.std(axis=1,keepdims=True,ddof=1)
                    bs.append((bb<tt).mean())
                pb.append(dict(country=c,R=r,lo90=np.quantile(bs,.05),hi90=np.quantile(bs,.95)))
            else:
                a,p=ev(y,vals,r,kind,(1,2000),971);f0=1/r
            ratios(rows,dict(record='P',model='PHYDA_AOI',scenario='paleo'),y,a,p,(1001,2000),f0,r,c,kind)
            if (c,r) in CELLS[:3]:primary.append(a[-1000:])
        for j in range(100):savepool(dict(record='P',model=f'PHYDA_m{j+1:03}',scenario='paleo',trigger=kind,start=1001,end=2000),np.stack([b[:,j] for b in primary],axis=1))
    for record,folder in [('C','cmip6'),('LE','cmip6_le')]:
        for histfile in sorted((raw/folder).glob('*_historical.nc')):
            model=histfile.name.removesuffix('_historical.nc');hm=monthly(histfile,geoms,cache)
            for scene in ['ssp245','ssp585']:
                ff=histfile.with_name(model+'_'+scene+'.nc')
                if not ff.exists(): continue
                mo=pd.concat([hm,monthly(ff,geoms,cache)],ignore_index=True)
                jas=mo.query('7<=month<=9').groupby('year')[C].mean()
                y=jas.index.to_numpy(); assert np.array_equal(y,np.arange(1950,2071))
                ninos={b:model_enso(mo,*b) for b in [(1981,2014),(2015,2040),(2041,2070)]}
                for b,nino in ninos.items():
                    for c in C: en.append(dict(record=record,model=model,scenario=scene,country=c,start=b[0],end=b[1],r=stats.pearsonr(nino,jas.loc[b[0]:b[1],c]).statistic))
                for kind in ['absolute','rolling','expanding']:
                    primary=[]
                    for c,r in CELLS:
                        v=jas[[c]].to_numpy();a,p=ev(y,v,r,kind,(1981,2014),1983)
                        hist=a[(y>=1981)&(y<=2014)];f0=hist.mean(axis=0)
                        for b in ninos:
                            if kind=='expanding' and b[0]==1981:continue
                            ratios(rows,dict(record=record,model=model,scenario=scene),y,a,p,b,f0,r,c,kind)
                            if (c,r) in CELLS[:3] and kind=='absolute':
                                hit=a[(y>=b[0])&(y<=b[1]),0];el=ninos[b].to_numpy()>=.5
                                calcounts.append(dict(record=record,model=model,scenario=scene,country=c,start=b[0],k_el=int(hit[el].sum()),n_el=int(el.sum()),k_not=int(hit[~el].sum()),n_not=int((~el).sum())))
                        if (c,r) in CELLS[:3]:primary.append(a[:,0])
                    event=np.column_stack(primary)
                    for b,nino in ninos.items():
                        if kind=='expanding' and b[0]==1981:continue
                        savepool(dict(record=record,model=model,scenario=scene,trigger=kind,start=b[0],end=b[1]),event[(y>=b[0])&(y<=b[1])],nino)
            tos=histfile.with_name(model+'_historical_tos.nc')
            if tos.exists():
                with Dataset(tos) as d:
                    s=np.array(d['nino34_tos'][:]);assert len(s)==len(hm)
                h=hm.copy();h['tos']=s;h=h.query('1981<=year<=2014');z=h[['ts','tos']]-h.groupby('month')[['ts','tos']].transform('mean')
                tschecks.append(dict(model=model,r=z.corr().iloc[0,1]))
    frame=write(out,'unit_payouts',rows);pp=write(out,'pool',pools);write(out,'weighted_pool',wp)
    write(out,'coverage_weights',[dict(weight=k,**dict(zip(C,v))) for k,v in wsets.items()])
    e=write(out,'enso_models',en);write(out,'enso_pool',ec);obs=write(out,'enso_observed',enso_obs)
    write(out,'ts_tos_check',tschecks);write(out,'chirps_gridded_check',aoidiff);write(out,'paleo_calibration_ci',pb)
    write(out,'observed_uncertainty',obs_boot);write(out,'enso_country_counts',calcounts)
    def primary(t):return t[[tuple(v) in CELLS[:3] for v in t[['country','R']].values]]
    fut=frame.query("record=='C' and start==2041").copy()
    sums=[]
    for (c,r,s,t),g in fut.groupby(['country','R','scenario','trigger']):
        assert len(g)==15
        ratio=(g.k+.5)/g.n/(g.p0 if t=='expanding' else (g.p0*34+.5)/34)
        sums.append(dict(country=c,R=r,scenario=s,trigger=t,n=len(g),valid=g.EPR.count(),p=signed(np.log(ratio)),EPR=g.EPR.median(),lo=g.EPR.quantile(.05),hi=g.EPR.quantile(.95),above=(g.EPR>1).sum(),delta=g.delta.median()))
    su=pd.DataFrame(sums);su['p_holm']=np.nan
    for exp in [True,False]:
        grp=primary(su);ii=grp.index[(grp.trigger=='expanding')==exp];assert len(ii)==(6 if exp else 12);su.loc[ii,'p_holm']=holm(su.loc[ii,'p'])
    write(out,'headline_cmip6',su);write(out,'headline_paleo',frame.query("record=='P'").groupby(['country','R','trigger']).agg(f=('f','median'),p0=('p0','median'),EPR=('EPR','median'),lo=('EPR',lambda x:x.quantile(.05)),hi=('EPR',lambda x:x.quantile(.95))).reset_index())
    weight=e.query("record=='C' and scenario=='ssp245' and start==1981").merge(obs[['country','r34']],on='country')
    weight['u']=np.exp(-np.square(np.arctanh(weight.r)-np.arctanh(weight.r34))*31/4);weight['weight']=weight.u/weight.groupby('country').u.transform('sum')
    write(out,'enso_weights',weight[['country','model','r','r34','weight']]);ws=[]
    for key,g in primary(fut.merge(weight[['country','model','weight']],on=['country','model'])).groupby(['country','R','scenario','trigger']):
        h=g.dropna(subset=['EPR']).sort_values('EPR');w=h.weight/h.weight.sum()
        ws.append(dict(zip(['country','R','scenario','trigger'],key),weighted_median=h.EPR[w.cumsum()>=.5].iloc[0],weighted_delta=np.average(g.delta,weights=g.weight),weighted_above=w[h.EPR>1].sum(),n_eff=1/(g.weight**2).sum()))
    write(out,'weighted_headline',ws);le=primary(frame.query("record=='LE' and start==2041")).copy();le['institution_model']=le.model.str.split('_').str[0];dec=[]
    for key,g in le.groupby(['country','R','scenario','trigger']):
        c,r,s,t=key; mm=fut.query('country==@c and R==@r and scenario==@s and trigger==@t').delta.std()
        sig=g.groupby('institution_model').delta.std();pooled=np.sqrt((sig**2).mean())
        for name,b in g.groupby('institution_model'):
            dec.append(dict(country=c,R=r,scenario=s,trigger=t,model=name,n=len(b),forced=b.delta.mean(),sigma_int=b.delta.std(),sigma_mm=mm,pooled_int=pooled,variance_share=(pooled/mm)**2,signal_noise=abs(b.delta.mean())/b.delta.std(),above=(b.EPR>1).mean(),below=(b.EPR<1).mean()))
    write(out,'large_ensembles',dec)
    print('Rows:',len(frame),'unit estimates,',len(pp),'pool rows,',su.p_holm.notna().sum(),'primary Holm tests.')
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',type=Path,default=HERE/'results');args=parser.parse_args();run(ROOT/'data',args.output)
