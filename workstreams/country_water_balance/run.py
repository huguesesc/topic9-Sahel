"""Reproduce the preliminary whole-AOI comparison. From repo root:
python workstreams/country_water_balance/run.py --cache /your/cache
"""
from pathlib import Path
from datetime import date,timedelta
import argparse, hashlib, re, json, csv, math, time, struct
from concurrent.futures import ThreadPoolExecutor
from urllib.request import urlopen,Request
from urllib.parse import quote
import numpy as np
import geopandas as gp
from shapely.geometry import box
from shapely.ops import transform
from pyproj import Transformer
D=Path(__file__).resolve().parent
ROOT=D.parents[1]
YEARS=list(range(1981,2026))
CO=['TCD','BFA','NER']
FILES={'TCD':('hdx_tcd_admin_boundaries.geojson.zip','tcd_admin1.geojson','adm1_pcode',['TCD07','TCD06','TCD19','TCD01','TCD17']),
       'BFA':('fieldmaps_bfa.shp.zip','bfa_adm1.shp','ADM1_PCODE',['BF46','BF54','BF49','BF56']),
       'NER':('hdx_ner_admin_boundaries.geojson.zip','ner_admin0.geojson',None,None)}
BASE='https://psl.noaa.gov/thredds/dodsC/Datasets/cpc_global_precip/precip.'
def digest(x):return hashlib.sha256(x).hexdigest()
def write(name,rows):
    with (D/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n'); w.writeheader(); w.writerows(rows)
def weights():
    rows=[]; geo={}
    P=Transformer.from_crs(4326,6933,always_xy=True).transform
    for c,(f,l,k,ids) in FILES.items():
        path=ROOT/'data/raw/codab'/f
        a=gp.read_file(f'zip://{path}!{l}').to_crs(4326)
        if k:
            a=a[a[k].isin(ids)];assert set(a[k])==set(ids) and len(a)==len(ids)
        else:assert len(a)==1
        g=a.geometry.union_all()
        if c=='NER':g=g.intersection(box(-30,0,40,17))
        a=transform(P,g); ext=g.bounds
        first=len(rows)
        for j in range(math.floor(ext[1]*2),math.ceil(ext[3]*2)):
            for i in range(math.floor(ext[0]*2),math.ceil(ext[2]*2)):
                b=transform(P,box(i*.5,j*.5,(i+1)*.5,(j+1)*.5))
                ar=a.intersection(b).area
                if ar<=0: continue
                lat=j*.5+.25; lon=i*.5+.25
                rows.append(dict(country=c,lat=lat,lon=lon,iy=179-j,ix=i%720,area_km2=ar/1e6,weight=ar/a.area))
        wf=sum(r['weight'] for r in rows[first:]);assert abs(wf-1)<1e-8,(c,wf)
        geo[c]=dict(geometry_file=f,sha256=digest(path.read_bytes()),area_km2=a.area/1e6,ncells=len(rows)-first)
    return rows,geo
def spans(rows):
    # Two requests/year since the native 0..360 grid wraps at Greenwich.
    for west in (False,True):
        s=[r for r in rows if (r['lon']<0)==west]; yield (min(r['iy'] for r in s),max(r['iy'] for r in s),min(r['ix'] for r in s),max(r['ix'] for r in s))
def day0(y):return (date(y,6,24)-date(y,1,1)).days
def query(y,rect):
    a,b,c,d=rect; t=day0(y)
    expr=f'precip[{t}:1:{t+105}][{a}:1:{b}][{c}:1:{d}]'
    return BASE+str(y)+'.nc.dods?'+quote(expr,safe=':')
def decode(content,y,rect):
    a,b,c,d=rect; shape=(106,b-a+1,d-c+1)
    header,data=content.split(b'Data:\n',1)
    assert ('precip.'+str(y)+'.nc').encode() in header
    pos=0
    def read(n,dtype):
        nonlocal pos
        assert struct.unpack_from('>II',data,pos)==(n,n), (n,pos)
        pos+=8
        out=np.frombuffer(data,dtype=dtype,count=n,offset=pos);pos+=out.nbytes;return out
    z=read(math.prod(shape),'>f4').reshape(shape)
    times=read(106,'>f8'); lat=read(shape[1],'>f4'); lon=read(shape[2],'>f4')
    assert pos==len(data)
    assert np.array_equal(times,((date(y,6,24)-date(1900,1,1)).days+np.arange(106))*24)
    assert np.array_equal(lat,89.75-.5*np.arange(a,b+1))
    assert np.array_equal(lon,.25+.5*np.arange(c,d+1))
    return z
def fetch(job):
    y,rect,cache,*extra=job; expected=extra[0] if extra else None; url=query(y,rect);p=cache/(str(y)+'_'+str(rect[2])+'.dods')
    for attempt in range(4):
        try:
            if p.exists():
                raw=p.read_bytes()
                if expected and digest(raw)!=expected:raise ValueError('SHA-256 mismatch: '+p.name)
                return y,rect,decode(raw,y,rect),digest(raw),url
            with urlopen(Request(url,headers={'User-Agent':'Sahel-CPC-academic-subset/1.0'}), timeout=100) as f: raw=f.read()
            z=decode(raw,y,rect)
            if expected and digest(raw)!=expected:raise ValueError('SHA-256 mismatch: '+p.name)
            p.write_bytes(raw); print('received',p.name,len(raw),flush=True)
            return y,rect,z,digest(raw),url
        except ValueError as exc:
            if 'SHA-256 mismatch' in str(exc):raise
            print('invalid response',p.name,repr(exc),flush=True);time.sleep(1+attempt)
        except Exception as exc:
            print('retry',p.name,repr(exc),flush=True);time.sleep(1+attempt)
    return y,rect,None,None,url
def bucket(r,cap):
    """Axes: years x days x grid cells. Missing handled by caller."""
    dem=np.repeat([2.5,4.25,5.25,3.5],[20,25,30,17])
    assert r.shape[1]==len(dem) and np.all(r>=0)
    s=np.full((r.shape[0],r.shape[2]),cap*.5);use=np.zeros_like(s);out=np.zeros_like(s)
    for t,d in enumerate(dem):
        wet=s+r[:,t,:];q=np.maximum(wet-cap,0);wet=np.minimum(wet,cap);u=np.minimum(wet,d)
        s=wet-u;use+=u;out+=q
    assert np.allclose(cap*.5+r.sum(1),s+use+out,atol=1e-7)
    return 100*use/dem.sum()
def flagscores(scores,years,p):
    b=years<=2010
    lo,hi=scores[b],scores[~b]
    q=float(np.quantile(lo,p,method='weibull'))
    return q,hi<q,int(np.sum(lo==q)),int(np.sum(hi==q))
def tabulate(tag,scope,A,B,yrs):
    qa,fa,tca,tea=A; qb,fb,tcb,teb=B
    test=yrs[yrs>2010]
    yes=lambda mask:','.join(str(y) for y in test[mask])
    both=fa&fb; either=fa|fb
    return dict(**tag,comparison=scope,threshold_a=round(qa,8),threshold_b=round(qb,8),
        calibration_ties_a=tca,calibration_ties_b=tcb,evaluation_ties_a=tea,evaluation_ties_b=teb,
        n_eval=len(test),both=int(sum(both)),a_only=int(sum(fa&~fb)),b_only=int(sum(~fa&fb)),
        neither=int(sum(~either)),jaccard=round(sum(both)/sum(either),8) if sum(either) else '',
        a_only_years=yes(fa&~fb),b_only_years=yes(~fa&fb),both_years=yes(both))
def run(cache):
    cache.mkdir(exist_ok=True,parents=True)
    rr,geo=weights(); rects=list(spans(rr)); obs={};sources=[]
    manifest=D/'input_manifest.csv'
    if manifest.exists():
        with manifest.open() as f:expect={r['url']:r['sha256_dap2'] for r in csv.DictReader(f)}
    else:expect={}
    jobs=[(y,r,cache,expect.get(query(y,r))) for y in YEARS for r in rects]
    with ThreadPoolExecutor(max_workers=4) as pool:
        for y,rect,data,sha,url in pool.map(fetch,jobs):
            obs[y,rect]=data
            sources.append(dict(year=y,y0=rect[0],y1=rect[1],x0=rect[2],x1=rect[3],sha256_dap2=sha or '',url=url))
    if expect:
        assert {r['url']:r['sha256_dap2'] for r in sources}==expect, 'input set diverged from the archived run'
    else:write('input_manifest.csv',sources)
    scores=[]; sums=[]; usedrows=[]; sy=[]; cy=[]; primary={}
    for c in CO:
        rows=[r for r in rr if r['country']==c]
        needed={rect for rect in rects if any(rect[2]<=r['ix']<=rect[3] for r in rows)}
        yset=[y for y in YEARS if all(obs[y,rect] is not None for rect in needed)]
        geo[c]['missing_years']=sorted(set(YEARS)-set(yset))
        if sum(y<=2010 for y in yset)!=30 or sum(y>2010 for y in yset)<10:
            geo[c]['status']='unavailable: incomplete years'; continue
        years=np.array(yset)
        arr=np.stack([np.stack([obs[y,z][:,r['iy']-z[0],r['ix']-z[2]] for r in rows
            for z in rects if z[2]<=r['ix']<=z[3]],axis=1) for y in years]).astype(float)
        valid=np.isfinite(arr)&(arr>=0)&(arr<=1000)
        complete=np.all(valid,axis=(0,1))
        w=np.array([r['weight'] for r in rows])[complete]
        geo[c].update(valid_area_fraction=float(w.sum()),complete_cells=int(sum(complete)),
            excluded_cells=int(sum(~complete)),included_years=len(years),days_per_year=106)
        for i,r in enumerate(rows): usedrows.append(dict(**r,valid_days=int(valid[:,:,i].sum()),complete=int(complete[i])))
        # Original strict-panel outcome retained independently of the fallback.
        geo[c]['status']='available' if w.sum()>=.9 else 'below 90% area'
        primary[c]=dict(geo[c])
        assert w.sum()<.9, 'Original gate passed on newer inputs; do not silently substitute the fallback'
        cells_year=valid.all(axis=1)
        w_full=np.array([r['weight'] for r in rows]); frac=cells_year@w_full
        keep=frac>=.95
        for i,y in enumerate(years):
            sy.append(dict(country=c,year=int(y),valid_cells=int(sum(cells_year[i])),total_cells=len(rows),
                valid_area_fraction=frac[i],in_analysis=int(keep[i])))
            for j,row in enumerate(rows):
                if not cells_year[i,j]:
                    missing=np.flatnonzero(~valid[i,:,j])
                    cy.append(dict(country=c,year=int(y),lat=row['lat'],lon=row['lon'],
                        invalid_dates=';'.join((date(int(y),6,24)+timedelta(days=int(k))).isoformat() for k in missing)))
        geo[c]=dict(area_km2=primary[c]['area_km2'],ncells=len(rows),included_years=int(sum(keep)),
            calibration_n=int(sum(keep&(years<=2010))),evaluation_n=int(sum(keep&(years>2010))),
            missing_years=years[~keep].tolist(),complete_area_all_kept=float(w_full[cells_year[keep].all(0)].sum()) if keep.any() else 0,
            min_kept_coverage=float(frac[keep].min()) if keep.any() else None,
            mean_kept_calibration_coverage=float(frac[keep&(years<=2010)].mean()) if (keep&(years<=2010)).any() else None,
            mean_kept_evaluation_coverage=float(frac[keep&(years>2010)].mean()) if (keep&(years>2010)).any() else None)
        if geo[c]['calibration_n']<25 or geo[c]['evaluation_n']<10:
            geo[c]['status']='insufficient matched-season support';continue
        arr=arr[keep]; masks=cells_year[keep]; years=years[keep]; p=1/(3 if c=='NER' else 4)
        for offset in [-7,0,7]:
            for cap in [30,60,90]:
                tag=dict(country=c,offset_days=offset,storage_mm=cap)
                tot=[]; water=[];agg=[]
                for yi,mask in enumerate(masks):
                    w=w_full[mask]/w_full[mask].sum()
                    daily=arr[yi:yi+1,7+offset:7+offset+92,:][:,:,mask]
                    mean=daily@w; tot.append(mean.sum())
                    assert np.allclose(tot[-1],daily.sum(1)@w)
                    water.append((bucket(daily,cap)@w)[0]);agg.append(bucket(mean[:,:,None],cap)[0,0])
                tot,water,agg=map(np.array,(tot,water,agg))
                q,qa,qs=[flagscores(x,years,p) for x in (tot,water,agg)]
                for i,y in enumerate(years):
                    scores.append(dict(**tag,year=int(y),rain_mm=round(tot[i],8),water_cell_pct=round(water[i],8),
                        water_aggregate_pct=round(agg[i],8),rain_flag=int(tot[i]<q[0]),
                        water_cell_flag=int(water[i]<qa[0]),water_aggregate_flag=int(agg[i]<qs[0])))
                sums.append(tabulate(tag,'rain_vs_cell',q,qa,years))
                sums.append(tabulate(tag,'cell_vs_aggregate',qa,qs,years))
        geo[c]['status']='available'
    (D/'coverage.json').write_text(json.dumps(geo,indent=2,sort_keys=True)+'\n')
    (D/'primary_coverage.json').write_text(json.dumps(primary,indent=2,sort_keys=True)+'\n')
    if usedrows:write('primary_cell_coverage.csv',usedrows)
    if sy:write('season_coverage.csv',sy)
    if cy:write('missing_cell_days.csv',cy)
    if scores:write('annual.csv',scores);write('comparisons.csv',sums)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--cache',required=True,type=Path);run(a.parse_args().cache)
