"""Recreate optional CHIRPS v2 duration benchmark from Digital Earth Africa COG ranges.
Run from repo root with numpy, geopandas/shapely, Pillow, xarray/netCDF installed.
For intermediate resumability, caches small monthly CSV records in --cache outside the repo.
Only DE Africa's v2.0 monthly series; no weather input to this script is an official WFP index.
"""
import argparse, concurrent.futures as cf, csv, hashlib, io, json, math, sys, time, urllib.request, zlib
from pathlib import Path
import numpy as np, shapely, xarray as xr
from PIL import Image
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
BASE='https://deafrica-input-datasets.s3.af-south-1.amazonaws.com/rainfall_chirps_monthly/'
sys.path.insert(0,str(ROOT/'analysis'))
from partB_return_periods import aois
from benchmark import read_rain,JAS,JAS_SHA,render
def grids():
    with xr.open_dataset(ROOT/'data/raw/chirps/chirps_jas_sahel.nc',decode_times=False) as d:
        X,Y=np.meshgrid(d.X.values,d.Y.values)
    geoms=aois();out={}
    # The IRI extraction reports longitudes on an edge: preserve the frozen
    # IRI cell identity (eastern pixel centre). Northings already at centres.
    for c in ('BFA','NER'):
        mask=shapely.contains_xy(geoms[c],X,Y)
        iy=np.rint((40-Y[mask])/.05-.5).astype(int)
        ix=np.rint((X[mask]+20)/.05).astype(int)
        out[c]=iy,ix
    return out
def get(url,start,end,etag=None):
    req=urllib.request.Request(url,headers={'Range':f'bytes={start}-{end}','User-Agent':'Sahel-CHIRPS-benchmark/1.0'}|({'If-Match':etag} if etag else {}))
    with urllib.request.urlopen(req,timeout=40) as r:
        raw=r.read();cr=r.headers.get('Content-Range','')
        if r.status!=206 or not cr.startswith(f'bytes {start}-{end}/') or len(raw)!=end-start+1:raise ValueError(f'invalid range {url} {cr}')
        return raw,r.headers['ETag']
def monthly(y,m,masks,cache):
    path=cache/f'{y}-{m:02d}.json'
    if path.exists():return json.loads(path.read_text())
    url=BASE+f'chirps-v2.0_{y}.{m:02d}.tif'
    for attempt in range(3):
        try:
            header,etag=get(url,0,16383)
            with Image.open(io.BytesIO(header)) as im:
                tags=im.tag_v2;w,h=int(tags[322]),int(tags[323]);offs=tags[324];sizes=tags[325]
                if im.size!=(1500,1600) or im.mode!='F' or tags[259]!=8 or tags.get(317,1)!=1 or header[:2]!=b'II':raise ValueError('unexpected raster format')
                if tuple(tags[33922])[3:5]!=(-20.,40.) or abs(tags[33550][0]-.05)>1e-7:raise ValueError('unexpected grid')
                cells={}
                for c,(yy,xx) in masks.items():
                    tiles=(yy//h)*math.ceil(im.width/w)+(xx//w); cells[c]=[(int(t),(yy[tiles==t]%h,xx[tiles==t]%w)) for t in np.unique(tiles)]
            keys=sorted({t for pieces in cells.values() for t,_ in pieces})
            # One contiguous payload, issued with the source revision from the header.
            a=min(offs[t] for t in keys);b=max(offs[t]+sizes[t] for t in keys)-1
            data,etag2=get(url,a,b,etag)
            if etag!=etag2:raise ValueError('source revision changed')
            blocks={t:np.frombuffer(zlib.decompress(data[offs[t]-a:offs[t]+sizes[t]-a]),dtype='<f4').reshape(h,w) for t in keys}
            means={}
            for c,pieces in cells.items():
                vals=np.concatenate([blocks[t][yx] for t,yx in pieces])
                if not np.all(np.isfinite(vals)&(vals>=0)):raise ValueError('missing raster cell')
                means[c]=float(np.mean(vals,dtype=np.float64))
            out=dict(year=y,month=m,etag=etag.strip('"'),range_start=a,range_end=b,sha256_range=hashlib.sha256(data).hexdigest(),**means)
            path.write_text(json.dumps(out,sort_keys=True));return out
        except Exception as e:
            if attempt==2:raise
            time.sleep(1+attempt)
def main():
    p=argparse.ArgumentParser();p.add_argument('--cache',required=True,type=Path);p.add_argument('--threads',type=int,default=6);args=p.parse_args()
    args.cache.mkdir(parents=True,exist_ok=True);masks=grids()
    if hashlib.sha256(JAS.read_bytes()).hexdigest()!=JAS_SHA:raise ValueError('JAS checksum')
    with JAS.open() as f:jas=read_rain(f)
    pairs=[(y,m) for y in range(1981,2025) for m in range(5,11)]
    def fetch_pair(ym):
        try: monthly(*ym,masks,args.cache)
        except urllib.error.HTTPError as e:
            if e.code!=404:raise
            print('DE Africa object unavailable:',ym)
    with cf.ThreadPoolExecutor(max_workers=min(8,args.threads)) as pool:list(pool.map(fetch_pair,pairs))
    from finalize import finalize
    finalize(args.cache)
if __name__=='__main__':main()
