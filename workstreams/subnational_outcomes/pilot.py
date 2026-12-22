#!/usr/bin/env python3
"""Build geometry and outcome tables with GDAL Python and the standard library."""
import argparse, csv, hashlib, io, statistics
from pathlib import Path
from collections import Counter, defaultdict
from osgeo import ogr, osr
from urllib.request import urlopen

REV = '5b62fb54665b2b21b541de2ca48b4b1380dd0664'
HASH = {'hvstat_africa_data_v1.2.csv':'f659e121e315b9d8656699e4b16421ed3b313e4c8d09d15199452000836dbef9','hvstat_africa_boundary_v1.2.gpkg':'259e152dcae5b8629b2b76f789abb114219e07347a1dc1efaf8185281f7d028e'}
BASE = 'https://raw.githubusercontent.com/HarvestStat/HarvestStat-Africa/'+REV+'/public/'
SYS = {'BF':['All (PS)','Rainfed (PS)'],'TD':['none'],'NE':['Rainfed (PS)']}
ISO = {'BF':'BFA','TD':'TCD','NE':'NER'}
AOIS = {'BF':('fieldmaps_bfa.shp.zip','bfa_adm1.shp','ADM1_PCODE',{'BF46','BF54','BF49','BF56'}),'TD':('hdx_tcd_admin_boundaries.geojson.zip','tcd_admin1.geojson','adm1_pcode',{'TCD07','TCD06','TCD19','TCD01','TCD17'}),'NE':('hdx_ner_admin_boundaries.geojson.zip','ner_admin0.geojson',None,set())}

def verified(cache, download):
    cache.mkdir(parents=True,exist_ok=True)
    for name, sha in HASH.items():
        f=cache/name
        if download and not f.exists():
            b=urlopen(BASE+name,timeout=120).read()
            assert hashlib.sha256(b).hexdigest()==sha
            f.write_bytes(b)
        if hashlib.sha256(f.read_bytes()).hexdigest()!=sha:
            raise ValueError('input checksum mismatch: '+str(f))

def project(g):
    epsg=osr.SpatialReference
    a,b=epsg(),epsg()
    for s,code in [(a,4326),(b,6933)]:
        s.ImportFromEPSG(code); s.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    g=g.Clone()
    g.Transform(osr.CoordinateTransformation(a,b))
    return g.MakeValid() if not g.IsValid() else g

def union(polys):
    u=ogr.Geometry(ogr.wkbMultiPolygon)
    def add(g):
        if g.GetGeometryName()=='POLYGON': u.AddGeometry(g)
        elif g.GetGeometryName() in ('GEOMETRYCOLLECTION','MULTIPOLYGON'):
            for child in g: add(child)
    for g in polys: add(g)
    return u.UnionCascaded()

def geos(repo, cache):
    cc=ogr.Open(str(cache/'hvstat_africa_boundary_v1.2.gpkg'))
    cross=[]; stats=[]; ids={}
    for iso,(archive,inner,key,wanted) in AOIS.items():
        ds=ogr.Open('/vsizip/'+str((repo/'data/raw/codab'/archive).resolve())+'/'+inner)
        src=ds.GetLayer(); gs=[]; seen=set()
        for f in src:
            if key and f.GetField(key) not in wanted: continue
            if key: seen.add(f.GetField(key))
            g=f.GetGeometryRef().Clone()
            if iso=='NE': g=g.Intersection(ogr.CreateGeometryFromWkt('POLYGON ((-30 0,40 0,40 17,-30 17,-30 0))'))
            gs.append(project(g))
        assert seen==wanted and gs
        a=union(gs); kept=[]; ids[iso]=set(); lyr=cc.GetLayer()
        lyr.SetAttributeFilter("country_code = '%s'"%iso)
        for f in lyr:
            g=project(f.GetGeometryRef()); inside=g.Intersection(a); area=inside.Area(); prop=area/g.Area()
            keep=prop>=.99
            fn=f.GetField('fnid')
            if keep:
                assert fn not in ids[iso]; ids[iso].add(fn); kept.append(inside)
            cross.append(dict(iso=iso,fnid=fn,admin_1=f.GetField('admin_1'),admin_2=f.GetField('admin_2') or '',unit_area_km2=round(g.Area()/1e6,4),in_aoi_km2=round(area/1e6,4),fraction_unit_in_aoi=round(prop,7),selected=int(keep)))
        assert kept
        covered=union(kept).Area()
        assert abs(covered-sum(g.Area() for g in kept))<.001*covered,'overlapping hierarchy'
        stats.append(dict(iso=iso,selected_units=len(kept),aoi_area_km2=round(a.Area()/1e6,2),covered_aoi_km2=round(covered/1e6,2),fraction_aoi_covered=round(covered/a.Area(),7)))
    return ids,cross,stats

def flag(y,base):
    if y is None or any(x is None for x in base): return None,None
    m=statistics.median(base)
    return (int(y<.9*m),m) if m>0 else (None,m)

def tables(repo,cache):
    zs,cross,geo=geos(repo,cache); records={}; panel=[]; counts=[]
    rain={(r['iso3'],int(r['year'])):int(r['rain_trigger']) for r in csv.DictReader((repo/'workstreams/basis_risk/country_year.csv').open())}
    for r in csv.DictReader((cache/'hvstat_africa_data_v1.2.csv').open()):
        c=r['country_code']; sy=r['crop_production_system']; crop=r['product']
        if c not in zs or r['fnid'] not in zs[c] or sy not in SYS[c] or crop not in ['Millet','Sorghum'] or r['season_name']!='Main': continue
        if r['planting_year']!=r['harvest_year'] or int(r['planting_month'])>9 or int(r['harvest_month'])<7: continue
        k=(c,sy,crop,r['fnid'],int(r['harvest_year']))
        if k in records: raise ValueError('duplicate '+str(k))
        records[k]=r
    for c in SYS:
        for sy in SYS[c]:
            for crop in ['Millet','Sorghum']:
                ys={}; tally=Counter()
                for y in range(2006,2026):
                    rr=[records.get((c,sy,crop,i,y)) for i in sorted(zs[c])]
                    valid=[x for x in rr if x and x['area']!='' and float(x['area'])>0 and x['production']!='' and float(x['production'])>=0]
                    a=sum(float(x['area']) for x in valid); p=sum(float(x['production']) for x in valid)
                    out=p/a if len(valid)==len(rr) else None; ys[y]=out
                    if y<2011: continue
                    low,m=flag(out,[ys[v] for v in range(y-5,y)]); trig=rain[ISO[c],y]
                    status='missing_current' if out is None else 'missing_baseline' if low is None else ('both' if trig and low else 'rain_only' if trig else 'yield_only' if low else 'neither')
                    tally[status]+=1
                    fmt=lambda v: '' if v is None else round(v,6)
                    panel.append(dict(iso=c,system=sy,crop=crop,year=y,expected_units=len(rr),reported_series=sum(x is not None for x in rr),units_valid=len(valid),qc_flagged_valid=sum(float(x['qc_flag'] or 0)>0 for x in valid),valid_area_ha=fmt(a) if valid else '',valid_production_t=fmt(p) if valid else '',complete_yield_t_ha=fmt(out),baseline_median_t_ha=fmt(m),rain_trigger=trig,low_yield='' if low is None else low,status=status))
                counts.append(dict(iso=c,system=sy,crop=crop,**{k:tally[k] for k in ['both','rain_only','yield_only','neither','missing_current','missing_baseline']}))
    return {'crosswalk.csv':sorted(cross,key=lambda r:(r['iso'],r['fnid'])),'geography.csv':geo,'year_panel.csv':panel,'counts.csv':counts}

def main():
    p=argparse.ArgumentParser(); p.add_argument('--repo',type=Path,default=Path(__file__).resolve().parents[2]);p.add_argument('--cache',type=Path,required=True); p.add_argument('--download',action='store_true');p.add_argument('--check',action='store_true')
    args=p.parse_args(); verified(args.cache,args.download)
    for name,rows in tables(args.repo,args.cache).items():
        s=io.StringIO(); w=csv.DictWriter(s,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
        path=Path(__file__).resolve().parent/name
        if args.check:
            if path.read_bytes()!=s.getvalue().encode(): raise SystemExit('does not reproduce: '+name)
        else: path.write_bytes(s.getvalue().encode())
        print(name,len(rows))
if __name__=='__main__': main()
