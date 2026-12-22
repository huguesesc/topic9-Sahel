"""Reproduce the registered family sensitivity; standard library only."""
from pathlib import Path
from fractions import Fraction
from collections import defaultdict, Counter
from statistics import median
from math import isclose, isfinite
import csv, hashlib, gzip, io, argparse

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parent / 'bias_ensemble' / 'results'
MODELS = set('ACCESS-CM2 CNRM-ESM2-1 CanESM5-CanOE FGOALS-g3 FIO-ESM-2-0 GISS-E2-1-G HadGEM3-GC31-LL IITM-ESM INM-CM4-8 IPSL-CM6A-LR KACE-1-0-G MCM-UA-1-0 MIROC-ES2L MPI-ESM1-2-LR NESM3'.split())
GROUPS = {'GA7.1': {'ACCESS-CM2','HadGEM3-GC31-LL','KACE-1-0-G'}, 'ECHAM6.3': {'MPI-ESM1-2-LR','NESM3'}}
KEY = ('country','R','ssp','period','trigger')
HASHES = {'member_results.csv.gz':'733006621642649dd03d3ad08546e16e16d61f2d7d419241c09d7998efe8b166','paired.csv':'aff431381b984e65f0852cd42db94b49c0d04efd367d69aa05d12a57c7beb95b'}
def family(model,narrow=False):
    if narrow and model=='ACCESS-CM2':
        return model
    return next((k for k,v in GROUPS.items() if model in v), model)
def direction(x):
    return 'undefined' if x is None else ('equal' if abs(x-1)<=1e-7 else 'above' if x>1 else 'below')
def finite(s):
    if s in ('','NA','nan','NaN'):
        return None
    v=float(s)
    return v if isfinite(v) else None
def weighted(data):
    if not data:
        return None
    assert all(w>0 for _,w in data)
    seq=sorted(data); half=sum(w for _,w in seq)/2; total=0
    for i,(x,w) in enumerate(seq):
        total+=w
        if total==half:
            return (x+seq[i+1][0])/2
        if total>half:
            return x
    raise AssertionError('No weighted median')
def grouped(values,narrow=False):
    groups=defaultdict(list)
    for model,x in values.items():
        if x is not None:
            groups[family(model,narrow)].append(x)
    return dict(groups)
def massmedian(groups):
    return weighted([(x,Fraction(1,len(xs))) for xs in groups.values() for x in xs])
def rounded(v):
    return format(v,'.10g') if isinstance(v,float) else ('' if v is None else v)
def table(rows):
    f=io.StringIO(); w=csv.DictWriter(f, fieldnames=list(rows[0]),lineterminator='\n'); w.writeheader()
    for row in rows:
        w.writerow({k:rounded(v) for k,v in row.items()})
    return f.getvalue()
def reproduce():
    for f,h in HASHES.items():
        assert hashlib.sha256((ARCHIVE/f).read_bytes()).hexdigest()==h,f
    cells=defaultdict(lambda:defaultdict(dict)); members={}
    with gzip.open(ARCHIVE/'member_results.csv.gz','rt') as f:
        for r in csv.DictReader(f):
            if r['family']!='MM15' or r['method'] not in ('native','qdm'): continue
            assert r['status']=='preliminary' and r['payout_layer']=='stylised'
            model=r['model']; assert model in MODELS
            assert members.setdefault(model,r['member'])==r['member']
            d=cells[tuple(r[k] for k in KEY)][r['method']]
            assert model not in d
            v=finite(r['EPR']); p=finite(r['p0'])
            assert (v is None)==(not p)
            if v is not None:
                assert isclose(v, int(r['kf'])/int(r['nf'])/p, rel_tol=2e-7, abs_tol=1e-7)
            d[model]=v
    assert len(cells)==60 and set(members)==MODELS
    with (ARCHIVE/'paired.csv').open() as f:
        canon={tuple(r[k] for k in KEY):r for r in csv.DictReader(f) if r['family']=='MM15' and r['method']=='qdm'}
    assert set(canon)==set(cells)
    rows=[]; deleted=[]; cross=[]
    for key,dd in sorted(cells.items()):
        base=dict(zip(KEY,key))
        base['primary']=int(key[3]=='2041-2070' and (key[0],key[1]) in [('TCD','4'),('BFA','4'),('NER','3')])
        assert set(dd['native'])==set(dd['qdm'])==MODELS
        paired={m for m in MODELS if dd['native'][m] is not None and dd['qdm'][m] is not None}
        co=canon[key]; assert len(paired)==int(co['paired_valid'])
        for method,ref in [('native','median_native'),('qdm','median_adjusted')]:
            observed=median(dd[method][m] for m in paired); published=float(co[ref]); gap=abs(published-observed)
            cross.append(dict(**base,method=method,valid=len(paired),computed=observed,published=published,absolute_gap=gap))
            assert gap<=1e-6, (key,gap)
        for method,support in [('native','all_defined'),('native','paired'),('qdm','paired')]:
            subset=sorted(MODELS if support=='all_defined' else paired)
            vals={m:dd[method][m] for m in subset if dd[method][m] is not None}
            g=grouped(vals); n=grouped(vals,True)
            assert g
            full=massmedian(g)
            outs={}
            for excluded in sorted(g):
                outs[excluded]=massmedian({k:v for k,v in g.items() if k!=excluded})
                deleted.append(dict(**base,method=method,support=support,excluded_family=excluded,remaining_families=len(g)-1,median=outs[excluded],direction=direction(outs[excluded])))
            eq=median(vals.values()); assert eq==weighted([(x,Fraction(1)) for x in vals.values()])
            narrow=massmedian(n); nested=median(median(v) for v in g.values())
            rows.append(dict(**base,method=method,support=support,valid_models=len(vals),n_families=len(g),n_narrow_families=len(n),
                     missing_models=';'.join(sorted(MODELS-vals.keys())),empty_families=';'.join(sorted(set(map(family,MODELS))-g.keys())),
                     equal_models=eq,equal_families=full,shift=full-eq,dir_models=direction(eq),dir_families=direction(full),
                     narrow_family=narrow,narrow_direction=direction(narrow),median_of_family_medians=nested,nested_direction=direction(nested),
                     loo_min=min(outs.values()),loo_max=max(outs.values()),loo_below=sum(direction(v)=='below' for v in outs.values()),
                     loo_equal=sum(direction(v)=='equal' for v in outs.values()),loo_above=sum(direction(v)=='above' for v in outs.values())))
    assert sum(r['primary'] for r in rows)==54 and len(rows)==180 and len(cross)==120
    famrows=[dict(model=m,member=members[m],atmosphere_family=family(m),narrow_family=family(m,True)) for m in sorted(MODELS)]
    return {'model_families.csv':table(famrows),'summaries.csv':table(rows),'leave_family_out.csv':table(deleted),'baseline_checks.csv':table(cross)}
def fixtures():
    assert len(set(map(family,MODELS)))==12 and len({family(m,True) for m in MODELS})==13
    assert weighted([]) is None
    assert weighted([(0,Fraction(1)),(2,Fraction(1))])==1
    assert weighted([(0,Fraction(1)),(0,Fraction(1)),(2,Fraction(2))])==1
    assert massmedian({'a':[0,0,0],'b':[4]})==2
    assert massmedian({'a':[0,2],'b':[4]})==3
    assert grouped({'ACCESS-CM2':None,'KACE-1-0-G':0,'NESM3':None})=={'GA7.1':[0]}
    assert [direction(v) for v in (None,0,1,1+1e-8,2)]==['undefined','below','equal','equal','above']
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--check',action='store_true');args=p.parse_args()
    fixtures(); results=reproduce()
    for fn,s in results.items():
        path=HERE/'results'/fn
        if args.check: assert path.read_bytes()==s.encode(), fn
        else: path.parent.mkdir(exist_ok=True); path.write_bytes(s.encode())
    print('Verified fixed archives, finite ratios, fixtures, 120 baseline medians, 180 summaries; '+('outputs byte-matched.' if args.check else 'outputs regenerated.'))
