"""Summarise only contiguous years independently validated against the frozen JAS."""
import json, csv, hashlib
from pathlib import Path
from benchmark import HERE,JAS,JAS_SHA,SPECS,read_rain,render
def finalize(cache):
    if hashlib.sha256(JAS.read_bytes()).hexdigest()!=JAS_SHA: raise ValueError('JAS hash')
    with JAS.open() as f:jas=read_rain(f)
    pairs=[(y,m) for y in range(1981,2025) for m in range(5,11)]
    cache=Path(cache); rows={}
    for y,m in pairs:
        p=cache/f'{y}-{m:02d}.json'
        if not p.exists():continue
        row=json.loads(p.read_bytes())
        if (row['year'],row['month'])!=(y,m):raise ValueError('incorrect month')
        rows[y,m]=row
    missing=sorted(set(pairs)-set(rows))
    end=min(y for y,m in missing)-1 if missing else 2024
    if end<2015:raise ValueError('less than five held-out years')
    usable=[y for y in range(1981,end+1)]
    def avg(y,ms,c):return sum(rows[y,m][c] for m in ms)/len(ms)
    errs=[abs(avg(y,(7,8,9),c)-jas[y][c]) for y in usable for c in SPECS]
    if max(errs)>=.1:raise ValueError('registered JAS control failed')
    data=render(['year','BFA','NER'],[[y,*[f'{avg(y,range(5,11),c):.8f}' for c in SPECS]] for y in usable])
    (HERE/'mayoct_aoi.csv').write_bytes(data.encode())
    fields=['year','month','etag','range_start','range_end','sha256_range','BFA','NER']
    (HERE/'mirror_manifest.csv').write_bytes(render(fields,[[rows[k][col] for col in fields] for k in sorted(rows)]).encode())
    meta={'full_primary_available':not bool(missing),'source_months_requested':len(pairs),'source_months_obtained':len(rows),'missing':[f'{y}-{m:02d}' for y,m in missing],'coverage_start':1981,'coverage_end':end,'evaluation_start':2011,'evaluation_end':end,'jas_controls':len(errs),'max_abs_jas_error_mm_per_month':max(errs),'paired_output':'full_if_complete_else_contiguous_secondary'}
    (HERE/'coverage.json').write_text(json.dumps(meta,sort_keys=True,indent=2)+'\n')
    return meta
if __name__=='__main__':
    import sys
    print(finalize(sys.argv[1]))
