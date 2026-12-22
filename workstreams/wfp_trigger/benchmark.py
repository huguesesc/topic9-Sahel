"""Preliminary WFP schedule tests and project-rainfall comparisons; no observed losses."""
from pathlib import Path
import argparse, csv, hashlib, io, math, sys

HERE=Path(__file__).resolve().parent
JAS=HERE.parents[1]/"data"/"partB_chirps_jas_aoi.csv"
JAS_SHA="83d68722524ca0dc14fbfe7f822bf88ce35810b1524736c3b194a36c93db3f57"
SPECS={'BFA':4,'NER':3}
def read_rain(f,last=2024):
    out={}
    for row in csv.DictReader(f):
        y=int(row.get('year', row.get('')))
        if y in out: raise ValueError('duplicate year')
        out[y]={c:float(row[c]) for c in SPECS}
        if not all(math.isfinite(x) and x>=0 for x in out[y].values()): raise ValueError('invalid rain')
    if not set(range(1981,last+1)).issubset(out): raise ValueError('missing years')
    return out

def threshold(history,year,c,r):
    x=sorted(history[y][c] for y in range(year-30,year))
    k=31/r
    i=math.floor(k)
    return x[i-1]+(k-i)*(x[i]-x[i-1])

def share(v,a,e):
    if not all(math.isfinite(n) for n in (v,a,e)) or e>=a: raise ValueError('invalid index / terms')
    if v>a: return 0.
    if v<=e: return 1.
    return 0.5+0.5*(a-v)/(a-e)

def applicable(primary_status,primary,backup):
    if primary_status=="valid" and primary is not None: return "primary",primary
    if primary_status=="failed_confirmed" and backup is not None: return "backup",backup
    return None,None  # missing or undecided status, not automatic substitution

def comparisons(seasons):
    out=[]
    for c,project_r in SPECS.items():
        for y in range(2011,2025):
            for name,series in seasons.items():
                if y not in series:continue
                for r in (project_r,25):
                    v=series[y][c]; t=threshold(series,y,c,r)
                    out.append([c,y,name,r,y-30,y-1,f'{v:.6f}',f'{t:.6f}',int(v<t)])
    return out

def render(header,rows):
    b=io.StringIO(); w=csv.writer(b,lineterminator='\n');w.writerow(header);w.writerows(rows);return b.getvalue()

def outputs():
    if hashlib.sha256(JAS.read_bytes()).hexdigest()!=JAS_SHA:raise ValueError('unexpected JAS input')
    with JAS.open() as f:seasons={'JAS':read_rain(f)}
    if (HERE/'mayoct_aoi.csv').exists():
        import json
        end=json.loads((HERE/'coverage.json').read_text())['coverage_end']
        with (HERE/'mayoct_aoi.csv').open() as f:seasons['May-Oct']=read_rain(f,last=end)
    tests=[]
    with (HERE/'parameters.csv').open() as f:
        for row in csv.DictReader(f):
            a,e,l=float(row['attachment']),float(row['exhaustion']),int(row['limit_usd'])
            for n,v in [('above_attachment',a+0.0001),('at_attachment',a),('midway',(a+e)/2),('at_exhaustion',e),('below_exhaustion',e-0.0001)]:
                s=share(v,a,e)
                tests.append([row['iso3'],row['route'],n,f'{v:.6f}',f'{s:.6f}',f'{s*l:.2f}'])
    return {'rainfall_comparison.csv':render(['iso3','year','season','return_period','cal_start','cal_end','rain_mm_per_month','threshold_mm_per_month','stylised_event'],comparisons(seasons)),
            'synthetic_curve_checks.csv':render(['iso3','route','hypothetical_location','hypothetical_index','share','illustrative_usd_not_observed'],tests)}
def main():
    p=argparse.ArgumentParser();p.add_argument('--check',action='store_true');args=p.parse_args()
    for k,v in outputs().items():
        if args.check:
            if (HERE/k).read_bytes()!=v.encode():sys.exit(f'mismatch: {k}')
        else:(HERE/k).write_bytes(v.encode())
if __name__=='__main__':main()
