"""Regenerate both preliminary tables from the project root; Python 3 stdlib only."""
import argparse
import csv
import hashlib
import itertools
import sys
from collections import defaultdict
from pathlib import Path
from statistics import median

FILES = {"data/r2_cmip6_model_level.csv": "6ac3617ba54907dc34f9cbb280722a9325f6f1808b01113d3217f1a71e986792",
         "data/r4_cmip6_model_level_expanding.csv": "b10925864e534a5343aac6f37afeee28e0d734d9e95fcbf29489543fc99834a4"}
R = {"BFA": 4, "TCD": 4, "NER": 3}
EPS = 1e-10

def direction(x):
    return int(x > 1+EPS) - int(x < 1-EPS)

def fmt(x):
    return f"{x:.6f}"

def window_table():
    yield ["n","k","iid_p_zero_at_quarter","iid_95_upper_if_zero","f_minus_one","f","f_plus_one"]
    for n,k in itertools.product((13,15),(0,1)):
        yield [n,k,fmt(.75**n) if k==0 else "",fmt(1-.05**(1/n)) if k==0 else "",
               fmt(max(0,k-1)/n),fmt(k/n),fmt(min(n,k+1)/n)]

def stress_table():
    cells = defaultdict(dict)
    for name, sha in FILES.items():
        path = Path(name)
        assert hashlib.sha256(path.read_bytes()).hexdigest()==sha, f"Input changed: {name}"
        with path.open(newline="") as f:
            for row in csv.DictReader(f):
                if row["period"]!="2041-2070" or row["primary"]!="True":
                    continue
                group = row["country"],row["ssp"],row["trigger"]
                k,n = int(row["kf"]),int(row["nf"])
                assert 0<=k<=n==30 and int(row["R"])==R[group[0]]
                p = int(row["k0"])/int(row["n0"]) if "k0" in row else float(row["p0"])
                assert 0<p<=1
                vals = [max(0,min(n,k+d))/(n*p) for d in (-1,0,1)]
                assert abs(vals[1]-float(row["EPR"]))<.0001
                assert row["model"] not in cells[group]
                cells[group][row["model"]] = vals
    assert set(cells)==set(itertools.product(R,("ssp245","ssp585"),("absolute","percentile","expanding")))
    assert len({frozenset(x) for x in cells.values()})==1
    yield ["country","ssp","trigger","n_models","median_low","median_epr","median_high","median_status","lomo_low","lomo_high","lomo_status","model_fragile","model_neutral"]
    for key,rows in sorted(cells.items()):
        assert len(rows)==15
        vals = list(rows.values())
        lo,mid,hi = map(median,zip(*vals))
        ds = [median([r[1] for j,r in enumerate(vals) if j!=i]) for i in range(len(vals))]
        a,b = min(ds),max(ds)
        def status(l,h):
            if direction(mid)==0:
                return "neutral"
            return "fragile" if direction(l)<=0<=direction(h) else "preserved"
        fragile = sum(direction(m)!=0 and direction(l)<=0<=direction(h) for l,m,h in vals)
        neutral = sum(direction(m)==0 for _,m,_ in vals)
        yield [*key,len(rows),fmt(lo),fmt(mid),fmt(hi),status(lo,hi),fmt(a),fmt(b),status(a,b),fragile,neutral]

if __name__=="__main__":
    parser=argparse.ArgumentParser(__doc__)
    parser.add_argument("table",choices=["windows","models"])
    what=parser.parse_args().table
    csv.writer(sys.stdout,lineterminator="\n").writerows(window_table() if what=="windows" else stress_table())
