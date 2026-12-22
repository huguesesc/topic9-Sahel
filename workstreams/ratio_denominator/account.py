"""Prospectively specified unit-payout accounting; Python standard library."""
import argparse
import csv
import gzip
import hashlib
import io
import itertools
import math
import statistics as st
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / 'bias_ensemble/results/member_results.csv.gz'
PIN = '733006621642649dd03d3ad08546e16e16d61f2d7d419241c09d7998efe8b166'
KEY = ('country', 'R', 'ssp', 'period', 'trigger')
TRIG = {'absolute': 'fixed', 'percentile': 'rolling', 'expanding': 'expanding'}
CELLS = {('BFA',4), ('BFA',10), ('NER',3), ('TCD',4), ('TCD',5)}
PRIMARY = {('BFA',4), ('NER',3), ('TCD',4)}
PERIODS = {'2015-2040':26, '2041-2070':30}
def require(yes, msg):
    if not yes:
        raise ValueError(msg)
def near(a,b):
    return math.isclose(a,b,rel_tol=0,abs_tol=1e-10)
def side(r):
    return 0 if near(r,1.) else 1 if r>1 else -1
def account(f,p,q):
    require(0<=f<=1 and 0<=p<=1 and 0<q<=1, 'invalid frequency')
    nominal=f/q
    if p==0:
        return dict(native=None, nominal=nominal, future_term=nominal-1, denominator_term=None)
    actual=f/p
    change=actual-nominal
    require(near(actual-1,nominal-1+change) and near(actual,nominal*(q/p)), 'identity failed')
    return dict(native=actual, nominal=nominal, future_term=nominal-1, denominator_term=change)
def row(rec):
    k,n=int(rec['kf']),int(rec['nf'])
    require(n==PERIODS[rec['period']] and 0<=k<=n, 'future counts')
    f=k/n
    p=float(rec['p0']); t=TRIG[rec['trigger']]
    if t=='expanding':
        require(rec['k0']==rec['n0']=='', 'expanding counts must be empty')
        k0=n0=None
    else:
        k0,n0=int(rec['k0']),int(rec['n0'])
        require(0<=k0<=n0==34 and abs(p-k0/n0)<5.1e-9,'pricing counts')
        p=k0/n0
    require(abs(f-float(rec['f']))<5.1e-9,'archived future rate disagreement')
    R=int(rec['R']); q=1/R
    a=account(f,p,q)
    if p:
        require(math.isclose(a['native'],float(rec['EPR']),rel_tol=1e-7,abs_tol=1e-8),'archive EPR mismatch')
    else:
        require(rec['EPR']=='','expected missing archive ratio')
    require(rec['status']=='preliminary' and rec['payout_layer']=='stylised','scope')
    return dict(country=rec['country'],R=R,ssp=rec['ssp'],period=rec['period'],trigger=t,
                model=rec['model'],member=rec['member'],kf=k,nf=n,k0=k0,n0=n0,
                f=f,p0=p,q=q,**a)
def summarize(rs):
    pairs=[r for r in rs if r['native'] is not None]
    sizes=dict(n_total=len(rs),n_paired=len(pairs),n_zero_p=sum(r['p0']==0 for r in rs),
               n_zero_f=sum(r['kf']==0 for r in rs),n_zero_zero=sum(r['kf']==r['p0']==0 for r in rs))
    if not pairs:
        raise ValueError('empty common cohort; no group summary can be issued')
    med=lambda k: st.median(r[k] for r in pairs)
    avg=lambda k: st.mean(r[k] for r in pairs)
    n,s=med('native'),med('nominal')
    values=dict(median_f=med('f'), median_p0=med('p0'),q=pairs[0]['q'],
                median_native=n,ratio_of_medians=med('f')/med('p0'),median_nominal=s,
                shift_of_medians=n-s,mean_native_minus_one=avg('native')-1,
                mean_future_term=avg('future_term'),mean_denominator_term=avg('denominator_term'),
                median_native_side=side(n), median_nominal_side=side(s))
    require(near(values['mean_native_minus_one'],values['mean_future_term']+values['mean_denominator_term']),'mean identity')
    for k in ('native','nominal'):
        for d,label in [(-1,'below'),(0,'at'),(1,'above')]:
            values[f'n_{k}_{label}']=sum(side(r[k])==d for r in pairs)
    for a,b,label in [(-1,1,'below_to_above'),(1,-1,'above_to_below')]:
        values['n_native_to_nominal_'+label]=sum(side(r['native'])==a and side(r['nominal'])==b for r in pairs)
    values['n_reach_one']=sum(side(r['native'])!=0 and side(r['nominal'])==0 for r in pairs)
    values['n_leave_one']=sum(side(r['native'])==0 and side(r['nominal'])!=0 for r in pairs)
    return {**sizes,**values}
def extract():
    require(hashlib.sha256(SOURCE.read_bytes()).hexdigest()==PIN, 'unrecognised input hash')
    groups=defaultdict(list)
    with gzip.open(SOURCE,'rt',newline='') as f:
        for r in csv.DictReader(f):
            if (r['family'],r['method'])==('MM15','native'):
                v=row(r); groups[tuple(v[k] for k in KEY)].append(v)
    expected={(c,R,s,p,t) for c,R in CELLS for s,p,t in itertools.product(('ssp245','ssp585'),PERIODS,TRIG.values())}
    require(set(groups)==expected,'incorrect cell keys')
    models=None
    members=[]; totals=[]
    for key,rs in sorted(groups.items()):
        ids={(r['model'],r['member']) for r in rs}
        require(len(rs)==len(ids)==len({r['model'] for r in rs})==15,'model duplicate/missing')
        if models is not None:
            require(models==ids,'member set differs by group')
        models=ids
        members.extend(sorted(rs,key=lambda r:r['model']))
        totals.append(dict(zip(KEY,key),primary=(key[:2] in PRIMARY and key[3]=='2041-2070'),**summarize(rs)))
    return members,totals
def csv_bytes(rows):
    s=io.StringIO(newline='')
    w=csv.DictWriter(s,fieldnames=rows[0].keys(),lineterminator='\n')
    w.writeheader()
    for r in rows:
        w.writerow({k:(None if v is None else format(v,'.12g') if isinstance(v,float) else v) for k,v in r.items()})
    return s.getvalue().encode()
def run(check=False):
    rows,groups=extract()
    for name,data in [('groups.csv',csv_bytes(groups)),('members.csv',csv_bytes(rows))]:
        path=HERE/name
        if check:
            require(path.read_bytes()==data,'diff: '+name)
        else:
            path.write_bytes(data)
    print(f'{"Verified" if check else "Wrote"} {len(rows)} native member rows, {len(groups)} groups and {sum(g["primary"] for g in groups)} primary groups.')
if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__); cli.add_argument('--check',action='store_true')
    run(cli.parse_args().check)
