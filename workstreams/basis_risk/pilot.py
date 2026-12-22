"""Preliminary stylised July–September rainfall vs national FAO/WDI yield, not ARC."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
from statistics import median
import sys

HERE = Path(__file__).resolve().parent
RAIN = HERE.parents[1] / 'data' / 'partB_chirps_jas_aoi.csv'
RAIN_SHA = '83d68722524ca0dc14fbfe7f822bf88ce35810b1524736c3b194a36c93db3f57'
WDI_SHA = '9eed82b2bfe38847075eb4876e708681d5c946dfedf5946c489624d9e3f23654'
PERIOD = range(2011, 2026)
RET = {'TCD': 4, 'BFA': 4, 'NER': 3}
CATS = ('both', 'rain_only', 'yield_only', 'neither', 'unmatched')

def verify(path, expected):
    if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError(f'Frozen file {path.name} failed its SHA-256 check')

def percentile(window, r):
    """Weibull (Hyndman–Fan 6), no current year in the supplied window."""
    xs = sorted(window)
    if len(xs) != 30 or not all(math.isfinite(x) for x in xs):
        raise ValueError('Incomplete calibration')
    rank = (len(xs) + 1) / r
    lo = math.floor(rank)
    return xs[lo-1] + (rank - lo) * (xs[lo] - xs[lo-1])

def outcome(current, priors):
    if len(priors) != 5 or any(v is None or v <= 0 or not math.isfinite(v) for v in priors):
        return None, None, 'incomplete_prior_yields'
    m = median(priors)
    if current is None or current <= 0 or not math.isfinite(current):
        return m, None, 'missing_current_yield'
    return m, int(current < .9*m), ''

def rows():
    verify(RAIN, RAIN_SHA)
    raw = HERE / 'wdi_raw.json'
    verify(raw, WDI_SHA)
    meta, obs = json.loads(raw.read_bytes().decode('utf-8-sig'))
    if (meta['total'], meta['pages'], len(obs), meta['sourceid']) != (60, 1, 60, '2'):
        raise ValueError('Unexpected coverage or data source')
    ys = {}
    for d in obs:
        k = d['countryiso3code'], int(d['date'])
        if k in ys or d['indicator']['id'] != 'AG.YLD.CREL.KG':
            raise ValueError('Duplicate or wrong indicator')
        ys[k] = d['value']
    if set(ys) != {(c,y) for c in RET for y in range(2006,2026)}:
        raise ValueError('Country-year grid changed')
    rain = {}
    with RAIN.open() as f:
        for d in csv.DictReader(f):
            year = int(d[''])
            if year in rain:
                raise ValueError('Duplicate rainfall year')
            rain[year] = {c: float(d[c]) for c in RET}
    for c,r in RET.items():
        for y in PERIOD:
            th = percentile([rain[t][c] for t in range(y-30,y)], r)
            rainflag = int(rain[y][c] < th)
            value = ys[c,y]
            m, low, reason = outcome(value,[ys[c,t] for t in range(y-5,y)])
            cat = 'unmatched' if low is None else {
                (1,1):'both',(1,0):'rain_only',(0,1):'yield_only',(0,0):'neither'
            }[rainflag,low]
            yield dict(iso3=c,year=y,return_period=r,cal_start=y-30,cal_end=y-1,
                       jas_aoi=rain[y][c],rain_weibull_threshold=round(th,8),rain_trigger=rainflag,
                       national_yield_kg_ha=value,previous5_median_kg_ha=m,low_yield=low,
                       status=cat,missing_reason=reason)

def summarize(records):
    for c in RET:
        cr = [r for r in records if r['iso3']==c]
        counts = {k:sum(r['status']==k for r in cr) for k in CATS}
        yield dict(iso3=c,eligible=len(cr),matched=len(cr)-counts['unmatched'],**counts)

def render(records):
    import io
    buf = io.StringIO()
    writer = csv.DictWriter(buf,fieldnames=records[0].keys(),lineterminator='\n')
    writer.writeheader(); writer.writerows(records)
    return buf.getvalue()

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--check',action='store_true',help='Compare regenerated outputs without writing')
    args = p.parse_args()
    records = list(rows())
    for name, data in [('country_year.csv', records),('counts.csv',list(summarize(records)))]:
        path = HERE / name
        contents = render(data)
        if args.check:
            if path.read_bytes() != contents.encode():
                sys.exit(f'Output mismatch: {name}')
        else:
            path.write_bytes(contents.encode())

if __name__ == '__main__':
    main()
