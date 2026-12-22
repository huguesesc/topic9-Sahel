"""Niamey JAS pilot. Python >=3.9, standard library only. See AMENDMENT.md."""
import argparse
import csv
import hashlib
import io
import json
import math
from datetime import date, timedelta
from pathlib import Path

HERE = Path(__file__).resolve().parent
AOI = HERE.parents[1] / "data/partB_chirps_jas_aoi.csv"
SOURCE = "https://power.larc.nasa.gov/api/temporal/daily/point?parameters=PRECTOTCORR&community=AG&longitude=2.125&latitude=13.5&start=19810101&end=20251231&format=JSON&time-standard=UTC"
YEARS = range(1981, 2026)
CAPS = (30, 60, 90)
DEMAND = [2.50]*20 + [4.25]*25 + [5.25]*30 + [3.50]*17

def keys(year):
    return [(date(year, 7, 1)+timedelta(days=i)).strftime("%Y%m%d") for i in range(92)]

def nonnegative(n):
    x = float(n)
    if not math.isfinite(x) or x < 0:
        raise ValueError(f"invalid measurement: {n}")
    return x

def season(values, year):
    days = keys(year)
    try:
        return [nonnegative(values[d]) for d in days]
    except (KeyError, ValueError, TypeError):
        return None  # invalid/missing is not zero; entire year excluded, recorded below

def unique(pairs):
    ret = {}
    for k, v in pairs:
        if k in ret: raise ValueError(f"duplicate key: {k}")
        ret[k] = v
    return ret

def subset(raw):
    d = json.loads(raw, object_pairs_hook=unique)
    assert d["parameters"]["PRECTOTCORR"]["units"] == "mm/day"
    assert d["geometry"]["coordinates"][:2] == [2.125, 13.5]
    assert d["header"]["time_standard"] == "UTC" and d["header"]["sources"] == ["MERRA2"]
    v = d["properties"]["parameter"]["PRECTOTCORR"]
    rows = []
    for y in YEARS:
        for day in keys(y):
            if day in v: rows.append((day, v[day]))
    return csvtext(("date_utc", "precip_mm"), rows)

def csvtext(header, rows):
    st = io.StringIO()
    w = csv.writer(st, lineterminator="\n")
    w.writerow(header)
    w.writerows(rows)
    return st.getvalue()

def values(path):
    with path.open(newline="") as f:
        return unique((r["date_utc"], r["precip_mm"]) for r in csv.DictReader(f))

def balance(rain, capacity):
    if len(rain) != len(DEMAND) or not math.isfinite(capacity) or capacity <= 0:
        raise ValueError("need 92 daily measurements and a positive finite capacity")
    start = store = capacity/2
    actual = drained = 0.0
    for p, demand in zip(rain, DEMAND):
        incoming = store + nonnegative(p)
        drained += max(incoming-capacity, 0)
        wet = min(incoming, capacity)
        used = min(wet, demand)
        actual += used
        store = wet-used
    if not math.isclose(start+sum(rain), drained+actual+store, abs_tol=1e-8):
        raise ArithmeticError("water accounting mismatch")
    return 100*actual/sum(DEMAND), actual, drained, store

def quantile(x, p=1/3):
    z = sorted(x)
    h = min(len(z)-1, max(0, (len(z)+1)*p-1))
    j = math.floor(h)
    return z[j]+(h-j)*(z[min(j+1,len(z)-1)]-z[j])

def contingency(a, b):
    if len(a)!=len(b): raise ValueError("unpaired series")
    both = sum(x and y for x,y in zip(a,b))
    ao,bo = sum(a)-both, sum(b)-both
    union = both+ao+bo
    return dict(both=both,first_only=ao,second_only=bo,neither=len(a)-union,
                jaccard=both/union if union else None)

def compute(daily, aoi):
    names = ["point_mm","aoi_mm"]+[f"water_{k}_pct" for k in CAPS]
    data = {}
    excluded = []
    for y in YEARS:
        rain = season(daily,y)
        if rain is None or y not in aoi:
            excluded.append(y)
            continue
        data[y] = [sum(rain),3*nonnegative(aoi[y])]+[balance(rain,k)[0] for k in CAPS]
    train = [y for y in data if y<=2010]
    test = [y for y in data if y>2010]
    if len(train)<25 or len(test)<10: raise ValueError("insufficient complete paired seasons")
    thr = [quantile([data[y][j] for y in train]) for j in range(len(names))]
    flags = {y:[int(v<t) for v,t in zip(row,thr)] for y,row in data.items()}
    rows = [(y, "calibration" if y<=2010 else "evaluation", *[f"{v:.8f}" for v in data[y]], *flags[y]) for y in data]
    annual = csvtext(["year","window",*names,*["event_"+n for n in names]], rows)
    def events(years,j): return [flags[y][j] for y in years]
    return annual, dict(excluded_years=excluded,n_calibration=len(train),n_evaluation=len(test),
        thresholds=dict(zip(names,thr)),calibration_events={n:sum(events(train,j)) for j,n in enumerate(names)},
        evaluation_event_years={n:[y for y in test if flags[y][j]] for j,n in enumerate(names)},
        evaluation_pairs={names[i]+"_vs_"+names[j]:contingency(events(test,i),events(test,j)) for i,j in [(0,2),(0,3),(0,4),(1,0)]})

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw",type=Path,help="re-extract the NASA JSON and check against the committed JAS-only copy")
    parser.add_argument("--check",action="store_true",help="check rather than write outputs")
    opts = parser.parse_args()
    daily = HERE/"niamey_jas_daily.csv"
    if opts.raw and subset(opts.raw.read_bytes()).encode()!=daily.read_bytes():
        raise SystemExit("API values differ from frozen daily subset; do not overwrite silently")
    pins = json.loads((HERE/"input_hashes.json").read_text())
    for path in [daily,AOI]:
        if hashlib.sha256(path.read_bytes()).hexdigest()!=pins[path.name]:
            raise SystemExit("checksum failed: "+path.name)
    with AOI.open(newline="") as f:
        obs = unique((int(r[""]),r["NER"]) for r in csv.DictReader(f))
    annual, comparison = compute(values(daily),obs)
    for name, content in [("annual.csv",annual),("comparisons.json",json.dumps(comparison,indent=2,sort_keys=True,allow_nan=False)+"\n")]:
        path = HERE/name
        if opts.check:
            if not path.exists() or path.read_bytes()!=content.encode(): raise SystemExit("output mismatch: "+name)
        else: path.write_bytes(content.encode())
    print("Verified" if opts.check else "Generated",len(comparison["excluded_years"]),"excluded seasons;",comparison["n_calibration"],"calibration +",comparison["n_evaluation"],"evaluation.")

if __name__=="__main__":
    main()
