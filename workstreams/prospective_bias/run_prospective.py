"""Rebuild checked member rows and paired summaries; no external downloads required."""
import argparse, hashlib
from itertools import product
from pathlib import Path
import numpy as np
import pandas as pd

from prospective import (HERE, ROOT, UP, PRIMARY, METHODS, mapped_path, metrics,
                         prospective, sys)

GROUP = ["country", "R", "ssp", "trigger"]
KEY = GROUP + ["model", "member", "method"]
UP_HASH = {"methods.py": "e18fcd997c03b7855dc3f838f3c5ae0ee5f584e0d9da42df8f1baa2e9e694c00",
           "results/member_results.csv.gz": "733006621642649dd03d3ad08546e16e16d61f2d7d419241c09d7998efe8b166",
           "results/input_hashes.csv": "524bbceb516500ce6b98d20adad6465140404b419df88e601509c37b33bcae6f"}


def check_sources():
    upstream = pd.read_csv(UP / "results/input_hashes.csv").set_index("path").sha256.to_dict()
    manifest = {p.removeprefix("./"): h for h,p in
                (s.split(maxsplit=1) for s in (ROOT/"SHA256SUMS").read_text().splitlines() if s.strip())}
    files = {p: d for p,d in upstream.items() if p.startswith("data/raw/cmip6/") or p.startswith("data/raw/codab/")
             or p in ("analysis/r3_analysis.py", "analysis/r2_analysis.py", "analysis/partB_return_periods.py",
                      "data/partB_chirps_jas_aoi.csv")}
    for p,d in files.items():
        if manifest.get(p) != d or hashlib.sha256((ROOT/p).read_bytes()).hexdigest() != d:
            raise ValueError(f"checksum failure: {p}")
    for p,d in UP_HASH.items():
        if hashlib.sha256((UP/p).read_bytes()).hexdigest() != d:
            raise ValueError(f"upstream checksum failure: {p}")
    return len(files), len(UP_HASH)


def analyze():
    sys.path.insert(0, str(ROOT / "analysis"))
    import r3_analysis as r3
    d = ROOT/"data"
    log = pd.read_csv(d/"raw/cmip6/download_log.csv")
    chirps = pd.read_csv(d/"partB_chirps_jas_aoi.csv",index_col=0)
    obsbase = chirps.loc[1981:2014]
    assert np.array_equal(obsbase.index, np.arange(1981,2015))
    rows = []
    for model,g in log.groupby("model"):
        members = g.member.unique()
        assert len(members) == 1
        for ssp in ("ssp245","ssp585"):
            stem = d/"raw/cmip6"/model
            weather = r3.series(str(stem)+"_historical.nc", str(stem)+f"_{ssp}.nc")
            years = weather["years"]
            for country,R in PRIMARY.items():
                x = weather["ser"][country] * (92/3)
                obs = obsbase[country].to_numpy()
                for method in METHODS:
                    if method in ("native","qdm_retro"):
                        y = mapped_path(x, years, obs, "qdm" if method == "qdm_retro" else "native")
                    else:
                        y = prospective(x,years,obs,method)
                        cut = 2050-1950+1
                        z = prospective(x[:cut],years[:cut],obs,method)
                        altered = x.copy(); altered[cut:] = x[cut:][::-1]*3.11
                        assert np.array_equal(z,y[:cut])
                        assert np.array_equal(z,prospective(altered,years,obs,method)[:cut])
                        assert list(metrics(z,years[:cut],R,2041,2050)) == list(metrics(y,years,R,2041,2050))
                    for result in metrics(y,years,R,2041,2070):
                        rows.append(dict(country=country,R=R,ssp=ssp,model=model,member=members[0],
                                         period="2041-2070",method=method,**result))
    df = pd.DataFrame(rows)
    assert len(df) == 18*15*4 and not df.duplicated(KEY).any()
    return df


def validate(df):
    orig = pd.read_csv(UP/"results/member_results.csv.gz")
    orig = orig[(orig.family=="MM15") & (orig.period=="2041-2070") &
                (orig.R==orig.country.map(PRIMARY)) & orig.method.isin(["qdm","native"])].copy()
    orig["method"] = orig.method.replace({"qdm":"qdm_retro"})
    cols = ["kf","nf","k0","n0","p0","f","EPR"]
    m = df[df.method.isin(["native","qdm_retro"])].merge(orig[KEY+cols],on=KEY,
                  suffixes=("","_published"),how="outer",indicator=True,validate="one_to_one")
    assert len(m) == 540 and (m._merge=="both").all()
    for c in cols:
        np.testing.assert_allclose(m[c], m[c+"_published"], rtol=5.1e-8 if c in ("p0","f","EPR") else 0,
                                   atol=1e-14,equal_nan=True,err_msg=c)
    return len(m)


def summarize(df):
    out = []
    for g,sub in df.groupby(GROUP):
        w = sub.pivot(index=["model","member"],columns="method",values="EPR")
        assert set(w.columns)==set(METHODS) and len(w)==15
        w = w.reindex(columns=METHODS).dropna()
        for name in METHODS:
            ind = (w[name]-1).abs() < 1e-12
            sel = sub[sub.method==name].set_index(["model","member"]).loc[w.index]
            out.append(dict(zip(GROUP,g),period="2041-2070",method=name,paired_valid=len(w),
                undefined_any=15-len(w),median_ratio=w[name].median(),
                median_paired_diff_vs_native=(w[name]-w.native).median(),
                median_paired_diff_vs_retro=(w[name]-w.qdm_retro).median(),
                below_one=int(((w[name]<1) & ~ind).sum()),at_one=int(ind.sum()),
                above_one=int(((w[name]>1) & ~ind).sum()),median_future_frequency=sel.f.median(),
                median_pricing_frequency=sel.p0.median()))
    return pd.DataFrame(out)


def main():
    p = argparse.ArgumentParser(description=__doc__);p.add_argument("--out",type=Path,default=HERE/"results")
    out = p.parse_args().out
    print("Verified source files and upstream artifacts:",check_sources(),flush=True)
    df = analyze()
    print("Native/retrospective reference rows reproduced:",validate(df))
    summary = summarize(df)
    out.mkdir(parents=True,exist_ok=True)
    for name,tab,sort in [("members",df,KEY),("paired",summary,GROUP+["method"])]:
        tab.sort_values(sort).assign(status="preliminary",payout_layer="stylised").to_csv(
            out/(name+".csv"),index=False,float_format="%.10g",lineterminator="\n")
    print(f"Saved {len(df)} member rows; {len(summary)} primary summaries.")

if __name__=="__main__":
    main()
