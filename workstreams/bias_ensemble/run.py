#!/usr/bin/env python3
"""Rebuild all member, holdout and matched tables; fail closed on the pinned inputs/checks."""
from pathlib import Path
from argparse import ArgumentParser
import hashlib
import gzip
import sys
import numpy as np
import pandas as pd
from methods import METHODS, WINDOWS, CELLS, mapped_path, metrics, map_block, quant

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
KEY = ["family", "model", "member", "ssp", "period", "country", "R", "trigger"]
GROUP = ["family", "ssp", "period", "country", "R", "trigger"]
C = ["TCD", "BFA", "NER"]
CTL = {"native": "native", "mean_scale": "affine negative control",
       "qdm": "retrospective multiplicative quantile delta mapping"}
LIMIT = 5.01e-6  # public baseline CSVs are rounded to five decimal places
FILES = {"MM15": ("r2_cmip6_model_level", "r4_cmip6_model_level_expanding"),
         "LE": ("r3_le_member_level", "r4_le_member_level_expanding")}


def verify_inputs():
    listed = {p.removeprefix("./"): h for h, p in
              (line.split(maxsplit=1) for line in (ROOT/"SHA256SUMS").read_text().splitlines() if line.strip())}
    files = {p for p in listed if p.endswith(".nc") and
             (p.startswith("data/raw/cmip6/") or p.startswith("data/raw/cmip6_le/")) and
             not p.endswith("_tos.nc")}
    files.update(("data/partB_chirps_jas_aoi.csv", "data/raw/cmip6/download_log.csv",
                  "data/feasibility/r3_le_plan.csv", "data/feasibility/cmip6_store_needed.csv",
                  "analysis/r3_analysis.py", "analysis/r2_analysis.py", "analysis/partB_return_periods.py"))
    files.update("data/raw/codab/"+p for p in ("fieldmaps_bfa.shp.zip","fieldmaps_mli.shp.zip",
                 "hdx_ner_admin_boundaries.geojson.zip","hdx_tcd_admin_boundaries.geojson.zip"))
    files.update(f"data/{name}.csv" for names in FILES.values() for name in names)
    rows = []
    for p in sorted(files):
        if p not in listed: raise ValueError(f"missing manifest entry {p}")
        actual = hashlib.sha256((ROOT/p).read_bytes()).hexdigest()
        if listed[p] != actual: raise ValueError(f"checksum failure {p}")
        rows.append(dict(path=p, sha256=actual))
    return pd.DataFrame(rows)


def paths():
    d = ROOT/"data"
    log = pd.read_csv(d/"raw/cmip6/download_log.csv")
    for model, g in log.groupby("model"):
        memb = g.member.unique()
        if len(memb)!=1: raise ValueError(f"inconsistent historical member {model}")
        stem = d/"raw/cmip6"/model
        for s in ("ssp245", "ssp585"):
            yield "MM15", model, memb[0], s, Path(str(stem)+"_historical.nc"), Path(str(stem)+f"_{s}.nc")
    plan = pd.read_csv(d/"feasibility/r3_le_plan.csv")
    for (model, mem), g in plan[plan["var"]=="pr"].groupby(["model","member"]):
        stem = d/"raw/cmip6_le"/(model+"_"+mem)
        for s in sorted(set(g.exp) & {"ssp245","ssp585"}):
            yield model, model, mem, s, Path(str(stem)+"_historical.nc"), Path(str(stem)+f"_{s}.nc")


def source_versions():
    """CMIP6 catalog provenance of the actual precipitation files used here."""
    d = ROOT/"data"
    master = pd.read_csv(d/"feasibility/cmip6_store_needed.csv")
    log = pd.read_csv(d/"raw/cmip6/download_log.csv")
    mm = master[master["var"]=="pr"].merge(log[["model","member","exp"]],
             on=["model","member","exp"],validate="one_to_one")
    mm["family"] = "MM15"
    le = pd.read_csv(d/"feasibility/r3_le_plan.csv")
    le = le.loc[le["var"]=="pr"].copy()
    le["family"] = le["model"]
    v = pd.concat([mm,le],ignore_index=True)
    v["source_institution"] = v.zstore.str.split("/").str[5]
    v["archive_version"] = v.zstore.str.rstrip("/").str.split("/").str[-1]
    if not v.archive_version.str.fullmatch(r"v[0-9]+").all():
        raise ValueError("missing archive version")
    if len(v)!=142:
        raise ValueError("expected 45 main-ensemble and 97 large-ensemble precipitation stores")
    return v[["family","source_institution","model","member","exp","archive_version","zstore"]]


def analyze():
    sys.path.insert(0, str(ROOT/"analysis"))
    import r3_analysis as r3  # frozen historical spatial/JAS aggregation
    obs = pd.read_csv(ROOT/"data/partB_chirps_jas_aoi.csv", index_col=0)
    rows, cv = [], []
    for family, mod, mem, ssp, h, s in paths():
        d = r3.series(h,s)
        years = d["years"]
        demo = dict(family=family, model=mod, member=mem)
        for c in C:
            raw = d["ser"][c] * (92/3)
            oh = obs.loc[1981:2014,c].to_numpy()
            for method in METHODS:
                series = mapped_path(raw, years, oh, method)
                if ssp=="ssp245":
                    tr = (years>=1981)&(years<=2000); te = (years>=2001)&(years<=2014)
                    z = map_block(raw[te],raw[tr],oh[:20],method)
                    for prob in (.10,.25,.50):
                        estimate, target = quant(z,prob), quant(oh[20:],prob)
                        cv.append(dict(**demo,country=c,method=method,q=prob,
                                       modeled_mm_month=estimate,chirps_mm_month=target,
                                       abs_error_mm_month=abs(estimate-target)))
                for _, R in [cell for cell in CELLS if cell[0]==c]:
                    for a,b in WINDOWS:
                        for row in metrics(series,years,R,a,b):
                            rows.append(dict(**demo,ssp=ssp,country=c,R=R,period=f"{a}-{b}",method=method,**row))
    return pd.DataFrame(rows), pd.DataFrame(cv)


def validate(data):
    native = data[data.method=="native"].copy()
    mm = native[native.family=="MM15"]
    le = native[native.family!="MM15"]
    counts = {}
    for key, df in [("MM15",mm),("LE",le)]:
        by = [k for k in KEY if k!="family" and not (k=="member" and key=="MM15")]
        orig = pd.concat([pd.read_csv(ROOT/"data"/(f+".csv")) for f in FILES[key]])
        m = df.merge(orig,on=by,suffixes=("","_v1"),how="outer",indicator=True,validate="one_to_one")
        if (m._merge!="both").any(): raise ValueError(f"unmatched {key} native rows")
        for col in ["nf","kf","n0","k0","p0","f","EPR"]:
            if not np.allclose(m[col],m[col+"_v1"],rtol=0,atol=LIMIT if col in ("p0","f","EPR") else 0,equal_nan=True):
                raise ValueError(f"v1 mismatch: {key} {col}")
        counts[key]=len(m)
    paired = native.merge(data[data.method=="mean_scale"],on=KEY,suffixes=("","_scaled"),validate="one_to_one")
    for k in ["nf","kf","n0","k0","p0","f","EPR"]:
        if not np.allclose(paired[k],paired[k+"_scaled"],rtol=0,atol=1e-12,equal_nan=True):
            raise ValueError(f"affine negative control mismatch {k}")
    return counts


def paired(data):
    base = data[data.method=="native"]
    allrows = []
    for method in ("mean_scale","qdm"):
        v = base.merge(data[data.method==method],on=KEY,suffixes=("_raw","_map"),validate="one_to_one")
        for g,d in v.groupby(GROUP,sort=True):
            new, old = d.sign_map,d.sign_raw
            defined = (old!="undefined")&(new!="undefined")
            allrows.append(dict(zip(GROUP,g),method=method,paired_members=len(d),paired_valid=int(defined.sum()),
                 median_native=d.loc[defined,"EPR_raw"].median(), median_adjusted=d.loc[defined,"EPR_map"].median(),
                 median_paired_diff=(d.loc[defined,"EPR_map"]-d.loc[defined,"EPR_raw"]).median(),
                 minus_to_plus=int(((old=="-")&(new=="+")).sum()),plus_to_minus=int(((old=="+")&(new=="-")).sum()),
                 to_neutral=int((defined&(new=="neutral")&(old!="neutral")).sum()),
                 from_neutral=int((defined&(old=="neutral")&(new!="neutral")).sum()),
                 changed_kf=int((d.kf_map!=d.kf_raw).sum()),
                 unchanged_kf=int((d.kf_map==d.kf_raw).sum()),
                 undefined_either=int((~defined).sum())))
    return pd.DataFrame(allrows)


def main():
    p = ArgumentParser(description=__doc__); p.add_argument("--out",type=Path,default=HERE/"results")
    out = p.parse_args().out
    inputs = verify_inputs()
    data, holdout = analyze()
    checks=validate(data); pair=paired(data)
    # Holdout errors use one historical sequence per member, never count both SSPs twice.
    hp=holdout.pivot(index=["family","model","member","country","q"],columns="method",values="abs_error_mm_month")
    hp["qdm_better_than_scale"]=hp.qdm < hp.mean_scale - 1e-12
    hs=hp.groupby(["family","country","q"]).agg(n=("native","count"),raw_median_abs_err=("native","median"),
          scaled_median_abs_err=("mean_scale","median"),qdm_median_abs_err=("qdm","median"),
          n_qdm_better_than_scale=("qdm_better_than_scale","sum")).reset_index()
    out.mkdir(parents=True,exist_ok=True)
    for name, tab, cols in [("member_results",data,KEY+["method"]),("holdout_members",holdout,["family","model","member","country","q","method"]),
        ("paired",pair,GROUP+["method"]),("holdout_summary",hs,["family","country","q"]),("input_hashes",inputs,["path"]),
        ("source_versions",source_versions(),["family","model","member","exp"])]:
        tab=tab.sort_values(cols)
        if name not in ("input_hashes","source_versions"):
            tab=tab.assign(status="preliminary",payout_layer="stylised")
        text=tab.to_csv(index=False,float_format="%.8g",lineterminator="\n").encode("utf-8")
        if name in ("member_results","holdout_members"):
            (out/(name+".csv.gz")).write_bytes(gzip.compress(text,compresslevel=9,mtime=0))
        else:
            (out/(name+".csv")).write_bytes(text)
    print("Native rows matched:",checks,"; affine controls:",len(data)//3,"; source hashes:",len(inputs))
    print("Scenario-method rows",len(data),"holdout rows",len(holdout),"paired groups",len(pair))

if __name__=="__main__":
    main()
