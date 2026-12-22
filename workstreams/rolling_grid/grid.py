"""Stylised unit-payout sensitivity; climate transforms from PR #4 stay fixed."""
from pathlib import Path
import sys, hashlib, math, json
import numpy as np
import pandas as pd
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
BIAS=ROOT/"workstreams/bias_ensemble"
sys.path.insert(0,str(BIAS))
from methods import CELLS, WINDOWS, mapped_path
from run import verify_inputs, paths
Y=np.arange(1950,2071); W=(15,20,25,30); Q=("weibull","linear","inverted_cdf"); T=("strict","inclusive")
TRIG=("absolute","percentile","expanding")
KEY=["ssp","period","country","R","trigger"]
BASE=(30,"weibull","strict")
def threshold(x,R,q):
    """Use PR4 arithmetic for type 6, including its floating point knot handling."""
    s=np.sort(x,axis=-1); n=s.shape[-1]
    if q=="inverted_cdf":return s[..., (n+R-1)//R-1]
    if q=="weibull": idx=(1/R)*(n+1)
    elif q=="linear": idx=1+(n-1)*(1/R)
    else: raise ValueError(q)
    idx=min(max(idx,1),n); k=math.floor(idx); frac=idx-k
    if not frac:return s[...,k-1]
    return s[...,k-1]+frac*(s[...,k]-s[...,k-1])
def flags(v,thr,t):
    if t=="strict":return np.less(v,thr)
    if t=="inclusive":return np.less_equal(v,thr)
    raise ValueError(t)
def trailing(x,w):
    """Pair current values 1981–2070 with the previous w summers."""
    ref=np.lib.stride_tricks.sliding_window_view(x,w)[31-w:121-w]
    if ref.shape!=(90,w): raise ValueError("incomplete trailing history")
    return ref,x[31:]
def events(x,R,w,q,t,tr):
    h=x[31:65]
    if tr=="absolute":
        th=threshold(h,R,q)
        e=flags(x[65:],th,t); d=np.repeat(flags(h,th,t).mean(),56)
    elif tr=="percentile":
        ref,now=trailing(x,w); th=threshold(ref,R,q)
        z=flags(now,th,t); e=z[34:]; d=np.repeat(z[:34].mean(),56)
    elif tr=="expanding":
        a=[]; b=[]
        for i in range(65,121):
            ref=x[33:i]; th=threshold(ref,R,q)
            a.append(flags(x[i],th,t)); b.append(flags(ref,th,t).mean())
        e=np.asarray(a); d=np.asarray(b)
    else: raise ValueError(tr)
    for (a,b),sl in zip(WINDOWS,(slice(0,26),slice(26,56))):
        f=e[sl].mean(); p=d[sl].mean()
        yield f"{a}-{b}",int(e[sl].sum()),p,(f/p if p else np.nan)
def sign(x):
    if not np.isfinite(x):return "U"
    return "0" if abs(x-1)<=1e-12 else ("+" if x>1 else "-")
def collect():
    sys.path.insert(0,str(ROOT/"analysis")); import r3_analysis as r3
    verify_inputs()
    obs=pd.read_csv(ROOT/"data/partB_chirps_jas_aoi.csv",index_col=0)
    paths_by_member=[]
    for family,model,member,ssp,h,f in paths():
        if family!="MM15": continue
        d=r3.series(h,f); assert np.array_equal(d["years"],Y)
        for c in set(k[0] for k in CELLS):
            raw=d["ser"][c]*(92/3); oh=obs.loc[1981:2014,c].to_numpy()
            paths_by_member.append((model,member,ssp,c,{m:mapped_path(raw,Y,oh,m) for m in ("native","qdm")}))
    return paths_by_member
def panel(paths_,specs):
    rows=[]
    for model,member,ssp,c,series in paths_:
        for _,R in (cell for cell in CELLS if cell[0]==c):
            for w,q,t,tr in specs:
                ev={m:list(events(x,R,w,q,t,tr)) for m,x in series.items()}
                for raw,adj in zip(ev["native"],ev["qdm"]):
                    assert raw[0]==adj[0]
                    rows.append((w,q,t,ssp,raw[0],c,R,tr,model,member,*raw[1:],*adj[1:]))
    return pd.DataFrame(rows,columns=["w","q","tie"]+KEY+["model","member","kf_n","p0_n","epr_n","kf_q","p0_q","epr_q"])
def summarize(data):
    rows=[]
    for keys,g in data.groupby(["w","q","tie"]+KEY,sort=True):
        assert len(g)==g.model.nunique()==15
        valid=g.dropna(subset=["epr_n","epr_q"])
        a,b=valid.epr_n.median(),valid.epr_q.median()
        p,q=valid.epr_n.map(sign),valid.epr_q.map(sign)
        rows.append(dict(zip(["w","q","tie"]+KEY,keys),paired_valid=len(valid),undefined_pairs=15-len(valid),
           median_native=a,median_qdm=b,transition=sign(a)+sign(b),
           above_to_below=int(((p=="+")&(q=="-")).sum()),below_to_above=int(((p=="-")&(q=="+")).sum()),
           to_neutral=int(((p!="0")&(q=="0")).sum()),from_neutral=int(((p=="0")&(q!="0")).sum()),both_neutral=int(((p=="0")&(q=="0")).sum()),
           above_native=int((p=="+").sum()),above_qdm=int((q=="+").sum())))
    return pd.DataFrame(rows)
def validate(reference,rows):
    orig=pd.read_csv(BIAS/"results/paired.csv").query("family=='MM15' and method=='qdm'")
    m=reference.merge(orig,on=KEY,validate="one_to_one",suffixes=("","_v1"))
    assert len(m)==60 and (m.paired_valid==m.paired_valid_v1).all()
    for l,r in [("median_native","median_native_v1"),("median_qdm","median_adjusted")]:
        np.testing.assert_allclose(m[l],m[r],rtol=5.01e-8,atol=5e-9,equal_nan=True)
    assert (m.above_to_below==m.plus_to_minus).all() and (m.below_to_above==m.minus_to_plus).all()
    orig_rows=pd.read_csv(BIAS/"results/member_results.csv.gz").query("family=='MM15' and method!='mean_scale'")
    checks=0
    for method,suffix in [("native","n"),("qdm","q")]:
        join=rows.merge(orig_rows.query("method==@method"),on=KEY+["model","member"],validate="one_to_one")
        assert len(join)==900 and (join["kf_"+suffix]==join.kf).all()
        for l,r in [("p0_"+suffix,"p0"),("epr_"+suffix,"EPR")]:
            np.testing.assert_allclose(join[l],join[r],rtol=5.01e-8,atol=5e-9,equal_nan=True)
        checks+=len(join)
    return checks
def main():
    out=HERE/"results"; out.mkdir(exist_ok=True); paths_=collect()
    rows=panel(paths_,[(30,"weibull","strict",tr) for tr in TRIG]); ref=summarize(rows)
    print("Verified baseline member/method rows:",validate(ref,rows),flush=True)
    specs=[(w,q,t,tr) for q in Q for t in T for tr in TRIG for w in (W if tr=="percentile" else (30,)) if (w,q,t)!=BASE]
    # An unchanged control should never be counted as a second experimental result.
    all_groups=pd.concat([ref,summarize(panel(paths_,specs))],ignore_index=True)
    all_groups["lookback"]=all_groups.w.where(all_groups.trigger=="percentile").astype("Int64")
    all_groups=all_groups.drop(columns="w")
    all_groups=all_groups.merge(ref[KEY+["transition"]].rename(columns={"transition":"reference_transition"}),on=KEY,validate="many_to_one")
    turns=["-+","+-"]
    all_groups["flip_vs_reference"]=np.select([all_groups.transition.isin(turns)&(all_groups.transition==all_groups.reference_transition),
        all_groups.transition.isin(turns)&all_groups.reference_transition.isin(turns),all_groups.transition.isin(turns),all_groups.reference_transition.isin(turns)],["retained","opposite","new","lost"],default="neither")
    specsums=[]
    for w in W:
        for q in Q:
            for t in T:
                g=all_groups[(all_groups.q==q)&(all_groups.tie==t)&((all_groups.lookback==w)|all_groups.lookback.isna())]
                assert len(g)==60
                for trig,v in g.groupby("trigger"):
                    z=v.transition
                    specsums.append(dict(rolling_lookback=w,q=q,tie=t,trigger=trig,groups=len(v),above_to_below=(z=="+-").sum(),
                        below_to_above=(z=="-+").sum(),to_neutral=z.isin(["+0","-0"]).sum(),from_neutral=z.isin(["0+","0-"]).sum(),
                        both_neutral=(z=="00").sum(),same_side=z.isin(["++","--"]).sum(),undefined=(z=="UU").sum(),
                        reference_flips_retained=(v.flip_vs_reference=="retained").sum(),reference_flips_opposite=(v.flip_vs_reference=="opposite").sum(),new_flips=(v.flip_vs_reference=="new").sum(),lost_flips=(v.flip_vs_reference=="lost").sum()))
    cells=all_groups.sort_values(["q","tie","lookback"]+KEY,na_position="first")
    for name,tab in [("groups",cells),("spec_counts",pd.DataFrame(specsums)),("burkina_focus",cells.query("country=='BFA' and R==4 and ssp=='ssp585' and period=='2041-2070' and trigger=='percentile'"))]:
        tab.to_csv(out/(name+".csv"),index=False,float_format="%.10g",lineterminator="\n")
    check={"mm15_member_method_rows_verified":1800,"matched_reference_groups":len(ref),"distinct_group_specs":len(cells),
        "factorial_specifications":len(specsums)//3,"reference_median_strict_reversals":int(ref.transition.isin(turns).sum())}
    (out/"checks.json").write_text(json.dumps(check,indent=2)+"\n")
    print(check)
if __name__=="__main__":main()
