"""Compare my round-4 outputs with blind Codex (PAP A3.7)."""
import pandas as pd, numpy as np
from pathlib import Path
R = Path(__file__).resolve().parents[2]; M = R/"data"; C = R/"analysis/codex_r4/work/out"; out = []
def cmp(name, a, b, keys, tol):
    for k in keys:
        if a[k].dtype != b[k].dtype: a[k] = a[k].astype(str); b[k] = b[k].astype(str)
    m = a.merge(b, on=keys, how="outer", suffixes=("_me", "_cx"), indicator=True)
    res = dict(table=name, rows_me=len(a), rows_cx=len(b), unmatched=int((m._merge != "both").sum())); m = m[m._merge == "both"]
    for c, (kind, t) in tol.items():
        if c+"_me" not in m or c+"_cx" not in m: res[f"{c}_missing"] = True; continue
        x, y = m[c+"_me"].astype(float), m[c+"_cx"].astype(float); bn = x.isna() & y.isna()
        bad = ~bn & ~(((x-y).abs() <= t) if kind == "abs" else (((x-y).abs() <= t*np.maximum(x.abs(), 1e-12)) | (x == y)))
        res[f"{c}_nbad"] = int(bad.sum()); res[f"{c}_max"] = float((x-y).abs()[~bn].max()) if (~bn).any() else 0
        if bad.any(): res[f"{c}_ex"] = m.loc[bad, keys+[c+"_me", c+"_cx"]].head(4).to_dict("records")
    out.append(res)
F = dict(f=("abs", .005), p0=("abs", .005), EPR=("rel", .02))
a = pd.read_csv(M/"r4_results_expanding.csv"); b = pd.read_csv(C/"rep4_results_expanding.csv")
cmp("results", a, b, ["record", "country", "R"], F | dict(n_EPR_gt1=("abs", 0), wilcoxon_p=("abs", .01), wilcoxon_p_holm=("abs", .01)))
a = pd.read_csv(M/"r4_cmip6_model_level_expanding.csv"); b = pd.read_csv(C/"rep4_cmip6_model_level_expanding.csv")
cmp("model_level", a, b, ["model", "ssp", "period", "country", "R"], F | dict(kf=("abs", 0)))
a = pd.read_csv(M/"r4_le_member_level_expanding.csv"); b = pd.read_csv(C/"rep4_le_member_level_expanding.csv")
cmp("le_member", a, b, ["model", "member", "ssp", "period", "country", "R"], F | dict(kf=("abs", 0)))
a = pd.read_csv(M/"r4_le_decomposition_expanding.csv"); b = pd.read_csv(C/"rep4_le_decomposition_expanding.csv")
cmp("le_decomp", a, b, ["country", "R", "ssp"], {c: ("abs", .005) for c in ["sigma_MM", "mm_mean_dF", "CanESM5_mean_dF", "CanESM5_sigma_int", "CanESM5_frac_EPR_gt1", "MIROC-ES2L_mean_dF", "MIROC-ES2L_sigma_int", "MIROC-ES2L_frac_EPR_gt1", "sigma_int_pooled"]} | dict(internal_share_raw=("rel", .02)))
a = pd.read_csv(M/"r4_enso_weighted_expanding.csv"); b = pd.read_csv(C/"rep4_enso_weighted_expanding.csv")
cmp("enso_weighted", a, b, ["country", "R", "ssp"], dict(unweighted_median_EPR=("rel", .02), weighted_median_EPR=("rel", .02), unweighted_mean_dF=("abs", .005), weighted_mean_dF=("abs", .005), weighted_frac_EPR_gt1=("abs", .005)))
pm = ["P_N_ge1", "P_N_ge2", "P_N_eq3", "EN", "P_N_ge2_indep", "co_TCD-BFA", "co_TCD-NER", "co_BFA-NER"]
a = pd.read_csv(M/"r4_pool_summary_expanding.csv"); b = pd.read_csv(C/"rep4_pool_summary_expanding.csv")
cmp("pool_summary", a, b, ["record", "stat"], {c: ("abs", .005) for c in pm} | dict(VarN=("rel", .02), VR=("rel", .02)))
a = pd.read_csv(M/"r4_pool_change_tests_expanding.csv"); b = pd.read_csv(C/"rep4_pool_change_tests_expanding.csv")
cmp("pool_tests", a, b, ["ssp", "metric"], dict(median_change=("abs", .005), n_up=("abs", 0), n_down=("abs", 0), wilcoxon_p=("abs", .01)))
a = pd.read_csv(M/"r4_arc_weight_sets.csv"); b = pd.read_csv(C/"rep4_arc_weight_sets.csv")
cmp("weight_sets", a, b, ["weight_set"], {c: ("abs", .001) for c in ["TCD", "BFA", "NER"]})
a = pd.read_csv(M/"r4_pool_weighted.csv"); b = pd.read_csv(C/"rep4_pool_weighted.csv")
cmp("pool_weighted", a, b, ["weight_set", "record", "trigger", "stat"], dict(EP=("abs", .005), SDP=("abs", .005), VR_w=("rel", .02), P_P_ge05=("abs", .005)))
a = pd.read_csv(M/"r4_elnino_cotrigger.csv"); b = pd.read_csv(C/"rep4_elnino_cotrigger.csv")
for d in (a, b):
    for k in ["model", "member"]: d[k] = d[k].fillna("").astype(str)
cmp("elnino", a, b, ["source", "trigger", "model", "member"], dict(n_en=("abs", 0), P2_EN=("abs", .005), P2_not=("abs", .005), D=("abs", .005)))
a = pd.read_csv(M/"r4_elnino_cotrigger_summary.csv"); b = pd.read_csv(C/"rep4_elnino_cotrigger_summary.csv")
cmp("elnino_summary", a, b, ["group", "trigger"], dict(median_D=("abs", .005), n_D_pos=("abs", 0), n_D_ge_obs=("abs", 0), pooled_P2_EN=("abs", .005), pooled_P2_not=("abs", .005)))
pd.DataFrame(out).to_json(R/"analysis/codex_r4/compare_r4.json", orient="records", indent=1)
for r in out:
    bad = {k: v for k, v in r.items() if k.endswith("_nbad") and v}
    print(r["table"], r["rows_me"], r["rows_cx"], "unmatched", r["unmatched"], "BAD" if bad else "ok", bad, {k: v for k, v in r.items() if k.endswith(("_missing",))})
    for k, v in r.items():
        if k.endswith("_ex"): print("   ", k, v)
