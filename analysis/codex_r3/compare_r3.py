"""Compare my round-3 outputs with the blind Codex outputs (PAP A2.6 criteria)."""
import pandas as pd, numpy as np
from pathlib import Path
R = Path(__file__).resolve().parents[2]; M = R/"data"; C = R/"analysis/codex_r3/work/out"
out = []
def cmp(name, a, b, keys, cols, tol):
    m = a.merge(b, on=keys, how="outer", suffixes=("_me", "_cx"), indicator=True)
    res = dict(table=name, rows_me=len(a), rows_cx=len(b), unmatched=int((m._merge != "both").sum()))
    m = m[m._merge == "both"]
    for c in cols:
        x, y = m[c+"_me"].astype(float), m[c+"_cx"].astype(float)
        both_nan = x.isna() & y.isna()
        if tol[c][0] == "abs": bad = ~both_nan & ~((x-y).abs() <= tol[c][1])
        else: bad = ~both_nan & ~(((x-y).abs() <= tol[c][1]*np.maximum(x.abs(), 1e-12)) | ((x == y)))
        res[f"{c}_nbad"] = int(bad.sum()); res[f"{c}_maxdiff"] = float((x-y).abs()[~both_nan].max()) if (~both_nan).any() else 0
        if bad.any(): res[f"{c}_examples"] = m.loc[bad, keys+[c+"_me", c+"_cx"]].head(4).to_dict("records")
    out.append(res)
A = pd.read_csv(M/"r3_per_model_spread.csv"); B = pd.read_csv(C/"rep3_per_model_spread.csv")
cmp("per_model_spread", A, B, ["model", "ssp", "period", "trigger", "country", "R"], ["k0", "kf", "p0", "f", "EPR", "mean_bias_pct", "mean_change_pct"],
    {"k0": ("abs", 0), "kf": ("abs", 0), "p0": ("abs", .005), "f": ("abs", .005), "EPR": ("rel", .02), "mean_bias_pct": ("abs", 1.0), "mean_change_pct": ("abs", 1.0)})
A = pd.read_csv(M/"r3_le_member_level.csv"); B = pd.read_csv(C/"rep3_le_member_level.csv")
cmp("le_member_level", A, B, ["model", "member", "ssp", "period", "trigger", "country", "R"], ["k0", "kf", "p0", "f", "EPR"],
    {"k0": ("abs", 0), "kf": ("abs", 0), "p0": ("abs", .005), "f": ("abs", .005), "EPR": ("rel", .02)})
A = pd.read_csv(M/"r3_le_decomposition.csv"); B = pd.read_csv(C/"rep3_le_decomposition.csv")
cols = [c for c in ["sigma_MM", "mm_mean_dF", "CanESM5_mean_dF", "CanESM5_sigma_int", "CanESM5_frac_EPR_gt1", "MIROC-ES2L_mean_dF", "MIROC-ES2L_sigma_int", "MIROC-ES2L_frac_EPR_gt1", "sigma_int_pooled", "internal_share_raw", "MIROC_r2_rank_pct"] if c in B.columns]
cmp("le_decomposition", A, B, ["country", "R", "trigger", "ssp"], cols, {c: ("abs", .005) if c != "internal_share_raw" else ("rel", .02) for c in cols} | {"MIROC_r2_rank_pct": ("abs", 5.0)})
A = pd.read_csv(M/"r3_enso_weights.csv"); B = pd.read_csv(C/"rep3_enso_weights.csv")
cmp("enso_weights", A, B, ["country", "model"], ["r_model", "r_obs_1981_2014", "weight", "n_eff"], {"r_model": ("abs", .001), "r_obs_1981_2014": ("abs", .001), "weight": ("abs", .001), "n_eff": ("abs", .01)})
A = pd.read_csv(M/"r3_enso_weighted.csv"); B = pd.read_csv(C/"rep3_enso_weighted.csv")
cmp("enso_weighted", A, B, ["country", "R", "trigger", "ssp"], ["unweighted_median_EPR", "weighted_median_EPR", "unweighted_mean_dF", "weighted_mean_dF", "weighted_frac_EPR_gt1"],
    {"unweighted_median_EPR": ("rel", .02), "weighted_median_EPR": ("rel", .02), "unweighted_mean_dF": ("abs", .005), "weighted_mean_dF": ("abs", .005), "weighted_frac_EPR_gt1": ("abs", .005)})
A = pd.read_csv(M/"r3_pool_summary.csv"); B = pd.read_csv(C/"rep3_pool_summary.csv")
A = A[~A.record.str.startswith("LE_")]; A = A[~A.stat.isin(["boot05", "boot95"])]; B = B[~B.stat.isin(["boot05", "boot95"])]
pm = ["P_N_ge1", "P_N_ge2", "P_N_eq3", "co_TCD-BFA", "co_TCD-NER", "co_BFA-NER", "P_N_ge2_indep"]
cmp("pool_summary", A, B, ["record", "trigger", "subset", "stat"], pm + ["EN", "VarN", "VR"], {c: ("abs", .005) for c in pm} | {"EN": ("abs", .005), "VarN": ("rel", .02), "VR": ("rel", .02)})
A = pd.read_csv(M/"r3_pool_cmip6_model_level.csv"); B = pd.read_csv(C/"rep3_pool_cmip6_model_level.csv")
cmp("pool_model_level", A, B, ["model", "trigger", "scenario", "period"], pm + ["VR"], {c: ("abs", .005) for c in pm} | {"VR": ("rel", .02)})
A = pd.read_csv(M/"r3_pool_cmip6_change_tests.csv"); B = pd.read_csv(C/"rep3_pool_cmip6_change_tests.csv")
cmp("pool_change_tests", A, B, ["trigger", "ssp", "metric"], ["median_change", "n_up", "n_down", "wilcoxon_p"], {"median_change": ("abs", .005), "n_up": ("abs", 0), "n_down": ("abs", 0), "wilcoxon_p": ("abs", .01)})
O = pd.DataFrame(out); O.to_json(R/"analysis/codex_r3/compare_r3.json", orient="records", indent=1)
for r in out:
    print({k: v for k, v in r.items() if not k.endswith("_examples")})
    for k, v in r.items():
        if k.endswith("_examples"): print("  ", k, v)
