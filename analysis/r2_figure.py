"""Figure: expected-payout ratio (EPR) by record, primary cells. PRELIMINARY. STYLISED payout layer, not ARC WRSI/NDVI."""
from pathlib import Path
import pandas as pd, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
ROOT = Path(__file__).resolve().parents[1]
R = pd.read_csv(ROOT / "data/r2_results.csv"); M = pd.read_csv(ROOT / "data/r2_cmip6_model_level.csv")
recs = ["P_PHYDA_1001-2000", "C_CMIP6_ssp245_2041-2070", "C_CMIP6_ssp585_2041-2070"]
fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
for ax, trig in zip(axes, ["absolute", "percentile"]):
    for i, (c, Rr) in enumerate([("TCD", 4), ("BFA", 4), ("NER", 3)]):
        for j, rec in enumerate(recs):
            x = i + (j - 1) * 0.25; row = R[(R.record == rec) & (R.trigger == trig) & (R.country == c) & (R.R == Rr)].iloc[0]
            if rec.startswith("C_"):
                ssp, per = rec.split("_")[2], rec.split("_")[3]
                v = M[(M.ssp == ssp) & (M.period == per) & (M.trigger == trig) & (M.country == c) & (M.R == Rr)].EPR.values
                ax.scatter(np.full(len(v), x) + np.random.default_rng(1).uniform(-.04, .04, len(v)), v, s=8, alpha=.4, color=["k", "tab:orange", "tab:red"][j])
            else:
                lo, hi = row.f_lo / row.p0, row.f_hi / row.p0; ax.plot([x, x], [lo, hi], color="k")
            ax.scatter([x], [row.EPR], marker="D", s=40, color=["k", "tab:orange", "tab:red"][j], label=rec if i == 0 else None, zorder=3)
    ax.axhline(1, ls="--", color="grey"); ax.set_xticks(range(3)); ax.set_xticklabels(["TCD R=4", "BFA R=4", "NER R=3"])
    ax.set_title(f"{trig} trigger"); ax.set_ylim(-0.1, 4.5)
axes[0].set_ylabel("EPR = f / p0 (>1 underpriced)"); axes[0].legend(fontsize=7, loc="upper left")
fig.suptitle("PRELIMINARY - STYLISED fixed-payout contract (NOT ARC WRSI/NDVI); diamonds = point (PHYDA median / CMIP6 multi-model median), dots = models", fontsize=8)
fig.tight_layout(); fig.savefig(ROOT / "figs/r2_epr_primary.png", dpi=150); print("ok")
