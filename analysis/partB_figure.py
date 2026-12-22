"""Figure for Part B: return periods at trigger level, instrumental vs PHYDA raw / variance-corrected. PRELIMINARY."""
from pathlib import Path
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[1]
d = pd.read_csv(ROOT / "data" / "partB_return_periods.csv")
d = d[(d.variable == "pdsi") & (d.correction == "block") & (d.window == "1001-2000")]
b = pd.read_csv(ROOT / "data" / "partB_pctfield_bounds.csv")
fig, axes = plt.subplots(1, 4, figsize=(14, 4.2), sharey=True)
for ax, c in zip(axes, ["TCD", "BFA", "NER", "MLI"]):
    s = d[d.country == c].set_index("R"); bb = b[b.country == c]
    x = np.arange(len(s))
    ax.errorbar(x - 0.2, s.index, yerr=[s.index - s.inst_RP_90lo, s.inst_RP_90hi.clip(upper=200) - s.index], fmt="s", color="k", label="CHIRPS 1981–2025 (by construction; 90% binomial)")
    ax.vlines(x, s.RP_raw_05, s.RP_raw_95, color="tab:gray"); ax.plot(x, s.RP_raw, "o", color="tab:gray", label="PHYDA raw: ensemble-mean point; line = 5–95% pseudo-ensemble")
    ax.vlines(x + 0.2, s.RP_cor_05, s.RP_cor_95, color="tab:red"); ax.plot(x + 0.2, s.RP_cor, "o", color="tab:red", label="PHYDA variance-corrected (same)")
    for i, R in enumerate(s.index):
        r = bb[bb.R == R].set_index("series").RP_cor
        ax.plot([i + 0.3, i + 0.3], [r["p05"], r["p95"]], color="tab:red", lw=4, alpha=0.35)
        if s.loc[R, "design"]:
            ax.axvspan(i - 0.45, i + 0.45, color="gold", alpha=0.15)
    ax.set_xticks(x); ax.set_xticklabels([f"1-in-{R}" for R in s.index]); ax.set_yscale("log")
    ax.set_title(f"{c} (r overlap = {s.r_overlap_pdsi.iloc[0]:.2f})"); ax.grid(alpha=0.3)
axes[0].set_ylabel("Return period of the instrumental-threshold drought (years)")
axes[0].legend(fontsize=7, loc="upper left")
fig.suptitle("PRELIMINARY — JAS drought at trigger target areas: CHIRPS vs PHYDA JJA PDSI, 1001–2000 (shaded = stated design RP; thick bar = 5th/95th percentile-field bound)", fontsize=9)
fig.tight_layout(); fig.savefig(ROOT / "figs" / "partB_return_periods.png", dpi=150)
print("saved")
