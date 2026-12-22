"""A2.2 descriptive diagnostic: does mean bias or mean change drive the absolute-trigger EPR? PRELIMINARY."""
import pandas as pd, numpy as np
from pathlib import Path
R = Path(__file__).resolve().parents[1]
S = pd.read_csv(R/"data/r3_per_model_spread.csv"); S = S[(S.period == "2041-2070") & S.primary & (S.trigger == "absolute")]
rows = []
for (c, Rr, s), g in S.groupby(["country", "R", "ssp"]):
    rows.append(dict(country=c, R=Rr, ssp=s, n_models=len(g), median_bias_pct=g.mean_bias_pct.median(), min_bias_pct=g.mean_bias_pct.min(), max_bias_pct=g.mean_bias_pct.max(),
                     n_models_k0_ge30_if_chirps_thr=int((g.k0_if_chirps_thr >= 30).sum()), n_models_k0_le3_if_chirps_thr=int((g.k0_if_chirps_thr <= 3).sum()),
                     median_change_pct=g.mean_change_pct.median(), n_wetter=int((g.mean_change_pct > 0).sum()),
                     r_bias_EPR=np.corrcoef(g.mean_bias_pct, g.EPR)[0, 1], r_change_EPR=np.corrcoef(g.mean_change_pct, g.EPR)[0, 1],
                     spearman_change_EPR=g[["mean_change_pct", "EPR"]].corr("spearman").iloc[0, 1]))
pd.DataFrame(rows).to_csv(R/"data/r3_delta_diag.csv", index=False, float_format="%.3f"); print(pd.DataFrame(rows).round(2).to_string())
