# Rolling triggers: is the concentration of sign reversals robust?

**Preliminary; payout layer stylised.** All 24 pre-registered window/quantile/tie combinations produced at least one strict reversal in a *rolling* group median when its inputs changed from native precipitation to retrospective QDM. None produced a reversal in a fixed or expanding group median. But the particular rolling cells that reversed, sometimes even the direction, were sensitive to the threshold definition. This is a comparison of trigger rules, not actual ARC prices, operational forecasts or the probability of a reversal.

### What survived?

Numbers are strict reversals among 20 rolling country/R × scenario × period groups. Each entry was identical for strict vs inclusive treatment of exact rainfall ties; the two conventions are not independent replications.

|Prior summers|Weibull (type 6)|Linear (type 7)|Empirical inverse CDF (type 1)|
|---:|---:|---:|---:|
|15|2|5|6|
|20|3|3|1|
|25|3|2|1|
|30|5|4|5|

- **Burkina Faso R4, SSP5-8.5, 2041–2070:** the 30-year Weibull ratio moved from **1.8133 to 0.8500**; 10/15 native versus 7/15 QDM member ratios exceeded one. This reproduced under both tie rules and **only** for this window/estimator combination. At 30 years, type 7 gave **1.6190→1.1333**, and type 1 **1.7000→1.1333**. With 20-year Weibull the comparison even rose slightly (**1.4167→1.4571**). This does not test prospective bias correction.
- **Identity and direction:** of the original five above-to-below reversals, Burkina R4 and R10 (SSP2-4.5, 2015–2040) retained that direction in 18 and 4 of the 24 specifications; Chad R4 in the same scenario/period retained it in 8. For SSP5-8.5, 2041–2070, Burkina R4 retained it in 2 and Chad R5 in 10. For Chad R5 a 15-year type-1 threshold instead reversed **below to above** (0.9067→1.1333; both tie rules). Nine other rolling groups flipped under at least one specification; do not infer this is the same set of five every time.
- All fixed/expanding medians stayed below one both before and after QDM; none of the 720 distinct group-specification records had an exactly neutral median or no paired observations. Individual institutions can move across one even in groups where the median does not: at the reference setting, 7 fixed and 7 expanding member/cell comparisons crossed one, versus 60 rolling. Across the 480 distinct rolling group-specifications, 96 model comparisons lacked at least one defined ratio (13–15 valid pairs per group). These are repeated specifications, not 96 distinct institutions.
- Inclusive vs strict changed **no rolling median** in this grid. That does not make ties irrelevant everywhere: out of 60 distinct paired estimator × group comparisons each for fixed/expanding, one or both median values changed in 28 fixed and all 60 expanding comparisons, but neither crossed one. In-sample historical calibration includes observations at order-statistic thresholds; the rolling evaluation year is outside its threshold window.
- With five-year steps, the short 15-year window can put an R10 cutoff near the minimum; sensitivity, not a better contract, is the interpretation. This grid does not establish robustness outside the observed countries/models, to rounding rainfall before applying rules, or to a prospective mapping. Common years remove changes of observation period as an explanation, not uncertainty in calibration or model dependence.

### Evidence, methods, replay

The [dated specification](PRE_ANALYSIS.md) was committed at `52be83e` before new runs (base main `eb8ec29`). It holds PR #4's native and retrospective, within-projection-window QDM series fixed; only the threshold/trigger and its internally consistent pricing denominator change. Each pair of method medians uses the **same** models for which both ratios are finite. The summary divides the future trigger frequency by historical pricing frequency *within each model*, then takes medians; it is not the quotient of two cross-model medians. No rounding before threshold comparisons. Original R5 floating-point behavior and explicit rank methods in PR #4 are not replaced with a different archive convention.

- [All groups](results/groups.csv): 480 rolling rows (20×24) plus 120 fixed and 120 expanding (20×3×2 each). Group transition is the native sign followed by the QDM sign relative to one. `above_to_below`, `below_to_above` and neutral columns in this file count **models**, not group medians. `flip_vs_reference` indicates retained in same direction, opposite direction, new, lost or neither relative to PR #4. Fixed/expanding do not have a rolling lookback.
- [Specification counts](results/spec_counts.csv): counts here concern **group medians**. For convenience each 60-group comparison repeats the same fixed/expanding controls at each lookback; do not sum those repeated controls as independent trials. [Burkina focus](results/burkina_focus.csv) gives all 24 comparisons, including denominators of the *paired model counts*, not country aggregates.
- [Run checks](results/checks.json): before alternatives, gate on 1,800 original MM15 member-method records (900 native, 900 QDM; counts exact, p0/EPR within published rounding); 60 matched group medians, matching valid counts and directional member changes. [Input hashes](../bias_ensemble/results/input_hashes.csv), [store versions/institutions](../bias_ensemble/results/source_versions.csv), and [original transformations, dates and provenance](../bias_ensemble/README.md). Only MM15 precipitation paths are analyzed; the reused verifier checks the broader pinned manifest. No PHYDA file or remote lookup required.
- Repo root, using the same Python environment documented in PR #4 (NumPy/pandas/SciPy/xarray/netCDF4/cftime/GeoPandas/pyogrio/Shapely):
  ```sh
  python -m unittest discover -s workstreams/rolling_grid -p 'test_*.py' -v
  python workstreams/rolling_grid/grid.py
  (cd workstreams/rolling_grid && sha256sum -c SHA256SUMS)
  ```
  Six tests cover known finite-sample threshold values, exact-vs-display ties, all lookback boundaries, zero denominators/constant series, separation of evaluation windows, and neutral median handling. Full results are descriptive; no new significance or independence claims.
