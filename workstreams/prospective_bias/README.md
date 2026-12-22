# Can bias adjustment change the signal without looking ahead?

**Preliminary; stylised unit-payout drought triggers.** The Burkina Faso R4 rolling-trigger median under SSP5-8.5 (2041–2070) falls from **1.813 native to 1.133** with a past-only adjustment, **not to 0.850** as in the retrospective calculation. Eight of 15 models exceed one with the new adjustment, versus 10 native and seven retrospective. The prespecified expanding rank reference gives the same median, 1.133 (eight above one). This finding concerns the timing of information used by a transformation, not whether real policies were mispriced.

**There is no general correction direction.** For the same scenario in Niger, the rolling-trigger median crosses one the other way relative to the retrospective result: 1.259 native, 1.133 retrospective, 0.680 prior-30 and 0.824 prior-expanding. All six fixed and six expanding-trigger medians remain below one under all four mappings. Of six rolling-trigger cells, five native, four retrospective and four prospective medians exceed one, but the retrospective and prospective sets are not identical.

## Every primary cell

Ratios are medians across the **same 15 model members** for each row, 2041–2070, with no missing denominators. “Prior 30” and “prior expanding” describe the empirical reference for **bias adjustment**, not the trigger rule in the third column. Fixed is called `absolute` and rolling `percentile` in the files. The last column is the sensitivity variant, not a selection made after seeing results.

|Country / R|SSP|Trigger|Native|Retrospective QDM|Prior 30 (primary)|Prior expanding|
|---|---|---|---:|---:|---:|---:|
|BFA / 4|2-4.5|fixed|0.283|0.283|0.283|0.142|
|BFA / 4|2-4.5|expanding|0.545|0.409|0.545|0.409|
|BFA / 4|2-4.5|rolling|1.322|1.007|1.007|1.133|
|BFA / 4|5-8.5|fixed|0.142|0.283|0.283|0.142|
|BFA / 4|5-8.5|expanding|0.545|0.409|0.409|0.545|
|BFA / 4|5-8.5|rolling|1.813|0.850|1.133|1.133|
|NER / 3|2-4.5|fixed|0.103|0.103|0.103|0.000|
|NER / 3|2-4.5|expanding|0.507|0.101|0.101|0.203|
|NER / 3|2-4.5|rolling|1.700|1.700|1.133|1.133|
|NER / 3|5-8.5|fixed|0.103|0.103|0.103|0.000|
|NER / 3|5-8.5|expanding|0.406|0.101|0.101|0.304|
|NER / 3|5-8.5|rolling|1.259|1.133|0.680|0.824|
|TCD / 4|2-4.5|fixed|0.000|0.142|0.000|0.000|
|TCD / 4|2-4.5|expanding|0.273|0.136|0.273|0.273|
|TCD / 4|2-4.5|rolling|1.417|1.417|1.133|1.133|
|TCD / 4|5-8.5|fixed|0.000|0.142|0.142|0.000|
|TCD / 4|5-8.5|expanding|0.273|0.136|0.136|0.136|
|TCD / 4|5-8.5|rolling|0.944|0.944|0.850|0.756|

## What changes, and what does not

Each corrected projection summer uses the season's model precipitation as the value being scored, but the rank lookup and transfer function use only earlier model seasons and a 1981–2014 historical observation baseline. The primary version starts its first rank window in 1985; the alternate begins in 1981 and keeps growing. The future collection is *not* sorted in advance. Both retain the original historical reconstruction available at the 2015 origin, including the warm-up for the historical rolling denominator. They do not simulate a forecaster having CHIRPS data in 1950 or historically archived real-time vintages. A CMIP6 scenario is not a forecast of a particular real summer.

For the focal cell, the retrospective and both prospective mappings share **the exact same pricing denominator within each model**; the move back above one therefore comes from changes in which projected summers cross the rolling threshold. The median member future frequency rises from 5/30 retrospective to 6/30 prior-30, while the median pricing frequency is 6/34 for both. **Do not divide these marginal medians to reconstruct a median ratio.** Likewise, the median ratios differ between prior-30 and retrospective even though their median *within-model* difference is zero; these are different summaries of the same 15 paired models. One additional or removed event changes a member’s frequency by 1/30. Headcounts and sensitivity to the index convention should accompany the headline; models are not 15 independent statistical replications.

## Files and reproduction

- [Dated pre-analysis protocol](PRE_ANALYSIS.md), registered in commit `0b8ffe251e4cd6380a89f50cc29e86ce716acec5` before any computation. No specification changes.
- [Member results](results/members.csv): 1,080 rows (15 models × 18 groups × four methods), with future count `kf`, exposure `nf`, future frequency `f`, historical count/exposure `k0/n0` when applicable, pricing frequency `p0`, `EPR=f/p0` and difference `delta=f−p0`. The expanding denominator is a mean of annual within-window rates, not a pooled count; its k0/n0 are intentionally blank.
- [Paired summaries](results/paired.csv): 72 rows, including median within-model differences and counts either side of one. The committed upstream [source version register](../bias_ensemble/results/source_versions.csv), [input digests](../bias_ensemble/results/input_hashes.csv) and [baseline methods](../bias_ensemble/methods.py) give the original inputs and definitions. No new raw data or network access required.
- From this directory: `python -m unittest -v test_prospective.py`, then `python run_prospective.py --out results`. Uses the prior climate stack (tested Python 3.12, numpy 2.5.5, pandas 3.1.2, scipy 1.17.0, xarray 2026.12.0, geopandas 1.2.1, pyogrio 0.13.0, shapely 2.2.0, netCDF4 1.7.6, cftime 1.6.7). Standard Python execution required (no `-O`).
- Checks: 54 upstream source hashes plus three baseline artifacts matched; 540 native/retrospective primary rows reproduced for numerator and denominator counts, frequencies and ratio. Per-input truncated-prefix/perturbed-future checks passed on all 180 prospective country/model/scenario/mapping series (including fixed, rolling and expanding metrics through 2050). Four unit tests cover hand-computed scores, ties and endpoints, future-information isolation at four cut dates, and invariance under positive scaling. This establishes information ordering, **not** better out-of-sample rainfall forecasts or superior fit to realised losses.
