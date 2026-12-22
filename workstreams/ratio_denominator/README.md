# What drives a stylised event-to-pricing-frequency ratio?
**Preliminary.** In five of the six primary rolling-trigger comparisons the median model appears above one using its historical rolling frequency, but below one if the same future events are divided by their nominal frequency instead. The sixth, Chad under SSP5‑8.5, was already below one. The twelve primary fixed/expanding medians remain below one. Changing the denominator is a diagnostic, **not** an alternate bias correction, an implemented contract, or evidence that ARC mispriced any policy.

**Burkina Faso R4, SSP5‑8.5, 2041–2070.** Holding all fifteen models’ events fixed and replacing their denominators by 25% takes the rolling median from **1.813 to 0.667**, a difference of 1.147 points. The median model frequency is 16.67%; the historical pricing-frequency median is 17.65%. Dividing these marginal medians yields 0.944, not 1.813. A median ratio answers a paired model-by-model question; sorting frequencies and denominators separately discards the pairing. The 0.667 here is not the retrospective QDM answer of approximately 0.85: QDM also changes the events.

### Design
Read the [dated before-computation amendment](AMENDMENT.md). The input is native MM15 only: 15 distinct models with one member each, not 900 independent models. Each event pays one stylised unit. The future numerator is kf/nf; no insurance coverage or expected monetary loss can be inferred. For fixed and rolling thresholds, the effective pricing frequency p0 is the archived strict-trigger count divided by 34 historic seasons (1981–2014). The fixed threshold comes from those historic seasons; the rolling threshold uses the previous 30 seasons for each observation. For expanding, p0 is the arithmetic mean across renewal years of the fraction of its past window (from 1983) below that year’s threshold, **not** a realized historical payout rate with a pooled k0/n0. The benchmark q=1/R is a nominal quantile, not an estimated premium. Fixed and rolling frequencies are reconstructed exactly from counts; expanding p0 uses the precision in the hash-pinned source. All native EPRs agree with the stored values to input rounding tolerance.

### All primary groups (2041–2070)
Each row uses 15/15 matched models. Frequencies are marginal medians in percent. **Native** is median(f/p0), **nominal** is median(f/q). The shift is native minus nominal, so positive values mean using the observed denominator raised the native median. These quantities are dimensionless, not percentage-point changes in event frequencies.

| Country / R | SSP | Rule | Future f % | Pricing p0 % | Nominal q % | Native | Ratio of marginal medians | Nominal | Shift |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| BFA / 4 | ssp245 | fixed | 6.67 | 23.53 | 25.00 | 0.283 | 0.283 | 0.267 | 0.017 |
| BFA / 4 | ssp245 | rolling | 23.33 | 17.65 | 25.00 | 1.322 | 1.322 | 0.933 | 0.389 |
| BFA / 4 | ssp245 | expanding | 13.33 | 24.45 | 25.00 | 0.545 | 0.545 | 0.533 | 0.012 |
| BFA / 4 | ssp585 | fixed | 3.33 | 23.53 | 25.00 | 0.142 | 0.142 | 0.133 | 0.008 |
| BFA / 4 | ssp585 | rolling | 16.67 | 17.65 | 25.00 | 1.813 | 0.944 | 0.667 | 1.147 |
| BFA / 4 | ssp585 | expanding | 13.33 | 24.45 | 25.00 | 0.545 | 0.545 | 0.533 | 0.012 |
| NER / 3 | ssp245 | fixed | 3.33 | 32.35 | 33.33 | 0.103 | 0.103 | 0.100 | 0.003 |
| NER / 3 | ssp245 | rolling | 30.00 | 17.65 | 33.33 | 1.700 | 1.700 | 0.900 | 0.800 |
| NER / 3 | ssp245 | expanding | 16.67 | 32.86 | 33.33 | 0.507 | 0.507 | 0.500 | 0.007 |
| NER / 3 | ssp585 | fixed | 3.33 | 32.35 | 33.33 | 0.103 | 0.103 | 0.100 | 0.003 |
| NER / 3 | ssp585 | rolling | 23.33 | 17.65 | 33.33 | 1.259 | 1.322 | 0.700 | 0.559 |
| NER / 3 | ssp585 | expanding | 13.33 | 32.86 | 33.33 | 0.406 | 0.406 | 0.400 | 0.006 |
| TCD / 4 | ssp245 | fixed | 0.00 | 23.53 | 25.00 | 0.000 | 0.000 | 0.000 | 0.000 |
| TCD / 4 | ssp245 | rolling | 20.00 | 14.71 | 25.00 | 1.417 | 1.360 | 0.800 | 0.617 |
| TCD / 4 | ssp245 | expanding | 6.67 | 24.45 | 25.00 | 0.273 | 0.273 | 0.267 | 0.006 |
| TCD / 4 | ssp585 | fixed | 0.00 | 23.53 | 25.00 | 0.000 | 0.000 | 0.000 | 0.000 |
| TCD / 4 | ssp585 | rolling | 13.33 | 14.71 | 25.00 | 0.944 | 0.907 | 0.533 | 0.411 |
| TCD / 4 | ssp585 | expanding | 6.67 | 24.45 | 25.00 | 0.273 | 0.273 | 0.267 | 0.006 |

### How much comes from the denominator?
For a member, the exact arithmetic convention is **native ratio − 1 = (f/q − 1) + (f/p0 − f/q)**. The first term describes event frequency relative to nominal; the second is the extra ratio-point change when moving from nominal to the actual denominator at that future frequency. It assigns the interaction in that order, not causally. The corresponding multiplicative identity is f/p0=(f/q)×(q/p0). For the Burkina Faso case above, on the **mean** scale the future term is −0.022 and the denominator term +0.760, giving a native mean excess of approximately +0.738. The ensemble means of these terms add; the medians of terms need not. The shift column instead compares the same quantile of the two paired distributions.

Across 60 groups, switching native → nominal flips 12 median directions strictly (all above → below, all rolling); two more rolling medians reach one, none leave it. At member-group level, 99 move above → below and four below → above, 19 reach one, none leave one. Repeated models and periods mean these are descriptive counts, not independent trials. Of 900 inputs, 892 have defined native ratios. The eight undefined are all Burkina Faso R10 rolling, including three zero/zero observations; dropping those eight changes neither the primary cohort nor any other cell. Nominal ratios exist even for those eight, but they are excluded from **both** compared group medians. 190 of the 900 future event counts are zero, including 49 of the 270 primary rows.

### Reproduce, inspect, reuse
- [groups.csv](groups.csv): all five country/R cells, both scenarios and both periods (18 primary groups flagged). Includes cohort sizes, marginal medians, both ratio summaries and median shift, mean contributions, member counts above/at/below one, direction switches and ties.
- [members.csv](members.csv): one row per model-member/cell. Includes event counts, actual and benchmark denominator, native and standardized ratios, and ordered additive terms. Blank counts in expanding rows mean “not applicable”; blank native/denominator terms indicate p0=0, not zero. Positive historical frequency permits a genuine native zero when no future event occurs.
- Input: [member_results.csv.gz](../bias_ensemble/results/member_results.csv.gz) from PR #4, verified above the round 2/4 model counts in the [upstream script](../bias_ensemble/run.py). SHA-256: `733006621642649dd03d3ad08546e16e16d61f2d7d419241c09d7998efe8b166`. Scope, hash, archived ratio/count/frequency identities, key uniqueness, exactly 15 common models per cell and expected cell coverage checked in [account.py](account.py). No new climate model data, distribution fitting, simulations or external dependencies.

From this directory run `python3 -m unittest -v test_account` and `python3 account.py --check` (byte-compare both CSVs); to rebuild run `python3 account.py`. All findings are provisional and limited to the archived stylised unit-payout index.
