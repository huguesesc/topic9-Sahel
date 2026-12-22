# Sahel drought-trigger facts sheet v2 | 22 December 2026

**Preliminary.** A fixed rainfall threshold, a rolling 30-year threshold and an expanding threshold can flag different summers in the same climate simulation. The candidate contribution is a reproducible comparison of those three rules and their calibration denominators, **not** a finding that African Risk Capacity (ARC) mispriced insurance. All three pay one **stylised** unit if an index fires. No such unit represents an observed loss, actual premium, indemnity or transfer. This version incorporates the seven follow-up investigations; [v1](facts_sheet_v1.md) is preserved as originally written. [Audit, discrepancies and merged PRs](REVIEW.md).

## What the simulations establish

For 2041–2070, all six fixed and all six expanding primary medians are below one on native rainfall, with retrospective bias adjustment, and with past-only adjustment. Native rolling medians exceed one in five of six cells. Which rolling medians exceed one depends on the information set and denominator; crossing one is not a significance test, still less a policy verdict.

Each row below uses 15 matched CMIP6 models, one member each. TCD = the five study regions in Chad, BFA = four regions in Burkina Faso, NER = Niger south of 17°N. R is the design return period in years. Within a model, the ratio is future event frequency *f* divided by calibration frequency *p₀*. Fixed and rolling *p₀* count strict events in 34 historical seasons (1981–2014); expanding *p₀* averages the historical within-window rates used at successive renewals, not a single pooled count. Future frequencies use 30 summers. The frequency columns are **separate native medians** in percent; all ratio columns are medians **after** division within models. The right-hand columns are distinct changes to the native calculation, not successive adjustments:

- **Nominal:** same native events, replace *p₀* by 1/R.
- **Retro:** use full-window ranks for quantile delta mapping (QDM); it uses future information.
- **Past-only:** restrict the adjustment rank reference to 30 years before each evaluation year. The evaluated summer supplies its own modeled rainfall, not a training observation. This is a projection sensitivity, not a real-time weather forecast or a reconstruction of historical data vintages.
- **Families:** same native model ratios; distribute equal total weight to each of 12 atmospheric families.

| Study area | SSP | Rule | Future f (%) | Pricing p₀ (%) | Native | Nominal | Retro | Past-only | Families |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| BFA R4 | 2-4.5 | expanding | 13.33 | 24.45 | 0.545 | 0.533 | 0.409 | 0.545 | 0.682 |
| BFA R4 | 2-4.5 | fixed | 6.67 | 23.53 | 0.283 | 0.267 | 0.283 | 0.283 | 0.496 |
| BFA R4 | 2-4.5 | rolling | 23.33 | 17.65 | 1.322 | 0.933 | 1.007 | 1.007 | 1.133 |
| BFA R4 | 5-8.5 | expanding | 13.33 | 24.45 | 0.545 | 0.533 | 0.409 | 0.409 | 0.545 |
| BFA R4 | 5-8.5 | fixed | 3.33 | 23.53 | 0.142 | 0.133 | 0.283 | 0.283 | 0.283 |
| BFA R4 | 5-8.5 | rolling | 16.67 | 17.65 | 1.813 | 0.667 | 0.850 | 1.133 | 1.813 |
| NER R3 | 2-4.5 | expanding | 16.67 | 32.86 | 0.507 | 0.500 | 0.101 | 0.101 | 0.609 |
| NER R3 | 2-4.5 | fixed | 3.33 | 32.35 | 0.103 | 0.100 | 0.103 | 0.103 | 0.361 |
| NER R3 | 2-4.5 | rolling | 30.00 | 17.65 | 1.700 | 0.900 | 1.700 | 1.133 | 1.700 |
| NER R3 | 5-8.5 | expanding | 13.33 | 32.86 | 0.406 | 0.400 | 0.101 | 0.101 | 0.507 |
| NER R3 | 5-8.5 | fixed | 3.33 | 32.35 | 0.103 | 0.100 | 0.103 | 0.103 | 0.103 |
| NER R3 | 5-8.5 | rolling | 23.33 | 17.65 | 1.259 | 0.700 | 1.133 | 0.680 | 1.102 |
| TCD R4 | 2-4.5 | expanding | 6.67 | 24.45 | 0.273 | 0.267 | 0.136 | 0.273 | 0.409 |
| TCD R4 | 2-4.5 | fixed | 0.00 | 23.53 | 0.000 | 0.000 | 0.142 | 0.000 | 0.000 |
| TCD R4 | 2-4.5 | rolling | 20.00 | 14.71 | 1.417 | 0.800 | 1.417 | 1.133 | 1.360 |
| TCD R4 | 5-8.5 | expanding | 6.67 | 24.45 | 0.273 | 0.267 | 0.136 | 0.136 | 0.273 |
| TCD R4 | 5-8.5 | fixed | 0.00 | 23.53 | 0.000 | 0.000 | 0.142 | 0.142 | 0.000 |
| TCD R4 | 5-8.5 | rolling | 13.33 | 14.71 | 0.944 | 0.533 | 0.944 | 0.850 | 0.907 |

Sources: [numerators and denominators, all 60 groups](workstreams/ratio_denominator/groups.csv), [paired adjustment results, including alternate expanding rank history and model counts](workstreams/prospective_bias/results/paired.csv), [family definitions, support and medians](workstreams/family_weighting/results/summaries.csv).

**Burkina Faso R4, SSP5-8.5 shows why the distinctions matter.** The rolling median falls from 1.813 to 0.850 with full-window QDM, but to **1.133**, not below one, using only past ranks (10, 7 and 8 of 15 models above one respectively). The past-expanding rank alternative is also 1.133. The prospective and retrospective adjustments have the same calibration denominator within each model in this cell; different future event flags account for that contrast. Changing only the *native denominator* to 25% yields **0.667**, not 0.850: with the events held fixed, the low historical denominator adds 1.147 ratio points to the ensemble median. Dividing 16.67% by 17.65% would give 0.944 and answer a different question. The same nominal-denominator test puts all six primary rolling medians below one. In contrast, Niger R3 SSP5-8.5 crosses **below** one under past-only adjustment (1.259 native, 1.133 retrospective, 0.680 prior-30, 0.824 prior-expanding). Neither correction direction is universal.

**Threshold and model choices.** Across 60 groups the five baseline retrospective median sign reversals all occurred under rolling rules. [All 24 prespecified alternatives](workstreams/rolling_grid/results/spec_counts.csv) had between one and six rolling reversals and none in the fixed/expanding groups. The Burkina reversal above occurred only with the 30-season type-6 quantile (both tie rules). Changing strict to inclusive ties did not change a rolling median in this grid, but it did change some fixed and expanding values without reversing their signs. Under the primary [family weights](workstreams/family_weighting/README.md), all 18 primary native directions survive; across 60 native groups, secondary Chad R5 rolling SSP5-8.5 in 2041–2070 changes 1.133 → 0.944. Niger's primary native SSP5-8.5 rolling median crosses under one in six of twelve family deletions. A nested median of family medians puts Burkina's retrospective ratio at 1.251 rather than 0.850. These are dependence sensitivities, not independent trials or confidence intervals.

## What the indices do and do not protect against

| Evidence | Result | Limit |
|---|---|---|
| [Within-season daily water balance](workstreams/country_water_balance/README.md) | In the matched Niger area-years, both seasonal rainfall and the cell-first 60 mm soil bucket flag 2011; only the bucket flags 2017. Averaging rainfall across the area before applying the bucket misses 2017. No flags in the retained Chad or Burkina evaluation seasons. | **Primary complete-panel requirement failed in all areas.** The preregistered fallback kept years with ≥95% of the area complete: 13 held-out seasons in Chad, 15 each in Burkina and Niger. This is a generic crop-water proxy; an omitted year is unknown. |
| [Subnational harvest outcomes](workstreams/subnational_outcomes/README.md) | Across eight harvest series, only 23/120 potential series-years have a complete yield and trailing baseline. Rainfed millet and sorghum flagged 2021 in the selected Burkina provinces; Chad millet flagged 2011/2015. The full-area rolling rule did not flag those years. | Land coverage is 66.17% (Burkina), 51.26% (Chad) and 56.92% (Niger), not shares of crop or insured value. Niger's only rainfall-trigger year (2017) lacks a complete crop comparator: 51/61 units reported for each crop. Performance conditional on a trigger is **not estimable**. |
| [WFP public humanitarian Cat Layer](workstreams/wfp_trigger/README.md) | Six published country/index schedules for Burkina, Mali and Niger pass 30 synthetic boundary checks. ERA5-Land SPEI6 is primary; CHIRPS SPI6 is conditional on primary data failure/error, not an extra independent payout. For a *separate stylised* duration comparison in 2011–2021, Niger's rolling R3 flags 2017 with JAS but not May–October. | The planned paired 2011–2024 duration comparison failed: three monthly rasters were unavailable. Exact insured crop masks/weights, certified indices, backup activation, settlement and payment dates were not verified. There is no identified 2017 WFP payout here, and these are **not sovereign contract terms**. |

The original [national harvest comparison](workstreams/basis_risk/README.md) found six national cereal-yield flags with no overlap with the sole rolling rainfall flag during 2011–2024. The subnational panel is not a complete validation of that result. Likewise, the longer record, [original replication comparisons](workstreams/independent_replication/COMPARISON.md) and [contract register](workstreams/arc_evidence/README.md) do not establish forced change, the cost of household basis risk, sovereign premium adequacy, or prospective skill. The complete data audit recovered 356/356 omitted file references by size and SHA-256, **not** 356 independent datasets. Eighteen native medians and their original Holm decisions reproduced; tied ranks, the secondary Chad R5 knot, ENSO operation order and secondary uncertainty estimates still require the qualifications in [REVIEW.md](REVIEW.md).

**Next defensible test:** preserve the original results, then preregister a comparison on exactly the same crop and rainfall footprint after establishing coverage of at least one triggered season. Without that coverage, publish index disagreement and missingness, not a validation of protection.
