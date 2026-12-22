# Does counting climate-model families instead of institutions change the result?

**Preliminary.** It changes several median event-to-pricing-frequency ratios but **none of the 18 primary native directions** for 2041–2070. Fixed and expanding remain below one in all six country-by-scenario combinations; rolling remains above one in five, below one in Chad SSP5-8.5. This is a sensitivity analysis of **stylised** trigger-indexed unit payouts, not an estimate of a probability of mispricing or an evaluation of ARC's actual contracts.

## Primary medians

Each cell is **equal model → equal atmosphere family**, holding the underlying ratios fixed. A ratio above one means projected trigger frequency exceeds the *study’s* pricing frequency; a ratio of zero means no modeled trigger in the evaluation window, not no drought or damage.

| Country/rule calibration | Scenario | Fixed | Rolling | Expanding |
|---|---|---:|---:|---:|
| Burkina Faso R4 | SSP2-4.5 | 0.283 → 0.496 | 1.322 → 1.133 | 0.545 → 0.682 |
| Burkina Faso R4 | SSP5-8.5 | 0.142 → 0.283 | 1.813 → 1.813 | 0.545 → 0.545 |
| Niger R3 | SSP2-4.5 | 0.103 → 0.361 | 1.700 → 1.700 | 0.507 → 0.609 |
| Niger R3 | SSP5-8.5 | 0.103 → 0.103 | 1.259 → 1.102 | 0.406 → 0.507 |
| Chad R4 | SSP2-4.5 | 0 → 0 | 1.417 → 1.360 | 0.273 → 0.409 |
| Chad R4 | SSP5-8.5 | 0 → 0 | 0.944 → 0.907 | 0.273 → 0.273 |

**Two qualifications matter.** Niger's native SSP5-8.5 rolling result changes sides in 6 of 12 one-family deletions (range 0.926–1.259); no other primary native result does. Burkina Faso's SSP5-8.5 rolling comparison, native 1.813 vs retrospective QDM 0.850, survives the main weights; it is **not** invariant to aggregation. The native/retrospective pair becomes 1.615/0.803 with the narrower family definition and 1.733/1.251 with the median of family medians. Removing one family at a time also gives a QDM range of 0.756–1.700, on each side of one in six deletions. This is full-window QDM, not prospective QDM; see the separate prospective workstream for a past-only transform. None of the family variants estimates sample probabilities, confidence bounds or structural dependence.

Across **all 60** native groups there is exactly one directional change under the primary weights: secondary Chad R5, SSP5-8.5, 2041–70 rolling goes 1.133 → 0.944. The nested median yields 1.039. Across the 60 retrospective QDM groups there are no sign changes under the primary weights relative to equal models. All 18 primary cells have 15 defined ratios; four secondary native/QDM groups omit HadGEM3-GC31-LL and NESM3 (undefined denominator, not zero) and retain the remaining representatives of their families. All other groups have 15 models. The narrower 13-family weighting changes none of the primary directions relative to 12-family weighting. The nested family median changes one primary QDM direction (Burkina Faso above).

## What the weights mean

[Preregistered amendment](PRE_ANALYSIS.md), recorded before computing the family-weighted estimates. [WCRP CMIP6 source IDs](https://wcrp-cmip.github.io/CMIP6_CVs/docs/CMIP6_source_id.html) supply the named atmospheric components. ACCESS-CM2, HadGEM3-GC31-LL and KACE-1-0-G share GA7.1 and resolution despite being supplied by different centres; common atmosphere does not eliminate coupled-feedback differences ([three-model comparison](https://doi.org/10.1175/JCLI-D-23-0743.1)). MPI-ESM1-2-LR and NESM3 both use ECHAM6.3 at T63 and 47 layers with differing coupled ocean models ([MPI model description](https://doi.org/10.1029/2018MS001400); [WCRP register](https://wcrp-cmip.github.io/CMIP6_CVs/docs/CMIP6_source_id.html)). These two multi-model groups and ten singletons form 12 families. The narrower 13-family partition also accounts for land lineage, splitting CABLE/ACCESS from JULES/HadGEM and KACE and retaining the shared JSBACH lineage for MPI and NESM. This captures immediate atmospheric kinship, not all common code, tuning, oceans or rainfall-error dependence; singleton labels are *not* a claim of independence. A change to a family definition is a change to a summary, not to any member's rainfall or trigger count.

Each represented family has the same total weight. For a complete cell, each of the three GA7.1 models gets 1/36 of total weight, each ECHAM member 1/24, and each singleton 1/12. Mass is redistributed only among eligible members. Ratios are ranked directly; the nested alternative first takes a within-family median. The two procedures answer different questions. A weighted half-mass boundary is midpoint-averaged using exact rational weights; the released input ratios are rounded. Numeric directions use ±1e−7 about one. Leave-family-out ranges diagnose leverage only.

## Reproduction

From the repository root, run `python3 workstreams/family_weighting/analyze.py --check` with standard Python; omit `--check` to regenerate. The script verifies the two pinned compressed/source file hashes, archive uniqueness, ensemble membership, finite ratios versus event counts and pricing frequency, fixtures, and all 120 legacy equal-model medians (maximum absolute discrepancy zero). It then byte-compares all four outputs. No projections were refitted or newly retrieved. All underlying individual ratios are in the [existing paired-model archive](../bias_ensemble/results/member_results.csv.gz).

- [Summary, exact exported precision](results/summaries.csv): 60 groups × (native on all defined; native on paired; retrospective QDM on paired). Includes eligible model and family counts, undefined models/families, directions, primary and alternative medians, one-family deletion range and counts. In these data the native and QDM supports coincide. `absolute` = fixed, `percentile` = rolling.
- [Family/member crosswalk](results/model_families.csv): individual archive realization, primary and narrower grouping.
- [One-family exclusions](results/leave_family_out.csv): every deletion for every method/support/group; these are sensitivity runs, not additional samples.
- [Legacy checks](results/baseline_checks.csv): paired-support native and QDM medians compared against the prior pinned results for every group.
