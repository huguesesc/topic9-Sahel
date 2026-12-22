# Preliminary: does season timing change which PAP areas trigger?

This is a comparison of two **stylised weather indices** for the same rainfall, areas and calendar. No observed policy, yield loss, payout, premium or ARC pricing enters the calculation. 

**The fully complete 45-year panel fails in all three areas.** All 90 NOAA subsets arrived, but none of the 129 Chad, 59 Burkina Faso or 223 Niger cells had every day in all 45 season envelopes. Missing values are not zero rainfall. We preserved that negative primary result. Before estimating any event outcomes we [registered a secondary analysis](AMENDMENT_2.md): keep an area-year only where ≥95% of its surface has all 106 days, use exactly the same cells for both indices and all sensitivities, and recalibrate on observed years only.

**Within this matched-season analysis, Niger is the only area with a baseline disagreement.** Seasonal total and the cell-first 60 mm bucket both flag 2011; only the bucket flags 2017. Aggregating daily rainfall *before* applying the bucket misses 2017. Thus within-season timing and spatial order matter for one of 15 held-out Niger seasons under these assumptions. Neither rule fired in any retained Chad or Burkina Faso evaluation season; agreement on zero events cannot establish that either index captures observed droughts.

| PAP area | Calibration / evaluation seasons | Rain only | Water only | Both | Neither | Minimum retained-year area |
|---|---:|---|---|---|---:|---:|
| Chad | 26 / 13 | none | none | none | 13 | 96.51% |
| Burkina Faso | 26 / 15 | none | none | none | 15 | 100% |
| Niger | 26 / 15 | none | 2017 | 2011 | 13 | 98.80% |

All three drop 1985, 1986, 1992 and 2004; Chad also drops 2014 and 2015. Excluded years are **unknown**, not non-events. All retained calibration years have full area; average retained evaluation coverage is 99.73% (Chad), 100% (Burkina Faso), 99.92% (Niger). Across retained years the same cells always cover 96.51%, 100%, 98.80% of the respective areas. No gap filling.

Across all nine prespecified storage/planting settings the two indices disagree in 0 of 13 Chad seasons, 0 of 15 Burkina Faso seasons, and 0–2 of 15 Niger seasons depending on the setting. These are specification ranges, not uncertainty intervals. The [prior single-point Niamey pilot](../trigger_realism/README.md) flagged three water-only years (2017, 2019, 2023). The new baseline does **not** reproduce that three-year pattern at Niger-area scale; product, domain and available calibration years all differ, so the difference cannot be attributed to geography alone.

## Design and provenance

The country labels abbreviate the [original PAP](../../notes/pre_analysis_plan.md) polygons: five named admin1 units in Chad, four in Burkina Faso, and Niger south of 17°N. We use fractional intersections of all 0.5° native cells with these polygons in equal-area EPSG:6933. Even small boundary slivers retain their actual intersection area; adjacent areas do not receive whole grid boxes. We weight by surface area, **not cropland, population or insured exposure**. Full modelled spatial coverage does not mean full station coverage.

Daily CPC Global Unified Gauge-Based Analysis precipitation (mm) supplied by [NOAA Physical Sciences Laboratory, Boulder, Colorado, USA](https://psl.noaa.gov/data/gridded/data.cpc.globalprecip.html). [Data access](https://psl.noaa.gov/thredds/catalog/Datasets/cpc_global_precip/catalog.html) · [NWS public-information terms](https://www.weather.gov/disclaimer) · [NOAA on the retrospective/real-time network change](https://www.cpc.ncep.noaa.gov/products/international/usrcc/training/workshop/2019/day1/Wassila_RCC.pdf). The global gauge network changed around 2006: rates across decades can reflect changes in inputs as well as weather. Gauge interpolation on a 0.5° grid smooths local storms. We make no assumption about station density within any PAP polygon. NOAA attribution here does not imply endorsement.

The baseline generic bucket starts July 1 half full (30 of 60 mm); within each cell, rain exceeding capacity drains before daily plant demand. Demand is prescribed by stage, not measured local ET; the 92-day satisfaction percentage is actual/modelled demand, not WRSI from an insurer. Every alternative recalibrates its own lower threshold from observed seasons in 1981–2010 only. The design frequency is 1/4 in Chad/Burkina, 1/3 in Niger. Flags are strictly below each index’s type-6 empirical quantile. An event is not automatically an impact or a payout. Fixed planting, rooting depth, constant demand, absent soil/irrigation differences and small evaluation samples restrict interpretation. Aggregating cell scores and applying a bucket to averaged daily inputs are different model specifications.

## Reproduce

From repository root, use Python with NumPy ≥1.22, geopandas ≥1.0, shapely ≥2.0, pyproj ≥3, and GDAL-backed shapefile/GeoJSON support. No API key. The annual URL subsets span June 24–October 7 inclusive (106 days; base season is July 1–September 30). Only two small coordinate boxes are read per year because the grid wraps at Greenwich. The bootstrap/ensemble in other workstreams is not used here.

    python workstreams/country_water_balance/run.py --cache /your/cpc-cache
    python workstreams/country_water_balance/verify.py --cache /your/cpc-cache
    (cd workstreams/country_water_balance && python -m unittest -v test_run.py)

[Prospective choices](AMENDMENT.md) · [exact queries / SHA-256 of original OPeNDAP bytes](input_manifest.csv) · [strict primary gate](primary_coverage.json) · [cell areas, weights and valid-day counts](primary_cell_coverage.csv) · [secondary coverage](coverage.json) · [coverage in every season](season_coverage.csv) · [every invalid cell-date by season](missing_cell_days.csv) · [all annual paired scores and flags](annual.csv) · [all thresholds, ties, contingency tables, disagreement years and overlaps](comparisons.csv). A blank Jaccard means neither index triggered. The input manifest is enforced on replay; if upstream data change, do not overwrite the published run. Raw daily data are available through the listed official queries and can be retained in the external cache. Thresholds and flags use unrounded values. Verification is a same-team implementation cross-check, not a blind second reading.
