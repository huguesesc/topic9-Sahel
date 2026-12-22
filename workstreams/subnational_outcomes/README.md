# Subnational harvests versus the stylised Sahel rainfall trigger

**Preliminary.** The geographically closer crop records flag harvest shortfalls that the national pilot could not locate. On the retained Burkina Faso provinces, both rainfed millet and sorghum flagged 2021; on the two retained Chad regions, millet flagged 2011 and 2015. None of those years triggered the **full study-area** rolling rainfall rule. Crucially, **the one observed rainfall-trigger year (Niger, 2017) has no complete crop comparator**. This is not evidence of zero crop losses in triggered years, nor a test of ARC's actual contracts, pricing or indemnities. It does not revise the projected trigger-frequency findings.

## Geography comes first

Reused the original [AOI geometries and masking definitions](../../analysis/partB_return_periods.py) (four Burkina regions, five Chad regions, Niger south of 17°N). Select a HarvestStat unit only when at least 99% of its own polygon lies inside the AOI. Compare whole-unit crop statistics, without pretending we can distribute their tonnes or hectares on either side of a border. Small polygon spillovers remain possible. In equal-area EPSG:6933, intersection-union area, not count of units, determines geometric coverage. **These are land-area fractions, not shares of population, crop production or insured exposure.** The CHIRPS trigger is deliberately unchanged, not re-estimated over the retained crop polygons.

| Study AOI | Selected crop-reporting units | Area of original AOI represented |
|---|---:|---:|
| Burkina Faso | 12 provinces (admin2) | 66.17% |
| Chad | 2 regions (admin1): Barh el Gazel and Batha | 51.26% |
| Niger south of 17°N | 61 departments (admin2) | 56.92% |

Boundary vintages are not interchangeable. In Chad, 97.90% of Kanem, 98.64% of Lac and 97.36% of Wadi Fira lie inside the study AOI, so none passes the registered 99% rule; dropping these is **not** evidence of missing crops there. [crosswalk.csv](crosswalk.csv) includes *every* candidate unit, overlap and inclusion; [geography.csv](geography.csv) gives denominators. Do not extrapolate this panel to the omitted geography.

## What we could match

Each cell below is a separate series, not an independent replication. Low yield means tonnes per reported cropped hectare below 90% of its previous five complete calendar years' median; the rainfall trigger uses JAS below the original trailing 30-year Weibull cutoff. Both outcomes use the same calendar year, restricted to Main season with a June-to-November (Chad) or June-to-December (Burkina/Niger) source calendar overlapping JAS. These months describe nominal crop seasons, not observed field dates. Niger and Burkina have rainfed series; Burkina's separate All series is not spliced into Rainfed. Chad's production-system label `none` means unspecified. The aggregate Sorghum category excludes separate red-sorghum records, and cold-off/dry-season crops are excluded.

| Country/system | Crop | Valid years out of 15 (2011–25) | Low yield, no rain trigger | Neither | Missing current / baseline |
|---|---|---:|---|---:|---|
| Burkina / all | Millet | 4 | 2011 | 3 | 11 / 0 |
| Burkina / all | Sorghum | 1 | None | 1 | 11 / 3 |
| Burkina / rainfed | Millet | 3 | 2021 | 2 | 7 / 5 |
| Burkina / rainfed | Sorghum | 3 | 2021 | 2 | 7 / 5 |
| Chad / unspecified | Millet | 7 | 2011, 2015 | 5 | 8 / 0 |
| Chad / unspecified | Sorghum | 5 | None | 5 | 8 / 2 |
| Niger / rainfed | Millet | 0 | Not estimable | 0 | 15 / 0 |
| Niger / rainfed | Sorghum | 0 | Not estimable | 0 | 15 / 0 |

Of the 120 potential country-system-crop-years, only 23 have both a complete current yield and a five-year baseline. No matched observation has a rainfall trigger; conditional performance following a trigger is **not estimable**. In 2017 in Niger, 51 of 61 units returned usable observations for each crop; the missing ten were not recoded as zero. Chad 2015 millet was 0.271 t/ha versus a trailing median of 0.375; sorghum was 0.414 versus 0.419 and did not flag. Burkina rainfed 2021 millet was 0.680 versus 0.800; sorghum 0.731 versus 0.890. The earlier [national pilot](../basis_risk/README.md) used *all cereals nationwide* and flagged 2017 in Burkina and 2011 in Chad; 2017 lacks a comparable Burkina series under this pilot's rules. These distinct constructs should not be scored against one another as a validation target.

[year_panel.csv](year_panel.csv) reports coverage, valid-unit production and area sums (partial whenever coverage is incomplete), flags and explicit missing reasons even for unmatched years. The yield is absent unless **every** selected unit has positive reported area and nonnegative production. No imputations. [counts.csv](counts.csv) partitions all 15 years of each series. Cropped area is the publisher's field, not guaranteed harvested/exposed area; complete failure can disappear from the denominator. Insecurity, market conditions, inputs, inappropriate aggregations, reporting practices and crop composition can all affect this measure, and it omits livestock/nonfarm losses. QC flags alone do not validate local surveys. Data vintages were not reconstructed as they stood each year. To make triggered-season evidence informative, first verify unit-specific crop reporting and boundary concordance in Niger, then preregister any alternative to full geographic completeness.

## Data rights and reproduction

Lee, Anderson, Chen et al. (2025), [HarvestStat Africa, *Scientific Data*](https://doi.org/10.1038/s41597-025-05001-z), harmonised crop records and boundaries, [release v1.2, immutable revision](https://github.com/HarvestStat/HarvestStat-Africa/tree/5b62fb54665b2b21b541de2ca48b4b1380dd0664/public), checked 2026-12-22. The [pinned publisher README](https://github.com/HarvestStat/HarvestStat-Africa/blob/5b62fb54665b2b21b541de2ca48b4b1380dd0664/README.md#license) explicitly applies MIT to the data; see [publisher notice](HARVESTSTAT_LICENSE.txt). This uses the published derived dataset, not original FEWS NET records or restricted surveys. No crop CSV, GeoPackage, or underlying geometry is vendored. Results and crosswalks are this project's own derivatives. Study-area rain flags come from the repository's [frozen panel](../basis_risk/country_year.csv); no national yields enter this analysis.

[Preregistration](PREREG.md) preceded downloading crop records (728b146); the [series-label mapping](IMPLEMENTATION.md) preceded spatial matching and concordance (3907ec5). From repo root, with Python 3 and GDAL/OGR with GEOS, GeoPackage and PROJ support (tested GDAL 3.10.3):

```sh
/usr/bin/python3 workstreams/subnational_outcomes/pilot.py --cache /tmp/harveststat-v12 --download --check
/usr/bin/python3 -m unittest discover -s workstreams/subnational_outcomes -p 'test_*.py' -v
```

`--download` fetches two public, SHA-256-pinned inputs (~34 MB) if absent; omit it for offline replay with these files already cached. Without `--check`, the script rewrites only its own four CSVs. Precision differences across geometry-library versions can affect last-place geographic rounding; inspect reported diffs rather than loosening the containment rule.
