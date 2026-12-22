# Can the stylised drought trigger identify poor harvest years?

**Preliminary outcome-proxy check, not an estimate of insurance basis risk.** No low national cereal-yield year coincided with the project's rolling rainfall trigger in the matched 2011–2024 seasons. There were only **six national yield flags and one rainfall trigger** across the three country series. These are different outcomes at different geographic scales; zero overlap does not establish that ARC missed losses, nor does it invalidate the previous pricing-frequency results. This pilot does not implement ARC's WRSI/NDVI contract.

| Country (AOI rain vs national yield) | Matched/eligible | Both | Rain only | Yield only | Neither |
|---|---:|---:|---:|---:|---:|
| Chad | 14/15 | 0 | 0 | 1 | 13 |
| Burkina Faso | 14/15 | 0 | 0 | 1 | 13 |
| Niger | 14/15 | 0 | 1 | 4 | 9 |

Chad's yield flag is 2011; Burkina Faso's is 2017; Niger's are 2011, 2013, 2021 and 2023. In the only matched rain-trigger year, Niger 2017, national yield was 541.9 kg/ha versus a five-year trailing median of 520.3. In 2025 each country's CHIRPS observation existed but its national yield was null in this WDI release; all three remain explicit **unmatched**, not zero. The absence of any matched rainfall trigger in Chad or Burkina means performance **conditional on a trigger** cannot be estimated there. Three countries responding to common shocks do not supply 42 independent trials.

## What the comparison does

[PREREG.md](PREREG.md) was committed before the outcome request (1d9e340). The three country × year panels match the same calendar year's national cereal yield to project July–September (JAS) rainfall: Chad's five selected admin1 units, Burkina Faso's four, and Niger south of 17°N. A rainfall trigger is strictly below the previous 30 years' Weibull 1/R quantile (R=4,4,3); no current year enters its calibration. A yield flag means strictly below 90% of the median of the five *immediately preceding* reported positive annual yields. That operational threshold is not a loss adjustment. Missing/nonpositive outcomes or baselines are never imputed. Checks use unrounded numbers. The rolling form was chosen in advance to avoid future observations entering a historical threshold; other trigger forms and effect estimation are outside this pilot.

FAO/WDI yields combine crops, irrigated and rainfed areas, and all harvest locations. Harvested-area denominators can exclude completely failed or abandoned planting, so yield can stay high when output drops. Crop mix, area abandonment, flooding, inputs, pests, conflict and reporting changes all confound comparisons. The bulk harvest year is not necessarily the year of sowing. National totals cannot locate the affected households or establish whether the covered subpopulation lost income. Even with exact alignment, cereal yield concerns farms and misses livestock and nonfarm livelihoods. The five-year median uses the current data vintage retrospectively; this is not a real-time vintage backtest.

## Reproduce, provenance and terms

From the repository root on Python 3.9+ (standard library only):

```sh
python3 workstreams/basis_risk/pilot.py --check
python3 -m unittest discover -s workstreams/basis_risk -p 'test_*.py' -v
```

`country_year.csv` contains every row and missing reason; `counts.csv` is its exact partition, not a risk estimate. `pilot.py` without `--check` regenerates both. `checksums.sha256` covers files in this folder except itself; verify from this folder with `sha256sum -c checksums.sha256`. The historical root manifest remains unchanged.

* Rainfall: existing CHIRPS v2.0 AOI CSV at [the frozen input revision](https://github.com/huguesesc/topic9-Sahel/blob/f2c1e47ed6cb46ea457bac539e6e5a927ff0761f/data/partB_chirps_jas_aoi.csv), SHA-256 `83d68722524ca0dc14fbfe7f822bf88ce35810b1524736c3b194a36c93db3f57`. We reused the repository file; no new CHIRPS download.
* **Yield:** Food and Agriculture Organization of the United Nations (FAO), [FAOSTAT: Crops and livestock products](https://www.fao.org/faostat/en/#data/QCL), disseminated by the World Bank in [World Development Indicators, AG.YLD.CREL.KG](https://data.worldbank.org/indicator/AG.YLD.CREL.KG), **[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)** per that indicator's source page. [Original API query](https://api.worldbank.org/v2/country/TCD;BFA;NER/indicator/AG.YLD.CREL.KG?format=json&date=2006:2025&per_page=100&source=2); accessed 2026-12-22 UTC, WDI source 2, lastupdated 2026-12-16. Sixty records including three explicit nulls; full unmodified response `wdi_raw.json`, SHA-256 `9eed82b2bfe38847075eb4876e708681d5c946dfedf5946c489624d9e3f23654`. To retrieve a **new vintage**, download that URL to a separate path, inspect release metadata and compare before re-estimating; never overwrite this frozen snapshot. Authors of this work computed the flagged differences and tables, not FAO or the World Bank. No endorsement implied.

## Better outcome data: a narrow next test

Public source pages checked 2026-12-22; only the explicitly licensed WDI data above were downloaded and redistributed. The following are **source leads**, not joined data and not claims of uninterrupted, released or redistributable series.

| Route | What exists | What must be resolved before a new, preregistered join |
|---|---|---|
| [FEWS NET subnational crop estimates](https://help.fews.net/fdw/crop-production-estimates) | Crop, administrative units, season, area and production from country sources. [Chad country book](https://help.fews.net/fde/v3/chad-tchad-country-book) identifies local crop survey sources. | Preserve crop/season/unit/revision, crop-year mapping and changing boundaries. Confirm panel coverage. Under the [use policy](https://help.fews.net/fdp/data-and-information-use-and-attribution-policy), check each underlying provider’s redistribution terms and attribution, rather than assuming that the warehouse owns every series. |
| [Niger INS 2021–2025 annuaire, table 21.03](https://www.stat-niger.org/wp-content/uploads/annuaire_bulletin/annuaire/annuaire_statistique_ins_2021_2025_vf.pdf#page=153) and [Dosso departmental tables](https://stat-niger.org/wp-content/uploads/dosso/Annuaire_2025.pdf#page=166) | Sorghum area, production and yield by region; recent department-level evidence exists. | Regions may straddle 17°N. Use a documented stable crop-area-weighted crosswalk or restrict to fully included regions and declare residual mismatch. Dosso alone is not the Niger AOI. |
| [Burkina Faso INSD, national annuaire 2024, Table 3.2.06](https://www.insd.bf/sites/default/files/2026-01/Annuaire%20statistique%20national%202024%20VF-31-12-2025.pdf#page=213) and [Sahel regional annuaire, Table 03.01.01](https://web2.insd.bf/sites/default/files/2025-03/Annuaire%20statistique%202023%20de%20la%20r%C3%A9gion%20du%20sahel.pdf#page=167) | Final campaign estimates; regional cereal production, with provinces in some yearbooks. | Match historical AOI codes/boundary vintages; use matched production and harvested area, not an unweighted mean of province yields. Check recall and excluded inaccessible areas. |
| [Chad INSEED 2021, Tables 45 and 47](https://inseed.ssn-tchad.td/api/uploads/publications/publication-1771487125740-46734224.pdf#page=69) | Province × crop area and production for 2020/21 and 2021/22, including millet and sorghum. | Crosswalk provinces to the five project admin1 units; distinguish planted/cultivated vs harvested area, dry-season and recession crops. Two campaigns cannot establish a five-year baseline. |
| [FEWS NET food-security classifications](https://help.fews.net/fdp/fews-net-glossary) | Acute food insecurity reflects food consumption and livelihood outcomes plus responses. Analysis dates, current estimates and projections have distinct meanings. | Not observed crop loss or claims experience. Assistance, prices, conflict and livelihood mix matter. If pursued, audit assessed geography, dates, actual vs projected classifications, and human/assistance interpretation separately. |

**Recommendation:** build a geographically matched main-season millet/sorghum output and harvested-area panel first (Chad or Burkina), with vintage-specific boundaries, explicit rights and denominator coverage. Set eligibility, a minimum length, an out-of-sample comparator and an area-failure treatment before inspecting concordance. Keep a separate food-security endpoint if useful; do not infer actual insurance payments, independent ground truth, causation, or household coverage from either.
