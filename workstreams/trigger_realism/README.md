# Can a within-season trigger flag a year a seasonal-total trigger misses?

**PRELIMINARY | Niger, one climate-model grid point near Niamey, not the insured area | STYLISED trigger, not ARC/WRSI/NDVI.**

**Yes in this pilot, in three of 15 held-out seasons.** At the same point, with the same daily rainfall and the same 1981–2010 calibration years, the total-rainfall rule did not fire in any year of 2011–2025. The 60 mm water-store rule fired in 2017, 2019 and 2023. This is a change in *which years an illustrative index selects*, not evidence of actual losses, insured payouts or premium mispricing.

| Evaluation year | JAS point rain (mm) | Water demand satisfied, 60 mm store |
|---|---:|---:|
| 2017 | 407.26 | 91.11% |
| 2019 | 386.33 | 91.60% |
| 2023 | 397.63 | 90.70% |
| Trigger below | **337.15 mm** | **92.09%** |

All 45 seasons had 92 valid days. Both indices triggered in 10 of 30 calibration seasons; each used its own frozen lower-third threshold. In evaluation, neither fired in 12 years, only water stress fired in 3, only point rain in 0, both in 0. Thus agreement is 12/15 but Jaccard overlap of the *event years* is 0/3. For the 30 mm store, the same three years fired; for the 90 mm store, 2019 dropped out. Its 99.636% score was close to its 99.627% threshold; no strong interpretation of that switch is warranted. The historical south-of-17°N Niger CHIRPS-area **total**, refit on these same baseline years, also fired 0/15 (CHIRPS vs point-rain Jaccard undefined, not 100%). Differences from old PAP headline windows must not be interpreted as a replication discrepancy.

**Mechanism.** Rain can arrive when the illustrative soil store is already full and drain away before later demand. Two years with equal seasonal totals need not have equal stress scores. The modeled seasonal demand (373.25 mm), start (July 1), constant reference ET, stage profile and store sizes are explicit design choices, not measured local millet parameters. The computation represents one gridded daily input, not field gauges, heterogeneous farmers, ARC's planting windows/aggregation/response costs, or a payout contract. The 15 held-out years are too few to infer changing hazard or price effects. No outcome data are used: whether these disagreements represent false alarms, missed losses, or improvements remains **unknown**. The AOI comparison changes product and geography at the same time. A sensible next test is a pre-registered spatial pilot within crop/livelihood masks with independently justified crop calendars, soils and evapotranspiration, checked against observed outcomes before any insurance interpretation.

## Reproduce, offline

From repository root (Python 3.9+, standard library only):

```sh
cd workstreams/trigger_realism
python3 -m unittest -v test_pilot
python3 pilot.py --check
```

`--check` first verifies both inputs against `input_hashes.json`, then compares both outputs byte-for-byte. Without it, the script writes `annual.csv` and `comparisons.json` in this folder. The former gives every input-season aggregate, score and event flag (threshold decisions use unrounded values); the latter gives precise thresholds, exclusions, event years and contingency counts. The six tests include alternative-recursion verification of 45×3 annual scores as well as missing/invalid values, duplicate keys, ties, mass accounting, timing sensitivity, and a future-year perturbation. These are same-team diagnostics, **not a blind replication**.

## Sources, terms and provenance

1. NASA Prediction Of Worldwide Energy Resources (POWER), MERRA-2 corrected surface precipitation (`PRECTOTCORR`, mm/day), UTC, response API v2.10.6; requested (13.50° N, 2.125° E), returned point coordinates (2.125° E, 13.50° N), meteorology grid about 0.5°×0.625°. [Exact query](https://power.larc.nasa.gov/api/temporal/daily/point?parameters=PRECTOTCORR&community=AG&longitude=2.125&latitude=13.5&start=19810101&end=20251231&format=JSON&time-standard=UTC) | [NASA methodology](https://power.larc.nasa.gov/docs/methodology/data/sources_meteorology/) | [NASA-managed dataset license entry (CC BY 4.0)](https://registry.opendata.aws/nasa-power/) | [license](https://creativecommons.org/licenses/by/4.0/) | [acknowledgment](https://power.larc.nasa.gov/docs/acknowledgements/). Data provided by NASA POWER, with support from NASA Langley Research Center and NASA GMAO. Changes: retained only JAS dates and precipitation, serialized as CSV with dates in YYYYMMDD format. No endorsement is implied.
2. Existing research input: `data/partB_chirps_jas_aoi.csv`, NER column (mean JAS monthly total multiplied by three to express seasonal mm), as supplied in baseline `f2c1e47`; no duplication of raw CHIRPS data. [Original project data source](../../data/raw/chirps/SOURCE.txt). None of the excluded Codex/PHYDA inputs is needed.
3. Download for this 22 Dec 2026 mission: 254,700 bytes, 16,436 calendar days; raw-response SHA-256 `b6b12904df70de24ac06e72094ed65375784bbceef18ccebd754c03f931bb3c5`. Committed normalized subset: 4,140 data rows, SHA-256 `2a83f79930c6d5af44d29ce98fdfc6ea890a4c0d93db9152570a61a3a88ffe9c`. The API includes variable execution durations in JSON (`times`) and its product may be revised. Do not expect refetched JSON to have the same raw checksum; compare the normalized JAS values instead. To do so, save the exact query response locally, then run `python3 pilot.py --raw /path/to/response.json --check`. No need to redownload for normal replay.
4. Specification: [dated amendment](AMENDMENT.md), committed at `53c04a6` before downloading daily data. No fallback, hypothesis tests, contacts, abstract or contract information. No original research outputs were modified.
