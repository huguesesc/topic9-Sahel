# Sensitivity of Sahel drought triggers to precipitation bias adjustment

**Preliminary. Stylised unit payout per rainfall trigger; not ARC contract prices or WRSI/NDVI payouts.** This workstream pairs the same model, member, country, return period, SSP and years before and after adjustment. It changes the representation of precipitation, not the insured outcome. It does not replace the original results in rounds 2–4.

## What changed

For **Burkina Faso, R=4, rolling 30-year threshold, SSP5-8.5, 2041–2070**, the 15-model median expected-payout ratio (EPR) falls from **1.81** with native model precipitation to **0.85** with quantile delta mapping (QDM). The number of models above one falls from **10/15 to 7/15**. Three individual models switch from above to below; none switch in the opposite direction. Under SSP2-4.5 the median for the same cell falls from 1.32 to **1.007**, scarcely above one. Adopt neither sign as an empirical claim about ARC.

| 2041–70, primary R | SSP | Fixed, native → QDM | Rolling, native → QDM | Expanding, native → QDM |
|---|---|---:|---:|---:|
| Chad (4) | 2-4.5 | 0.00 → 0.14 | 1.42 → 1.42 | 0.27 → 0.14 |
| Burkina Faso (4) | 2-4.5 | 0.28 → 0.28 | 1.32 → 1.007 | 0.55 → 0.41 |
| Niger (3) | 2-4.5 | 0.10 → 0.10 | 1.70 → 1.70 | 0.51 → 0.10 |
| Chad (4) | 5-8.5 | 0.00 → 0.14 | 0.94 → 0.94 | 0.27 → 0.14 |
| Burkina Faso (4) | 5-8.5 | 0.14 → 0.28 | 1.81 → 0.85 | 0.55 → 0.41 |
| Niger (3) | 5-8.5 | 0.10 → 0.10 | 1.26 → 1.13 | 0.41 → 0.10 |

These are medians of paired **member-specific ratios**, not ratios of median frequencies. Thus even though median historical and future BFA frequencies separately remain unchanged in the SSP5-8.5 example, the median ratio changes. QDM changes the realized rolling historical premium for 4/15 BFA R4 models; it changes the future count for 11/15. A method switch is not necessarily a physical change in hazard.

Fixed and expanding ensemble medians remain below one in all six primary long-horizon cells, but not every model is stable. Across all 60 MM15 country–return period–SSP–period–trigger groups, five paired median signs change, **all rolling**: BFA R4/R10 and TCD R4 for 2015–40 SSP2-4.5; BFA R4 and TCD R5 for 2041–70 SSP5-8.5. Of 900 paired member-cells, 8 have an undefined EPR under at least one mapping (excluded pairwise). There are 7 strict sign reversals for fixed, 60 for rolling, and 7 for expanding. These are overlapping comparisons, not 900 independent experiments or significance tests.

## Do additional members or held-out data favor one choice?

- **CanESM5:** 16 members per SSP. For Niger R3 rolling, SSP2-4.5 2041–70, its median changes from 1.57 to 0.94. **MIROC-ES2L:** 20 members under SSP2-4.5 and only nine common members under SSP5-8.5. Two rolling medians cross one: Niger R3, SSP5-8.5 2015–40 (1.31 → 0.87), and Chad R5, SSP5-8.5 2041–70 (1.13 → 0.68). No fixed or expanding *within-family median* crosses one in either family. The detailed table exposes spread at the individual-member level. Two large ensembles do not represent uncertainty across all models; CanESM5 is not CanESM5-CanOE, and MIROC r2 is not an additional independent MM15 model.
- **Historical check:** calibrating on 1981–2000 and testing the 2001–14 distribution, mean scaling and QDM both lower the 15-model **median** absolute error compared with raw precipitation at every tested country/quantile (3 × 3). QDM beats mean scaling on that summary in 6 of 9 cells, not all: at the 25th percentile, median error changes **16.55 → 16.71 mm/month** in BFA, **9.00 → 11.05** in TCD and **10.77 → 9.88** in NER. Quantile error in a 14-year sample is noisy, particularly at the 10th percentile. This is a distribution diagnostic, not forecast skill for the date of real droughts, nor proof QDM better represents future precipitation.

## Methods and limitations

The control rescales all years by the observed/model historical mean ratio. This preserves events when thresholds are derived consistently: **all 2,730 native member-cells have identical counts, premiums and EPRs under scaling**. For QDM (Cannon, Sobie & Murdock, [2015](https://doi.org/10.1175/JCLI-D-14-00754.1)), each model’s future-to-historical ratio at a given seasonal quantile is applied to the observed historical quantile. We implement an empirical seasonal adaptation, not a daily wet-day adjustment. Lower/upper tails use endpoint multipliers; extreme extrapolation is not constrained by local observations. Small historical samples can yield noisy ratios or reordered mapped values. It cannot fix missing ENSO teleconnections, intraseasonal droughts, spatial coherence or basis risk.

Both the native and adjusted fixed prices use the **realized model baseline** frequency, not 1/R; rolling prices use the predeclared 1981–2014 rolling-trigger rate and expanding prices are the mean historical fractions available at each renewal (A3.1, an **inferred** rule, not documented ARC terms). QDM uses full projection-window ranks, so its comparisons are retrospective. Although trigger lookbacks do not contain the evaluation year or later years, the *input* to the QDM trigger can reflect those years. Do not deploy this version as a prospective pricing rule.

## Reproduce and inspect

From the repository root, install Python packages `numpy pandas scipy xarray netCDF4 cftime geopandas pyogrio shapely` in an isolated environment. This run used Python 3.12.16, NumPy 2.5.5, pandas 3.1.2, SciPy 1.17.0, xarray 2026.12.0, netCDF4 1.7.6, cftime 1.6.7 and GeoPandas 1.2.1.

```sh
python -m unittest discover -s workstreams/bias_ensemble -p 'test_*.py' -v
python workstreams/bias_ensemble/run.py
```

- [Before-computation specification](PRE_ANALYSIS.md); no specification was selected on the basis of these outcomes.
- [Paired summaries](results/paired.csv): 360 paired summary rows by family, including transitions, neutral/undefined cases and changed event counts.
- [Per-member results](results/member_results.csv.gz): 8,190 rows, all event counts/frequencies/ratios (expanding p0 is an average, not a pooled k0/n0). Columns `k0/n0` and `kf/nf` refer to calibration and evaluation windows.
- [Holdout summaries](results/holdout_summary.csv) and [members](results/holdout_members.csv.gz): unpaired weather realizations, matched distribution summaries in CHIRPS-equivalent mm/month; no scenario duplication.
- [Input hashes](results/input_hashes.csv), [climate archive source versions](results/source_versions.csv); these scripts run without web access against the archived inputs. Neither the omitted PHYDA file nor duplicate replication inputs are required. Raw AOI boundary and NetCDF files are not copied into this workstream.
- Runtime gates: all 900 MM15 and 1,830 LE native rows matched the relevant public R2/3/4 tables (exact integer counts; numeric tolerance from published rounding, 0.00000501); six synthetic tests exercise calibration, ranks, tails, missing denominators and time isolation.

**Provenance and use.** Round-2 CMIP6 and round-3 LE subsets were accessed upstream on 11 December 2026 per the repository [log](../../LOG.md); local checks on 22 December 2026. The upstream CMIP6 archive paths, version suffixes, ensembles and institutions are preserved per precipitation store in the manifest. We acknowledge WCRP, the contributing modeling centres named there and the Earth System Grid Federation. [Current WCRP terms and attribution](https://wcrp-cmip.github.io/cmip7-guidance/latest/CMIP6/terms_of_use/) distinguish historical license labels from updated model terms. No new raw CMIP6 distribution or per-store license certification is claimed. CHIRPS v2.0, reused from Topic 03, is [public domain per UCSB](https://chc.ucsb.edu/data/chirps); its exact original retrieval timestamp is not established here. Geometries inherit the pinned COD-AB/FieldMaps selections; this patch does not redistribute them. Only new code, manifests and derived aggregate results are supplied. No blind second reading, claim about actual ARC pricing, submission or outreach.
