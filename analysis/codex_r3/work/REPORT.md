# PRELIMINARY — blind round-3 replication

- **ALL numerical values in this report, every CSV, the figure, and validation metadata are PRELIMINARY.** CSV schemas are preserved exactly; the label is supplied here and in the output manifest instead of inserting text into numeric cells.
- **STYLISED payout layer:** fixed payout of one per triggering country; pool payout is the number triggering. Not ARC WRSI/NDVI or modelled response costs.
- Scope completed: A2.2–A2.5. Both absolute and percentile triggers are co-headlines. A2.1 document review excluded as instructed. No network used, no prior-round results read, no files outside this directory inspected.
- Run: `/workspace/.venv-rm/bin/python replicate_r3.py` from this directory. Inputs: only `inputs/` and the supplied plan/brief. Seed: 20261211; instrumental bootstrap: 2000 draws.

## Implementation and ambiguity register — PRELIMINARY

| Item | Resolution |
|---|---|
| Absolute CMIP6 threshold | Strictly below the Weibull 1/R quantile of each model/member's own 1981–2014 JAS AOI rainfall. CHIRPS never sets CMIP6 thresholds. See `rep3_threshold_audit.csv`. |
| Weibull / ties | Reused supplied helper: interpolation at p(n+1), clamped to end order statistics. All event comparisons use strict `<`, as PAP §3; helper's separate example `<=` convention is not used. Independent NumPy verification snaps exact integer plotting-position anchors to the observed order statistic: NumPy's generic Weibull quantile otherwise rounded one baseline R5 threshold upward by one floating-point unit and spuriously included the boundary observation. Production uses the supplied helper unchanged. |
| AOIs | Supplied pcodes; Niger clipped south of 17°N. Equal weight for strictly interior cell centres when at least two qualify; otherwise cell-area overlap fractions in geographic degrees, exactly as helper. Longitude already signed in all supplied files. |
| Ocean NaNs / precision | Aggregate only positive-weight cells, all verified finite, with float64 arithmetic; no 0×NaN contamination. Grid rules and cell counts are in `rep3_aoi_weight_audit.csv`. |
| Monthly precipitation | Unweighted mean of July, August, September monthly mm/day values, not a seasonal sum. All 12 months and contiguous complete years checked. |
| CHIRPS units / mean bias | CHIRPS is mean monthly total (mm/month). Divide its JAS climatological mean by 92/3 days/month for daily-equivalent comparison with model JAS mean mm/day. This preserves the specified unweighted model JAS definition; no 30-day approximation or model-calendar-dependent conversion. Future mean change uses model means only. |
| Model calendars | xarray `.dt.year` and `.dt.month` handle datetime64 and cftime; no calendar coercion or daily reweighting. |
| Percentile events | Exact previous 30 calendar years, excluding current year. Historical 1950–1980 supports the 1981 baseline; historical and each SSP are concatenated for future windows. PHYDA uses raw full 1–2000 sequence, then selects 1001–2000. |
| Premium / zero baseline | CMIP6/LE p0 is its own baseline event count/34 for both triggers. Zero-baseline EPR is NaN, following Amendment 1's exclusion reading; no continuity correction on reported EPR. No zero baselines in primary cells. |
| PHYDA absolute | Per member and country, map full CHIRPS 1981–2025 threshold using paired 1981–2000 overlap marginal quantiles. Block correction preserves each 100-year block mean and rescales its sample SD to raw overlap SD; threshold remains in raw overlap units. Reused helper functions. |
| PHYDA uncertainty | Pool metrics are computed for each actual ensemble member, then medians and linear 5th/95th percentiles over 100 members, as A2.5; no pseudo-ensemble or overlap bootstrap. |
| ENSO model processing | For each evaluation period separately, remove OLS linear trend from all monthly Niño-3.4 ts values, subtract each calendar month's period climatology, then average JAS. Historical skill correlates those JAS anomalies with undetrended JAS rainfall over 1981–2014. |
| Observed ENSO | CPC column 10 (zero-based 9), NINO3.4 ANOM. JAS arithmetic mean, no detrending. Observed skill weighting uses 1981–2014; gate diagnostic uses 1981–2025 and §6.1's stated two-sided p<0.10 criterion. El Niño is ≥0.5°C. |
| ENSO weighting | Fisher z kernel with variance 2/(34−3), normalised within country. Weighted median is the first sorted EPR at cumulative weight ≥0.5; NaNs excluded with weights renormalised. BFA weights are computed as requested and flagged gate failed; this is sensitivity, not gate-authorised conditional pricing. |
| LE decomposition | Sample SD (ddof=1) of member Δf; pooled variance is the unweighted average of the two LE variances, regardless of ensemble size. Fraction >1 and <1 use strict comparisons; ties contribute to neither. Raw internal share is reported; cap at 1 only for interpretation. Nonzero signal with zero internal SD gives infinite SNR; zero/zero gives NaN. |
| MIROC member rank | Rank Δf of round-2 single member r2i1p1f2 in the corresponding MIROC ensemble using scipy `percentileofscore(kind="rank")`: average 1-based rank, divided by member count, times 100. Ties use average rank. Reused-member baseline and future counts checked identical. CanESM5 and CanESM5-CanOE are separate configurations. |
| Binomial comparison | Supplemental `rep3_le_binomial_comparison.csv`, sqrt(p(1−p)/34 + p(1−p)/30), p=LE member mean baseline frequency, without covariance adjustment. |
| Pool variance / independence | Population variance (ddof=0); VR denominator is sum of marginal Bernoulli variances; zero denominator gives NaN. Independent P(N≥2) = p1p2+p1p3+p2p3−2p1p2p3. Lift undefined when either marginal is zero. |
| Instrumental bootstrap | Circular moving blocks of five consecutive years, nine blocks to obtain 45 years, 2000 draws; resample all country events and ENSO states jointly. For ENSO subsets, filter the resampled joint series, preserving clustering. Bounds are marginal percentile bounds, not simultaneous confidence bands. |
| n_years in intervals | Retain observed subset sample length on bootstrap-bound rows. PHYDA and model quantile rows retain their common evaluation length. Conditional CMIP6 n_years is number of pooled model-years. |
| CMIP6 ENSO pooling | Concatenate within-model country event triples for selected El Niño/non-El Niño model-years, then compute metrics on the pooled triples; no pooling of countries as independent observations. Historical pooled record appears once, not once per SSP. |
| Pool output schemas | Required model-level pool CSV contains unconditional model rows with scenario historical/ssp245/ssp585. Summary contains all requested I/P/C records and subsets; P has no ENSO subsets. LE descriptive pool rows and PHYDA member metrics are supplemental CSVs. LE not inserted into 15-model summaries. |
| Change tests | Paired future minus historical pool metrics across the 15 institutions; undefined VR pairs are dropped and n_models is the finite pair count. scipy two-sided Wilcoxon, default zero_method=wilcox and method=auto; zero differences omitted from ranks, counted in n_models but neither up nor down. No continuity correction or Holm adjustment for these descriptive A2.5 tests. |
| Round-2 scope | Recomputed baseline/future event frequencies, EPR and historical ENSO skill required by A2.2–A2.5. Standalone original round-2 inference, incidence, overlap uncertainty and 12-test Holm family are not new round-3 deliverables and are not repeated. |
| Missing tos validation | Supplied records contain pr and Niño-3.4 ts, no tos. Original §2 ts/tos ≥0.95 validation cannot be repeated from these inputs; not inferred. |
| Blind replication agreement | No other implementation's outputs available/read; agreement under §7/A2.6 cannot be assessed here. Internal formula, counts, coverage and reused-member checks passed. |

## Output inventory — ALL PRELIMINARY

- `rep3_aoi_weight_audit.csv`: 42 rows.
- `rep3_enso_gate_diagnostic.csv`: 3 rows.
- `rep3_enso_weighted.csv`: 12 rows.
- `rep3_enso_weights.csv`: 45 rows.
- `rep3_le_binomial_comparison.csv`: 24 rows.
- `rep3_le_decomposition.csv`: 12 rows.
- `rep3_le_member_level.csv`: 1220 rows.
- `rep3_per_model_spread.csv`: 600 rows.
- `rep3_pool_cmip6_change_tests.csv`: 8 rows.
- `rep3_pool_cmip6_model_level.csv`: 90 rows.
- `rep3_pool_le_member_level.csv`: 194 rows.
- `rep3_pool_phyda_member_level.csv`: 200 rows.
- `rep3_pool_summary.csv`: 45 rows.
- `rep3_threshold_audit.csv`: 270 rows.
- `rep3_per_model_spread.png`: all five cells, both periods, all 15 named models, both triggers and SSPs.
- `rep3_mean_change_diagnostic.png`: primary-cell EPR versus model rainfall mean change for both triggers and SSPs.
- `VALIDATION.json`: numerical consistency, coverage, independent NumPy event-count and ENSO weight checks.

## Numerical checks — ALL PRELIMINARY

- Absolute baseline counts per 34 years, identical across all models/members: R3 = 11; R4 = 8; R5 = 6; R10 = 3. This follows the model-specific Weibull threshold, not CHIRPS units.
- Undefined EPR rows: 15-model table 8; LE table 12. Excluded from EPR summaries; Δf retained.
- Instrumental subset counts: 45 total, 9 El Niño, 36 other years. Moving percentile I pool omitted as A2.5 specifies absolute I only.

Observed ENSO gate diagnostic (PRELIMINARY):

| country   |   r_1981_2025 |   two_sided_p | gate_pass   | BFA_flag    |
|:----------|--------------:|--------------:|:------------|:------------|
| TCD       |     -0.324028 |     0.0298978 | True        |             |
| BFA       |     -0.185866 |     0.221546  | False       | gate failed |
| NER       |     -0.271547 |     0.0711679 | True        |             |

ENSO skill effective number of models (PRELIMINARY):

| country   |   r_obs_1981_2014 |    n_eff |
|:----------|------------------:|---------:|
| TCD       |         -0.33262  |  9.2585  |
| BFA       |         -0.328415 | 10.2259  |
| NER       |         -0.325128 |  8.69254 |

LE decomposition, primary cells (PRELIMINARY; internal share is raw and may exceed one):

| country   |   R | trigger    | ssp    |   sigma_MM |   sigma_int_pooled |   internal_share_raw |   MIROC_r2_rank_pct |
|:----------|----:|:-----------|:-------|-----------:|-------------------:|---------------------:|--------------------:|
| TCD       |   4 | absolute   | ssp245 |  0.132856  |          0.030415  |            0.0524097 |             12.5    |
| TCD       |   4 | absolute   | ssp585 |  0.0547239 |          0.0196419 |            0.128828  |             27.7778 |
| TCD       |   4 | percentile | ssp245 |  0.0962207 |          0.063894  |            0.440944  |             70      |
| TCD       |   4 | percentile | ssp585 |  0.0801556 |          0.0805348 |            1.00948   |            100      |
| BFA       |   4 | absolute   | ssp245 |  0.126491  |          0.0633879 |            0.251127  |              7.5    |
| BFA       |   4 | absolute   | ssp585 |  0.194147  |          0.0515201 |            0.0704192 |             33.3333 |
| BFA       |   4 | percentile | ssp245 |  0.0985585 |          0.0640399 |            0.422196  |             67.5    |
| BFA       |   4 | percentile | ssp585 |  0.172604  |          0.0822522 |            0.227087  |            100      |
| NER       |   3 | absolute   | ssp245 |  0.093322  |          0.0574685 |            0.379221  |              7.5    |
| NER       |   3 | absolute   | ssp585 |  0.079549  |          0.0437445 |            0.302397  |             16.6667 |
| NER       |   3 | percentile | ssp245 |  0.0995869 |          0.090714  |            0.829744  |            100      |
| NER       |   3 | percentile | ssp585 |  0.111472  |          0.0572184 |            0.263473  |             88.8889 |

Pool point/median results (PRELIMINARY):

| record                       | trigger    | subset    |   n_years |   P_N_ge2 |      VR |
|:-----------------------------|:-----------|:----------|----------:|----------:|--------:|
| I_CHIRPS_1981-2025           | absolute   | all       |        45 | 0.222222  | 2.05008 |
| I_CHIRPS_1981-2025           | absolute   | ElNino    |         9 | 0.444444  | 2.2069  |
| I_CHIRPS_1981-2025           | absolute   | notElNino |        36 | 0.166667  | 1.95181 |
| P_PHYDA_1001-2000            | absolute   | all       |      1000 | 0.3635    | 2.00653 |
| P_PHYDA_1001-2000            | percentile | all       |      1000 | 0.299     | 2.26217 |
| C_CMIP6_historical_1981-2014 | absolute   | all       |        34 | 0.235294  | 1.90882 |
| C_CMIP6_historical_1981-2014 | percentile | all       |        34 | 0.147059  | 1.881   |
| C_CMIP6_ssp245_2041-2070     | absolute   | all       |        30 | 0.0333333 | 1.31475 |
| C_CMIP6_ssp245_2041-2070     | percentile | all       |        30 | 0.266667  | 1.71404 |
| C_CMIP6_ssp585_2041-2070     | absolute   | all       |        30 | 0.0333333 | 1.46475 |
| C_CMIP6_ssp585_2041-2070     | percentile | all       |        30 | 0.166667  | 1.7056  |

Descriptive pool change tests (PRELIMINARY; outside Holm family):

| trigger    | ssp    | metric   |   median_change |   n_models |   n_up |   n_down |   wilcoxon_p |
|:-----------|:-------|:---------|----------------:|-----------:|-------:|---------:|-------------:|
| absolute   | ssp245 | P_N_ge2  |      -0.172549  |         15 |      1 |       14 |  0.00213994  |
| absolute   | ssp245 | VR       |      -0.603886  |         13 |      1 |       12 |  0.00341797  |
| absolute   | ssp585 | P_N_ge2  |      -0.231373  |         15 |      1 |       14 |  0.000977797 |
| absolute   | ssp585 | VR       |      -0.321339  |         12 |      2 |       10 |  0.0209961   |
| percentile | ssp245 | P_N_ge2  |       0.101961  |         15 |     11 |        4 |  0.00753747  |
| percentile | ssp245 | VR       |      -0.0372398 |         15 |      7 |        8 |  0.524475    |
| percentile | ssp585 | P_N_ge2  |       0.0529412 |         15 |      9 |        6 |  0.334179    |
| percentile | ssp585 | VR       |      -0.230549  |         15 |      6 |        9 |  0.187622    |

- Absolute future VR is undefined for 2 SSP2-4.5 models and 3 SSP5-8.5 models where all pool payouts are constant; change-test n_models accordingly falls to 13 and 12. Undefined metrics are excluded from quantiles and paired tests.

## Completion / limitations — PRELIMINARY

- A2.2–A2.5 computations and eight required CSV schemas implemented, with supporting figure and supplemental audits.
- No requested A2.2–A2.5 computation left unimplemented. A2.1 excluded by brief; external agreement and original ts/tos check cannot be established from supplied inputs.
- ENSO weighting and pool tests are descriptive. No recalibration-practice claim, basis-risk estimate, or real ARC payout-model inference made.
