# Blind replication brief — Topic 09 round 2 (Codex)

You are doing an independent, BLIND re-implementation of a pre-registered analysis. Work ONLY inside this directory (the current working directory). Do NOT read, list or open anything outside it (in particular not ../../, not any r2_*.py, r2_*.csv, notes/, LOG.md, STATUS.md elsewhere on the machine). No network access is needed or allowed. Do not send messages, create accounts or contact anyone.

## Spec
The spec is ./pre_analysis_plan.md (dated 2026-12-11 11:25 CET). Implement it exactly. The helper logic it cites from topic 03 (weibull_q, map_threshold, block_vm, aois) is in ./inputs/topic03_partB_return_periods.py; you may read and reuse it (it predates this analysis). Paths inside that file assume a different layout; adapt them to ./inputs/.

## Inputs (./inputs/)
- chirps_jas_aoi_1981_2025.csv — CHIRPS JAS AOI means, index = year, columns TCD, BFA, NER (MLI ignore). This is the instrumental record.
- phyda_ens_pdsi_jja_sahel.nc — PHYDA JJA PDSI, variable pdsi(member=100, time=1..2000, lat, lon), lon in −10…30. Some ocean cells are NaN (weight 0 cells only).
- cmip6/{MODEL}_{historical|ssp245|ssp585}.nc — pr (mm/day, monthly, Sahel box, dims time/lat/lon) and nino34_ts (monthly Niño-3.4 area mean of ts, °C or K). historical = 1950–2014, ssp = 2015–2070. 15 models (see PAP §2).
- cmip6/{MCM-UA-1-0,GISS-E2-1-G}_historical_tos.nc — nino34_tos for the ts/tos check.
- ersst5.nino.mth.91-20.ascii — NOAA CPC monthly Niño indices (whitespace columns: YR MON NINO1+2 ANOM NINO3 ANOM NINO4 ANOM NINO3.4 ANOM); use the NINO3.4 ANOM column.
- codab/ — boundaries: Chad hdx_tcd_admin_boundaries.geojson.zip!tcd_admin1.geojson (adm1_pcode); Burkina Faso fieldmaps_bfa.shp.zip!bfa_adm1.shp (ADM1_PCODE); Niger hdx_ner_admin_boundaries.geojson.zip!ner_admin0.geojson clipped to south of 17°N. Pcodes in PAP §1.
Python: /workspace/.venv-rm/bin/python (geopandas, xarray, scipy available). Seed as in PAP; your bootstrap intervals need not match exactly, point estimates must.

## Outputs (./out/), exact schemas
1. rep_results.csv — one row per (record, trigger, country, R) with columns: record, trigger, country, R, f, p0, EPR, f_lo, f_hi, n_EPR_gt1, wilcoxon_p, wilcoxon_p_holm. record ∈ {I_CHIRPS_1981-2025 (absolute), I_CHIRPS_2011-2025 (percentile), P_PHYDA_1001-2000, C_CMIP6_ssp245_2041-2070, C_CMIP6_ssp585_2041-2070, C_CMIP6_ssp245_2015-2040, C_CMIP6_ssp585_2015-2040}. For CMIP6 rows f, p0, EPR = medians across the 15 models of the model-level values; f_lo/f_hi may be blank; n_EPR_gt1 = number of models with EPR > 1.
2. rep_cmip6_model_level.csv — model, ssp, period, trigger, country, R, k0, n0, kf, nf, p0, f, EPR, logr.
3. rep_enso_observed.csv — country, R, r, p_two, p_one_neg, spearman, r_1981_2002, r_2003_2025, fisher_z_p, n_elnino, trig_rate_elnino, trig_rate_other, fisher_exact_p, gate_pass.
4. rep_enso_model_r.csv — model, scenario, period, country, r.
5. rep_enso_conditional.csv — country, ssp, status, P_trig_EN_base, P_trig_EN_fut, P_trig_notEN_base, P_trig_notEN_fut, EPR_EN, EPR_notEN.
6. rep_ts_tos_check.csv — model, r_monthly_anom.
7. REPORT.md — every ambiguity in the PAP you met and how you resolved it, plus anything you could not implement. Keep the code in ./replicate_r2.py.
Label all numbers PRELIMINARY. Do not write abstract prose.
