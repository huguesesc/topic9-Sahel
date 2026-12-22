# Blind replication brief — Topic 09 round 3 (Codex)

You are doing an independent, BLIND re-implementation of a pre-registered analysis. Work ONLY inside this directory (the current working directory). Do NOT read, list or open anything outside it (in particular not ../../, ../../codex_r2/, any r2_*/r3_* scripts or CSVs, notes/, LOG.md, STATUS.md elsewhere on the machine). No network access is needed or allowed. Do not send messages, create accounts or contact anyone.

## Spec
./pre_analysis_plan.md: §§1–9 (round 2), Amendment 1 and **Amendment 2 (round 3)**. Implement **Amendment 2 (A2.2–A2.5)**. Where Amendment 2 refers to "round-2" quantities (per-model p0, f, EPR, model ENSO r, etc.), recompute them yourself from §§3–6 — you do not have any round-2 outputs. A2.1 (document review) is NOT part of your task. For A2.2, the "confirm in code" step means: implement the CMIP6 absolute trigger exactly as §3a "C" says and report the per-model table.
The topic-03 helper logic cited (weibull_q, map_threshold, block_vm, aois) is in ./inputs/topic03_partB_return_periods.py; you may read and reuse it. Its paths assume another layout; adapt to ./inputs/.

## Inputs (./inputs/)
- chirps_jas_aoi_1981_2025.csv — CHIRPS JAS AOI means, index = year, columns TCD, BFA, NER (ignore MLI). **Units: mm/month** (JAS average of monthly totals).
- phyda_ens_pdsi_jja_sahel.nc — PHYDA JJA PDSI, pdsi(member=100, time=1..2000, lat, lon). Some ocean cells NaN (weight-0 cells only).
- cmip6/{MODEL}_{historical|ssp245|ssp585}.nc — the 15 round-2 models (PAP §2): pr (**mm/day**, monthly, Sahel box) and nino34_ts (monthly Niño-3.4 area mean of ts). historical 1950–2014; ssp 2015–2070.
- cmip6_le/{MODEL}_{MEMBER}_{historical|ssp245|ssp585}.nc — large-ensemble members of A2.3, same format. Member list: r3_le_plan.csv (columns model, member, exp; ignore size columns).
- ersst5.nino.mth.91-20.ascii — NOAA CPC monthly Niño indices (YR MON NINO1+2 ANOM NINO3 ANOM NINO4 ANOM NINO3.4 ANOM); use the NINO3.4 ANOM column.
- codab/ — boundaries (Chad tcd_admin1 in hdx_tcd_admin_boundaries.geojson.zip; Burkina Faso bfa_adm1.shp in fieldmaps_bfa.shp.zip; Niger ner_admin0 in hdx_ner_admin_boundaries.geojson.zip, clipped south of 17°N). Pcodes in PAP §1.
Python: /workspace/.venv-rm/bin/python. Seed 20261211. Bootstrap intervals need not match exactly; point estimates and counts must.

## Outputs (./out/), exact schemas (CSV)
1. rep3_per_model_spread.csv — model, ssp, period (2041-2070, 2015-2040), trigger, country, R (all 5 cells), k0, n0, kf, nf, p0, f, EPR, mean_bias_pct (model 1981–2014 JAS AOI mean vs CHIRPS 1981–2014 mean, in consistent units), mean_change_pct (period mean vs model 1981–2014 mean).
2. rep3_le_member_level.csv — model, member, ssp, period, trigger, country, R, k0, n0, kf, nf, p0, f, EPR.
3. rep3_le_decomposition.csv — one row per primary cell × trigger × ssp (2041-2070): country, R, trigger, ssp, sigma_MM, mm_mean_dF, then for L in {CanESM5, MIROC-ES2L}: L_n, L_mean_dF, L_sigma_int, L_SNR, L_frac_EPR_gt1, L_frac_EPR_lt1; sigma_int_pooled, internal_share_raw, MIROC_r2_rank_pct.
4. rep3_enso_weights.csv — country, model, r_model, r_obs_1981_2014, weight, n_eff.
5. rep3_enso_weighted.csv — country, R, trigger, ssp, unweighted_median_EPR, weighted_median_EPR, unweighted_mean_dF, weighted_mean_dF, weighted_frac_EPR_gt1.
6. rep3_pool_summary.csv — record, trigger, subset, stat, n_years, P_N_ge1, P_N_ge2, P_N_eq3, EN, VarN, VR, P_N_ge2_indep, co_TCD-BFA, co_TCD-NER, co_BFA-NER, lift_TCD-BFA, lift_TCD-NER, lift_BFA-NER. Use record names I_CHIRPS_1981-2025; P_PHYDA_1001-2000; C_CMIP6_historical_1981-2014, C_CMIP6_ssp245_2041-2070, C_CMIP6_ssp585_2041-2070; stat ∈ {point, boot05, boot95} (I), {median, member05, member95} (P), {mm_median, mm05, mm95} (C, subset all), pooled_models (C, subset ElNino/notElNino). subset ∈ {all, ElNino, notElNino}.
7. rep3_pool_cmip6_model_level.csv — model, trigger, scenario, period, and the metrics above.
8. rep3_pool_cmip6_change_tests.csv — trigger, ssp, metric (P_N_ge2, VR), median_change, n_models, n_up, n_down, wilcoxon_p.
9. REPORT.md — every ambiguity met and how resolved; anything not implemented. Code in ./replicate_r3.py.
Label all numbers PRELIMINARY. Do not write abstract prose.
