# Blind replication brief — Topic 09 round 4 (Codex)

You are doing an independent, BLIND re-implementation of a pre-registered analysis. Work ONLY inside this directory (the current working directory). Do NOT read, list or open anything outside it (in particular not ../../, ../../codex_r2/, ../../codex_r3/, any r2_*/r3_*/r4_* scripts or CSVs, notes/, LOG.md, STATUS.md). No network access is needed or allowed. Do not send messages, create accounts or contact anyone.

## Spec
./pre_analysis_plan.md. Implement **Amendment 3 (A3.1–A3.6)**. Earlier sections define the trigger functions, AOIs, El Niño processing (§6.2), ENSO-skill weights (A2.4), pool metrics (A2.5) and LE members (A2.3); recompute anything you need from them (you have no earlier outputs). The A3.5 document search is NOT your task: use ./inputs/arc_risk_pool_rows_TCD_BFA_NER.csv, which holds the verified Risk Pools page rows, and apply the A3.5 weight rule. Country = BFA if the programme name contains BURKINA, NER if NIGER, TCD if TCHAD or CHAD. Season = the first 4 digits of season_or_pool.
Topic-03 helper logic (weibull_q, map_threshold, block_vm, aois) is in ./inputs/topic03_partB_return_periods.py; you may reuse it, adapting the paths.

## Inputs (./inputs/)
Same as round 3:
- chirps_jas_aoi_1981_2025.csv (mm/month)
- phyda_ens_pdsi_jja_sahel.nc
- cmip6/{MODEL}_{historical|ssp245|ssp585}.nc (pr mm/day, nino34_ts)
- cmip6_le/{MODEL}_{MEMBER}_{exp}.nc, with r3_le_plan.csv (member list)
- ersst5.nino.mth.91-20.ascii (NINO3.4 ANOM column)
- codab/

New: arc_risk_pool_rows_TCD_BFA_NER.csv.

Python: /workspace/.venv-rm/bin/python. Seed 20261211. Point estimates and counts must match the spec exactly.

## Outputs (./out/), CSV schemas
1. rep4_results_expanding.csv: record, country, R, n_years, f, p0, EPR, n_EPR_gt1, wilcoxon_p, wilcoxon_p_holm.
   - Records: I_CHIRPS_2013-2025; P_PHYDA_1001-2000 (f, p0, EPR = medians over the 100 members of member values); C_CMIP6_{ssp245|ssp585}_{2015-2040|2041-2070} (medians over 15 models).
   - All 5 cells.
2. rep4_cmip6_model_level_expanding.csv: model, ssp, period, country, R, kf, nf, f, p0, EPR.
3. rep4_le_member_level_expanding.csv: model, member, ssp, period, country, R, kf, nf, f, p0, EPR.
4. rep4_le_decomposition_expanding.csv: country, R, ssp, sigma_MM, mm_mean_dF, CanESM5_mean_dF, CanESM5_sigma_int, CanESM5_frac_EPR_gt1, MIROC-ES2L_mean_dF, MIROC-ES2L_sigma_int, MIROC-ES2L_frac_EPR_gt1, sigma_int_pooled, internal_share_raw.
5. rep4_enso_weighted_expanding.csv: country, R, ssp, unweighted_median_EPR, weighted_median_EPR, unweighted_mean_dF, weighted_mean_dF, weighted_frac_EPR_gt1.
6. rep4_pool_summary_expanding.csv: record, stat, n_years, P_N_ge1, P_N_ge2, P_N_eq3, EN, VarN, VR, P_N_ge2_indep, co_TCD-BFA, co_TCD-NER, co_BFA-NER.
   - Records: I_CHIRPS_2013-2025 (stat point); P_PHYDA_1001-2000 (median, member05, member95); C_CMIP6_{ssp}_{period} (mm_median, mm05, mm95).
7. rep4_pool_change_tests_expanding.csv: ssp, metric, median_change, n_models, n_up, n_down, wilcoxon_p.
8. rep4_arc_weight_sets.csv: weight_set, TCD, BFA, NER.
   - weight_set names: W1_YYYY/YY (e.g. W1_2019/20), W2_mean_2014-2026, W3_participation, equal.
9. rep4_pool_weighted.csv: weight_set, record, trigger, stat, EP, SDP, VR_w, P_P_ge05.
   - Records and triggers as A3.5.
   - For P and C, compute the metrics per member or per model, then take the median of each metric (stat member_median / mm_median).
   - CMIP6 1981–2014 record name: C_CMIP6_historical_1981-2014.
10. rep4_elnino_cotrigger.csv: source (obs_1981-2025, obs_1981-2014, CMIP6, LE), trigger, model, member, n_en, P2_EN, P2_not, D (plus fisher_p for obs rows).
    - LE uses each member's historical (paired with ssp245 where available).
11. rep4_elnino_cotrigger_summary.csv: group (CMIP6_15, LE_CanESM5, LE_MIROC-ES2L), trigger, n, median_D, n_D_pos, n_D_ge_obs, pooled_P2_EN, pooled_P2_not.
12. REPORT.md: every ambiguity and how you resolved it. Code in ./replicate_r4.py.

Label all numbers PRELIMINARY. Do not write abstract prose.
