# Topic 09 round 3 — results (PRELIMINARY), 2026-12-11 12:01 Europe/Paris
- **Spec:** PAP Amendment 2 (dated 2026-12-11 11:45 CET, written before any round-3 download or computation) + clarification A2.9.
- **Code:** analysis/r3_analysis.py, r3_delta_diag.py, r3_figure.py.
- **Data:** data/r3_*.csv. **Figure:** figs/r3_per_model_spread.png.
- **Replication:** a blind Codex re-implementation **MATCHES** (analysis/codex_r3/comparison.md).
- **STYLISED payout layer:** unit payout when the seasonal rainfall/PDSI trigger fires. **NOT ARC's WRSI/NDVI model.** All numbers PRELIMINARY.

## 0. Headline rule (A2.0)
ARC's public documents show annual re-parameterisation but do not say whether the baseline is fixed, expanding or rolling (notes/arc_recalibration_evidence.md). So **both trigger forms are co-headlines; neither is primary.**

| Cell (2041–2070) | Absolute (fixed threshold): median EPR, sign | Percentile (trailing 30-y): median EPR, sign |
|---|---|---|
| TCD R4 | SSP2-4.5 0.00 (−, Holm 0.007); SSP5-8.5 0.00 (−, 0.006) | SSP2-4.5 1.42 (+, 0.038); SSP5-8.5 0.94 (− ns) |
| BFA R4 | 0.28 (−, 0.033); 0.14 (−, 0.033) | 1.32 (+ ns after Holm); 1.81 (+ ns) |
| NER R3 | 0.10 (−, 0.006); 0.10 (−, 0.006) | 1.70 (+, 0.025); 1.26 (+ ns) |

These are round-2 numbers, unchanged in round 3 (the delta check below found nothing to fix).

## 1. Delta check (A2.2): passed, no change
- **Code:** analysis/r2_analysis.py, line 118: `thr = weibull_q(x[b], 1/R)`, where x is the model's own JAS AOI series and b is 1981–2014. The threshold is the model's own baseline 1/R quantile (a delta approach), not the CHIRPS threshold.
- **Recomputation:** round 3 recomputes all 600 per-model rows independently; they equal the round-2 values (max diff < 5e-6). Codex reached the same blind (rep3_threshold_audit.csv).
- **Every model's baseline frequency is at design:** p0 = 8/34 = 0.235 (R4) or 11/34 = 0.324 (R3).
- **Why it matters** (data/r3_delta_diag.csv):
  - Model JAS-mean bias vs CHIRPS 1981–2014, median: TCD −51%, BFA −30%, NER −34%. Range −89% to +82%.
  - With CHIRPS thresholds, 9 of 15 models would trigger in ≥ 30 of 34 baseline years and 2 models in ≤ 3. The delta approach avoids this.
- **What drives the absolute EPR:** the projected mean change, not the bias.

  | | r(bias, EPR) across models | r(mean change, EPR) | Spearman (mean change, EPR) |
  |---|---|---|---|
  | All cells | −0.22 to +0.14 | −0.53 to −0.67 | −0.55 to −0.88 |

- **Projected JAS mean change, 2041–2070 vs 1981–2014** (median across models):

  | | SSP2-4.5 | SSP5-8.5 | Models wetter |
  |---|---|---|---|
  | TCD | +49% | +89% | 13–15 of 15 |
  | NER | +29% | +47% | 13–15 of 15 |
  | BFA | +9% | +18% | 12–13 of 15 |

  Caveat: percentage changes are inflated where the model's baseline is strongly dry-biased.
- **Chad's absolute EPR of 0.00 is a real model result, not an artefact of the baseline.** 10 of 15 models give f = 0 for TCD R4 under SSP2-4.5.
- **Per-model EPR table** (primary cells, 2041–2070), in data/r3_per_model_spread.csv:
  - Absolute EPR > 1 occurs in only 5 models (FGOALS-g3, GISS-E2-1-G, IITM-ESM, KACE-1-0-G, MCM-UA-1-0), mostly for BFA. These are mostly models with weak or no projected wetting.
  - IITM-ESM is the only model with TCD R4 EPR > 1 (2.12, SSP2-4.5).
  - Percentile EPR ranges from 0.00 to 5.67 across models.
  - Figure: figs/r3_per_model_spread.png.

## 2. Large ensembles: forced change vs internal variability (A2.3)
- **Members:**
  - CanESM5 r1–r16 (historical, SSP2-4.5, SSP5-8.5).
  - MIROC-ES2L r1–r20 (historical, SSP2-4.5) plus r2–r10 (SSP5-8.5).
- **Quantities:**
  - Δf = f − p0, for 2041–2070.
  - σ_int = SD of Δf across members.
  - σ_MM = SD of Δf across the 15 round-2 models.
  - Internal share = pooled σ_int² / σ_MM².
- **Source:** data/r3_le_decomposition.csv.

| Cell | Trigger | SSP | σ_MM | CanESM5 mean Δf (σ_int; % members EPR>1) | MIROC-ES2L mean Δf (σ_int; % EPR>1) | Internal share |
|---|---|---|---|---|---|---|
| TCD R4 | abs | 245 | 0.133 | −0.229 (0.013; 0%) | −0.180 (0.041; 0%) | 0.05 |
| TCD R4 | abs | 585 | 0.055 | −0.235 (0.000; 0%) | −0.209 (0.028; 0%) | 0.13 |
| BFA R4 | abs | 245 | 0.126 | −0.231 (0.011; 0%) | −0.075 (0.089; 10%) | 0.25 |
| BFA R4 | abs | 585 | 0.194 | −0.235 (0.000; 0%) | −0.117 (0.073; 0%) | 0.07 |
| NER R3 | abs | 245 | 0.093 | −0.324 (0.000; 0%) | −0.192 (0.081; 0%) | 0.38 |
| NER R3 | abs | 585 | 0.080 | −0.324 (0.000; 0%) | −0.216 (0.062; 0%) | 0.30 |
| TCD R4 | pct | 245 | 0.096 | −0.004 (0.068; 44%) | +0.074 (0.059; 85%) | 0.44 |
| TCD R4 | pct | 585 | 0.080 | −0.073 (0.061; 6%) | +0.017 (0.096; 56%) | 1.01 |
| BFA R4 | pct | 245 | 0.099 | +0.040 (0.057; 69%) | +0.042 (0.070; 70%) | 0.42 |
| BFA R4 | pct | 585 | 0.173 | +0.027 (0.069; 56%) | +0.012 (0.093; 44%) | 0.23 |
| NER R3 | pct | 245 | 0.100 | +0.059 (0.090; 81%) | +0.079 (0.092; 85%) | 0.83 |
| NER R3 | pct | 585 | 0.111 | −0.029 (0.061; 44%) | +0.050 (0.053; 78%) | 0.26 |

**Reading:**
- **Absolute trigger:** the change is forced. In both large ensembles every member is overpriced (EPR < 1), except 2 of 20 MIROC-ES2L members for BFA under SSP2-4.5. Internal variability explains only 5–38% of the inter-model variance; the rest is model difference, mainly in the magnitude of wetting.
- **Percentile trigger:** σ_int (0.05–0.10) is about the size of binomial sampling noise for 30-year counts (≈ 0.08–0.10). Internal variability explains 23–100% of the inter-model spread.
  - Single-model percentile changes are largely indistinguishable from internal variability.
  - The SSP2-4.5 "+" relies on sign consistency across models and members (MIROC-ES2L 70–85% of members > 1; CanESM5 44–81%). It is weaker in CanESM5 for TCD.
- **The round-2 MIROC-ES2L member (r2i1p1f2) sits in the tails of its own large ensemble:**

  | Trigger | Rank, my definition | Rank, Codex definition |
  |---|---|---|
  | Absolute | 2.5–22 | up to 33 |
  | Percentile | 62–95 | up to 100 |

  So round-2 single-member results for that model overstate both signs somewhat.

## 3. ENSO-skill weighting, sensitivity only (A2.4)
- **Observed r** (JAS Niño-3.4 ANOM vs CHIRPS AOI, 1981–2014): TCD −0.33, BFA −0.33, NER −0.33. Over 1981–2025, BFA was only −0.19.
- **Weights:** Fisher-z kernel with σ² = 2/31. The effective number of models is 8.7–10.2 of 15, so the weighting is mild because the sampling uncertainty of r over 34 years is wide.
- **Highest-weight models:** MCM-UA-1-0, HadGEM3-GC31-LL, MPI-ESM1-2-LR, IPSL-CM6A-LR, FIO-ESM-2-0.

| Cell | Trigger | SSP2-4.5: median EPR, unweighted → weighted | SSP5-8.5: unweighted → weighted |
|---|---|---|---|
| TCD R4 | abs | 0.00 → 0.00 | 0.00 → 0.00 |
| BFA R4 | abs | 0.28 → 0.28 | 0.14 → 0.14 |
| NER R3 | abs | 0.10 → 0.10 | 0.10 → 0.00 |
| TCD R4 | pct | 1.42 → 1.42 | **0.94 → 1.36 (sign flips to +)** |
| BFA R4 | pct | 1.32 → 1.59 | 1.81 → 1.81 |
| NER R3 | pct | 1.70 → 2.08 | **1.26 → 0.94 (sign flips to −)** |

- **Weighted share of models with percentile EPR > 1:**
  - SSP2-4.5: TCD 0.94, BFA 0.81, NER 0.80.
  - SSP5-8.5: TCD 0.56, BFA 0.66, NER 0.44.
- **Reading:**
  - Absolute signs are robust to weighting.
  - Percentile SSP2-4.5 signs are robust and slightly stronger.
  - Percentile SSP5-8.5 signs are **not robust**: they were already non-significant.
  - BFA failed the round-2 gate (1981–2025); it is computed here but flagged.
- **Data:** data/r3_enso_weights.csv, data/r3_enso_weighted.csv.

## 4. Pool-level co-triggering (A2.5)
- **Stylised pool:** unit payout per triggering country, so pool payout N = 0–3.
- **VR** = Var(N) / Σ Var(country indicators). VR = 1 under independence.

| Record | P(N≥1) | P(N≥2) [interval] | P(N≥2) if independent | P(N=3) | E[N] | Var(N) | VR [interval] |
|---|---|---|---|---|---|---|---|
| Instrumental 1981–2025 (abs) | 0.44 | 0.22 [0.11, 0.33] | 0.18 | 0.16 | 0.82 | 1.21 | 2.05 [1.60, 2.29] |
| — El Niño years (n=9) | 0.67 | 0.44 | 0.47 | 0.33 | 1.44 | 1.58 | 2.21 |
| — other years (n=36) | 0.39 | 0.17 | 0.12 | 0.11 | 0.67 | 1.00 | 1.95 |
| PHYDA 1001–2000 abs (member median [5–95]) | 0.55 | 0.36 [0.23, 0.51] | 0.27 | 0.13 | 1.05 | 1.21 | 2.01 [1.92, 2.10] |
| PHYDA percentile | 0.41 | 0.30 [0.29, 0.31] | 0.21 | 0.17 | 0.88 | 1.40 | 2.26 [2.25, 2.28] |
| CMIP6 1981–2014 abs (model median [5–95]) | 0.44 | 0.24 [0.19, 0.29] | 0.17 | 0.12 | 0.79 | 1.11 | 1.91 [1.40, 2.35] |
| CMIP6 SSP2-4.5 2041–70 abs | 0.13 | 0.03 [0.00, 0.20] | 0.01 | 0.00 | 0.20 | 0.23 | 1.32 [1.00, 1.93] |
| CMIP6 SSP5-8.5 2041–70 abs | 0.07 | 0.03 [0.00, 0.18] | 0.00 | 0.00 | 0.10 | 0.16 | 1.47 [0.97, 2.01] |
| CMIP6 1981–2014 pct | 0.29 | 0.15 [0.08, 0.27] | 0.07 | 0.06 | 0.50 | 0.81 | 1.88 [1.28, 2.30] |
| CMIP6 SSP2-4.5 2041–70 pct | 0.40 | 0.27 [0.11, 0.34] | 0.17 | 0.10 | 0.80 | 1.03 | 1.71 [1.14, 2.38] |
| CMIP6 SSP5-8.5 2041–70 pct | 0.37 | 0.17 [0.06, 0.37] | 0.11 | 0.07 | 0.63 | 0.80 | 1.71 [1.27, 2.25] |

**Pairwise lift**, P(A∧B) / (P(A)·P(B)):
- Instrumental: TCD–BFA 2.6, TCD–NER 2.5, BFA–NER 2.2.
- PHYDA (absolute): 2.4, 1.8, 1.9.
- CMIP6 baseline (absolute): 2.1, 2.3, 2.3.

**Change future − baseline** (Wilcoxon across 15 models, descriptive; data/r3_pool_cmip6_change_tests.csv):

| Trigger | SSP | Change in P(N≥2) | Change in VR |
|---|---|---|---|
| Absolute | 245 | median −0.17; 14/15 down; p 0.002 | −0.60; p 0.003 |
| Absolute | 585 | −0.23; 14/15 down; p 0.001 | −0.32; p 0.021 |
| Percentile | 245 | +0.10; 11/15 up; p 0.008 | ns (p 0.52) |
| Percentile | 585 | +0.05; p 0.33 | ns (p 0.19) |

**ENSO and pooling** (CMIP6, pooled model-years):
- **Baseline, absolute trigger:** P(N≥2) is 0.22 in El Niño years vs 0.25 otherwise. The models do not show the observed El Niño co-triggering.
- **2041–2070, percentile trigger:** El Niño 0.33 vs 0.21 (SSP2-4.5) and 0.25 vs 0.17 (SSP5-8.5).

**Reading for pool-level payout variance under the stylised contract:**
1. In every record (instrumental, paleo, model baseline), co-triggering roughly **doubles** the pool payout variance relative to independence (VR ≈ 1.9–2.3). P(≥2 countries) is also above the independence value. Diversification across these three Sahel countries is about half of what independent pricing would assume.
2. In the observed record, El Niño years concentrate joint payouts: P(all three) is 0.33 vs 0.11 (n = 9 El Niño years; descriptive, not tested).
3. **Absolute trigger, future:** the expected pool payout and its variance both collapse (E[N] 0.79 → 0.10–0.20). Pool-level overpricing therefore compounds the country-level sign.
4. **Percentile trigger, SSP2-4.5:** E[N] rises from 0.50 to 0.80 and P(N≥2) from 0.15 to 0.27, while VR stays about 1.7–1.9. The relative co-triggering structure is roughly unchanged, while the absolute frequency of joint payouts rises.
5. PHYDA paleo co-triggering (P(N≥2) 0.36 absolute) is higher than instrumental (0.22), but the member interval [0.23, 0.51] includes it.

## 5. Caveats
- The stylised seasonal-total trigger is not WRSI/NDVI, and basis risk is on HOLD. The pool contract (equal unit cover per country) is not ARC's actual portfolio.
- Large ensembles cover only 2 models, and CanESM5 is a strong-wetting, high-sensitivity model. The MIROC-ES2L SSP5-8.5 ensemble has 9 members. The internal share uses SD ratios from small samples (σ_MM from 15 models).
- ENSO weighting rests on 34-year correlations with wide sampling error, and the model r uses detrended Niño-3.4 against undetrended rainfall (as in §6).
- The model El Niño threshold of +0.5 on detrended per-period anomalies is not identical to the observed ONI-type definition.
- CMIP6 pool change tests are descriptive and outside the Holm family.
- The instrumental El Niño subset has n = 9.
- The PHYDA pool uses JJA PDSI, not JAS rain, and BFA covers 2 cells.
- Mean-change percentages are inflated in strongly dry-biased models.
- Total topic-09 transfer is now about 10.9 GB (round 2 ≈ 6.2 GB, round 3 ≈ 4.7 GB). Both rounds were logged before download.

## 6. Open questions (for the supervisor)
1. **Expanding-window trigger:** ARC re-parameterises annually on a satellite record starting in 1983. That suggests an *expanding-window* form (between fixed and trailing-30). Pre-declare and compute it as a third trigger form?
2. **Model choice for the absolute sign:** the absolute-trigger sign is model-forced, but its magnitude depends on the wetting spread, so model choice matters. Consider weighting by performance on the Sahel JAS trend or by mean bias (not done; would need a new amendment).
3. **Pool calibration:** country cover is not equal in practice. Use real ARC pool weights if a public source exists (desk search only; no ARC contact).
4. **El Niño co-triggering:** it is visible in observations but not in model baselines. A model-fidelity screen on co-triggering could be added.
