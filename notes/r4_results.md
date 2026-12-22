# Topic 09 round 4 — results (PRELIMINARY), 2026-12-11 12:19 Europe/Paris
- **Spec:** PAP Amendment 3, dated 2026-12-11 12:04 CET, written before any round-4 run.
- **Code:** analysis/r4_analysis.py.
- **Data:** data/r4_*.csv.
- **Replication:** blind Codex MATCH (analysis/codex_r4/comparison.md).
- **Labels:** STYLISED payout layer, NOT ARC WRSI/NDVI. All numbers PRELIMINARY.
- **Expanding-window trigger** = "closest reading of ARC practice (inference, not documented)". Basis: ARV Technical Note p.10 (parameters "revisited … before each insurance renewal date") and p.12 (record "going back to 1983"; "over 30 year historical record").
- **Definition** (A3.1): start 1983 (PHYDA 971); minimum 30 years; re-priced each year on years S…t−1; p0 = mean annual in-sample frequency.

## 1. Expanding-window results (primary cells)

| Cell | Record | f | p0 | EPR [interval] | Sign | Notes |
|---|---|---|---|---|---|---|
| TCD R4 | Instrumental 2013–2025 | 0/13 | 0.239 | 0.00 (f CP 0–0.21) | − | underpowered |
| BFA R4 | Instrumental 2013–2025 | 0/13 | 0.239 | 0.00 | − | underpowered |
| NER R3 | Instrumental 2013–2025 | 1/13 | 0.325 | 0.24 (f CP 0.004–0.32) | − | underpowered |
| TCD R4 | PHYDA 1001–2000 | 0.278 | 0.249 | 1.12 [0.79, 1.52] | + | 72/100 members > 1 |
| BFA R4 | PHYDA | 0.294 | 0.249 | 1.18 [0.80, 1.55] | + | 86/100 |
| NER R3 | PHYDA | 0.354 | 0.332 | 1.07 [0.77, 1.42] | + | 66/100 |
| TCD R4 | CMIP6 SSP2-4.5 2041–70 | 0.067 | 0.245 | 0.27 [0.10, 1.19] | − | 1/15 > 1; Holm p 0.007 |
| TCD R4 | CMIP6 SSP5-8.5 2041–70 | 0.067 | 0.245 | 0.27 [0.00, 0.72] | − | 0/15; Holm p 0.004 |
| BFA R4 | CMIP6 SSP2-4.5 | 0.133 | 0.245 | 0.55 [0.00, 0.95] | − | 0/15; Holm p 0.051 (ns) |
| BFA R4 | CMIP6 SSP5-8.5 | 0.133 | 0.245 | 0.55 [0.00, 1.94] | − | 3/15; Holm p 0.051 (ns) |
| NER R3 | CMIP6 SSP2-4.5 | 0.167 | 0.329 | 0.51 [0.07, 0.99] | − | 1/15; Holm p 0.006 |
| NER R3 | CMIP6 SSP5-8.5 | 0.133 | 0.329 | 0.41 [0.07, 0.83] | − | 1/15; Holm p 0.004 |

- **Intervals:** PHYDA = 5–95% across members. CMIP6 = 5–95% inter-model range. Holm family = 6 tests (A3.1).
- **CMIP6, 2015–2040:** also − in all primary cells. Median EPR 0.32–0.48 (SSP2-4.5) and 0.16–0.35 (SSP5-8.5).
- **Secondary cells:** TCD R5 2041–70 EPR 0.34 / 0.17; BFA R10 0.36 / 0.36. PHYDA TCD R5 1.20, BFA R10 1.58 [1.01, 2.25].
- **Incidence per unit cover, 2041–70:** Δ = −0.11 to −0.20 (payers overpay). At s = 0.26, sovereign −0.03 to −0.05 and donors −0.08 to −0.15.
- **PHYDA caveat:** an expanding-window plug-in quantile gives an out-of-sample firing rate above the in-sample rate even in a stationary series, because of threshold estimation error. Part of the PHYDA EPR > 1 may be that effect plus low-frequency persistence. Not separated.

## 2. ENSO-skill weighting on the expanding trigger (sensitivity only)

| Cell | SSP2-4.5 median EPR, unweighted → weighted | SSP5-8.5 |
|---|---|---|
| TCD R4 | 0.27 → 0.27 | 0.27 → 0.27 |
| BFA R4 (gate failed) | 0.55 → 0.41 | 0.55 → 0.41 |
| NER R3 | 0.51 → 0.51 | 0.41 → 0.20 |

Signs are unchanged (all −).

## 3. Large ensembles, expanding trigger (2041–70)

| Cell | SSP | σ_MM | CanESM5 mean Δf (σ_int; % EPR > 1) | MIROC-ES2L mean Δf (σ_int; % EPR > 1) | Internal share |
|---|---|---|---|---|---|
| TCD R4 | 245 | 0.118 | −0.220 (0.031; 0%) | −0.138 (0.054; 0%) | 0.14 |
| TCD R4 | 585 | 0.060 | −0.242 (0.008; 0%) | −0.152 (0.052; 0%) | 0.39 |
| BFA R4 | 245 | 0.092 | −0.224 (0.040; 0%) | −0.035 (0.078; 35%) | 0.45 |
| BFA R4 | 585 | 0.172 | −0.236 (0.015; 0%) | −0.074 (0.063; 11%) | 0.07 |
| NER R3 | 245 | 0.125 | −0.316 (0.017; 0%) | −0.119 (0.088; 5%) | 0.26 |
| NER R3 | 585 | 0.099 | −0.329 (0.000; 0%) | −0.173 (0.047; 0%) | 0.11 |

Source: data/r4_le_decomposition_expanding.csv.

## 4. Pool metrics, expanding trigger (equal weights)

| Record | P(N≥2) | P(N≥2) if independent | E[N] | VR |
|---|---|---|---|---|
| Instrumental 2013–2025 | 0.00 | 0.00 | 0.08 | 1.00 (1 event in 13 y; uninformative) |
| PHYDA (member median [5–95]) | 0.32 [0.23, 0.42] | 0.22 | 0.92 | 2.25 [2.17, 2.31] |
| CMIP6 SSP2-4.5 2015–40 / 2041–70 (model median) | 0.08 / 0.10 | 0.03 / 0.05 | 0.31 / 0.40 | 1.66 / 1.43 |
| CMIP6 SSP5-8.5 2015–40 / 2041–70 | 0.08 / 0.07 | 0.02 / 0.02 | 0.27 / 0.23 | 1.54 / 1.62 |

Change from 2015–40 to 2041–70: no significant change in P(N≥2) or VR (Wilcoxon p 0.19–0.98).

## 5. ARC coverage weights (notes/arc_pool_weights_evidence.md)
- **Found (V):** country-by-season coverage on the ARC Risk Pools page (14/15–26/27).
- **Not found:** public per-country premiums and attachment points.
- **Weight sets:**
  - W1: seven seasons with ≥ 2 countries.
  - W2: mean coverage, TCD 0.054 / BFA 0.363 / NER 0.582.
  - W3: participation, 0.174 / 0.435 / 0.391.
- **Weighted VR_w** (variance of coverage-weighted pool payout relative to independence):

| Record / trigger | Equal | W2 mean coverage | W3 participation | W1 range over 7 seasons |
|---|---|---|---|---|
| Instrumental 1981–2025, absolute | 2.05 | 1.52 | 1.85 | 1.26 (2016/17) – 1.97 (2026/27) |
| PHYDA absolute | 2.01 | 1.43 | 1.83 | 1.19 – 1.96 |
| CMIP6 1981–2014 absolute | 1.91 | 1.56 | 1.87 | 1.28 – 1.91 |
| CMIP6 1981–2014 percentile | 1.88 | 1.56 | 1.81 | 1.28 – 1.89 |
| CMIP6 SSP2-4.5 2041–70 absolute | 1.32 | 1.25 | 1.29 | 1.15 – 1.29 |
| CMIP6 SSP2-4.5 2041–70 percentile | 1.71 | 1.44 | 1.62 | 1.25 – 1.68 |
| CMIP6 SSP2-4.5 2041–70 expanding | 1.43 | 1.21 | 1.44 | 1.09 – 1.46 |

- **Expected payout:** E[P] as a share of total cover is barely changed by weighting (instrumental absolute 0.27–0.31). Under weighting, VR falls when one country dominates the cover (Niger 75% in 2016/17).
- **Reading:** with actual coverage mixes, co-triggering still raises pool payout variance above independence (VR_w 1.2–2.0 in baseline records). It is smallest when cover is concentrated in Niger and largest in balanced years (2022/23, 2026/27). All data in data/r4_pool_weighted.csv.

## 6. El Niño co-triggering fidelity (A3.6)
- **Observed** (absolute trigger, 1981–2025): P(N≥2 | El Niño) 0.444 vs 0.167 otherwise. D_obs = +0.278 (n El Niño = 9; Fisher p 0.093). Over 1981–2014: 0.571 vs 0.222 (n = 7; p 0.157).
- **15 CMIP6 baselines** (1981–2014, absolute):
  - Median D −0.008; D > 0 in 7/15; D ≥ D_obs in 2/15 (NESM3 0.31, FIO-ESM-2-0 0.36).
  - Pooled: 0.224 vs 0.247.
  - Percentile trigger: median D −0.025, 7/15 > 0, 1/15 ≥ D_obs.
- **Large ensembles** (one 34-year realisation per member, absolute):
  - CanESM5: median D −0.013 (SD 0.18); 1/16 members ≥ D_obs.
  - MIROC-ES2L: median D +0.022 (SD 0.15); 1/20 ≥ D_obs.
- **Pre-declared reading (A3.6):** fewer than half the models have D > 0 and the median D is below D_obs/2, so the models **do not reproduce observed El Niño co-triggering**.
- **What it means for the future P(≥2) figures:**
  1. Future El Niño-conditional P(N≥2) from these models are model properties only, not trustworthy as projections.
  2. Unconditional future P(N≥2) and VR from the models lack an observed co-triggering source. If the observed effect is real, model joint-payout probabilities are biased low, most in El Niño years. That matters more as the models project a stronger ENSO–Sahel link by 2041–70 (round 2).
  3. The observed effect is itself weak (n = 9, p 0.09). Member spread (SD of D ≈ 0.15–0.18) shows one 34-year record can produce D ≈ 0.3 by chance in about 5% of members, so the observed value is unusual for these models but not proof of a model error.

## 7. Caveats
- The expanding form is an inference; ARC's actual pricing rule is not public.
- The instrumental expanding evaluation covers only 13 years.
- Weights use the coverage amounts listed on the Risk Pools page. It has data-quality issues: possible duplicate 2019/20 rows and unreconciled payouts.
- Replica WFP policies were counted as country cover.
- Premiums and attachment points were not found, so the pool remains stylised (unit payout per triggered country × weight).
- The El Niño check uses a +0.5 °C threshold on detrended model anomalies, not identical to the observed index definition.
