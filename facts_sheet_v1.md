# Topic 09 — facts sheet v1 (rounds 1–4) — 2026-12-11 12:21 Europe/Paris
**All computed numbers are PRELIMINARY.** The payout layer is **STYLISED** (unit payout when a seasonal rainfall/PDSI trigger fires), **NOT ARC's WRSI/NDVI model**. Terse facts only; no abstract text (EGU AI-text rule).

Folder: /workspace/research-map/topics/09_parametric-nonstationarity/

## A. Scope and design
- **Areas (from topic 03):**
  - TCD: admin1 TCD07/06/19/01/17.
  - BFA: admin1 BF46/54/49/56.
  - NER: admin0, south of 17°N.
- **Hazard:** JAS rainfall (CHIRPS; CMIP6 pr) and JJA PDSI (PHYDA). Sahel drought only; no CCRIF arm.
- **Design return periods:** TCD 4 (and 5), BFA 4 (and 10), NER 3. Primary cells: TCD R4, BFA R4, NER R3.
- **EPR** = f / p0: evaluation-window frequency over the frequency priced at calibration. ">1" = underpriced (+); "<1" = overpriced (−).
- **Three trigger forms, side by side, none primary:**
  - absolute (fixed baseline threshold);
  - rolling-30 percentile;
  - expanding window from 1983, re-priced annually: **"closest reading of ARC practice (inference, not documented)"**.
- **PAP:** notes/pre_analysis_plan.md. Each part was written before the runs it governs.

| Part | Dated (CET, 2026-12-11) |
|---|---|
| PAP | 11:25 |
| Amendment 1 | 11:41 |
| Amendment 2 | 11:45 |
| Clarifications A2.9–A2.10 | 12:00 |
| Amendment 3 | 12:04 |

## B. Literature (round 1; codes in notes/lit_scan.md)
Codes: V1 = DOI resolves and metadata match; V2 = page and abstract read; V3 = relevant passage read.

| Item | Source | Status |
|---|---|---|
| 42 CMIP6 models, SSP5-8.5: Sahel extreme dry seasons 4.3 → 6.9 per 100 y; stronger ENSO impact | Yang et al. 2025, Nat. Commun., https://doi.org/10.1038/s41467-025-67885-0 | V3 |
| West–east split: wetter centre/east, drier west by mid-century | Wane et al. 2025, Sci. Adv., https://doi.org/10.1126/sciadv.adu5415 | V3 |
| CMIP5/6 "grossly underestimate" low-frequency Sahel variability | Herman & Biasutti 2023, Clim. Dyn., https://doi.org/10.1007/s00382-023-06755-1 | V2 |
| Vulnerable countries pay 26–29% of ARC premium since 2020 subsidies | Bertram & Scott 2024, CDP/UNDP IRFF, https://irff.undp.org/sites/default/files/2024/Nov/rethinking-premium-support.pdf | V3 |
| Index insurance and historical-data models under climate change (opinion) | Mazviona & Sølvsten 2025, Front. Clim., https://doi.org/10.3389/fclim.2025.1649540 | V2 |
| Non-stationary pricing back-test, Colombia (not peer reviewed) | Serrano 2026, Zenodo, https://doi.org/10.5281/zenodo.24717305 | V2 |
| CMIP5 Sahel index-insurance precedent (pre-2022) | Siebert 2016, Clim. Change, https://doi.org/10.1007/s10584-015-1508-x | V1 |
| PHYDA | Steiger et al. 2018, Sci. Data, https://doi.org/10.1038/sdata.2018.86 | V1 |

**Gap found by our queries:** no 2022–2026 study running instrumental, paleo and CMIP6 frequencies through ARC-style triggers for TCD/BFA/NER.

## C. ARC practice (public documents only; notes/arc_recalibration_evidence.md; all V = fetched and read)
- **Recalibration timing:** "The process of ARV customisation, validation and risk transfer parameter setting is revisited by each country, to the extent necessary, before each insurance renewal date." (ARV Technical Note p.10, https://africariskview.org/Content/Technical-Note_en.pdf)
- **Record length:** "consistent historical values going back to 1983"; "an over 30 year historical record" (ARV Technical Note p.12).
- **Customisation updates:** "Trends and shifts in the farmers' behaviour and other inputs are incorporated as much as possible in the next year's customisation" (CRC terms of reference 2018, p.4, https://www.arc.int/sites/default/files/2021-09/ARV_CRC_TORs_EN.pdf).
- **Attachment points:** "All the policies that have been taken out through ARC have had 1 in 5 year, or lower, attachment points." (OPM 2017 p.47, https://www.opml.co.uk/sites/default/files/migrated_bolt_files/arc-evaluation-report.pdf)
- **Climate change:** "internal discussions on the reliability of ARV historical data in light of more rapid climate change" (OPM 2017 p.40).
- **XCF only:** "a baseline period of 30 years is suggested" (XCF brief p.10, https://www.arc.int/sites/default/files/2021-09/XCF-Policy-Brief-Summary.pdf).
- **Not established:** whether the baseline rule is fixed, expanding or rolling.
- **Not found publicly:** per-country premiums and attachment points for TCD/BFA/NER.

## D. Instrumental record (CHIRPS 1981–2025)

| Cell | Absolute: k/45, f [90% CP] | Rolling-30, 2011–25 (15 y) | Expanding, 2013–25 (13 y) |
|---|---|---|---|
| TCD R4 | 11/45, 0.244 [0.144, 0.372] | 0/15, EPR 0.00 | 0/13, EPR 0.00 |
| BFA R4 | 11/45, 0.244 [0.144, 0.372] | 0/15, EPR 0.00 | 0/13, EPR 0.00 |
| NER R3 | 15/45, 0.333 [0.218, 0.466] | 1/15, EPR 0.20 | 1/13, EPR 0.24 |

The recent-window checks (rolling-30 and expanding) are underpowered.

## E. Paleo (PHYDA 1001–2000, 100 real members)

| Cell | Absolute: EPR (f [5–95%]) | Rolling-30: EPR (f [5–95%]) | Expanding: EPR [5–95%] |
|---|---|---|---|
| TCD R4 | 1.49 (0.364 [0.120, 0.646]) | 1.06 (0.266 [0.256, 0.275]) | 1.12 [0.79, 1.52] |
| BFA R4 | 0.62 (0.150 [0.025, 0.394]) | 1.10 (0.274 [0.267, 0.281]) | 1.18 [0.80, 1.55] |
| NER R3 | 1.58 (0.527 [0.281, 0.803]) | 1.02 (0.341 [0.334, 0.347]) | 1.07 [0.77, 1.42] |

- **Absolute:** every interval contains p0, so paleo is not distinguishable from the instrumental record.
- **Expanding:** EPR > 1 may partly reflect threshold-estimation error, which exists even without any climate change.
- **Rolling-30 p0 ambiguity:** with k/45 instead of 1/R (A1.1), TCD is 1.09 and BFA 1.12.

## F. CMIP6 (15 models, one per institution; 2041–2070 vs 1981–2014)
Each cell: median EPR [5–95% inter-model range]; models with EPR > 1; Holm p.

| Cell | SSP | Absolute | Rolling-30 percentile | Expanding (inference) |
|---|---|---|---|---|
| TCD R4 | 2-4.5 | 0.00 [0, 1.13]; 1/15; 0.007 (−) | 1.42 [0.73, 3.34]; 12/15; 0.038 (+) | 0.27 [0.10, 1.19]; 1/15; 0.007 (−) |
| TCD R4 | 5-8.5 | 0.00 [0, 0.61]; 0/15; 0.006 (−) | 0.94 [0.34, 2.27]; 7/15; 0.65 (− ns) | 0.27 [0, 0.72]; 0/15; 0.004 (−) |
| BFA R4 | 2-4.5 | 0.28 [0, 1.30]; 3/15; 0.033 (−) | 1.32 [0.70, 2.98]; 12/15; 0.068 (+ ns) | 0.55 [0, 0.95]; 0/15; 0.051 (− ns) |
| BFA R4 | 5-8.5 | 0.14 [0, 1.83]; 3/15; 0.033 (−) | 1.81 [0.36, 3.68]; 10/15; 0.52 (+ ns) | 0.55 [0, 1.94]; 3/15; 0.051 (− ns) |
| NER R3 | 2-4.5 | 0.10 [0, 0.78]; 0/15; 0.006 (−) | 1.70 [0.86, 2.79]; 12/15; 0.025 (+) | 0.51 [0.07, 0.99]; 1/15; 0.006 (−) |
| NER R3 | 5-8.5 | 0.10 [0, 0.62]; 0/15; 0.006 (−) | 1.26 [0.61, 2.49]; 8/15; 0.52 (+ ns) | 0.41 [0.07, 0.83]; 1/15; 0.004 (−) |

- **Holm families:** absolute and rolling-30 share one 12-test family; expanding has its own 6-test family.
- **Rolling-30 baseline:** model p0 median is 0.15–0.18, below the nominal 0.25/0.33, because 1981–2014 was a recovery period.
- **Delta check (round 3):** the absolute threshold is each model's own 1981–2014 quantile, not the CHIRPS threshold.
  - Model mean bias: median −30% to −51%, range −89% to +82%.
  - With CHIRPS thresholds, 9/15 models would trigger in ≥ 30 of 34 years.
  - EPR tracks mean change, r −0.53 to −0.67, not bias, r −0.22 to +0.14.
- **Projected JAS mean change** (median, SSP2-4.5 / SSP5-8.5): TCD +49% / +89%, NER +29% / +47%, BFA +9% / +18%.
- **Chad:** TCD R4 absolute under SSP2-4.5 has f = 0 in 10/15 models.

## G. Forced change vs internal variability (large ensembles)
Members: CanESM5 16; MIROC-ES2L 20 (SSP2-4.5) and 9 (SSP5-8.5). Primary cells, 2041–70.

| Trigger | Internal share (σ_int² ÷ σ_MM²) | CanESM5 members with EPR > 1 | MIROC-ES2L members with EPR > 1 |
|---|---|---|---|
| Absolute | 0.05–0.38 | 0% | 0–10% |
| Rolling-30 | 0.23–1.01 | 6–81% | 44–85% |
| Expanding | 0.07–0.45 | 0% | 0–35% |

- **Absolute and expanding "−":** forced, i.e. driven by model differences rather than internal noise.
- **Rolling-30 "+":** within single-model noise; it rests on sign agreement across models.

## H. ENSO
- **Observed r** (JAS Niño-3.4 vs CHIRPS JAS, 1981–2025; gate = r < 0 with one-sided p < 0.10):

| Area | r [90% CI] | p | Gate |
|---|---|---|---|
| TCD | −0.32 [−0.53, −0.08] | 0.030 | pass |
| NER | −0.27 [−0.49, −0.03] | 0.071 | pass |
| BFA | −0.19 [−0.42, 0.07] | 0.22 | fail |

- **BFA stability:** split-period r is −0.41 (1981–2002) vs +0.05 (2003–2025).
- **1981–2014:** all three areas are about −0.33.
- **Models, 1981–2014:** median r TCD −0.15, BFA +0.01, NER +0.07; negative in 8, 7 and 7 of 15.
- **Models, 2041–70:** median r −0.15 to −0.31; negative in 11–13 of 15.
- **ENSO-skill weighting** (the only sensitivity; effective number of models 8.7–10.2 of 15):
  - Absolute and expanding signs: unchanged.
  - Rolling-30, SSP2-4.5: unchanged.
  - Rolling-30, SSP5-8.5: not robust (TCD 0.94 → 1.36; NER 1.26 → 0.94).

## I. Pool (stylised; N = number of the 3 countries triggering)
VR = Var(N) ÷ variance under independence.

| Record | P(N≥2) [interval] | P(N≥2) if independent | VR [interval] |
|---|---|---|---|
| Instrumental 1981–2025, absolute | 0.22 [0.11, 0.33] | 0.18 | 2.05 [1.60, 2.29] |
| PHYDA absolute | 0.36 [0.23, 0.51] | 0.27 | 2.01 [1.92, 2.10] |
| PHYDA expanding | 0.32 [0.23, 0.42] | 0.22 | 2.25 [2.17, 2.31] |
| CMIP6 1981–2014, absolute | 0.24 [0.19, 0.29] | 0.17 | 1.91 [1.40, 2.35] |
| CMIP6 2041–70 absolute (SSP2-4.5 / 5-8.5) | 0.03 / 0.03 | 0.01 / 0.00 | 1.32 / 1.47 |
| CMIP6 2041–70 rolling-30 (2-4.5 / 5-8.5; baseline 0.15) | 0.27 / 0.17 | 0.17 / 0.11 | 1.71 / 1.71 |
| CMIP6 2041–70 expanding (2-4.5 / 5-8.5) | 0.10 / 0.07 | 0.05 / 0.02 | 1.43 / 1.62 |

- **Observed El Niño years (n = 9):** P(N≥2) 0.44 vs 0.17 otherwise; P(N=3) 0.33 vs 0.11.
- **CMIP6 change in P(N≥2)** (descriptive Wilcoxon):
  - Absolute: down (14/15 models; p ≤ 0.002).
  - Rolling-30, SSP2-4.5: up (11/15; p 0.008).
  - Expanding, 2015–40 → 2041–70: no change.

**ARC coverage weights** (Risk Pools page, V; notes/arc_pool_weights_evidence.md):

| Weight set | TCD | BFA | NER | VR_w, instrumental absolute | VR_w, CMIP6 baseline absolute |
|---|---|---|---|---|---|
| Equal | 0.333 | 0.333 | 0.333 | 2.05 | 1.91 |
| W2: mean cover | 0.054 | 0.363 | 0.582 | 1.52 | 1.56 |
| W3: participation | 0.174 | 0.435 | 0.391 | 1.85 | 1.87 |
| W1: seven seasons | varies | varies | varies | 1.26–1.97 | 1.28–1.91 |

- Premiums and attachment points: not found publicly.

**El Niño co-triggering in models (1981–2014).** D = P(N≥2 | El Niño) − P(N≥2 | otherwise).
- Observed D: +0.278 (Fisher p 0.093).
- Models: median D −0.008; D > 0 in 7/15.
- D ≥ observed in 2/15 models, 1/16 CanESM5 members and 1/20 MIROC-ES2L members.
- **Pre-declared reading:** models do not reproduce observed El Niño co-triggering. Future El Niño-conditional P(N≥2) figures are therefore model properties only. Unconditional future P(N≥2) may be biased low if the observed effect is real.

## J. Incidence (stylised arithmetic; Δ = f − p0 per unit cover, 2041–70; s = sovereign premium share)

| Trigger | Δ per unit cover | Sovereign at s = 0.26 | Donors at s = 0.26 |
|---|---|---|---|
| Absolute | −0.17 to −0.29 | −0.04 to −0.08 | −0.13 to −0.22 |
| Rolling-30, SSP2-4.5 (if repriced) | +0.05 to +0.12 | +0.01 to +0.03 | +0.04 to +0.09 |
| Expanding | −0.11 to −0.20 | −0.03 to −0.05 | −0.08 to −0.15 |

- Ignores loading, reserves and ARC terms.
- Basis risk: **HOLD**, not computed.

## K. Replication (blind Codex, codex exec; PAP and data only)

| Round | Outcome |
|---|---|
| 2 | MATCH on all primary cells; 5 secondary EPR-only differences from PAP ambiguity (A1) |
| 3 | MATCH; one undefined descriptive rank (A2.9) |
| 4 | MATCH on all tables |

Comparison notes: analysis/codex_r{2,3,4}/comparison.md.

## L. Data and downloads (logged in LOG.md)

| Item | Transferred | Saved |
|---|---|---|
| PHYDA ensemble Sahel subset (HTTPS byte ranges) | 514 MB | 136 MB |
| CMIP6 pr + ts, 15 models × 3 experiments (+ tos for 2 models; Pangeo legacy catalog) | ~5.7 GB | 43 MB |
| CMIP6 large ensembles (CanESM5, MIROC-ES2L) | 4.68 GB | 37 MB |
| NOAA CPC Niño-3.4 | 67 KB | 67 KB |
| ARC public documents | ~120 MB | data/raw/arc_docs/ |
| **Total** | **≈ 11 GB** | |

- **Reused from topic 03:** CHIRPS AOI series and boundaries.
- **Niño-3.4 source:** ts instead of tos (download budget); tos/ts correlation r = 0.9997 and 0.99998 on the 2 check models.

## M. Caveats
- **Stylised layer:** seasonal trigger, not WRSI/NDVI; equal or coverage weights; no loading.
- **CMIP6 setup:** one member per model; legacy catalog; no CHIRPS bias correction (delta approach only).
- **Model fidelity:**
  - Models miss the observed ENSO–Sahel link (1981–2014) and the observed El Niño co-triggering.
  - CMIP6 underestimates low-frequency Sahel variability.
- **PHYDA:** 20-year overlap; BFA covers only 2 grid cells; JJA PDSI vs JAS rain.
- **Short windows:** recent instrumental checks cover 13–15 years.
- **Risk Pools page data quality:** possible duplicate 2019/20 rows; payouts not reconciled with other ARC sources.
- **Expanding window:** an inference, not documented ARC practice.

## N. Open questions (no action pending)
1. Which trigger form ARC uses in pricing (not public; no contact made).
2. A daily-rainfall WRSI-like proxy (not done).
3. Basis risk and outcome data (HOLD).
4. Whether the observed El Niño co-triggering (n = 9) persists in a longer observed record.
5. Real premiums and attachment points (not found publicly).

## O. File index
- **Notes:**
  - notes/r2_results.md, notes/r3_results.md, notes/r4_results.md
  - notes/arc_recalibration_evidence.md, notes/arc_pool_weights_evidence.md
  - notes/lit_scan.md, notes/data_feasibility.md
- **Data:** data/r2_*.csv, data/r3_*.csv, data/r4_*.csv
- **Figures:** figs/r2_epr_primary.png, figs/r3_per_model_spread.png
- **Code:** analysis/r2_*.py, analysis/r3_*.py, analysis/r4_*.py
- **Replication:** analysis/codex_r2/, analysis/codex_r3/, analysis/codex_r4/
