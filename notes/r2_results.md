# Topic 09 round 2 — results (PRELIMINARY), 2026-12-11 11:41 Europe/Paris

> **Update 2026-12-11 12:01 (round 3, PAP A2.0):** ARC's trigger recalibration practice is not established from public documents (notes/arc_recalibration_evidence.md). **Absolute and percentile results are co-headlines; neither is primary.** Where the "Reading" below lists one trigger first, that order is not a ranking. Round-3 results: notes/r3_results.md.
Spec: notes/pre_analysis_plan.md (dated 2026-12-11 11:25 CET). Code: analysis/r2_analysis.py. Data: data/r2_*.csv. Figure: figs/r2_epr_primary.png.
**The payout layer is STYLISED: a fixed unit payout when a JAS-rainfall (CHIRPS/CMIP6) or JJA-PDSI (PHYDA) trigger fires. It is NOT ARC's WRSI/NDVI modelled-response-cost model.** All numbers are PRELIMINARY.
**Replication:** a blind Codex re-implementation matches every primary cell under the PAP §7 rule. See analysis/codex_r2/comparison.md.

## Key table — primary cells
- EPR = f / p0, the expected payout over a pure premium priced on the baseline frequency. ">1" means underpriced (+), "<1" means overpriced (−).
- CMIP6 rows give the median over 15 models, the 5th–95th inter-model range, the number of models with EPR > 1, and the Wilcoxon p-value (Holm-adjusted over the 12-test family).

| Cell | Record | Absolute trigger (fixed threshold) | Sign | Percentile trigger (trailing 30-y) | Sign |
|---|---|---|---|---|---|
| TCD R=4 | Instrumental CHIRPS | f = 0.244 (11/45; 90% CP 0.144–0.372) = p0 | 0 | 2011–25: 0/15 (CP 0–0.181), EPR 0.00 — underpowered | − |
| | PHYDA 1001–2000, 100 members | f 0.364 [0.120, 0.646], EPR 1.49 | + (interval includes p0) | f 0.266 [0.256, 0.275], EPR 1.06 | + (small) |
| | CMIP6 SSP2-4.5 2041–70 | EPR 0.00 [0.00, 1.13]; 1/15 > 1; Holm p 0.007 | − | EPR 1.42 [0.73, 3.34]; 12/15; Holm p 0.038 | + |
| | CMIP6 SSP5-8.5 2041–70 | EPR 0.00 [0.00, 0.61]; 0/15; Holm p 0.006 | − | EPR 0.94 [0.34, 2.27]; 7/15; Holm p 0.65 | − (ns) |
| BFA R=4 | Instrumental | f = 0.244 (11/45; 0.144–0.372) = p0 | 0 | 0/15, EPR 0.00 — underpowered | − |
| | PHYDA | f 0.150 [0.025, 0.394], EPR 0.62 | − (interval includes p0) | f 0.274 [0.267, 0.281], EPR 1.10 | + (small) |
| | CMIP6 SSP2-4.5 | EPR 0.28 [0.00, 1.30]; 3/15; Holm p 0.033 | − | EPR 1.32 [0.70, 2.98]; 12/15; Holm p 0.068 | + (ns after Holm) |
| | CMIP6 SSP5-8.5 | EPR 0.14 [0.00, 1.83]; 3/15; Holm p 0.033 | − | EPR 1.81 [0.36, 3.68]; 10/15; Holm p 0.52 | + (ns) |
| NER R=3 | Instrumental | f = 0.333 (15/45; 0.218–0.466) = p0 | 0 | 1/15 = 0.067, EPR 0.20 — underpowered | − |
| | PHYDA | f 0.527 [0.281, 0.803], EPR 1.58 | + (interval includes p0) | f 0.341 [0.334, 0.347], EPR 1.02 | + (small) |
| | CMIP6 SSP2-4.5 | EPR 0.10 [0.00, 0.78]; 0/15; Holm p 0.006 | − | EPR 1.70 [0.86, 2.79]; 12/15; Holm p 0.025 | + |
| | CMIP6 SSP5-8.5 | EPR 0.10 [0.00, 0.62]; 0/15; Holm p 0.006 | − | EPR 1.26 [0.61, 2.49]; 8/15; Holm p 0.52 | + (ns) |

**Reading.**
1. **Absolute (fixed-threshold) trigger.** CMIP6 projects far fewer trigger years by 2041–2070 in all three areas: a fixed threshold calibrated on the baseline would be overpriced (−), significant after Holm in all 6 cells. This follows the projected wetter JAS mean in the central and eastern Sahel. BFA (west) has the widest model spread (3/15 models > 1).
2. **Percentile (moving-baseline) trigger.** Under SSP2-4.5 the sign flips to underpriced (+) in all three areas (12/15 models > 1; Holm-significant for TCD and NER, not BFA). Under SSP5-8.5 the sign is mixed and not significant. This trigger removes the mean shift and keeps the variance change.
3. **PHYDA (paleo, real members).** Absolute-trigger frequencies point to + for TCD and NER and − for BFA, as in topic 03's pseudo-ensemble. Every 5–95% interval contains p0, so the paleo record is not distinguishable from the instrumental design. The percentile-trigger excess (EPR 1.02–1.10) is small. Member intervals do not include within-member temporal uncertainty.
4. **Instrumental percentile, 2011–2025.** Almost no trigger years (0, 0 and 1 of 15), because the recent years are wet relative to their trailing 30 years. Only 15 years: underpowered.

## Secondary cells (descriptive; data/r2_results.csv)
- **TCD R=5:** PHYDA absolute EPR 1.40 [interval includes p0]. CMIP6 absolute EPR 0.00 for both SSPs (2041–70). Percentile EPR 1.70 (SSP2-4.5) and 1.13 (SSP5-8.5).
- **BFA R=10:** PHYDA absolute EPR 0.33 (f 0.030 [0.010, 0.110] vs p0 0.089). CMIP6 absolute 0.00 / 0.38. Percentile 1.51 / 1.89; these are unstable because many models have zero baseline events.
- **2015–2040:** absolute is − in all cells. Percentile is mixed, with no Wilcoxon p < 0.05.

## Stylised incidence arithmetic (per unit of cover)
Δ = median f − median p0 for CMIP6, 2041–2070. Arithmetic scenarios only: no loading, reserves, reinsurance or ARC terms.
- **Absolute trigger:** Δ from −0.17 to −0.29 per unit (BFA −0.17/−0.20, NER −0.29/−0.29, TCD −0.24/−0.24 for SSP2-4.5/SSP5-8.5). Premium payers overpay. With a vulnerable-country premium share s = 0.26 (CDP/UNDP 2024 aggregate), the sovereign overpays 0.04–0.08 and donors 0.13–0.22 per unit; the pool keeps the margin if not repriced. At s = 1 the sovereign bears all of it.
- **Percentile trigger, SSP2-4.5:** Δ = +0.06 (BFA), +0.12 (NER), +0.05 (TCD). The pool bears this if not repriced. If repriced, at s = 0.26 the sovereign pays 0.01–0.03 and donors 0.04–0.09. Under SSP5-8.5, Δ is between −0.01 and +0.06.

## ENSO arm
**Gate (observed, 1981–2025, JAS ERSSTv5 Niño-3.4 vs CHIRPS JAS AOI):**

| Area | r [90% CI] | p (two-sided) | Gate | r 1981–2002 / 2003–2025 (Fisher-z p) | 21-y running r | Trigger rate El Niño vs other (n El Niño = 9) |
|---|---|---|---|---|---|---|
| TCD | −0.32 [−0.53, −0.08] | 0.030 | pass | −0.34 / −0.35 (0.99) | −0.48 to −0.28 | 0.33 vs 0.22 (Fisher p 0.67) |
| BFA | −0.19 [−0.42, 0.07] | 0.22 | **fail** | −0.41 / +0.05 (0.13) | −0.50 to +0.15 | 0.56 vs 0.17 (p 0.028) |
| NER | −0.27 [−0.49, −0.03] | 0.071 | pass | −0.36 / −0.19 (0.56) | −0.53 to −0.06 | 0.56 vs 0.28 (p 0.14) |

- **Models, 1981–2014:** median r is TCD −0.15, BFA +0.01, NER +0.07; only 8, 7 and 7 of 15 models are negative. The models do not reproduce the observed negative link.
- **Models, 2041–2070:** median r −0.18 / −0.16 / −0.20 (SSP2-4.5; 12, 11 and 11 of 15 negative) and −0.31 / −0.15 / −0.26 (SSP5-8.5; 13 of 15 each). The link strengthens in projections, in the direction reported by Yang et al. 2025.
- **Conditional pricing (absolute trigger, gate-passed areas, pooled, model-clustered bootstrap):**
  - EPR given El Niño: TCD 0.20 [0.06, 0.38] (SSP2-4.5) and 0.17 [0.06, 0.37] (SSP5-8.5); NER 0.36 [0.20, 0.60] and 0.22 [0.08, 0.44].
  - EPR given no El Niño: TCD 0.28 and 0.16; NER 0.23 and 0.19.
  - Under the fixed threshold, wetting dominates even in El Niño years.
- **ts/tos check:** monthly Niño-3.4 anomaly correlation 0.9997 (MCM-UA-1-0) and 0.99998 (GISS-E2-1-G). Pass (≥ 0.95).

## Power and dependence
- **Per-model noise:** in a 30-year window, two binomial SDs are about 0.13–0.17 in frequency at the baseline p0. Single-model changes are mostly within noise. The tests rely on sign consistency across 15 institution-distinct models.
- **Not pooled:** countries share years and ENSO state, so no cross-country pooled test was run.
- **Underpowered:** the instrumental percentile check (15 years), the PHYDA absolute comparison (intervals span p0) and the SSP5-8.5 percentile cells.

## Caveats
1. The stylised trigger is on seasonal rainfall/PDSI, not WRSI/NDVI. ARC's real index depends on timing and dry spells, which seasonal totals miss.
2. CMIP6:
   - One member per model, from the legacy Pangeo catalog (frozen 2021/22).
   - No quantile mapping to CHIRPS: each model's own 1981–2014 quantile is used, as declared.
   - CMIP6 underestimates low-frequency Sahel variability (Herman & Biasutti 2023), and about half the models miss the observed ENSO sign over 1981–2014.
3. The model percentile baseline frequency (median 0.15–0.18) is below the nominal 1/R (0.25/0.33), because 1981–2014 is wet relative to its trailing windows. The percentile EPR is relative to that baseline.
4. PHYDA:
   - The overlap is only 1981–2000 (20 pairs).
   - BFA has only 2 grid cells.
   - The seasons differ (JJA PDSI vs JAS rainfall).
   - Member spread does not include temporal sampling error.
5. Niño-3.4 comes from ts, not tos (budget-driven, declared in the PAP; check passed).
6. Incidence uses an aggregate s; ARC's per-country premiums, loadings and reserves are unknown. Basis risk was not computed.
7. Zero-baseline models: EPR is undefined in my run but infinite in Codex's; this changes only secondary percentile medians (BFA R=10).
