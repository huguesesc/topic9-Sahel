# Blind replication comparison — round 3 (2026-12-11 12:00 Europe/Paris)
- **Run:** Codex (codex exec, workspace-write, -C analysis/codex_r3/work; about 112k tokens; launched 11:53, finished by 11:58).
- **What Codex received:** the PAP (with Amendments 1 and 2), the brief analysis/codex_r3/codex_brief_r3_replication.md, and copied inputs only. It got none of my scripts or outputs. The run log shows no access outside its directory.
- **Codex outputs:** analysis/codex_r3/work/out/ (REPORT.md, rep3_*.csv, replicate_r3.py).
- **Comparison script and output:** analysis/codex_r3/compare_r3.py; results in compare_r3.json.

## Criteria
§7 + A2.6:
- counts identical;
- frequencies and co-trigger probabilities within ±0.005;
- EPR, Var(N) and VR within ±2%;
- weights within ±0.001.

## Results

| Table | Rows (me/Codex) | Outcome |
|---|---|---|
| per-model spread (A2.2) | 600/600 | all k0, kf identical; f, p0, EPR, mean bias %, mean change %: max diff < 5e-6 |
| LE member level (A2.3) | 1220/1220 | all counts identical; max diff < 5e-6 |
| LE decomposition (A2.3) | 12/12 | σ_MM, σ_int, means, fractions, internal share: max diff < 5e-5. **MIROC r2 rank: 6/12 differ (≤ 11.1 points)** |
| ENSO weights (A2.4) | 45/45 | r_model, r_obs, weight (max diff 1.8e-5), n_eff: match |
| ENSO-weighted stats (A2.4) | 12/12 | match (max diff < 7e-5) |
| Pool summary (A2.5, I/P/C point rows) | 39/39 | match (max diff ≤ 5e-5) |
| Pool model level | 90/90 | match |
| Pool change tests | 8/8 | medians, n_up, n_down identical; Wilcoxon p max diff 4e-5 |

**One explained mismatch: MIROC r2 rank, a descriptive item.** A2.3 said "percentile rank" but did not define it.
- **My definition:** 100 × share of members with Δf strictly below the member, plus 50 × (ties − 1)/n.
- **Codex's definition:** scipy percentileofscore(kind="rank"), which counts the member itself.
- They differ by one member out of n (11.1 points for the 9-member SSP5-8.5 ensemble, 5 points for n=20).
- Same reading either way: the round-2 single member sits in the dry tail of the MIROC-ES2L large ensemble for the absolute trigger and in the wet tail for the percentile trigger.
- Recorded as clarification A2.9.

**Verdict: MATCH.** All round-3 quantities that enter findings match. Bootstrap rows (I boot05/95) were not compared, as allowed.

**Codex-only diagnostics, informative:**
- rep3_threshold_audit.csv confirms that CMIP6 absolute thresholds come from each model's own baseline.
- Codex could not repeat the ts/tos check because no tos input was supplied (expected).
