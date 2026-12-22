# Blind replication comparison — round 2 (2026-12-11 11:41 Europe/Paris)
Codex (codex exec, workspace-write, run in analysis/codex_r2/work/, about 39k tokens; brief analysis/codex_r2/codex_brief_r2_replication.md) received the PAP and the copied inputs only. Outputs: analysis/codex_r2/work/out/ (REPORT.md, rep_*.csv, replicate_r2.py).

**PAP §7 rule:** frequencies ±0.005; EPR ±2%; Holm side identical; signs identical.

- **rep_results:** 60/60 rows matched. **All 12 primary Holm-family cells match** on f, p0, EPR, Holm side (largest Wilcoxon p difference 0.0018) and sign. All frequencies match within ±0.005, including every PHYDA median f.
- **Model level:** 600/600 rows, with identical counts (k0, kf).
- **ENSO observed:** identical r, p, Fisher-z, Fisher exact and gate. **Model r:** 135 rows, maximum |Δr| 5e-5. **Conditional EPR:** identical. **ts/tos check:** identical.
- **Five secondary mismatches, all EPR only, same sign. Explained, not "fixed":**
  1. **PHYDA percentile p0 (TCD R=4, BFA R=4, BFA R=10):** I used p0 = 1/R; Codex used the instrumental k/45, a literal reading of PAP §4 ("P: compared against the same p0 = k/45"). The PAP is ambiguous. Frequencies are identical. EPRs: TCD 1.06 vs 1.09; BFA 1.10 vs 1.12; BFA R=10 1.19 vs 1.34. (NER and TCD R=5 coincide because k/45 = 1/R.)
  2. **CMIP6 percentile BFA R=10, 2041–70 (both SSPs):** models with a zero baseline count: I treat EPR as undefined (NaN, excluded from the median); Codex treats positive/0 as infinite (included). Medians 1.51 vs 2.27 (SSP2-4.5) and 1.89 vs 2.27 (SSP5-8.5).
- Codex also used a continuity correction of (k+0.5)/(n+1) where I used (k+0.5)/n. Its effect on p-values is ≤ 0.002, with no Holm-side change.

**Verdict:** replication **MATCHES** for all primary findings. The secondary differences come from PAP ambiguities and are recorded as amendments.
