# Blind replication comparison — round 4 (2026-12-11 12:18 Europe/Paris)
- **Run:** Codex (codex exec, workspace-write, -C analysis/codex_r4/work), about 61k tokens. Launched 12:13, finished by 12:17.
- **What Codex received:** the PAP (with Amendments 1–3), the brief analysis/codex_r4/codex_brief_r4_replication.md, and copied inputs, including data/arc_risk_pool_rows_TCD_BFA_NER.csv. It got none of my scripts or outputs. The run log shows no access outside its directory.
- **Comparison script and output:** analysis/codex_r4/compare_r4.py; results in compare_r4.json.
- **Criteria:** A3.7.

| Table | Rows (me/Codex) | Outcome |
|---|---|---|
| expanding results (I, P, C; all 5 cells) | 30/30 | f, p0, EPR, Wilcoxon p and Holm p match. Codex also filled n_EPR_gt1 for PHYDA (members with EPR > 1), which I had left blank: not a disagreement |
| CMIP6 model level (expanding) | 300/300 | kf identical; f, p0, EPR match |
| LE member level (expanding) | 610/610 | match |
| LE decomposition (expanding) | 6/6 | match |
| ENSO-weighted (expanding) | 6/6 | match |
| pool summary (expanding) | 16/16 | match |
| pool change tests | 4/4 | match |
| ARC weight sets | 10/10 | match (±0.001) |
| weighted pool metrics | 120/120 | match |
| El Niño co-trigger (obs, 15 models, 36 LE members × 2 triggers) | 104/104 | n_en identical; P2_EN, P2_not, D match |
| El Niño co-trigger summary | 6/6 | match |

**Verdict: MATCH on all round-4 quantities.** There are no mismatches to explain.
