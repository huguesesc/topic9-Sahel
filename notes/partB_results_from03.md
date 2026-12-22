# Part B results — paleo tail risk at trigger level (burst 5, 2026-11-23, Europe/Paris)
All numbers PRELIMINARY. Plan: notes/partB_plan.md (dated 21:36 CET, before any download or computation; one bullet of §3 was rewritten for clarity at 21:37, still before any data).
Scripts: analysis/partB_phyda_subset.py (PHYDA subset by HTTP range requests) → data/raw/phyda/phyda_jja_sahel_subset.nc (33.6 MB); analysis/partB_return_periods.py (CHIRPS AOI series, PHYDA AOI series, thresholds, corrections, 1,000 draws; the plan's separate partB_chirps.py step is folded in) → data/partB_chirps_jas_aoi.csv, data/partB_phyda_aoi.csv, data/partB_return_periods.csv, data/partB_pctfield_bounds.csv; analysis/partB_figure.py → figs/partB_return_periods.png. Re-run md5-identical.
Data: PHYDA JJA (Zenodo 10.5281/zenodo.1198817; only a Sahel subset read, ~34 MB of the 4.07 GB file); CHIRPS v2.0 JAS via the IRI Data Library (anonymous, 43.6 MB; worked first time, no fallback needed). The PHYDA 100-member ensemble server linked from Zenodo returned HTTP 500, so no real members.

## Main numbers (PDSI, 1001–2000, block variance matching; ranges = 5–95% of 1,000 pseudo-ensemble × overlap-bootstrap draws)
| Region | Stated R | 1981–2000 r (PHYDA vs CHIRPS) | Paleo RP raw | Paleo RP corrected [5–95%] | Activations / 10 yr: design → corrected paleo |
|---|---|---|---|---|---|
| TCD | 4 (2022) | 0.47 | 3.0 | 2.7 [1.4, 6.2] | 2.5 → 3.6 |
| TCD | 5 (2025) | 0.47 | 4.7 | 3.7 [1.5, 7.9] | 2.0 → 2.7 |
| BFA | 4 (obs. trigger, 2025) | 0.47 | 10.8 | 6.8 [1.7, 11.6] | 2.5 → 1.5 |
| BFA | 10 (forecast triggers, 2025) | 0.47 | 71 | 38 [3.3, 47.6] | 1.0 → 0.3 |
| NER | 3 | 0.52 | 1.9 | 2.0 [1.2, 3.8] | 3.3 → 5.1 |
| MLI (reference, no stated R) | 3 / 5 | 0.56 | 9.7 / 14.9 | 5.7 / 8.6 | — |
- Direction differs by region: in TCD and NER the long record has the instrumental-threshold drought MORE often than the 1981–2025 record implies; in BFA and MLI LESS often. None of these differences is outside the pseudo-ensemble range.
- Variance loss is small in PHYDA here: SD of the ensemble-mean AOI PDSI 1001–2000 = 0.71–0.80 vs 0.78–0.92 in 1981–2000, so the correction moves RPs modestly (largest in BFA/MLI). The reconstruction's own spread is large: mean ensemble SD per year ≈ 1.8–2.0 PDSI units vs a signal SD of ≈ 0.8.
- Multi-year (≥ 2 consecutive years below the R = 3 threshold), per 100 years: NER corrected paleo 9.3 [5.1, 14.5] vs instrumental 4.4 (2 runs in 45 years); TCD 8.2 [4.3, 14.2] vs 6.7; BFA 6.5 [2.8, 14.3] vs 4.4. The instrumental rate itself is very uncertain (2 runs in 45 years: Poisson 90% range 0.8–14.0 per 100 years), which the plan's rule does not account for.
- Narrower second bound (5th/95th-percentile fields as alternative series, data/partB_pctfield_bounds.csv) would exclude the stated R for TCD (R 4, 5), NER (R 3) and BFA (R 4, 10). Those fields are per-cell marginals, not ensemble members, so this bound is not a valid uncertainty statement; reported only to show that the verdict depends on how reconstruction uncertainty is represented.
- Sensitivities (SPEI, 1–2000 window, global correction): same directions; SPEI moves BFA/MLI RPs further up (e.g. BFA R=4: 19.6). All in data/partB_return_periods.csv.

## Pre-declared decision rule (plan §6)
- Single-year events: the corrected 5–95% range includes the stated R in every primary region → NO-GO on single-year events.
- Multi-year events: NER R=3 corrected range [5.1, 14.5] excludes the instrumental point rate 4.4 → by the letter of §6, GO (one region, one event type). This hinges on comparing against the instrumental point rate without its own uncertainty.
- Correlation check (r ≥ 0.3): passed for all four AOIs (0.47–0.56, n = 20).

## Codex blind re-implementation (analysis/codex_partB/, brief analysis/codex_briefs/partB_replication.md, 21:50–21:57)
- Point estimates identical to mine (max |difference| ≤ 6e-5 for RP raw/corrected, thresholds, r). 5–95% ranges very close (different seed; e.g. TCD R=4 corrected [1.42, 5.88] vs mine [1.38, 6.18]).
- Verdict: same as mine — single-year NO-GO in all regions; "provisional GO" only through NER multi-year. Codex flagged the same weakness: the plan does not define a multi-year benchmark and ignores the instrumental run-rate uncertainty; independent yearly noise destroys persistence.
- Its choices that differ from mine (no effect on point estimates): CHIRPS ×3 for seasonal mm; area weights in an equal-area projection for the fallback (not triggered); ties handled with mean positions.
- Independence: run log shows no reads of my scripts, CSVs, notes (other than the plan), LOG or STATUS.

## Limits
20-year overlap; JJA PDSI/SPEI vs JAS rainfall; 2–10 PHYDA cells per AOI (BFA: 2); no real ensemble members; Sahel proxy density is low, so PHYDA Sahel variability is largely model-prior/teleconnection-driven (unverified for these AOIs); the 1981–2025 instrumental period starts at the end of the 1970s–80s Sahel drought, so "instrumental = the threshold's own period" mixes climate shift and sampling. MRT not included (AOI not resolved); MADA South Asia PoC not re-run.
Claude critique: pending (not run this round, by instruction).

## Part B decision (23 Nov 2026, 22:00 Europe/Paris)
- **Part B: NO-GO for single-year droughts; HOLD overall** (agreed with supervisor).
- **Resume condition:** the PHYDA 100-member ensemble server (linked from Zenodo record 1198817) is reachable again; then rerun analysis/partB_return_periods.py with real members.
- Deferred for quota: Claude critique of Part B, Mauritania AOI, MADA South Asia recheck.
- Topic is idle pending Hugues's pause decision.
