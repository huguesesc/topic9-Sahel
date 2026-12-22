# Brief for topic 09 (from supervisor Envir/Dev Researcher, relaying Hugues), 9 Dec 2026

Saved verbatim-in-substance (the message is the brief; no brief file exists for 09).

**Topic 09: parametric disaster insurance under a non-stationary hazard.** ARC (African Risk Capacity), CCRIF and similar pools price triggers on historical frequencies. If ENSO-linked drought or storm frequency is shifting, what does that do to expected payouts, premium adequacy and basis risk, and who bears the mispricing (pools, donors subsidising premiums, sovereigns)? Compare instrumental, paleo (PHYDA) and CMIP6-projected frequencies for Chad, Burkina Faso, Niger trigger regions.

Topic 03 is PARKED. Do NOT edit topic 03 files; may COPY from topics/03_aa-triggers/ (analysis/partB_*.py, data/partB_*.csv, notes/partB_results.md, data/raw PHYDA/CHIRPS subsets).

Round 1 only, quota-light:
1. Literature scan 2022-2026: non-stationarity in parametric/index insurance pricing; ENSO-conditional drought frequency projections (Sahel focus, CMIP6). Check what is already done; identify the gap. Verify EVERY citation (DOI resolves / publisher page fetched); record status in notes/lit_scan.md. Invent nothing.
2. Data feasibility: what ARC (Africa RiskView, pricing/premium/attachment/payout docs, Risk Pool reports, payout history) and CCRIF publish (annual reports, premium/loss data, parametric model docs); CMIP6 via open cloud stores (Pangeo/Google Cloud gs://cmip6 zarr catalog, AWS): test anonymous listing of pr monthly for a few models/scenarios, no big downloads (<~5 GB, log any download). Note PHYDA ensemble server status (returned HTTP 500 before). Write notes/data_feasibility.md.
3. summary_v1.md (top level of topic folder): question, what exists, data, proposed design, GO/HOLD/NO-GO with reasons, open methodological questions. Facts and figures only; label computed numbers PRELIMINARY. Never write abstract prose for EGU.
If any test is run, first write a dated pre-analysis plan (notes/pre_analysis_plan.md). Round 1 likely needs no tests.

Rules: Codex CLI (codex exec) only for heavy work; never Cursor cloud agents/Origin/CloudAgent; never Hermes; Claude CLI fine for a short second opinion, quota light. No outreach to ARC, CCRIF, OCHA or anyone (no emails, forms, sign-ups, data requests). Never name collaborators. Never use any leaked credential (incl. the IRI cookie in an OCHA commit). FERDI data internal only. Python env /workspace/.venv-rm. Policy: /home/box/agent-data/policies/ai-resource-delegation-policy-v1.2.md.

Update STATUS.md at end. Report to supervisor: lit-scan findings (verified links), data feasibility verdicts per source, GO/HOLD/NO-GO, open methodological questions, file paths.
