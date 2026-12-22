# Topic 09 — summary v1 (round 1, 9 Dec 2026, Europe/Paris). All numbers PRELIMINARY unless a source is cited.

> **Update 2026-12-11 12:01:** Rounds 2–3 are done; see notes/r2_results.md and notes/r3_results.md. The headline reports the absolute (fixed-threshold) and percentile (moving-baseline) triggers side by side, with neither primary, because ARC's public documents do not establish the recalibration form (notes/arc_recalibration_evidence.md).

**Question.** ARC and CCRIF price triggers on historical frequencies. If ENSO-linked drought (Sahel) or storm frequency is shifting, how do expected payouts, premium adequacy and basis risk change, and who bears the mispricing (pool, premium-subsidising donors, sovereigns)? Compare instrumental, paleo (PHYDA) and CMIP6-projected frequencies for the Chad, Burkina Faso and Niger trigger regions.

**What exists (details and verification status in notes/lit_scan.md).**
- ARC's own XCF brief states that standard pricing assumes the index distribution will not change (ARC 2021, https://www.arc.int/sites/default/files/2021-09/XCF-Policy-Brief-Summary.pdf).
- Generic and Colombian non-stationary pricing work, including an ENSO-conditioned backtest (Serrano 2026 preprint, https://doi.org/10.5281/zenodo.24717305), and opinion/briefing pieces (https://doi.org/10.3389/fclim.2025.1649540).
- ARC-specific frequency studies are old or off-region: CMIP5 Sahel (Siebert 2016) and an attribution thesis on Malawi, Zimbabwe, Senegal, Mauritania (Dorbor 2020).
- CMIP6 Sahel physics: 42 models, SSP5-8.5, extreme dry seasons 4.3 → 6.9 per 100 years (+60 %), extreme wet 4.4 → 10.6, stronger ENSO impact (Yang et al. 2025, https://doi.org/10.1038/s41467-025-67885-0); west-east split (Wane et al. 2025, https://doi.org/10.1126/sciadv.adu5415); CMIP6 misses observed low-frequency Sahel variability (Herman and Biasutti 2023, https://doi.org/10.1007/s00382-023-06755-1).
- ARC burden evidence is descriptive: vulnerable countries pay 26–29 % of ARC premium since donor subsidies began (https://irff.undp.org/sites/default/files/2024/Nov/rethinking-premium-support.pdf); the 2021 ARC2 rainfall-product failure is a documented basis-risk episode (OPM 2025).
- **Gap (by these queries only):** no 2022–2026 study found that runs CMIP6 or paleo-corrected frequencies through ARC-style triggers for Chad, Burkina Faso or Niger, none comparing instrumental, paleo and CMIP6 side by side, and no quantitative incidence analysis.

**Data (notes/data_feasibility.md).** CMIP6 monthly pr and tos: open and anonymous (GCS and AWS; 34 models with both; legacy catalog frozen 2021/22). PHYDA 100-member ensemble: reachable over HTTPS (HTTP 500 only over http://); a Sahel subset is about 1 GB by byte-range reads. CHIRPS JAS areas for the three countries already in data/. ARC: contract-level coverage and payouts are public on the Risk Pools page (35 rows saved; totals conflict across ARC sources), aggregate premiums and subsidies public; per-country attachment points, premiums and ARV customisation files are not found publicly. CCRIF: annual reports and event payouts public, Caribbean only.

**Proposed design (round 2; a dated PAP is written first).**
1. Hazard layer: for each area, drought-year probability at the design return period from (a) CHIRPS 1981–2025, (b) PHYDA real members with variance correction (extends topic 03 code), (c) CMIP6 JAS pr bias-corrected to CHIRPS (34-model monthly set; large ensembles for internal variability), for 2015–2040 and 2041–2070 under ssp245 and ssp585.
2. ENSO conditioning: P(trigger | El Niño, La Niña, neutral) from observed Niño-3.4 and from model tos, with the observed and simulated Sahel–ENSO link compared first.
3. Payout layer: a stylised layer (attachment at the design return period, linear to exhaustion) because ARC's modelled loss (WRSI-based MDRC) and country terms are not public; sensitivity over attachment/exhaustion.
4. Outputs: expected payout ratio (projected / instrumental-design), premium adequacy under an explicit loading assumption, and pool-level correlation across ENSO-linked countries.
5. Incidence: scenario table (pool reserve, donor subsidy share 26–29 % benchmark, sovereign residual); basis risk deferred until outcome data (FEWS NET / CH) are tested.

**Verdict: GO, narrowed.** GO for the hazard-frequency → stylised-payout layer (items 1–4); HOLD for incidence and basis-risk quantification (item 5) until country terms or an outcome series are secured. Reasons: gap not filled by the literature found; every input for items 1–4 is open and now reachable; the PHYDA blocker from topic 03 has cleared. Risks: topic 03 found paleo and instrumental return periods indistinguishable within reconstruction uncertainty (PRELIMINARY), so the paleo arm may only bound the problem; CMIP6 is weak on Sahel low-frequency variability; the answer's sign depends on trigger design and on west vs centre/east.

**Open methodological questions.**
1. Absolute vs percentile triggers: a wetter mean makes dry seasons less severe in absolute terms (Yang et al.); which does the ARC drought model effectively use?
2. Index mismatch: ARC uses WRSI/MDRC (crop) and NDVI (rangeland), not seasonal rainfall or PDSI. Is a stylised rainfall layer informative, and is daily CMIP6 pr (38 models) needed?
3. Calibration baseline: which rainfall product and period set the triggers (ARC2 vs CHIRPS2 changed by country), so the product itself is a non-stationary element.
4. Is ENSO the right conditioning variable for the Sahel (Atlantic multidecadal variability and the west-east split may dominate)? Test observed ENSO-Sahel stability before building on it.
5. Pool diversification: if ENSO links several member countries, hazard shifts raise pool-level correlation, not only country-level frequency.
6. Premium loading and reserves are unobserved; incidence results are scenario-based unless ARC terms are public.
7. Paleo arm: how to treat PHYDA's large per-year spread (about 1.8–2.0 PDSI units in topic 03) and the post-1970s start of the instrumental window.
8. Whether to add a CCRIF/storm arm or keep round 2 to the Sahel drought.
