# Pre-analysis plan — Topic 09, round 2
**Dated: 2026-12-11 11:25 CET (Europe/Paris). Written before any round-2 data download or result. Any later change goes in the "Amendments" section at the end, dated, and is reported as a deviation.**

Approval: supervisor message of 11 Dec 2026, 11:20 Europe/Paris, relaying Hugues (round 2 GO; absolute AND percentile triggers; stylised layer; Sahel drought only; no CCRIF; topic 03 stays parked).

All computed numbers are PRELIMINARY. The payout layer is **STYLISED: a fixed payout when a rainfall/PDSI trigger fires. It is NOT ARC's WRSI/NDVI modelled-response-cost model** and must be labelled so in every table and figure.

## 1. Areas (AOIs) — same as topic 03 (copied code)
- TCD: Chad admin1 TCD07, TCD06, TCD19, TCD01, TCD17 (COD-AB, HDX).
- BFA: Burkina Faso admin1 BF46, BF54, BF49, BF56 (fieldmaps COD-AB).
- NER: Niger admin0 clipped to south of 17°N.
- (MLI is not in scope; dropped.)
Grid-to-AOI weights follow topic 03: cells whose centre lies in the AOI get equal weight. If fewer than 2 cells qualify, use area-overlap weights. The same rule applies to PHYDA and CMIP6 grids.

## 2. Records and windows
| Record | Variable | Season | Window(s) |
|---|---|---|---|
| I: instrumental | CHIRPS v2.0 AOI mean (data/partB_chirps_jas_aoi.csv, from topic 03) | JAS | 1981–2025 (45 y) |
| P: paleo | PHYDA JJA PDSI, **real 100 ensemble members** (HTTPS ensemble file phyda_ens_pdsi_JunAug_r.1-2000_d.21-Nov-2018.nc), AOI-weighted | JJA | 1001–2000 (main); 1981–2000 overlap for threshold mapping |
| C: CMIP6 | monthly pr, AOI-weighted, JAS mean | JAS | historical 1981–2014 (baseline); SSP2-4.5 and SSP5-8.5 2041–2070 (main) and 2015–2040 (secondary); 1950 onward is downloaded only to feed trailing windows |

**CMIP6 model set (rule fixed now):** from the Pangeo legacy catalog, models with Amon pr, Omon tos and Amon ts in historical, ssp245 and ssp585 for a common member. Member = r1i1p1f1 if available, else the lowest-numbered common member. **One model per institution** (to limit model dependence): within an institution, keep the model with the smallest required download. Then keep the 15 institutions with the smallest required download. Under this rule (sizes listed 11 Dec, before any download) the set is: MIROC-ES2L, CanESM5-CanOE, MCM-UA-1-0, GISS-E2-1-G, NESM3, MPI-ESM1-2-LR, IPSL-CM6A-LR, FGOALS-g3, IITM-ESM, INM-CM4-8, KACE-1-0-G, ACCESS-CM2, HadGEM3-GC31-LL, CNRM-ESM2-1, FIO-ESM-2-0.

**SST for Niño-3.4:** the approved budget is 3–6 GB. pr + Omon tos for 15 models needs about 9.3 GB for the windows above (ocean grids are large), whereas pr + Amon **ts** needs about 5.6 GB. So Niño-3.4 is computed from **ts** (surface temperature, which equals SST over the open ocean; the Niño-3.4 box 5°S–5°N, 170°W–120°W is all ocean). **Check:** for MCM-UA-1-0 and GISS-E2-1-G (the smallest tos stores), historical Niño-3.4 is computed from both tos and ts; their monthly-anomaly correlation must be ≥ 0.95, otherwise the ENSO arm is flagged. This is a declared deviation from "SST".

## 3. Trigger definitions (both pre-declared)
Design return periods R (from topic 03): TCD R = 4 and 5; BFA R = 4 and 10; NER R = 3.
**Primary cells: TCD R=4, BFA R=4, NER R=3.** Others are secondary.
Quantiles use Weibull plotting positions (k = p(n+1), linear interpolation), as in topic 03.

**(a) Absolute trigger (fixed physical threshold).** The threshold is fixed once, as the 1/R quantile of a calibration period, and never updated.
- I: threshold = 1/R quantile of CHIRPS 1981–2025.
- P: the instrumental threshold is mapped into PHYDA PDSI units by quantile mapping over the 1981–2000 overlap. Topic 03 map_threshold() is used per member; PHYDA is 100-year-block variance-corrected to the overlap SD (topic 03 block_vm()).
- C: threshold = 1/R quantile of each model's own 1981–2014 JAS AOI pr. This is equivalent to quantile-mapping the instrumental threshold into the model climate. The trigger fires in a later year if pr is below that fixed model threshold.

**(b) Percentile trigger (moving baseline).** In year t the trigger fires if x_t is below the 1/R Weibull quantile of the trailing 30 years (t−30 … t−1). This removes mean drift and keeps changes in variance and shape.
- I: computable for 2011–2025 only (15 y): reported, flagged underpowered.
- P: per member over 1001–2000 (raw, no variance correction needed). Any departure from 1/R reflects low-frequency variability and persistence.
- C: over the baseline and future windows, from the continuous historical+SSP series.

## 4. Quantities
Contract: unit fixed payout L = 1 when the trigger fires. Premium p0 = pure premium **priced on the instrumental frequency**.
- I: p0 = k/45 (absolute). Percentile: p0 = 1/R.
- P: compared against the same p0 = k/45.
- C: p0 = the model's own baseline frequency (absolute: count below threshold in 1981–2014 / 34; percentile: frequency in 1981–2014).

| Quantity | Definition |
|---|---|
| f | event frequency in the evaluation window |
| EPR | expected-payout ratio = f / p0 (= loss ratio at pure premium) |
| Premium adequacy | p0 / f (≥ 1 = adequate) |
| Required loading | λ* = f/p0 − 1 |
| Sign of mispricing | "+" = underpriced (f > p0: expected payouts exceed the premium); "−" = overpriced (f < p0) |
| Incidence (arithmetic scenarios) | Repricing increment Δ = f − p0 per unit cover. If not repriced, the pool bears Δ. If repriced, the sovereign pays s·Δ and donors (1 − s)·Δ, for s ∈ {0.26, 0.29} (vulnerable-country share of ARC premium, CDP/UNDP 2024) and s = 1 (no subsidy). |

Basis risk is **not computed** (no outcome series is secured; the HOLD from round 1 stands).

## 5. Uncertainty and dependence
- **I:** Clopper–Pearson 90% interval on k/45. Year-block bootstrap (block length 5, B = 2000) for the frequency.
- **P:** point = median over members of f (full overlap). Interval: B = 2000 draws, each drawing a member uniformly and a bootstrap of the 20 overlap pairs; 5–95%. Seed 20261211.
- **C:**
  - Per model, log ratio r_m = log(f_fut/p0_m), with a +0.5 continuity correction on counts.
  - Multi-model: median EPR and the 5th–95th inter-model range; count of models with EPR > 1.
  - **Test:** Wilcoxon signed-rank on r_m across the 15 models (two-sided), with models as independent units (one per institution).
  - Within-model sampling noise: binomial on 30-year counts is reported as the minimum detectable change.
- **Multiplicity:** the primary family is 3 cells × 2 SSPs (2041–2070) × 2 trigger types = 12 Wilcoxon tests, Holm-adjusted at α = 0.05. Everything else is descriptive.
- **Power:** with 15 models and a 30-year window, a model-level change from p = 0.25 is detectable only if it is large (binomial SD about 0.08 per model). Tests are labelled underpowered where the multi-model interval spans 1.
- Countries share the same years and ENSO state, so no test pools countries as independent. Any cross-country summary is descriptive or clustered by year.

## 6. ENSO arm (gate first)
1. **Observed link (gate):** JAS Niño-3.4 anomaly from NOAA ERSSTv5 (CPC monthly Niño-3.4 file, anonymous) against the CHIRPS JAS AOI series, 1981–2025, per country.
   - Pearson r with a 90% CI and a two-sided p-value. Also Spearman.
   - Stability: Fisher-z test of r in 1981–2002 vs 2003–2025, and a 21-year running r (descriptive).
   - Trigger rate in El Niño years (JAS anomaly ≥ +0.5 °C) vs other years: Fisher exact test, absolute trigger at the primary R.
   - **Gate:** the ENSO-conditional pricing step (3) is run only for countries where the observed r < 0 has p < 0.10 (one-sided direction expected: El Niño drier). Otherwise it is reported as "gate failed" and only step 2 is shown.
2. **Model link:** per model, r(JAS Niño-3.4, JAS AOI pr) over 1981–2014 and 2041–2070 (SSP5-8.5 and SSP2-4.5). Report the multi-model median and how many models have r < 0. Compare with the observed r.
   - Model Niño-3.4 = area mean of ts over 5°S–5°N, 170°W–120°W. Monthly anomalies relative to the period's monthly climatology after removing a per-period linear trend; JAS mean.
3. **Conditional pricing (only if the gate passes):** P(trigger | El Niño) and P(trigger | not El Niño), absolute trigger, primary R. Baseline vs 2041–2070, pooled across models with model-clustered bootstrap (B = 2000). Reported as EPR conditional on ENSO state.

## 7. Replication rule
A **blind Codex re-implementation** (codex exec) receives this PAP and the data paths only, not my scripts or outputs. A result counts as a finding only if Codex's point estimates match mine:
- frequencies within ±0.005 absolute;
- EPR within ±2% (relative);
- Wilcoxon p-values on the same side of 0.05 after Holm;
- signs identical.
Mismatches are investigated and reported, never silently fixed.

## 8. Downloads (approved; sizes listed and logged before each)
- PHYDA ensemble PDSI JJA: only the chunks covering lat ≈ 8–18°N, lon 354–25°E (about 180 chunks × 2.87 MB ≈ 0.5 GB transfer; the AOI cells are saved as float32).
- CMIP6: pr (Sahel box 5–25°N, 20°W–30°E) and ts (Niño-3.4 box) for the 15 models × {historical 1950–2014, ssp245 2015–2070, ssp585 2015–2070}. Estimated transfer about 5.6 GB, because whole global chunks must be read; only box subsets are saved. Plus tos historical for 2 models for the ts check (about 0.1 GB).
- NOAA CPC Niño-3.4 monthly text file (KB).

## 9. Outputs
- analysis/r2_*.py
- data/r2_*.csv
- notes/r2_results.md
- figs/r2_*.png
- analysis/codex_r2/ (blind replication and comparison)

## Amendments
(none yet)

### Amendment 1 — 2026-12-11 11:41 CET (after primary run and blind replication; clarifications only, no change to primary cells)
- A1.1 PHYDA percentile-trigger p0: the text in §4 was ambiguous (1/R vs k/45). Both readings are reported (primary analysis 1/R; Codex k/45). Frequencies are identical and signs unchanged.
- A1.2 Zero-baseline CMIP6 models (k0 = 0): EPR is undefined. My median excludes them; Codex treats positive/0 as +inf. Both are reported. This affects only the secondary BFA R=10 percentile cells.
- A1.3 Continuity correction for logr: (k+0.5)/n (mine) vs (k+0.5)/(n+1) (Codex). The effect on Wilcoxon p is ≤ 0.002, with no Holm-side change.
- A1.4 Mechanical fixes before any result was used: a NaN-safe AOI weighted mean (PHYDA ocean NaN cells carry zero weight) and the year extraction for datetime64/cftime.

### Amendment 2 — 2026-12-11 11:45 CET (round 3; written BEFORE any round-3 download or computation; approved by supervisor 2026-12-11 11:42)
Everything here is in addition to §§1–9 and Amendment 1. All outputs PRELIMINARY; payout layer STYLISED (not ARC WRSI/NDVI). Seed 20261211, B = 2000 unless stated.

**A2.0 Headline rule.** Until ARC's recalibration practice is documented (A2.1), the absolute and percentile triggers are reported **side by side as co-headlines; neither is primary**. The Holm family of §5 is unchanged (12 tests); round-3 analyses are descriptive/sensitivity unless stated.

**A2.1 ARC recalibration evidence (desk review, no computation).** Search public ARC/partner documents (Africa RiskView technical notes/methodology, country Operational Plans, Risk Pool/Policy docs, the XCF brief, OPM evaluations, the UNDP premium-support report) for: frequency of recalibration of triggers/attachment points/ARV customisation; whether the baseline period is fixed or rolling. Output: notes/arc_recalibration_evidence.md with verbatim quotes, URL, page, and status "verified (fetched)" or "not verified". Nothing inferred is stated as fact. No contact with ARC.

**A2.2 Delta check (absolute trigger, CMIP6).** Confirm in code that the CMIP6 absolute threshold is the Weibull 1/R quantile of the **model's own** 1981–2014 JAS AOI series (§3a "C"), not the CHIRPS threshold. If not, fix, rerun, log. Output per model × SSP × period × trigger × cell: k0, n0, p0, kf, nf, f, EPR (data/r3_per_model_spread.csv) and a figure (figs/r3_per_model_spread.png). Diagnostic (descriptive): each model's 1981–2014 JAS AOI mean pr vs CHIRPS 1981–2014 mean (mean bias, %), and the model's future-minus-baseline mean change (%), to show whether mean change (not bias) drives the absolute result.

**A2.3 Large ensembles (internal variability).**
- Models/members (fixed now, chosen by size and member count from the Pangeo legacy catalog; plan file data/feasibility/r3_le_plan.csv): **CanESM5** r1–r16 i1p1f1, historical + ssp245 + ssp585; **MIROC-ES2L** r1–r20 i1p1f2, historical + ssp245, and ssp585 for the 9 members available (r2–r10). Same variables, boxes, windows and processing as round 2 (pr Sahel box mm/day; Niño-3.4 from ts). Estimated transfer about 4.8 GB (MIROC-ES2L r2i1p1f2 reused from round 2).
- Per member, the round-2 per-model quantities (absolute and percentile, all 5 cells, 2041–2070 and 2015–2040): p0, f, EPR, Δf = f − p0.
- **Decomposition (primary cells, 2041–2070, each trigger and SSP):** forced change = ensemble mean of Δf per LE model; internal variability σ_int = SD (ddof=1) of Δf across members, per LE model, and pooled σ_int = sqrt(mean of the two within-LE variances); multi-model spread σ_MM = SD (ddof=1) of Δf across the 15 round-2 models. Report internal share = σ_int² / σ_MM² (pooled; capped at 1 in interpretation, raw value reported), signal-to-noise = |mean Δf| / σ_int per LE model, fraction of members with EPR > 1 and < 1, and the percentile rank of the round-2 single member of MIROC-ES2L (r2i1p1f2) within the MIROC-ES2L LE. CanESM5 is a different configuration from round-2 CanESM5-CanOE; it is not used for that rank.
- Expected binomial-only SD of Δf (for comparison): sqrt(p(1−p)/34 + p(1−p)/30) at p = member-mean p0.

**A2.4 ENSO-skill weighting (sensitivity only).**
- Observed r_obs,c = Pearson r(JAS-mean CPC ERSSTv5 Niño-3.4 ANOM, CHIRPS JAS AOI) over **1981–2014** (no detrending, as §6.1). Model r_m,c = the round-2 historical 1981–2014 r (§6.2 processing, data/r2_enso_model_r.csv).
- Weight: z = arctanh(r); w_m,c = exp(−(z_m,c − z_obs,c)² / (2·σ²)), σ² = 2/(34 − 3); normalised to sum 1 per country. Effective number of models n_eff = 1/Σw².
- Weighted statistics per primary cell × SSP × trigger (2041–2070, 15 round-2 models): weighted mean of Δf; weighted median EPR (sort EPR ascending, NaN excluded with weights renormalised; the first value whose cumulative weight ≥ 0.5); weighted fraction with EPR > 1. Compared with unweighted. No test. BFA (gate failed) is computed but flagged.

**A2.5 Pool-level co-triggering.** Events at the primary R per country (TCD R4, BFA R4, NER R3), N_t = number of countries triggering in year t (0–3). Stylised pool: unit payout per triggering country, pool payout = N_t.
- Records: I = CHIRPS 1981–2025 absolute (§3a I); P = PHYDA per member 1001–2000 absolute (variance-corrected series vs mapped threshold, §3a P) and percentile (raw, §3b P); C = per model, absolute (model baseline threshold) and percentile, in 1981–2014 and 2041–2070 (both SSPs). Also the LE members (A2.3), descriptive.
- Metrics: P(N≥1), P(N≥2), P(N=3); pairwise co-trigger rate P(A∧B); lift = P(A∧B)/(P(A)·P(B)) (NaN if a marginal is 0); E[N]; Var(N) (population, ddof=0); variance ratio VR = Var(N)/Σ_i Var(I_i) (= 1 under independence; >1 means co-triggering raises pool payout variance); and P(N≥2) under independence = from the product of the marginals.
- Uncertainty: I — year-block bootstrap (block 5, B = 2000) 90% interval; P — median and 5–95% across members; C — multi-model median and 5–95% range, and change future − baseline per model with a Wilcoxon signed-rank test (descriptive, outside the Holm family).
- ENSO conditioning: I — El Niño years JAS ANOM ≥ 0.5 (n = 9) vs others: P(N≥2) and VR in each subset; C — model El Niño years (§6.2 definition, per period), pooled across models (counts summed), baseline vs 2041–2070. PHYDA has no ENSO conditioning (no Niño-3.4 reconstruction downloaded).

**A2.6 Replication.** A blind Codex run receives this PAP (with Amendments 1–2) and the data paths only. §7 criteria apply, plus: per-member/per-model counts identical; weights within ±0.001; co-trigger probabilities within ±0.005; VR within ±2%.

**A2.7 Downloads.** LE as in A2.3 (about 4.8 GB transfer; sizes listed in LOG.md before the download). No other round-3 downloads are planned except public ARC documents (A2.1, text/PDF, MB).

**A2.8 Outputs.** analysis/r3_*.py; data/r3_*.csv; figs/r3_*.png; notes/r3_results.md; notes/arc_recalibration_evidence.md; analysis/codex_r3/.

### Amendment 2 clarification A2.9 — 2026-12-11 12:00 CET (after round-3 run and blind replication; descriptive item only)
- A2.9 "Percentile rank" of the MIROC-ES2L r2i1p1f2 member (A2.3) was not defined. Both readings are reported: mine (share strictly below + half of other ties) and Codex's (scipy percentileofscore kind="rank"). They differ by one member (≤ 11 points at n = 9). No finding depends on it.
- A2.10 Diagnostic unit note (A2.2): the CHIRPS AOI series is mm/month (JAS mean of monthly totals) and CMIP6 pr is mm/day. The bias diagnostic converts by 92/3. Codex did the same independently. Thresholds and EPRs are unaffected.

### Amendment 3 — 2026-12-11 12:04 CET (round 4, final round before consolidation; written BEFORE any round-4 computation or search-based weighting; approved by supervisor 2026-12-11 12:02)
All outputs PRELIMINARY; payout layer STYLISED (not ARC WRSI/NDVI). Seed 20261211, B = 2000. No new model-weighting scheme (ENSO-skill weighting A2.4 stays the only sensitivity).

**A3.0 Headline rule.** Three trigger forms are reported side by side; none is primary: (a) absolute (fixed baseline, §3a), (b) rolling-30 percentile (§3b), (c) **expanding window — "closest reading of ARC practice (inference, not documented)"**. Basis (notes/arc_recalibration_evidence.md): ARV Technical Note p.10 ("…risk transfer parameter setting is revisited by each country, to the extent necessary, before each insurance renewal date") and p.12 (consistent historical values "going back to 1983"; "an over 30 year historical record"). The documents do not state the window rule; (c) is our inference.

**A3.1 Expanding-window trigger (c).**
- Start year S = 1983 for the instrumental (CHIRPS) and CMIP6 records (model-equivalent start: model year 1983 of the continuous historical+SSP series). For PHYDA, S = 971 (raw member PDSI, no variance correction, as §3b P), so that evaluation 1001–2000 always has ≥ 30 years.
- Minimum window: 30 years (years S … t−1). Year t fires if x_t < weibull_q(x_S … x_{t−1}, 1/R) (Weibull plotting positions, as §3).
- Premium priced in year t on the record to date: p0_t = #{s ∈ S … t−1 : x_s < thr_t} / (t − S). Window premium p0 = mean of p0_t over evaluated years. f = share of evaluated years that fire. EPR = f / p0; Δ = f − p0; sign as §4; incidence shares as §4.
- Evaluation windows: I 2013–2025 (13 y; underpowered, flagged); P 1001–2000 per member (median and 5–95% over members); C 2015–2040 and 2041–2070, per model (15 round-2 models) and per LE member (A2.3).
- Test (C, 2041–2070): per model logr = log(((kf + 0.5)/nf) / p0); Wilcoxon signed-rank across the 15 models (two-sided); Holm over a **separate family of 6** (3 primary cells × 2 SSPs). Secondary cells and 2015–2040 descriptive. Multi-model summaries as §5 (median EPR, 5–95% inter-model range, n models EPR > 1).

**A3.2 ENSO-skill weighting on (c).** Same weights as A2.4 (data/r3_enso_weights.csv definition; recomputed blind by Codex). Weighted median EPR, weighted mean Δf, weighted share EPR > 1; primary cells × SSP, 2041–2070.

**A3.3 LE decomposition on (c).** As A2.3, with Δf = f − p0 from A3.1 and σ_MM from the 15 models' (c) values; primary cells, 2041–2070.

**A3.4 Pool metrics on (c).** A2.5 metrics with (c) events at the primary R: I 2013–2025; P 1001–2000 per member; C 2015–2040 and 2041–2070 per model and SSP (model median, 5–95%). Change test: per-model 2041–2070 minus 2015–2040 for P(N≥2) and VR, Wilcoxon (descriptive).

**A3.5 ARC coverage weights (desk search, public only, no contact).**
- Search public documents (Risk Pools page rows in data/arc_risk_pool_rows_TCD_BFA_NER.csv, ARC annual reports, Risk Pool summaries, evaluations) for coverage limits, premiums, attachment points and participation by country and policy year. Record each figure with URL, page and status (verified = fetched and read; not verified) in notes/arc_pool_weights_evidence.md.
- Weight rule (fixed now): country coverage in a policy year = sum of all listed coverage (USD) for that country in that season across programmes (sovereign crop, rangeland, Replica WFP). Weight sets: (W1) each policy year in which ≥ 2 of TCD/BFA/NER have listed coverage, w_c = coverage_c / Σ coverage (0 if absent); (W2) all-season average: w_c ∝ mean over listed seasons 2014/15–2026/27 of coverage_c (0 in seasons not listed); (W3, fallback/participation) w_c ∝ number of seasons in which country c is listed. Equal weights (1/3) are the reference (= A2.5 scaled).
- Weighted stylised pool payout P_t = Σ_c w_c I_c,t (share of total cover). Metrics: E[P], SD[P] (ddof=0), VR_w = Var(P) / Σ_c w_c² p_c(1 − p_c), P(P ≥ 0.5).
- Records/triggers: I absolute 1981–2025 and expanding 2013–2025; P absolute and percentile 1001–2000 (member median); C 1981–2014 absolute and percentile, C 2041–2070 absolute, percentile and expanding (model median, both SSPs).
- If no country-year coverage beyond the Risk Pools rows is found, W1–W3 are computed from those rows and this is stated. Premiums and attachment points are recorded if public but not used in the weights.

**A3.6 El Niño co-triggering fidelity.**
- Per model (15) and per LE member: baseline 1981–2014, El Niño year = model JAS Niño-3.4 anomaly ≥ +0.5 (§6.2 processing, per period). Absolute and percentile triggers at primary R. P(N≥2 | El Niño), P(N≥2 | not), D = difference.
- Observed reference: CHIRPS/ERSST 1981–2025, absolute: 0.444 vs 0.167, D_obs = +0.278 (n El Niño = 9); also observed 1981–2014 (descriptive) and observed Fisher exact p for N≥2 vs El Niño.
- Summaries: median D across models; n models D > 0; n models D ≥ D_obs; pooled model-years; LE: share of members with D ≥ D_obs (a sampling-noise reference for one 34-y realisation).
- Pre-declared reading: if fewer than half the models have D > 0 **and** the multi-model median D < D_obs/2, the models are labelled "do not reproduce observed El Niño co-triggering"; then future El Niño-conditional P(N≥2) figures are reported only as model properties, and unconditional future P(N≥2) carries a caveat that a key observed source of pool co-triggering is missing from the models.

**A3.7 Replication.** Blind Codex run with the PAP (+ A1–A3) and data copies (including data/arc_risk_pool_rows_TCD_BFA_NER.csv and any verified extra figures) only. Criteria A2.6: counts identical; frequencies, p0, D within ±0.005; EPR, VR within ±2%; weights within ±0.001; Holm side and signs identical.

**A3.8 Outputs.** analysis/r4_*.py; data/r4_*.csv; notes/r4_results.md; notes/arc_pool_weights_evidence.md; analysis/codex_r4/; facts_sheet_v1.md.
