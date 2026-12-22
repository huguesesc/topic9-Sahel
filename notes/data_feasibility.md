# Data feasibility, topic 09 (round 1) — 9 Dec 2026, Europe/Paris

All probes anonymous (no login, no sign-up, no data request, no credential). Verdict scale: **GO** = usable now; **PARTIAL** = usable with stated limits; **NO** = not obtainable without contact/sign-up. Raw probe artefacts are in data/feasibility/.

## Download log (limit ~5 GB)
| Item | Size | Kept? |
|---|---|---|
| CMIP6 Pangeo catalog CSV (data/feasibility/pangeo-cmip6.csv) | 80.75 MB | yes |
| One CMIP6 .zmetadata (MPI-ESM1-2-LR ssp585 pr) + GCS object listing | 10 KB + listing | yes |
| PHYDA ensemble directory index (HTML) | 4 KB | yes |
| PHYDA ensemble: one chunk read by HTTP byte range (feasibility probe only; not analysed) | 2.87 MB | no |
| ARC / CCRIF / OPM / KfW / UNDP / World Bank PDFs fetched to /tmp for text search and ARC/CCRIF HTTP checks | about 100 MB in total | no (temporary) |
| Copied from topic 03 (no download): analysis/partB_*.py (3 files), data/partB_*.csv (4 files) | small | yes |
Total new network transfer is well under 1 GB; nothing in the ≥100 MB class was kept.

## 1. ARC (African Risk Capacity)
| Source | What it gives | Access tested | Verdict |
|---|---|---|---|
| Risk Pools page https://arc.int/risk-pools | Per pool and season (2014/15 to 2026/27): participating countries, coverage (USD), payouts (USD), "insured people". Headline totals on the page: US$1.74 B coverage, US$206.1 M payouts, 318 contracts across 13 pools, 20 member states. | HTTP 200, text fetched. 35 Chad/Burkina Faso/Niger rows saved to data/arc_risk_pool_rows_TCD_BFA_NER.csv | **GO** for contract-level coverage and payouts, **with data-quality flags** (below) |
| Africa RiskView Technical Note https://africariskview.org/Content/Technical-Note_en.pdf (1.3 MB) | Method: satellite rainfall → WRSI crop-water index → people affected → modelled drought response cost (MDRC). No attachment, exhaustion or premium numbers per country in the text (keyword search for "attachment" and "exhaustion": 0 hits). | HTTP 200, read | **PARTIAL**: method yes, country parameters no |
| ARC Ltd annual reports (2023 read in part; 2024 PDF https://arcltd.org/wp-content/uploads/2025/10/ARC-report-2024-English.pdf HTTP 200, 20.3 MB, not yet read; the page fetch tool failed on it, curl header OK) | Gross written premium (2023: US$56.1 M), net income, payouts per year, pool-level narrative | HTTP 200 | **PARTIAL**: aggregates only |
| ARC Ltd presentation (Jan 2026) https://www.agri-pdb.org/wp-content/uploads/2026/01/arc-ltd-presentation.pdf | Since 2014: US$1.5 B coverage, US$132 M "smart premium subsidies", US$255 M gross written premium, US$242 M claim payouts. Drought index: WRSI for crops plus NDVI for rangeland; modelled-loss structure; pay at end of season. | HTTP 200, read | **PARTIAL**: useful aggregate for the burden question |
| Premium subsidy data: CDP/UNDP 2024 (vulnerable countries' share 26–29 % of ARC premium since 2020); KfW 2023 (EUR 29.1 M through the premium-subsidisation facility) | Share-of-premium by payer | PDFs read | **PARTIAL**: aggregates, no per-country premium |
| Per-country attachment/exhaustion, premium, reinsurance, ARV country customisation files (operational plans, final implementation plans) | Needed for exact replication | Not found in any public document read | **NO** without contact (not attempted: outreach is barred) |
| Africa RiskView software itself | The model | Home page returns HTTP 200; whether data/model can be run without a member-state account was **not tested** (no sign-up allowed) | Unknown / treat as **NO** |

**Data-quality flags (do not reconcile silently):**
- Page totals differ across ARC sources: US$206.1 M payouts disbursed (Risk Pools page) vs US$242 M claim payouts (Jan 2026 presentation) vs "+US$170 million" total claims in a 2023 report snippet. Dates/definitions differ; unreconciled.
- The Risk Pools table is incomplete or inconsistent in places: the "Insured people" column repeats the coverage figure in several rows; the table lists no 2022 Burkina Faso sovereign payout although an ARC Ltd 2022 case-study snippet lists one (US$1.19 m) — not reconciled.
- PRELIMINARY descriptive count from the saved rows (data/arc_risk_pool_rows_TCD_BFA_NER.csv, 35 rows; rows are what the page lists, not a complete panel): payout > 0 in 3 of 16 Burkina Faso rows (2023/24 sovereign US$4.45 M; 2023/24 Replica WFP US$2.63 M; 2022/23 Replica WFP US$7.19 M), 2 of 14 Niger rows (2014/15 US$3.46 M; 2022/23 US$4.62 M), 0 of 5 Chad rows (2019/20, 2022/23, 2023/24, 2026/27 crop and rangeland). Not a payout frequency estimate (multiple programmes per season, unequal coverage, incomplete years).
- All three countries are listed in the 2026/27 pool (Chad crop US$3.59 M + rangeland US$1.70 M; Niger crop US$5.03 M + rangeland US$2.51 M; Burkina Faso crop US$6.77 M + rangeland US$0.52 M + WFP Replica US$1.50 M).

## 2. CCRIF SPC
| Source | What it gives | Access tested | Verdict |
|---|---|---|---|
| Annual reports (2022/23, 2023/24 PDFs) | Coverage (US$1.14 B in 2023/24), premiums, payouts per event, reserves, policy structures | HTTP 200 (36 MB for 2023/24) | **GO** for aggregates |
| Payouts page https://www.ccrif.org/aboutus/ccrif-spc-payouts | Event-level payouts since 2007 (total listed US$389.9 M to Nov 2024 in the search extract) | HTTP 200 | **GO** |
| TC model annex PDFs (CCRIF Tropical Cyclone Model); country risk profiles | Parametric loss-model documentation (modelled loss from wind and surge; policies pay on modelled loss) | Listed by search; PDF https://www.ccrif.org/sites/default/files/riskprofiles/TC_Annex1_r2.pdf not downloaded | **PARTIAL** (documentation yes; model code and exact attachment points per member not seen) |
Relevance: Caribbean/Central America tropical cyclone and rainfall; a comparator for "storm" frequency shifts, not for Chad/Burkina Faso/Niger. Keep out of round 2 unless the supervisor wants a storm arm.

## 3. CMIP6 open cloud stores
| Store | Test | Result |
|---|---|---|
| Google Cloud `gs://cmip6` (Pangeo) | Anonymous HTTPS GET of the catalog and the GCS JSON API object listing | **Works.** Catalog 514,818 rows, newest version tag 20211207, file dated 28 Jun 2022 → this is the legacy/frozen catalog; later-published CMIP6 data may be missing (not checked). |
| Catalog content (Amon pr) | Filter in pandas | 37 models have historical + ssp126 + ssp245 + ssp370 + ssp585 monthly pr; 34 of them also have monthly tos (Niño-3.4 can be computed). 326 ssp585 pr stores; 44 models have historical + ssp245 + ssp585. Daily pr under ssp585: 38 models. Multi-member models: EC-Earth3 58, CanESM5 50, MIROC6 50 ssp585 members. |
| One store (MPI-ESM1-2-LR ssp585 r7i1p1f1 pr) | List objects, read .zmetadata | 25 objects, 63.2 MB total, array 1032 months × 96 × 192, float32, blosc, chunks (516, 96, 192) = half the time axis × the whole globe. A regional subset therefore does not reduce transfer below whole chunks. |
| AWS `s3://cmip6-pds` | Anonymous S3 XML listing | **Works** (CMIP6/ScenarioMIP/... listed). |
| AWS `nex-gddp-cmip6` (NASA downscaled, 0.25°, daily) | Anonymous S3 listing | **Works** at model level; pr/tasmax etc.; no tos (ENSO index must come from the raw CMIP6 stores). Not probed further. |
| Python tooling in /workspace/.venv-rm | import test | fsspec, h5py, xarray, netCDF4, h5netcdf, scipy, aiohttp present; **zarr and gcsfs missing** (a pip install into the venv is needed before zarr reads; not done). |
Cost estimate (PRELIMINARY, from the one store above): about 0.06 GB per global monthly pr run per experiment for a T63-class model; higher-resolution models are larger. For about 15 models × (historical, ssp245, ssp585) × 1–3 members, plausible total is roughly 3–6 GB, so list object sizes first and log any download before fetching. **Verdict: GO** for monthly pr and tos; daily pr (needed for WRSI-type indices) is **PARTIAL** (38 models, larger).

## 4. PHYDA paleo product
| Item | Result |
|---|---|
| Zenodo record 1198817 | HTTP 200 (API). Three 4.07 GB ensemble-mean/spread files (as used in topic 03). |
| Ensemble server | Directory listing at **https://clifford.ldeo.columbia.edu/nsteiger/recon_output/phyda_ens/** returns **HTTP 200** (9 Dec 2026, 14:27 Europe/Paris). The same path over **http://** returns **HTTP 500**, which is probably what topic 03 hit. Twelve files (2018-11-28): ensemble pdsi, spei, tas (JJA, DecFeb, AprMar; about 22 GB each) and indexvars (113 MB each). |
| JJA PDSI ensemble file | Content-Length 23,121,207,859 bytes (about 21.5 GiB), **Accept-Ranges: bytes**, 206 on a range request. HDF5/netCDF4. Variable pdsi_ens (100 members, 2000 years, 96 lat, 144 lon), float64, uncompressed, chunks (10, 223, 10, 16), about 2.87 MB each. lat −90…90, lon 0…357.5. |
| Subset cost | A Sahel box 10–24°N, 355–25°E touches lat chunk rows 5–6 and lon chunk columns 0 and 8, i.e. about 10 member-chunks × 9 time-chunks × 2 × 2 = 360 chunks ≈ 1.0 GB (estimate, not yet fetched). One chunk was read with h5py + fsspec in 1.5 s using 2.87 MB. |
| Verdict | **GO**: the topic-03 resume condition ("ensemble server reachable") is met over HTTPS. Reading real members would replace the pseudo-ensemble in analysis/partB_return_periods.py. Planned download, if approved: about 1 GB for PDSI (+ about 1 GB for SPEI), to be logged. Topic 03 files were not touched. |

## 5. Instrumental rainfall and outcome data (already in hand or open)
- CHIRPS JAS area means for the Chad, Burkina Faso, Niger (and Mali) trigger areas, 1981–2025: copied as data/partB_chirps_jas_aoi.csv (topic 03, anonymous IRI Data Library). **GO.**
- PHYDA Sahel subset (ensemble mean/spread): data/partB_phyda_aoi.csv. **GO.**
- Basis-risk outcome data (population in IPC/CH Phase 3+): FEWS NET downloads anonymously per topic 03 notes; not re-tested here. **PARTIAL** (coverage and comparability across years to be checked in round 2).
- Product change as a non-stationarity source: OPM 2025 documents the 2021 ARC2 quality loss; WFP documents CHIRPS2 chosen for Burkina Faso customisation (search extract, March 2023 workshop; not read in full).
