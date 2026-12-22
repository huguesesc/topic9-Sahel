# ARC pool coverage and weights for TCD, BFA and NER — desk evidence (PAP A3.5), 2026-12-11 12:10 Europe/Paris
Public sources only; no contact with ARC. Local copies are in data/raw/arc_docs/.
- **V** = verified: fetched and read on 2026-12-11.
- **NV** = not verified.

## Source used for the weights
**V. ARC Risk Pools page, https://arc.int/risk-pools** (HTML; no page numbers).
- First fetched in round 1 (rows saved to data/arc_risk_pool_rows_TCD_BFA_NER.csv).
- Re-fetched 2026-12-11 (data/raw/arc_docs/risk_pools.html, HTTP 200). Spot-checked rows match the CSV, e.g. "TCHAD CROP $3,592,996", "NIGER $7,015,720", "BURKINA FASO $8,000,000 $4,454,244", "REPLICA WFP BURKINA FASO $7,185,705 $7,185,705".
- The page lists seasons 2014/2015 to 2026/27.

Country coverage by season (USD; sum of all listed programmes: sovereign crop, rangeland, Replica WFP), computed from those rows. PRELIMINARY arithmetic on verified rows.

| Season | TCD | BFA | NER | Note |
|---|---|---|---|---|
| 2014/15 | — | — | 30,000,000 | NER payout listed: 3,463,409 |
| 2015/16 | — | — | 30,000,000 | |
| 2016/17 | — | 10,000,000 | 30,000,000 | |
| 2017/18 | — | 7,000,000 | — | |
| 2018/19 | — | 6,000,000 | — | |
| 2019/20 | 1,200,000 | 11,397,760 | 8,322,570 | the page lists two NIGER and two REPLICA BFA rows; summed as listed (possible duplication, not resolved) |
| 2020/21 | — | — | — | no row for these three |
| 2021/22 | — | 3,018,474 (Replica) | 7,000,000 | |
| 2022/23 | 3,254,390 | 7,185,705 (Replica) | 5,975,775 | payouts: NER 4,616,695; BFA Replica 7,185,705 |
| 2023/24 | 2,631,330 | 15,627,381 | 8,998,905 | payouts: BFA 4,454,244; BFA Replica 2,628,004 |
| 2024/25 | — | 6,363,609 (Replica) | — | |
| 2025/26 | — | 7,236,026 | 4,477,306 | |
| 2026/27 | 5,297,389 | 8,790,432 | 7,539,598 | |

## Other figures found (recorded; not used in weights)
1. **V.** ARC Agency Annual Report 2023, p.19 (https://www.arc.int/sites/default/files/2024-06/ARC%20Annual%20Report_2023.pdf), table "Number of vulnerable people and Sum Insured, 2023":
   - "Chad 8,262,492 3,709,188" (crop / rangeland people).
   - "Niger 7,983,385 $43,102,119" (crop people / rangeland sum insured).
   - "Burkina Faso 6,039,282 $184,867,112". The same page also prints "$84,867,112" for Burkina Faso rangeland, so the layout is garbled and the figures inconsistent.
   
   These are people protected and rangeland sums insured, not coverage limits comparable with the Risk Pools page. Not used.
2. **V.** ARC Ltd Integrated Annual Report 2024, p.8 (https://arcltd.org/wp-content/uploads/2025/10/ARC-report-2024-English-rev.pdf):
   > "Burkina Faso, Côte d'Ivoire and Senegal rejoined the pool" (2023).
   
   p.122: 2024 drought claim payouts "for $52,381,480 to Burkina Faso, Madagascar, Malawi, Mozambique, Zambia and Zimbabwe". There is no per-country split.
3. **V.** OPM Impact Evaluation #1 (2025), pp.125–126 (https://www.opml.co.uk/sites/default/files/2025-02/arc-ia1-evaluation-report.pdf), payout table rows:
   - "Burkina Faso Drought Replica 8 $1.19 … Basis risk incident"
   - "Niger Drought 8 $2.2 … Basis risk incident"
   - "Niger Drought 9 $4.6"
4. **V.** OPM evaluation (2017), p.53:
   > "In Niger, a payout of $3.34 million was released by ARC"
   
   The Risk Pools page lists 3,463,409 for 2014/15; not reconciled.
5. **V.** ARC Ltd Burkina Faso case study (https://arcltd.org/burkina-faso/):
   > "Burkina Faso signed up for a parametric climate-change insurance contract in 2019 through an ARC Ltd. Replica policy."
   
   > "The May 2021 to December 2021 drought triggered a payout of close to USD 1.2 million to the WFP"
   
   The Risk Pools page lists no 2021/22 payout; not reconciled.

## Not found / not verified
- **Premiums by country and year:** none found in fetched public documents for TCD, BFA or NER.
- **Attachment points by country and year:** none found. The only general statement is OPM 2017 p.47: "All the policies that have been taken out through ARC have had 1 in 5 year, or lower, attachment points."
- **NV:** AfDB Niger ADRiFi appraisal report (the fetch got a 403); WFP Macro Insurance Factsheet Nov 2023 (the fetch got a 403); ARC Ltd Annual Report 2023 PDF (fetched, but the PDF text layer failed to extract).

## Weight sets (A3.5 rule; data/r4_arc_weight_sets.csv)
- **W1:** one set per season with ≥ 2 of the 3 countries listed (2016/17, 2019/20, 2021/22, 2022/23, 2023/24, 2025/26, 2026/27).
- **W2:** mean coverage per country over 2014/15–2026/27 (0 when not listed). Shares: TCD 0.054, BFA 0.363, NER 0.582.
- **W3:** participation counts (seasons listed: TCD 4, BFA 10, NER 9). Shares: 0.174, 0.435, 0.391.
- **Reference:** equal weights.
- **Coverage by season** (verified Risk Pools page rows) is the only public country-year coverage found. Premiums and attachment points: **not found**.
