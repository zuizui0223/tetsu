# Within-cell railway habitat heterogeneity — 2026-12-06

## Scope and authentication
Retrospective physical diagnostic motivated by the already documented low between-pair agreement; not an original confirmatory endpoint. Exact source ZIPs from geometry run 47605072927, artifact 15968717830, SHA256 b3cda0cd9f1d284d224d5176852f44dd305cdb84a5d9b5dbace3da5424f17d4a and measurement run 47607842215, artifact 15969774874, SHA256 36a8b1f7826e1aa28ff17804cdbd9321883ff4d77f289f5da9c719c28029e429 verified locally, CRC pass. Replayed all 369 cell metadata rows and 563 selected draw IDs, 547 complete pairs in 297 cells/40 blocks, and all original physical means and family intervals (original built +4.148187 pp, two-complete built +3.867592 pp). Between-pair built contrast Pearson r=-.01641558 reproduced. No new imagery or biological regression.

Fixed 250 cells with two complete pairs, 37 continent x geographic blocks. Both spatially distinct sites per mapped status. Equal cell weighting within block, equal block weights. Primary three-endpoint family fixed before the new numerical computation: (1) near 11-class probability composition total variation (TV=half L1), active minus inactive; (2) difference of near-minus-background TV, active minus inactive; (3) absolute between-site difference of built near-minus-background excess, active minus inactive. Bonferroni block-t intervals, no threshold changes. Signed residual vector and squared identity descriptive only. Initial local script SHA256 59c8fc6d1223125ca3f578ab25abeb42b3803dc1050687e62a9331e75d6bb87c; subsequent addition of descriptive prevalence of original mean did not change primary calculation (final script c4f73dbd4a6ee5c3900786961daabdfc6e10eaee9be1e3416c99f03bf4f88e34).

## Results
| Endpoint (pp) | Active | Inactive | Difference, family95 |
|---|---:|---:|---:|
| Near composition TV |40.99670|46.30447|-5.30778 [-13.77238,3.15682]|
| Background composition TV |39.92598|42.00119|descriptive only|
| Near minus background TV |1.07072|4.30328|-3.23257 [-11.14347,4.67834]|
| Built excess absolute between-site difference |11.87378|8.05351|+3.82026 [-.85102,8.49155]|

None of the three family intervals exclude zero. Leave-one-block-out point ranges pp: -6.5454 to -3.7846, -4.6682 to -2.1308, +3.2354 to +5.1301. Not evidence of equivalence. Excess-vector half-L1 0.369204 active vs 0.360117 inactive (not probability TV). Half squared between-site difference of paired built contrast, identity equal-block weighted: active component .01666854 + inactive .01279260 - cross product .00173743 = .02772371 (fraction squared). Both statuses contribute to variation; not independently estimated population variance components.

## Prevalence of the already supported average physical association
Descriptive, added after main new diagnostic, no additional inferential search. All 297 complete cells, mean pair contrast within each cell: 198 positive,85 negative,14 zero within 1e-10. Equal-block-weighted fractions 61.4318%,32.6021%,5.9661%; block mean signs 30 positive,9 negative,1 zero. Equal-cell median +2.61194 pp, IQR [-.77192,11.11457], 10th/90th percentiles -8.57035/+19.78016 pp. These are observed sign counts, not independent significant local effects. Positive average does not imply a homogeneous or universal site-level footprint.

## Interpretation and decision
The physical average remains supported, but neither greater nor lower within-cell landscape heterogeneity is established. Two pairs represent different spatial locations and their intersite distances by status were not explicitly matched. Background and near zones are different measurement supports; their TV difference is descriptive context comparison, not causal adjustment. 235/250 cells are Europe/North America. 2021 imagery vs 2026 status. No actual operation, management mechanism, temporal recovery or biological homogenization verified. Do not re-fit the same broad biological responses or seek significance via further subdivisions. A distinct next question would need independent distance-stratified sampling to characterize the spatial scale of local habitat turnover, or site-matched vegetation/animal observations; this analysis alone does not establish the required sampling density. Main unchanged.

User-side reproducibility archive tetsu_habitat_heterogeneity_20261206.zip SHA256 f539258440f2e29f5ccca63f4c0481de2b32253a44dd1070eef79c1d6bf45476, CRC checked; includes executable Python, complete cell-level derived outputs, authenticated two aggregate input archives, and README. No raw coordinates or biological records uploaded.
