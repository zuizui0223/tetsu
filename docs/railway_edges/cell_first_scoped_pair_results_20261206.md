# Cell-first scoped railway pair habitat and biological context — verified 2026-12-06

## Authentic completed measurement
Run [47607842215](https://github.com/zuizui0223/tetsu/actions/runs/47607842215), job 145950428453, success, head d2638f581c5f99fca51170f73d56cdb817ee26bd, artifact 15969774874 ZIP SHA256 36a8b1f7826e1aa28ff17804cdbd9321883ff4d77f289f5da9c719c28029e429. Original geometry artifact 15968717830 SHA256 b3cda0cd9f1d284d224d5176852f44dd305cdb84a5d9b5dbace3da5424f17d4a. Both ZIP CRC and SHA independently checked. All 369 cell rows, geometry and scan counts, seed and exact 563 selected (cell, draw) IDs agree. All 224 tile receipts retained. 547 complete pairs (97.16%), 297 cells /40 original geographic blocks. Seven active and nine inactive insufficient nonrail background, no overlap in failed pair IDs, no substitutions. 250 cells with two complete pairs, 47 one-pair cells. 287 cells /30 blocks meet >=2 cells per block; both fixed biological models full rank, residual df247. Two-complete sensitivity 240 cells /27 blocks, residual df203. Geography remains dominated by Europe/North America.

## Frozen three-endpoint physical analysis
Equal pair within cell, then cell within original geographic block, equal block weights. Percentage-point active minus inactive difference of 80m disk minus 150–300m background fractions; Bonferroni block-t family 95%.

| Panel | Built | Grass | Tree |
|---|---|---|---|
| All 297 cells/40 blocks | +4.148187 [1.212293,7.084081] | -1.426739 [-7.464201,4.610723] | +2.919220 [-.549431,6.387870] |
| Two complete pairs, 250 cells/37 blocks | +3.867592 [.938911,6.796273] | -1.466788 [-5.944491,3.010915] | +2.421935 [-1.205864,6.049735] |

New outcome-blind local sampling supports the artificial-cover association; same 2021 WorldCover and 2026 map, not independent imagery or verified train operation. Grass and forest contrasts uncertain.

## Frozen biological-context model
Whole-cell 2023/24 mean AVONET habitat score (1 closed, 2 semiopen, 3 open) and author-scaled nonwoody mean height. Coefficients per +0.10 adjusted local built-cover difference. Within-block equal weights, two-taxon Bonferroni cluster-score block-t 95% intervals, original fixed adjustment variables. No fallback, no changed thresholds.

| Panel / model | Bird | Plant |
|---|---|---|
| 287/30 unadjusted | -.00894719 [-.02696897,.00907458] | +.00522126 [-.00193698,.01237950] |
| 287/30 fixed context | -.00918125 [-.02537323,.00701072] | +.00424765 [-.00135665,.00985195] |
| 240/27 two complete, unadjusted | -.01556091 [-.04522349,.01410167] | +.00708982 [-.00389137,.01807102] |
| 240/27 two complete, fixed context | -.01393124 [-.03870152,.01083905] | +.00458484 [-.00182701,.01099669] |

All interval estimates uncertain. Plant sign is opposite to hypothesized negative height association; do not claim supported positive association. Do not interpret as evidence for equivalence or lack of local biological responses. Reuse of previously observed broad biological outcomes, not independent biological replication. Source inputs verified. Frozen fit script SHA256 091ccaca3270ededa9bcfa0fd5070f6723cb5fa57e18750ef1c30aa9f3b50f7f; only actual archive member filename changed. Independent weighted full block-intercept regression reproduces all 24 coefficient/limit scalar checks, max abs error 1.8944e-15. Frozen JSON key two_complete_cells overwrites scalar count with secondary model object; raw 250 count is preserved as physical_two_complete.cells and audit diagnostic; no numerical consequence.

## Descriptive spatial consistency of local habitat contrast
250 two-complete cells, sort by original selected draw order, compare distinct local pairs. Equal-cell mean adjusted built contrasts first/second +5.2558/+3.9440 pp. Pearson r=-.016416, mean absolute difference 16.0923 pp, median 9.1113 pp, 90th percentile 44.9606 pp. Both nonzero same sign 44.8%, opposite 32.8%, one zero 18.4%, both zero 4.0%. 240 cells/27 multiply supported blocks, equal-block raw r=.003985, within-block centered r=-.043002. These are spatial differences between separate local sites, not technical repeatability of a measurement. Low agreement could reflect within-cell habitat heterogeneity and classification/geometric limitations; two pairs per cell do not estimate a precise latent cell mean. No post-hoc attenuation correction or significance rescue. Mean physical effect can be robust while the between-cell predictor is poorly characterized.

## Decision
Stop additional exploratory regression subdivisions of this fixed biological panel. Supported physical conclusion: mapped active candidates have stronger local artificial-cover concentration than mapped inactive candidates. Unsupported cross-scale mechanism: local built-cover excess explains broad plant stature or bird habitat affinity. Broader trait associations remain descriptive; cannot equate local artificial cover with ecological openness, causal mediation, movement or actual recovery. For a distinct future study, estimate spatial heterogeneity with prespecified denser within-cell sampling or directly sample local biota at matching sites; do not use additional sampling to chase significance on this panel. Main unchanged.

User reproducibility bundle tetsu_cell_first_results_20261206.zip SHA256 30bbdd5baacc0d3054f24dc487501a1017b52d791e3cb46f18077d10db57ed54, CRC checked, contains exact geometry/measurement archives, authenticated macro aggregate inputs, original/final executable fit, independent audit code and both JSON outputs. No raw site coordinates or occurrence records uploaded to GitHub.
