# Butterfly coverage-selection and refit audit — verified results (2026-12-01)

[Successful workflow 46647494442](https://github.com/zuizui0223/tetsu/actions/runs/46647494442), frozen analysis commit `8f9974745b9305ca032d6155d9c70848d66dcb72`; [artifact 15488316673](https://github.com/zuizui0223/tetsu/actions/runs/46647494442/artifacts/15488316673), reported ZIP SHA256 `10453fd4772c072f55092da2532e86589133d55926c42d698b60fb874c4bb44e`. Original annual fits and prior held-out MSEs replayed (maximum MSE absolute error 4.34e-19). Identical retained cell outcomes and predictor values after recentering verified to maximum absolute error 6.82e-13. No new observations.

## Selection structure

100-km land80 native butterfly support: broad coverage25, 686 cells / 64 blocks; strict coverage50, 513 cells / 42 blocks. Strict is an exact subset, not a different measurement of trait values in the same cells. Of 173 removed cells, 117 lie in 22 entirely removed blocks and 56 lie in retained blocks.

| Region | Broad | Strict | Excluded |
|---|---:|---:|---:|
| North America |319|225|94|
| Europe |248|243|5|
| Asia |75|43|32|
| South America |28|0|28|
| Africa |12|2|10|
| Oceania |4|0|4|

## Predictive gain decomposition

Relative held-out MSE gains in percent, positive improves prediction. All comparisons use the prior primary ridge penalty .1, centered within test block, equal block weights, fixed source years 2023/24. For broad-trained evaluation, training excludes the entire held-out block, including its removed cells. The two removal orders are averaged; changes are arithmetic contributions, not causal variance fractions.

| Contrast and evaluation | Broad refit | Strict evaluated with broad training | Strict refit |
|---|---:|---:|---:|
| Rail given road, spatial |+0.159|+2.981|+5.347|
| Rail given road, cross-year |-.191|+1.731|+1.827|
| Split vs total, spatial |+.500|+2.871|+4.809|
| Split vs total, cross-year |+.093|+1.643|+1.624|
| Active given road/inactive, spatial |+.049|+2.006|+4.305|
| Active given road/inactive, cross-year |+.294|+1.956|+4.413|

| Change, percentage points | Block removal | Within-block selection | Refit | Total |
|---|---:|---:|---:|---:|
| Rail given road spatial |1.249|1.573|2.366|5.188|
| Rail given road cross-year |.920|1.002|.096|2.019|
| Split vs total spatial |.900|1.472|1.937|4.309|
| Split vs total cross-year |.503|1.047|-.019|1.531|
| Active incremental spatial |.930|1.028|2.299|4.257|
| Active incremental cross-year |.723|.939|2.457|4.119|

Rail-given-road refitting on all cells of retained blocks alone yields +1.010% spatial / -.448% cross-year, not the strict result. For strict evaluation with broad training, conditional fixed-fold loss-resampling ranges: rail given road spatial [+.537,+5.814]%, split vs total spatial [+.622,+5.428]%, active given road/inactive cross-year [+.168,+4.626]%. For strict refits, corresponding ranges include zero: rail spatial [-2.773,+10.881]%, split spatial [-2.398,+9.598]%, active spatial [-.227,+8.746]%, active cross-year [-.109,+9.230]%. These are descriptive resampling of fixed fold losses, not full uncertainty intervals accounting for overlapping training samples.

## Block-matched random subsets

399 draws fix the 42 retained blocks and their exact cell counts, selecting among the original broad cells. Each draw evaluated using both fixed broad-trained models and refitted models. Empirical tail counts are descriptive, not randomization-test p-values.

| Contrast | Actual strict refit spatial gain | Random refit median | Random 2.5–97.5% | Draws >= observed |
|---|---:|---:|---:|---:|
| Rail given road |5.347%|.450%|[-2.658,3.742]%|1/399|
| Split vs total |4.809%|.464%|[-1.826,2.980]%|0/399|
| Active given road/inactive |4.305%|.454%|[-2.060,3.438]%|3/399|

Fixed broad-trained evaluation: rail spatial +2.981% (random median +1.046%, 2/399 >= observed), split spatial +2.871% (median +1.036%, 2/399), active spatial +2.006% (median +.788%, 11/399). Active incremental cross-year actual +1.956% fixed (12/399), +4.413% refit (6/399); rail and status split strict refit cross-year each 46/399 >= observed. All draws succeeded. The strict sample is predictively unusual beyond block-count composition, but the gate is nonrandom and may depend on geography, sampling, trait composition and other confounders. No formal randomization significance or causal coverage effect.

## Interpretation and next test

The higher-coverage butterfly candidate is not explained by geographic block selection alone. Within-block selection and model refitting matter, and the selected cells retain greater rail-status information even when trained on the broad sample. This is stronger descriptive evidence than the previous bird reversal, which was largely reproduced by geographic block selection. It is NOT a globally general biological effect: original broad panel is near zero; strict coverage is heavily Europe/North America; predictive uncertainty remains. Do not claim coverage improves measurement on identical cells. The analysis establishes a selected-support predictive association, not recovery following closure, disturbance causation, or actual railway operation.

Independent chronological closure audit already exists: [US STB/GLC_FCS30D run 45952064159](https://github.com/zuizui0223/tetsu/actions/runs/45952064159) has 89 abandoned and 45 railbanked dockets with complete outcome support. Forest near-minus-background post5-minus-pre5 estimate +0.000819 [-0.006252,0.007891] for abandonment and -0.000820 [-0.010671,0.009030] for railbanking; matched pathway comparison fails overlap (6 pairs/5 blocks). This does not independently establish forest recovery. [Japan temporal pilot](https://github.com/zuizui0223/tetsu/actions/runs/45952064051) failed support (20 groups/11 blocks; no raster extraction). Legal completion is not last-train date.

Next priority: decompose the high-coverage gate into documented trait availability, butterfly known-species count, observation effort and region, with all cell-level support fixed before comparing status increments. Independently compare fine-scale forest-edge structure with actual mapped active/inactive segments, using matched landscape and source-defined operational-status/closure chronology. Existing 100-km edge-affinity CWM does not measure local edge use. No eBird, no new raw census, main unchanged.
