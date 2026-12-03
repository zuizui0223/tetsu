# Seed mass and height: Czech validation and spatiotemporal transfer (2026-12-04 JST)

## CzechVeg direct context comparison
[Successful source CI 46657310294](https://github.com/zuizui0223/tetsu/actions/runs/46657310294), artifact 15494741101, SHA256 a7855648abb55e159d15e4b1fe6ccf7b4b70df7341113acdb38bee6942d84a89 verified, CRC passed. Both original CSV checks and previous height/SSD result replay passed.

Broad habitat/locality labels; equal publications and original region/decade/area strata. At >=5 perennial dual-trait species and 50% eligible coverage, 24 studies, 29 blocks, 141 rail-context and 347 road-context plots, 433 species: rail-road plot mean seed +0.00673 [-0.05014,0.06360], height -0.02582 [-0.05688,0.00523]. Within-block balanced relative recorded prevalence, seed slope conditional on height +0.00293 [-0.04544,0.05130], p=.9014. Relaxed 3/25%: 28 studies, 163/388 plots, 438 species, seed slope +0.02236 [-0.02553,0.07025]. Absolute prevalence difference and incidence weighted slopes also inconclusive. Strict habitat labels alone only 2/4 publications; descriptive. No independent confirmation of the Slovenian large-seed pattern, and not an identical habitat contrast.

## New transfer test
Existing 225-cell/28-block five-trait complete-case perennial panel (Europe 139, N America 75, Asia 11). Same frozen source archive and prior model replay error 3.475e-14. Train 2023-24 with test block withheld, test 2025. Target within-block centered focal-minus-regional-pool trait mean, not absolute trait forecast. Buffered analysis additionally excludes training centers within Chebyshev distance four grid indices of test centers, avoiding potential radius-2 reference neighborhood overlap. All 28 folds estimable, training 149-217 cells and 23-27 blocks. Observer halves trained separately, losses averaged. Baseline controls include climate, effort, land cover, population and subway/tram; exclude normal active/inactive railway and road length. Compare addition of each mode and full model on identical support.

| Buffered observer halves, % held-out MSE reduction | Height | Seed mass | Arithmetic size mean |
|---|---:|---:|---:|
| Road vs baseline | +18.08 | +2.49 | +14.03 |
| Normal rail vs baseline | +5.60 | -3.85 | +1.67 |
| Full vs road | -2.05 | -5.82 | -4.66 |
| Full vs baseline | +16.40 | -3.19 | +10.02 |

Positive = improvement. Road vs baseline improves height in 18/28 folds, seed 16/28. Full vs road improves seed in 10/28. Full model conditional R2 height .135, seed -.329; road-only seed R2 -.256. Full-observer buffered road vs baseline height +3.99%, seed +3.47%; full vs road -5.82%, -7.67%. Unpenalized full vs road seed MSE reduction negative in all eight block-CV panels (two observer supports x focal/delta x buffered/unbuffered). Continent holdout full vs road seed reduction Asia -26.75%, Europe -28.90%, N America -28.02%. Continental extrapolation unstable. Fixed ridge penalties .01/.1/1 on unit L2 training columns, no tuning: seed full vs road -3.22/-0.22/+1.28%; all three seed full R2 negative (-.213/-.119/-.030). Regularization changes small gains but not robust predictive skill. No claim of no biological effect from lack of prediction.

## Interpretation and reproducibility
Evidence supports a selected-sample landscape association with height more than a transferable rail-specific seed-mass signature. Even height gains depend on model and continent. Species pool outcomes are derived from nearby observations, not undisturbed counterfactuals. Coverage/225-cell geography selected with all years, so retrospective conditional transfer, not prospectively independent validation. Test outcomes centered using observed held-out block mean defines relative prediction. Overlapping folds not independent, no p-values. No causal mode, seed transport or establishment inference. Preserve Slovenia as a local finding; no new raw biological data.

Complete local code, fold-level JSON, source inputs and Czech CI artifact packaged in user-side tetsu_seed_size_transfer_20261204.zip (SHA256 2664d7bc1032f90f2ff48cf3d104604afec0a6be32cf566f7c7a672aed39b972; CRC pass), not uploaded to repository. Main unchanged.
