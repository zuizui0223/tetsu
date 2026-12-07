# HWI boundary vegetation connectivity versus rail reach: frozen prediction results (2026-12-07)

## Status
Completed the analysis specified in hwi_boundary_vegetation_continuity_frozen_20261207.md. No tuning, alternative masks, additional biological response, or selection of a new primary analysis. All four predeclared incremental-prediction gates failed. The 537-boundary HWI sharing association is a separate observational result and is not replaced by these predictions.

## Provenance and numerical audit
- Measurement: run 47730499573, job 146338531982, artifact 16022585926. 4,818/4,833 complete windows, 529/537 complete boundaries, 72 blocks, 28 active-varying blocks. Eight excluded boundaries had 15 incomplete-class-grid windows; missing windows were never coded as disconnection. 332 source tile receipts.
- Exact input archive SHA-256: tetsu_hwi537_frame.zip 808f304ca21276b6c0f76d8ee4ed802d68a7b2088f7e099c8ff72e0f5f5b5f6f; tetsu_hwi_component_reach.zip 2cfa675e1a5038d369210ff7d12563e09ddfa0f471394e16c73e9e28cc908f98; tetsu_hwi_vegetation_continuity.zip 5354bd86bf40e778053a16d1adff883fab7c51ecd5207af618581d4cb0eacb49. All CRC checks passed. Group-level source Git blob 886c81db3b174ecbdbb83b19625fea49bda10c2c; source SHA-256 34f5659ee329daa2c9fce558c44897c425a74f1926d1aee4785518bebf462f21. All 1,611 year-boundary difference identities verified exactly.
- Initial prediction run 47736161926 stopped at schema verification: the reach source had additional placement-fraction fields absent from the reduced measurement rows. Fixed by comparing the two retained fields (crossings and reach_km) exactly, not by changing the geometry or model.
- Successful prediction run 47736349985, job 146357188533, commit 3b390663ce02c0df9df7319d23b81e25c42e270a, artifact 16023193701, SHA-256 f77bd2bea8358703ebb4c14054a646f9237a03ec7e989b4a1e117440c53cc391. The downloaded artifact passed SHA-256 and CRC. Independent local replay used augmented weighted least squares instead of normal equations, and independently reconstructed the same frame, measurements and folds. All 12,696 prediction values matched (maximum absolute error 4.33e-15), aggregate comparison statistics matched to 3.52e-13 or better. Maximum window-mean replay error 2.22e-16. Minimum training support 489 boundaries/71 blocks for spatial and forward; 266/53 for continental holdout. No grid endpoint shared between blocks.

## Fixed analysis
A = original frozen predictors plus woody and low-natural cover fractions. AR = A plus log1p component reach for active and inactive rail. AC = A plus woody and low-natural spanning area fractions. ARC = A plus both pairs. Ridge penalty 0.01, training-block equal weights, training-only standardization; mean squared error averaged over blocks with equal weights. Relative outcome = low minus high HWI Jaccard sharing; low outcome = low-HWI sharing alone. Spatial: all-year mean held-out block. Forward: 2023–24 training, 2025 held-out block. Continental: all-year mean held-out continent. The four primary gates require positive improvement in all three schemes and positive lower endpoint of the spatial loss resampling range adjusted across the four increments. 1,999 fixed block-loss resamples, seed 20261201, quantiles .00625 and .99375. These ranges are conditional on the fitted folds, not full sampling or causal confidence intervals.

## Results
Relative MSE improvement percent (positive is better); AR -> ARC adds vegetation connectivity conditional on rail; AC -> ARC adds rail reach conditional on vegetation. Spatial range in percent divides both absolute MSE-loss endpoints by the observed comparator MSE, held fixed.

| Response | Increment | Spatial | Spatial adjusted range (%) | Forward | Continental | Gate |
|---|---|---:|---|---:|---:|---|
| Relative | AR -> ARC | +0.484154 | [-1.468128, +2.475927] | +0.267576 | +1.361445 | false |
| Relative | AC -> ARC | -1.221397 | [-2.854834, -0.112778] | -1.127172 | -3.521825 | false |
| Low | AR -> ARC | -1.283281 | [-1.953105, -0.599304] | -0.942658 | -2.814147 | false |
| Low | AC -> ARC | -1.775789 | [-3.548364, -0.623470] | -1.593115 | -4.918672 | false |

Absolute spatial MSE-loss differences and adjusted fixed-fold resampling ranges, in the same row order:
+0.0000328660368 [-0.0000996616085, +0.000168074552];
-0.0000815156044 [-0.000190530667, -0.00000752677564];
-0.000106284969 [-0.000161674174, -0.0000496092035];
-0.000146284969 [-0.000292305220, -0.0000513598879].
(The complete exact values are in the workflow artifact.) Improving/worsening blocks for spatial: 30/42, 40/32, 25/47, 25/47. The second comparison illustrates how a minority of larger losses can outweigh a majority of gains.

Descriptive AC versus AR improvement in spatial/forward/continental: relative +1.684970/+1.379203/+4.717141%; low +0.483915/+0.640258/+2.005864%. This does not establish an incremental effect over the baseline. AC was the best of the four fixed models for relative sharing in all schemes; A was the best for low sharing in all schemes. Low sharing A vs AC deteriorated by 1.215028%, 0.917470%, 2.604038%; A vs ARC deteriorated by 3.012393%, 2.525201%, 7.650795%.

## Interpretation and scope
There is a small, directionally consistent but uncertain additional prediction gain from spanning vegetation patches for the relative outcome. Rail component reach adds no supported predictive gain after measured vegetation connectivity. Neither feature adds predictive gain for low-HWI sharing alone. Predictive degradation is not evidence that rail or vegetation causally suppresses birds. Relative differences may involve the high-HWI group; this analysis does not isolate a movement mechanism. The original active-inactive HWI contrast is not a dispersal measure, and does not prove rail corridor use. Do not describe these results as mediation or independent biological replication.

The vegetation proxy is a local four-neighbor spanning area fraction of woody (tree and mangrove) or low-natural (shrub and grass) classes in nine 1-km windows sampled at fixed fractions of the common projected 200-km grid edge, at 10-m resolution. It is not a continuous map of the whole shared edge, a route along the rail alignment, a measured movement pathway, or functional connectivity. WorldCover 2021 and the 2026 rail map are temporally mismatched with 2023–25 responses. The six-continent frame remains uneven: North America 263, South America 54, Europe 107, Africa 36, Asia 39, Oceania 30 boundaries. No new bird observations were acquired. No changes to manuscript claims, existing primary HWI estimates or main branch.

## Decision
Close this predeclared reach-versus-vegetation prediction comparison without more same-outcome feature/threshold searches. To resolve a rail-associated movement mechanism, a genuinely distinct next study would require independent, spatially matched movement/occupancy measurements or repeated before-after connectivity contrasts, not reinterpreting a negative predictive result as proof of an alternative mechanism.
