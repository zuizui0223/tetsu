# Native transport prediction and missing-control bounds — 2026-12-01

Corrected native transport run 46646104840 completed successfully at 12:27:05Z, commit 754ef50d03e2b7baf99f7bc3e13ef9a15833488a. Plant/bird job 142637648091, artifact 15488200593, GitHub-reported SHA256 0f4fb8c85e879bb60211665f12281ce7333f6742385b09dfbb3586e52a91cafc; butterfly job 142637647607, artifact 15486823627, SHA256 c2f935b67a03b746030c5532fa31e4fe14590b622f9af75e7c96b0c4929e9314. Original source and additive MSE replay passed. Original run 46641921968 failed due to output index variable shadowing; no model/specification changes. Results from successful logs; output ZIPs not independently replayed.

## Prediction gains (percent, positive means lower heldout MSE)

| Native panel | E to F spatial | 95% fixed-fold range | E to F cross-year | R to F spatial | R to F cross-year |
|---|---:|---|---:|---:|---:|
| Plant height 369/45 | 6.5866 | [-1.3861,13.9633] | 1.3134 | 2.0741 | -2.7747 |
| Bird openness 369/45 | -.8647 | [-5.1489,3.0010] | -.0416 | -1.3061 | -.4384 |
| Butterfly 100km coverage25 686/64 | .0015 | [-1.6597,1.3944] | -.5259 | .0948 | -.2519 |
| Butterfly 100km coverage50 513/42 | 6.0094 | [-1.8323,11.7018] | .5159 | 5.4128 | 1.8082 |
| Butterfly 200km coverage25 384/58 | .5861 | [-1.7140,3.1391] | 1.1622 | .7332 | .5823 |

All 25 fixed comparison/panel robust increment gates false. E = existing covariates without three focal transport predictors; F all three; R road only added. Native support and road definitions unchanged. Predict within-block centered trait outcomes, not absolute heldout CWM, independent species responses or railway causal effects. Do not search alternative penalties, spatial supports or focal outcomes after these results. Retain descriptive trait associations with caveats.

## Complete-control selection stress test (calculated directly from logged aggregate data)

For original measured surface-candidate status group j, n_j original draws, m_j missing both-control measurements, known full-sample rail mean R_j and retained control sum S_j, hypothetical mean of all controls lies in [S_j/n_j,(S_j+m_j)/n_j] since each metric is in [0,1]. Thus rail-minus-control excess lies in [R_j-(S_j+m_j)/n_j,R_j-S_j/n_j]. Subtract opposing endpoints to bound active-minus-inactive excess. For excluded draws the required valid rail-free controls did not exist at the fixed offsets; this is a hypothetical bounded-outcome sensitivity, not a recovered eligible-control estimand. No sampling uncertainty is included.

Built center: active n=479,m=76,R=.4091858037578288,S=48.666666666666664; inactive n=506,m=71,R=.11001317523056653,S=20.5. Active excess bounds [.148921364,.307585247], inactive [-.070816864,.069499341]. All-draw excess difference bounds [.079422023,.378402111] (7.94–37.84 percentage points); sign cannot reverse under arbitrary bounded hypothetical control values on these fixed sampled draws. Other bounds (percentage points): all-edge [-11.6324,18.2656], shrub/grass/bare edge [-18.6666,11.2314], crop/built-dependent edge [-8.8322,21.0658], central tree majority [-23.8868,6.0112]. Only primary built excess has positive worst-case bound. This is not a 95% interval and does not prove causal attribution or eliminate historical map/cover mismatch.

Decision: physical track-centered built-cover association is the strongest supported result. Biological transfer and actual post-legal-closure convergence unsupported; cannot claim universal railway habitat filter or causal recovery. Next distinct biological study requires spatially aligned direct local plant/butterfly data and measured vegetation composition, not further re-slicing existing coarse outcome panels. No new field observations or new raster extraction this diagnostic. Main unchanged.
