# Native-support transport information — verified results (2026-12-01)

[Successful run 46646395533](https://github.com/zuizui0223/tetsu/actions/runs/46646395533); frozen analysis commit `07a6090df713478d9032bb88b546c8d154972774`. Both jobs completed successfully. Artifacts: [plant/bird 15486759140](https://github.com/zuizui0223/tetsu/actions/runs/46646395533/artifacts/15486759140), GitHub ZIP SHA256 `60d9ee4d5cfb6ea6cf147a94439b2d9e74d06675cad3a5dc676913622455a8f7`; [butterfly 15487503288](https://github.com/zuizui0223/tetsu/actions/runs/46646395533/artifacts/15487503288), SHA256 `ffe57820e4f77bf88d55adc614dbbb4ed98989109755d340710b352a67ca04e5`. Source ZIPs pinned and verified by workflow; prior additive-model prediction MSEs replayed in all five panels (maximum absolute error 5.21e-18). No new observations.

## Primary results

All entries are percentage relative held-out MSE gains (positive = improvement), at frozen ridge lambda .1; each pair is same-year spatial / cross-year spatial. Within-block centered outcome, equal block weights, identical native support within every comparison. Primary models exclude other urban rail (subway/tram). Plant/bird actual GRIP4 vector road lengths; butterfly previous road-density adjustment.

| Response (cells/blocks) | Road vs env | Rail vs env | Full vs env | Rail given road | Road given rail | Split status vs total rail given road |
|---|---:|---:|---:|---:|---:|---:|
| Plant height 369/45 | +4.53/+3.79 | +4.07/-1.02 | +6.61/+1.05 | +2.19/-2.85 | +2.65/+2.05 | +1.74/-0.38 |
| Bird openness 369/45 | +0.28/+0.22 | -1.29/-0.74 | -1.29/-0.57 | -1.58/-0.80 | -0.01/+0.17 | -1.39/-1.48 |
| Butterfly edge 100km coverage25 686/64 | -0.08/-0.27 | +0.07/-0.39 | +0.08/-0.46 | +0.16/-0.19 | +0.01/-0.07 | +0.50/+0.09 |
| Butterfly edge 100km coverage50 513/42 | +0.84/-1.02 | +4.58/+0.40 | +6.14/+0.82 | +5.35/+1.83 | +1.64/+0.43 | +4.81/+1.62 |
| Butterfly edge 200km coverage25 384/58 | -0.34/+0.39 | +0.30/+0.17 | +0.20/+0.72 | +0.53/+0.34 | -0.11/+0.56 | +1.01/+1.15 |

Fixed-fold resampling ranges (conditional on fitted folds; not independent CV confidence intervals) for rail given road, same-year: height [-2.14,+5.71]%; bird [-5.73,+1.86]%; butterfly 686 [-1.41,+1.31]%, 513 [-2.77,+10.88]%, 384 [-1.49,+2.50]%. All five include zero. None of the three main comparisons (full vs env, rail given road, road given rail) in any of the five primary panels has a positive lower bound. Plant full vs env [+6.61%, range -1.17 to +13.69%]; road vs env [+4.53%, range -1.90 to +10.35%]. Plant road-only and full comparisons pass directional robustness criteria, not the positive-range criterion; rail given road fails cross-year direction. Plant incremental active given road and inactive +1.18/-3.88%; inactive given road and active +1.07/+1.16%.

## Butterfly coverage-dependent candidate

100-km coverage50 sample (513 cells/42 blocks; previously verified NA225, EU243, Asia43, Africa2) passes all four directional criteria for rail given road: spatial +5.35%, cross-year +1.83%, 2023 +6.98%, 2024 +3.69%, all penalty gains +8.11/+5.35/+2.34%. The corresponding broader coverage25 panel is near zero. The 200-km coverage25 panel passes directional criteria but gain is only +.53/+ .34%. None establishes robust independent predictive improvement. Higher coverage changes both trait availability and geographic support; cannot attribute gain to measurement quality without same-support comparison.

100-km coverage50 incremental active given road and inactive +4.31/+4.41%, range [-.23,+8.75]%; inactive given road and active +2.19/-1.06%. Split vs total +4.81/+1.62%, range [-2.40,+9.60]%. This is a conditional candidate of status-specific butterfly information, not confirmation. Broad 100-km primary panel active increment only +.05/+ .29%; 200-km -.11/-.56%. Keep nulls.

Retaining subway/tram in all models preserves qualitative conclusions: plant rail given road +2.07/-2.77%, bird -1.31/-.44%, butterfly 686 +.09/-.25%, 513 +5.41/+1.81%, 384 +.73/+.58%.

## Decision

No robust general railway-specific predictive gain across taxa and native panels. Plant height remains a descriptive landscape contrast; road information is more directionally stable than conventional railway information over both years, without a positive fixed-fold uncertainty lower bound. Butterfly high-coverage result warrants a support audit, not switching primary sample after seeing results. Bird habitat and previous HWI analyses remain nonconfirmatory, distinct from direct movement measurements.

Next bounded analysis: on exactly the 513 high-coverage 100-km cells, compare edge-affinity responses assembled under identical species definitions with the broader panel restricted to these same cells; this is first a deterministic identity check, not a claim of differing response values. Quantify geographic/observer/trait-coverage selection, compare same-block-count resamples from 686 cells and matched support, and partition held-out gain differences into retained-block composition, within-block cell selection, and refitting (report estimability and failure). Do not weaken gates or treat repeated observations as new validation. For a stronger railway-specific mechanism, shift to independently observed local track/verge habitat and known closure/management contrasts. Existing coarse map/trait/record data alone do not establish causality, actual operation, or absolute CWM prediction.

Main and all other branches unchanged. No eBird, no new raw census, no causal interpretation, no formal multiplicity-controlled inference.
