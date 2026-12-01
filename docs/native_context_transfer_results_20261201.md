# Native-support landscape context transfer — verified result (2026-12-01)

[Successful run 46576609567](https://github.com/zuizui0223/tetsu/actions/runs/46576609567), frozen code `5b61e5023b7afc1fcbc1336f1654b7af0220802f`. Both plant/bird and butterfly jobs succeeded; original source ZIPs and prior estimates/intervals replayed (1e-9 threshold). Artifacts: [plant/bird 15453550198](https://github.com/zuizui0223/tetsu/actions/runs/46576609567/artifacts/15453550198), SHA256 `8cc9d7926deb8a3f658e62e1f52bfe6a1376d7ab88ee6479f0ff5a98593f3fc1`; [butterfly 15453420445](https://github.com/zuizui0223/tetsu/actions/runs/46576609567/artifacts/15453420445), SHA256 `72a9aee953209936acee05f55de6c06da3e38c548727968f1ea963008cc90159` (GitHub-reported output digests). No new observation census.

## Frozen main comparison
Native geography, held-out entire blocks, equal block weights; training-only column/context scaling; same ridge penalty .1. M0 includes original additive environment, observation effort and all transport predictors. M1 adds block-mean tree consensus, log built-up and BIO1 interactions with all three transport terms. Prediction is within-block centered CWM contrast, not absolute CWM at new sites or temporal forecast. Relative gain 1-MSE1/MSE0; negative = worse.

| Response | Cells / blocks | Spatial gain | Cross-year spatial gain | Spatial blocks improved | Fixed-fold loss-resampling range, spatial |
|---|---:|---:|---:|---:|---:|
| Plant stature 200km |369/45| -9.066% | -9.984% |14/45|[-21.225%, -0.594%]|
| Bird openness 200km |369/45| -6.064% | -5.817% |23/45|[-20.020%, 2.377%]|
| Butterfly edge 100km coverage25 |686/64| -3.880% | -4.835% |26/64|[-9.410%, -0.521%]|
| Butterfly edge 100km coverage50 |513/42| -4.194% | -4.205% |17/42|[-13.247%, 3.719%]|
| Butterfly edge 200km coverage25 |384/58| -4.017% | -1.424% |25/58|[-7.937%, -1.053%]|

Ranges are descriptive resampling of already fitted fold losses, not full sampling confidence intervals; training folds overlap.

All five panels fail all four predeclared positive-prediction conditions. All 15 joint-context spatial gains (5 panels x .01/.1/1) are negative. All 15 single-context spatial gains (.1; forest, built, temp x 5 panels) also negative. Cross-year gains can be marginally positive in individual sensitivity settings (bird lambda1 +0.42%, butterfly 200km temperature only +0.28%); no robust transfer or post hoc winner. Primary spatial MSEs base -> context: plant .00246183 -> .00268503; bird .01300507 -> .01379376; butterfly 100km .00124593 -> .00129427.

## Bird sign reversal not predicted
On full 369-cell frame, context model held-out predicted active-road slope contrasts averaged equally across the 27 retained geographic blocks = -.006931, versus -.024190 across 18 removed blocks. The model predicts direction of a small relative shift, NOT the observed positive sign in the selected sample (+.054838). Plant predicted block-set means -.019671 vs -.023930, both negative. Ridge-shrunk predicted slope means and unpenalized selected-sample slope estimates are different estimands, not a formal comparison or independent validation.

## Butterfly retains native-support uncertainty
Verified exact original 100km coverage25 active-minus-inactive +.004762 [-.000693,.010218]; 100km coverage50 +.015426 [.007102,.023749]; 200km coverage25 +.006035 [-.000075,.012146]. Native 100km coverage25: NA319, EU248, Asia75, SA28, Africa12, Oceania4. Coverage50: NA225, EU243, Asia43, Africa2. No common 227-cell filter. Butterfly retains road density (not vector km); no direct pooling of road contrasts across taxa.

## Decision and limits
Do not claim a validated landscape-context mechanism, universal habitat template or a common stress/size strategy. Negative out-of-block predictive gains for three specified block-scale moderators and one linear-interaction ridge model do not prove that all ecological context effects are absent. Earlier bird reversal is principally geographic support dependence; actual ecological source remains unresolved. Current analysis is retrospective on existing iNaturalist observation systems with map/trait selection. No eBird, no new field replication, main and other branches unchanged.

Priority next: a fixed nested out-of-block comparison removing all three focal transport exposures from the otherwise identical additive model, with road-only and rail-only steps and same native support, to distinguish stable incremental predictive information from within-sample coefficients. Compare additive model against environmental/effort-only baseline before considering any further moderator search. Plant local plot validation must keep seed mass separate: Slovenian shoulder-minus-toe seed mass is positive, not the same estimand as macro active-road; see branch joint-species commit 47f3f45dd038545186b32d0323caf6b98e9afdad. Independent observation and actual microhabitat evidence remain necessary. Retain every negative result.
