# Verified road / HWI measurement-support audit (2026-12-01)

Run 46615094350/job 142529980810 completed 09:18:20Z; commit 8593cc2d0998d68757ae798647f56ce3158c9bf2; artifact 15470320768, reported ZIP SHA256 e149dd2814d6656e0800e562f1961b285e4cd1ddbc0c847891842f780e84e744. All four input ZIP digests verified, all frame keys and source crossing indicators matched; five rail contrast families replayed on both full and road-selected support. No new imagery or HWI regression. Numbers from successful log.

## HWI feasibility

Original 537/72 blocks/29 active-varying blocks; retained 283/57/18. Active positive crossing 473: 251 complete, 221 no surface-eligible source segment, 1 local tangent distance failure. Inactive positive crossing 355: 285 complete, 68 no surface-eligible segment, 2 distance failures. Surface eligibility excludes mapped bridge/tunnel/covered flags and, for inactive segments, non-whole-segment inactivity; it does not measure actual structure on the ground. 570/571 and 587/589 selected segments passed geometry. Repairing every tangent failure could at most yield 286 boundaries and still 18 active-varying blocks, below the unchanged 20-block gate. Main blocker is segment eligibility, not tangent projection. Continent counts original -> retained NA 264->144, SA 55->16, Europe 110->76, Africa 36->17, Asia 41->22, Oceania 31->8. Do not generalize selected support or relax gates. No imagery read, no HWI mechanism estimate.

## Road selection

Complete road triples retained 60 of 124 single-tangent rail pairs; excluded 64. Active-minus-inactive built-center contrast full +19.3478 [7.7842,30.9115] pp, retained +13.2937 [1.0062,25.5811], excluded +20.2540 [6.5950,33.9130]. All-open edge contrast full +7.9348 [-4.0168,19.8864], retained +5.0595 [-7.8555,17.9746], excluded +8.3810 [-6.1773,22.9392]. Natural-open contrast full +0.7609 [-8.2485,9.7703], retained +2.6786 [-9.6125,14.9697], excluded -2.4762 [-11.6898,6.7375]. These are descriptive same-source strata, not independent replications or formal selection interaction tests. Road contrast does not establish equivalence. Geometry selection remains material.

## Decision and distinct next study

Close the exact 537-boundary forest-edge mechanism test as unidentified on frozen support. Retain HWI association as descriptive, not an edge mechanism. Local matched rail/road comparisons do not establish a specific forest-edge enrichment, and dated US data do not support accelerated convergence; marginal net turnover is not proof of stabilization.

If pursuing a distinct spatial question, use an unconditional rail-length probability sample from each mapped conventional rail-status population across the original 2,054,855-record network, rather than requiring neighboring active/inactive pairs or grid boundary crossings. Estimate prevalence of surface-eligible rail and of forest-edge-like geometry among eligible line-km, report missing strata and forest availability, and keep bridges/tunnels as explicitly separate non-surface classes. Compare only prespecified status contrasts, with length sampling and block uncertainty. No interpretation as same-population replication of HWI; no outcome-dependent sample design. Road comparison can use a separately sampled road-length frame, with comparability limitations explicit. This new study is not yet run. Main unchanged.
