# Butterfly measured habitat biological bridge — verified result (2026-12-02)

[Successful workflow 46823159734](https://github.com/zuizui0223/tetsu/actions/runs/46823159734), frozen implementation commit 9f00a88384ace013c4cb5b63928c680fe9e31332. Output artifact [15576726022](https://github.com/zuizui0223/tetsu/actions/runs/46823159734/artifacts/15576726022), reported ZIP SHA256 53b84ff953f1f1459a64f084ae9b3604a835d552cdcf4efa70575ef3c7b7dbb5. Source archive checksums verified; original five physical contrasts exactly replayed; original native butterfly slopes/intervals and full-model held-out MSEs reproduced (max MSE absolute error 2.17e-18). No new butterfly observations.

## Fixed analysis support
513 original high-coverage 100-km cells, 500 dual mapped status, 470 length-eligible, 200 geometry-selected, 197 with exactly 8 transects per status; exclude 5 singleton original biological blocks before within-block centering. Final 192 cells / 32 blocks (NA82, Europe97, Asia13). No support relaxation. Physical contrast is on 197/37, biological model on 192/32. Primary original additive baseline retains other urban rail columns; exact original model and same support across all comparisons. 2023/24, held-out entire block excluded from both years. Smoothed counts (count+.5)/(8+1.5) for natural edge, dependent edge and neither. All-edge is sum of two categories. Built-center secondary. Frozen decision rule cf2185d39291822aabd861049abe35858fb7bd8d.

## Prediction results
Relative held-out MSE gain %, positive improves prediction. Primary lambda .1. Fixed-fold loss resampling ranges are descriptive conditional on fitted folds, not full sampling confidence intervals.

| Comparison | Spatial gain [95% range] | Cross-year spatial gain [95% range] | Spatial blocks improved |
|---|---:|---:|---:|
| Edge type vs base | -3.818 [-10.916,1.585] | -4.324 [-13.342,2.657] | 11/32 |
| Edge type vs total edge | -1.196 [-6.024,2.760] | -1.478 [-7.772,3.757] | 15/32 |
| Total edge vs base | -2.591 [-6.571,.042] | -2.805 [-6.794,.171] | 13/32 |
| Built center vs base (secondary) | -.829 [-4.589,1.093] | -1.816 [-5.068,.168] | 14/32 |

Type vs base gains 2023->2023 -6.138%, 2023->2024 -1.546%, 2024->2023 -6.779%, 2024->2024 -.813%. All four comparisons fail all five fixed robust-increment criteria. Type vs base spatial gains for .01/.1/1 = -5.876/-3.818/-.626%. Type vs total = -2.252/-1.196/+.201%; the last weak isolated sensitivity does not qualify. No positive result obtained from the predeclared mechanism prediction test.

## Finite exposure count sensitivity
199 Dirichlet working-model draws of three-category proportions, independently per cell/status and fixed across years, same folds, lambda .1. Type vs base spatial gain median -2.501%, central range [-4.921,+1.009]%, 10/199 positive (5.03%); cross-year median -2.462%, [-6.579,+1.060]%, 19/199 positive. Type vs total spatial median -.960%, [-2.619,+1.647]%, 36/199 positive. Total vs base spatial median -1.599%, [-3.283,+.370]%, 9/199 positive. These are working-model measurement sensitivity distributions, not p-values or design-based correction. Eight transects/status: independent-binomial worst-case SE .177 for one proportion, .25 for contrast. Natural edge count zero in 155/192 active and 106/192 inactive cells; dependent edge count zero in 46/192 active and 121/192 inactive cells. Smoothed differences across cells: natural mean -.04057, SD .09411; dependent mean +.10362, SD .15212. Neither measurement noise nor lack of variation can be assumed absent.

## Scientific decision
New physical sample supports a real mapped-status contrast in measured edge geometry: all-edge +7.93 pp, natural-opening -4.67 pp, crop/built-dependent +12.60 pp, built center +28.46 pp, tree center -16.12 pp (197 cells). It does NOT establish that these type differences explain the butterfly community result. Their addition to original transport/environment/effort model did not improve held-out prediction in the 192-cell sample. Do not report causal mediation, functional habitat equivalence, absence of a true local response, or confirmed restoration after closure. The earlier 513-cell rail-status predictive candidate remains conditional on selected geography and coverage; the present mechanism is unsupported under this design.

Stop searching additional coarse trait or moderator combinations to rescue this pathway. The next scientifically distinct step is direct local butterfly records with known effort/position and matched rail/verge context, rather than another re-slicing of 100-km CWM. If pursued, fix a local feasibility gate before outcomes and report failure honestly; no eBird. Alternatively, retain the independent physical habitat result as a distinct paper and keep biological results descriptive with negative mechanism tests. No main merge or new field observation.