# Selection audit following the 369 -> 227 bird reversal (2026-12-01)

Retrospective, fixed before computing this audit. Use exact prior successful common-panel artifact and its three source ZIPs. Replay full 369, primary 227 and strict 192 bird slopes and intervals to 1e-9. No new raw scan.

Primary estimand: active-minus-road bird habitat openness coefficient (original 1–3 score). Preserve vector log-km exposures, environment, block FE, block weights and bird-specific effort and coverage. Audit active/inactive/road coefficients too. No changed gates.

1. Count membership sequentially: both years of source support; plant and bird quality; >=20 known butterfly species both years; >=5 butterfly observers; >=25% trait coverage; drop singleton block cells. Report exclusions by continent and whether in retained blocks. Unavailable aggregate rows are not zero observations.
2. Two exact paths from original all to retained: remove whole lost blocks first then excluded cells inside retained blocks, and the reverse order. Average each component over both orders (arithmetic decomposition, not causal). Align block scores with zeros for absent blocks and each model's finite-block variance factor; approximate paired intervals. Report all paths, total and contributions.
3. Compare retained/excluded in blocks with at least two cells of each, but keep previous minimum 100 cells, 20 varying blocks and rank rule. Report unsupported instead of relaxing.
4. Compare environmental/effort/coverage medians and descriptive standardized mean differences. Butterfly quantities only where aggregate present.
5. 399 seeded random subsets of the original bird sample, holding the actual retained block counts fixed exactly. Report valid fits, distribution and fraction positive/at least observed. This is a conditional descriptive diagnostic, not a randomized treatment or a p-value. Do not infer mechanism from it.

No external replication, no eBird, no TinyFish; do not claim ecological context dependence if selection or estimator leverage can explain reversal. Original main and all other analysis branches remain unchanged.
