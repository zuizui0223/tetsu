# Bird reversal selection audit — verified result (2026-12-01)

[Successful source run 46543062712](https://github.com/zuizui0223/tetsu/actions/runs/46543062712), frozen analysis commit `520cda610619b40662b58f5ba5042b1a9ce2e207`, artifact [15436958153](https://github.com/zuizui0223/tetsu/actions/runs/46543062712/artifacts/15436958153), ZIP SHA256 `654bad3310ce80411e19c6356a4e2d3f23ff11643265a5665545e4654d661b83`. Prior source ZIPs and member digests verified; all three 369/227/192-cell bird estimates and intervals replayed within 1e-9. No new raw occurrences.

## Selection and geographic composition

Original 369 cells, 45 blocks. Both-year source availability: 314 cells before singleton removal, 307 modeled in 35 blocks. Plant/bird quality: 312/305 cells. Butterfly >=20 known species in each year: 230/227 cells, 27 blocks. Subsequent >=5 observers and >=25% coverage gates remove no additional cells. Unavailable aggregate rows are not zeros.

| Continent | Original | Retained | Excluded |
|---|---:|---:|---:|
| North America |174|99|75|
| Europe |154|118|36|
| Asia |29|10|19|
| Oceania |7|0|7|
| Africa |5|0|5|

Of 142 excluded cells, 54 occur in 18 entirely removed blocks and 88 in retained blocks. Retained/excluded medians: road vector km 12399/3117, mapped active km 2270/826, inactive km 454/112; BIO1 7.216/3.500 C, tree consensus 0.334/0.173, built-up and population log covariate standardized differences 1.10/1.05. Bird habitat score 2.306/2.377. Butterfly known species 42/13, observers 91/17, records 518/56.5 among available aggregate cell-years only (454/196); absent aggregates excluded from these medians.

## Same-model reversal decomposition

Active-minus-road bird habitat openness contrast; 2023–24 equal-year means; approximate 95% block-score intervals.

| Sample | Cells | Blocks | Estimate [interval] |
|---|---:|---:|---|
| Full |369|45|-.045953 [-.081144,-.010762]|
| Retained blocks, all their original cells |315|27|+.033600 [-.003478,.070677]|
| Within retained blocks select cells, but keep all other original blocks |281|45|-.040364 [-.083961,.003234]|
| Selected |227|27|+.054838 [.020160,.089515]|
| Excluded, after local support |137|34|-.065707 [-.125283,-.006132]|
| Strict |192|26|+.073293 [.040692,.105893]|

Two-order arithmetic decomposition of the full-to-selected coefficient change +.100791 [.057596,.143986]:
- Whole-block removal +.087377 [.045040,.129714], 86.7% of point change.
- Within-retained-block cell removal +.013414 [-.008302,.035130], 13.3% of point change.
- Active slope total change +.026449 [.008912,.043986]; road slope total change -.074342 [-.114922,-.033763]. The road coefficient shift is larger in magnitude.
- Same-block retained/excluded fitting: 16 blocks with >=2 of each, 136 vs 83 cells. Both fail frozen support requirements. No direct ecological group interaction is identified.

## Block-matched random subset benchmark

399/399 fits succeeded. Each draw fixes the selected 27 blocks and exact per-block cell counts, randomly choosing among original cells. Positive contrast in 375/399 (93.98%); mean +.032983, median +.034085, central 95% empirical range [-.011444,.070571]. Observed selected +.054838 exceeded or matched by 66/399 (16.54%). This is descriptive, not an exchangeability-based ecological p-value or proof of equivalence.

## Decision

The reversal is primarily a change in geographic block support, not evidence of an interaction between butterfly and bird assemblages. Cross-taxon common-support analyses change the target population: do not claim a universal bird habitat sign, nor infer a cause of between-block differences. More densely recorded and infrastructurally dense landscapes are selected. The within-block component is imprecise, not proven zero. Keep the plant stature/seed mass lead and preserve native-support bird and butterfly results as separate, scale- and geography-dependent outcomes. A new question is whether geographic transfer of a single taxon's response can be predicted from prespecified landscape context, using held-out blocks and independent observations. No main merge, new biological replication, local railway-use inference, or eBird.
