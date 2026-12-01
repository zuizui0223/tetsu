# Global railway-km context decomposition — verified outcome (2026-12-01)

Run 46634127443, job 142596041331, success at 11:13:16Z; frozen commit 0cae46b38aebdc8759e948ca5bef0f36ee0f49d3. Input ZIP SHA256 8499d32d2e29482c2b233d8f609af103034ee82b1e71198089e16f46d8b88e1e verified in-run and all original conditional estimates, intervals and within-status missing-data bounds replayed. Output artifact 15480977268, GitHub-reported SHA256 860de755c2bc997630b7000dd9cc55e42a4598d7790144b3074bfd0c260abad8. Results below from successful log; output ZIP not independently replayed here.

## Observed flank context and opening type

Measured point-scope surface candidates: 479 active, 506 inactive. No / one / two forest-majority flanks: active 285/111/83, inactive 288/106/112. All-open edge prevalence within one flank: 53.15% vs 44.34%; within both flanks: 26.51% vs 14.29%. Shrub/grass/bare-only edge within one flank: 10.81% vs 25.47%; within both: 4.82% vs 8.93%. All-open minus shrub/grass/bare-only edge (crop/built-dependent classifier): within one flank 42.34% vs 18.87%, within both 21.69% vs 5.36%. No forest flank gives zero edge by definition.

Symmetric additive decomposition of active-minus-inactive difference in percentage points, 1999 joint spatial block bootstrap draws:
- All-open any edge total +4.460; forest context mix +0.104 [-2.521,2.948]; within-context +4.356 [0.618,8.728].
- Shrub/grass/bare-only edge total -3.972; forest context mix +0.073 [-0.900,1.183]; within-context -4.045 [-6.426,-1.748].
- Crop/built-dependent edge total +8.432 [3.918,13.453]; forest context mix +0.031 [-1.649,1.801]; within-context +8.401 [4.192,12.900].
The arithmetic partition is not causal mediation. Dependent edge is the difference of nested threshold classifiers, not a measure of pure built surfaces or habitat quality.

## Geographic overlap

Shared block weights = min(active,inactive sample count) per block. Both statuses represented in 71 blocks, 281 overlap-equivalent draws per status. Shared block x flank context gives 93 strata in 59 blocks, 240 overlap-equivalent draws per status (347/365 raw retained draws). All 1999 bootstrap draws valid for all endpoints.

| Active minus inactive (pp) | Shared block | Shared block x flank context |
|---|---:|---:|
| All-open edge | +1.072 [-4.649,7.942] | +2.159 [-2.500,7.128] |
| Shrub/grass/bare-only edge | -4.401 [-7.818,-1.354] | -3.988 [-7.020,-1.497] |
| Crop/built-dependent edge | +5.473 [0.143,11.450] | +6.146 [0.974,11.697] |
| Built center pixel fraction | +25.973 [19.812,32.763] | +26.257 [19.360,34.121] |
| Tree majority center | -9.964 [-16.049,-4.409] | -7.828 [-14.188,-1.368] |

## Decision

Neither the original global-length main comparison nor shared geography supports a general excess of all-open forest-edge geometry. The contrast in opening type survives shared geographic and flank context weighting: mapped active candidates more often have built/crop-dependent edge classification and more built central pixels, whereas nonactive-category points more often have shrub/grass/bare-only edge and tree-majority centers. This is an exploratory same-sample diagnostic with nominal intervals and different overlap target; not a new independent sample or evidence of directional succession. 2021 cover vs 2026 map, no actual traffic or management status, no species response. Existing dated US convergence null remains. The point-scoped HWI crossing run 46634401327 is a separate method feasibility test with unchanged gates; no outcome yet as of this note. Main unchanged.
