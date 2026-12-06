# Distance-matched railway land-cover turnover — verified 2026-12-06

## Finding

The frozen background-referenced turnover contrast was -0.01725092643077413 on the TV scale, or **-1.7251 points on TV × 100**, with a three-endpoint Bonferroni block-t 95% interval of **[-11.4614, +8.0112] points**. The direction agrees with the proposed smaller geographic turnover around mapped active rail, but the interval includes substantial differences in both directions. This result establishes neither the directional prediction nor equivalence. It is a physical land-cover contrast, not a biological or temporal response estimate.

## Provenance and replay

- Geometry run [47625281350](https://github.com/zuizui0223/tetsu/actions/runs/47625281350), artifact 15978365065. ZIP SHA256 `7af3733be387292b3590eb61a749dc979f1889a80100f23478d8a9c3dbdccb82`.
- Measurement run [47630515976](https://github.com/zuizui0223/tetsu/actions/runs/47630515976), job 146021755053, success, head `3a51e6055e334b6078653da8396cac3d6c323370`, artifact 15980022266, 109679 bytes. ZIP SHA256 `db7389b6b8d74645e0d7787f3f02b23d38ea2d0bb71aa9b5ac37a9849fafb576`. Completed at 2026-12-06T09:09:31Z in the run metadata.
- Both exact ZIP SHA256 digests and CRCs passed. Extracted JSON bytes matched their ZIP members. All 369 geometry rows, selected IDs, scan counts, seed, bands, ratio threshold, cell digest and metadata replayed exactly.
- All 2,054,855 original rail records were scanned, 1,036,178 intersecting cell envelopes. No additional selection, replacement or relaxation after imaging.
- Source implementation is [audit_distance_matched_habitat_triplets.py at the measured head](https://github.com/zuizui0223/tetsu/blob/3a51e6055e334b6078653da8396cac3d6c323370/scripts/audit_distance_matched_habitat_triplets.py). Measurement support and source version were fixed by that workflow. The detailed frozen design is [distance_matched_habitat_triplets_20261206.md](distance_matched_habitat_triplets_20261206.md).

## Frozen estimand

One common-anchor triplet of active/inactive local pairs per original 200 km cell. Within each status, anchor-to-short geographic distance 10–25 km and anchor-to-long distance 40–80 km. Both statuses in each band and max/min distance ratio <=1.2. Distances are WGS84 geographic separations, not along-network lengths; membership in the same named or connected railway is not demonstrated.

WorldCover 2021 v200, 11 classes. Near zone is an 80 m disk around each sampled point; background is a 150–300 m annulus excluding areas within 80 m of mapped railway geometry. All six sites must pass the existing valid-pixel and nonrail-background gates. TV is half the L1 distance between probability compositions.

Let N = (TV_active,long,near − TV_active,short,near) − (TV_inactive,long,near − TV_inactive,short,near), and define B identically in background. The primary contrast is N−B. Negative primary values are in the predicted direction. Cells have equal weight within their original continent × 1,000 km block; blocks have equal weight. Three endpoint intervals use t(23) at 1−0.05/6, critical value 2.582017198304117. The 50-cell/20-block support gate passed. Background subtraction is a contextual comparison, not proof of causal control.

## Measurement support

131 fixed triplets /25 blocks, 786 site attempts. 777 sites completed. Nine sites failed only the nonrail-background area gate, two active and seven inactive. They affected eight triplets, leaving **123 complete triplets /24 blocks /738 sites**. No source or geometry retrieval errors were recorded. All valid pixel fractions were 1.0; minimum complete-site background area fraction was 0.5280153921. There are 114 tile receipts.

| Region | Complete cells | Blocks | Estimator weight |
|---|---:|---:|---:|
| North America |65|10|41.6667%|
| Europe |56|12|50.0000%|
| Asia |1|1|4.1667%|
| Oceania |1|1|4.1667%|

121/123 cells are in Europe or North America. This is conditional on the original height-selected geographic frame and eligibility rules, not a worldwide railway-length sample.

## Results

All entries below are on **TV × 100**. These are not percentage-point changes in any single land-cover class.

| Fixed contrast | Estimate | Family95 lower | Family95 upper | Leave-one-block-out point range |
|---|---:|---:|---:|---:|
| Primary N−B |−1.725093|−11.461381|+8.011196|[−2.844513,−0.125932]|
| Near N |−2.603662|−13.124232|+7.916908|[−4.676997,−0.488043]|
| Background B |−0.878569|−12.777550|+11.020412|[−2.521998,+1.197138]|

All three family intervals include zero. Negative leave-one-block-out primary means show that omission of any one block does not reverse the point estimate; they are dependent diagnostics and do not supersede its interval.

### Descriptive profiles

Same complete support and equal-block weighting. No additional tests of these means.

| Zone/status | Short TV × 100 | Long TV × 100 | Long minus short |
|---|---:|---:|---:|
| Near / active |41.632079|40.009070|−1.623009|
| Near / inactive |44.772608|45.753260|+0.980653|
| Background / active |40.443908|42.837361|+2.393452|
| Background / inactive |41.567709|44.839730|+3.272021|

Only two distance bands are represented. These profiles are not a fitted continuous or monotonic distance-decay curve.

### Distance balance in complete sample

| Band | Median active km | Median inactive km | Median absolute difference km | Maximum ratio |
|---|---:|---:|---:|---:|
| 10–25 km |18.792796|18.397464|0.418793|1.196368|
| 40–80 km |56.635645|56.721750|0.374759|1.066247|

Mean signed active−inactive differences are −0.0517628 and −0.0225405 km. All complete and all originally selected rows pass both fixed bands and the ratio gate. Matching reduces a previous limitation but does not remove all distance differences or location confounding.

## Independent numerical verification

The independent reproduction script uses exported per-site fractions, stdlib arithmetic and SciPy's t quantile. It does not import the production estimator. Eleven class names, finite values, bounds and sums were checked in all 1,554 valid-site zone vectors. Maximum composition sum error was 4.4408920985e-16. The complete-triplet analysis uses 1,476 such vectors.

Three estimates, six interval limits, eight profile means and six leave-one-block-out extrema were independently reconstructed. **All 23 scalars agree within 1.1102230246e-16**. Full geometry equality and complete-case accounting were also verified. This verifies reaggregation of recorded measurements, not a fresh raster/geospatial measurement pass.

Reproduction script `scripts/reproduce_distance_matched_habitat_results.py` takes the directory containing both exact source ZIPs and extracted JSONs, and writes audit JSON plus per-cell and per-block CSVs:

```bash
python scripts/reproduce_distance_matched_habitat_results.py /path/to/source --out /path/to/audit
```

Verified with Python 3.12.16 and SciPy 1.17.0. The user deliverable contains the exact input archives, extracted JSON, reproduction code, provenance, detailed distance diagnostics, figure, and Japanese discussion draft.

## Interpretation for the ecological argument

The preceding [cell-first result](cell_first_scoped_pair_results_20261206.md) established a mean excess of local artificial cover around mapped active candidates, +4.148187 percentage points [1.212293,7.084081], while its broad plant-height and bird-habitat associations remained uncertain. That mean footprint and the spatial similarity of different sites are different estimands. The present distance-matched comparison does not establish weaker land-cover turnover at active sites, and does not invalidate the previous mean footprint.

The proposed taxon-specific interpretation—plant disturbance response, butterfly use of maintained edges, and bird association with landscape placement—can remain an organizing set of mechanistic hypotheses. This additional physical result does not establish their causal roles or their global importance. Artificial cover is not a direct measurement of disturbance frequency, management or ecological openness.

The map labels are from 2026 whereas cover is from 2021; contemporaneous operation or closure was not verified. The 150–300 m annulus is local background, not the broad landscape invoked for birds. This result does not measure species turnover, succession, train-mediated dispersal or connected-route homogenization. The new outcome was fixed before this imagery extraction, but its question followed earlier exploratory analyses and uses the same source geography and imagery. The three-endpoint correction does not adjust the entire history of exploratory comparisons.

This frozen comparison is complete. The current evidence supports a local artificial-cover association while leaving geographic turnover and the proposed biological mechanisms unresolved. A direct mechanistic validation would require spatially corresponding biological measurements and operational/management history.
