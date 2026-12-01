# Butterfly habitat spatial bridge — verified support audit (2026-12-01)

Original [run 46655034601](https://github.com/zuizui0223/tetsu/actions/runs/46655034601) produced successful butterfly frame artifact 15491438258 (ZIP SHA256 79333ca52331b5f5bc8c35014c420d918185b44d3f8097607ccf053f235bb65f) and exact global rail draw crosswalk 15490917885 (SHA256 37a47813444f4cb68de0b9500ada8e2958aafaaa7a8e7aa45bd8814774ccff9d). Its join failed due to a loop variable shadowing the aggregate dictionary; corrected only the variable name and replayed the join with exact input ZIP digests at commit f3638a5992593470e8ee7948e76b3960f5a89ad0. [Successful join-only run 46656880582](https://github.com/zuizui0223/tetsu/actions/runs/46656880582), [output artifact 15492044894](https://github.com/zuizui0223/tetsu/actions/runs/46656880582/artifacts/15492044894), reported ZIP SHA256 dbd5ced7f4b79a795aa78fb72db6037580dd8d426990ee77c76f40d1bb47fdf7. No new imagery, biology or changed thresholds.

## Direct spatial overlap

All 985 original railway-km measured draws and 838 complete control draws replayed. 794 distinct 100-km cells globally, only 50 contain both status measurements before intersection with biology. Exact EPSG:6933 origin and cell keys.

| Native butterfly panel | Cells | Both mapped rail statuses | Any habitat measurement | Both measured >=1/status (blocks) | Both >=2/status (blocks) | Both >=1 controlled/status |
|---|---:|---:|---:|---:|---:|---:|
|100km coverage25|686|635|223|21 (7)|1 (1)|12|
|100km coverage50|513|500|197|20 (6)|1 (1)|12|
|200km coverage25|384|363|219|60 (21)|10 (3)|47|

Primary gate >=100 cells with >=2 measured points/status and >=20 blocks fails all panels. None has >=8/status; only one 200-km cell has >=4/status. No biological association fitted. Inactive-centered original paired transect overlap is an upper bound: 48/42/67 pairs for the three panels; both single transects 47/41/66, both with controls 32/27/46. Active partner's cell may differ. Do not count these as same-cell direct exposure.

## Physical habitat contrast inside native butterfly geography (not biological effects)

Shared biological-block weighting min(status draw counts), fixed >=100 overlap-equivalent draws and >=20 blocks; spatial block bootstrap 3999 draws. Active minus inactive, percentage points:

| Metric | 100km coverage25 (24 blocks, 101 equivalents) | 200km coverage25 (34 blocks, 147 equivalents) |
|---|---:|---:|
|All-open edge|-1.52 [-9.54,10.53]|+2.24 [-5.33,12.38]|
|Grass/shrub/bare edge|-4.32 [-7.39,-0.57]|-2.34 [-6.27,1.90]|
|Crop/built-dependent edge|+2.80 [-5.66,15.09]|+4.58 [-2.88,13.99]|
|Built center|+21.70 [9.13,37.00]|+28.32 [18.75,39.44]|
|Tree center|-5.42 [-20.52,7.77]|-10.29 [-22.80,-1.28]|

100km coverage50 rail 19 blocks/94 equivalents fails fixed gate; 100km both local-control panels also fail. 200km controlled excess (31 blocks/116 equivalents): built center +20.05 [13.88,26.57] pp, all-edge +.87 [-9.80,12.53], natural edge -2.61 [-8.56,3.20], crop/built-dependent +3.48 [-4.98,11.75], tree center -6.03 [-15.62,5.96]. Exploratory, nominal intervals, same satellite sample. No general all-edge excess or butterfly mechanism established.

## Sampling decision

Minimum added measured points to reach 8/status in every dual-status mapped cell: 9850 broad 100km, 7720 strict 100km, 5350 broad 200km (simple counts, not attempt budget or statistical power). Prefer an outcome-blind stratified first tranche of up to 200 strict dual-status cells across available original blocks, 8 measured points per status (3200 targets, before failures), with fixed per-cell/status length sampling and fixed geometry/imagery eligibility. Freeze eligible rail length, status scope and minimum separation before opening raster/biological responses; no replacing failed cells after outcomes. Use full broad frame as replication/sensitivity rather than treating strict sample as global. The 513 panel remains a coverage-dependent candidate. The next independent measurement can be attempted only after a geometry support audit; no promises of actual 3200 valid points. Distinguish mapped active/inactive status from actual traffic and legal closure, 2021 imagery from 2026 maps. Main unchanged.
