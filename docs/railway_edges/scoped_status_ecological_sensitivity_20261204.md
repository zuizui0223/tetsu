# Scoped railway status correction: grid and ecological sensitivity (2026-12-04)

## Verified exclusion diagnostic
Run 47278457365, job 144857882790, success; artifact 15814810355, runner-reported SHA256 4174cfda38e4083d11e0da5a2e9cce9588841b04b43e04822b5de745f3d7bd37. Original four NRWN draw panels and distance distributions replayed. At 80m, operational Main local normal 305/1024 -> point-local 972/1024; macro active 978/1024. Other operational 879 ->980, macro984. Discontinued Main whole-inactive 186 -> point inactive 537, macro inactive537. Other discontinued 434 ->483. Categories may overlap nearby. Among operational Main draws, 744 nearest geometries failed local normal due to a surface flag anywhere on the source segment; 737 nearest points classified normal under point scope (count of point-normal among all nearest nonnormal exclusions, not specifically cross-tabulated surface-only). This explains much of the previous strict local exclusion, not actual operation validation. NRWN date mismatch remains. Global macro did not exclude surface flags. Global full 2,054,855 rail rows, 24,920 scoped status rules, 278 rows change category partition. Active +1622.785056 km, inactive -1622.785056, subway +20.325086, tram +18.973972.

## Grid reaggregation
Run [47305817314](https://github.com/zuizui0223/tetsu/actions/runs/47305817314), job 144948415399, success, head be4591fceab3a93e6f59eb2e8bde23af1263514e. Artifact 15826617588 SHA256 e751b401e04aba4cc5cfdd40149795e24c18965cde6b6110ff729e16ceb6b66b independently verified and CRC passed. Script scripts/aggregate_scoped_rail_status_grid_delta.py. All changed rows and category totals reproduced. Original geodesic grid clipping on whole original segments subtracted, same routine on geodesically split constant-status sections added. 188 affected 100km cells / 131 affected 200km cells; no new unassigned lengths; max residual 2.53e-7 km.

## Actual local ecological refit
Original frozen 369-cell / 45-block plant height and bird openness source archives reproduced (max error 3.47e-14 and 2.45e-14 respectively). Also 345-cell/40-block independent observer halves for height. Same cells, controls, outcomes, years and weighting. Only four log(1+km) infrastructure variables updated from original raw lengths and grid deltas. 53 of 369 cells intersect affected 200km cells (44 Europe,8 N America,1 Africa), 48 active/inactive transfers sum 478.955095 km, maximum 112.079805 km in one cell. 9 tram changes total +18.721222 km. No subway changes on support.

| Six land-cover terms; contrast | Old | Scoped | Scoped approx block-t 95% CI |
|---|---:|---:|---|
| Height 369, 2023–24 active-inactive | -.01378907 | -.01379479 | [-.02468772,-.00290186] |
| Height 369, 2023–24 active-road | -.03559217 | -.03559346 | [-.05593768,-.01524923] |
| Height 369, 2025 active-inactive | -.00962771 | -.00961994 | [-.02059609,.00135622] |
| Height 369, 2025 active-road | -.01759072 | -.01759971 | [-.04397079,.00877137] |
| Height 345 halves, 2023–24 active-inactive | -.02096474 | -.02095877 | [-.03427051,-.00764703] |
| Height 345 halves, 2023–24 active-road | -.03261749 | -.03263057 | [-.05940109,-.00586005] |
| Height 345 halves, 2025 active-inactive | -.01225487 | -.01222255 | [-.02442392,-.00002117] |
| Height 345 halves, 2025 active-road | -.01456685 | -.01458850 | [-.04544309,.01626610] |
| Bird openness 369, 2023–24 active-inactive | -.02060201 | -.02085976 | [-.04973075,.00801122] |
| Bird openness 369, 2023–24 active-road | -.04825865 | -.04812900 | [-.08429041,-.01196759] |

All original and six-cover panels retained, including 2023 and 2024 individual years and paired block-score coefficient changes. Maximum absolute change across all listed coefficient/contrast estimates over all panels and periods 0.00026911. Inference essentially unchanged. The original 2025 full-observer height intervals remain uncertain; no new temporal replication. This is map coding sensitivity, not independent ecological replication or causal evidence. Bird openness is not HWI; boundary crossing counts cannot be corrected with gridded length deltas. Butterfly and HWI not refit here. Existing local geometry eligibility needs separate point-scoped source check; the 30-year historical Canada nulls and inadequate dated alignment remain. No main changes.

Reproducibility archive tetsu_scoped_status_ecological_sensitivity_20261204.zip (user-side SHA256 5be8c81d812bf95ddf6f6d56f96bda050bb97205bd38877aa5d1523e666b1cd0, CRC passed) contains exact source aggregates, grid delta, all results and runnable local code. Raw data not uploaded to repository.
