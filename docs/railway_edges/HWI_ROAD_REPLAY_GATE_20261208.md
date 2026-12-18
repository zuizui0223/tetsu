# Road-versus-rail reproduction gate — 2026-12-08 JST

The original [road-comparison run 46084409163](https://github.com/zuizui0223/tetsu/actions/runs/46084409163) tested actual GRIP4 type-1 highway and type-2 primary-road crossings, not just road density. The [frozen analysis plan](https://github.com/zuizui0223/tetsu/blob/b9aa1271bef2b564fc3f1672d82c9aa75d4a0d9a/docs/railstatus_hwi_road_crossing_frozen_20261128.md) identifies the native historical 396-boundary standardized comparison with type-1 highways as primary. The 693-boundary raw, 2025 benchmark, Simpson, land80 and endpoint-FE analyses are sensitivity comparisons.

The new wrapper authenticates 21 original ZIP inputs and references, reconstructs the seven regional road-crossing files without rescanning the road network, uses the original pinned estimator and source validation, and compares all output leaves (including unsupported statuses and all coefficients) at 1e-8 absolute tolerance for finite floats. It replays 96 original model specifications across two land gates, two time/geography panels, two HWI definitions, two FE definitions, two similarity metrics, and three crossing models. No altered weights, new observations, new thresholds or new biological test.

| Existing contrast (low minus high HWI; block FE) | Estimate [approximate 95% interval] |
|---|---|
| 693 raw boundaries, highway-adjusted active minus inactive | +0.03205 [+0.00498,+0.05912] |
| 693 raw boundaries, active minus highway | +0.02015 [−0.00523,+0.04553] |
| 396 standardized boundaries, active minus highway (original primary comparison) | −0.00706 [−0.03591,+0.02179] |
| 396 standardized boundaries, active minus type-2 primary road | Unsupported (8 residual road blocks) |
| 537 raw 2025 benchmark boundaries, active minus highway | +0.01542 [−0.01255,+0.04338] |

The intervals are not equivalence tests. No railway-specific increment is established by these direct contrasts; the mapped active/inactive contrast and the active/highway contrast are different estimands. Both endpoint cells contain mapped active rail, so results cannot identify a comparison to road-only landscapes. The saved estimates above are from the original successful run log; the new replay is not yet certified. No new raw archives are added to the repository.

[Input manifest](HWI_ROAD_REPLAY_MANIFEST_20261208.json) · [Replay code](../../scripts/replay_archived_hwi_road.py) · [Workflow](../../.github/workflows/tetsu-hwi-road-replay.yml). Earliest expiry of the frozen source archives: 2027-02-22T10:21:16Z.

## Editorial integration

The original successful run's stdout was checked before editing the manuscript. The direct highway comparison is now a main Results paragraph and Table 4 row, rather than solely a road-adjustment sensitivity. Supplement documents the original primary comparison and support failures. The abstract is synchronized. New replay status must be established separately from the original saved result. No numeric estimate or figure asset was changed.

## Retrieval failure and repair

The first replay attempt [47955433701](https://github.com/zuizui0223/tetsu/actions/runs/47955433701) failed before any archived model was fitted, at the combined Natural Earth/WorldClim download step (curl exit 28, repeated connection timeout). The original log does not uniquely distinguish which URL failed. The workflow now retrieves the same pinned Natural Earth object through the GitHub contents API, separates climate retrieval, and explicitly checks both original SHA-256 digests before running the original estimator. No alternate climate/map version, modified model or relaxed tolerance is permitted. Prior archived estimates and publication text remain unchanged; rerun success is not yet established.

## Second retrieval attempt

[47957153841](https://github.com/zuizui0223/tetsu/actions/runs/47957153841) verified the exact Natural Earth SHA-256 through the GitHub API, then failed at WorldClim (three connection timeouts, curl exit 28), before fitting any model. A historically documented alternate UC Davis route is tried only if the downloaded archive matches the same original SHA-256; failure to obtain exact bytes stops replay. The original road comparison remains available and the successful older historical replay remains valid. No road-replay pass is claimed.

## Third retrieval attempt — blocked before model fitting

[47958118554](https://github.com/zuizui0223/tetsu/actions/runs/47958118554) passed Natural Earth identity verification, but both WorldClim routes failed (historical host DNS failure; current host connection timeout). No model comparison was executed; no substituted climate version or relaxed checksum was accepted. The original published archived road comparison remains the source of the reported coefficients. A narrower 2025 benchmark verification using the previously frozen environmental model frame can be attempted without obtaining the raster again; this must not be confused with the full 96-model replay.

## Frozen-frame benchmark gate (separate, partial replay)

[Manifest](HWI_ROAD_FRAME_REPLAY_MANIFEST_20261208.json) · [script](../../scripts/replay_hwi_road_from_frame.py) · [workflow](../../.github/workflows/tetsu-hwi-road-frame-replay.yml). With the full road replay blocked by raster retrieval, independently authenticate the existing 537-boundary environmental frame, historical and original guild inputs, seven regional road files and original result ZIP (11 archives). Require identical original model fields and 2025 group aggregates, compare all road source receipts and the 12 original raw land50 2025 benchmark model specifications (two FE × two similarity metrics × three road specifications), including unsupported coefficients, at the original 1e-8 tolerance. The frame is archived, not reconstructed from WorldClim in this run. This is a strict subset of the 96-model replay: it does not reproduce the historical 693/396 road fits or certify the full pipeline. Success pending.

## Frozen-frame benchmark — PASS

[Run 48021301960](https://github.com/zuizui0223/tetsu/actions/runs/48021301960) matched all 12 original raw-2025 land50 road-comparison model specifications (212 output leaves at absolute tolerance 1e-8; 11 source ZIPs authenticated). The highway-adjusted active-minus-inactive estimate was +0.02844741520106763 [0.001996543116919873, 0.05489828728521539]; the direct active-minus-highway estimate was +0.015417786012478084 [−0.012549315817565503, +0.043384887842521674]. The direct type-2 primary-road coefficient contrast remained unsupported (17 residual road blocks). [Durable receipt](HWI_ROAD_FRAME_REPLAY_SUCCESS_20261208.json) · [CI artifact](https://github.com/zuizui0223/tetsu/actions/runs/48021301960/artifacts/16149901365). These use a previously archived environmental frame, not a newly extracted climate raster. Only 12 of the original 96 specifications have been newly replayed through this route. The 693/396 historical road-crossing extensions, other panels and complete environmental-source replay remain open. Original successful full road analysis and its reported values remain unchanged.

## 2026-12-13 full replay — PASS

[Run 49085716623](https://github.com/zuizui0223/tetsu/actions/runs/49085716623) / job 150990562384 succeeded at 3e26c9a0f1e654dadc8a0a9b02cbe7a49bd157c8. The official WorldClim route was retried with transport-only fallbacks; both exact external source SHA256 checks passed. All 21 input ZIPs passed size, SHA256 and CRC checks. All 96 original model specifications, including unsupported coefficients and model statuses, matched 1,577 output leaves at the original 1e-8 tolerance. The earlier 12-model replay is superseded in coverage. No new road geometry scan, raw occurrence scan or model selection. Original map coding retained; the separate scoped-status correction is not propagated to these historical road models. [Receipt](HWI_ROAD_REPLAY_SUCCESS_20261213.json) · [Artifact](https://github.com/zuizui0223/tetsu/actions/runs/49085716623/artifacts/16663129750). The direct rail–highway contrast remains uncertain in both periods, and the standardized historical primary-road contrast is unsupported. No equivalence or rail-specific causal effect is established.
