# Historical HWI reproduction gate | 2026-12-08 JST

Input editorial revision [e439249](https://github.com/zuizui0223/tetsu/commit/e4392492a9532ff7ccca23757f2020c1aaf6afb7). The main paper uses a historical comparison which was not covered by the 537-boundary baseline/AGB replays. The original [successful run 45590411848](https://github.com/zuizui0223/tetsu/actions/runs/45590411848) and [historical decision](https://github.com/zuizui0223/tetsu/blob/b6ea4835b247d4c78a60583e80fb01b975afc440/docs/railstatus_bird_hwi_final_historical_decision.md) were traced. All fifteen ZIP inputs/references listed in the [manifest](HWI_HISTORICAL_REPLAY_MANIFEST_20261208.json) were marked nonexpired at audit; their earliest expiry is 2027-02-22 10:21:16 UTC. This is metadata inspection, not yet a replay pass. No raw data or identity-bearing records are republished.

## Targets, fixed before replay

| Existing comparison (low minus high, Jaccard) | Historical support | Archived value |
|---|---:|---|
| Native block FE status contrast, original without new road crossing | 693 boundaries | +0.03169 [0.00485, 0.05854] |
| Native endpoint FE status contrast | 693 boundaries | −0.01999 [−0.04827, +0.00828] |
| Habitat × migration-standardized status contrast | 396 boundaries | +0.00331231246590432 [−0.023641626791484724, +0.030266251723293364] |
| Standardized active-crossing coefficient | same 396 | +0.00431 [−0.01846, +0.02708] |
| Raw active-crossing coefficient on the same standardized design | same 396 | +0.01899 [−0.00097, +0.03896] |
| Direct standardized-minus-raw active contrast | same 396 | −0.01468 [−0.04107, +0.01171] |
| Conditional status contrast after adding 2020 woody AGB | same 396 | +0.004361057725655031 [−0.023345139917570305, +0.03206725536888037] |

The original stored high-minus-low contrasts are sign-reversed only for presentation; the replay compares models in the original convention. The original native unadjusted result is distinct from the later road-crossing-adjusted result (+0.0321 in Fig.1), whose archived run is [46084409163](https://github.com/zuizui0223/tetsu/actions/runs/46084409163); the present gate does not reconstruct that road-crossing extension.

## Replay design

[Wrapper](../../scripts/replay_archived_hwi_historical.py) downloads/validates 15 specified ZIPs by exact digest, length, CRC and expected basename in the temporary runner directory. It uses the original estimator checkout at `0fe20bd`, including source validations, frozen candidate geography (1645), exact 2025 reproduction and the original first native land50 frame. Only the reporting callback is replaced: on the first panel it reuses the exact HWI group construction, within-boundary stratum weights and standardized response/design functions, and compares 20 existing block/endpoint fits to the original output including support statuses, estimates and interval endpoints (absolute tolerance 1e-8). The conditional panel must have 396 unique boundaries and 23 residual-active blocks, with the stored stratum counts. The final AGB check adds only the existing two log1p endpoint biomass covariates, with no boundary loss, against the stored value in global_200km_edge_results.json. If any check fails, it fails closed, with no alternative model or threshold selected. The receipt separates original native model replay and the AGB match.

[Workflow](../../.github/workflows/tetsu-hwi-historical-replay.yml) obtains the original climate/map files and uses the pinned estimator's checksum checks. Only the verification receipt is uploaded. The original raw historical observations are not rescanned, and no new biological inference, data publication, license clearance or independent replication is claimed. Until successful stdout and receipt are inspected, this remains a prepared verification gate.

## Executed result — PASS (2026-12-08 JST)

[Run 47861564630](https://github.com/zuizui0223/tetsu/actions/runs/47861564630) / job 146776732988 completed successfully at `039a1ba`. The actual successful stdout reports all 20 original native-land50 model checks passed (including unsupported endpoint cases), 396 unique conditional boundaries and 23 residual-active blocks, and the exact previously reported biomass-adjusted estimate +0.0044 (−0.0233 to +0.0321). All 15 input/reference ZIPs and the original Natural Earth/WorldClim source SHA256 checks passed, including the original 2025 source benchmark. [Receipt summary](HWI_HISTORICAL_REPLAY_SUCCESS_20261208.json) · [Detailed receipt artifact](https://github.com/zuizui0223/tetsu/actions/runs/47861564630/artifacts/16078034213). No raw observation rescan, new threshold, independent biological validation or road-crossing-augmented 693-boundary replay. The manuscript now includes the endpoint sensitivity and direct same-support standardization difference in Results; this does not change the primary 537-boundary estimate or any figure data.
