# HWI 537 archive replay gate (2026-12-02 JST)

No new biological analysis: reconstruct the already reported unadjusted 2023–25 model and its exploratory additive decomposition, then compare against the saved output. This is a newly written verification wrapper, not the recovered original partition-specific executable.

| Pinned input | Provenance |
|---|---|
| Exact 537-boundary model frame | [artifact 15469412617](https://github.com/zuizui0223/tetsu/actions/runs/46613959756/artifacts/15469412617), SHA256 `808f304ca21276b6c0f76d8ee4ed802d68a7b2088f7e099c8ff72e0f5f5b5f6f` |
| Original observer-half guild aggregate | [artifact 15006167870](https://github.com/zuizui0223/tetsu/actions/runs/45578805811/artifacts/15006167870), SHA256 `27c3547c272415fd1c2837225fbab6f38c501c694dc7ff3ee8eec427821133e2` |
| Original estimator | [pinned temporal estimator](https://github.com/zuizui0223/tetsu/blob/f778fd07eff06a3b8fce5690688c3419276f2132/scripts/analyze_world_railstatus_bird_temporal_influence.py); original guild construction and overlap functions at the same commit |
| Stored results | [global](global_200km_edge_results.json), [groups](hwi_group_components.json), [partition](hwi_similarity_partition.json) |

Both artifact metadata records were checked and not expired at audit time. The frame retains model covariates and high-minus-low Jaccard; the guild aggregate retains shared and union counts plus endpoint species counts for each observer-half pairing. Reconstruct J and T separately for 01 and 10, then average; do not transform an already averaged Simpson value. Require original minimum counts (10 observations, 3 observers, 5 species per half) and positive denominators. Check exact pair support, original design, low-minus-high sign, 537 boundaries, 72 blocks, 29 varying-active blocks, and annual cluster covariance.

[Script](../../scripts/replay_archived_hwi_537_partition.py) · [workflow](../../.github/workflows/tetsu-hwi-manuscript-replay.yml). Expected acceptance tolerance: 1e-8 for point estimates, intervals and covariance; 1e-12 for row identities. The gate **passed** in [workflow run 46893606336](https://github.com/zuizui0223/tetsu/actions/runs/46893606336). All 15 comparisons of coefficients, approximate intervals and annual covariance matrices matched, with 537 boundaries, 72 blocks and 29 varying-active blocks. Both ZIP SHA256 checks passed. This original run covers the baseline only; a [separate subsequent replay](HWI_537_AGB_REPLAY_GATE_20261202.md) now also covers the biomass adjustment. Raw observations were not rescanned. The result remains exploratory, with computation independently verified on the same archived inputs. [Verified stdout JSON](hwi_537_partition_replay_verified.json) · [Output artifact](https://github.com/zuizui0223/tetsu/actions/runs/46893606336/artifacts/15611131589).

Local reproduction (with both original ZIPs, and the pinned helper checkout on PYTHONPATH):

```sh
python scripts/replay_archived_hwi_537_partition.py --self-test
PYTHONPATH=frozen-helpers/scripts python scripts/replay_archived_hwi_537_partition.py --frame frame.zip --guild guild.zip --out replay.json
```
