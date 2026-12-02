# HWI woody-biomass sensitivity replay gate — 2026-12-02

No new biological hypothesis or model selection. Extend the already successful [baseline replay](HWI_537_REPLAY_GATE_20261202.md) to the **previously reported** biomass-adjusted results in [global summary](global_200km_edge_results.json), [group components](hwi_group_components.json) and [partition](hwi_similarity_partition.json).

- Same 537 pairs in every year, 72 blocks, 29 active-varying blocks; same response, model weights, original estimator, and all baseline covariates.
- Additional authenticated input: [official ESA CCI Biomass v7 200-km aggregation, artifact 15014608778](https://github.com/zuizui0223/tetsu/actions/runs/45600821930/artifacts/15014608778), ZIP SHA256 `4bb22b00236eae01332ba322519b4c8bafe0a4e37249d7810c51aa3eb065ea43`. Artifact metadata confirms not expired at the gate definition. [Product DOI](https://doi.org/10.5285/6429d1aafe1e43b9b414e4a5a7f8b903); [original aggregation code](https://github.com/zuizui0223/tetsu/blob/f778fd07eff06a3b8fce5690688c3419276f2132/scripts/aggregate_world_ESA_CCI_biomass.py).
- Freeze 2020 woody AGB (Mg/ha) from the original 200,000 m equal-area grid. Compute endpoint log1p(AGB) and append its mean and absolute difference. This transformation is documented in [the existing plant-bird join](../../scripts/build_plant_bird_bridge.py). No alternate transformation, missing-to-zero substitution, or threshold selection if matching fails. Require every original endpoint to match and finite nonnegative values with positive valid area. The source has valid ocean zeros; this is coarse area-averaged woody biomass, not total plant biomass or local vegetation structure.
- Compare 15 archived estimates, intervals and annual covariance matrices at absolute tolerance 1e-8. If mismatch, retain failure and investigate provenance rather than select the closest model. The original partition-specific executable was not recovered; the replay wrapper calls the original temporal estimator.

```sh
PYTHONPATH=frozen-helpers/scripts python scripts/replay_archived_hwi_537_partition.py --frame frame.zip --guild guild.zip --agb agb.zip --out agb_replay.json
```

**Status at gate definition: not yet evaluated.** Do not change the manuscript's existing caveat until verified job output is available. This is an archive-input replay, not raw observation reconstruction or independent biological replication. The historical 396-pair conditional result is not covered by this gate.
