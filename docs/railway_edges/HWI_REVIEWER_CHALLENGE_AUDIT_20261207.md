# Reviewer challenge audit: identification, geographic support and trait definition | 2026-12-07

Input [0feb6e2](https://github.com/zuizui0223/tetsu/commit/0feb6e2136312c6fa2ae74f112235c4be74c09e2), with both [normal checks](https://github.com/zuizui0223/tetsu/actions/runs/47786290404) and [figure export](https://github.com/zuizui0223/tetsu/actions/runs/47786276882) successful. Editorial and source-code audit, not a new statistical fit. No new data or model estimates; paired differences sign-converted from high-minus-low to low-minus-high.

| Reviewer challenge | Existing evidence and revision | Remaining limitation |
|---|---|---|
| Was HWI selected after inspection? | Original guild code calls HWI and block FE secondary; focal association explicitly exploratory | Independent prespecified confirmation not established |
| Are six continents independent confirmations? | 264/537 North American; five estimable omissions positive; North America omission has 19 varying-active blocks, below 20 | Generalization without North America unresolved |
| Is wing shape itself responsible? | Paired v418 re-ranking results and unsupported endpoint FE panels now in Results and S7 | Absolute trait gaps, guild composition and detection change together; no causal decomposition |
| Are status groups mutually exclusive? | 149 active-only, 31 inactive-only, 324 both, 33 neither; joint coefficient difference, fixed map year | Placement, status history, active presence in both cells; not a cessation experiment |
| Are records and repeated years independent? | Deterministic observer halves, 10/3/5 gate; equal-weight 1000-km blocks, annual score covariance | Shared species, observers and cells; residual dependence remains possible |
| Does vegetation prediction establish habitat causation? | Corrected configuration to mean **area fraction in opposite-edge-spanning vegetation components** across nine windows, not fraction of windows; target effort/richness conditional; ridge 0.01 | No prediction to wholly unsurveyed sites; no causality |
| Do competing-process tests rule out mechanisms? | Main Table 4 and Fig.5 retained | No equivalence or pooled causal decomposition |
| Is analysis fully reproducible and ready? | Archived aggregate replay passed; main figures 1–5 plus S1 export verified | Raw occurrence rescan, historical subset replay, source rights, durable archive, S2–S4 exports and author approval remain open |

## Verification

- [Omission JSON](hwi_continent_transfer.json), [paired sensitivity JSON](v418_paired_HWI_contrast.json), [archived replay](hwi_537_partition_replay_verified.json).
- Original [guild model](https://github.com/zuizui0223/tetsu/blob/f778fd07eff06a3b8fce5690688c3419276f2132/scripts/analyze_world_railstatus_bird_avonet_connectivity.py), [observer split](https://github.com/zuizui0223/tetsu/blob/f778fd07eff06a3b8fce5690688c3419276f2132/scripts/scan_world_railstatus_observer_split_beta.py), [guild scanner](https://github.com/zuizui0223/tetsu/blob/f778fd07eff06a3b8fce5690688c3419276f2132/scripts/scan_world_railstatus_bird_avonet_guilds.py), [temporal covariance](https://github.com/zuizui0223/tetsu/blob/f778fd07eff06a3b8fce5690688c3419276f2132/scripts/analyze_world_railstatus_bird_temporal_influence.py), [grid weights](https://github.com/zuizui0223/tetsu/blob/f778fd07eff06a3b8fce5690688c3419276f2132/scripts/analyze_original_world_railkm_plant_richness_Jaccard_v371.py), [vegetation prediction code](../../scripts/analyze_hwi_reach_vegetation_prediction.py) inspected.
- Main estimate +0.0294, Tables 1–4 and Figs.1–5 retained; S6–S7 add existing sensitivities. No numerical files changed. Main text 7976 whitespace-delimited tokens including Markdown syntax and declarations; structured abstract 235 tokens excluding keywords. Not final typeset word count.

## Editorial cross-check

The 1,000-m positional-accuracy limit was checked in the pinned [original scan source](https://github.com/zuizui0223/tetsu/blob/f778fd07eff06a3b8fce5690688c3419276f2132/scripts/scan_fullworld_2025_iNat_plant_macro_grid_v369.py) and stated in Methods. Supplementary Tables S6–S7 are placed after S1–S5 to preserve order of labels. The precise executed AVONET source route (official archive or pinned derivative fallback), exact occurrence archive metadata and all redistribution terms still need a durable provenance manifest; the source code's fallback is not itself proof of the file used. No data reanalysis or author approval.


## Source identity follow-up

The executed AVONET route and snapshot hashes are now recorded and Methods/Data availability corrected. The actual source CSV was a published derivative after direct official retrieval failed; 9,872 species matched and median 21. [Source manifest](HWI_REPRODUCIBILITY_MANIFEST_20261207.json) · [Reproduction guide](HWI_REPRODUCIBILITY_PACKAGE_20261207.md). Prior CI 47791743321 and 47791736187 succeeded on 7d90f29. Permanent archive, rights and raw reconstruction remain open.
