# Railway habitat contrast on common local-control forest context — 2026-12-04

Source [CI 46640911163](https://github.com/zuizui0223/tetsu/actions/runs/46640911163), artifact 15484409995, ZIP SHA256 be956af3c98be9b527c1af3001fbd17d99896c1595b081ad18c3986f775673e6 verified locally. 838 complete rail/control sets (403 active, 435 inactive); previous shared-block overlap and nine point estimates reproduced to 5.56e-17. Retrospective context match using number (0/1/2) of tree-majority centers among the two nearby nonrail controls, not rail flanks or pre-event forest. Match within 1000-km blocks x context, weight shared stratum by min status count. Rail minus mean control, then active minus inactive. Joint block bootstrap 9999 draws; Bonferroni family 95% intervals for five endpoints in each panel. Minimum 20 shared blocks and 25 overlap-equivalents per status for intervals. No new imagery.

| Endpoint, percentage points | Common block/context (54 blocks, 191 equivalents/status) | Forest available (>=1 forest-majority control; 33 blocks, 95 equivalents/status) |
|---|---|---|
| Built-center pixel fraction | +19.82 [12.37,27.65] | +19.56 [5.67,28.49] |
| Natural-open edge | -3.89 [-10.24,2.02] | -3.79 [-12.05,5.62] |
| Tree-majority center | -8.46 [-17.67,2.38] | -15.50 [-28.90,1.00] |
| Shrub/grass/bare-defined open center | -9.19 [-19.15,-0.28] | -1.33 [-10.29,10.67] |
| Crop/built-dependent open-center classifier | +18.08 [6.29,28.44] | +16.27 [-3.56,29.00] |

Natural-open includes bare ground and is not equivalent to natural vegetation. Crop/built-dependent is the difference between nested classifiers, not pure artificial area. Both controls tree-majority yields 16 shared blocks (33 equivalents/status), descriptive only. No forest-control subgroup: 41 blocks/96 equivalents, built +20.08 [9.64,32.93]. No formal between-context moderation test. Family adjustment is within-panel only, not project-wide. Controls need not be road-free. 2021 imagery vs 2026 map, no operation/closure dates or temporal change.

[Existing matched road/rail localization CI 46883788400](https://github.com/zuizui0223/tetsu/actions/runs/46883788400), artifact 15606280930, ZIP SHA256 c50173908d3a02d938258273fab9ff037fe2ba441d75d6ca4eb55b26c7156271 verified. 60 triples, 28 blocks; built center-minus-outer active +11.88 pp, inactive +1.71, road +15.00. Active-inactive +10.17 [0.15,20.29] family interval; active-road -3.125 [-19.35,12.85]. No equivalence or exact width inferred. Different support from the 838-point sample. Existing STB pre/post convergence results remain null; do not repeat outcome searches or infer rapid forest recovery.

Interpretation: operational-category contrast in localized built cover, not a general natural forest-edge enrichment, is the supported physical description. Neither this nor the landscape stature and HWI results identifies a causal vegetation pathway; local species support remains inadequate. Code and exact aggregate source archives plus JSON results in user-side tetsu_forest_control_overlap_20261204.zip (SHA256 ed2346d900ecb3f64591baeecd70f4a432aa5a9f0aefc066c54867c30687a6c5), not uploaded as raw data. Main unchanged.
