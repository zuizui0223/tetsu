# Forest context moderation and land-cover composition — 2026-12-04

## Authenticated existing sources
Background CI [46640911163](https://github.com/zuizui0223/tetsu/actions/runs/46640911163), artifact 15484409995; matched road/rail edge CI [46613105994](https://github.com/zuizui0223/tetsu/actions/runs/46613105994), artifact 15470015646; cross-track class CI [46883788400](https://github.com/zuizui0223/tetsu/actions/runs/46883788400), artifact 15606280930. Exact source archive SHA256 and CRC checks pass. Previous forest-context point estimates and 144 built-cover point/interval checks replay exactly. No new imagery or biological records.

## Matched forest-context moderation
Same blocks across both contexts: match 0, 1, 2 tree-majority centers among two 500m controls within each 1000-km block, then pool matched contexts 1/2. Common block weight min of both context-specific overlap masses. 20 blocks, 48 equivalent draws per status/context. Joint 19,999 block bootstrap draws. Family 95% Bonferroni intervals over five moderation endpoints. Built-center active-minus-inactive local excess +15.71 pp without forest, +20.60 pp with forest. Forest-minus-no-forest moderation +4.88 [-19.13,23.38]; tree-majority center -15.50 [-33.14,6.09]; natural-open edge +0.05 [-16.66,18.84]; natural-open center +11.88 [-5.10,37.68]; crop/built-dependent center +1.64 [-26.43,22.62]. None excludes zero after correction, including equal-block weighting and binary forest-availability sensitivity (22 blocks). Built moderation sign varies by weighting. No equivalence claim. Context observed concurrently, not pre-closure conditions.

## Complete categorical composition of 60 matched triples, 28 blocks
WorldCover codes grouped into built, tree, shrub/grass, crop, bare, other, mutually exclusive and exhaustive. Center -10/0/+10m minus outer -150/-100/+100/+150m. Equal block weights, paired 19,999 bootstrap draws, contrasts active-inactive and active-road across all six classes (12-endpoint family).

| Class (pp) | Active | Inactive | Road |
|---|---:|---:|---:|
| Built | +11.88 | +1.71 | +15.00 |
| Tree | -1.29 | +2.41 | -10.07 |
| Shrub/grass | +2.03 | +7.94 | +2.36 |
| Crop | -11.26 | -11.24 | -6.75 |
| Bare | +0.12 | +0.07 | +2.13 |
| Other | -1.49 | -0.89 | -2.68 |

Class contrasts sum to zero by construction. No individual class contrast excludes zero after 12-endpoint correction; active-inactive built +10.17 pp (pointwise [1.16,19.02], family [-3.20,23.36]); prior two-endpoint family was narrower. Active-road built -3.13 [-23.93,16.72]. No conversion or temporal trajectory inferred from spatial composition.

## Decision
Retain larger-sample localized built-cover association as physical description. Forest-specific moderation, natural edge enrichment and causal biological link remain unconfirmed. Previous native transport and HWI habitat transfer tests (46646104840 and 46635651948) did not establish robust improvements. Avoid more outcome searches on same data. New independent aligned near/far biological sampling or dated closure cohort is required for stronger inference. 2021 imagery vs 2026 mapped status; heterogeneous road classes, selected tangent geometry, no actual traffic/closure date. Exploratory family-specific correction only. No main changes.

Runnable code, verified input archives and full JSON in user-side tetsu_habitat_context_composition_20261204.zip (SHA256 c63c0e9c3de0f013253f109bf9e3ec26fb8990b1f29500d8ca97728242714b76), not uploaded as raw data.
