# Common-landscape functional panel: source-verified outcome (2026-12-01)

[Successful original run 46542372918](https://github.com/zuizui0223/tetsu/actions/runs/46542372918), frozen commit `6a7ce93f884a8ebc7bb82864651903affda3ded5`, artifact [15435914614](https://github.com/zuizui0223/tetsu/actions/runs/46542372918/artifacts/15435914614), ZIP SHA256 `a09f67ef7128d9ae3677f14ef0769a74b206e22f7b72ff9eeeabbb20de0702c5`. All three prior ZIP digests verified, synthetic checks passed and original height/bird coefficients and intervals replayed on 369 cells (tolerance 1e-9). No new observation census.

## Main result: the proposed directional synthesis is NOT supported
200-km, land80, original plant-defined universe. 2023–24 fixed intersection: 230 cells before removing singleton blocks, 227 after, 27 blocks: Europe118, North America99, Asia10. Plant and bird coverage>=50%, butterfly>=25%. Known species>=20, observers>=5 per taxon-year. Same vector road log-km, environmental model and block FE, taxon-specific effort/coverage.

| Response | active | inactive | road | active-inactive | active-road |
|---|---:|---:|---:|---:|---:|
| Plant stature | -.005730 | +.002171 | +.018557 | -.007901 [-.015512,-.000290] | -.024286 [-.038702,-.009870] |
| Bird openness | +.004494 | +.005614 | -.050344 | -.001120 [-.022600,.020361] | +.054838 [.020160,.089515] |
| Butterfly edge affinity | -.003536 | -.000059 | +.003534 | -.003477 [-.012952,.005997] | -.007070 [-.021418,.007277] |

Approximate 95% block-score intervals; exploratory. Original 369-cell bird active-road -.045953 [-.081144,-.010762] **reverses** on shared support; original active slope -.021954 [-.041605,-.002304] becomes +.004494 [-.008968,.017957]. Do not imply dense-habitat bird sorting universally or that road itself caused reversal. The analysis changes eligibility/geographic support, not the frozen geographic or environmental variables; the selected sample is not a random subset. Butterfly edge prediction does not replicate on this 200-km plant-selected geography, and earlier 100-km results remain separate.

## Cross-outcome paired contrasts
Pooled common-cell-year outcome SDs .080743 (height), .104862 (bird), .068207 (edge). Divide effects and paired block scores by these SDs; units are descriptive standardized CWM responses per log-km, not a common physical biological trait.
- Active-road: height -.300788 [-.479329,-.122246]; bird openness +.522951 [.192255,.853646]; butterfly -.103658 [-.314010,.106693].
- Height minus bird: -.823739 [-1.230390,-.417088]; edge minus bird: -.626609 [-.985092,-.268126]; edge minus height +.197130 [.006536,.387723].
- Active-inactive cross-taxon paired differences all include zero.
- Stricter butterfly coverage50: 192 cells, 26 blocks, Europe115, North America67, Asia10. Active-road height -.016654 [-.034419,.001111], bird +.073293 [.040692,.105893], edge -.004398 [-.026529,.017733]. Height-bird standardized difference -.891278 [-1.280693,-.501863], edge-bird -.768767 [-1.250022,-.287511], edge-height inconclusive. Active-inactive edge -.001629 [-.013940,.010682].
- Leave Asia out: 217 cells/23 blocks, direction flags unchanged. Omitting Europe (109/14) or North America (128/17) fails fixed support; do not relax gates or claim independent continent replication.

## Decision
Only 1/3 frozen primary directional conditions satisfied; 0/3 under stricter butterfly coverage. No integrated universal habitat-template claim. The plant stature contrast is the most defensible lead; butterfly edge and bird HWI/habitat remain separate scale/coverage-sensitive responses. A paired standardized difference cannot establish biological mechanism or cross-taxon equivalence. No multiplicity correction. Do not reverse the hypothesis after seeing the result and call it confirmed.

Next audit: explicitly partition original 369 into retained vs excluded, quantify geographic/effort/coverage selection and exposure variation; test paired slope differences on jointly supported blocks, with a fixed common geography and no sign-based choices. Distinguish selection from independent replication. Independent non-eBird bird census / local plant size and seed mass are distinct evidence. The already existing five-trait matched result supports size-related contrast more than a generic SSD/leaf economics syndrome. No main merge, no changes to earlier analysis branches.
