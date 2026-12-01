# Within-pair Slovenian perennial seed-mass sorting (2026-12-01)

[CI run 46576850149](https://github.com/zuizui0223/tetsu/actions/runs/46576850149), artifact 15453181473, downloaded ZIP SHA256 verified: 79c40a974a9f2060aafd7def03342768e85f66db16816efd634bae45fa5ce729. Original Slovenian workbook SHA256 and author-scaled trait archive checked. Previous paired trait means reproduced: 48 sites, 14 routes, height -0.0057859431, seed mass +0.1186153202.

## Observed paired species pools
Original strict source perennial label (not the primary globally harmonized trait label): 173 same-side shoulder/toe pairs, 89 sites, 15 routes; 481 shoulder-only, 815 toe-only, 468 shared species-by-pair incidences. 136 pairs have both discordant outcomes before trait matching. For original cover, 170 pairs have both values in [0,100]; 154 lower at shoulder, 6 equal, 10 higher. Medians 40 vs 90; route-equal mean difference -32.8546 [-42.0107,-23.6984] in original cover units, not calibrated percent.

## Conditional sorting
Primary globally harmonized nonwoody perennial, complete case height and seed mass, >=5 known taxa and >=50% eligible coverage in each zone: 68 pairs eligible; 63 informative pair strata, 47 sites, 14 routes, 102 species, 583 discordant recorded species-pair incidences (261 shoulder-only, 322 toe-only). Both-zone taxa (276 incidences before FE) excluded from the binary conditional response. Pair fixed-effect weighted linear probability model with route/site/side equal weighting. Two-way route/species cluster uncertainty with 13 df. Predictor units are the original author-standardized log seed mass and height. This is not an unconditional occurrence or establishment probability.

| Seed-mass term | Coefficient [approx 95% interval] |
|---|---|
| Seed only | +0.17078 [0.06065,0.28092] |
| + height (primary) | +0.18944 [0.07126,0.30762], unadjusted p=.00420 |
| + height, family dummies | +0.28116 [0.05637,0.50596] |
| + height, dispersal guild dummies | +0.19202 [0.05976,0.32429] |
| relaxed 3/25%, + height, 906 incidences, 104 pairs | +0.20510 [0.11792,0.29229] |
| stricter agreement with original perennial label, + height, 362 incidences, 45 pairs | +0.20357 [0.00381,0.40334] |

Primary height coefficient -0.16730 [-0.43363,0.09903]. Primary leave-one-route-out seed coefficients +0.16843 to +0.20949 (all 14). The family and dispersal-guild sensitivity covariance matrices are indefinite; individual diagonal intervals are approximate and should not be treated as rigorous joint inference. Route-only and species-only intervals for the primary cohort family/guild seed terms also remain positive. With strict agreement on life history, family/guild intervals cross zero. Do not claim complete control of phylogeny or actual dispersal.

## Cover moderation
62 informative pairs/572 incidences with valid cover. Interaction with lower absolute shoulder cover (one IQR, 32.5 source units): -0.01932 [-0.10855,0.06991]. Interaction with greater toe-minus-shoulder cover contrast (one IQR, 40 source units): +0.01203 [-0.13135,0.15541]. Neither supports stronger seed sorting in sparser plots. Vegetation cover is contemporaneous, potentially endogenous.

## Claim ceiling
Large-seeded perennial species are relatively more likely to be recorded exclusively in ballast shoulder than exclusively in toe among the paired observed discordant species pool, conditional on height. Not evidence of higher survival or seed arrival rates, no train carriage measurement; no extrapolation of these observational Slovenian results to all railways. Same source data as earlier plot means, exploratory and no project-wide multiplicity correction. Conditional sorting is not the same estimand as the global rail-minus-road contrast. Next priority: identical paired conditional model in MIREN and independent Kashmir rail/interior plots if sufficient trait coverage, report all gates; direct establishment data would be required for a causal mechanism. Main unchanged.
