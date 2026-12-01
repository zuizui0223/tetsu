# Direct cross-study comparison of seed-mass sorting — 2026-12-01

## Verified source run
[CI 46594253708](https://github.com/zuizui0223/tetsu/actions/runs/46594253708), artifact 15460547971, SHA256 03d7b2d4fa0125c50a7cddb33cc76319a09ba08d709363b33d8f31d10b603d2c verified locally. All four previous pair-FE slope estimates reproduced for both coverage gates. Slovenia original shoulder-versus-toe and MIREN roadside-versus-interior pairs, known nonwoody perennials, exact same-species height and seed mass. Conditional on taxa recorded exclusively in one member of the pair. Author-standardized log trait values; pair FE and hierarchical equal weights. Shared exact species are clustered across sources, spatial clusters nested within source; approximate two-way cluster-t intervals with smaller source-specific cluster df.

| Complete-case gate | Slovenia pairs / discordant incidences | MIREN pairs / discordant incidences | Shared species | Seed slope difference [95% CI] | Height slope difference [95% CI] |
|---|---:|---:|---:|---|---|
| 5 taxa / 50% | 63 / 583 | 294 / 5909 | 89 | +0.21422 [0.06612,0.36231], p=.01113 | -0.23233 [-0.54487,0.08020], p=.12219 |
| 3 taxa / 25% | 104 / 906 | 418 / 6695 | 94 | +0.28697 [0.12395,0.44999], p=.00237 | -0.26766 [-0.64315,0.10782], p=.14635 |

The rail sample has 14 route clusters; road has 8 or 13 regional clusters. Holm correction over seed and height contrasts within each gate gives seed p=.02226 and .00474. These are overlapping sensitivity cohorts, not independent replication. All leave-one-region-out road seed slopes in the relaxed cohort are negative; the strict cohort ranges -0.03851 to +0.00429. Different physical reference zones, sampled regions and protocols confound transport mode and study. This is evidence for different *observed habitat contrasts*, not a causal railway effect or globally universal seed strategy.

## Kashmir
[Corrected source run 46594141459](https://github.com/zuizui0223/tetsu/actions/runs/46594141459) recovered 121 unique unambiguous binomials out of 123 original author headers after removing taxonomic authorities without imputing synonyms. The strict gate leaves no paired sites; relaxed gate yields 10 informative sites in 2014 and 2 in 2017, only one common to both years. 2014 seed coefficients +0.09235 (embankment), +0.07955 (interior 1), +0.06727 (interior 2); all two-way cluster intervals include zero. No independent confirmation of the Slovenia finding. Same 10 sites and one railway; references not independent.

## Shared-species follow-up
[CI 46646394058](https://github.com/zuizui0223/tetsu/actions/runs/46646394058) launched, synthetic tests passed, actual results not yet assessed at time of this note. Restrict to the intersection of discordant taxa in both studies, iteratively remove pairs lacking both outcomes and taxa no longer shared. Refit both source slopes and a pair plus species fixed-effect regression of study-by-seed and study-by-height. The latter absorbs species main effects common across both sources. Sensitivity reapplies original road support (>=4 informative pairs per road and >=2 roads per region). If fewer than eight spatial clusters per source remain, report descriptively or insufficient support, not a confirmatory result. No project-wide multiplicity correction; no causal establishment or transport inference. Main unchanged.
