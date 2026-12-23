# Online Resource 1 — Wing shape and regional bird species sharing across active and inactive railway landscapes

Author-review revision, 23 December 2026. This document consolidates the analyses used in the revised article; the [previous extended supplementary archive](railway_landscape_supplement_en.md) remains available for full local surveys, infrastructure and plant analyses, source checks and ancillary comparisons. Those analyses are not additional independent replications of the main result.

## S1. Frozen regional panel and validation

See the archived [reproducibility manifest](HWI_REPRODUCIBILITY_MANIFEST_20261207.json) and [reconstruction receipt](HWI_RAW_AGGREGATE_RECONSTRUCTION_SUCCESS_20261208.json). The pinned October 27, 2026 iNaturalist archive contained 288,721,938 observation rows; the reconstruction matched the original trait membership and annual and historical candidate-boundary aggregates. The executed AVONET CSV has 11,009 rows, 9,872 matched species (median HWI 21, 4,920 low, 4,952 high). The fixed 537-boundary input ZIP (Actions artifact 15469412617) has SHA-256 808f304ca21276b6c0f76d8ee4ed802d68a7b2088f7e099c8ff72e0f5f5b5f6f. The six continental counts are North America 264, Europe 110, South America 55, Asia 41, Africa 36 and Oceania 31. Counts describe boundaries, not independent animal observations or six independent replications. In the primary sample 149 boundaries had active-only crossings, 31 inactive-only, 324 both, and 33 neither. Both endpoints nevertheless had active rail somewhere within their cells.

For shared species a and the unique species b and c, J = a/(a+b+c), T = a/[a+2 min(b,c)], where T is the complement of Jaccard turnover dissimilarity. J = T + (J−T) is an algebraic partition. The group contrast and its parts are evaluated within observer pairings before averaging; their linear model estimates sum exactly on an unchanged model frame. The original uncertainty uses spatial-block scores with cross-year covariance. Recent follow-ups use t intervals and jackknife covariance after deleting the same region in every year. In particular the identical +0.02936 point estimate in Fig. 2 has the recent block-deletion interval [0.00392, 0.05480], rather than the Fig. 1 score interval [0.01163, 0.04709]. This is an inference-method difference, not a biological change.

**Table S1.** Original model and scoped status/biomass checks. Approximate 95% score intervals, original 537-boundary sample.

| Comparison | Low HWI | High HWI | Relative |
|---|---:|---:|---:|
| Active crossing | +0.0243 [0.0023, 0.0464] | −0.0057 [−0.0171, 0.0057] | +0.0300 [0.0121, 0.0479] |
| Inactive crossing | +0.0028 [−0.0146, 0.0202] | +0.0021 [−0.0091, 0.0134] | +0.0006 [−0.0128, 0.0140] |
| Active minus inactive | +0.0216 [−0.0026, 0.0458] | −0.0078 [−0.0235, 0.0079] | +0.02936 [0.01163, 0.04709] |
| Scoped correction, status contrast | +0.01835 [−0.00534, 0.04203] | −0.01056 [−0.02586, 0.00474] | +0.02890 [0.01079, 0.04702] |
| Scoped correction + biomass | +0.02110 [−0.00177, 0.04397] | −0.00879 [−0.02372, 0.00614] | +0.02989 [0.01195, 0.04783] |

The complete map census checked 2,054,855 segments, 278 of which changed category partition following the scoped correction. Classification changed for one of 537 boundaries, and status-specific length covariates changed for affected endpoint cells. The original map coding is retained for comparability in later tests; those analyses do not all rerun the scoped correction. See [exact replay](HWI_537_SCOPED_STATUS_SUCCESS_20261213.json), [primary estimates](global_200km_edge_results.json), [group coefficients](hwi_group_components.json), [partition](hwi_similarity_partition.json) and [omission estimates](hwi_continent_transfer.json).

Historical, road and BBS analysis details: [extended supplement](railway_landscape_supplement_en.md), [road replay](HWI_ROAD_REPLAY_SUCCESS_20261213.json), [BBS](bbs_rail_validation.json). The 2018–2022 block-fixed-effect contrast adjusted for highway crossings was +0.0321 [0.0050, 0.0591]; direct active-minus-highway contrast was +0.0201 [−0.0052, 0.0455] (693 raw boundaries) and −0.0071 [−0.0359, 0.0218] (396 habitat/migration-standardized boundaries). No rail superiority to roads was established. The BBS relative estimate was +0.0326 [−0.0568, 0.1221]; photographs on those same 182 boundaries gave +0.0275 [−0.0483, 0.1033]. Both BBS group-specific contrasts were negative. The active variation support in the original panel was 29 blocks; omission of North America left 19, one below the original gate.

## S2. Taxonomic structure and species traits

**Table S2.** The ranking and conditioning designs are not interchangeable. Values are status contrasts unless explicitly specified as a paired change.

| Design | Boundaries | Estimate [95% approximate interval] |
|---|---:|---:|
| Relative-minus-absolute family ranking (paired change) | 512 | −0.0412 [−0.0641, −0.0183] |
| Relative-minus-absolute family × habitat × migration ranking (paired change) | 496 | −0.0219 [−0.0439, 0.0001] |
| Within-family absolute threshold, harmonic weighting | 537 | +0.04884 [0.00960, 0.08809] |
| Within-genus absolute threshold, harmonic weighting | 531 | +0.06376 [−0.02973, 0.15725] |
| Within-family minus original (paired change) | 537 | +0.01948 [−0.01089, 0.04986] |

Conditioning retains absolute HWI groups and uses the difference in within-union sharing proportions among taxa with both groups, weighted by L H/(L+H). 68 families and 138 genera were informative in at least one comparison. Deletion of a taxon recomputes numerator and denominator, retaining frozen covariates; positive signs in all deletions do not guarantee positive intervals in all deletions. The equal-taxon-weighted estimates were +0.05873 (families) and +0.06095 (genera). The 999 family and genus shuffles preserve group counts within the taxon, with empirical null means +0.00502 and +0.01456; upper-tail probabilities 0.001 and 0.006. Species in monomorphic taxa remain unchanged. These tests fix incidence and shuffle the same species labels in every boundary and year; they break unmeasured trait associations and are not random-effect phylogenetic regression.

BirdTree: Jetz et al. (2012), 9,993-tip tree archive, Stage2 0001–1000, draws 1, 101, ..., 901 from each of the Hackett and Ericson versions. Exact normalized name matching retained 3,838 species (79.6%); synonyms and absent species were not imputed. The observed point estimate shifted from +0.02936 to +0.03343 [0.00430, 0.06257] upon restriction. HWI label values were exchanged within sister pairs or clades cut at 5% or 10% from tips relative to median root-to-tip length; mixed groups only are exchangeable. Moran’s I was evaluated with symmetric clade-membership weights at 2.5%, 5%, and 10% depths for the first eight randomizations per tree/condition. Sister exchanges preserve all three checked depths, whereas 5% and 10% swaps preserve I at their own and coarser checked scale, not all phylogenetic scales.

**Table S3.** Tree-constrained nulls, 20 trees × 999 draws per exchange condition.

| Exchange set | Median null mean | Range of tree p | Trees with p < 0.05 | Equal-tree empirical upper-tail probability |
|---|---:|---:|---:|---:|
| Sister pairs | 0.02370 | 0.003–0.095 | 15/20 | 0.0349 |
| 5% clades | 0.02396 | 0.014–0.200 | 12/20 | 0.0543 |
| 10% clades | 0.02236 | 0.015–0.128 | 10/20 | 0.0582 |

Mixture values are empirical probabilities, not a meta-analysis of independent trees. Exchange ranges and taxonomic matches constrain the null; a positive null mean is expected when part of the structure remains fixed.

Direct sister-pair comparisons weight pairs by the fraction of trees in which they occur. They condition on both species being in the observer-pair union, use within-pair/block/year centring and paired sharing indicators, and adjust for axis, climate, tree cover, roads and observer support. Reference frequency excludes focal cells; at least four reference cells, plus frequency and frequency squared. The stricter filter also requires the same AVONET habitat, range area ratio ≤2 and reference frequency difference ≤0.10.

**Table S4.** Direct sister-pair status contrasts.

| HWI ordering | Pairs | Boundaries | Estimate [95% interval] |
|---|---:|---:|---:|
| Straddling 21, no frequency adjustment | 140 | 442 | +0.0315 [−0.069, 0.132] |
| Straddling 21, frequency adjusted | 102 | 421 | +0.0122 [−0.077, 0.102] |
| Straddling 21, strict | 10 | 111 | +0.0656 [−0.365, 0.496] |
| Any HWI difference, unadjusted | 1,035 | 484 | +0.0387 [0.006, 0.071] |
| Any HWI difference, frequency adjusted | 792 | 459 | +0.0084 [−0.022, 0.039] |
| Any HWI difference, strict | 68 | 410 | +0.0223 [−0.057, 0.102] |

Same 792-pair comparison before adjustment +0.03975; paired change −0.03139 [−0.06964, 0.00685]. Strict threshold-straddling sample had 13 informative blocks and 10 blocks with variation in each status, below the 20-block diagnostic. See [lineage results](hwi_lineage_20261220_ja.md), [tree results](hwi_phylo_20261220_ja.md), [sister results](hwi_sisters_20261220_ja.md), [older paired ranking](v418_paired_HWI_contrast.json).

### S2.1. Continuous HWI, ecological behavior and habitat

Spline basis fitted to within-union binary sharing: knots 10,18,26,45, linear beyond the extreme knots. Three-year average and whole-block deletion covariance. Unadjusted overall curve F-test p=0.049; nonlinearity p=0.034; step at 21 p=0.188. After ecology adjustment the corresponding probabilities were 0.160, 0.091 and 0.213. With nine alternative cuts retained on 523 common boundaries, the estimates for 17–25 were +0.0085, +0.0241, +0.0247, +0.0260, +0.0305, +0.0189, +0.0152, +0.0107 and +0.0071. The highest (21) had Holm-adjusted p=0.202 (unadjusted ecology) or 0.231 (ecology-adjusted), and the difference from the 20/22 mean was uncertain.

Territorial categories from the published Global-HWI dataset were matched by scientific and IUCN names, excluding discordance and ambiguity; 4,558 of 4,820 species retained. Median union trait coverage 97.6%. AVONET lifestyle and trophic niche are nominal categories; human modification is an AVONET habitat category. Historical urban association is a shrunken built-cover contrast derived from other boundaries in the block without either focal cell, residualized against historical richness; it is not an experiment measuring tolerance. The adjusted species-level low-HWI coefficient is estimated within observer-pair unions, then averaged and modelled using the original edge controls.

| Ecological adjustment | Status contrast [95% interval] |
|---|---:|
| Trait-matched, unadjusted | +0.02948 [0.00273, 0.05623] |
| Territoriality | +0.02914 [0.00203, 0.05624] |
| Lifestyle and trophic niche | +0.03154 [0.00130, 0.06178] |
| Human-modification proxies | +0.03073 [0.00479, 0.05666] |
| All proxies | +0.03370 [0.00305, 0.06436] |

The all-proxy paired change interval [−0.01548, 0.02392] spans zero. Direct interactions of the relative contrast comparing strong territorial, terrestrial, invertebrate-eating and anthropogenic-habitat species with other birds were uncertain. No behavioral category can be identified as a specific mechanism. Separate habitat-denominator analyses require at least one species per observer half and group on each side in every year.

| Habitat | Boundaries | Low-minus-high contrast [95% interval] |
|---|---:|---:|
| Shrubland | 435 | +0.0322 [−0.0295, 0.0940] |
| Grassland | 185 | +0.0031 [−0.1640, 0.1702] |
| Woodland | 469 | +0.0036 [−0.0843, 0.0914] |

In 177 matched North American boundaries the forest BBS estimate changed from +0.1178 [0.0229, 0.2126] to −0.0188 [−0.1821, 0.1444] when replacing the two-route expectation with all recorded routes, while matched photographs yielded −0.0218. This is an estimator-dependence check, not evidence of bias in a known direction. Tested shrub/grass scarcity and disconnection, based on the area and four-neighbour spanning patches in nine 1-km background windows, did not consistently moderate the global contrast. The measured near-rail vs offset-landcover continuity comparison likewise had uncertain state differences in bird sharing. See [habitat analyses](hwi_three_habitats_20261217_ja.md), [behavior](hwi_behavior_20261218_ja.md), [nonlinear estimates](hwi_nonlinear_20261220_ja.md), [background habitat](hwi_habitat_limits_20261218_ja.md), [along-rail vegetation](hwi_parallel_20261218_ja.md).

## S3. Reference-pool frequency and temporal ordering

The reference cells are sampled cells of the same geographical block, excluding both focal endpoints. Historical and three contemporary periods must each have observer-half records. The fixed historical species pool has median 400 species (range 213–629) and the number of reference cells median 11 (range 4–23). F is the fraction of these reference cells recording a species, not abundance or occupancy probability. Species frequencies are calculated outside focal endpoints and the fixed pool retains absentees. The HWI × F comparison uses X=(HWI−21)/10 and Z=2F−1; its two-stage contrast represents the change in the HWI slope from F=0.25 to 0.75, not the 21-based Jaccard contrast.

**Table S5.** Status contrast in the low-minus-high reference measurements and focal sharing (475 boundaries).

| Outcome | Estimate [95% jackknife interval] |
|---|---:|
| Historical reference frequency | −0.00363 [−0.01712, 0.00986] |
| Same-year reference frequency | −0.00569 [−0.01931, 0.00793] |
| Habitat-adjusted same-year frequency | −0.00191 [−0.01875, 0.01494] |
| 2023–25 reference-frequency change | +0.00240 [−0.00767, 0.01247] |
| Two-cell mean record frequency | +0.00217 [−0.01337, 0.01771] |
| Both-endpoint record frequency | +0.01034 [−0.00579, 0.02648] |
| Union record frequency | −0.00601 [−0.02635, 0.01433] |
| Fixed historical pool Jaccard | +0.02809 [0.00507, 0.05110] |
| Past-frequency adjusted | +0.02923 [0.00447, 0.05399] |
| Same-year-frequency adjusted | +0.02892 [0.00494, 0.05291] |
| Continuous three-way HWI × F × status contrast | +0.00314 [−0.01376, 0.02004] |

Paired changes in Jaccard contrast +0.00114 and +0.00084; both intervals include zero. In a temporal linear model conditioned on historical and 2023 frequency and 2023 sharing, the active-minus-inactive coefficient for 2023–24 change was −0.00047 [−0.00924, 0.00830]. The 2025 total association was +0.00277 [−0.03129, 0.03684], adjusted +0.00263 [−0.03246, 0.03773], and attenuation +0.00014 [−0.00361, 0.00388]. Status histories are not identified, so neither a confounder nor a mediator can be causally excluded. See [frequency interaction](hwi_frequency_test_20261217_ja.md) and [temporal analysis](hwi_frequency_temporal_20261220_ja.md).

## S4. Conditional spatial incidence and railway geometry

A cell × species matrix of observer records was coded 0 (none), 1 and 2 (one of the opposite observer halves) or 3 (both). Within block-year and HWI group, random trades between two cells shuffle species with reverse pairs of two distinct states, preserving each species' four-state regional counts and each cell's four-state species counts. The two independent chain initializations and fixed-margin checks are recorded by [collection script](../../scripts/hwi_directional_frequency_collect.py) and run 50600702098. There were 199 null realizations per block-year; each produces Jaccard values for all relevant boundaries. The frequency-null statistic is the observed coefficient minus the null mean, with approximate block-jackknife intervals over that excess. The null's empirical upper probability is conditional on observed margins, not a population-level interval. 

The axis-alignment metric uses the geodesic bearing of a 1-km or 5-km chord through the boundary crossing. Mean cos² alignment is evaluated separately for active and inactive segments. Status and log window count are separate terms. Windows require sufficient length on both sides of a crossing; ambiguity from scoped inactive/abandoned flags and construction is excluded. The model uses block-year centring and equal weights across block-years; group-specific and relative outcomes are kept separate. For present statuses with no measured chord, the boundary is excluded; the alignment term for absent status is zero after centring the alignment at 0.5. Matched orientation permutations jointly shuffle the status-specific alignment values across boundaries of the same block, status combination and grid axis, keeping observed/null-corrected bird sharing attached to its boundary. There are 999 draws. An exploratory axis-mixing permutation is shown separately, since its exchangeability is weaker.

**Table S6.** 396-boundary directional contrast before further environment adjustment.

| Response | Active direction excess | Inactive direction excess | Difference | Frequency-null p | Axis-matched orientation p (difference) |
|---|---:|---:|---:|---:|---:|
| Low HWI | +0.02697 | −0.00727 | +0.03424 | 0.010 | 0.478 |
| High HWI | −0.00636 | +0.00017 | −0.00653 | 0.840 | — |
| Low minus high HWI | +0.03334 | −0.00744 | +0.04077 | 0.005 | 0.283 |

For the relative difference, the block-deletion interval is [−0.00991, 0.09145], and the less constrained axis-mixing orientation p=0.038. All six omission point estimates positive, year estimates +0.05187, +0.00851, +0.06284. Five-kilometre chord result +0.01684 (322 boundaries, frequency-null p=0.140), subject to different sample support. All are exploratory. [Protocol](hwi_fixed_frequency_directional_protocol_20261220_ja.md) and [full result](hwi_fixed_frequency_directional_results_20261220_ja.md).

## S5. Environmental orientation and same-sample adjustment

Actual crossing coordinates and 1,344 edge/state/window aggregates reproduce the source geometry. A second independent background sample divides the shared grid boundary into positions 0.1–0.9 along its length. For each local window and background lag, matched geodesic probes have equal distance in two cardinal directions. Terrain is Terrarium z10 absolute endpoint elevation difference per km. The categorical land-cover data use ESA WorldCover 2021 v200 at the overview factor closest to 16; the direction-dependent mismatch indicator is 1 if the two classes differ. Woody classes are 10 and 95 and low natural classes 20, 30, 90 and 100. Their endpoint membership indicators require both ends in the respective class set. The sensitivity measures accumulated elevation changes and adjacent classification transitions along five equally spaced points, with all five members of the class set required for sampled continuity. Water, unknown classes or invalid elevation at any probe disqualify its set; at least five of nine background positions or at least half of rail crossing windows per status are required. We include mean and difference (normal minus tangent) of the measured direction-specific values, separate by status and background, plus measurement fractions. Elevation roughness uses log(1+x) before averaging/differencing the directional variables in the model. Both statuses' predictors are included simultaneously. These are samples of environmental anisotropy, not effective-resistance paths.

Source validation: 15,278 probe sets at two scales yield 61,112 endpoint points (60,987 valid WorldCover; 61,110 valid DEM); five-point axes sharing a centre yield 137,502 points (137,223 valid cover; 137,500 valid DEM). No imputation of missing terrain or land-cover classes. The 1-km/5-km background primary subset has 372 boundaries for endpoints and 365 for sampled transects. Models are compared within each complete sample. Each model includes the frozen controls, crossing counts, direction terms and the specified environmental subset; full adjustment has rank 78 for control columns in each primary sample. 

**Table S7.** Endpoint relative direction contrast before/after adjustment, 372 boundaries, 44 blocks.

| Model | Frequency-null excess | Frequency p | 95% interval | Matched orientation p |
|---|---:|---:|---:|---:|
| Baseline | +0.04387 | 0.010 | [−0.00621, 0.09395] | 0.267 |
| Terrain | +0.04007 | 0.015 | [−0.01086, 0.09100] | — |
| Vegetation | +0.04144 | 0.025 | [−0.00729, 0.09018] | — |
| Background only | +0.03997 | 0.020 | [−0.01166, 0.09161] | — |
| Full environment | +0.04097 | 0.020 | [−0.00944, 0.09139] | 0.151 |

**Table S8.** Five-point transect adjustment and sensitivity, relative direction contrast.

| Setting | Boundaries | Baseline | Fully adjusted | Frequency p | Orientation p |
|---|---:|---:|---:|---:|---:|
| 1-km rail, 5-km background, endpoint | 372 | +0.04387 | +0.04097 | 0.020 | 0.151 |
| 1-km rail, 20-km background, endpoint | 369 | +0.04599 | +0.03945 | 0.025 | 0.296 |
| 5-km rail, 5-km background, endpoint | 304 | +0.01457 | +0.02644 | 0.065 | 0.292 |
| 1-km rail, 5-km background, five-point | 365 | +0.03397 | +0.05545 | 0.010 | 0.057 |
| 1-km rail, 20-km background, five-point | 360 | +0.04286 | +0.05572 | 0.010 | 0.166 |
| 5-km rail, 5-km background, five-point | 286 | +0.01072 | +0.02333 | 0.125 | 0.406 |

In the primary five-point sample the absolute low-HWI state difference +0.04719 [−0.01417, 0.10855], p=0.010 (frequency), p=0.206 (orientation); active slope +0.02907 [−0.01316, 0.07130], p=0.020 (frequency), p=0.519 (orientation). The corresponding relative difference has CI [−0.00370, 0.11461]. No robust absolute track-direction specificity is established. The observed direction effect is local in geometry and regional in community response. See [protocol](hwi_environment_direction_protocol_20261220_ja.md) and [results and limitations](hwi_environment_direction_results_20261220_ja.md).

## S6. Reproducibility index and evidence boundaries

All links refer to completed archived analyses or the existing detailed report, not to new independent trials. Inputs and operation dates are not inferred from the present rail map. Original ancillary studies remain accessible but are not co-primary claims. The revised figures select the primary group contrast, same-sample adjustments and two directional randomization tests; other estimates remain in this document and the linked archive. Floristic similarity was associated with low-HWI sharing (+0.0662 per interquartile increase [0.0282, 0.1043]; 206 boundaries); its difference from the high-HWI association was uncertain. Network reach and physical vegetation configuration did not meet the earlier incremental prediction criteria. Exploratory early-season French point counts were positive but pooling both visits was uncertain; repeated Taiwanese route comparisons were negative during operation and temporary suspension. These are not corroborating direct movement data.

| Evidence | Numerical source or implementation |
|---|---|
| Primary and partition | [Baseline replay](hwi_537_partition_replay_verified.json), [biomass replay](hwi_537_partition_agb_replay_verified.json), [raw archive receipt](HWI_RAW_AGGREGATE_RECONSTRUCTION_SUCCESS_20261208.json) |
| Lineage | [Actions 50557034812](https://github.com/zuizui0223/tetsu/actions/runs/50557034812), [JSON](hwi_lineage_20261220.json) |
| Nonlinear HWI | [Actions 50553781750](https://github.com/zuizui0223/tetsu/actions/runs/50553781750), [JSON](hwi_nonlinear_20261220.json) |
| Phylogeny | [Actions 50560531376](https://github.com/zuizui0223/tetsu/actions/runs/50560531376), [JSON](hwi_phylo_20261220.json) |
| Direct sister pairs | [Collect 50591797057](https://github.com/zuizui0223/tetsu/actions/runs/50591797057), [Fit 50594852157](https://github.com/zuizui0223/tetsu/actions/runs/50594852157), [JSON](hwi_sisters_20261220.json) |
| Frequency interaction and temporal | [Actions 50025492420](https://github.com/zuizui0223/tetsu/actions/runs/50025492420), [Collect 50596281606](https://github.com/zuizui0223/tetsu/actions/runs/50596281606), [Fit 50600002335](https://github.com/zuizui0223/tetsu/actions/runs/50600002335), [JSON](hwi_frequency_temporal_20261220.json) |
| Habitat and behavior | [Actions 50004561632](https://github.com/zuizui0223/tetsu/actions/runs/50004561632), [50252113881](https://github.com/zuizui0223/tetsu/actions/runs/50252113881), [behavior JSON](hwi_behavior_20261218.json) |
| Fixed-frequency direction | [Actions 50600702098](https://github.com/zuizui0223/tetsu/actions/runs/50600702098), [Orientation check 50614335131](https://github.com/zuizui0223/tetsu/actions/runs/50614335131) |
| Terrain and vegetation | [Source 50615059472](https://github.com/zuizui0223/tetsu/actions/runs/50615059472), [Fit 50615173909](https://github.com/zuizui0223/tetsu/actions/runs/50615173909), [Five points 50615356533](https://github.com/zuizui0223/tetsu/actions/runs/50615356533) |
| Vegetation configuration, flora and local point counts | [Reach vs vegetation](hwi_reach_vegetation_529_ja.md), [Plant–bird](plant_bird_bridge_results.json), [prior extended survey details](railway_landscape_supplement_en.md) |

**Interpretive boundary:** Broad trait-associated sharing is the central observation. The absolute split, within-taxon conditioning, relative ranking, continuous gradient, sister contrasts, commonness adjustment, incidence-null excess and real orientation permutation answer different questions. We do not combine their p values, infer causal mediation from attenuation, or identify individual movements from community sharing. The analyses are overlapping exploratory evaluations; negative and unsupported tests appear in the linked record. The earlier source rights audit and author-review gate remain in force; no author approval, public data release or journal submission is implied.
