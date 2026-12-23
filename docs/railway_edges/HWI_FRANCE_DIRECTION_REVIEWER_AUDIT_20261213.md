# France-only directional habitat audit and pre-submission reviewer response plan | 2026-12-13 JST

Status: exploratory secondary analysis of archived, previously inspected data. Preserve the December 9 author-review freeze (6fe576dd7d0689984a67f2e838b746937dedbcd8); this note is not a new submission package or author approval. Source head before this work: b8ec0ddc6f626e7979d8be62f34508d5d897a48b. Reproducible code: [audit_france_hwi_endpoint_alignment.mjs](../../scripts/audit_france_hwi_endpoint_alignment.mjs), committed at 540c492740756290b1ccfb3b0f421e068fdd8356. Input: [archived matched observations](hwi_edge_distance_band_observations.json), Git blob a68f03c6a10848e300c83047fe6e550b1fa13877. The same JavaScript function was executed directly on the input retrieved through GitHub; the Node CLI invocation and fresh source-data/CI replay have not been verified.

## France-only result: reversal occurs within one survey system

Use all estimable active-line comparisons from the existing crossing-angle >=60-degree endpoint-band matching rule, both spring periods, 2019–2021; retain the nested all-points-single-band rule separately. No additional outcome-driven location selection or threshold relaxation. The existing four weighted means and all guild-specific Jaccard count identities were reproduced before the new calculation.

D = (J_low,along - J_low,across) - (J_high,along - J_high,across). Positive D means a relatively greater along-line advantage in the low-HWI group; negative D is not necessarily an absolute across-line advantage for low-HWI birds. Define X = TV(across endpoints) - TV(along endpoints), where TV(p,q) = 0.5 sum |p_k-q_k| over the original four cover proportions within 200 m of each station. X>0 means along endpoints have more similar cover composition. This is not a measurement of vegetation continuity along the intervening path.

| Sample | D>0 | D<0 | D=0 | Sets / cells |
|---|---:|---:|---:|---:|
| Early, endpoint | 27 | 15 | 0 | 42 / 13 |
| Late, endpoint | 15 | 23 | 2 | 40 / 12 |
| Both rounds, endpoint | 42 | 38 | 2 | 82 / 14 |
| Both rounds, single band | 18 | 14 | 0 | 32 / 9 |

Among all 82 sets the absolute low-HWI along-minus-across difference was negative in 18, positive in 27, zero in 37. Rows are repeated and geographically clustered, not independent samples or a global prevalence estimate.

Within cell x season, center X and D; average cross-products and X variances within strata, then average strata within cell, and weight cells equally in the slope. Cells with no within-stratum X variation do not identify the slope. Report change per +0.1 X, delete-one-informative-cell jackknife t intervals (approximate, not spatially independent exact tests). Use the same model for the low and high components. All comparisons are retrospective, not confirmatory preregistered tests.

| Sample | Sets / informative cells | D slope [approximate 95% interval] |
|---|---:|---:|
| Both rounds, endpoint | 82 / 10 | -0.05311 [-0.13006, +0.02383] |
| Same anchor, same feature and same team | 52 / 6 | -0.06053 [-0.16155, +0.04049] |
| Cell x season x year centering | 82 / 8 | -0.03606 [-0.14075, +0.06863] |
| Both rounds, single band | 32 / 5 | +0.05151 [-0.28484, +0.38785] |
| Early endpoint | 42 / 8 | -0.04256 [-0.14744, +0.06233] |
| Late endpoint | 40 / 8 | -0.06084 [-0.21467, +0.09299] |
| Early single band | 19 / 4 | +0.03156 [-0.18267, +0.24578] |
| Late single band | 13 / 3 | +0.09635 [-1.19313, +1.38583] |

Primary low component -0.03784 [-0.15071,+0.07502]; high +0.01527 [-0.08354,+0.11408]. All primary leave-one-cell relative slopes negative (-0.07201 to -0.03615); strict-band leave-one-cell range crosses zero. The signs vary by matching rule; intervals all span zero. X ranged -0.23077 to +0.30769; 34/82 X values were numerically zero (tolerance 1e-10). Because the original matching constrains differences in endpoint cover, this is a restricted-support proxy audit. No positive endpoint-cover association established, and not evidence of a negative causal mechanism. The geometry includes four-location comparisons; the 52-set sensitivity retains shared-anchor, same-feature and same-team comparisons. No new occurrences, maps, trait classifications or path-cover pixels were extracted.

## Reviewer stress tests using existing results

* France full two-visit triplet estimate +0.08017 [-0.10687,+0.26720] (25 sets / 13 cells); including private freight +0.105 (uncertain). Early same-band +0.16854 [+0.00836,+0.32872] (19 / 8); late +0.09658 (uncertain). Wider endpoint matching gives early +0.25109 and late -0.11298. Common triplets with both rounds estimable: early-minus-late +0.08337 [-0.15265,+0.31939] (21 / 13). Never present different seasonal samples as a replicated season interaction. [Full triplet analysis](hwi_directional_sites_ja.md), [season transfer](hwi_matched_transfer_ja.md), [band support](hwi_edge_distance_bands_ja.md).
* Single-species omission audit of [species contribution CSV](france_hwi_species_contributions.csv), restricted to omissions retaining every original estimable set and cell (removal can make a union empty): early endpoint 77/81 omissions, D range +0.23750 to +0.31808; early single band 69/72, +0.14232 to +0.20101; late endpoint 78/85, -0.13082 to -0.09214; late single band 64/69, +0.04896 to +0.14182. Existing point signs survive same-support single-species deletion; not evidence of phylogenetic independence, and changed-support omissions should not be compared as if on the same sample. Early endpoint leading low-group numerator contributions are European robin (+0.07468), great tit (+0.06560), common chiffchaff (+0.04722); contributions are to the original Jaccard numerator, not causal effects or deletion magnitudes. These woodland-associated species motivate a habitat-specific mechanism but do not establish it.
* Existing [actual along-track woody-gap analysis](france_trackside_tree_gap_results.json) for these three selected species: early endpoint advantage slope per 100 m gap -0.00074 [-0.02751,+0.02603], late endpoint -0.00659 [-0.09460,+0.08143]; early strict +0.01862 [-0.59668,+0.63391]; late strict unstable, no interval. This measures only the along-track woody gap and the three-species response, not the new relative HWI outcome or a paired along/across gap difference. No verified path mechanism.
* Taiwan is not fitted in the France-only model. It is an external case, same three stations in 2020/21 and temporary suspension in 2022; D=-0.63492,-0.20000,-0.31746. The endpoint X proxy is exactly zero in each year (TV along/across respectively 0.69231,0.53846,0.84615). It does not explain the Taiwanese reversal either. Do not discard this known opposite result or infer a Taiwan-wide effect. [Taiwan input](bird_first_tw_directions.json).

## Main reviewer challenges and action gates

| Challenge | Evidence and defensible response | Status |
|---|---|---|
| Cherry-picked early France | Full two-visit estimate is imprecise; early spring exploratory, matched seasonal difference uncertain; retain opposite Taiwan case and France negative sets. | Draft wording below; manuscript unchanged |
| Are low HWI birds actually using rail corridors? | Observed assemblage similarity, not individual movement. Along/across can reflect habitat sorting, crossing resistance or movement. Existing tracking/territory/prey evidence does not distinguish mechanisms. | Claim limited |
| HWI or family identity? | Paired family re-ranking change -0.0412 [-0.0641,-0.0183]; family x habitat x migration change -0.0219 [-0.0439,+0.0001]. Same-support single-species deletion does not solve phylogenetic confounding. | Must retain in Abstract/Discussion |
| Does road adjustment prove railway specificity? | Same-frame 2025 +0.02899 to +0.02845 or +0.02774; direct rail-highway +0.01542 [-0.01255,+0.04338]. Historical habitat-standardized direct comparison -0.00706. Road-only landscapes not studied. | No specificity/equivalence claim |
| Independent replication? | BBS relative +0.0326 [-0.0568,+0.1221], only three regions with both exclusive crossing classes; five estimable continent-omissions not independent, omission of North America fails original support rule. | Broad coverage, not universal replication |
| Correct map labels and operating histories? | Local private freight correction verified, global 537-boundary frozen frame replay is not a corrected-map rerun. Need exact corrected source, exposure crosswalk, fixed sample and full eligible sample, same estimator, both uncertainty intervals. Existing 2026 label does not validate past traffic. | Open scientific gate; do not invent corrected effect |
| Multiple tests / sample selection? | Primary absolute-HWI finding selected after inspection; post hoc analyses and correlated endpoints not independent corroboration; no multiplicity correction. | Explicitly exploratory |
| Data reproducibility and rights? | Frozen-frame 2025 road 12/96 replay; remaining 84 historical/conditional road fits blocked by WorldClim source access. Raw input redistribution subject to source licenses; public DOI and author approval absent. | Open; report exactly |
| What is genuinely new? | Trait-structured regional sharing across mapped rail statuses, not rail transport or causally identified functional connectivity. Evidence constrains multiple explanations. | Retain descriptive main claim |

Sources: [original reviewer audit](HWI_REVIEWER_CHALLENGE_AUDIT_20261207.md), [rail specificity audit](HWI_RAIL_SPECIFICITY_AUDIT_20261213.md), [reproducibility status](HWI_CURRENT_REPRODUCIBILITY_STATUS_20261208.md), [author checklist](HWI_AUTHOR_SIGNOFF_CHECKLIST_20261209_ja.md).

## Suggested manuscript revision (not yet applied)

Abstract Results replacement for the directional sentence:
> Directional sharing in France was uncertain across both spring visits (+0.080, -0.107 to +0.267), although an exploratory early-spring subset showed a positive contrast (+0.169, +0.008 to +0.329). Repeated surveys of one Taiwanese railway showed opposite contrasts.

Suggested Results addition:
> Within the French endpoint-matched samples, relative directional contrasts varied in sign (42 positive, 38 negative and two zero across 82 sets in 14 cells). An exploratory within-cell and season comparison did not establish a positive association between relative directional sharing and the corresponding difference in endpoint land-cover similarity (-0.053 per 0.1 increase, approximate 95% interval -0.130 to +0.024). The stricter distance-band sample was less informative.

Suggested Discussion addition:
> The mixed directional responses within France suggest that the contrast is not consistently aligned with railway orientation, even within one survey system. Habitat-specific continuity may explain some of this heterogeneity, but our endpoint-cover comparison and the previously measured along-track tree gaps do not establish this mechanism. The opposite contrasts at a single Taiwanese railway further delimit the generality of the directional prediction rather than provide an estimate of a regional difference. We distinguish directional sharing from actual movements and avoid treating selected seasonal subsets as independent confirmation.

## Bounded next direct-path test (prospective, not run)

If the manuscript is kept open for one more targeted mechanism analysis, measure along/across habitat continuity symmetrically on the existing French endpoints (same archived set selection). Use the survey-year 10-m land-cover map; document original ETags and missing pixels. Define paths as straight-line sampling strips of identical width, with endpoint and distance treatment fixed before opening new pixels; for the woody-habitat prediction, compare normalized longest non-woody gap along vs across, conditioning on endpoint cover and pair length. Use the same cell/season grouping and geographic leave-out evaluation, treating shared stations and repeated years as clustered. Fix the sign prediction and minimum informative-cell support before new extraction; a proposed minimum is 10 informative cells and variation in both directions. Report both positive and negative results, no widening bands or changing habitat class after seeing outcomes. This measures modeled habitat continuity, not a recorded bird trajectory. Without sufficient support, retain the descriptive conclusion and stop.

No actual direct-path pixels were collected or new global corrected-map model fitted here. No frozen manuscript, cover letter, source figures, author declarations, licenses, public deposits or submission actions modified.
