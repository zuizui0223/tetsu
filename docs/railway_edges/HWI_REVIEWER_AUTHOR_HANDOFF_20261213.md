# HWI manuscript — reviewer defense and author handoff | 2026-12-13 JST

For the Landscape Ecology research article, *Wing shape and regional species sharing across active and inactive railway crossings*. Current scientific manuscript content: c115961c94837a39996d54978ed81337c24e6830. Build repair at 786c8239a238f66daf4072ff869c6bfa5553a771 changes the document validator, not scientific source text. This is a preparation memo, not a response to actual reviewers or author approval.

## 1. Claim hierarchy to preserve

**Central finding:** On the original 537 boundaries over 2023–2025, the mapped active-minus-inactive status contrast differs between the absolute low- and high-HWI groups (+0.02936, approximate 95% interval +0.01162 to +0.04709). The full scoped-map coding sensitivity retains +0.02890 (+0.01079 to +0.04702); the biomass-adjusted corrected contrast is +0.02989 (+0.01195 to +0.04783). Neither corrected guild-specific status contrast excludes zero, including with biomass. The balanced composition component remains positive; neither component identifies colonization or actual movement.

**Supporting context:** Directional results vary within France and across sampled railways. Repeated habitat correspondence is plausible, but not established as the mechanism. Floristic association, habitat-configuration predictions, geometry, tracking, trophic comparisons and post-closure vegetation are distinct estimands, not independent confirmations or pooled causal evidence.

**Do not claim:** universal effects, a direct movement corridor, a benefit to low-HWI birds alone, causal effects of stopping trains, superiority to highways, a phylogenetically independent effect of wing shape, or a complete mechanistic explanation.

## 2. Anticipated reviewer questions (draft responses, not actual review correspondence)

| Challenge | Defensible answer / evidence | Residual limit |
|---|---|---|
| Is this a mapping artifact? | All 2,054,855 source segments checked for scoped status; 278 changed category partition; one of 537 binary crossing classifications changed. Paired coefficient change −0.000454 [−0.002676,+0.001767]. [Scoped result](HWI_537_SCOPED_STATUS_SUCCESS_20261213.json). | This repairs one flag-scoping convention, not operational history. |
| Is this a uniquely railway-related corridor? | The direct active-minus-highway contrasts are +0.02015 [−0.00523,+0.04553] on 693 historical raw boundaries and −0.00706 [−0.03591,+0.02179] on 396 habitat/migration-standardized boundaries. All 96 original road specifications and 1,577 output leaves now reproduced. [Road receipt](HWI_ROAD_REPLAY_SUCCESS_20261213.json). | No rail superiority or equivalence; road models use original map coding; both cells have active rail. |
| Could phylogenetic structure account for the signal? | Paired family-relative versus absolute HWI change −0.0412 [−0.0641,−0.0183], and family × habitat × migration change −0.0219 [−0.0439,+0.0001]. [Paired sensitivity](v418_paired_HWI_contrast.json). | Changes membership, absolute HWI gaps and effort. Do not infer mediation or direct causal morphology. |
| Did you select only the favorable French season? | Original pooled French estimate +0.080 [−0.107,+0.267]; early strict +0.169 [+.008,+.329]; paired seasonal difference +0.083 [−0.153,+0.319]. On 82 endpoint-band sets, 42 positive, 38 negative, two zero. [French audit](HWI_FRANCE_DIRECTION_REVIEWER_AUDIT_20261213.md). | Early-season evidence exploratory, not independent replication; relative negative values are not necessarily absolute low-HWI across advantages. |
| Why is Taiwan opposite? | Same three stations and survey team produced −0.635 and −0.200 while operating, −0.317 during temporary suspension. Endpoint cover similarity did not explain reversal. [Taiwan results](bird_first_results_ja.md). | One repeated triplet, not a Taiwan-wide result; no causal explanation or cessation effect established. |
| Why not show that woody continuity explains it? | Symmetric path extraction succeeded, 82/82 valid, 36,069 locations and 14 identical ETags. Only nine informative cells versus fixed minimum ten; no model fitted. [Path receipt](HWI_FRANCE_PATH_GAP_SUCCESS_20261213.json). | Insufficient support, not evidence of a zero effect; no post hoc gate relaxation. |
| Is the result geographically reproducible? | Independent BBS +0.0326 [−0.0568,+0.1221]; five supported continent omissions positive. | Excluding North America leaves only 19 varying-active blocks and fails the fixed 20-block gate; six continents are coverage not six independent confirmations. |
| Were the many analyses selected after inspecting outcomes? | HWI and block FE were secondary in the original guild screen; the manuscript explicitly identifies exploratory selection. All relevant contrary and unsupported comparisons are retained. | No multiplicity-adjusted global discovery or independent prospectively specified confirmation. |
| Are the computational results reproducible? | Original dated 288,721,938-row occurrence source aggregate reconstruction, archived 537-boundary baseline/AGB replay, historical 20-model replay, full 96-specification road replay and scoped sensitivity have passed. | This does not reproduce every ancillary raw-input pipeline or establish independent biological replication. |

For a future actual response, answer only the reviewer's question, cite the appropriate manuscript paragraph and supplement, and report the limitation without claiming new tests that were not run.

## 3. Author review gate — all decisions below remain unapproved

- [ ] Confirm actual authors, order, affiliations/addresses, corresponding author, ORCID and contributions. No inferred affiliations or grant allocation.
- [ ] Confirm funding, acknowledgments, conflicts, ethics/consent/permits and secondary data/tracking requirements.
- [ ] Confirm all authors reviewed raw-to-aggregate evidence, scripts, source citations, figures, conclusions and full-project AI assistance disclosure.
- [ ] Confirm overlapping submissions or shared data uses and originality.
- [ ] Check source-specific licenses and authorized reviewer access. Existing 28-input private backup is not a public archive. WorldClim redistribution is restricted; EarthEnv NC and ODbL obligations matter for mixed inputs; other source permissions remain unresolved. No public deposit or DOI has been created. Do not publish private inputs, observer records, GPS or source rasters without authority.
- [ ] Recheck journal requirements and publishing funding at submission; confirm actual APC arrangement and any eligible institutional assistance before commitment.
- [ ] Finalize title and statements; replace the NOT FOR SUBMISSION label and placeholders only after author approval. Re-run actual Word counts (including tables/captions), line numbers, caption order, numeric consistency and full-size visual proofreading. Whitespace count is not the native Word counter.
- [ ] Confirm the exact immutable commit and package digest; approve submission explicitly.

## 4. Package status and audit trail

Previously verified scientific package: eb254551e1e7e54ec312d1844cbe92d17ce03c73, [ZIP](https://github.com/zuizui0223/tetsu/actions/runs/49085570553/artifacts/16663694859), SHA256 de9d1eebd26d44ff30cd60b43710968bd45deed57a58587016eecce507574ddf, 20 main and 23 supplementary pages, 856+1,210 matching numeric tokens. This predates the full road-replay receipt and supplementary table renumbering.

The subsequent package build 49085916735 failed because the new validator counted the prose sentence “Table 3 gives…” as a caption. Commit 786c823 fixes this by requiring a top-level paragraph adjacent to a Word table and checking its Caption style and number. The original scientific text and thresholds are unchanged. [Corrected build](https://github.com/zuizui0223/tetsu/actions/runs/49086023983). Consult its final receipt before calling the revised package successful. This memo does not supersede an actual successful build or verify its ZIP bytes.

No new analyses are proposed on the existing outcomes solely to achieve significance. Remaining tasks are author review, source-specific rights, archive strategy and final submission checks.
