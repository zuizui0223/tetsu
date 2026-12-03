# HWI habitat mechanism follow-up — 2026-12-04

Prospective follow-up specification, not a result or preregistration of previously observed effects. Based on manuscript commit 4cebed465eb05819ded2a91d9ecc5af407225949 and the subsequently reported directional comparisons (not independently verified here).

## Primary question
Does the active-minus-inactive railway coefficient contrast between low and high HWI birds persist when habitat and migration composition and floristic similarity are accounted for on identical boundaries?

## Analysis
1. Reproduce the 537-boundary, 2023–2025 original estimate (+0.0294, approximate 95% interval +0.0116 to +0.0471) and biomass-adjusted estimate (+0.0304). Use original observation splits, HWI cutoff 21, covariates, weights and spatial blocks.
2. Audit habitat/migration trait coverage; define eligibility before fitting. Report counts by continent, year, HWI group and rail-status overlap. Refit original model on eligible rows before standardization. Apply the historical standardization algorithm unchanged if available; report within-sample coefficient changes, not comparisons across different samples.
3. On the intersection with floristic data (previously 206 boundaries before additional eligibility restrictions), fit nested models on exactly the same rows: original; biomass; habitat/migration standardized; floristic Jaccard and stature difference added, allowing predictor effects to vary by HWI. Report active and inactive coefficients separately for both HWI groups, their difference-in-differences, and paired spatial-block uncertainty for changes. Preserve both-status boundaries; audit active-only/inactive-only support. Repeat using independent BBS where eligible. Do not interpret attenuation as causal mediation.
4. Test whether floristic predictors improve held-out-region predictions over baseline and rail predictors, using identical folds and no outcome-dependent feature selection. Report each region and equal-region aggregate. Use continuous HWI or alternative thresholds only as sensitivity analyses where feasible.
5. For dated closures, distinguish retained open corridors from woody regrowth using independently measured vegetation and dated management/status. If repeated bird surveys and comparable continuing lines exist, estimate event-time interactions with HWI, inspect pretrends and cluster at line level. Otherwise report descriptive recovery only; do not substitute cross-sectional status for time since closure.
6. Directional evidence: report full French contrast +0.080 (-0.107, +0.267); early-season subset +0.169 (+0.008, +0.329), n=19, explicitly exploratory. Include opposite Taiwan and null southeastern Australia comparisons. Do not claim cessation effect from two open former-line pairs and zero closed-canopy pairs.

## Interpretation gates
- Attenuation on identical samples supports compatibility with habitat sorting, not causal proof.
- Persistent contrast leaves other mechanisms unresolved; it does not establish movement.
- No adequately replicated dated closure panel means succession mechanism remains untested in birds.
- GPS reaches in the older manuscript do not intersect the regional boundaries; do not present local movement as direct validation of regional dispersal.

## Abstract revision proposal
Lead with the regional HWI contrast; retain full directional estimate and heterogeneity; label early-season subset exploratory. Include shorter-stature plant assemblages associated with active relative to inactive railway length (landscape-scale, not measured verge height). Include Polish woody recovery only after verifying its source and denominator. Conclude that regional trait-dependent sharing is established in the original sample, whereas movement and vegetation-mediated explanations remain unresolved.

## Status
No new empirical estimates generated. Latest manuscript branch and input data must be located before implementation. Do not overwrite submission files from this historical base.
