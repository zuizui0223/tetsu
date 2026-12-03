# Height and landscape context (2026-12-04 JST)

Original archived height model replay max error 3.475e-14. Existing 200-km observations, frozen 369-cell/45-block design. Same all-year and observer-half 50% height-coverage gate, >=20 full and >=10 half known species, gives 345 cells/40 blocks (North America 163, Europe 153, Asia 25, Africa 4). Relaxed 25% coverage gives 365/44. No new independent observations.

Outcome is species-equal observed nonwoody mean of author log-scaled height (not physical height). Each normal active, inactive and road term is log(1+length). The landscape proxy is herbaceous + shrub consensus minus tree consensus, centered and scaled by its cohort IQR. This is not measured local railway openness or closed fractional land cover. Compare no six vegetation/cover covariates, additive covariates, six centered quadratic covariates, and three mode-by-proxy interactions; all coefficients conditional, not causal mediation.

## Results

| Full 369, active minus road | 2023–24 | 2025 |
|---|---:|---:|
| Without six cover covariates | -.0351 | -.0189 |
| Additive | -.0356 | -.0176 |
| Quadratic | -.0350 | -.0176 |

Paired quadratic-minus-additive contrast changes +.000572 [-.004871,.006016] and +.000030 [-.004965,.005026]. Earlier height association robust to this adjustment, 2025 not clearly different from zero.

| Active-road x openness, per IQR | 2023–24 [approx block-t 95% interval] | 2025 |
|---|---:|---:|
| Full 369 quadratic | +.02892 [.00594,.05190] | +.04329 [.02249,.06410] |
| Matched 345 halves quadratic | +.01390 [-.01211,.03990] | +.02572 [.00259,.04885] |
| Matched 345 halves no quadratics | +.00472 [-.01906,.02850] | +.01899 [-.00237,.04034] |
| Relaxed 365 halves quadratic | +.03273 [.00505,.06041] | +.03918 [.01331,.06504] |

Full369 quadratic contrast at low vs high proxy quartile -.04601 vs -.01709 (2023–24), -.03319 vs +.01010 (2025). Road-by-proxy term -.02421 and -.03231, active term +.00471 and +.01098. Active-inactive moderation inconclusive. Matched345 halves active-inactive slopes with quadratic adjustment -.02167 [-.0350,-.0083] and -.0128 [-.0243,-.0013], but broader full-observer evidence weaker in 2025. North America and Europe separate fits have <20 blocks per region and 2025 quadratic moderation point estimates differ in sign; descriptive only.

## Transfer

Fixed four-grid-step exclusion around held-out test blocks. Fit 2023–24 and evaluate within-block centered 2025 height; no independent absolute predictions. All 40 folds in matched345 halves. Road vs no infrastructure MSE reduction +.14% OLS / +2.08% fixed ridge .1. Full vs road -.08% / -2.47%. Linear openness interaction vs additive full -10.53% / -2.02%. Quadratic landscape models substantially worsen prediction in matched345, largely one North American fold but deterioration persists after removing that fold diagnostically. Full369 and relaxed365 also have no stable improvement from moderation. No model selection on test folds, fixed ridge sensitivity.

## Interpretation ceiling
Relative wooded landscape may moderate the active-road trait contrast; not robust to stricter support, functional form, continent or out-of-block prediction. No evidence here of a universal forest-edge filtering mechanism. No project-wide multiple-comparison correction, no causal attribution to mowing or train traffic. This analysis is exploratory and conditional on retrospectively selected observation geography. User-side reproducibility archive tetsu_height_landscape_context_20261204.zip, SHA256 3258db6441096383cc3f391754ea7ce910608a317656a78363849dbdf13426a6, contains full code, source aggregates and all results, not committed as raw data. Main unchanged.
