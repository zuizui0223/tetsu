# Height and seed mass across spatial scales — 2026-12-01

## Macro follow-up on the existing 225-cell five-trait cohort
Same 28 spatial blocks, observer-halves averaged, 25% eligible-perennial complete-case coverage, two-neighbor-step regional pool, original standardized log trait values. All previously reported point estimates and block-t intervals reproduced (max absolute discrepancy 6.94e-18). Original baseline model replay also passed. New inference is exploratory; Holm adjustment only covers the stated 5 traits x 2 periods, not the entire project-wide hypothesis search.

| Active rail minus road | Unadjusted p | Holm-adjusted p |
|---|---:|---:|
| Height 2023–24 | .00842 | .08418 |
| Seed mass 2023–24 | .02148 | .19328 |
| Height 2025 | .02228 | .19328 |
| Seed mass 2025 | .03168 | .22174 |

No individual trait survives this Holm family in the observer-half panel. Full-observer panel on identical geography: 2025 height Holm p=.04616 and seed mass p=.01668. Rademacher score multiplier sensitivity (39,999 joint draws) leaves earlier height only in the observer-half simultaneous interval family. This approximate procedure is not a full spatial bootstrap or independent replication.

Arithmetic mean of height and seed mass, evaluated as a post hoc descriptive size index: -0.02876 [-0.04610,-0.01143] (2023–24), -0.02094 [-0.03343,-0.00844] (2025). Difference from leaf arithmetic mean is inconclusive both periods; do not claim statistically demonstrated greater size sensitivity. Same 200 cells with both radii estimable: radius 1 size means -0.01386 and -0.01656 (both intervals cross zero); radius 2 -0.01963 and -0.02129 (only 2025 interval excludes zero). The index is neither a fitted latent variable nor evidence of a universal strategy.

## Local paired plot validation
[Successful CI 46542165006](https://github.com/zuizui0223/tetsu/actions/runs/46542165006), artifact 15437162092, ZIP SHA256 c732232544ec7505572038597d398a0eda69512c08e7e0170a48d6bf4ddfe63e verified. Original Slovenian supplement and MIREN 167804 rows, same verified author-standardized height and seed mass. Same species complete cases in each plot, perennial nonwoody only. Fixed primary gate >=5 known taxa and >=50% of eligible known-life taxa, equal source route or region weights.

| Plot contrast | Support | Height [approx 95% t CI] | Seed mass [approx 95% t CI] |
|---|---|---|---|
| Slovenia ballast shoulder minus toe | 48 sites, 14 routes | -0.00579 [-0.04838,0.03681] | +0.11862 [0.04197,0.19526] |
| MIREN roadside minus interior | 301 sites, 8 regions | +0.02727 [-0.00121,0.05575] | -0.01894 [-0.08697,0.04909] |
| Slovenia relaxed gate 3/25% | 72 sites, 14 routes | -0.01436 [-0.07947,0.05074] | +0.10092 [0.02679,0.17504] |
| MIREN relaxed gate 3/25% | 455 sites, 13 regions | +0.02939 [0.01110,0.04768] | -0.04094 [-0.11884,0.03696] |

Primary 4-test local Holm-adjusted p for Slovenia seed mass .02115; 10/14 routes positive; relaxed gate 12/14 positive. Removing one route at a time preserves the positive mean (strict +0.09584 to +0.13136). Seed mass minus height contrast +0.12440 [0.02191,0.22689], in author-standardized units, exploratory. Same-species three-trait complete cases retain positive seed mass in both gates. MIREN strict three-zone common support 229 sites/7 regions: intermediate minus interior height +0.02908 [0.01461,0.04354] (7/7 positive), roadside minus intermediate -0.00642 [-0.03135,0.01851]. Relaxed common support 362 sites/11 regions gives intermediate minus interior +0.02432 [0.00584,0.04281]. No measured distance in meters inferred; these are protocol zones. None of these samples are new field experiments.

## Claim ceiling and next analysis
The local seed-mass result is opposite the hypothesized small-seed local filter. Do not pool macro slopes with local plot differences or infer a scale-dependent sign reversal of an identical estimand: macro active-versus-road and local shoulder-versus-toe are different contrasts. MIREN confirms a road-associated height tendency in several panels, but seed mass is inconclusive. A single size-strategy explanation is not established. Priority: condition on the paired local species pool, test whether high seed mass predicts occurrence on the ballast shoulder conditional on height and whether this depends on local vegetation cover; distinguish establishment from transport. Keep nulls and multiplicity corrections, no causal inference on germination, dispersal, or train pressure. Macro scripts and all numerical diagnostics are included in the user-side tetsu_height_seed_crossscale_20261201.zip; not uploaded to repo. Main unchanged.
