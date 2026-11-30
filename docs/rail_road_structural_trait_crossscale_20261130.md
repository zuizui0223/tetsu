# Cross-scale structural trait results (2026-11-30)

## Independent plot checks
- [CzechVeg same-study comparison](https://github.com/zuizui0223/tetsu/actions/runs/46273725988) completed successfully. Broad habitat/locality labels, same study/region/decade/area class, perennial height and SSD complete cases, >=5 species and >=50% of eligible species: 25 studies, 142 rail-context and 346 road-context plots. Rail minus road: height -0.01550 [-0.05035, 0.01936]; SSD +0.01366 [-0.02272, 0.05003]. Relaxed gate (28 studies, 163/392 plots) gives +0.00693 and +0.00094, respectively. Strict habitat primary support only two publications. These are not verified right-of-way plots.
- [Slovenia and MIREN same trait source](https://github.com/zuizui0223/tetsu/actions/runs/46273363536): perennial BS vs BT: height -0.00956, SSD -0.04457, both inconclusive; perennial MIREN roadside minus interior height +0.03420 [0.01429,0.05411] with 11/11 positive eligible regions in the relaxed panel. No common non-infrastructure control across these studies.

## Macro reanalysis: separate the two infrastructure terms
Inputs: frozen 200-km regional species pool archive ([CI 46263979032](https://github.com/zuizui0223/tetsu/actions/runs/46263979032), ZIP SHA256 53efe9190ddbed5ebc9868afed7390630592c91a3b7fe458043f6154e9800831), existing annual counts, original height design/model and land cover. No new observations. Original model replay error 3.475e-14. With the same model matrix, the coefficients and cluster scores of focal minus reference equal focal coefficients and scores minus reference coefficients and scores (max error including previous point estimate replay 3.392e-16).

Common 305 cells, 34 blocks, perennial three-trait complete cases, >=25% coverage, radius 2, paired observer halves. Outcomes below are focal minus neighbor-pool means, in original author log-scaled units (not meters or physical SSD).

| Outcome and period | Active rail | Inactive rail | Road | Active minus road |
| --- | ---: | ---: | ---: | ---: |
| Height 2023-24 | +0.0012 | -0.0002 | +0.0227 | -0.0215 |
| Height 2025 | -0.0060 | +0.0051 | +0.0142 | -0.0203 |
| SSD 2023-24 | +0.0186 | +0.0006 | -0.0330 | +0.0515 |
| SSD 2025 | +0.0089 | +0.0080 | -0.0282 | +0.0371 |

All four active-minus-road approximate block-t intervals exclude zero. Road minus inactive SSD: -0.0335 [-0.0605,-0.0066] and -0.0362 [-0.0583,-0.0141]. Active plus road (height) +0.0239 [0.0059,0.0418] and +0.0082 [-0.0124,0.0287]; no consistently greater magnitude across periods. SSD coefficient magnitude ranking uncertain. Radius-1 and 50%-coverage sensitivities weaken the contrast (149 cells, 133 European in high coverage).

## Claim ceiling
Contrasting landscape-scale trait associations of transport modes, not universal local railway trait filtering. Roadside tall perennial vegetation is independently supported in mountain-road plots; physical wind/stem-strength mechanism remains unverified. Regional pools may contain infrastructure-associated species; inactive rail is not an untreated counterfactual. Separate log-length slope contrasts are not causal contributions or literal fixed-total substitutions. This macro reanalysis is exploratory and uses the same annual observational data as before. No individual phenotype or adaptation conclusion. Full numerical results, checks, and executable analysis are in the accompanying user-side reproducibility ZIP tetsu_infrastructure_decomposition_20261130.zip; this repository note is an aggregate summary only.
