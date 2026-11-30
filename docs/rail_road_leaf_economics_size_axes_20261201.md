# Leaf economics and size-axis comparison — 2026-12-01

[Successful source run](https://github.com/zuizui0223/tetsu/actions/runs/46452724650), artifact 15397024915, ZIP SHA256 ed72e71644028a13647bc8d3ced2d1a13541e3cbb168240d31152dae26da1dcf. Verified source member hashes against preceding regional archive and all 1207 common cells' annual target counts and observer halves against frozen input. Original height model replay max error 3.475e-14. Matched perennials: SLA 2428 species; leaf nitrogen 1678. Same author log-scaled trait source and 369-cell height-selected geography; no new independent observations.

## Main exploratory results
Conditional active-minus-road log(1+km) slope contrasts for focal minus regional observed species-pool mean (original author-standardized units, not physical units), block-t approximate 95% intervals, equal-year earlier mean, paired observer half estimates and scores. Coverage gate 25% of known eligible perennial species; radius 2. No multiplicity correction.

| Trait and support | 2023–24 | 2025 |
|---|---:|---:|
| SLA, leaf-pair 309 cells/33 blocks | -0.0322 [-0.0665,0.0022] | -0.0149 [-0.0505,0.0207] |
| Leaf N, same | -0.0160 [-0.0428,0.0107] | -0.0430 [-0.0808,-0.0053] |
| Arithmetic leaf mean, same | -0.02409 [-0.04810,-0.000078] | -0.02897 [-0.05784,-0.000104] |
| Height, five-trait complete case 225 cells/28 blocks | -0.02509 [-0.04320,-0.00698] | -0.02304 [-0.04253,-0.00354] |
| Seed mass, same | -0.03244 [-0.05970,-0.00517] | -0.01884 [-0.03589,-0.00178] |
| SSD, same | +0.00030 [-0.01592,0.01651] | +0.00306 [-0.01074,0.01687] |
| SLA, same | +0.00180 [-0.01525,0.01885] | +0.00511 [-0.02433,0.03455] |
| Leaf N, same | -0.02454 [-0.05777,0.00869] | -0.01989 [-0.05591,0.01613] |

Leaf mean is borderline and is inconclusive in matched radius and family sensitivities. At same 225-cell geography, leaf-pair mean estimates -0.01583 and -0.01103, both inconclusive; coverage covariate fixed to five-trait coverage gives -0.01531 and -0.00915. Five-trait leaf mean -0.01137 and -0.00739. Thus attenuation cannot be attributed solely to species selection. Five-trait 50% coverage yields 29 observer-half cells/6 blocks (fails 20-block gate).

## Conditional size diagnostics
Height controlling seed mass: -0.0211 [-0.0390,-0.0032] and -0.0219 [-0.0416,-0.0021]. Seed mass controlling height: -0.0267 [-0.0520,-0.0013] and -0.0175 [-0.0357,0.0008]. In common radius-matched 200 cells, height is inconclusive on both radii in original units; seed mass negative with intervals excluding zero for both periods on radius 2 and 2025 on radius 1. Family-conditioned 139-cell results do not confirm the two-year effect. Road height slope +0.0253 and +0.0221 (intervals exclude zero), active slopes near zero; road seed mass +0.0286 and +0.0128 (only earlier interval excludes zero).

## Claim ceiling
Size-related landscape composition contrast is better supported in these selected samples than a universal leaf acquisitive/SSD strategy. No causal attribution, direct soil nutrient measurement, dispersal inference from seed mass, or local railway phenotype evidence. Europe 139 of 225 cells; no independent geography confirmation. Local paired seed-mass validation with MIREN and Slovenia should precede a stronger size-axis claim; retain all nulls. Full numerical results and runnable analysis are in the user-side reproducibility archive tetsu_leaf_economics_results_20261201.zip (not uploaded to repo).
