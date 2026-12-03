# HWI and territoriality: BBS archive results (2026-12-04)

The frozen binary comparison (strong year-round territoriality versus weak + none) was executed on the archived North American BBS incidence data. [Frozen design and coding audit](HWI_TERRITORIALITY_BBS_DESIGN_20261204.md). [Run 47140577737](https://github.com/zuizui0223/tetsu/actions/runs/47140577737), job 144374629482. Original 182-boundary coefficient and jackknife intervals replayed. No main-manuscript changes and no new global or local-directional analysis.

## Coverage

406/420 observed species (96.7%) and 82,786/84,052 route incidences (98.5%) matched the Sheard and AVONET data. Species by group: low-strong 29, low-weak+none 60, high-strong 27, high-weak+none 290. All four nonempty expected unions in each of the three years: 178 boundaries, 15 blocks, 6 active-varying blocks, 11 inactive-varying blocks.

| Contrast (active minus inactive crossing coefficient) | Estimate | Approx. 95% spatial-block jackknife t interval |
|---|---:|---|
| low_strong | −0.0804 | [−0.2753, +0.1144] |
| low_weak | +0.0192 | [−0.0912, +0.1296] |
| high_strong | +0.0434 | [−0.1287, +0.2156] |
| high_weak | −0.0760 | [−0.1382, −0.0138] |
| territory_within_low | −0.0996 | [−0.2375, +0.0383] |
| territory_within_high | +0.1195 | [−0.0308, +0.2697] |
| hwi_within_strong | −0.1239 | [−0.3872, +0.1395] |
| hwi_within_weak | +0.0952 | [+0.0060, +0.1844] |
| hwi_x_territory | −0.2191 | [−0.4330, −0.0051] |
| hwi_matched | +0.0524 | [−0.0564, +0.1612] |
| bbs_difference | +0.0393 | [−0.0604, +0.1390] |

Primary prediction (strong minus weak+none within low HWI) is not supported: negative point estimate, interval crosses zero. The direct HWI × territoriality interaction is negative with a nominal interval just excluding zero, opposite the proposed positive interaction. The low-minus-high difference is positive for weak+none but uncertain and negative for strong. Do not interpret separate significance levels as a difference; use the direct interaction. Exploratory, overlapping samples and sparse independent rail-state comparisons. No correction for a family of exploratory contrasts, no evidence of a causal territoriality mechanism.

## Fixed support sensitivities

- >=1 expected species per endpoint/group/year: 128 boundaries, only 2 active-varying blocks (gate >=3); blocked.
- Habitat × migration standardization: 4 boundaries, one block; blocked.
- Habitat × migration × family standardization: zero common support; blocked.

The nominal negative interaction is therefore **not a robust controlled effect** and is not a reason to reverse the manuscript claim. The original BBS sample already had uncertain relative HWI results. The new primary sample's full-species HWI comparison was +0.0393 [−0.0604, +0.1390]. Trait-matched species HWI comparison +0.0524 [−0.0564, +0.1612]. This is one exploratory North American comparison, not evidence about the six-continent primary sample or French local directionality. No direct territory boundaries, predator exposure, or observed flight paths were measured. A distinction between seasonal/weak and never-territorial species may be relevant to spring surveys, but was not the frozen binary comparison.

## Correction history

The first execution stopped at a pandas incompatibility. The next execution incorrectly dropped the literal `none` category; it is retained as [invalid for the intended comparison](hwi_territoriality_bbs_initial_coding_error.json). The final execution implements the already specified weak+none pooling without changing the frozen thresholds or support criteria. All results remain archived; no significance-driven model choice.

[Exact final output](hwi_territoriality_bbs_results.json).
