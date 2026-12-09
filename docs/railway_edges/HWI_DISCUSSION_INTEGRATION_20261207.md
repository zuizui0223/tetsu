# Discussion integration and claim audit | 2026-12-07

Input [ece5dc1](https://github.com/zuizui0223/tetsu/commit/ece5dc17282befff1ef5f4a340821897383a3fc0). Editorial revision only. No model fit, raw data reanalysis, new biological claim or additional figure.

## Structural, compositional and functional connectivity

| Inference | Supported evidence | Not identified |
|---|---|---|
| Recurrent trait-dependent regional species sharing | Fig.1 and Tables 1–2; relative status contrast +0.0294 on 537 boundaries, balanced-composition contribution | Absolute benefit to low-HWI birds, wing-shape causal effect, dispersal |
| Potential along-axis guidance | Fig.2 early spring; local flight observations | Railway-specific directionality, movement across a connected network, season interaction |
| Shared habitat | Fig.3 floristic correspondence and prediction; Fig.5 configuration/reach comparison | Habitat mediation, causal dominance, railway-specific amplification |
| Habitat formation and recovery | Fig.4 stature and mature woody establishment; Table 4 physical and common-cell contrasts | Mowing effects, common filter, actual recovery rate |
| Ecological interactions and behaviours | Fig.5 and Table 4: direct contrasts, nonconfirmations, contrary exploratory prey result | Predation, territorial fidelity, food-chain and seed-transport mechanisms |

Discussion now develops competing predictions, biological implications and the specific counterfactual comparisons needed to identify mechanisms. Preserves uncertainty, distinct estimands, observational scope, non-eBird scope and history/management confounding. No null result treated as equivalence. Neither BBS survey direction nor stronger floristic correspondence establishes a railway-specific mechanism.

## Verification

- English Discussion: 1631 → 1364 whitespace-delimited tokens (16.4% reduction). Main text through declarations 7565 tokens including markup; not a final Word word count.
- English and Japanese text outside their Discussion sections verified byte-identical to input. Abstract, Results, Methods, figure captions, tables and all original numerical outputs unchanged.
- Local file targets in both revised Discussion sections checked against complete input Git tree. External URLs and anchor fragments not exhaustively checked.
- Corrected Fig.5 preview inspected, original export and normal CI passed on input commit. [Figure audit](HWI_MECHANISM_FIGURE_AUDIT_20261207.md). No guarantee of CI on this editorial commit.
- Prior longer English and Japanese discussion remains at the input revision; detailed numeric results remain in Results, supplement, and source reports.
- Outstanding: raw observation reconstruction, historical subset replay, source rights and durable archives, supplementary exports S2–S4, author approval and submission-format package.

[English manuscript](railway_landscape_manuscript_en.md) · [Japanese manuscript](railway_edges_manuscript_ja.md) · [Evidence map](evidence_integration_20261207.md)

## Follow-up reviewer audit

Both workflows on `0feb6e2` passed: [normal checks](https://github.com/zuizui0223/tetsu/actions/runs/47786290404) and [figure export](https://github.com/zuizui0223/tetsu/actions/runs/47786276882). The subsequent reviewer audit makes the selected nature of the HWI result and its geographic and trait-classification sensitivity explicit; it preserves the original estimates. [Reviewer audit](HWI_REVIEWER_CHALLENGE_AUDIT_20261207.md).
