# December 3 current-manuscript consistency audit

Input: [7bd7656](https://github.com/zuizui0223/tetsu/commit/7bd76568b73f45da5564d928aad902763d07847a). Preserve the newly added local-directional and Japanese evidence, but do not add analyses or strengthen mechanistic claims. Earlier production export [47020959584](https://github.com/zuizui0223/tetsu/actions/runs/47020959584) passed for a prior three-main-figure configuration, not for the present manuscript. The source filenames of the old GPS and vegetation figures retain archive numbering.

## Reconciled figure crosswalk
| Current label | Source | Status at this audit |
|---|---|---|
| Fig. 1 | hwi_integrated_fig1.svg | unchanged |
| Fig. 2 | hwi_directional_paper_fig2.svg | four existing active French estimates, same-band and endpoint matching, early and late spring |
| Fig. 3 | hwi_integrated_fig3.svg | unchanged |
| Fig. 4 | hwi_integrated_fig4.svg | unchanged |
| Fig. S1 | hwi_integrated_fig2.svg | unchanged GPS figure, supplemental |
| Fig. S2 | plant_cessation.png | remains embedded in Online Resource 1; not part of vector export |

Fig. 2 now has live text and the same 980-unit width as the other vector sources. No new model was fitted. The figure ledger has been renumbered; four France estimates extracted from the existing crossing-angle-60° summaries. Their exact values, support and JSON paths are:
```json
[
  {
    "season": "Early spring",
    "rule": "All stations in one band",
    "sets": 19,
    "cells": 8,
    "estimate": 0.16853991936712526,
    "ci": [
      0.008356088854857863,
      0.3287237498793927
    ],
    "low": 0.14947916666666666,
    "high": -0.019060752700458587,
    "key": "regions.fr_early.crossing_angle_60.arms.active.all_points_single_band.summary"
  },
  {
    "season": "Early spring",
    "rule": "Matched endpoint bands",
    "sets": 42,
    "cells": 13,
    "estimate": 0.25109308248731327,
    "ci": [
      0.09701128412625223,
      0.4051748808483743
    ],
    "low": 0.21762820512820508,
    "high": -0.03346487735910813,
    "key": "regions.fr_early.crossing_angle_60.arms.active.summary"
  },
  {
    "season": "Late spring",
    "rule": "All stations in one band",
    "sets": 13,
    "cells": 7,
    "estimate": 0.09657954090727201,
    "ci": [
      -0.1869545090476098,
      0.3801135908621538
    ],
    "low": 0.03214285714285715,
    "high": -0.06443668376441486,
    "key": "regions.fr_late.crossing_angle_60.arms.active.all_points_single_band.summary"
  },
  {
    "season": "Late spring",
    "rule": "Matched endpoint bands",
    "sets": 40,
    "cells": 12,
    "estimate": -0.11297783943472152,
    "ci": [
      -0.3111613315860512,
      0.08520565271660817
    ],
    "low": -0.06527777777777778,
    "high": 0.04770006165694376,
    "key": "regions.fr_late.crossing_angle_60.arms.active.summary"
  }
]
```
Late-spring endpoint matching was previously absent from the main figure and paragraph despite being present in the original result archive. Both rules now appear for both seasons, without claiming an interaction or independent replication. Added cautious abstract wording and synchronized the main and standalone abstracts (234 whitespace-separated words including heading labels). The same-support Japanese omission sensitivity is explicitly descriptive. Core regional values and original analyses are unchanged.

## Remaining gates
- New export workflow must pass and render the current 4 + S1 figure mapping. Previous successful runs are not proof of the latest package.
- Current manuscript and Online Resource 1 must be rendered from this updated source; prior author-review documents predate the latest changes.
- Validate bibliography, data permissions, original source metadata and disclosure. Do not equate an online public dataset with unrestricted redistribution. No permanent archive or submission has been authorized.
- Local directionality remains an exploratory French result; no matched status or forest-edge contrast was estimable. Japanese geographic transfer is suggestive only, using different exposure and survey design. This does not alter the fixed central HWI claim or establish corridor use.
