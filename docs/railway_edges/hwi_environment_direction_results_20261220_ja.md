# Railway vs environmental orientation audit — 2026-12-20
## Materials and exact support
- Original 537 boundaries, 2023–2025 photo occurrence, HWI <21 vs ≥21, fixed regional occurrence-frequency and observer-half margins (199 original draws).
- 3,446 1-km rail crossing windows and 2,166 5-km windows were reproduced from the pinned track geometry; all 1,344 aggregate edge/state/scale orientation entries were checked against the archived geometry (fit script checks the actual table cardinality).
- 15,278 background/rail-crossing probe sets, 61,112 endpoint probes, WorldCover valid 60,987 points and DEM valid 61,110. Land/water validity and complete paired directions enforced. 
- Primary comparison uses 372 complete boundaries, 44 blocks, six continents, same sample for all five models. Local 1 km and independent background 5 km probes.
## Primary endpoint results
Outcome: low-minus-high HWI Jaccard direction slope active-minus-inactive, observed minus fixed-frequency null mean.
| Model | Excess | Frequency null one-sided p | Block-deletion 95% CI |
|---|---:|---:|---:|
|baseline|0.0439|0.01|-0.0062, 0.0940|
|terrain|0.0401|0.015|-0.0109, 0.0910|
|vegetation|0.0414|0.025|-0.0073, 0.0902|
|background|0.0400|0.02|-0.0117, 0.0916|
|full_environment|0.0410|0.02|-0.0094, 0.0914|
Full adjustment retains 93.4% of the unadjusted effect on the same sample. Absolute low-HWI direction slope contrast +0.02788, frequency p=.045, CI [-.03099,.08676]. Absolute low-HWI active slope +.01726, frequency p=.100. Relative active slope +.02431, frequency p=.045. 
The geographic-axis/block/state matched orientation randomization gives p=.151 for the fully adjusted relative contrast (p=.267 baseline), and p=.371 for the absolute low-HWI contrast. Relative orientation-permutation null mean +.02555 vs observed excess +.04097. Thus frequency-fixed excess persists under measured environmental adjustment but a specific real-track direction effect is not securely identified.
## Sensitivity, endpoint
| Setting | Complete boundaries | Fully adjusted relative excess | Frequency p | Orientation p |
|---|---:|---:|---:|---:|
|primary|372|0.0410|0.02|0.151|
|broad20|369|0.0394|0.025|0.296|
|rail5|304|0.0264|0.065|0.292|
|simple_controls|372|0.0395|0.015|0.354|
All six leave-one-continent-out relative estimates remain positive (primary range +.03049 to +.09701), not tests of per-continent significance. 5 km uses different support; not a controlled scale comparison.
## Interpretation
The tested terrain and land-cover contrasts do not remove the short-window conditional frequency-null excess. This is not proof of a railway-specific movement corridor: orientation randomization within fixed grid axis remains non-significant, block-jackknife CI spans zero, endpoint measures do not prove uninterrupted habitat, and 200-km bird-grid scale, 2021 cover and DEM resolution permit residual confounding. No causality claim.
Source [50615059472](https://github.com/zuizui0223/tetsu/actions/runs/50615059472); fit [50615173909](https://github.com/zuizui0223/tetsu/actions/runs/50615173909).

## Five-point sampled transects (additional robustness)
To address endpoint similarity vs continuity, sample five equidistant points along each axis (common centre, nine unique points per probe set). Accumulated absolute step elevation change per km, fraction of adjacent land-cover transitions, and all-five woody / low-natural-vegetation membership replace endpoint metrics. Complete terrestrial coverage for both sampled axes required. 137,502 total point probes; 137,223 valid WorldCover, 137,500 valid DEM. This is sampled transect continuity, not complete pixel-level habitat connectivity.
|Setting|Boundaries|Baseline excess|Environmental adjustment excess|Frequency p|Axis-matched orientation p|
|---|---:|---:|---:|---:|---:|
|primary|365|0.0340|0.0555|0.01|0.057|
|broad20|360|0.0429|0.0557|0.01|0.166|
|rail5|286|0.0107|0.0233|0.125|0.406|
|simple_controls|365|0.0414|0.0550|0.01|0.131|
Primary 365 edges (44 blocks, same edges within model contrast). Fully adjusted relative excess +0.05545 (95% block-jackknife CI -0.00370 to +0.11461). Absolute low-HWI active direction excess +0.02907, frequency p=.020, orientation p=.519; absolute low-HWI active-inactive contrast +0.04719, frequency p=.010, orientation p=.206. Relative active-inactive orientation p=.057, near threshold but not conclusive, and weaker under other prespecified sensitivity setups. All six continental deletions positive (+0.03760 to +0.09785). 
**Synthesis:** endpoint and intermediate-point environment proxies do not explain away the short-window relative frequency-null contrast; the direction-specific evidence is suggestive but not robust under geography-matched orientation permutations. Do not promote corridor causality or low-HWI absolute direction specificity to a confirmed mechanism. 
[Five-point transect sensitivity](https://github.com/zuizui0223/tetsu/actions/runs/50615356533) (success).
