# Railway mode allocation and avian openness: scale diagnostic (2026-12-05 JST)

## Motivation and support
Local corrected rail center artificial-cover contrasts remain positive; natural-edge contrasts inconclusive. The broad bird openness association is a different estimand and cannot be called habitat mediation. The existing buffered/native transport prediction already failed to demonstrate a stable incremental rail effect on openness (46646104840); no new search over transport penalties or traits.

New local computation uses archived design SHA256 ca5f25007663577f2386b676daf6c8d3bce031ac65319323446e822e2421cb35, cover200 SHA256 5783c49021ad1366cc9b7f703e038eba463197c7802bcb409bd8055256a3f50a, scoped grid delta ZIP e751b401e04aba4cc5cfdd40149795e24c18965cde6b6110ff729e16ceb6b66b, original annual/model archives. All five hashes and ZIP CRC verified. Original archived bird fit replay max error 2.454e-14; scoped and original six-cover coefficient/interval reproduction against previous scoped sensitivity error zero. Same height-selected 369 cells/45 regional blocks, 2023/24, 363/43 common blocks with positive aggregate lengths of all three focal modes. Two excluded blocks by outcome-blind support. Not a probability sample of all global rail or road length. Corrected lengths used.

## Length allocation
Within each common block, compute each mode's length-weighted mean of full-cell covariates and species-equal AVONET habitat score (1 closed, 2 semi-open, 3 open). Equal block weighting. Primary six contrasts (two mode comparisons x three endpoints), Bonferroni block-t family. Natural-open proxy is herbaceous + shrub minus tree consensus, NOT closed composition or actual track habitat. Units below are raw fractions for cover/proxy, score units for birds.

| Endpoint | Active | Inactive | Road | Active minus road [family95] | Active minus inactive [family95] |
|---|---:|---:|---:|---|---|
| Natural-open proxy | -.197006 | -.194901 | -.181831 | -.015175 [-.034778,.004429] | -.002105 [-.023446,.019237] |
| GHSL built fraction | .00596616 | .00571273 | .00615205 | -.00018589 [-.00058930,.00021751] | .00025343 [-.00031465,.00082150] |
| Observed bird score | 2.329811 | 2.346102 | 2.346049 | -.016238 [-.036606,.004129] | -.016291 [-.046199,.013616] |

Tree means active/inactive/road .356259/.355190/.347434; herbaceous .093901/.092077/.095149; shrub .065353/.068212/.070454. No established mode differences among six primary tests; log(1+km) weighting sensitivity also inconclusive. Do not assert that no differences exist, or treat these marginal weighted means as estimates of prior conditional regression coefficients (active-road adjusted slope remains -.048129).

## Buffered context prediction
Train one year and predict the other, reverse directions and average, omit all training cells within four 200km grid steps Chebyshev distance of a heldout block. Existing additive environment/effort covariates without the three focal transport terms; compare omit/add six cover/biomass terms. Equal block training weights, within-block centered outcomes and predictors. All 43 blocks/363 cells predicted in both years, fixed OLS and ridge .1. No inference on overlapping-fold predictions. Context model OLS conditional R2 -.25726, without cover -.28583; ridge with cover .06455, without cover -.01839. Ridge full context predicted active-road / active-inactive mode-weighted score differences -.001976 / -.000421; observed -.016238 / -.016291, arithmetic residual -.014263 / -.015870. Observed weighted contrasts themselves inconclusive. Weak transfer does not demonstrate an unexplained railway mechanism; do not compute a causal percent explained. Different estimand from prior rail-addition prediction and not independent biological replication.

## Scale and spatial join support
Hypothetical active-line nominal strip area = L(km) * width(km) / 40,000 km2, ignoring overlaps/endcaps; median across 369 cells 0.078591% at 20m and 0.628728% at 160m. Not actual track footprint or bound on ecological effects. Local cover and coarse bird composition need not have same direction.

Old paired WorldCover ZIP 6b2369db014fab2a2dcab48172282f19b0fb48dfd53990e30cb66f04934e211c and corrected ZIP 7183bb7b21e8477c4c213042b2d296095ebef3ad355a501136c1c782fe5b9bf0 SHA and CRC verified. Same EPSG:6933 grid origin as v369 (-17.4M,-7.4M), old inactive anchor block100 rolls up by //2. Of old 123 complete pairs, 66 anchor 200km cells overlap macro support, 57 distinct cells/24 original model blocks. Corrected output stores only 1000km tiles, 196/254 complete pairs potentially overlap macro support (30 tiles), NOT actual 200km joins. Exact both-side cell keys require geometry replay before any linkage; even matching macro cells does not measure local bird response. Do not use shared 1000km tile as a substitute for actual cell support.

## Decision
Broad location/cover differences have not explained the local–macro contrast. Do not continue reslicing the same 369 outcome panel or combine HWI movement, broad openness and physical cover into causal chain. Distinct future direct cross-scale support gate: exact both-side coarse-cell geometry crosswalk and/or original local occurrence support before fitting. No new raw record scan or raster acquisition here. Reproducibility bundle tetsu_bird_landscape_allocation_20261205.zip (SHA256 62241daf4adb05e670c39483f35a3f750360a0c1bd3f04e37f086ea88ca620de, CRC verified) includes executable code, original aggregate inputs, outputs and README. No raw data committed. Main unchanged.
