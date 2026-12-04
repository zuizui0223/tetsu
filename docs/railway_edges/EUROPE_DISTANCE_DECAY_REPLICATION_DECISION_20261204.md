# Independent European distance-decay replication: result and interpretation

2026-12-04. Full-source EBCC first atlas and French STOC-EPS, frozen before effect estimation in script commit 9581bbb3dd22536c900737b3947848a5bbd0ac10 and workflow a4b8aeb86ccd1751b925c522f12c8fa0361db0a9. Run 47323590243 completed successfully for both sources. Replayed every archived European cell-year incidence row: EBCC 56; STOC 33. New cohort not selected on plant overlap or railway availability.

| Panel | Pairs | Spatial blocks | Low-HWI Jaccard change/doubling | High-HWI | Difference |
|---|---:|---:|---:|---:|---:|
| BBS, 2023–25 | 699 | 15 | -0.07149 | -0.04931 | -0.02218 |
| EBCC, 1972–95 | 1073 | 17 | -0.06114 | -0.06145 | +0.00031 |
| EBCC, excluding all previously sampled European atlas blocks | 430 | 11 | -0.07103 | -0.06294 | -0.00809 |

EBCC all t interval for the guild difference [-0.02094,+0.02156]; untouched-block sensitivity [-0.04989,+0.03371]. Effective information blocks 10.99 and 5.22 respectively, 15 and 9 nonzero-information blocks. BBS original normal cluster-score interval [-0.03698,-0.00738]. Same direction-adjusted endpoint FE estimand and HWI cutoff, but atlas 50km quadrats and BBS routes differ substantially in sampling and era. Distances also differ (EBCC 78.8–594.6km, BBS 145.3–597.7km). Do not claim a universal steeper low-HWI slope. No significant difference should not be read as equivalence. Two different survey designs cannot isolate a continental effect.

French full archive yielded 2010 common sites, 15 eligible 200km cells, 57 pairs from 2 spatial blocks; fails frozen gate of >=100 pairs and >=8 blocks, no estimate. Do not relax gate or change years after this result. No rail-direction exposure was tested in either European replication, and the historical atlas must not be treated as contemporary railway evidence.

Disposition: retain North American distance-decay result as regional supporting context; global 537-boundary rail-status association remains separate. Do not assert global dispersal mechanism or universal distance-decay modifier from BBS alone. Direction-specific rail validation requires a new contemporary standardized survey with independent regional coverage. This analysis does not change the current manuscript branch or establish new actual movement evidence.

Verified result commits: EBCC 6b298fe3d7e8684b310385448303fdcf0311aa1a; STOC ecbbdadfaf4119eda500487f1c5436fc7c1816e2. Full per-cell incidence aggregates and results in run 47323590243 artifacts; no source precise coordinates exported. Original EBCC and STOC archive hashes checked, AVONET workbook MD5 checked. No eBird.
