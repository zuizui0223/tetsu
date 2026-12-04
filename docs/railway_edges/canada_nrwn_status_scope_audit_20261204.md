# NRWN status-conditioned concordance and scoped railway flags

## Verified official-origin comparison
Run [47275500005](https://github.com/zuizui0223/tetsu/actions/runs/47275500005), job 144848154417, completed successfully. Artifact 15812029715 ZIP SHA256 612ab318c9648f7a5f83fd19f449f51ed3b79ecec137681313602e1b5546d51d independently verified; CRC passed. All original NRWN packages and historic point-distance distributions replayed. 64,792 source lines, 67,435.674 km projected length proxy, not unique corridor km. Operational Main 47,689.686 km, Discontinued Main 1,128.551 km. Of total length proxy, 98.92277% has year-like revision metadata 2014–17; GEOACCURA raw value 10 predominates, not independently certified positional error. The date/semantic mismatch with 2026 Overture is real and must remain explicit.

Four fixed 1024-draw NRWN-origin panels, weighted by source projected length. Numbers of draws with Overture geometry within 80m (categories overlap):
| NRWN panel | any | local normal | local inactive | other |
|---|---:|---:|---:|---:|
| Operational Main | 1022 | 305 | 42 | 810 |
| Operational other non-ferry | 1016 | 879 | 150 | 516 |
| Discontinued Main | 811 | 75 | 186 | 631 |
| Discontinued other non-ferry | 900 | 353 | 434 | 391 |

For 10,207 fixed historical control candidate points, within80 NRWN all/operational/operational Main = 924/880/782, Overture local normal = 315. For fixed 162 historical abandonment points, NRWN operational and discontinued within80 = 0 each. No evidence of accurate historical abandonment alignment from NRWN.

The local normal comparator is conventional gauge without inactive/construction flags and without any bridge/tunnel/covered flag on the entire source segment. In contrast, the global macro predictor includes bridge/tunnel/covered conventional rail. The local inactive comparator requires whole-segment inactive status. These are not interchangeable with the global macro classification; do not infer global trait-model error from local concordance alone. Neither nearby geometry nor agreement between map flags certifies identity, actual operations, or physical removal. No biological outcome.

## Frozen next diagnostic
Run [47278457365](https://github.com/zuizui0223/tetsu/actions/runs/47278457365), script scripts/audit_canada_nrwn_exclusion_reasons.py and workflow .github/workflows/tetsu-canada-nrwn-exclusion-reasons.yml at d85991c63b724efc8bbc6382b36e90189bf876d3. Reuse original official-source archives, geometry support, exact 4x1024 NRWN draws; replay all original nearest distance distributions. Separate reasons nearest Overture geometry fails local normal: non-conventional class, construction, inactive flags, surface flags anywhere on segment. Report any-nearby macro versus local classification and point-scoped labels at nearest projected position (geodesic elementary-segment interpolation approximation). Also scan all 2,054,855 source rail rows for scoped inactive/construction flag intervals. Compare original whole-segment macro category with exact partition of documented geodesic-length fractions; report worldwide transfer totals and mass conservation. No regridding, no model fit or changes to frozen macro endpoints, no actual operational validation. New empirical results not checked at note time. Main unchanged.
