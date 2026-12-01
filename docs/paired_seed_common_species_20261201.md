# Shared-species sensitivity of seed-mass sorting — 2026-12-01

[Successful CI 46646394058](https://github.com/zuizui0223/tetsu/actions/runs/46646394058), artifact 15487783306, downloaded ZIP SHA256 42ab8fa2d6c8c7d2bb7e3e1cce37b3ecab745da99a8e00e67906781a2e738fdc verified, CRC test passed. All original four slopes reproduced to 1e-9 for both gates. Same original Slovenian and MIREN observations as prior analyses, not independent replication.

Common taxa are selected from discordant species in both sources; prune strata with only one outcome and taxa no longer shared until stable. Pair plus species fixed effects absorb shared species main effects and identify the study-by-trait interactions. Weighted FE residual mean errors <9e-13. For inference require >=8 spatial clusters per source. Road clusters are regions, rail clusters are Slovenian routes. Two-way cluster-t intervals approximate.

| Gate and support | Pair-FE seed slope difference | Pair + species-FE seed interaction |
|---|---|---|
| 5/50%, 88 taxa, 63/136 pairs, 14/7 spatial clusters | +0.18734, descriptive | +0.10872, descriptive |
| 5/50%, reapply road gates, 87 taxa, 63/116 pairs, 14/5 clusters | +0.14483, descriptive | +0.08871, descriptive |
| 3/25%, 92 taxa, 103/188 pairs, 14/12 clusters | +0.25651 [-0.00874,0.52176], p=.05673 | +0.17739 [0.01437,0.34042], p=.03555 |
| 3/25%, reapply road gates, 91 taxa, 103/158 pairs, 14/8 clusters | +0.28770 [-0.01419,0.58959], p=.05889 | +0.20469 [-0.00229,0.41167], p=.05196 |

Relaxed-gate common species rows 821/1442 and 819/1330 respectively. Common-species height contrasts inconclusive; for pair+species FE height interaction changes sign to positive (0.1642, 0.2081), both uncertain. Holm across seed and height within each eligible model yields no p<.05. Strict gates are descriptive because of insufficient road regions, not zero effects. Species-FE contrast is not a within-individual experiment; cannot remove study-by-species habitat and observation differences. Positive estimates suggest composition alone may be insufficient, but strength of evidence attenuates; no establishment, transport or universal mode claim.

## Next independent-source validation
[CI 46657310294](https://github.com/zuizui0223/tetsu/actions/runs/46657310294) implements CzechVeg same-publication/region/decade/area blocks using original 117739 headers and 2510340 source species rows, fixed MD5s. Same author-standardized height and seed mass and perennial complete cases. Keep strict habitat labels primary, broad habitat/locality labels sensitivity; original text label does not confirm right of way. Require same two-arm plot support before and after trait gates. Evaluate (1) plot-level species-equal trait means and (2) within-block species recorded-prevalence fraction p_rail/(p_rail+p_road), with each prevalence normalized by the number of sampled plots in its arm; species equal weighting primary and incidence-weight and absolute prevalence difference sensitivities. Study/taxon crossed uncertainty, minimum eight studies for inferential regression. Replay earlier CzechVeg height/SSD plot result before evaluating new axes. This is a direct rail vs road contextual comparison, not the same estimand as shoulder vs toe or roadside vs interior. New workflow started; outputs not yet assessed when this note was written. Main unchanged.
