# Global railway-km habitat sample — results and context decomposition (2026-12-01)

Run 46619746872/job 142546044237 completed successfully 09:57:24Z, commit 78f6b49f6c7dbbaff52143716a47137c5b7eb1fb. Output artifact 15472293168, GitHub-reported SHA256 8499d32d2e29482c2b233d8f609af103034ee82b1e71198089e16f46d8b88e1e. Results below from successful run log; exact ZIP verification/replay in the following diagnostic.

Census of all 2,054,855 records reproduced. Conventional active-candidate segment length 2,237,043.481 km, inactive-category 487,283.453 km. Point-scoped candidate-surface length 2,064,305.454 km (92.2783%) vs 481,137.428 km (98.7387%); conservative whole-segment surface length 765,549.128 (34.2215%) vs 334,463.414 km (68.6384%). Mapped nonsurface 172,738.028 vs 4,581.276 km; inactive flag absent at point 1,564.749 km in inactive-category population. All 479 and 506 sampled surface candidates measured, 100/101 blocks, no missing eligible outcomes. Whole-segment screen is not representative of point-scope eligibility; actual grade separation and physical condition unverified.

Measured surface conditional prevalence, active vs inactive, difference and approximate spatial 95% interval in percentage points:
- All-open any edge 16.9102% vs 12.4506%, +4.4596 [-.6754,9.5947], primary not supported.
- Natural-open (shrub/grass/bare, not confirmed natural habitat) any edge 3.3403% vs 7.3123%, -3.9720 [-6.5385,-1.4054], secondary.
- Forest available 40.5010% vs 43.0830%, -2.5820 [-10.2908,5.1269].
- All-open central majority 66.3883% vs 55.5336%, +10.8547 [4.0847,17.6247]; natural-open central majority 18.9979% vs 32.6087%, -13.6108 [-20.4043,-6.8173].
- Center built pixel fraction 40.9186% vs 11.0013%, +29.9173 [24.1943,35.6402]; center tree majority 32.7766% vs 43.8735%, -11.0969 [-17.7279,-4.4659]. Distinct estimands.
No causal, temporal, or forest-edge biological use inference. Different geography/status populations, 2021 imagery vs 2026 map, secondary effects nominal.

## Follow-up fixed before row-level outcomes

Retrospective diagnostic, not a new confirmatory sample. Authenticate ZIP and replay all original measured conditional estimates, spatial intervals and finite-sample bounds. Algebraic identity: all-open edge = natural-open edge + crop/built-dependent edge (difference of two nested binary classifications, not an attribution to pure built cover). Decompose each active-inactive edge difference using three observed flank contexts (no forest majority flank, one, both) as sum of context proportions and within-context edge prevalence. Symmetric exact product decomposition: availability mix = sum((pA-pI)*(qA+qI)/2); within-context = sum((pA+pI)/2*(qA-qI)); both add to total. Report counts, rates and contributions for all-open, natural-open, dependent component. If context absent in either group, mark decomposition unsupported. For uncertainty use 1999 joint 1000-km spatial-block bootstrap draws (fixed seed), recompute ratios and components; report percentile intervals and valid draws, no causal mediation or post-selection significance search.

Separately standardize contrasts to shared 1000-km blocks (min group sample count overlap weights) and shared block x three-flank contexts (same min count weights). Report overlap-weighted sample size and block count, retain at least 100 equivalent draws per group and 20 blocks; no threshold changes. Fixed metrics all-open edge, natural-open edge, dependent edge, built-center pixel fraction, central tree majority; show original point estimates for comparison. Shared sample differs from global length populations; not matched treatment effects. No additional imagery or new occurrences. Main unchanged.
