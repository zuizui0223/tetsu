# Global railway-km local-background contrast — verified outcome

Run 46640911163/job 142619504983 completed successfully 2026-12-01T12:04:43Z, commit 1eaed3668b8f3d8f654dafeb798c1f9d306d9ba5. Output artifact 15484409995, reported ZIP SHA256 be956af3c98be9b527c1af3001fbd17d99896c1595b081ad18c3986f775673e6. Input sample ZIP authenticated, length census and sample draw geometry replayed, 421 shared tile receipts checked. Results from job log, output ZIP not independently replayed here.

Of 479 active and 506 inactive original measured point-scope surface candidates, 403/435 had both nonrail controls. 76/71 excluded because a control transect intersected rail buffer. No imagery failure on eligible controls. 98/96 blocks within status, 128 joint blocks. All points retain original draw weighting. Control sites are not road-free.

Primary built-center pixel fraction (active/inactive):
- Rail .368072787/.090421456, difference .277651331 [.225996715,.329305948].
- Control .120760959/.047126437, difference .073634523 [.045445292,.101823753].
- Rail-minus-control excess .247311828/.043295019; difference .204016809 [.161612621,.246420996]. Arithmetic residual 73.48% of rail contrast, not causal explained fraction.
- Shared-block sensitivity 66 blocks/228 overlap equivalents per group: rail difference .261337806, control difference .064848951, excess difference .196488854 [.143445966,.245026019] from 1999 block bootstrap.

Secondary active-minus-inactive contrasts, percentage points:
- All-open edge excess +4.171 [-2.222,10.564]; shared block excess -0.707 [-8.212,6.776].
- Shrub/grass/bare edge excess -2.178 [-6.056,1.699]; shared block excess -4.802 [-9.281,-.617].
- Crop/built-dependent edge excess +6.350 [1.292,11.407]; shared block excess +4.095 [-2.335,10.016].
- Central tree majority excess -5.055 [-11.844,1.733]; shared block excess -6.665 [-14.524,2.226].
Secondary endpoints nominal, no robust general forest-edge mechanism. Keep primary built-center result distinct from secondary metrics and earlier US convergence null.

Selection: original/retained/excluded built-center fractions active .4092/.3681/.6272, inactive .1100/.0904/.2300. High-built locations more often excluded by rail-buffer rule. Complete-control estimand conditional on both controls, not original global rail length population. 500m offsets may differ in other habitat/road/land use. 2021 imagery vs 2026 map, no actual operation cessation, no proof rail causes cover or recovery. No direct species link. Main unchanged.

Native transport prediction run 46641921968 failed in both jobs at output packaging: focal integer index `a` overwritten by a model-comparison string in `for a,b in COMPS`. Corrected only variable names in 754ef50d03e2b7baf99f7bc3e13ef9a15833488a; same frozen inputs, model, estimands and gates. Original failure preserved; no biological effect inferred from failed run.
