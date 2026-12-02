# Stratified railway habitat measurement — verified results (2026-12-02)

[Successful workflow 46659004092](https://github.com/zuizui0223/tetsu/actions/runs/46659004092), frozen commit 8dd9d867a3f9f8784b488b2acfb546e890a7c8b9. Geometry ZIP 15492623484 SHA256 5091555f2cd6c869e605cd887ef0eca799483eca71b4ff3a3bcfb4652aed7fa9; habitat ZIP 15493669279 SHA256 07801ae04f0c681ff760131a1ce808ca1b3b0348836dbdf199812a9bd0ac1ded. 470/500 dual-status cells meet 8-km eligible-length gate, 38 blocks. Selected 200 cells/38 blocks, NA82, EU98, Asia19, Africa1. 3192 geometry attempts accepted (target3200), all 3192 satellite measurements succeeded, 148 tiles. Exactly eight per status in 197 cells/37 blocks. 199 cells >=4/status, 200 >=2/status. No post-raster replacement. Primary physical support passes.

Active minus inactive, percent points, equal cell within block and equal block weights, 3999 block bootstrap:
- all edge +7.932 [4.282,11.454]
- grass/shrub/bare-only edge -4.672 [-6.458,-2.942]
- crop/built-dependent classifier +12.604 [9.311,15.705]
- built-center fraction +28.465 [24.511,32.478]
- tree-majority center -16.125 [-20.248,-12.020].

Nominal intervals for five descriptive endpoints, not multiplicity-adjusted. New stratified physical sample on original butterfly geography, not a global rail-km sample or independent butterfly observation. 2021 image vs 2026 status, no actual operation, closure, control offsets or local use. Interpret edge type as nested threshold classifier, not pure habitat quality or observed succession.

Biological follow-up implements the prior frozen decision rule in cf2185d39291822aabd861049abe35858fb7bd8d. Implementation decisions: use original additive columns including subway/tram controls (matches original native model), exclude singleton original blocks before centered prediction as prior, retain the fixed complete measurement gate. Dirichlet sensitivity 199 seeded draws, lambda .1, same draws across both years, full three-category counts; fixed before biological estimates. No search across endpoints. Require replay of physical aggregate and 513-cell prior held-out full MSE. No claim of biological mechanism if type vs base or type vs total fails.