# HWI-led manuscript: pre-submission audit | 2026-12-02 JST

**Scope remains fixed:** Landscape Ecology Research article; no new biological analyses. Input revision [2f6f699](https://github.com/zuizui0223/tetsu/commit/2f6f6996ee5a64e5c6f1709e75d010a586a6865f). Do not interpret this audit as clearance to submit.

The figure numbers, table labels and production checklist below describe the December 2 audit. The archived export had three main figures. The current Markdown manuscript contains four main figures and adds a Japanese survey comparison. The [current scope and figure crosswalk](HWI_INTEGRATED_SCOPE_20261202.md) records the December 3 move of the GPS figure to Supplementary Figure S1. In the current manuscript Table 1 reports the active and inactive crossing coefficients, and Table 2 reports the annual terms on the same 537 boundaries. See the [December 3 consistency audit](HWI_CURRENT_MANUSCRIPT_AUDIT_20261203.md) for the updated four-figure crosswalk, complete French matching-rule estimates and current production gates; the older tables below are archival.

## Partition: method recovered; baseline and biomass-adjusted replay passed

The Japanese manuscript at [6716e96](https://github.com/zuizui0223/tetsu/blob/6716e96a4f08a459bc28039bb47a204fb4f4cdc2/docs/railway_edges/railway_edges_manuscript_ja.md) describes the exploratory additive decomposition: J=a/(a+b+c), T=a/(a+2min(b,c)), J=T+(J−T). The source is Baselga (2012), [DOI](https://doi.org/10.1111/j.1466-8238.2011.00756.x). T is the complement of Jaccard turnover dissimilarity; J−T is the negative nestedness-resultant dissimilarity component, not an index of nestedness itself. The document specifies opposite observer halves, fixed covariates and weights, annual covariance. The source commit introduced the output JSON but no clearly named partition-specific executable; the synthesis tree and v416 branch were checked for relevant paths. The original partition-specific executable remains unlocated. A new wrapper around the original estimator explicitly verifies endpoint count gates, positive denominators, split counts and the nonlinear transformation before averaging. The successful replays reproduced both the original non-biomass and 2020 woody-biomass-adjusted models and decompositions; this is computational reproduction from archived aggregates, not raw-data or external validation. The abstract now describes the decomposition as exploratory.

Stored point-estimate identity checks (no fit, no raw counts):
{
  "original": {
    "component_residual": 4.163336342344337e-17,
    "group_residual": 3.8163916471489756e-17
  },
  "biomass": {
    "component_residual": -1.0408340855860843e-17,
    "group_residual": -2.1163626406917047e-16
  }
}

Both component-sum and group-contrast identities pass at absolute tolerance 1e−12. Do not add confidence limits. Output sources: [partition](hwi_similarity_partition.json), [group components](hwi_group_components.json). The baseline has now been reproduced in [successful run 46893606336](https://github.com/zuizui0223/tetsu/actions/runs/46893606336) using pinned archive hashes and the original temporal estimator. All 15 checks passed (tolerance 1e−8), including annual covariance. See [gate](HWI_537_REPLAY_GATE_20261202.md) and [verified stdout JSON](hwi_537_partition_replay_verified.json). The subsequent [combined run 46894805458](https://github.com/zuizui0223/tetsu/actions/runs/46894805458) passed the same 15 checks for each model (30 checks in total, including redundant identities), with identical support. See [AGB replay gate](HWI_537_AGB_REPLAY_GATE_20261202.md) and [verified stdout JSON](hwi_537_partition_agb_replay_verified.json). The original partition-specific executable, raw observation rescan and historical conditional subset replay remain unresolved.

## Submission requirements verified against publisher pages

Checked 2026-12-02: [instructions](https://link.springer.com/journal/10980/submission-guidelines), [scope](https://link.springer.com/journal/10980/aims-and-scope), [fees](https://link.springer.com/journal/10980/how-to-publish-with-us), [AI manuscript policy](https://www.springernature.com/jp/policies/editorial-policies/ai-manuscript-preparation).

| Item | Current state |
|---|---|
| Article type | Research, maximum 8,500 words excluding abstract/references; captions and tables count. Draft is well below this limit by whitespace count, not a final Word count. |
| Abstract | Five required headings; 225 whitespace-separated words including heading labels, six keywords. Main and standalone abstract synchronized. |
| Figure format | EPS preferred for vector work, fonts embedded; TIFF for raster, combination art 600 dpi. Figures labelled in order, captions in text. Draft SVG lettering increased to 16–20 viewBox units; lower-case panel letters. Figure 2's original PNG is 2280 × 710 px (333 dpi at 174 mm); it was inspected and replaced by a vector source drawn from the archived GPS-relative coordinates and contrasts. All four SVGs now use consistent lettering. |
| Figure visual QA | Static dimensions and lettering checked; original Figure 2 PNG visually inspected. A publication export workflow has been added for EPS/PDF and 600-dpi TIFF, but all-four rendered inspection and export verification remain open until a successful run is inspected. |
| Text & SI | Word or appropriate LaTeX; source Markdown is not final submission package. Supplement as PDF and consecutive online-resource identifiers, with author/title information and captions. |
| Data statement | Mandatory for original research according to detailed data policy; draft added, archive identifier and data rights unresolved. |
| AI declaration | AI-assisted framing, writing, numerical interpretation and plotting need transparent declaration and human verification. Draft declaration and specific vector-figure disclosure added. Review full project history; no author approval presumed. |
| APC | Fully OA; official page lists USD 4,590 / GBP 2,890 / EUR 3,490 before applicable tax at check date. Actual APC is acceptance-date dependent; check corresponding author's institutional agreement, funder and waiver eligibility before submission. No payment or submission authorized. |
| Authorship | Funding, authorship, affiliation, contributions, competing interests, ethics, acknowledgments and cover letter remain human decisions. |

Vector size audit for planned 174 mm width (points derived from SVG viewBox, not physical typesetting):
[
  {
    "file": "hwi_integrated_fig1.svg",
    "width": 980,
    "height": 627,
    "minFontUserUnits": 16,
    "at174mmPt": 8.05270769725213,
    "at174mmHeightMm": 111.32448979591837
  },
  {
    "file": "hwi_integrated_fig2.svg",
    "width": 980,
    "height": 633,
    "minFontUserUnits": 16,
    "at174mmPt": 8.05270769725213,
    "at174mmHeightMm": 112.38979591836735
  },
  {
    "file": "hwi_integrated_fig3.svg",
    "width": 980,
    "height": 460,
    "minFontUserUnits": 16,
    "at174mmPt": 8.05270769725213,
    "at174mmHeightMm": 81.6734693877551
  },
  {
    "file": "hwi_integrated_fig4.svg",
    "width": 980,
    "height": 527,
    "minFontUserUnits": 16,
    "at174mmPt": 8.05270769725213,
    "at174mmHeightMm": 93.56938775510204
  }
]

## Source and availability ledger (not a license clearance)

| Evidence | Traceable source | Remaining gate |
|---|---|---|
| Global 537 boundaries / HWI | [Global results](global_200km_edge_results.json), [methods and support](global_200km_edge_persistence_ja.md), [iNaturalist dataset](https://doi.org/10.15468/ab3s5x), [AVONET version](https://doi.org/10.6084/m9.figshare.16586228.v7), [archived boundary frame](bbs_landscape_frame.json.gz) | Pin exact snapshot, raw hashes, original workflow and inputs; dataset DOI is not proof of exact downloaded release. Verify per-record terms. |
| Plant stature | [Original Actions output](https://github.com/zuizui0223/tetsu/actions/runs/46105819255/job/140866321440), [trait source](https://doi.org/10.6084/m9.figshare.25600650), [plant evidence](plant_evidence_ja.md) | Preserve job output and inputs in a durable archive; verify source version and rights. |
| BBS, flora and reach | [USGS release](https://doi.org/10.5066/P144YU3S), [BBS incidence capsule](bbs_cell_incidences.json.gz), [flora capsule](plant_bird_bridge_inputs.json.gz), [BBS methods and commands](bbs_rail_validation_ja.md) | Existing reimplementation checks documented; not rerun here. |
| European birds | [EBCC](https://doi.org/10.15468/adtfvf), [STOC](https://doi.org/10.15468/ocucid), [incidence capsule](european_breeding_incidences.json.gz), [methods and source terms](european_breeding_validation_ja.md) | Retain historical vs modern distinction; verify attribution and archived versions. |
| GPS | [US archive](https://doi.org/10.5441/001/1.67f77j31), [Belgian and Dutch sources](oostende_interruption_ja.md), [movement methods](hwi_flight_comparisons_ja.md) | Check original provider terms, coordinate sensitivity, figure/map attribution, and data redistribution rights; archive only permitted derivatives. |
| Poland woody occurrence | [Plot-level reconstruction](poland_woody_recovery.json), [original source link](https://doi.org/10.2478/v10090-012-0003-5) | Re-extract original table and mature records; publisher DOI was not accessible in this web session. |
| Rail geometry and covariates | [Overture schema](https://docs.overturemaps.org/guides/transportation/segments-and-connectors/), original workflows, local source links | Exact releases, licenses, attributions and metadata for network and all climate/land-cover/roads/effort layers. |

Do not upload the entire research branch or original third-party files indiscriminately to Zenodo. Create a scoped minimal reproducibility package with archive DOI only after checking the source and reuse terms. Separate public aggregates and scripts from restricted originals, and preserve exact source versions/hashes and commands.

## Final gates
- [x] Recover partition formula and literature; check archived coefficient identities.
- [x] Shorten/synchronize abstract; add data and AI disclosure drafts; enlarge vector draft lettering.
- [x] Replay original non-biomass HWI model and exploratory decomposition from exact archived model frame and guild counts; all 15 checks passed.
- [x] Replay woody-biomass-adjusted HWI model and decomposition, exact same 537 boundaries; 15 further checks passed.
- [x] Replace low-resolution Figure 2 with a vector source; preserve the original plotted values and GPS-relative coordinates.
- [ ] Preserve source archives durably; raw observation reconstruction and historical conditional subset replay are not covered by these checks.
- [ ] Export/visually inspect all 4 figures, ensure caption/panel and source attributions agree; legacy graphical abstract not current.
- [ ] Final reference formatting and complete data citations; source/rights review, permanent archive.
- [ ] Verify institutional APC support and author's declarations/approval, then create submission-format package.


## 2026-12-07 source-provenance follow-up

Supersedes earlier provisional source wording: the actual AVONET input route is authenticated by the original successful job log, not inferred from a fallback branch of the scanner. [Machine-readable manifest](HWI_REPRODUCIBILITY_MANIFEST_20261207.json) and [reproduction guide](HWI_REPRODUCIBILITY_PACKAGE_20261207.md) pin source and archive identities, rights-status notes, code/results and input expiry. Six temporary archives were present at this audit; the earliest expires 2027-02-23. This is not permanent preservation or license clearance. No original observations or raw third-party archive is added to the branch.

Source identity CI passed on `5141cdf`: 40 committed pins, six actual archive byte/CRC checks and trait-source audit. [Success summary](HWI_SOURCE_IDENTITY_SUCCESS_20261207.json) · [execution](https://github.com/zuizui0223/tetsu/actions/runs/47810740162). No automatic extension of archive retention or data release.

## 2026-12-08 historical reproduction update

The previously open native historical conditional replay passed (20 original fits, including unsupported statuses, plus the archived 396-boundary AGB sensitivity). [Gate and result](HWI_HISTORICAL_REPLAY_GATE_20261208.md) · [Run](https://github.com/zuizui0223/tetsu/actions/runs/47861564630). The main Results now explicitly report the 693-boundary endpoint-fixed-effect sign change and the uncertain same-support standardization change. Original 537 estimates and figures unchanged. This does not verify the separate road-crossing extension, raw records, final new-package render, or rights. Earliest additional source artifact expiry 2027-02-22 UTC.

## 2026-12-08 original bird aggregate reconstruction update

PASS: original dated archive, 288,721,938 rows, exact annual and historical pair/guild aggregates, 9,872 species. [Run](https://github.com/zuizui0223/tetsu/actions/runs/47958118650) · [Receipt](HWI_RAW_AGGREGATE_RECONSTRUCTION_SUCCESS_20261208.json). This supersedes earlier pending raw-bird reconstruction notes within that scientific scope. Original root gzip byte equality, ancillary raw-data reconstruction and rights/archive clearance remain unresolved. Road full replay still blocked before fitting; manuscript scientific coefficients unchanged.

## 2026-12-08 final verified scope for current author-review package

The raw scientific aggregate reconstruction, 537 baseline/biomass numerical replays, native historical fits and 12-specification 2025 road benchmark all passed. Full road rerun remains blocked by WorldClim, not a detected model discrepancy. [Current status and author-review package](HWI_CURRENT_REPRODUCIBILITY_STATUS_20261208.md). Rights, authorized durable preservation and author declarations remain open; no submission or DOI deposit. Earlier unchecked formatting and raw reconstruction entries are historical and superseded where documented.


## 2026-12-08 private preservation — PASS

All 28 unique input/reference ZIPs across the five existing manifests were retrieved and authenticated against the original lengths, SHA-256 and CRC checks (18,077,901 bytes). The current author-review package and later 12-model road-frame receipt were additionally preserved (30 original ZIPs total). The combined private preservation ZIP, including a consolidated inventory, checksums and restore helper, is 32,288,282 bytes; SHA-256 `b859a1352be927a870a87b3648c154d3ebba93d1a6dfab76510d7b85acad80df`. A private Google Drive copy was uploaded successfully and read back with exactly matching byte count and SHA-256 and owner-only sharing metadata. No private storage links or identifiers are exposed here. The restore helper was tested with the base, historical and raw aggregate manifests. [Durable verification receipt](HWI_PRIVATE_BACKUP_VERIFIED_20261208.json).

The Actions artifact expiry (earliest 2027-02-22 UTC) no longer represents the only copy of these 28 inputs, but the private copy is not a perpetual public archive. No raw iNaturalist archive, original GPS, photos or individual records were newly distributed, and no public deposit or license assignment was made. Full road replay, WorldClim acquisition and other ancillary input reconstruction remain incomplete. Source-specific redistribution terms, author declarations, final proofreading, public archival DOI and submission remain open. The previously built scientific manuscript and numerical estimates are unchanged.


## 2026-12-08 source-rights and citation follow-up

[Source-rights audit](HWI_SOURCE_RIGHTS_AUDIT_20261208.md) and [machine-readable decision matrix](HWI_SOURCE_RIGHTS_AUDIT_20261208.json) now distinguish provider reuse terms from permission to deposit combined inputs. WorldClim restricts redistribution; EarthEnv is CC BY-NC; Overture transportation is ODbL; GRIP4 and BBS are CC0; GHSL, EBCC and STOC have attribution requirements. Added original article/data citations and ESA acknowledgment. No public deposit, new license, or blanket rights clearance. Unverified source records and remaining bibliography/author checks are explicitly open.


## 2026-12-09 author-review freeze — verified

The line-numbered production run 48066724370 and figure export 48066724355 both passed on `6fe576d`. The actual downloaded package, all 57 manifest file hashes, Word numeric audit (1,884 tokens), nine 600-dpi TIFFs and PDF margin labels were checked; all 41 manuscript/supplement pages reviewed as contact sheets. The extracted main-text whitespace count including tables/captions is 8,150 (declarations 177, front placeholders 46, keyword line 13, abstract 210 separately). The matching 14,226,051-byte ZIP has been preserved in the existing owner-only private Drive backup. [Frozen verification](HWI_AUTHOR_REVIEW_FREEZE_20261209.json) · [Author sign-off and final formatting checklist (Japanese)](HWI_AUTHOR_SIGNOFF_CHECKLIST_20261209_ja.md). The manuscript has not changed during this audit; minor reference/caption/table-order cleanup and full-size proofreading are listed for the final author-approved package. Rights, author and funding decisions remain open; no submission or new analysis.
