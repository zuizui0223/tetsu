# Current HWI manuscript and reproducibility status | 2026-12-08 JST

This index supersedes historical pending notes without erasing the original audit history. Scope: author review, not journal submission or public data deposit.

## Completed empirical and computational verification

| Gate | Verified scope | Evidence |
|---|---|---|
| Original observation to aggregate | Dated 2026-10-27 iNaturalist TAR, 288,721,938 source observation rows; 18,151,920 bird observation records on candidate cells across four nonoverlapping periods; 9,872 trait-matched species; exact annual and historical full and trait-guild aggregates | [Success](HWI_RAW_AGGREGATE_RECONSTRUCTION_SUCCESS_20261208.json) |
| 537-boundary baseline and biomass models | Archived frame and original guild inputs; 15 checks per model (30 including repeated identities), original estimate +0.0294 and biomass-adjusted +0.0304 | [Baseline](hwi_537_partition_replay_verified.json) · [AGB](hwi_537_partition_agb_replay_verified.json) |
| Native historical 693/396 models | 20 archived model specifications, including unsupported statuses, plus the 396-boundary biomass contrast | [Success](HWI_HISTORICAL_REPLAY_SUCCESS_20261208.json) |
| 2025 raw road comparison | 12 of 96 original specifications, 537-boundary frozen frame, 212 output-leaf checks | [Success](HWI_ROAD_FRAME_REPLAY_SUCCESS_20261208.json) |
| Author-review documents | 5 main and 4 supplemental figures; 4 main and 9 supplemental tables (7 numbered); 742+1022 numerical tokens matched in actual Word XML | [Production receipt](HWI_RAW_RECONSTRUCTION_PACKAGE_SUCCESS_20261208.json) |

## Current author-review files

- [Word/PDF/figures/cover letter and provenance ZIP](https://github.com/zuizui0223/tetsu/actions/runs/48021152408/artifacts/16148774819) (14,195,042 bytes), generated from [9f705ed](https://github.com/zuizui0223/tetsu/commit/9f705edb9bd9cadc199a7ba6f1b75c2b95b897ac), expires 2027-03-08.
- [Page previews](https://github.com/zuizui0223/tetsu/actions/runs/48021152408/artifacts/16148709696); full-size author proofreading still required. Last main reference page sparse.
- [Separate subsequent road benchmark receipt](HWI_ROAD_FRAME_REPLAY_SUCCESS_20261208.json), not yet bundled in the successful ZIP. The scientific manuscript and figure values have not changed since its build.

## Outstanding and not implied by the completed gates

- Full road replay (remaining specifications including native historical 693/396 road-adjusted fits): exact WorldClim archive unavailable from tested routes; no changed climate version permitted. Original successful full road results remain reported. The partial replay does not certify their new reconstruction.
- Original gzip root byte identity is not established by dated plain-member aggregate equality. The environmental raster extraction, geometry reconstruction and all ancillary raw-source pipelines have not all been replayed.
- Earliest source archive expiry from the additional manifests is 2027-02-22 UTC. Preserve permitted aggregates, code and source versions in authorized durable storage after source-specific rights review; no indiscriminate redistribution, no DOI minted.
- Author identity/order, funding, declarations, ethics applicability, AI disclosure, final references and permissions, journal-format confirmation, full-size proofreading and approval. No actual submission made.

The main claim remains a descriptive, exploratory, trait-dependent railway-status association, with alternative mechanisms and road-specificity falsification in main Results. Exact computational reconstruction is not independent biological replication, a mechanism proof, or a new biological effect.


## 2026-12-08 private preservation — PASS

All 28 unique input/reference ZIPs across the five existing manifests were retrieved and authenticated against the original lengths, SHA-256 and CRC checks (18,077,901 bytes). The current author-review package and later 12-model road-frame receipt were additionally preserved (30 original ZIPs total). The combined private preservation ZIP, including a consolidated inventory, checksums and restore helper, is 32,288,282 bytes; SHA-256 `b859a1352be927a870a87b3648c154d3ebba93d1a6dfab76510d7b85acad80df`. A private Google Drive copy was uploaded successfully and read back with exactly matching byte count and SHA-256 and owner-only sharing metadata. No private storage links or identifiers are exposed here. The restore helper was tested with the base, historical and raw aggregate manifests. [Durable verification receipt](HWI_PRIVATE_BACKUP_VERIFIED_20261208.json).

The Actions artifact expiry (earliest 2027-02-22 UTC) no longer represents the only copy of these 28 inputs, but the private copy is not a perpetual public archive. No raw iNaturalist archive, original GPS, photos or individual records were newly distributed, and no public deposit or license assignment was made. Full road replay, WorldClim acquisition and other ancillary input reconstruction remain incomplete. Source-specific redistribution terms, author declarations, final proofreading, public archival DOI and submission remain open. The previously built scientific manuscript and numerical estimates are unchanged.


## 2026-12-08 source-rights and citation follow-up

[Source-rights audit](HWI_SOURCE_RIGHTS_AUDIT_20261208.md) and [machine-readable decision matrix](HWI_SOURCE_RIGHTS_AUDIT_20261208.json) now distinguish provider reuse terms from permission to deposit combined inputs. WorldClim restricts redistribution; EarthEnv is CC BY-NC; Overture transportation is ODbL; GRIP4 and BBS are CC0; GHSL, EBCC and STOC have attribution requirements. Added original article/data citations and ESA acknowledgment. No public deposit, new license, or blanket rights clearance. Unverified source records and remaining bibliography/author checks are explicitly open.


## Submission-format follow-up — 2026-12-08

[Format and reference audit](HWI_LANDSCAPE_ECOLOGY_FORMAT_AUDIT_20261208.md) records mandatory line numbering, structured abstract, declarations, title page and verified reference corrections. Previous rights-review package 48059679208 succeeded; revised production is subject to new checks. Scientific Results unchanged; rights and author approval open.


## 2026-12-09 author-review freeze — verified

The line-numbered production run 48066724370 and figure export 48066724355 both passed on `6fe576d`. The actual downloaded package, all 57 manifest file hashes, Word numeric audit (1,884 tokens), nine 600-dpi TIFFs and PDF margin labels were checked; all 41 manuscript/supplement pages reviewed as contact sheets. The extracted main-text whitespace count including tables/captions is 8,150 (declarations 177, front placeholders 46, keyword line 13, abstract 210 separately). The matching 14,226,051-byte ZIP has been preserved in the existing owner-only private Drive backup. [Frozen verification](HWI_AUTHOR_REVIEW_FREEZE_20261209.json) · [Author sign-off and final formatting checklist (Japanese)](HWI_AUTHOR_SIGNOFF_CHECKLIST_20261209_ja.md). The manuscript has not changed during this audit; minor reference/caption/table-order cleanup and full-size proofreading are listed for the final author-approved package. Rights, author and funding decisions remain open; no submission or new analysis.


## 2026-12-13 superseding verification update

The full road replay now passed all 96 specifications and 1,577 output-leaf checks (21 input ZIPs and exact original Natural Earth/WorldClim bytes); the earlier 84-model retrieval blocker is closed. [Receipt](HWI_ROAD_REPLAY_SUCCESS_20261213.json). The 537-boundary scoped map-status sensitivity also passed; the corrected relative contrast was +0.028904 and biomass-adjusted +0.029888. [Receipt](HWI_537_SCOPED_STATUS_SUCCESS_20261213.json). The French woody-path pixel audit succeeded but had insufficient support for model fitting. [Receipt](HWI_FRANCE_PATH_GAP_SUCCESS_20261213.json). The previously archived December 13 package at eb25455 passed all 856 + 1,210 numeric token checks and contained 20 main/23 supplementary pages. This update adds the full road receipt, numbered supplementary tables S1–S9, an explicit Holland et al. tracking-source citation and a visible-Word word-count gate to the new candidate. No new substantive effects or original figures changed; source-specific redistribution, all author declarations/approval, native Word word-count and full-size proofreading remain open. No submission or DOI deposit.
