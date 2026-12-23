# HWI manuscript: reproducibility package and preservation plan | 2026-12-07

Input revision [7d90f29](https://github.com/zuizui0223/tetsu/commit/7d90f293cf8df2a6f19953746a0eedfbb750414b). The [machine-readable source manifest](HWI_REPRODUCIBILITY_MANIFEST_20261207.json) records known exact identities and the current limits. This is a focused verification package for author review, not a released dataset or permission to redistribute it.

## 1. Actual executed input

The original successful [AVONET job 139083335268](https://github.com/zuizui0223/tetsu/actions/runs/45578805811/job/139083335268) reported BadZipFile when retrieving the original archive. The scanner then used the fixed [Pease & Gilbert (2025) AVONET derivative CSV](https://github.com/BrentPease1/alan/blob/34baf9b9241d3c2d55b92287412294cc128b0f72/data/traits/avonet.csv), SHA-256 `a8f0e0c889a05485f306029433cd45068836324e2bc6cf5b1ed8e34417f3d5fe`, Git blob `e210b459a740800551a6b4fa2f79c48f4ab98018`, 2,651,813 bytes. 11,009 rows, 9,872 matched taxa, median HWI 21.0, low/high 4,920/4,952. These values were read from the actual successful stdout record, not merely from source code. Cite [Tobias et al. 2022](https://doi.org/10.1111/ele.13898) and [Pease & Gilbert 2025](https://doi.org/10.1126/science.adv9472); the paper's [Zenodo deposit](https://doi.org/10.5281/zenodo.15635107) is a related archive, not a verified byte match to the executed Git commit. The prior BBS audit checked the 420 matched BBS species against the official workbook and found identical HWI groups; that is not global source equivalence.

For iNaturalist, the original scanner identifies the 2026-10-27 monthly metadata snapshot from the root S3 objects, with the two fixed ETags, compressed lengths and SHA-256 values recorded in the manifest from the pinned scanner and v418 source replay. This is not the same artifact as a GBIF occurrence download. Root objects are updated monthly and older snapshot retention is limited ([metadata documentation](https://github.com/inaturalist/inaturalist-open-data/blob/main/Metadata/README.md)); exact current raw-source retrievability has not been tested. No 13.7-GB observations stream was retrieved in this editorial pass.

## 2. Exact temporary inputs (metadata checked 2026-12-07)

| Input | Original artifact | Expiry (UTC) | Bytes |
|---|---|---|---:|
| frozen_model_frame | [15469412617](https://github.com/zuizui0223/tetsu/actions/runs/46613959756/artifacts/15469412617) | 2027-03-01 | 748184 |
| observer_half_guild_aggregates | [15006167870](https://github.com/zuizui0223/tetsu/actions/runs/45578805811/artifacts/15006167870) | 2027-02-23 | 1955365 |
| executed_AVONET_source_audit | [15006407145](https://github.com/zuizui0223/tetsu/actions/runs/45578805811/artifacts/15006407145) | 2027-02-23 | 686 |
| coarse_woody_AGB | [15014608778](https://github.com/zuizui0223/tetsu/actions/runs/45600821930/artifacts/15014608778) | 2027-02-23 | 1326131 |
| rail_component_reach | [15250694676](https://github.com/zuizui0223/tetsu/actions/runs/46113948062/artifacts/15250694676) | 2027-02-26 | 36059 |
| boundary_vegetation_measurements | [16022585926](https://github.com/zuizui0223/tetsu/actions/runs/47730499573/artifacts/16022585926) | 2027-03-07 | 140737 |

All six were marked nonexpired. Original baseline/biomass replay checked the three essential input ZIPs and all 30 aggregate-result checks. The separate 529-boundary analysis checked the frame, reach and vegetation ZIPs and the committed group capsule. In this editorial pass the six artifact metadata digests were checked, not the ZIP bytes. The added verifier can check local ZIP length, SHA-256, CRC and required members. It does not extract files or fit models. The GitHub workflow checks the exact archives while available and uploads **only a verification receipt**. It does not extend their lifetime or create a permanent archive.

## 3. Reproduction commands (run from repository root)

First check the committed source/result/figure pins (Git blob IDs and, where available, SHA-256). Obtain the six ZIPs from the exact artifact links above and name them as in the manifest; keep the files in an authorized local directory, e.g. `../hwi_inputs`.

```sh
python scripts/verify_hwi_reproducibility_manifest.py
python scripts/verify_hwi_reproducibility_manifest.py --archives ../hwi_inputs --out verification_receipt.json
git worktree add --detach ../hwi_frozen_helpers f778fd07eff06a3b8fce5690688c3419276f2132
python scripts/replay_archived_hwi_537_partition.py --self-test
PYTHONPATH=../hwi_frozen_helpers/scripts python scripts/replay_archived_hwi_537_partition.py --frame ../hwi_inputs/frame.zip --guild ../hwi_inputs/guild.zip --out baseline_replay.json
PYTHONPATH=../hwi_frozen_helpers/scripts python scripts/replay_archived_hwi_537_partition.py --frame ../hwi_inputs/frame.zip --guild ../hwi_inputs/guild.zip --agb ../hwi_inputs/agb.zip --out agb_replay.json
python scripts/analyze_hwi_reach_vegetation_prediction.py --frame ../hwi_inputs/frame.zip --reach ../hwi_inputs/reach.zip --measurement ../hwi_inputs/measurement.zip --groups docs/railway_edges/bbs_landscape_frame.json.gz --out prediction_replay.json
node scripts/build_hwi_mechanism_fig5.mjs --check
```

Python 3.11 and dependencies from the [existing replay workflow](../../.github/workflows/tetsu-hwi-manuscript-replay.yml) are needed for scientific replay; the new verifier is standard-library only. The historical environment has not been fully locked. BBS and European reproduction commands and checks are in [BBS evidence](bbs_rail_validation_ja.md) and [European evidence](european_breeding_validation_ja.md). This manifest pins 40 existing code, result, input-capsule and figure files. It is not a claim that every secondary result can be rerun from these files alone.

## 4. Release decision and rights review

| Source | Current determination | Action before release |
|---|---|---|
| iNaturalist | Open Data images and observations have distinct licensing; observation metadata are not a blanket CC0 grant ([provider guidance](https://help.inaturalist.org/en/support/solutions/articles/151000175695)) | Retain attribution and provider references; no raw occurrence, observer, GPS, image or sensitive-location redistribution in this package |
| AVONET | [Open Traits Network](https://opentraits.org/datasets/avonet.html) reports CC BY 4.0 for canonical AVONET; the derivative's exact terms are not cleared | Cite both sources, retrieve by fixed commit/hash; verify derivative permission and version |
| Overture rail | [Transportation theme](https://docs.overturemaps.org/attribution/) is ODbL | Appropriate Overture and OSM attribution; assess whether releasing a database triggers share-alike |
| ESA biomass v7 | [CEDA catalogue](https://catalogue.ceda.ac.uk/uuid/6429d1aafe1e43b9b414e4a5a7f8b903/) indicates public access with product-specific license | Read full product terms and cite provider before any re-release |
| USGS BBS | [2026 release](https://www.usgs.gov/data/2026-release-north-american-breeding-bird-survey-dataset-1966-2025) is marked CC0 1.0 | Cite original survey; minimize personal or spatial data |
| EBCC and STOC | Prior project audit recorded CC BY 4.0 and exact source SHA-256 | Recheck provider terms and attribution at deposit |
| Other inputs | Incomplete rights audit | Complete source-specific review before bundling or assigning a license |

No raw third-party archives have been copied to this repository by this revision. Do not make the whole repository or an indiscriminate ZIP a new CC BY/CC0 release. A long-lived archive for permitted code, aggregate inputs and outputs is still needed; the source ZIPs with deadlines in February/March 2027 should be preserved in an authorized location before expiry. A Zenodo DOI has not been minted, and no deposit or journal submission has been made. Author approval and full raw/historical reproduction remain distinct open gates.

## 5. Verification scope

- [Earlier 537 replay](HWI_537_REPLAY_GATE_20261202.md) and [AGB replay](HWI_537_AGB_REPLAY_GATE_20261202.md): 15 checks each, same archived inputs, not independent biological replication.
- [Reviewer audit](HWI_REVIEWER_CHALLENGE_AUDIT_20261207.md): selection, sensitivity and geographic limits remain.
- Latest input revision's [normal CI](https://github.com/zuizui0223/tetsu/actions/runs/47791743321) and [figure export](https://github.com/zuizui0223/tetsu/actions/runs/47791736187) passed. The new verification workflow is separate. Raw occurrence reconstruction, full historical subset replay, all source licenses and final supplement output are not certified.

## 6. Executed source identity verification — PASS

The new [workflow 47810740162](https://github.com/zuizui0223/tetsu/actions/runs/47810740162) succeeded on `5141cdf`: all 40 committed file pins and all six retrieved ZIP archives passed length and digest checks, ZIP CRC and required member checks, including the executed AVONET source audit. This was confirmed from the actual job stdout, not only the workflow status. The detailed [verification receipt artifact](https://github.com/zuizui0223/tetsu/actions/runs/47810740162/artifacts/16055366517) is accompanied by the durable [success summary](HWI_SOURCE_IDENTITY_SUCCESS_20261207.json). [Figure export on the same revision](https://github.com/zuizui0223/tetsu/actions/runs/47810739990) also succeeded. The workflow uploaded only the receipt, not source data. Expiry and permissions remain unresolved, and the raw observation rescan and historical conditional replay were not run.

## 7. Historical sensitivity replay — PASS (2026-12-08 JST)

[Historical gate](HWI_HISTORICAL_REPLAY_GATE_20261208.md), [15-input manifest](HWI_HISTORICAL_REPLAY_MANIFEST_20261208.json), and [success receipt](HWI_HISTORICAL_REPLAY_SUCCESS_20261208.json) document the successful [native historical replay](https://github.com/zuizui0223/tetsu/actions/runs/47861564630). Twenty native block/endpoint fits and the 396-boundary biomass-adjusted coefficient matched archived values. The earliest expiry among the additional archives is 2027-02-22 (UTC); the original archived inputs need authorized durable preservation. This closes the native historical conditional numerical-replay gate only. The separate 693-boundary road-crossing-augmented result is not newly replayed, and raw observation reconstruction and release permissions remain open.

## 8. Original raw source recovery and road replay status (2026-12-08 JST)

The [raw source preflight](HWI_RAW_SNAPSHOT_GATE_20261208.md) located the dated October 27 archive; current root files are November versions. Its leading regular member is plain observations.csv. A distinct scientific aggregate-reconstruction gate now compares all relevant archived full/guild aggregates against the dated plain-member source without asserting equality to the old root gzip bytes. The raw reconstruction remains uncertified. Two road replay attempts were blocked by external source retrieval; Natural Earth now matches exactly but WorldClim timed out. [Road gate](HWI_ROAD_REPLAY_GATE_20261208.md). No changes to scientific estimates or rights status.

## 9. Original bird-observation aggregate reconstruction — PASS

The dated October 27 archive was streamed successfully in [47958118650](https://github.com/zuizui0223/tetsu/actions/runs/47958118650). All annual and historical full/trait-guild aggregates exactly matched the archived records, including the original matching diagnostics and observation counts. [Source gate](HWI_RAW_SNAPSHOT_GATE_20261208.md) · [Manifest](HWI_RAW_AGGREGATE_RECONSTRUCTION_MANIFEST_20261208.json) · [Success receipt](HWI_RAW_AGGREGATE_RECONSTRUCTION_SUCCESS_20261208.json). The original compressed root-file hashes remain distinct from the recovered plain-member hashes. Combined with the existing model-frame replays, this closes the original bird observation-to-aggregate reconstruction gate on the fixed geography, not every input/covariate extraction or independent biological confirmation. The road full replay remains blocked by WorldClim retrieval; rights and durable preservation remain open.

## 10. Frozen-frame road benchmark — PASS; full road replay still blocked

[Road verification](HWI_ROAD_REPLAY_GATE_20261208.md) and [success receipt](HWI_ROAD_FRAME_REPLAY_SUCCESS_20261208.json) record the 12-specification 2025 raw road benchmark replay (537 boundaries; 212 output-leaf checks). The full 96-specification replay remains blocked by the exact WorldClim ZIP retrieval. No alternate climate data, threshold or new inference. The raw-observation reconstruction and native model replays remain valid. See [current integrated status](HWI_CURRENT_REPRODUCIBILITY_STATUS_20261208.md) for the latest package and unresolved scope.


## 2026-12-08 private preservation — PASS

All 28 unique input/reference ZIPs across the five existing manifests were retrieved and authenticated against the original lengths, SHA-256 and CRC checks (18,077,901 bytes). The current author-review package and later 12-model road-frame receipt were additionally preserved (30 original ZIPs total). The combined private preservation ZIP, including a consolidated inventory, checksums and restore helper, is 32,288,282 bytes; SHA-256 `b859a1352be927a870a87b3648c154d3ebba93d1a6dfab76510d7b85acad80df`. A private Google Drive copy was uploaded successfully and read back with exactly matching byte count and SHA-256 and owner-only sharing metadata. No private storage links or identifiers are exposed here. The restore helper was tested with the base, historical and raw aggregate manifests. [Durable verification receipt](HWI_PRIVATE_BACKUP_VERIFIED_20261208.json).

The Actions artifact expiry (earliest 2027-02-22 UTC) no longer represents the only copy of these 28 inputs, but the private copy is not a perpetual public archive. No raw iNaturalist archive, original GPS, photos or individual records were newly distributed, and no public deposit or license assignment was made. Full road replay, WorldClim acquisition and other ancillary input reconstruction remain incomplete. Source-specific redistribution terms, author declarations, final proofreading, public archival DOI and submission remain open. The previously built scientific manuscript and numerical estimates are unchanged.


## 2026-12-08 source-rights and citation follow-up

[Source-rights audit](HWI_SOURCE_RIGHTS_AUDIT_20261208.md) and [machine-readable decision matrix](HWI_SOURCE_RIGHTS_AUDIT_20261208.json) now distinguish provider reuse terms from permission to deposit combined inputs. WorldClim restricts redistribution; EarthEnv is CC BY-NC; Overture transportation is ODbL; GRIP4 and BBS are CC0; GHSL, EBCC and STOC have attribution requirements. Added original article/data citations and ESA acknowledgment. No public deposit, new license, or blanket rights clearance. Unverified source records and remaining bibliography/author checks are explicitly open.
