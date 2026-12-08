# Exact raw observation source: availability gate | 2026-12-08 JST

The executed main analysis used the October 27, 2026 iNaturalist Open Data photo-linked metadata objects, not a GBIF download. Their expected identities are recorded in [the existing manifest](HWI_REPRODUCIBILITY_MANIFEST_20261207.json).

| Object | Expected bytes | Expected ETag |
|---|---:|---|
| observations.csv.gz | 13697505636 | `4539360677c8190d9aa12dbf6982ee72-27` |
| taxa.csv.gz | 40184871 | `0a6a162c57bb2f24ea4f00c76c20080d` |

[iNaturalist's public metadata documentation](https://github.com/inaturalist/inaturalist-open-data/blob/main/Metadata/README.md) describes mutable root objects, monthly dated archives and limited older retention. The exact dated candidate is metadata/inaturalist-open-data-20261027.tar.gz, inferred from that documented naming convention; its existence and member format have not been assumed.

The [preflight script](../../scripts/check_hwi_raw_snapshot.py) checks public HEAD metadata for the two root objects and dated candidate, and lists the 2026 archive prefix where access permits. No body downloads, no raw observation scan or personal record access. A match in ETag/length is only a precondition for subsequent SHA-256 authentication; a dated bundle requires inspection of member format and exact hashes. Missing access or a connection error is not proof of permanent source loss. A newer snapshot would be a different analysis and must not substitute for exact reproduction.

[Workflow](../../.github/workflows/tetsu-hwi-raw-snapshot.yml). Scientific replay is not claimed from metadata. The previously successful aggregate 537 and 396 model replays remain valid within their limited scope, regardless of raw source retrieval. Original source rights and long-term preservation require separate clearance.

## Metadata preflight — completed

[Run 47957154850](https://github.com/zuizui0223/tetsu/actions/runs/47957154850) verified public access to the 2026-10-27 dated metadata archive (36,704,646,167 bytes; ETag `c7001b0a7766bd93f9128f542edb0243-71`). Both individual root objects have been replaced by November 27 versions, with different sizes and ETags. The 2026 archive prefix listing included October and November snapshots. [Recorded metadata](HWI_RAW_SNAPSHOT_PREFLIGHT_20261208.json). The October archive is a promising source, not evidence of exact compressed-byte equivalence. Do not rescan newer root objects.

A bounded header-only range probe is now specified to identify whether the dated archive uses gzipped members or plain CSV members. It fetches no more than 1 MiB, inflates at most 256 KiB, validates the pinned archive ETag and length via If-Match and Content-Range, and publishes only TAR-header filenames, sizes and types. It never prints or stores observation rows, user information or file body data. If the leading member is a plain CSV, the compressed root-object SHA-256 cannot simply be verified against that member; no assumption about later members or recompression is allowed. Full archive/member identity and raw reproduction are separate open tasks.

## Bounded header inspection — completed

[Run 47957424207](https://github.com/zuizui0223/tetsu/actions/runs/47957424207) authenticated the range response for the dated bundle. The first regular member is `observations.csv` (33,573,892,556 uncompressed bytes), not `observations.csv.gz`. [Header receipt](HWI_RAW_BUNDLE_HEADER_20261208.json). This establishes that the original compressed root-file hashes cannot be directly compared to this member; it does not establish whether an identical gzip stream can be recovered elsewhere. No such claim will be made.

## Next verification: exact scientific aggregate reconstruction

[Manifest](HWI_RAW_AGGREGATE_RECONSTRUCTION_MANIFEST_20261208.json) and [workflow](../../.github/workflows/tetsu-hwi-raw-aggregate-reconstruction.yml) freeze the dated archive ETag/length, original trait CSV hash, five exact input/reference ZIPs and original helper revision. Stream the archive once; spool only candidate-cell, eligible-period coarse records temporarily until taxonomy is available. Skip unrelated members without extracting their contents. Use the original taxonomy and trait algorithms with an explicitly adapted plain-file reader and the actual plain-member hash, never the old compressed hash. Rebuild original observer split and all annual/HWI/joint guild aggregates on the fixed 1,645 candidate pairs, plus the held-back pooled historical period. Require the original observation row count, trait diagnostics, bird-record counts and exact equality of each full and guild aggregate. No model fitting, new threshold or source substitution. Upload only a count/hash receipt, never raw or spooled data. Archive stream may fail on network, time or disk limits; such failure is not source equivalence. Even a successful test verifies scientific aggregate reconstruction, not the original root gzip bytes or every ancillary analysis. The current workflow is prepared, not yet certified.
