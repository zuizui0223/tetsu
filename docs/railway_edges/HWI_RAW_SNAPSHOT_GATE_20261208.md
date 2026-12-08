# Exact raw observation source: availability gate | 2026-12-08 JST

The executed main analysis used the October 27, 2026 iNaturalist Open Data photo-linked metadata objects, not a GBIF download. Their expected identities are recorded in [the existing manifest](HWI_REPRODUCIBILITY_MANIFEST_20261207.json).

| Object | Expected bytes | Expected ETag |
|---|---:|---|
| observations.csv.gz | 13697505636 | `4539360677c8190d9aa12dbf6982ee72-27` |
| taxa.csv.gz | 40184871 | `0a6a162c57bb2f24ea4f00c76c20080d` |

[iNaturalist's public metadata documentation](https://github.com/inaturalist/inaturalist-open-data/blob/main/Metadata/README.md) describes mutable root objects, monthly dated archives and limited older retention. The exact dated candidate is metadata/inaturalist-open-data-20261027.tar.gz, inferred from that documented naming convention; its existence and member format have not been assumed.

The [preflight script](../../scripts/check_hwi_raw_snapshot.py) checks public HEAD metadata for the two root objects and dated candidate, and lists the 2026 archive prefix where access permits. No body downloads, no raw observation scan or personal record access. A match in ETag/length is only a precondition for subsequent SHA-256 authentication; a dated bundle requires inspection of member format and exact hashes. Missing access or a connection error is not proof of permanent source loss. A newer snapshot would be a different analysis and must not substitute for exact reproduction.

[Workflow](../../.github/workflows/tetsu-hwi-raw-snapshot.yml). Scientific replay is not claimed from metadata. The previously successful aggregate 537 and 396 model replays remain valid within their limited scope, regardless of raw source retrieval. Original source rights and long-term preservation require separate clearance.
