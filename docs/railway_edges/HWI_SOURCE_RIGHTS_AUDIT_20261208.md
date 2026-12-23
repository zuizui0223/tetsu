# Source citation and reuse audit — 2026-12-08 JST

Input revision [548f8dd](https://github.com/zuizui0223/tetsu/commit/548f8dd4631f47079347e623e62d9eae4c771ba0). Review of official provider/publisher records; not a legal opinion, author approval, or public archive release.

## Source-specific rights and release boundary

| Source | Version or role | Provider terms confirmed or outstanding | Disposition |
|---|---|---|---|
| iNaturalist observation metadata | October 27 2026 dated TAR; original gzip hashes and reconstructed plain hashes are recorded | Image licenses vary; observation data have separate user licenses, default CC BY-NC but not uniform | hold |
| AVONET original and executed derivative | Original AVONET DOI 10.6084/m9.figshare.16586228.v7; actual derivative CSV at 34baf9b | Earlier audit reports CC BY 4.0 canonical data; direct archive/license record and derivative terms not reverified today | hold |
| WorldClim | v2.1 1970–2000, 10 arc-minute bioclimatic archive; original SHA-256 recorded | Provider permits academic/noncommercial use and article maps; redistribution and commercial use require prior permission | restricted |
| EarthEnv consensus land cover | Version 1; original tree consensus grid | CC BY-NC 4.0; beyond scope requires permission | restricted |
| GRIP4 | 2018 inventory; exact density and seven regional vector archives pinned | CC0 per repository description | attribution_candidate |
| GHSL | 2020 population and built-up surface grids | CC BY 4.0 with source acknowledgment, changes and relevant release/product citations | attribution_candidate |
| Overture transportation | Mapped November 2026 railway snapshot, release label in existing manifest | ODbL transportation theme; OSM and other provider attributions | conditional |
| ESA Biomass CCI | v7.0 2020 epoch, 10-km source product | Any-purpose use under product terms; acknowledge ESA CCI, Biomass CCI and providers; cite DOI; producer IPR retained | conditional |
| ESA WorldCover | 2021 v200, 10 m | CC BY 4.0 per public product documentation; retain project/modified Sentinel attribution | attribution_candidate |
| USGS BBS | 2026 release 1966–2025 | CC0 1.0; provider citation retained | attribution_candidate |
| EBCC Atlas | GBIF publisher record 2016; observations 1972–1995 | CC BY 4.0 on publisher metadata | attribution_candidate |
| STOC-EPS | 2019–2021 subset of publisher dataset | CC BY 4.0 on publisher metadata | attribution_candidate |
| Plant stature source | Beccari & Carmona 2024, Figshare 25600650 | Original paper confirms dataset DOI and upstream trait sources; exact dataset license not retrieved today | hold |
| OS-Prey V2 | Raptor diet and prey interactions, fixed Zenodo record | Paper metadata confirmed; exact data license not retrieved today | hold |
| Global plant–frugivore partners | Fricke & Svenning 2020, original commit 0ced631; additional dispersal trait source | Original paper confirmed; repository/data terms and constituent network attributions not fully verified | hold |
| Other ancillary sources | GPS, sPlotOpen, local surveys, plant floras, territoriality, butterfly traits, train counts, terrain and abandonment | Incomplete item-by-item rights audit; paper availability is not a grant for raw data | hold |

Full links, evidence scope, and required actions are in [machine-readable audit](HWI_SOURCE_RIGHTS_AUDIT_20261208.json). "attribution_candidate" means the provider's source policy supports conditional reuse, not that any mixed project artifact is cleared. The prior private backup remains owner-only. Do not transfer the 28 input ZIPs into a public deposit at this stage. The existing public repository is not treated as a universal license.

## Bibliographic improvements

Main reference list now explicitly includes Beccari & Carmona (plant size), Fick & Hijmans (WorldClim), Meijer et al. (GRIP4), Santoro & Cartus (ESA biomass v7), Tuanmu & Jetz (EarthEnv), and the official USGS BBS data release. Supplement adds the original predator-diet and frugivore-network papers and the WorldCover release, plus ESA biomass acknowledgment. Existing citation/DOI pairs for Baselga, Claramunt, Falcão Rodrigues, Kajzer-Bonk, Lipp, Mokross, Pease & Gilbert and Weeks were checked against publisher records or provider-linked bibliographic metadata. Plant source is confirmed by the [original article](https://doi.org/10.1038/s41467-024-53180-x). No claims of direct data reuse license were inferred from an open-access article. The original AVONET, Beccari Figshare and OS-Prey/Pease Zenodo terms could not all be independently retrieved in this session; retain their unresolved status. The ESA Biomass license PDF text was retrieved, but screenshot rendering was unavailable. Remaining original reference metadata (including Galera, several other existing references and ancillary exact dataset versions) requires final author-side verification; do not mark complete bibliography audit.

## Public deposit preparation (not executed)

Stage only original, author-approved code and documentation, provenance manifests/checksums, and reviewed non-identifying original summaries in a minimal release. Do not assign a repository-wide license, expose private storage locations, include the private backup or publish an indiscriminate Git snapshot. Source datasets should be referenced by DOI and version; obtain permission for restricted material where needed. Mixed environmental frames require explicit derivative-data review (especially WorldClim, EarthEnv and ODbL). Figures used in the manuscript remain subject to author review and required attribution.

The manuscript's original Results, tables and figure assets are preserved. No new biological analysis. Full road replay, original compressed gzip identity, ancillary rights/citations, final author declarations and a durable public DOI remain open. Private preservation is already verified.
