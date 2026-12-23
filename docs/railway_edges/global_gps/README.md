# Worldwide bird GPS and mapped railway opportunity

**Verified final acquisition** · 2026-12-04. The catalogue snapshot contains 448 published Movebank data packages. Original file listings were screened for 191 packages. 259/259 acquisition candidates have a completed local archive (22.38 GB). DOI discovery independently searched 5,474 AVONET low-HWI scientific names. The 118 text matches are leads, including non-GPS methods and overlapping publications.

The accompanying species table contains 98 avian taxon labels and 255,736,514 distinct, coordinate-consistent study–bird–time positions. Across matched land samples we confirmed Africa, Antarctica, Asia, Europe, North America, Oceania, South America. A country's appearance is evidence of at least one real position. Offshore points and small countries can be missed by this diagnostic. GPS tracks, HWI coverage, positions near mapped railways and informative short displacements have different denominators.

## Low HWI (<21)

species|hwi|individuals|fixes|near_fixes|step_individuals|close_steps
---|---|---|---|---|---|---
Coragyps atratus|14.3|63|2292272|215515.0|21|12620.0
Bycanistes albotibialis|18.5|5|12710|0.0|0|0.0
Casuarius casuarius|0.1|7|8397|0.0|0|0.0
Cathartes melambrotus|16.5|5|72616|0.0|0|0.0
Ceratogymna atrata|17.5|13|43349|0.0|0|0.0
Gallirallus australis|5.6|39|17534|0.0|0|0.0
Ramphastos sulfuratus|14.8|4|137|0.0|0|0.0
Ramphastos swainsonii|11.9|2|63|0.0|0|0.0
Rhyticeros undulatus|14.8|1|4707|0.0|0|0.0
Spheniscus humboldti|4.4|21|421|0.0|0|0.0
Tockus deckeni|17.5|17|188992|0.0|0|0.0

Individuals are study-specific labels and are summed across studies. Named releases may overlap. Steps are consecutive fixes 5–300 seconds apart, both within 250 m of any mapped railway segment, separated by 50–1,000 m at a chord speed of 3–35 m/s. This is a shortlist for orientation analysis. Either endpoint may be near a different line. These counts measure opportunities, with no available-path comparison. Ground movements and slow or sparse GPS series can have zero qualifying steps. The species table also reports near-rail short intervals without the speed or distance filters. Flightless birds, released racing pigeons, seabirds and migratory tracks require separate biological interpretation.

## Flight direction near mapped railways

Across low-HWI sources we linked track labels from different studies when five different time stamps and five different positions matched exactly for the same species. Each linked series was deduplicated again. The black vulture contributed 12,254 eligible short movements from 18 linked tracks. For 11,194 movements both endpoints were within 250 m of the same rail feature nearest the midpoint and the tangent and alternatives were usable. Holding the midpoint and length constant, we rotated the axis in 5-degree increments, retaining directions whose two endpoints also satisfied that distance. We compared the observed cos(2 × angle to the local tangent) with its mean across the available angles. Equal-weighting the 18 track means gave −0.00006 (individual bootstrap 95% interval −0.0383 to +0.0361; eight positive tracks). The zero-centred estimate applies to this species and this local geometric comparison. The rotations do not adjust for habitat, individual home-range directionality or line operation, and movement over ground does not identify flight mode. See low_hwi_sources.csv for independent archive provenance, low_hwi_linked_tracks.csv for deduplication, and low_hwi_axis_by_track.csv for the animal-level values.

## Source and processing

* [Movebank Data Repository](https://www.movebank.org/cms/movebank-content/data-repository) → Data packages → ORIGINAL bitstreams → per-file MD5 and size → event-level GPS/GNSS sensor → coordinates, timestamp, individual and species. See file_inventory.csv for file URLs, DOI, licence and row counts, and movebank_catalog.csv for the screening denominator. Mixed packages include auxiliary channels. Study managers of live Movebank studies may restrict archive access.
* Independent supplements include Cameroon hornbills (10.6084/m9.figshare.25857385.v1, used endpoints derived from observed iSSA steps only), Australian cassowaries (10.4226/68/5701f934048ee and 10.4226/68/5701f94bed1c8), a New Zealand albatross (10.4226/68/5733faa628046) and New Zealand weka (10.6084/m9.figshare.9601265, four or more satellites). Supplementary counts are in the species/study tables. The Movebank file ledger covers Movebank only.
* Species names were matched exactly to AVONET using BirdLife, eBird and BirdTree tables in order. Additional confirmed avian taxa may lack a score. Known different species labels are not combined across taxonomic splits. [AVONET](https://doi.org/10.1111/ele.13898).
* After filtering, each exact species + study + bird + timestamp contributes at most one position. Conflicting coordinate pairs for one key are excluded. Repeated fixes within one individual are not independent replicates.
* 2,054,855 Overture rail segments were indexed using padded 6-degree UTM zones and 4-degree latitude bins. Polar and antimeridian exclusions are reported separately. The later map establishes proximity to a mapped railway, with no historical operating status, closure date or canopy assignment. A sequence of nearby fixes alone cannot distinguish rail following, crossing, attraction to food, or repeated territory use.
* Local working directory is work/world_bird_gps relative to the project workspace. Raw archives are kept locally under raw/, cleaned per-source GPS under clean/, and railway-proximity annotations under marked/. Location records and sensitive individual coordinates are excluded from the repository tables. Original owners retain their respective licence conditions.

## Additional occurrence archives

Three global GBIF metadata searches returned 291 distinct dataset keys. We retrieved 12 original Darwin Core archives from the publishers, including BirdMap, Serbian griffon vultures, Canadian gannets and Australian seabirds. gbif_archives.csv lists the downloaded file, licence, number of coordinates and within-day timestamps for each event or occurrence core. These records are outside the pooled counts above because some BirdMap tracks are also exchanged through Movebank and some datasets aggregate timestamps to whole days. [BirdMap archive](https://doi.org/10.15468/vnwmrx).

## Files

species.csv provides species-level coverage and AVONET traits. species_studies.csv provides the study-level denominator. land_evidence.csv records unique study, species and country combinations with confirmed proximity and step status. doi_candidates.csv lists cross-repository discovery leads. The replay_archives.py script downloads or verifies the exact inventory using the published URL, byte length and MD5. Example: python replay_archives.py PATH_TO_RAW --verify-only. The regional GPS shortlist does not estimate a population-wide effect of railways or a 200 km community-scale effect.
