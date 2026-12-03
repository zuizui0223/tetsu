# Historical Canadian railway measurement-scale and map-concordance diagnostic

## Motivation and interpretation
The verified 1990–2020 analysis measures 120 m radius disk composition, not vegetation on a narrow former right-of-way. Its mean effects do not establish absence of local recovery. Historical GIS was derived from a proprietary ESRI base; its positional accuracy for abandoned alignments is unverified. Source https://doi.org/10.5683/SP2/UCCFVQ. The existing 12-group matched historical-modern control design failed the frozen 25-group gate; do not relax it or infer a causal operation effect.

## Exact idealized geometry sensitivity (calculated)
For an infinite straight strip of width w centered at perpendicular offset d from the center of a disk of radius R, the area fraction is (F(b)-F(a))/(pi R^2), where F(x)=x sqrt(R^2-x^2)+R^2 asin(x/R), a=max(-R,d-w/2), b=min(R,d+w/2); zero if b<=a. The following values were computed in Python using R=120 m, units percent of disk area.

| Width m | d=0 | d=30 | d=60 | d=90 | d=120 | d=150 |
|---:|---:|---:|---:|---:|---:|---:|
|10|5.3036|5.1350|4.5920|3.5037|0.5073|0|
|20|10.5980|10.2599|9.1698|6.9749|1.4257|0|
|40|21.1220|20.4379|18.2240|13.6675|3.9802|0|
|60|31.4962|30.4499|27.0372|19.5501|7.2147|0|

These are hypothetical continuous-area fractions, not measured railway widths, errors, raster classification, or recovery rates. A localized class shift is multiplied by this footprint fraction under a perfectly measured disk if its background stays unchanged; actual classification and other changes may further alter the signal. No tuning to prior outcomes.

## New geometry preflight
Run [47209968788](https://github.com/zuizui0223/tetsu/actions/runs/47209968788), frozen script scripts/audit_canada_historical_map_concordance.py. Exact source document, historical archive and 54-case geometry selection replay; all 10,207 original historical control candidates before modern 80 m matching. Complete frozen 2,054,855-row modern rail scan. Distances 10,20,30,50,80,120,250,500,1000 m; >1000m censored. Replicate previous 315 points within 80m and 154 after competing-status exclusion; do not select analysis thresholds from outcomes. For nearest modern normal candidate within 250m, local 100m chord parallelism <=15 degrees and reciprocal nearest historical geometry are diagnostic only. Separate all-three-site inactive trace support among 54 fixed historical groups. Neither map concordance nor parallelism proves actual route identity or positional error; true removal, rerouting, missing records and displacement cannot be separated. No imagery or ecological outcomes measured in this job. Synthetic test passed; empirical outputs not yet assessed when this note was written.

## Independent higher-resolution source plan
Official Natural Resources Canada NRWN (https://open.canada.ca/data/en/dataset/ac26807e-a1e8-49fa-87bf-451175a859b8), track-segment geometry and operator/classification attributes, Open Government Licence – Canada. Official data directory https://ftp.maps.canada.ca/pub/nrcan_rncan/vector/geobase_nrwn_rfn/. Catalog metadata audit included in new job; no NRWN geometry yet retrieved. Use independent source to assess geometry concordance, not proof of continuous operation. ESA WorldCover 2021 v200 10 m can provide a contemporary footprint only if location support is adequate (https://esa-worldcover.org/en/data-access; DOI 10.5281/zenodo.7254221). 2020 and 2021 algorithms differ; do not treat their difference as a temporal recovery estimate, or interpret 2021 as historical recovery. Preserve the existing 30 m temporal nulls and failed control gate. Main unchanged.
