"""Repeat the vulture rail comparisons on reaches with mapped forest openings."""
import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from pyproj import Transformer

from analyze_savannah_vulture_rail import (
    DOCS, GPS, SPECIES, all_bouts, checksum, movement_steps, railway_reaches, summarize,
)

sys.path.insert(0, str(DOCS / "canopy_world"))
import land


TILE = "https://data.source.coop/portolan-mirrors/glc-fcs30d/glc_fcs30d/2013/W85-W90/2013-W85N35/2013-W85N35.tif"
INV = Transformer.from_crs(32617, 4326, always_xy=True)


def habitat(reaches, work):
    rows = []
    for reach, geo in enumerate(reaches):
        line = geo["rail"][0]
        n = math.ceil(line.length / 100)
        for k in range(n):
            d = (k + 0.5) * line.length / n
            c = line.interpolate(d)
            a = line.interpolate(d - 20)
            b = line.interpolate(d + 20)
            dx, dy = b.x - a.x, b.y - a.y
            span = np.hypot(dx, dy)
            points = []
            for offset in (0, -150, 150):
                lon, lat = INV.transform(c.x - dy * offset / span, c.y + dx * offset / span)
                if not (-85 <= lon < -80 and 30 < lat <= 35):
                    raise ValueError("Unexpected land-cover tile")
                points.append((round(lon, 7), round(lat, 7)))
            rows.append((reach, points))
    land.CACHE = work
    (work / "pixels").mkdir(exist_ok=True)
    _, pixels = land.sample_job((TILE, [p for _, pts in rows for p in pts]))
    counts = pd.DataFrame(0, index=range(len(reaches)), columns=["sections", "complete", "forest_both", "forest_open"])
    for reach, pts in rows:
        center, left, right = [pixels[p] for p in pts]
        counts.loc[reach, "sections"] += 1
        if any(p in (0, 250, 255, -1) for p in (center, left, right)):
            continue
        both = left in land.FOREST and right in land.FOREST
        counts.loc[reach, ["complete", "forest_both", "forest_open"]] += [
            1, int(both), int(both and (center in land.OPEN or center == 190)),
        ]
    eligible = counts.index[(counts.complete == counts.sections) & (counts.forest_open / counts.sections >= 0.25)]
    return set(eligible), {
        "transects_by_type": counts.sum().to_dict(), "eligible_reaches": int(len(eligible)),
        "reaches_with_any_opening": int(counts.forest_open.gt(0).sum()),
        "eligible_rail_km": sum(reaches[k]["rail"][0].length for k in eligible) / 1000,
        "eligible_reach_transects_by_type": counts.loc[eligible].sum().to_dict(),
    }


def main(work):
    if checksum(work / GPS, "md5") != "cc655eda8daca9ddd8c583ef87b44268":
        raise ValueError("Unexpected GPS data file")
    reaches, _ = railway_reaches(work)
    eligible, details = habitat(reaches, work)
    out = dict(year=2013, tile=TILE, geometry=details, species={})
    required = ["location-long", "location-lat", "timestamp", "individual-local-identifier", "tag-local-identifier",
                "visible", "manually-marked-outlier", "sensor-type", "individual-taxon-canonical-name",
                "gps:hdop", "gps:satellite-count"]
    source = pd.read_csv(work / GPS, usecols=required, low_memory=False)
    for species in SPECIES:
        steps, _ = movement_steps(source[source["individual-taxon-canonical-name"].eq(species)])
        # Keep each bout assigned to its nearest reach in the complete network.
        b = all_bouts(steps, reaches)
        b = b[b.reach.isin(eligible)]
        out["species"][species] = {metric: summarize(b, metric)[0] for metric in ("alignment", "crossing")}
    (DOCS / "low_hwi_savannah_forest.json").write_text(json.dumps(out, indent=2, allow_nan=False), encoding="utf8")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    main(p.parse_args().work)
