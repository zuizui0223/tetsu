"""Trace the calendar-year VegBank candidate to the Amador commercial-service embargo."""

import argparse
from pathlib import Path
import json
from email.utils import parsedate_to_datetime

from pyproj import Transformer
from shapely.geometry import Point
from shapely.ops import transform
from historical_plot_support import events
from historical_plot_sources import fetch
from host_larva_records import BASE, get
from observations import HERE

OBS = "https://api.vegbank.org/plot-observations/ob.136926"
TRANSCRIPT = "https://www.stb.gov/wp-content/uploads/Transcript-2005-02-23-g-1.pdf"
OWNER = "https://amcrr.org/amchistory"


def run(cache):
    _, _, legal, geom = next(r for r in events(cache) if r[0] == "AB512X;AB880X")
    detail = fetch(OBS).json()["data"][0]
    taxa = fetch(OBS + "/taxon-observations", {"limit": 100}).json()
    assert (
        taxa["count"] == len(taxa["data"]) == len({r["to_code"] for r in taxa["data"]})
    )
    assert all(r["ob_code"] == detail["ob_code"] for r in taxa["data"])
    tf = Transformer.from_crs(4326, 32610, always_xy=True)
    line = transform(tf.transform, geom)
    dist = Point(tf.transform(detail["longitude"], detail["latitude"])).distance(line)
    a, b, c, d = geom.bounds

    def get_period(years):
        p = dict(
            taxonKey=7707728,
            year=years,
            decimalLongitude=f"{a - 0.008},{c + 0.008}",
            decimalLatitude=f"{b - 0.006},{d + 0.006}",
            hasGeospatialIssue="false",
            limit=200,
        )
        data = get(BASE + "/occurrence/search", p)
        assert data["endOfRecords"] and len(data["results"]) == data["count"]
        rows = [
            r
            for r in data["results"]
            if r.get("occurrenceStatus") not in ("ABSENT", "NOT_DETECTED")
        ]
        distances = [
            Point(tf.transform(r["decimalLongitude"], r["decimalLatitude"])).distance(
                line
            )
            for r in rows
        ]
        near = [r for r, x in zip(rows, distances) if x <= 120]
        return dict(
            present_bbox=len(rows),
            near=len(near),
            near_coordinate_pairs=len(
                {(r["decimalLongitude"], r["decimalLatitude"]) for r in near}
            ),
            background=sum(240 <= x <= 480 for x in distances),
        )

    return dict(
        docket="AB512X;AB880X",
        legal_completion_year=legal,
        commercial_embargo="2004-06",
        operational_source=TRANSCRIPT,
        later_track_use_source=OWNER,
        plot_source=OBS,
        plot_date=parsedate_to_datetime(detail["obs_start_date"]).date().isoformat(),
        plot_area_m2=detail["taxon_observation_area"],
        published_point_to_line_m=round(dist, 1),
        location_accuracy=detail["location_accuracy"],
        recorded_herb_layer_height=detail["field_ht"],
        taxon_entries=taxa["count"],
        author_binomials=sum(
            len(r["author_plant_name"].split()) == 2 for r in taxa["data"]
        ),
        gbif_all_datasets={
            y: get_period(y) for y in ("2002,2003", "2005,2006", "2007,2008")
        },
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cache", type=Path)
    args = ap.parse_args()
    (HERE / "amador_plant_plot.json").write_text(
        json.dumps(run(args.cache), indent=2) + "\n", encoding="utf8"
    )
