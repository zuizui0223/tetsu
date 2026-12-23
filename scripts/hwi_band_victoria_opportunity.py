"""Check the nearest matched along-direction observations against state rail geometry and visit lists."""

import json
from pathlib import Path
import pandas as pd
from pyproj import Transformer
from shapely.geometry import shape, LineString, box
from shapely.ops import transform, unary_union
from hwi_edge_band_sources import WORK, SOURCE, OLD
from analyze_hwi_edge_distance_bands import load
from match_forest_edge_surveys import incidence
from bird_first_direction import groups_and_aliases


def run():
    g, alias = groups_and_aliases(SOURCE / "bbs_replication/avonet_official.xlsx")
    f = pd.read_pickle(WORK / "au_panel.pkl").set_index("eventID")
    checks = load(
        Path(__file__).resolve().parents[1]
        / "docs/railway_edges/nonrail_forest_edge_map_check.json"
    )
    meta = next(x for x in checks if x["state"] == "Victoria")
    bounds = box(*map(float, meta["rail_query"].split(",")))
    tr = Transformer.from_crs(4326, 32755, always_xy=True)
    official = unary_union(
        [
            transform(tr.transform, shape(feat["geometry"]))
            for feat in load(OLD / "Victoria_2022_state_rail.json")["features"]
        ]
    )
    forest = {tuple(z["events"]): z for z in load(WORK / "au_forest.json")}
    rail = {tuple(z["events"]): z for z in load(WORK / "au_rail_pairs.json")["rows"]}
    out = []
    for v in load(WORK / "au_band_opportunities.json"):
        if v["cell"] != [157, 15] or v["direction"] != "along":
            continue
        a = forest[tuple(v["forest_events"])]
        b = rail[tuple(v["rail_events"])]
        support = unary_union([LineString(a[k]) for k in ("xy", "edge_lonlat")])
        assert bounds.covers(support.buffer(0.015))
        dist = transform(tr.transform, support).distance(official)
        out.append(
            dict(
                **v,
                state_rail_separation_m=round(dist, 1),
                state_rail_source=meta["state_rail_url"],
                forest_offsets_m=a["offset_m"],
                rail_offsets_m=b["offset_m"],
                forest_shared_union=incidence(a["events"], f, g, alias),
                rail_shared_union=incidence(b["events"], f, g, alias),
            )
        )
    (WORK / "au_opportunity_checked.json").write_text(
        json.dumps(out, ensure_ascii=False), encoding="utf8"
    )


if __name__ == "__main__":
    run()
