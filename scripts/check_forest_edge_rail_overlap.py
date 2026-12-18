"""Search all mapped rail statuses around surveys in the two years and cells supporting forest controls."""

import json
from collections import Counter
from pathlib import Path
import pandas as pd
import numpy as np
from shapely.geometry import box
from bird_first_direction import make_indices, subset
from hwi_transfer_frames import project_sites
from forest_edge_pair_geometry import pairs


def main(work, src, out):
    rail = make_indices(src / "birdfirst", "au")[0]
    report = []
    for scope in ("panel", "extra"):
        data = json.loads((work / f"prelim_{scope}.json").read_bytes())["au"]["rows"]
        frame = pd.read_pickle(work / f"au_{scope}.pkl")
        for r in data:
            if r["status"] != "forest_edge":
                continue
            cell = tuple(r["cell"])
            y = r["year"]
            f = frame[
                frame.cell.map(lambda k: k == cell) & frame.year.eq(y)
            ].reset_index(drop=True)
            epsg = 32700 + int((f.lon.mean() + 180) // 6) + 1
            sites = project_sites(f, epsg)
            geom = subset(
                rail,
                box(
                    f.lon.min() - 0.04,
                    f.lat.min() - 0.04,
                    f.lon.max() + 0.04,
                    f.lat.max() + 0.04,
                ),
                epsg,
            )
            rows = pairs(sites, geom, geom) if len(geom[0]) else []
            from datetime import date

            dates = [
                date.fromisoformat(v).toordinal()
                for g in r["geometry"].values()
                for v in g["dates"]
            ]
            within = [
                v
                for v in rows
                if max(
                    dates
                    + [
                        date.fromisoformat(sites.at[v[k], "date"]).toordinal()
                        for k in ("i", "j")
                    ]
                )
                - min(
                    dates
                    + [
                        date.fromisoformat(sites.at[v[k], "date"]).toordinal()
                        for k in ("i", "j")
                    ]
                )
                <= 7
            ]

            def tab(rows):
                return dict(Counter(f"{v['status']}/{v['direction']}" for v in rows))

            gates = {}
            if scope == "panel":
                candidates = json.loads((work / "au_rail_pairs.json").read_bytes())[
                    "rows"
                ]
                for direct, control in r["geometry"].items():
                    tally = Counter()
                    for v in candidates:
                        if (
                            v["cell"] != r["cell"]
                            or v["year"] != y
                            or v["direction"] != direct
                        ):
                            continue
                        days = dates + [
                            date.fromisoformat(k).toordinal() for k in v["dates"]
                        ]
                        if max(days) - min(days) > 7:
                            continue
                        tally["week"] += 1
                        if (
                            max(v["distance_m"], control["distance_m"])
                            / min(v["distance_m"], control["distance_m"])
                            > 1.25
                        ):
                            continue
                        tally["length"] += 1
                        cov = [
                            np.abs(
                                np.array(control["cover"]) - np.array(v["cover"])[ix]
                            ).max()
                            for ix in ([0, 1], [1, 0])
                        ]
                        if min(cov) <= 0.25:
                            tally["length_and_cover"] += 1
                        orders = [
                            ix
                            for ix in ([0, 1], [1, 0])
                            if np.abs(
                                np.array(control["offset_m"])
                                - np.array(v["offset_m"])[ix]
                            ).max()
                            <= 250
                        ]
                        if not orders:
                            continue
                        tally["length_and_offset"] += 1
                        if any(
                            np.abs(
                                np.array(control["cover"]) - np.array(v["cover"])[ix]
                            ).max()
                            <= 0.25
                            for ix in orders
                        ):
                            tally["length_offset_and_cover"] += 1
                    gates[direct] = {
                        k: tally[k]
                        for k in [
                            "week",
                            "length",
                            "length_and_cover",
                            "length_and_offset",
                            "length_offset_and_cover",
                        ]
                    }
            report.append(
                dict(
                    forest_to_rail_filters=gates,
                    cell=cell,
                    year=y,
                    scope=scope,
                    visits=len(f),
                    raw_rail_geometry=tab(rows),
                    within_seven_days_of_control=tab(within),
                    route_directions=[
                        (
                            v["route"],
                            v["status"],
                            v["direction"],
                            [sites.at[v[k], "eventID"] for k in ("i", "j")],
                        )
                        for v in within
                    ],
                )
            )
    out.write_text(
        json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf8"
    )
    print(report)


if __name__ == "__main__":
    main(
        Path("../forest_edge_hwi"),
        Path(".."),
        Path("docs/railway_edges/nonrail_forest_edge_rail_overlap.json"),
    )
