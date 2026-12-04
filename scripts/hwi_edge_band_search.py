"""Expand railway pairs to all eligible survey cells, and search newly admitted forest-control visits."""

from concurrent.futures import ProcessPoolExecutor
import argparse, json
import pandas as pd
from forest_edge_rail_pairs import run
from forest_edge_triplets import calculate
from hwi_edge_band_sources import WORK, OLD, SOURCE


def rails(k):
    run(WORK, SOURCE, k, broad=True, shared_tiles=OLD)


def forest(k):
    frame = pd.read_pickle(WORK / (k + "_panel.pkl"))
    extra = []
    if k == "nz":
        geom = [
            g
            for y in ("200101", "250101")
            for _, _, g in pd.read_pickle(WORK / f"nz{y}_tracks.pkl")
        ]
        rail = (geom, 4326)
    elif k == "neon":
        from forest_edge_triplets import railway_map

        rail = railway_map(SOURCE, "us")
    else:
        rail = None
    if k.startswith("fr") or k == "us":
        for suff in ("", "_extra"):
            path = OLD / (k + suff + "_pairs_candidates.json")
            if path.exists():
                extra.extend(json.loads(path.read_bytes())["candidates"])
        if k == "us":
            prior = set(pd.read_pickle(OLD / "us_extra.pkl").eventID)
            # Recruit all visits in any grid-year with a new visit, including previously screened partners.
            changed = set(
                zip(
                    frame[~frame.eventID.isin(prior)].cell,
                    frame[~frame.eventID.isin(prior)].year,
                )
            )
            frame = frame[[v in changed for v in zip(frame.cell, frame.year)]]
        else:
            frame = frame[frame.year.eq(2019)]
    if k in ("au", "tw", "fi"):
        for suff in ("", "_extra"):
            extra.extend(
                json.loads((OLD / (k + suff + "_pairs_candidates.json")).read_bytes())[
                    "candidates"
                ]
            )
        frame = frame.iloc[0:0]
    if not frame.empty:
        calculate(
            WORK,
            SOURCE,
            k,
            pair_mode=True,
            survey_frame=frame,
            rail_map=rail,
            shared_tiles=OLD,
        )
        more = json.loads((WORK / (k + "_pairs_candidates.json")).read_bytes())[
            "candidates"
        ]
        extra.extend(more)
    merged = {tuple(sorted(r["events"])): r for r in extra}
    (WORK / (k + "_forest.json")).write_text(
        json.dumps(list(merged.values()), ensure_ascii=False), encoding="utf8"
    )
    print(k, len(merged), "distinct forest pairs", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode", choices=["rails", "forest"])
    p.add_argument("--workers", type=int, default=3)
    p.add_argument("regions", nargs="+")
    a = p.parse_args()
    with ProcessPoolExecutor(a.workers) as pool:
        list(pool.map(rails if a.mode == "rails" else forest, a.regions))
