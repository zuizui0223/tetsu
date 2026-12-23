"""Verify the published survey archives behind the saved, protocol-specific visit frames."""

import argparse
import json
import os
from pathlib import Path

import pandas as pd
from bird_first_sources import australia, taiwan, nps
from hwi_directional_sources import sha


def replay(cache, source, regions):
    inputs = json.loads(
        (
            Path(__file__).resolve().parents[1]
            / "docs/railway_edges/bird_first_inputs.json"
        ).read_bytes()
    )
    cache.mkdir(parents=True, exist_ok=True)
    for name, fn, abbr in [
        ("taiwan.zip", taiwan, "tw"),
        ("birdata.zip", australia, "au"),
        ("nps.csv", nps, "us"),
    ]:
        if abbr not in regions:
            continue
        target = cache / name
        if not target.exists():
            os.link(source / name, target)
        assert sha(target) == inputs[name]["sha256"]
        fn(cache)
        filename = abbr + "_events.pkl"
        regenerated = (
            pd.read_pickle(cache / filename)
            .sort_values("eventID")
            .reset_index(drop=True)
        )
        reference = (
            pd.read_pickle(source / filename)
            .sort_values("eventID")
            .reset_index(drop=True)
        )
        assert regenerated.eventID.is_unique
        pd.testing.assert_frame_equal(regenerated, reference)
        print(abbr, len(reference), "visits reproduced", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("regions", nargs="+", choices=["au", "tw", "us"])
    p.add_argument("--cache", type=Path, default=Path("../forest_edge_hwi/raw_replay"))
    p.add_argument("--source", type=Path, default=Path("../birdfirst"))
    a = p.parse_args()
    replay(a.cache, a.source, a.regions)
