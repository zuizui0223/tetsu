"""Construct connected surface rail geometries before consulting bird composition."""
import argparse
import json
from collections import defaultdict
from pathlib import Path

import pandas as pd
from shapely.geometry import MultiLineString, shape
from shapely.ops import linemerge


def merge_lines(segments):
    lines = []
    for (name, state), parts in sorted(segments.items()):
        joined = linemerge(MultiLineString(parts))
        components = list(joined.geoms) if joined.geom_type == "MultiLineString" else [joined]
        for i, line in enumerate(components):
            if line.length:
                route = name if name and name != "UNKNOWN" else f"unnamed_{state}_{i}"
                lines.append((route, state, line))
    return lines


def osm_railways(path):
    import osmium
    former = ("abandoned", "disused", "dismantled", "razed")
    keys = [s + ":railway" for s in former]
    rail = {"rail", "narrow_gauge"}
    parts = defaultdict(list)
    stream = osmium.FileProcessor(str(path)).with_locations().with_filter(osmium.filter.EntityFilter(osmium.osm.WAY))
    for way in stream.with_filter(osmium.filter.KeyFilter("railway", *keys)):
        t = way.tags
        tag = t.get("railway", "")
        if t.get("tunnel", "no") not in ("no", "false") or t.get("location") == "underground":
            continue
        if tag in rail:
            state = "active"
        elif any(t.get(k) in rail for k in keys) or tag in former:
            state = "former"
        else:
            continue
        if t.get("service") or t.get("usage") in ("tourism", "military", "test") or t.get("tourism") or t.get("preserved") == "yes":
            state = "unclassified"
        name = t.get("name") or t.get("abandoned:name") or t.get("disused:name") or ""
        xy = [(n.lon, n.lat) for n in way.nodes]
        if len(xy) >= 2:
            parts[name, state].append(xy)
    return merge_lines(parts)


def australia(folder):
    parts = defaultdict(list)
    for page in sorted(folder.glob("[0-9]*.json")):
        for f in json.loads(page.read_bytes()):
            p = f["properties"]
            if p["ground_relationship"] == "InTunnel":
                continue
            status = p["operational_status"]
            name = p["name"] or "UNKNOWN"
            if status == "Operational":
                state = "active"
            elif status in ("Abandoned", "Dismantled", "Closed", "Disused"):
                state = "former"
            else:
                state = "unclassified"
            # Restrict interpretations to features mapped before the bird study.
            dated = [str(p[k])[:4] for k in ("attribute_date", "feature_date") if p[k]]
            if not dated or max(dated) >= "2020":
                state = "unclassified"
            g = shape(f["geometry"])
            # Dated South Australia government history supersedes the national map on
            # the southern Eyre grain alignment. The distant gypsum line still runs.
            if name == "PORT LINCOLN - THEVENARD" and g.bounds[3] < -34.20 and g.bounds[0] > 135:
                state = "former"
            for line in (g.geoms if g.geom_type == "MultiLineString" else [g]):
                if line.length:
                    parts[name, state].append(line)
    return merge_lines(parts)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache", type=Path)
    a = p.parse_args()
    for key in ("tw20", "tw23", "au"):
        data = australia(a.cache/"rail_pages") if key == "au" else osm_railways(a.cache/(key+".pbf"))
        pd.to_pickle(data, a.cache/(key+"_tracks.pkl"))
        print(key, len(data), flush=True)
