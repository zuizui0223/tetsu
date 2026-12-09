"""Prepare survey frames and dated land-cover tiles for the nonrail edge comparison."""

from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import argparse, json, os
import pandas as pd
import requests
from hwi_directional_sources import GRID, sha
from hwi_transfer_frames import france_visits, europe_visits
from bird_first_direction import visit_frame

DOC = Path(__file__).resolve().parents[1] / "docs" / "railway_edges"
RAIL = dict(
    fr_early="hwi_transfer_fr_early",
    fr_late="hwi_transfer_fr",
    fi="hwi_transfer_fi",
    tw="bird_first_tw_directions",
    au="bird_first_au_directions",
)
ARMS = {"active", "open_former", "closed_former"}


def rail_rows(region):
    rows = json.loads((DOC / (RAIL[region] + ".json")).read_bytes())["rows"]
    return [
        r
        for r in rows
        if r["status"] in ARMS
        and (region != "au" or r["protocol"] == "5 minute point search")
    ]


def frames(work, src, region):
    if region.startswith("fr"):
        if (
            sha(src / "europe_atlas/stoc.zip")
            != "85ede3c89c94a6cda93b86517480d2b98fd8eb796f5e8b9f881993b62023bbf4"
        ):
            raise ValueError("STOC source")
        f, _ = france_visits(src / "europe_atlas/stoc.zip", early=region == "fr_early")
    elif region == "fi":
        f, _ = europe_visits(src / "directional_hwi/transfer/fin_species.zip")
        f = f[f.complete].copy()
    else:
        _, designs = visit_frame(src / "birdfirst", region)
        f = dict(designs)[
            "same_team" if region == "tw" else "single_observer_effort"
        ].copy()
        if region == "au":
            f = f[f.protocol.eq("5 minute point search")].copy()
    return f


def prepare(work, src):
    work.mkdir(parents=True, exist_ok=True)
    months = set()
    summary = {}
    for key in RAIL:
        fp = work / (key + ".pkl")
        if not fp.exists():
            frames(work, src, key).to_pickle(fp)
        f = pd.read_pickle(fp)
        if key == "fi":
            f = f[f.complete].copy()
        a, b = GRID.transform(f.lon.to_numpy(), f.lat.to_numpy())
        f["cell"] = list(
            zip(
                ((a + 17400000) // 200000).astype(int),
                ((b + 7400000) // 200000).astype(int),
            )
        )
        use = {(tuple(row["cell"]), row["year"]) for row in rail_rows(key)}
        if key == "au":
            use.add(((157, 14), 2024))
        f = f[[k in use for k in zip(f.cell, f.year)]].copy().reset_index(drop=True)
        f["band"] = ["CDEFGHJKLMNPQRSTUVWX"[int((lat + 80) // 8)] for lat in f.lat]
        f["zone"] = ((f.lon + 180) // 6).astype(int) + 1
        f["tile"] = [f"{z:02}{b}_{y}" for z, b, y in zip(f.zone, f.band, f.year)]
        f["doy"] = pd.to_datetime(f.date).dt.dayofyear
        f.to_pickle(work / (key + "_panel.pkl"))
        keys = set(f.tile)
        months.update(keys)
        summary[key] = dict(visits=len(f), cells_years=len(use), tiles=sorted(keys))
    (work / "panels.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary), flush=True)
    return months


def fetch(args):
    name, work = args
    import time

    url = f"https://io-10m-annual-lulc.s3.amazonaws.com/{name}.tif"
    dst = work / (name + ".tif")
    meta = work / (name + ".json")
    for attempt in range(4):
        try:
            head = requests.head(url, timeout=60)
            head.raise_for_status()
            size = int(head.headers["Content-Length"])
            etag = head.headers["ETag"]
            entry = dict(url=url, etag=etag, bytes=size)
            if not (
                dst.exists()
                and dst.stat().st_size == size
                and meta.exists()
                and json.loads(meta.read_bytes()) == entry
            ):
                temp = dst.with_suffix(".part")
                with (
                    requests.get(
                        url, headers={"If-Match": etag}, stream=True, timeout=(30, 120)
                    ) as r,
                    temp.open("wb") as o,
                ):
                    r.raise_for_status()
                    if r.headers["ETag"] != etag:
                        raise ValueError(name)
                    for chunk in r.iter_content(2**20):
                        o.write(chunk)
                if temp.stat().st_size != size:
                    raise ValueError(name)
                os.replace(temp, dst)
                meta.write_text(json.dumps(entry))
            print(name, size, flush=True)
            return
        except (OSError, requests.RequestException, ValueError):
            if attempt == 3:
                raise
            time.sleep(2**attempt)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work", type=Path, default=Path("../forest_edge_hwi"))
    p.add_argument("--src", type=Path, default=Path(".."))
    a = p.parse_args()
    names = prepare(a.work, a.src)
    (a.work / "tiles").mkdir(exist_ok=True)
    with ThreadPoolExecutor(max_workers=6) as pool:
        list(pool.map(fetch, [(n, a.work / "tiles") for n in sorted(names)]))
