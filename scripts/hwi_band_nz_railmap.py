"""Read rail ways and only their nodes from two version-pinned national OSM snapshots."""

from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import json, sys
import pandas as pd
import requests
from shapely.geometry import MultiLineString
from shapely.ops import linemerge
from hwi_edge_band_sources import WORK, SOURCE


def extract(tag):
    sys.path.insert(0, str(SOURCE / "directional_hwi/transfer/pylib"))
    import osmium

    base = "https://download.geofabrik.de/australia-oceania/new-zealand"
    url = f"{base}/new-zealand-{tag}.osm.pbf"
    head = requests.head(url, allow_redirects=True, timeout=40)
    head.raise_for_status()
    size = int(head.headers["Content-Length"])
    etag = head.headers["ETag"]
    from hwi_directional_sources import sha

    out_file = WORK / f"nz{tag}_tracks.pkl"
    meta_file = WORK / f"nz{tag}_source.json"
    if out_file.exists() and meta_file.exists():
        meta = json.loads(meta_file.read_bytes())
        if meta.get("etag") == etag and meta.get("tracks_sha256") == sha(out_file):
            print(tag, "verified, already extracted", flush=True)
            return
    path = WORK / f"nz{tag}.pbf"
    part = path.with_suffix(".part")
    if not path.exists():
        import time

        state = WORK / f"nz{tag}_ranges.json"
        log = WORK / f"nz{tag}_done.txt"
        continuing = state.exists() and part.exists()
        if continuing:
            old = json.loads(state.read_bytes())
            assert old["etag"] == etag
            prefix = old["prefix"]
        else:
            prefix = part.stat().st_size if part.exists() else 0
            state.write_text(
                json.dumps(dict(etag=etag, prefix=prefix)), encoding="utf8"
            )
        stride = 512 * 1024
        finished = (
            set(map(int, log.read_text().splitlines()))
            if continuing and log.exists()
            else set()
        )

        def piece(lo):
            hi = min(lo + stride, size) - 1
            for trial in range(8):
                try:
                    h = requests.get(
                        url,
                        headers={"Range": f"bytes={lo}-{hi}", "If-Match": etag},
                        timeout=(15, 35),
                    )
                    h.raise_for_status()
                    if (
                        h.headers["ETag"] != etag
                        or h.headers["Content-Range"] != f"bytes {lo}-{hi}/{size}"
                        or len(h.content) != hi - lo + 1
                    ):
                        raise IOError("Wrong source range")
                    return lo, h.content
                except (OSError, requests.RequestException):
                    if trial == 7:
                        raise
                    time.sleep(min(8, trial + 1))

        with (
            part.open("r+b" if part.exists() else "w+b") as w,
            log.open("a" if continuing else "w") as record,
        ):
            from concurrent.futures import as_completed

            with ThreadPoolExecutor(6) as ex:
                futures = [
                    ex.submit(piece, i)
                    for i in range(prefix, size, stride)
                    if i not in finished
                ]
                for future in as_completed(futures):
                    off, buf = future.result()
                    w.seek(off)
                    w.write(buf)
                    w.flush()
                    record.write(str(off) + "\n")
                    record.flush()
        assert part.stat().st_size == size
        part.replace(path)
    assert path.stat().st_size == size
    from hwi_directional_sources import sha

    buffer = str(path)
    rows = []
    need = set()
    keys = (
        "abandoned:railway",
        "disused:railway",
        "razed:railway",
        "dismantled:railway",
    )
    proc = osmium.FileProcessor(buffer, entities=osmium.osm.WAY).with_filter(
        osmium.filter.KeyFilter("railway", *keys)
    )
    for w in proc:
        typ = w.tags.get("railway", "")
        if (
            w.tags.get("tunnel", "no") not in ("no", "false")
            or w.tags.get("location") == "underground"
        ):
            continue
        if typ in ("rail", "narrow_gauge"):
            status = "active"
        elif typ in ("disused", "abandoned", "razed", "dismantled") or any(
            w.tags.get(k) in ("rail", "narrow_gauge", "light_rail") for k in keys
        ):
            status = "former"
        elif typ in (
            "light_rail",
            "tram",
            "construction",
            "preserved",
            "miniature",
            "subway",
        ):
            status = "unclassified"
        else:
            continue
        refs = [n.ref for n in w.nodes]
        if len(refs) < 2:
            continue
        rows.append(
            (w.tags.get("name", "") or w.tags.get("ref", "") or "unnamed", status, refs)
        )
        need.update(refs)
    nodes = {
        n.id: (n.location.lon, n.location.lat)
        for n in osmium.FileProcessor(buffer, entities=osmium.osm.NODE).with_filter(
            osmium.filter.IdFilter(need)
        )
        if n.location.valid()
    }
    grouped = defaultdict(list)
    for name, st, refs in rows:
        if all(k in nodes for k in refs):
            grouped[name, st].append([nodes[k] for k in refs])
    out = []
    for (name, st), geoms in sorted(grouped.items()):
        merged = linemerge(MultiLineString(geoms))
        out.extend(
            (name, st, g) for g in getattr(merged, "geoms", [merged]) if g.length
        )
    pd.to_pickle(out, WORK / f"nz{tag}_tracks.pkl")
    (WORK / f"nz{tag}_source.json").write_text(
        json.dumps(
            dict(
                url=url,
                sha256=sha(path),
                tracks_sha256=sha(out_file),
                bytes=size,
                etag=etag,
                ways=len(rows),
                missing_referenced_nodes=len(need - nodes.keys()),
                segments=len(out),
            )
        )
    )
    print(tag, len(out), "rail geometries", flush=True)


if __name__ == "__main__":
    for d in sys.argv[1:] or ["200101", "250101"]:
        extract(d)
