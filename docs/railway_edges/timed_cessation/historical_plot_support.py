"""Compare public historical plot positions and dates with legal and operational rail events."""

import argparse
from collections import Counter, defaultdict
import csv
from datetime import datetime
import gzip
import hashlib
import io
import json
from pathlib import Path
import re
from zipfile import ZipFile

import numpy as np
from pyproj import Transformer
import shapely
from shapely.geometry import MultiLineString
from shapely.ops import transform
from shapely.strtree import STRtree
from host_larva_summary import axes
from historical_plot_sources import collect
from observations import HERE

URL = "https://services3.arcgis.com/6rJKAjBRDRSfjCzV/arcgis/rest/services/"
QUERY = "/FeatureServer/0/query?where=1%3D1&outFields=FID%2CDocket%2CFiled%2CApproved%2CCompleted%2CState%2CID%2CLength&returnGeometry=true&outSR=4326&orderByFields=FID+ASC&f=json"
SOURCES = {
    k: {"receipt": dict(url=URL + layer + QUERY, sha256=sha)}
    for k, layer, sha in [
        (
            "abandoned",
            "Abandoned_rail_lines",
            "e8eb0b33ba1f0be6c0f8176831f03648459b468891c83bc4699a85f8d734e73c",
        ),
        (
            "railbanked",
            "Railbanked_rail_lines",
            "8f9a7c70052fbcd60213bde0a872766c73dea56288337c6201ba47992b0eebc0",
        ),
    ]
}
TO_US = Transformer.from_crs(4326, 5070, always_xy=True)


def parsed(text):
    value = str(text or "").strip()
    if re.fullmatch(r"(18|19|20)\d{2}", value):
        return int(value), None
    for fmt in (
        "%m/%d/%Y",
        "%m-%d-%Y",
        "%Y-%m-%d",
        "%m/%d/%Y %H:%M:%S",
        "%B %d, %Y",
        "%b %d, %Y",
    ):
        try:
            d = datetime.strptime(value, fmt).date()
            return d.year, d
        except ValueError:
            pass
    return None, None


def events(cache):
    by = defaultdict(list)
    for kind in SOURCES:
        raw = json.loads((cache / (kind + ".json")).read_bytes())
        for f in raw["features"]:
            a = f["attributes"]
            key = re.sub(r"\s+", "", str(a["Docket"] or "")).upper()
            if not key:
                continue
            y, day = parsed(a["Completed"])
            for field in ("Filed", "Approved"):
                prior, when = parsed(a[field])
                if y and ((prior and prior > y) or (when and day and when > day)):
                    y = None
            by[key].append((kind, y, MultiLineString(f["geometry"]["paths"])))
    rows = []
    for key, rr in sorted(by.items()):
        ks = {k for k, y, g in rr}
        ys = {y for k, y, g in rr}
        if len(ks) != 1 or len(ys) != 1 or None in ys:
            continue
        rows.append((key, ks.pop(), ys.pop(), shapely.union_all([g for k, y, g in rr])))
    assert Counter(r[1] for r in rows) == {"abandoned": 423, "railbanked": 138}
    return rows


def get_plots(cache, archive):
    vege = []
    prog = set()
    count = None
    for path in sorted(cache.glob("vegbank_*.json.gz")):
        block = json.loads(gzip.decompress(path.read_bytes()))
        if count is None:
            count = block["count"]
        assert count == block["count"]
        for r in block["data"]:
            assert r["ob_code"] not in prog
            prog.add(r["ob_code"])
            if (
                r["latitude"] is not None
                and r["longitude"] is not None
                and -125 <= r["longitude"] <= -66
                and 24 <= r["latitude"] <= 50
                and re.fullmatch(r"\d{4}", str(r["year"]))
            ):
                vege.append(
                    (
                        r["ob_code"],
                        float(r["longitude"]),
                        float(r["latitude"]),
                        int(r["year"]),
                        r["pl_code"],
                    )
                )
    assert len(prog) == count
    # Fingerprint the fields used in the US spatial and temporal match.
    veg_hash = hashlib.sha256(
        json.dumps(sorted(vege), separators=(",", ":")).encode()
    ).hexdigest()
    spl = defaultdict(list)
    with ZipFile(archive) as z:
        name = next(n for n in z.namelist() if n.startswith("sPlotOpen_header"))
        content = z.read(name)
    table = csv.DictReader(io.StringIO(content.decode("utf-8-sig")), delimiter="\t")
    total = 0
    for r in table:
        total += 1
        date = r["Date_of_recording"]
        if not re.fullmatch(r"\d{4}(-\d\d-\d\d)?", date):
            continue
        try:
            xy = float(r["Longitude"]), float(r["Latitude"])
        except ValueError:
            continue
        lon, lat = xy
        region = (
            "US"
            if -125 <= lon <= -66 and 24 <= lat <= 50
            else "Japan"
            if 130 <= lon <= 146 and 32 <= lat <= 46
            else "Iberia"
            if -10 <= lon <= 5 and 35 <= lat <= 44
            else None
        )
        if region:
            spl[region].append((r["PlotObservationID"], *xy, int(date[:4]), None))
    return (
        vege,
        spl,
        dict(
            VegBank_observations=count,
            VegBank_dated_bbox_input_sha256=veg_hash,
            sPlot_observations=total,
            sPlot_header_sha256=hashlib.sha256(content).hexdigest(),
        ),
    )


def band(d):
    return "near" if d <= 120 else "background" if 240 <= d <= 480 else None


def us_candidates(plots, ev):
    lines = [transform(TO_US.transform, r[3]) for r in ev]
    tree = STRtree(lines)
    lon, lat = np.array([(r[1], r[2]) for r in plots]).T
    pts = shapely.points(*TO_US.transform(lon, lat))
    ixs, js = tree.query(pts, predicate="dwithin", distance=550)
    result = defaultdict(list)
    local = {}
    for i, j in zip(ixs, js):
        r = plots[i]
        zone = int((r[1] + 180) // 6) + 1
        if (j, zone) not in local:
            tf = Transformer.from_crs(4326, 32600 + zone, always_xy=True)
            local[j, zone] = (tf, transform(tf.transform, ev[j][3]))
        tf, line = local[j, zone]
        d = shapely.distance(shapely.Point(*tf.transform(r[1], r[2])), line)
        which = band(d)
        if which:
            key, kind, y, _ = ev[j]
            result[kind, key].append((which, r[3] - y, r[0], r[4]))
    return result


def summarize(groups):
    rows = sum(groups.values(), [])
    results = {
        "records_by_band": {
            b: len({r[2] for r in rows if r[0] == b}) for b in ("near", "background")
        }
    }
    for label, n in [("two_years", 2), ("any_year", 1000)]:
        counts = Counter()
        for key, all_rows in groups.items():
            period = defaultdict(list)
            for b, dt, obs, plot in all_rows:
                if 0 < abs(dt) <= n:
                    period[b, "before" if dt < 0 else "after"].append((obs, plot))
            for b in ("near", "background"):
                for phase in ("before", "after"):
                    if period[b, phase]:
                        counts[b + "_" + phase] += 1
                if all(period[b, p] for p in ("before", "after")):
                    counts[b + "_both"] += 1
                before = {plot for _, plot in period[b, "before"] if plot}
                after = {plot for _, plot in period[b, "after"] if plot}
                if before & after:
                    counts[b + "_same_plot_both"] += 1
            if all(
                period[b, phase]
                for b in ("near", "background")
                for phase in ("before", "after")
            ):
                counts["both_bands_both_periods"] += 1
        results[label] = {
            k: counts[k]
            for k in (
                "near_before",
                "near_after",
                "near_both",
                "near_same_plot_both",
                "background_before",
                "background_after",
                "background_both",
                "both_bands_both_periods",
            )
        }
    return results


def run(cache, archive):
    collect(cache, SOURCES)
    veg, spl, qa = get_plots(cache, archive)
    ev = events(cache)
    out = dict(source=qa, US={})
    combined = defaultdict(list)
    for name, rows in [("VegBank", veg), ("sPlotOpen", spl["US"])]:
        hits = us_candidates(rows, ev)
        for key, records in hits.items():
            combined[key].extend(
                (b, dt, name + "-" + ob, (name + "-" + plot if plot else None))
                for b, dt, ob, plot in records
            )
        out["US"][name] = dict(
            dated_geolocated_bbox_rows=len(rows),
            **{
                k: summarize({d: rs for (kind, d), rs in hits.items() if kind == k})
                for k in SOURCES
            },
        )
    out["cross_source_upper_bound"] = {
        k: summarize({d: rs for (kind, d), rs in combined.items() if kind == k})
        for k in SOURCES
    }
    out["actual_event_sPlotOpen"] = {}
    for route, axis in axes().items():
        rows = spl["Japan"] if route[:2] in ("JP", "SK") else spl["Iberia"]
        collected = []
        for obs, lon, lat, y, plot in rows:
            d = axis.tree.query(axis.tf.transform(lon, lat))[0]
            # Deliberately inclusive envelope for the approximate 100-m axial sampling.
            if d <= 530:
                collected.append((obs, y))
        yr = {"JP": 2019, "SK": 2018, "ES": 2021}[route[:2]]
        out["actual_event_sPlotOpen"][route] = dict(
            dated_bbox_rows=len(rows),
            within_530m_axis_points=len(collected),
            before_two_years=sum(yr - 2 <= y < yr for _, y in collected),
            after_two_years=sum(yr < y <= yr + 2 for _, y in collected),
        )
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("cache", type=Path)
    parser.add_argument("splot_zip", type=Path)
    a = parser.parse_args()
    (HERE / "historical_plot_support.json").write_text(
        json.dumps(run(a.cache, a.splot_zip), indent=2) + "\n", encoding="utf8"
    )
