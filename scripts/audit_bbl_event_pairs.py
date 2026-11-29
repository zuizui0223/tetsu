#!/usr/bin/env python3
"""Count observed BBL banding–recapture displacements in the frozen rail grid.

The documented 2023 Dryad deposit contains species-group files from the NABBP
release, one event per row. This diagnostic reports counts within the supplied
groups and observation window. Recorded endpoints cannot identify the route.
"""
import argparse
import csv
import datetime as dt
import functools
import hashlib
import io
import json
import pathlib
import re
import sqlite3
import tempfile
import zipfile
from collections import Counter, defaultdict

from bbl_species_crosswalk import species_number
from pyproj import Transformer
from scan_fullworld_2025_iNat_plant_macro_grid_v369 import source_coarse_cell

WIDTH = 200_000
TRANSFORM = Transformer.from_crs(4326, 6933, always_xy=True)
START = dt.date(2018, 1, 1).toordinal()
END = dt.date(2025, 12, 31).toordinal()
REQUIRED = ("BAND", "ORIGINAL_BAND", "EVENT_TYPE", "EVENT_DATE", "EVENT_DAY",
            "EVENT_MONTH", "EVENT_YEAR", "SPECIES_ID", "LAT_DD", "LON_DD",
            "COORD_PREC", "HOW_OBTAINED", "RECORD_SOURCE")
GROUP_FILE = re.compile(r"NABBP_(\d{4})_grp_(\d+)\.csv", re.I)
INDIVIDUAL = re.compile(r"[0-9A-Za-z]{12}")
FROZEN_AVONET = "a8f0e0c889a05485f306029433cd45068836324e2bc6cf5b1ed8e34417f3d5fe"
STATUSES = ("active_only", "inactive_only", "both", "neither")


@functools.lru_cache(maxsize=60_000)
def event_day(value, day, month, year):
    try:
        m, d, y = map(int, value.strip().split("/"))
        if (int(year), int(month), int(day)) != (y, m, d):
            return None
        return dt.date(y, m, d).toordinal()
    except (ValueError, TypeError):
        return None


@functools.lru_cache(maxsize=120_000)
def grid_cell(lon, lat, precision):
    try:
        x, y, code = float(lon), float(lat), float(precision)
    except (TypeError, ValueError):
        return None
    if not (-180 <= x <= 180 and -90 <= y <= 90 and code in (0, 1, 10)):
        return None
    # EPSG:6933 has separable, monotone x and y. Check the whole reported
    # precision rectangle, including both extremes on each axis.
    half = code / 120
    a = source_coarse_cell(x-half, y-half, TRANSFORM, WIDTH)
    b = source_coarse_cell(x+half, y+half, TRANSFORM, WIDTH)
    return a if a == b else None


def member_list(archives):
    found = {}
    years = set()
    for archive in archives:
        with zipfile.ZipFile(archive) as z:
            for item in z.infolist():
                key = pathlib.PurePosixPath(item.filename)
                if item.is_dir() or '__MACOSX' in key.parts or key.name.startswith('._'):
                    continue
                if key.suffix.lower() != ".csv":
                    continue
                match = GROUP_FILE.fullmatch(key.name)
                if not match:
                    raise ValueError("unexpected CSV member in raw event archive: " + key.name)
                year, group = map(int, match.groups())
                if group in found:
                    raise ValueError(f"duplicate species group {group}")
                years.add(year)
                found[group] = (archive, item.filename)
    if len(years) != 1 or not found:
        raise ValueError("expected group CSV files from one NABBP release")
    return years.pop(), found


def scan(members, visit):
    for group, (archive, name) in sorted(members.items()):
        with zipfile.ZipFile(archive) as z, z.open(name) as binary:
            # IDs, codes, field names and dates used here are ASCII. Latin-1
            # preserves uninterpreted bytes in vernacular names and free text.
            with io.TextIOWrapper(binary, encoding="latin-1", newline="") as fh:
                header = fh.readline().removeprefix("ï»¿")
                sep = max((",", "\t", "|"), key=header.count)
                names = [s.strip().upper() for s in next(csv.reader([header], delimiter=sep))]
                if len(names) != len(set(names)) or not set(REQUIRED) <= set(names):
                    raise ValueError(f"unsupported event columns in group {group}: {names}")
                ix = {n: names.index(n) for n in REQUIRED}
                rows = csv.reader(fh, delimiter=sep)
                for row in rows:
                    if not row:
                        continue
                    if len(row) != len(names):
                        raise ValueError(f"wrong field count in group {group}, line {rows.line_num+1}")
                    visit(group, row, ix)


def audit(archives, flags, mapping, *, source="dryad-2023-subset"):
    year, members = member_list(archives)
    if source == "dryad-2023-subset" and (year != 2023 or min(members) < 24 or max(members) > 57):
        raise ValueError("raw group file does not match documented Dryad 2023 subset")
    qa = Counter(adjacent_individuals=0)
    by_group = defaultdict(Counter)
    source_methods = Counter()
    event_years = Counter()
    with tempfile.TemporaryDirectory(prefix="bbl-pairing-") as folder:
        db = sqlite3.connect(pathlib.Path(folder) / "events.sqlite")
        try:
            db.execute("CREATE TABLE encounters (bird TEXT, day INTEGER, species TEXT, x INTEGER, y INTEGER)")
            def encounter(group, row, i):
                q = by_group[group]
                q["rows"] += 1
                kind = row[i["EVENT_TYPE"]].strip().upper()
                if kind not in ("B", "E"):
                    raise ValueError(f"unrecognized event type in species group {group}")
                q[kind] += 1
                y = row[i["EVENT_YEAR"]].strip()
                if len(y) != 4 or not "2018" <= y <= "2025" or not y.isdigit():
                    return
                event_years[y] += 1
                if kind != "E":
                    return
                how = row[i["HOW_OBTAINED"]].strip()
                src = row[i["RECORD_SOURCE"]].strip()
                source_methods[src, how if how in ("66", "066") else "other/unspecified"] += 1
                if how not in ("66", "066"):
                    return
                q["method66"] += 1
                day = event_day(row[i["EVENT_DATE"]],row[i["EVENT_DAY"]],row[i["EVENT_MONTH"]],y)
                if day is None:
                    q["inexact_or_inconsistent_date"] += 1
                    return
                bird = row[i["ORIGINAL_BAND"]].strip()
                species = species_number(row[i["SPECIES_ID"]])
                loc = grid_cell(row[i["LON_DD"]],row[i["LAT_DD"]],row[i["COORD_PREC"]])
                if not INDIVIDUAL.fullmatch(bird):
                    q["invalid_or_missing_original_band"] += 1
                    return
                if not species:
                    q["invalid_or_missing_species_code"] += 1
                    return
                if loc is None:
                    q["unresolved_encounter_cell"] += 1
                    return
                q["eligible_encounter_rows"] += 1
                db.execute("INSERT INTO encounters VALUES(?,?,?,?,?)", (bird, day, species, *loc))
            scan(members, encounter)
            db.execute("CREATE INDEX by_bird ON encounters (bird, day)")
            # Only retrieve original banding records for birds eligible in pass 1.
            candidates = {bird for bird, in db.execute("SELECT DISTINCT bird FROM encounters")}
            origins = {}
            def banding(group, row, i):
                if row[i["EVENT_TYPE"]].strip().upper() != "B":
                    return
                bird = row[i["ORIGINAL_BAND"]].strip()
                if bird not in candidates or row[i["BAND"]].strip() != bird:
                    return
                day = event_day(row[i["EVENT_DATE"]], row[i["EVENT_DAY"]], row[i["EVENT_MONTH"]], row[i["EVENT_YEAR"]])
                loc = grid_cell(row[i["LON_DD"]],row[i["LAT_DD"]],row[i["COORD_PREC"]])
                species = species_number(row[i["SPECIES_ID"]])
                origin = (day, loc, species)
                if bird in origins and origins[bird] != origin:
                    origin = None
                origins[bird] = origin
            if candidates:
                scan(members, banding)
            qa["encounter_candidate_individuals"] = len(candidates)
            counts = Counter()
            species_sets, block_sets = defaultdict(set), defaultdict(set)
            for bird in candidates:
                if bird not in origins:
                    qa["missing_original_banding"] += 1
                    continue
                origin = origins[bird]
                if origin is None:
                    qa["conflicting_original_banding"] += 1
                    continue
                start, origin_cell, band_species = origin
                if start is None or not START <= start <= END or origin_cell is None or not band_species:
                    qa["ineligible_original_banding"] += 1
                    continue
                first = None
                destinations = set()
                linked = False
                for day, species, x, y in db.execute(
                        "SELECT day, species, x, y FROM encounters WHERE bird=? AND day BETWEEN ? AND ? ORDER BY day",
                        (bird, start + 1, start + 365)):
                    if first is not None and day > first:
                        break
                    if species != band_species:
                        qa["discordant_species_encounter_rows_examined"] += 1
                        continue
                    linked = True
                    if abs(origin_cell[0]-x) + abs(origin_cell[1]-y) == 1:
                        first = day
                        destinations.add((x, y))
                if linked:
                    qa["paired_individuals_within_365_days"] += 1
                if len(destinations) != 1:
                    if destinations:
                        qa["conflicting_first_adjacent_destinations"] += 1
                    continue
                dst = destinations.pop()
                qa["adjacent_individuals"] += 1
                block = origin_cell[0]//5, origin_cell[1]//5
                if block != (dst[0]//5, dst[1]//5):
                    qa["crossed_block_boundary"] += 1
                    continue
                key = tuple(sorted((origin_cell, dst)))
                active = key in flags["active_normal"]
                inactive = key in flags["inactive_normal"]
                status = ("both" if active and inactive else "active_only" if active
                          else "inactive_only" if inactive else "neither")
                sci, group = mapping.get(band_species, (None, "unmatched"))
                counts[group, status] += 1
                if sci:
                    species_sets[group, status].add(sci)
                block_sets[group, status].add(block)
        finally:
            db.close()
    support = []
    for group in ("low", "high", "unmatched"):
        for status in STATUSES:
            k = (group, status)
            support.append(dict(HWI=group, crossing=status, individuals=counts[k],
                                species=len(species_sets[k]), blocks=len(block_sets[k])))
    if sum(counts.values()) + qa["crossed_block_boundary"] != qa["adjacent_individuals"]:
        raise ValueError("inconsistent adjacent-individual accounting")
    return dict(source=source, release_year=year, partial_release=True,
                found_groups=sorted(members), qa=dict(qa), by_group=dict(by_group),
                event_rows_by_year=dict(sorted(event_years.items())),
                encounter_source_method_counts=[{"source":s, "method":h, "rows":n}
                    for (s,h),n in sorted(source_methods.items())],
                support=support, window=["2018-01-01","2025-12-31"],
                limits=["Coverage is restricted to the source release and supplied groups.",
                        "Both events must have exact dates; original-band B and E method 66 only.",
                        "Unknown/conflicting original bandings and conflicting first adjacent destinations excluded.",
                        "Earliest eligible adjacent displacement, one per individual; endpoint comparison only.",
                        "Same 1000-km block; counts depend on capture effort. No movement rate or rail effect estimated."])


def load_traits(avonet, table):
    from bbl_species_crosswalk import load_bbl_species
    crosswalk, receipt = load_bbl_species(table)
    raw = avonet.read_bytes()
    if hashlib.sha256(raw).hexdigest() != FROZEN_AVONET:
        raise ValueError("AVONET digest differs from frozen project input")
    rows = list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"))))
    if len(rows) != 11009:
        raise ValueError("AVONET census differs from frozen project input")
    names = defaultdict(list)
    for row in rows:
        name = " ".join(row["Species1"].lower().replace("_"," ").split())
        try:
            hwi = float(row["Hand-Wing.Index"])
            if not (0 <= hwi <= 100 and float(row["Habitat.Density"]) in (1,2,3)
                    and float(row["Migration"]) in (1,2,3)):
                continue
        except (TypeError, ValueError):
            continue
        names[name].append("low" if hwi < 21 else "high")
    mapped = {}
    for code, name in crosswalk.items():
        groups = names.get(name.lower(), ())
        if len(groups) == 1:
            mapped[code] = (name, groups[0])
    return mapped, {"USGS_species_table":receipt, "AVONET_sha256":FROZEN_AVONET,
                    "BBL_codes_matching_unique_AVONET_binomials":len(mapped)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", action="append", type=pathlib.Path, required=True)
    parser.add_argument("--source", choices=["dryad-2023-subset", "usgs-group-files"], default="dryad-2023-subset")
    parser.add_argument("--edges", type=pathlib.Path, required=True)
    parser.add_argument("--avonet", type=pathlib.Path)
    parser.add_argument("--species-table", type=pathlib.Path)
    parser.add_argument("--out", type=pathlib.Path, required=True)
    args = parser.parse_args()
    edge = json.loads(args.edges.read_text())
    if edge["version"] != "railstatus-direct-grid-boundary-v1" or edge["source_verified"] is not True:
        raise ValueError("unverified or incompatible rail-boundary artifact")
    flags = {c:{tuple(sorted((tuple(e["a"]),tuple(e["b"])))) for e in edge["edges"][str(WIDTH)][c]}
             for c in ("active_normal","inactive_normal")}
    if args.species_table and not args.avonet:
        parser.error("--species-table also requires --avonet")
    mapping, trait_receipt = load_traits(args.avonet, args.species_table) if args.avonet else ({}, None)
    result = audit(args.archive, flags, mapping, source=args.source)
    result["trait_mapping"] = trait_receipt
    result["input_sha256"] = {}
    for path in [*args.archive, args.edges]:
        with path.open("rb") as f:
            result["input_sha256"][path.name] = hashlib.file_digest(f, "sha256").hexdigest()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, sort_keys=True, indent=2, allow_nan=False) + "\n")
    print(json.dumps({k:result[k] for k in ("source","found_groups","qa","support")}),flush=True)


if __name__ == "__main__":
    main()
