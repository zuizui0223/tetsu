"""Audit two publicly archived Meadowlands MAPS source sheets. Emits only counts."""

import argparse
import csv
import hashlib
import io
import json
import math
import re
from collections import Counter, defaultdict
from datetime import date
from pathlib import Path
from urllib.parse import quote
from urllib.request import urlopen

from pyproj import Geod, Transformer
from scan_fullworld_2025_iNat_plant_macro_grid_v369 import source_coarse_cell

REPOSITORY = "JakeHessels/bird-banding-wrangling"
COMMIT = "44fa5db52137180d82c7b51fb118ab2ebd00f0ea"
SOURCES = {
    "Older/MAPS 2022 Bands Excel.csv": "b1c494600a7a0f626b33a8974cd8a96fa1b79cc141d42f057b50011b16b53818",
    "Recaps/MAPS 2022 Recaps Excel.csv": "7ab688ee428f6656609fe794a706bd24c6cb79a85c5318e8bdc3e72baa8844e3",
}


def load(path, local):
    if local is None:
        url = f"https://raw.githubusercontent.com/{REPOSITORY}/{COMMIT}/{quote(path)}"
        with urlopen(url, timeout=45) as response:
            data = response.read(2_000_001)
        if len(data) > 2_000_000:
            raise ValueError("A pinned file exceeds its expected transfer size")
    else:
        data = (local / path).read_bytes()
    if hashlib.sha256(data).hexdigest() != SOURCES[path]:
        raise ValueError("Unexpected file contents")
    return list(csv.DictReader(io.StringIO(data.decode("utf-8-sig"))))


def date_in_window(value):
    try:
        parsed = date.fromisoformat(value)
    except (TypeError, ValueError):
        return None
    return parsed if 2018 <= parsed.year <= 2025 else None


def point(row, origin):
    if origin:
        return float(row["Location::Lat Float"]), float(row["Location::Long Float"])
    match = re.fullmatch(
        r"(\d+)°(\d+)'(\d+)''([NS]) (\d+)°(\d+)'(\d+)''([EW])",
        row["Location Coordinates"],
    )
    if not match:
        raise ValueError("Unexpected coordinate format")

    def angle(num, minute, second, hemi):
        return (int(num) + int(minute) / 60 + int(second) / 3600) * (
            -1 if hemi in "SW" else 1
        )

    fields = match.groups()
    return angle(*fields[:4]), angle(*fields[4:])


def grid_footprint(position, project):
    # Numeric representation of a location appears at the midpoint of a 10-minute block.
    # The sheets do not publish a precision code. All cell results are a sensitivity check.
    lat, lon = position
    if not all(
        math.isclose(
            (abs(v) * 60 - 5) / 10, round((abs(v) * 60 - 5) / 10), abs_tol=0.00005
        )
        for v in position
    ):
        raise ValueError("Coordinate inconsistent with a ten-minute block centre")
    center = tuple(
        (1 if v >= 0 else -1) * (math.floor(abs(v) * 6) + 0.5) / 6 for v in (lat, lon)
    )
    keys = set()
    for dy in (-1 / 12, 1 / 12):
        for dx in (-1 / 12, 1 / 12):
            keys.add(
                source_coarse_cell(center[1] + dx, center[0] + dy, project, 200_000)
            )
    return next(iter(keys)) if len(keys) == 1 else None


def station_check(origins, recaptures, project):
    by_type = []
    for is_origin, rows in [(True, origins), (False, recaptures)]:
        points = defaultdict(set)
        for row in rows:
            if (
                row["Record Status"] == "S"
                and row["Species"] not in ("", "NA")
                and row["Location"] not in ("", "NA")
            ):
                points[row["Location"]].add(point(row, is_origin))
        by_type.append(points)
    points_b, points_e = by_type
    shared = set(points_b).intersection(points_e)
    geod = Geod(ellps="WGS84")
    agree = 0
    for code in shared:
        if len(points_b[code]) == len(points_e[code]) == 1:
            lat_b, lon_b = next(iter(points_b[code]))
            lat_e, lon_e = next(iter(points_e[code]))
            _, _, metres = geod.inv(lon_b, lat_b, lon_e, lat_e)
            agree += metres <= 1
    positions = set.union(*(v for points in by_type for v in points.values()))
    cells = {grid_footprint(pos, project) for pos in positions}
    return {
        "station_codes_in_banding_sheet": len(points_b),
        "station_codes_in_recapture_sheet": len(points_e),
        "shared_station_codes": len(shared),
        "shared_codes_with_one_position_per_sheet_agreeing_within_one_metre": agree,
        "all_ten_minute_footprints_wholly_within_single_cells": None not in cells,
        "distinct_project_grid_cells_across_both_sheets_10minute_footprints": len(
            cells - {None}
        ),
    }


def run(origins, recaptures, project, strict=False, trait_map=None):
    counts = Counter(
        raw_banding_sheet_rows=len(origins), raw_recap_rows=len(recaptures)
    )
    by_band = defaultdict(set)
    recaps = defaultdict(set)
    for origin, rows, storage in [
        (True, origins, by_band),
        (False, recaptures, recaps),
    ]:
        for row in rows:
            band = row["Band Number"].strip()
            if not re.fullmatch(r"\d{4}-\d{5}", band) or row["Species"] in ("", "NA"):
                continue
            if origin:
                if row["Disposition"] != "1":
                    continue
                when = date_in_window(row["Banding Date"])
            else:
                if row["How Obtained Code"] != "66" or row["Present Condition"] != "07":
                    continue
                counts["code66_condition07_recap_rows"] += 1
                when = date_in_window(row["Recapture Date"])
            if row["Record Status"] != "S" or not when:
                continue
            if strict and (
                row["Errors"] not in ("", "NA")
                or row["Error Nonbypassable"] not in ("", "NA")
                or row["Additional Errors"] not in ("", "NA")
                or not row["Bird Status"].startswith("3")
            ):
                continue
            station = row["Location"].strip()
            if station in ("", "NA"):
                continue
            reported_origin = (row.get("Banding Date") or "").strip()
            storage[band].add(
                (when, row["Species"], station, point(row, origin), reported_origin)
            )
    counts["filtered_distinct_banding_events"] = sum(map(len, by_band.values()))
    counts["filtered_distinct_recapture_events"] = sum(map(len, recaps.values()))
    counts["filtered_unique_recaptured_bands"] = len(recaps)
    unique_species, station_codes, adjacent_pairs, station_pairs, retained = (
        set(),
        set(),
        0,
        0,
        [],
    )
    footprint_cells = set()
    hwi_counts = {group: {"individuals": 0, "first_other_station": 0}
                  for group in ("low", "high", "unmatched")}
    for band, events in recaps.items():
        if len(by_band.get(band, ())) != 1:
            continue
        initial_day, species, start, pos, _ = next(iter(by_band[band]))
        candidates = [
            ev
            for ev in events
            if ev[1] == species and 1 <= (ev[0] - initial_day).days <= 365
        ]
        matched = [
            ev
            for ev in candidates
            if ev[4] in ("", "NA") or date_in_window(ev[4]) == initial_day
        ]
        counts["eligible_events_excluded_origin_date_conflict"] += len(
            candidates
        ) - len(matched)
        if not matched:
            continue
        counts["qualifying_recap_events"] += len(matched)
        counts["matched_bands_before_tie_check"] += 1
        first_day = min(ev[0] for ev in matched)
        first = [ev for ev in matched if ev[0] == first_day]
        if len(first) != 1:
            counts["conflicting_earliest_date_bands"] += 1
            continue
        when, _, end, _, _ = first[0]
        counts["matched_individuals"] += 1
        retained.append((initial_day, when))
        unique_species.add(species)
        if trait_map is not None:
            group = trait_map.get(species.zfill(4), (None, "unmatched"))[1]
            hwi_counts[group]["individuals"] += 1
            hwi_counts[group]["first_other_station"] += int(end != start)
        station_codes.update((start, end))
        counts[
            "first_same_recorded_station"
            if end == start
            else "first_different_recorded_station"
        ] += 1
        if any(ev[2] != start for ev in matched):
            station_pairs += 1
        cell_start = grid_footprint(pos, project)
        destinations = [grid_footprint(ev[3], project) for ev in matched]
        footprint_cells.update(
            cell for cell in [cell_start, *destinations] if cell is not None
        )
        if cell_start is not None and any(cell is not None for cell in destinations):
            counts["individuals_with_both_blocks_contained"] += 1
        if cell_start is not None and any(
            cell is not None
            and abs(cell[0] - cell_start[0]) + abs(cell[1] - cell_start[1]) == 1
            for cell in destinations
        ):
            adjacent_pairs += 1
    if trait_map is not None:
        if sum(x["individuals"] for x in hwi_counts.values()) != counts["matched_individuals"]:
            raise ValueError("HWI groups do not reconstruct the individual census")
    return {
        **({"HWI": hwi_counts} if trait_map is not None else {}),
        "source_commit": COMMIT,
        "sources_sha256": SOURCES,
        "counts": dict(sorted(counts.items())),
        "distinct_species_codes": len(unique_species),
        "distinct_station_codes_among_pairs": len(station_codes),
        "any_different_station_in_window": station_pairs,
        "distinct_cells_with_full_footprint_among_pairs": len(footprint_cells),
        "individuals_with_any_adjacent_200km_displacement_assuming_ten_minute_footprints": adjacent_pairs,
        "dates_covered_by_matched_pairs": [
            str(min(t[0] for t in retained)),
            str(max(t[1] for t in retained)),
        ],
        "conflicting_earliest_date_bands": counts["conflicting_earliest_date_bands"],
        "precision": "Coordinates in the two sheets lie at 10-minute block centers. No explicit precision code in sheets; cell counts use the full block as a sensitivity check.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-root", type=Path)
    parser.add_argument("--avonet", type=Path)
    parser.add_argument("--species-table", type=Path)
    args = parser.parse_args()
    source_root = args.source_root
    if args.species_table and not args.avonet:
        parser.error("--species-table requires --avonet")
    trait_map, receipt = None, None
    if args.avonet:
        from audit_bbl_event_pairs import load_traits
        trait_map, receipt = load_traits(args.avonet, args.species_table)
    origins, recaptures = [load(path, source_root) for path in SOURCES]
    project = Transformer.from_crs(4326, 6933, always_xy=True)
    print(
        json.dumps(
            {
                **({"trait_sources": receipt} if receipt else {}),
                "source_station_coordinate_check": station_check(
                    origins, recaptures, project
                ),
                "primary": run(origins, recaptures, project, trait_map=trait_map),
                "normal_wild_status_and_no_warnings": run(
                    origins, recaptures, project, strict=True, trait_map=trait_map
                ),
            },
            indent=2,
        )
    )
