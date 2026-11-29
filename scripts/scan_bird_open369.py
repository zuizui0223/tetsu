#!/usr/bin/env python3
"""Aggregate species-equal AVONET habitat openness in the fixed plant geography."""

import argparse
import hashlib
import json
from pathlib import Path


YEARS = ("2023", "2024")
CELL_COUNT = 369
OBS_SHA256 = "1c48a9646f3bf6d56ffdfdc91a1a176c173c98014830ad48fa162b2803c3b279"
TAXA_SHA256 = "011d8480747419b1bbbd1ba85d2d0bcd24681c5a72487e384df4f45ba8951117"
AVONET_SHA256 = "a8f0e0c889a05485f306029433cd45068836324e2bc6cf5b1ed8e34417f3d5fe"


def design_keys(design):
    keys = design["keys"]
    if len(keys) != CELL_COUNT or any(
        len(key) != 2 or any(type(value) is not int for value in key) for key in keys
    ):
        raise ValueError("Expected 369 two-integer native 200-km grid keys")
    pairs = [tuple(key) for key in keys]
    if len(set(pairs)) != CELL_COUNT:
        raise ValueError("Duplicate design cells")
    return pairs


def match_density(rows, names, normalize):
    density = {}
    for row in rows:
        ids = names.get(normalize(row["Species1"]), ())
        if len(ids) != 1:
            continue
        try:
            code = float(row["Habitat.Density"])
        except (TypeError, ValueError):
            continue
        if code in (1, 2, 3):
            density[ids[0]] = int(code)
    return density


def summarize(censuses, keys, density):
    years = {}
    for year in YEARS:
        rows = {}
        for gx, gy in keys:
            entry = censuses[year].get((gx, gy), (0, (), ()))
            observations, species, observers = entry[:3]
            codes = [density[taxon] for taxon in species if taxon in density]
            rows[f"{gx},{gy}"] = {
                "known": len(codes),
                "total": len(species),
                "observations": observations,
                "observers": len(observers),
                "mean": sum(codes) / len(codes) if codes else None,
            }
        years[year] = rows
    return years


class SnapshotClient:
    """Present authenticated local members to the existing census parser."""
    def __init__(self, directory, members):
        self.directory = directory
        self.members = members

    def head_object(self, *, Bucket, Key):
        if Bucket != "inaturalist-open-data" or Key not in ("taxa.csv.gz", "observations.csv.gz"):
            raise ValueError("Unsupported snapshot key")
        member = self.members[Key.removesuffix(".gz")]
        size = (self.directory / Key).stat().st_size
        if size != member["gzip_bytes"]:
            raise ValueError("Local compressed member length changed")
        return {"ContentLength": size, "ETag": f'"local-sha256-{member["gzip_sha256"]}"'}

    def get_object(self, *, Bucket, Key, IfMatch):
        response = self.head_object(Bucket=Bucket, Key=Key)
        if IfMatch != response["ETag"]:
            raise ValueError("Local compressed member content tag changed")
        return {**response, "Body": (self.directory / Key).open("rb")}


def local_source(directory):
    import scan_world_railstatus_cross_taxa as cross
    import scan_world_railstatus_bird_avonet_guilds as avonet
    from prepare_open369_october import ETAG, KEY, ROWS, SIZE
    receipt = json.loads((directory / "october_release.json").read_text())
    if (receipt["archive_key"], receipt["archive_etag"], receipt["archive_bytes"]) != (KEY, ETAG, SIZE):
        raise ValueError("October archive identity mismatch in local receipt")
    members = receipt["members"]
    for name, count in ROWS.items():
        if members[name]["rows"] != count or len(members[name]["raw_sha256"]) != 64:
            raise ValueError("Local extraction receipt is incomplete")
    if members["observations.csv"]["raw_bytes"] != 33573892556:
        raise ValueError("Local archived observation length changed")
    # The original parsing code compares compressed transport bytes and content
    # tags. Supply those of the actual local gzip, while keeping original
    # publisher archive identity and both checksum types in the provenance.
    taxa, obs = members["taxa.csv"], members["observations.csv"]
    avonet.TAXA_BYTES = cross.TAXA_BYTES = taxa["gzip_bytes"]
    avonet.TAXA_ETAG = cross.TAXA_ETAG = "local-sha256-" + taxa["gzip_sha256"]
    avonet.OBS_BYTES = obs["gzip_bytes"]
    avonet.OBS_ETAG = "local-sha256-" + obs["gzip_sha256"]
    return SnapshotClient(directory, members), taxa["gzip_sha256"], obs["gzip_sha256"], receipt


def main():
    from scan_world_railstatus_bird_avonet_guilds import (
        DERIVATIVE, csv_rows, names, norm, request, scan, source_client, taxonomy, validate,
    )

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--design", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--snapshot-dir", type=Path)
    args = parser.parse_args()
    design_bytes = args.design.read_bytes()
    keys = design_keys(json.loads(design_bytes))

    raw = request(DERIVATIVE, cap=10_000_000)
    if hashlib.sha256(raw).hexdigest() != AVONET_SHA256:
        raise ValueError("AVONET source checksum mismatch")
    rows = validate(csv_rows(raw))
    if args.snapshot_dir:
        client, expected_taxa, expected_obs, receipt = local_source(args.snapshot_dir)
    else:
        client, expected_taxa, expected_obs, receipt = source_client(), TAXA_SHA256, OBS_SHA256, None
    canonical, _, taxa_sha = taxonomy(client)
    if taxa_sha != expected_taxa:
        raise ValueError("iNaturalist taxonomy checksum mismatch")
    density = match_density(rows, names(client, canonical, taxa_sha), norm)
    # Empty guild map requests only the unconditioned bird census. Full species
    # sets include eligible records even when no observer ID is present.
    censuses, _, audit, obs_sha = scan(client, canonical, {}, set(keys))
    if obs_sha != expected_obs:
        raise ValueError("iNaturalist observation checksum mismatch")
    result = {
        "version": "bird-open369-habitat-density-v1",
        "width_m": 200000,
        "source": {
            "observation_sha256": obs_sha,
            "taxonomy_sha256": taxa_sha,
            "avonet_sha256": AVONET_SHA256,
            "avonet_url": DERIVATIVE,
            "design_sha256": hashlib.sha256(design_bytes).hexdigest(),
            "original_observation_rows": audit["rows"],
            "matched_habitat_known_species": len(density),
            "dated_archive": receipt,
        },
        "years": summarize(censuses, keys, density),
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, allow_nan=False), encoding="utf-8")


if __name__ == "__main__":
    main()
