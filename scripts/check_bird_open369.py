"""Single preregistered bird habitat-density test on the plant road-vector geography."""
import argparse
import hashlib
import json
import math
import statistics
from pathlib import Path

YEARS = ("2023", "2024")
N_CELLS = 369
TERMS = ("active", "inactive", "road", "active_minus_inactive", "active_minus_road")
EXPECTED = {"active_minus_inactive": -0.016040, "active_minus_road": -0.035335}
DESIGN_VERSION = "verified-height-369-bird-design-v1"


def read(path):
    return json.loads(path.read_text())


def write(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, allow_nan=False, separators=(",", ":")) + "\n")


def validate_geography(years):
    reference = None
    for year in YEARS:
        keys = [tuple(row["key"]) for row in years[year]]
        if len(keys) != N_CELLS or len(set(keys)) != N_CELLS:
            raise ValueError("Plant support must contain 369 distinct cells every year")
        if reference is not None and set(keys) != reference:
            raise ValueError("Different cells across the two primary years")
        reference = set(keys)
    return sorted(reference)


def save_design(road, rows, result, args):
    years = {year: rows[year] for year in YEARS}
    keys = validate_geography(years)
    if result["n_common_cells"] != N_CELLS:
        raise ValueError("Original plant fit support changed")
    for name, target in EXPECTED.items():
        if abs(result["earlier_mean"][name]["estimate"] - target) > 0.000001:
            raise ValueError(f"Original plant benchmark changed: {name}")
    if args.reference_model:
        archived = read(args.reference_model)
        if archived["version"] != "railstatus-annual-height-actual-road-contrast-v1":
            raise ValueError("Wrong archived road model")
        primary, = (p for p in archived["panels"]
                    if p["width"] == 200000 and p["land"] == 0.8 and p["coverage"] == 0.5)
        road.verify_temporal(result, primary["primary_actual_vector_km"])
    # Keep only aggregated geographic/model inputs, dropping the plant response.
    fields = set(road.GEO + road.CLIMATE) | {"key", "continent", "block", "agb2024", road.VECTOR}
    slim = {year: [{k: row[k] for k in sorted(fields)} for row in years[year]]
            for year in YEARS}
    data = {"version": DESIGN_VERSION, "keys": keys, "years": slim,
            "plant_earlier_mean": {k: result["earlier_mean"][k] for k in EXPECTED}}
    write(args.design, data)
    if args.universe_output:
        write(args.universe_output, {"keys": keys})
    print(json.dumps({"replayed_plant_cells": len(keys), "plant_benchmark": data["plant_earlier_mean"]}), flush=True)


def join_year(design, birds):
    known_counts, coverages, missing, rows = [], [], [], []
    original_quality = 0
    for plant in design:
        gx, gy = plant["key"]
        bird = birds.get(f"{gx},{gy}")
        if bird is None:
            missing.append([gx, gy])
            continue
        known, total, observations, observers = (bird[k] for k in ("known", "total", "observations", "observers"))
        if (any(type(v) is not int or v < 0 for v in (known, total, observations, observers))
                or not known <= total <= observations or observers > observations):
            raise ValueError("Invalid bird counts")
        coverage = known / total if total else 0.
        known_counts.append(known)
        coverages.append(coverage)
        if known == 0:
            if bird["mean"] is not None:
                raise ValueError("Undefined habitat mean has a value")
            missing.append([gx, gy])
            continue
        mean = bird["mean"]
        if type(mean) not in (int, float) or not 1 <= mean <= 3:
            raise ValueError("AVONET habitat mean outside the 1–3 scale")
        original_quality += known >= 20 and observers >= 5 and coverage >= 0.5
        block = plant["block"]
        rows.append(dict(plant, key=(gx, gy), block=tuple(block) if isinstance(block, list) else block,
                         trait_value=mean, coverage=coverage,
                         log_observations=math.log1p(observations), log_observers=math.log1p(observers)))
    support = {"n_eligible": len(design), "n_defined": len(rows), "missing_cells": missing,
               "original_quality_cells": original_quality,
               "known_min": min(known_counts, default=None),
               "known_median": statistics.median(known_counts) if known_counts else None,
               "coverage_min": min(coverages, default=None),
               "coverage_median": statistics.median(coverages) if coverages else None}
    return rows, support


def classify(effects):
    positive = ("active", "active_minus_inactive", "active_minus_road")
    conditions = {}
    for name in TERMS:
        lo, hi = effects[name]["interval95_approx"]
        if name in positive:
            state = "supported" if lo > 0 else "opposite" if hi < 0 else "inconclusive"
        else:
            state = "supported" if hi <= 0 else "opposite" if lo > 0 else "inconclusive"
        conditions[name] = state
    return {"strong_prediction_supported": all(s == "supported" for s in conditions.values()),
            "relative_differences_supported": all(conditions[s] == "supported" for s in positive),
            "conditions": conditions}


def fit(design, birds):
    import analyze_global_rail_height_actual_road as road

    keys = validate_geography(design["years"])
    if design["version"] != DESIGN_VERSION or keys != sorted(tuple(k) for k in design["keys"]):
        raise ValueError("Invalid frozen bird design")
    annual, support = {}, {}
    for year in YEARS:
        annual[year], support[year] = join_year(design["years"][year], birds["years"][year])
    out = {"version": "bird-open369-v1", "n_required": N_CELLS, "support": support}
    if any(s["missing_cells"] for s in support.values()):
        return dict(out, status="unestimable: incomplete 369-cell bird outcome")
    diagnostics, scores = {}, {}
    for year in YEARS:
        rows = [road.b.flexible(r) for r in annual[year]]
        summary, scores[year] = road.fit_roads(rows, road.VECTOR, flex=True, epoch=2024)
        if summary["n_cells"] != N_CELLS or scores[year] is None:
            return dict(out, status="unestimable: original design support or rank", failed_year=year, qa=summary)
        diagnostics[year] = {"n_cells": summary["n_cells"], "n_blocks": summary["n_blocks"],
                             "effects": {term: summary["effects"][term] for term in TERMS}}
    weights = {year: 0.5 for year in YEARS}
    effects = {term: road.interval(road.combine({y: scores[y][term] for y in YEARS}, weights))
               for term in TERMS}
    return dict(out, status="estimated", earlier_mean=effects, decision=classify(effects),
                annual_diagnostics=diagnostics)


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--design", required=True, type=Path)
    parser.add_argument("--design-only", action="store_true")
    parser.add_argument("--universe-output", type=Path)
    parser.add_argument("--reference-model", type=Path)
    parser.add_argument("--birds", type=Path)
    parser.add_argument("--out", type=Path)
    args, plant_args = parser.parse_known_args()
    if args.design_only:
        import analyze_global_rail_height_actual_road as road
        if args.birds or args.out:
            parser.error("Design reconstruction is independent of the bird outcome")
        # The exit hook is reached only after the original geographic and model replays.
        road.main(plant_args + ["--out", str(args.design)],
                  on_verified_primary=lambda rows, result: save_design(road, rows, result, args))
        return
    if not args.birds or not args.out or plant_args:
        parser.error("Fit requires --design PATH --birds PATH --out PATH")
    result = fit(read(args.design), read(args.birds))
    result["design_sha256"] = hashlib.sha256(args.design.read_bytes()).hexdigest()
    result["bird_aggregates_sha256"] = hashlib.sha256(args.birds.read_bytes()).hexdigest()
    write(args.out, result)
    print(json.dumps({k: result.get(k) for k in ("status", "earlier_mean", "decision")}), flush=True)
    print(json.dumps({"support": {y: {k: v for k, v in q.items() if k != "missing_cells"}
                                 for y, q in result["support"].items()}}), flush=True)


if __name__ == "__main__":
    main()
