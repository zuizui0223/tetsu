"""Join original annual species, effort and stature archives on the two published geographies."""
import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path
from zipfile import ZipFile

YEARS = ("2023", "2024", "2025")
DOCS = Path(__file__).resolve().parents[1] / "docs" / "railway_edges"


def checked_zip(path, digest, member):
    if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"Unexpected archive: {path.name}")
    with ZipFile(path) as archive:
        return json.loads(archive.read(member))


def pair_id(row):
    return tuple(row["a"]), tuple(row["b"])


def indexed(rows):
    index = {pair_id(row): row for row in rows}
    assert len(index) == len(rows)
    return index


def jaccard(row, left, right):
    v = row["split_similarity"][f"{left}{right}"]
    a = row["split_counts_a"][left][2]
    b = row["split_counts_b"][right][2]
    assert a+b-v["shared"] == v["union"]
    value = v["shared"]/v["union"]
    assert abs(value-v["jaccard"]) < 1e-12
    return value


def overlap(row):
    return (jaccard(row,0,1)+jaccard(row,1,0))/2


def plant_fields(cells, half=None):
    samples = [c["target_full"] if half is None else c["target_halves"][half] for c in cells]
    trait = [s["traits"]["height_nonwoody"] for s in samples]
    if not all(t["known"] >= 20 and t["known"] >= .5*t["denominator"] and s["counts"][1]>=5
               for t,s in zip(trait,samples)):
        return None
    a,b = [t["mean"] for t in trait]
    result = {"height_similarity": -abs(a-b), "height_level": (a+b)/2}
    for i,tag in enumerate(("records","observers","species")):
        a,b = [math.log1p(s["counts"][i]) for s in samples]
        result[f"plant_{tag}_mean"] = (a+b)/2
        result[f"plant_{tag}_gap"] = abs(a-b)
    a,b = [t["known"]/t["denominator"] for t in trait]
    result.update(plant_coverage_mean=(a+b)/2, plant_coverage_gap=abs(a-b))
    return result


def build(work):
    base = work/"global_edge"
    auxiliary = work/"plant_bird_bridge"
    metadata = {}
    def read(folder):
        files = list((base/folder).glob("*.json"))
        if len(files)!=1:
            raise ValueError(f"Expected a single annual archive in {folder}")
        raw = files[0].read_bytes()
        metadata[files[0].name] = hashlib.sha256(raw).hexdigest()
        return json.loads(raw)
    frame = checked_zip(auxiliary/"bird537.zip","808f304ca21276b6c0f76d8ee4ed802d68a7b2088f7e099c8ff72e0f5f5b5f6f","frozen_hwi_537_frame.json")
    design = checked_zip(auxiliary/"plants369.zip","ca5f25007663577f2386b676daf6c8d3bce031ac65319323446e822e2421cb35","design.json")
    plants = read("annual-plant-size-cells")
    birds = read("bird-conditional-hwi-pairs")
    annual = read("in45572306696")
    final = read("in45568727573")
    for key in ("obs_sha256","taxa_sha256","split_seed"):
        assert len({source[key] for source in (plants,birds,annual,final)})==1
    assert plants["obs_sha256"] == frame["source_replay"]["original_iNat_obs_gzip_SHA256"]
    assert plants["taxa_sha256"] == frame["source_replay"]["original_iNat_taxa_gzip_SHA256"]
    biomass = {(r["source_equal_area_grid_ix"],r["source_equal_area_grid_iy"]):r
               for r in read("ESA-CCI-woody-AGB-coarse")["grids"]["2020"]["200000"]}
    context = {tuple(r["key"]):r for r in design["years"]["2023"]}
    assert set(context)==set(map(tuple,design["keys"])) and len(context)==369
    out = []
    for year in YEARS:
        flora = {tuple(r["key"]):r for r in plants["grids"][year]}
        plant_pairs = indexed(annual["pairs"][year]["plants"] if year!="2025" else final["pairs"]["200000"]["plants"])
        guilds = indexed(birds["pairs"][year])
        assert len(indexed(frame["years"][year]))==537
        for row in frame["years"][year]:
            edge = pair_id(row)
            if not all(c in context for c in edge):
                continue
            bio = [biomass[c] for c in edge]
            assert all(b["agb_Mg_ha"] is not None and b["valid_area_m2"] >= .9*context[c]["land_fraction"]*200000**2 for c,b in zip(edge,bio))
            a,b = [math.log1p(r["agb_Mg_ha"]) for r in bio]
            cov = {k:row[k] for k in frame["model_fields"]}
            cov.update(agb_mean=(a+b)/2, agb_gap=abs(a-b))
            for k in ("log_BIO4","log_BIO12","log_BIO15"):
                a,b = [context[c][k] for c in edge]
                cov[k+"_mean"] = (a+b)/2
                cov[k+"_gap"] = abs(a-b)
            group = guilds[edge]["guilds"]
            low,high = group["low_HWI"],group["high_HWI"]
            yl,yh = overlap(low),overlap(high)
            assert abs(yh-yl-row["difference_jaccard"])<1e-12
            cells = [flora[c] for c in edge]
            full = plant_fields(cells)
            assert full is not None
            plant = plant_pairs[edge]
            assert [plant["full_a"],plant["full_b"]]==[c["full"] for c in cells]
            full.update(plant_jaccard=overlap(plant),low=yl,high=yh)
            disjoint = []
            for h in (0,1):
                half = plant_fields(cells,h)
                if half is not None:
                    half.update(plant_jaccard=jaccard(plant,h,h),low=jaccard(low,1-h,1-h),high=jaccard(high,1-h,1-h))
                    for g,source in enumerate((low,high)):
                        for i,name in enumerate(("observations","observers","species")):
                            l,r = [math.log1p(source["split_counts_"+side][1-h][i]) for side in ("a","b")]
                            half[f"g{g}_mean_log_{name}"] = (l+r)/2
                            half[f"g{g}_diff_log_{name}"] = abs(l-r)
                disjoint.append(half)
            out.append(dict(year=int(year),edge=edge,block=[row["continent"],*row["block"]],context=cov,full=full,disjoint=disjoint))
    assert len(out)==206*3
    payload = dict(plant_design_artifact=15300049577,bird_frame_artifact=15469412617,
                   obs_sha256=plants["obs_sha256"],taxa_sha256=plants["taxa_sha256"],
                   split_seed=plants["split_seed"],source_files=metadata,rows=out)
    data = json.dumps(payload,allow_nan=False,separators=(",",":")).encode()
    with (DOCS/"plant_bird_bridge_inputs.json.gz").open("wb") as file:
        with gzip.GzipFile(fileobj=file,mode="wb",mtime=0) as wrapped:
            wrapped.write(data)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path, help="Directory containing the verified global_edge and plant_bird_bridge input archives.")
    build(parser.parse_args().work)
