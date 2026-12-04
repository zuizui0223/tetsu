"""Freeze sufficient counts for the comparisons and independently verify all reported overlaps."""
import gzip,hashlib,json,sys,zipfile
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent

def verify_frozen():
    """Recompute the unthinned scores from the distributed counts alone."""
    raw = (HERE / "community_counts.json.gz").read_bytes()
    verification = json.loads((HERE / "verification.json").read_bytes())
    assert hashlib.sha256(raw).hexdigest() == verification["reduced_counts_sha256"]
    saved = json.loads((HERE / "communities.json").read_bytes())["areas"]
    count = 0
    for route, groups in json.loads(gzip.decompress(raw)).items():
        for group, years in groups.items():
            for year, sample in years.items():
                halves = sample["species_detections"]
                sizes = [[sum(h.values()), n, len(h)] for h, n in zip(halves, sample["distinct_observers"])]
                entry = saved[route][group][year]
                assert sizes == entry["counts"], (route, group, year)
                if all(n >= 10 and observers >= 3 and species >= 5 for n, observers, species in sizes):
                    pairs = [(halves[0].keys(), halves[3].keys()), (halves[1].keys(), halves[2].keys())]
                    score = sum(len(a & b) / len(a | b) for a, b in pairs) / 2
                    assert abs(score - entry["jaccard"]) < 1e-12, (route, group, year)
                else:
                    assert entry["jaccard"] is None, (route, group, year)
                count += 1
    assert count == verification["route_year_taxon_scores_recalculated"]
    print(f"Verified {count} route-year-taxon comparisons from distributed species counts.")

def main():
    from results import SETS,load
    results=json.loads((HERE/"communities.json").read_bytes());sites=json.loads((HERE/"site_checks.json").read_bytes())
    assert sites["inside_counts_centre_and_flanks"]==[15,15,15] and sites["converted_flanks"]==15
    archive=zipfile.ZipFile(HERE/"satellite_inputs.zip")
    with archive.open("CA_alberni.geojson") as handle:assert json.load(handle)["stop"]==2002
    screen=json.loads((HERE/"screen.json").read_bytes())
    north=screen["NZ_stratford"]["transitions"]["2023"];south=screen["ZA_knysna"]["transitions"]["2023"]
    assert south["run_length"]==15 and len([v for v in screen.values() if v["stop"]])==10
    for ids in SETS.values():
        cells={tuple(v["cell"]) for key in ids for v in screen[key]["env"]}
        assert len(cells)==6
    freeze={};alternate={};checks=0
    for r,groups in results["areas"].items():
        freeze[r]={}
        for g,years in groups.items():
            freeze[r][g]={}
            for y,v in years.items():
                parts=load(r,int(y),g);counts=[Counter(a[0] for a in p) for p in parts]
                obs=[len({a[1] for a in p}) for p in parts]
                nums=[[sum(c.values()),n,len(c)] for c,n in zip(counts,obs)]
                assert nums==v["counts"]
                def jaccard(x,y):return len(x.keys()&y.keys())/len(x.keys()|y.keys())
                valid=all(i>=10 and j>=3 and k>=5 for i,j,k in nums)
                if valid:
                    assert abs((jaccard(counts[0],counts[3])+jaccard(counts[1],counts[2]))/2-v["jaccard"])<1e-12
                else:assert v["jaccard"] is None
                freeze[r][g][y]={"distinct_observers":obs,"species_detections":counts}
                if r in SETS["ZA"] and g=="birds" and y in ("2018","2025"):
                    from compare import halves_score
                    subset=[[v for v in a if v[2][-2:] in ("05","15","25")] for a in parts]
                    alternate.setdefault(r,{})[y]=halves_score(subset,{})
                checks+=1
    with open(HERE/"community_counts.json.gz","wb") as stream:
        with gzip.GzipFile(fileobj=stream,mode="wb",mtime=0) as f:
            f.write(json.dumps(freeze,separators=(",",":"),sort_keys=True).encode())
    audit=dict(route_year_taxon_scores_recalculated=checks,disjoint_cells_per_three_arm_comparison=6,
               dated_segments=10,transects_in_selected_dated_pairs=sum(v["n"] for v in screen.values() if v["stop"]),
               reduced_counts_sha256=hashlib.sha256((HERE/"community_counts.json.gz").read_bytes()).hexdigest(),
               fixed_three_dates_in_atlas=alternate)
    (HERE/"verification.json").write_text(json.dumps(audit,indent=1))
    print(checks,"raw route-year-group scores verified")

if __name__=="__main__":
    if sys.argv[1:] == ["--frozen"]:
        verify_frozen()
    elif not sys.argv[1:]:
        main()
    else:
        raise SystemExit("usage: python audit.py [--frozen]")
