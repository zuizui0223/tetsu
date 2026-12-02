"""Revisit original 200-km boundaries on repeatedly surveyed pentads and seasons."""
import gzip
import json
import math
import random
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean
from shapely.geometry import LineString, box, shape

from community import CACHE, HERE
from land import coarse

ROUTES = ("ZA_knysna", "ZA_barkly", "ZA_bellville")
YEARS = (2018, 2025)
PAIRS = ((0, 3), (1, 2))
DRAWS = 1000

def pentad(x,y):
    return (math.floor(x*12), math.floor(y*12))

def square(q):
    x,y = q
    return box(x/12, y/12, (x+1)/12, (y+1)/12)

def raw_counts(parts):
    return [[sum(len(v[5]) for v in p),len({v[1] for v in p if v[5]}),
             len({s for v in p for s in v[5]})] for p in parts]

def supported(counts):
    return all(n>=10 and obs>=3 and sp>=5 for n,obs,sp in counts)

def similarity(halves):
    return mean(len(halves[a]&halves[b])/len(halves[a]|halves[b]) for a,b in PAIRS)

def record_match(data,n):
    """Replay the original species/observer/date/visit order and joint resampling stream."""
    records = {r:[[[row[0] for row in sorted((s,v[1],v[2],v[0]) for v in p for s in v[5])]
                   for p in year] for year in panels] for r,panels in data.items()}
    totals = {r:[0.,0.] for r in data}
    contributions = {r:Counter() for r in data}
    rng = random.Random(20261202)
    for _ in range(DRAWS):
        for r,years in records.items():
            for t,parts in enumerate(years):
                h = [set(rng.sample(p,n)) for p in parts]
                for a,b in PAIRS:
                    both = h[a]&h[b]
                    denom = len(h[a]|h[b])
                    totals[r][t] += len(both)/denom/2
                    for s in both:
                        contributions[r][s] += (1 if t else -1)/(2*denom*DRAWS)
    out = {}
    for r in data:
        scores = [x/DRAWS for x in totals[r]]
        change = scores[1]-scores[0]
        assert abs(sum(contributions[r].values())-change)<1e-10
        out[r] = dict(per_half=n,means=scores,change=change,
                      species_contribution=dict(sorted(contributions[r].items(),key=lambda kv:kv[1])))
    return out

def visit_match(panels,rng):
    """For each half, match visit counts at exactly the same pentad and calendar quarter."""
    strata = []
    pooled = [[[] for h in range(4)] for t in YEARS]
    for h in range(4):
        by = [defaultdict(list),defaultdict(list)]
        for t in range(2):
            for v in panels[t][h]:
                by[t][pentad(v[3],v[4]),(int(v[2][5:7])-1)//3].append(v)
        matched = []
        for key in sorted(by[0].keys() & by[1].keys()):
            visits = [d[key] for d in by]
            matched.append((min(map(len,visits)),visits))
            for t in range(2):
                pooled[t][h].extend(visits[t])
        strata.append(matched)
    counts = [raw_counts(p) for p in pooled]
    result = dict(counts=counts,visits_per_half=[sum(n for n,_ in h) for h in strata],
                  stratum_count=[len(h) for h in strata],means=None,change=None)
    if not all(supported(c) for c in counts):
        return result
    sums = [0.,0.]
    for _ in range(DRAWS):
        for t in range(2):
            groups = []
            for h in strata:
                species = set()
                for n,visits in h:
                    sample = visits[t] if n==len(visits[t]) else rng.sample(visits[t],n)
                    for v in sample:
                        species.update(v[5])
                groups.append(species)
            if any(not (groups[a]|groups[b]) for a,b in PAIRS):
                raise ValueError("Empty matched-visit union")
            sums[t] += similarity(groups)
    result["means"] = [v/DRAWS for v in sums]
    result["change"] = (sums[1]-sums[0])/DRAWS
    return result

def pooled_visit_match(panels,rng):
    """Supplementary two-cell overlap with pooled observers on resurveyed site/quarters."""
    matched = []
    sites = []
    for i in (0,2):
        by = [defaultdict(list),defaultdict(list)]
        for t,parts in enumerate(panels):
            for half in parts[i:i+2]:
                for v in half:
                    by[t][pentad(v[3],v[4]),(int(v[2][5:7])-1)//3].append(v)
        shared = sorted(by[0].keys()&by[1].keys())
        matched.append([(min(len(by[0][k]),len(by[1][k])), [by[0][k],by[1][k]]) for k in shared])
        sites.append(len({k[0] for k in shared}))
    support = [sum(n for n,_ in cell) for cell in matched]
    result = dict(n_pentads=sites,visits_per_year=support,means=None,change=None)
    if not all(support):
        return result
    totals = [0.,0.]
    for _ in range(DRAWS):
        for t in range(2):
            a,b = [{s for n,p in cell for v in (p[t] if n==len(p[t]) else rng.sample(p[t],n)) for s in v[5]}
                   for cell in matched]
            totals[t] += len(a&b)/len(a|b)
    result["means"] = [x/DRAWS for x in totals]
    result["change"] = (totals[1]-totals[0])/DRAWS
    return result

def local(geometry, patch, all_visits):
    """Compare pentads intersecting the patch with off-line neighbours in the same macrocell."""
    w,s,e,n = patch.bounds
    cells = [(i,j) for i in range(math.floor(12*w),math.floor(12*e)+1)
                   for j in range(math.floor(12*s),math.floor(12*n)+1)]
    focal = {q for q in cells if square(q).intersection(patch).length>0}
    background = {(i+dx,j+dy) for i,j in focal for dx in [-1,0,1] for dy in [-1,0,1]}-focal
    macro = {coarse(square(q).centroid.coords[0]) for q in focal}
    background = {q for q in background if not square(q).intersects(geometry) and coarse(square(q).centroid.coords[0]) in macro}
    counts = defaultdict(lambda:defaultdict(list))
    for v in all_visits:
        q = pentad(v[3],v[4])
        date = v[2]
        counts[q][(int(date[:4]),int(date[5:7]))].append(v)
    def describe(locations):
        out = []
        for q in sorted(locations):
            d = counts[q]
            months = [m for m in range(1,12) if all(d[y,m] for y in YEARS)]
            record = dict(pentad=q,visits=[sum(len(d[y,m]) for m in range(1,12)) for y in YEARS],
                          matched_months=months)
            if months:
                richness = [mean(mean(len(v[5]) for v in d[y,m]) for m in months) for y in YEARS]
                record.update(low_species_per_visit=richness,delta=richness[1]-richness[0])
            out.append(record)
        use = [r for r in out if r["matched_months"]]
        return dict(pentads=out,eligible=len(use),
                    change=mean(r["delta"] for r in use) if use else None)
    pairs = []
    for q in sorted(focal):
        for b in sorted(background):
            months = [m for m in range(1,12) if all(counts[k][y,m] for k in (q,b) for y in YEARS)]
            if not months:
                continue
            year_parts = []
            changes = []
            for k in [q,b]:
                per_year = [mean(mean(len(v[5]) for v in counts[k][y,m]) for m in months) for y in YEARS]
                changes.append(per_year[1]-per_year[0])
            for y in YEARS:
                year_parts.append([[v for m in months for v in counts[k][y,m] if int(v[1][:2],16)%2==half]
                                   for k in (q,b) for half in (0,1)])
            support = [raw_counts(ps) for ps in year_parts]
            scores = [similarity([{s for v in p for s in v[5]} for p in ps]) if supported(c) else None
                      for ps,c in zip(year_parts,support)]
            pairs.append(dict(focal=q,neighbour=b,months=months,richness_changes=changes,
                              difference=changes[0]-changes[1],counts=support,jaccard=scores))
    return dict(focal=describe(focal),background=describe(background),same_month_pairs=pairs)

def run():
    with gzip.open(CACHE/"za_pentad_visits.json.gz","rt") as f:
        visits = json.load(f)
    assert len({v[0] for v in visits})==len(visits)
    grouped = defaultdict(list)
    for v in visits:
        key = (coarse((v[3],v[4])),int(v[2][:4]),int(v[1][:2],16)%2)
        grouped[key].append(v)
    reports = json.loads((HERE/"communities.json").read_bytes())["areas"]
    screen = json.loads((HERE/"screen.json").read_bytes())
    data = {}
    summary = {}
    for route in ROUTES:
        cells = [tuple(e["cell"]) for e in screen[route]["env"]]
        panels = [[grouped[c,y,h] for c in cells for h in (0,1)] for y in YEARS]
        common = set()
        coverage = []
        for i in (0,2):
            sites = [{pentad(v[3],v[4]) for p in ps[i:i+2] for v in p} for ps in panels]
            common |= sites[0]&sites[1]
            coverage.append([len(sites[0]),len(sites[1]),len(sites[0]&sites[1])])
        kept = [[[v for v in p if pentad(v[3],v[4]) in common] for p in ps] for ps in panels]
        summary[route] = dict(coverage_2018_2025_both=coverage)
        for label,years in (("all",panels),("same_pentads",kept)):
            counts = [raw_counts(p) for p in years]
            scores = [similarity([{s for v in half for s in v[5]} for half in ps])
                      if supported(c) else None for c,ps in zip(counts,years)]
            if label=="all":
                for k,y in enumerate(YEARS):
                    original = reports[route]["birds"][str(y)]
                    assert original["counts"]==counts[k] and abs(original["jaccard"]-scores[k])<1e-12
            summary[route][label] = dict(counts=counts,jaccard=scores,visits=[[len(p) for p in ps] for ps in years])
            data[route,label] = years
        summary[route]["matched_site_quarter_visits"] = visit_match(panels,random.Random(20261202))
        summary[route]["pooled_observer_site_quarter"] = pooled_visit_match(panels,random.Random(20261202))
    # Use exactly the same thinning depth before and after restricting to resurveyed sites.
    depth = min(sum(len(v[5]) for v in half) for (r,k),p in data.items()
                if all(supported(c) for c in summary[r][k]["counts"]) for year in p for half in year)
    original_deltas = json.loads((HERE/"communities.json").read_bytes())["contrasts"]["ZA"]["birds"]["rarefied_delta"]
    for label in ["all","same_pentads"]:
        included = {r:data[r,label] for r in ROUTES if all(supported(c) for c in summary[r][label]["counts"])}
        for r,result in record_match(included,depth).items():
            summary[r][label]["equal_records"] = result
            if label=="all":
                assert abs(result["change"]-original_deltas[r])<1e-10, r
    s = json.loads((CACHE/"ZA_knysna_esri.json").read_bytes())
    lo,hi = json.loads((HERE/"site_checks.json").read_bytes())["contiguous_indices"]
    points = [r[-2:] for r in s["positions"] if lo<=r[0]<=hi]
    geometry = shape(json.loads((CACHE/"ZA_knysna.geojson").read_bytes())["geometry"])
    local_response = local(geometry,LineString(points),visits)
    result = dict(years=YEARS,months=list(range(1,12)),draws=DRAWS,
                  all_full_protocol_visits=len(visits),with_no_low_detection=sum(not v[5] for v in visits),
                  routes=summary,local=local_response)
    (HERE/"pentad_results.json").write_text(json.dumps(result,indent=2))
    return result

if __name__=="__main__":
    result = run()
    for r,v in result["routes"].items():
        print(r,v["coverage_2018_2025_both"],[v[k].get("equal_records",{}).get("change") for k in ("all","same_pentads")],
              v["matched_site_quarter_visits"]["change"])
    print(result["local"])
