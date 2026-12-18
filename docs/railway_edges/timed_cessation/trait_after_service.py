"""Reconstruct observed species turnover and track-centre tree cover at three dated events."""
import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path
from statistics import mean

from compare import LABELS, source, traits
from cover import VALID
from observations import HERE, REGIONS, YEARS


def turnover(before, after, trait):
    """Separate the changes in a species-weighted mean around the shared-species mean."""
    a, b = set(before) & trait.keys(), set(after) & trait.keys()
    both = a & b
    out = dict(before=len(a), after=len(b), shared=len(both), before_only=len(a-b), after_only=len(b-a))
    if not both or any(len(s)<20 or len(s)/len(full)<.25 for s,full in ((a,before),(b,after))):
        return out
    mu = mean(trait[n] for n in both)
    added = sum(trait[n]-mu for n in sorted(b-a))/len(b)
    removed = sum(mu-trait[n] for n in sorted(a-b))/len(a)
    before_mean, after_mean = (mean(trait[n] for n in s) for s in (a,b))
    change = after_mean-before_mean
    assert abs(added+removed-change) < 1e-10
    return dict(**out, before_mean=before_mean, after_mean=after_mean, change=change,
                after_only_contribution=added, before_only_contribution=removed)


def returning_observers(rows0, rows1, trait):
    # One species per observer and date. Keep only seasons revisited by that observer.
    panels = []
    for rows in (rows0,rows1):
        panel = defaultdict(list)
        for name, observer, date in sorted(set(tuple(r[:3]) for r in rows)):
            if name in trait:
                panel[observer,(int(date[5:7])-1)//3].append(name)
        panels.append(panel)
    shared = panels[0].keys() & panels[1].keys()
    observers = sorted({key[0] for key in shared})
    known = [len({n for key in shared for n in panel[key]}) for panel in panels]
    result = dict(observers=len(observers), observer_seasons=len(shared), known=known)
    if len(observers)<3 or min(known)<5:
        return result
    deltas = defaultdict(list)
    for key in sorted(shared):
        a,b = (mean(trait[name] for name in panel[key]) for panel in panels)
        deltas[key[0]].append(b-a)
    return dict(**result,change=mean(mean(deltas[o]) for o in observers))


def imagery(rows, periods):
    usable = [r for r in rows if all(c in VALID for triple in r["cover"] for c in triple)]
    length = sum(r["km"] for r in usable)
    out = dict(transects=len(usable),candidate_transects=len(rows),km=length,periods={})
    for phase,ys in zip(LABELS,periods):
        dates = sorted(set(ys) & set(rows[0]["years"]))
        if not dates or not usable:
            continue
        assert all(r["years"]==rows[0]["years"] for r in rows)
        cols = [sum(r["km"]*mean(r["cover"][r["years"].index(y)][c]==2 for y in dates)
                    for r in usable)/length for c in range(3)]
        out["periods"][phase] = dict(years=dates,center=cols[0],flanks=mean(cols[1:]),
                                     center_minus_flanks=cols[0]-mean(cols[1:]))
    return out


def run(cache):
    look = traits(cache)["plants"]
    frozen = json.loads((HERE/"full_calendar_flora.json").read_bytes())
    transects = []
    for name in ("transects_100m.json","transects_100m_sanko.json"):
        transects.extend(json.loads((HERE/name).read_bytes()))
    out = {}
    hashes = {}
    for area,periods in YEARS.items():
        images = {r:imagery([t for t in transects if t["route"]==area+"_"+r],periods) for r in ("stop","live")}
        result = dict(land_cover=images,comparisons={})
        for phase,ys in zip(LABELS[1:],periods[1:]):
            detail = {}
            for r in ("stop","live"):
                detail[r] = []
                for cell in REGIONS[area+"_"+r]:
                    lists = []
                    for years in (periods[0],ys):
                        filename = "_".join(map(str,(*cell,*years)))+".json"
                        contents = (cache/"flora"/filename).read_bytes()
                        hashes[filename] = hashlib.sha256(contents).hexdigest()
                        names = json.loads(contents)
                        assert names and len(names)==len(set(names))
                        lists.append(names)
                    records = [source(cache,area,cell,years,"plants") for years in (periods[0],ys)]
                    detail[r].append({key:dict(turnover=turnover(*lists,trait),
                                               observers=returning_observers(*records,trait)) for key,trait in look.items()})
            cover_deltas = [images[r]["periods"][phase]["center_minus_flanks"]
                            -images[r]["periods"]["pre"]["center_minus_flanks"] for r in ("stop","live")]
            contrasts = {}
            for key in look:
                def contrast(endpoint,metric):
                    vals = [[row[key][endpoint].get(metric) for row in detail[r]] for r in ("stop","live")]
                    if any(v is None for pair in vals for v in pair):
                        return None
                    return mean(vals[0])-mean(vals[1])
                components = {k:contrast("turnover",k) for k in
                              ("change","after_only_contribution","before_only_contribution")}
                original = frozen[area]["change_difference"][phase][key]
                assert (original is None and components["change"] is None) or abs(original-components["change"])<1e-10
                contrasts[key] = dict(**components,matched_observer_season=contrast("observers","change"))
            result["comparisons"][phase] = dict(cells=detail,traits=contrasts,
                                                 relative_tree_change=cover_deltas[0]-cover_deltas[1])
        out[area] = result
    (HERE/"trait_after_service.json").write_text(json.dumps(dict(events=out,inventory_sha256=hashes),
                                                            indent=2,allow_nan=False),encoding="utf8")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache",type=Path)
    run(parser.parse_args().cache)
