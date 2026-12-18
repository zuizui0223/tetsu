"""Follow the butterfly with an explicit feeding record back through the Spanish cells."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import json
from pathlib import Path

from corridor_bird_evidence import AXES, pages
from host_larva_records import HERE, REGIONS, YEARS, PHASES, get, path_for, query
from host_larva_summary import overlap


def compare(job):
    cache, route, phase, years, cell = job
    larvae = json.loads(gzip.decompress(path_for(cache, (route,phase,years,cell,"larvae")).read_bytes()))
    records = [r for r in larvae["rows"] if r["species"] == 5141297]
    p = query(cell, ",".join(map(str,years)))
    del p["facet"], p["facetLimit"]
    p.update(month="4,7",taxonKey=3589153)
    dest = cache/f"festoon_host_{cell[0]}_{cell[1]}_{phase}.json.gz"
    if not dest.exists():
        fresh = pages(p)
        assert all(r["speciesKey"] == 3589153 for r in fresh)
        value = [dict(source=r["references"], date=r["eventDate"][:10], error=r["coordinateUncertaintyInMeters"],
                      lon=r["decimalLongitude"], lat=r["decimalLatitude"]) for r in fresh]
        dest.write_bytes(gzip.compress(json.dumps(dict(query=p,rows=value)).encode()))
    data = json.loads(gzip.decompress(dest.read_bytes()))
    assert data["query"] == p
    hosts = data["rows"]
    return dict(route=route,phase=phase,cell=cell,years=years,larvae=len(records),host_records=len(hosts),
        within_500m_host=sum(AXES[route].band(r)[0]=="rail" for r in hosts),
        within_500m_larva=sum(AXES[route].band(r)[0]=="rail" for r in records),
        same_cell_near_dates=overlap(records,hosts))


def characterize_matches(cell):
    pairs = cell["same_cell_near_dates"]
    if not pairs:
        return
    urls = sorted({url for pair in pairs for url in pair[:2]})
    ids = [url.split("/")[-1] for url in urls]
    people = {}
    distances = []
    obs = get("https://api.inaturalist.org/v1/observations/" + ",".join(ids), {})["results"]
    assert sorted(str(r["id"]) for r in obs) == sorted(ids)
    for r in obs:
        people[str(r["id"])] = r["user"]["id"]
        lat,lon = map(float,r["location"].split(","))
        distances.append(AXES[cell["route"]].band(dict(lat=lat,lon=lon,error=r["positional_accuracy"]))[1]/1000)
    cell["pair_support"] = dict(larval_records=len({p[0] for p in pairs}),host_records=len({p[1] for p in pairs}),
        observers=len(set(people.values())),same_observer_pairs=sum(people[p[0].split("/")[-1]]==
        people[p[1].split("/")[-1]] for p in pairs), route_distance_km=[round(min(distances),1),round(max(distances),1)])


if __name__ == "__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("cache",type=Path)
    args=ap.parse_args()
    with ThreadPoolExecutor(3) as ex:
        result=list(ex.map(compare,[(args.cache,route,phase,years,cell) for route in ("ES_stop","ES_live")
                for phase,years in zip(PHASES,YEARS["ES"]) for cell in REGIONS[route]]))
    for cell in result:
        characterize_matches(cell)
    (HERE/"spanish_festoon_host.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf8")
