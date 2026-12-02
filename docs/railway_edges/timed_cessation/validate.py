"""Check totals against GBIF, archived Spanish overlap, dated phase contrasts and satellite counts."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
import time
from pathlib import Path

import requests
from checklists import DATASET,URL
from observations import HERE,TF


def audit_file(job):
    area,path=job
    x,y,year=map(int,path.name.split(".")[0].split("_"))
    w,b=TF.transform(x*200000-17400000,y*200000-7400000)
    e,n=TF.transform((x+1)*200000-17400000,(y+1)*200000-7400000)
    p=dict(datasetKey=DATASET,decimalLatitude=f"{b},{n}",decimalLongitude=f"{w},{e}",year=year,limit=0)
    if area=="ES":
        p.update(day=15,speciesKey=json.loads((path.parent/"regional_low_keys.json").read_bytes()))
    directory=path.parent/"count_receipts"
    directory.mkdir(exist_ok=True)
    receipt=directory/(path.name+".count")
    if not receipt.exists():
        for attempt in range(6):
            r=requests.get(URL,params=p,timeout=90)
            if r.status_code not in (429,500,502,503,504):
                r.raise_for_status()
                receipt.write_text(str(r.json()["count"]))
                break
            wait=r.headers.get("Retry-After","")
            time.sleep(int(wait) if wait.isdigit() else 5*(attempt+1))
        if not receipt.exists():
            r.raise_for_status()
        time.sleep(.7)
    with gzip.open(path,"rt",encoding="utf8") as f:
        data=json.load(f)
    assert data["fetched"]==int(receipt.read_text()),path
    rec=data["records"]
    assert len(rec)==len({(v[0],v[3]) for v in rec})
    assert all(v[2].startswith(str(year)) for v in rec)
    if area=="ES":
        assert all(v[2][-2:]=="15" for v in rec)
    content=hashlib.sha256(json.dumps(sorted(rec),separators=(",",":")).encode()).hexdigest()
    return dict(area=area,cell=[x,y],year=year,source_count=data["fetched"],eligible_low_hwi=len(rec),
                sha256_sorted_low_records=content)


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--cache",required=True,type=Path)
    args=ap.parse_args()
    jobs=[(area,p) for area,d in (("ES","ebird_es_day15"),("JP","checklists"),("SK","checklists_sanko"))
          for p in sorted((args.cache/d).glob("*.json.gz"))]
    assert len(jobs)==84
    with ThreadPoolExecutor(2) as ex:
        receipts=list(ex.map(audit_file,jobs))
    old=json.loads((HERE.parent/"macro_event_birds_two_year.json").read_bytes())
    now=json.loads((HERE/"result_ES_low.json").read_bytes())
    for role,r in (("stop","closure"),("live","control")):
        for l,p in (("pre","pre"),("early","post")):
            assert abs(old[r][p]["low"]["jaccard"]-now["scores"][role][l]["jaccard"])<1e-12
    first=json.loads((HERE/"first_12_months.json").read_bytes())
    for area,groups in first.items():
        for group,d in groups.items():
            rr=d["periods"]
            vals=[rr[r][s]["jaccard"] for r in ("stop","live") for s in ("before","first12")]
            value=d["before_to_first12"]["jaccard"]
            if None in vals:
                assert value is None
            else:
                a,b,c,e=vals
                assert abs(value-((b-a)-(e-c)))<1e-12
    n_transects=0
    for suf in ("_100m","_100m_sanko"):
        tr=json.loads((HERE/("transects"+suf+".json")).read_bytes())
        summary=json.loads((HERE/("satellite_summary"+suf+".json")).read_bytes())
        for key,r in summary.items():
            npre=1 if key.startswith("SK") else 2
            rows=[v for v in tr if v["route"]==key]
            assert r["total"]==len(rows)
            valid=[v for v in rows if all(c in (2,4,5,7,8,11) for yr in v["cover"] for c in yr)]
            assert r["complete"]==len(valid)
            forest=[v for v in valid if v["cover"][0] in ([5,2,2],[8,2,2],[11,2,2]) and
                    all(s==v["cover"][0] for s in v["cover"][:npre])]
            assert r["open_in_forest"]==len(forest)
            for i,(year,d) in enumerate(r["annual"].items()):
                assert d["sustained_forest_infill"]==sum(i>0 and v["cover"][i]==v["cover"][i-1]==[2,2,2] for v in forest)
            n_transects+=len(rows)
    assert n_transects==8273
    (HERE/"source_checks.json").write_text(json.dumps(dict(accessed="2026-12-02",matched_gbif_counts=receipts,
        spanish_archived_bird_jaccards_replayed=4,verified_100m_transects=n_transects),indent=2))
