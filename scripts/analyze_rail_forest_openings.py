"""Compare openings between two forest flanks on railway and paired off-rail transects."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np

DOCS = Path(__file__).resolve().parents[1]/"docs"/"railway_edges"
HASH = "be956af3c98be9b527c1af3001fbd17d99896c1595b081ad18c3986f775673e6"


def measure(transect):
    all_cover = transect["all_open"]
    broad, natural = [transect[k]["two_sided"] for k in ("all_open","natural_open")]
    assert broad in (0,1) and natural in (0,1) and natural <= broad
    assert broad == all_cover["open_center"] * all_cover["both_forested"]
    return np.array([broad, natural, broad-natural])


def summarize(rows):
    labels = sorted({r["status_class"] for r in rows})
    blocks = sorted({tuple(r["block1000"]) for r in rows})
    count = np.zeros((len(blocks),len(labels)))
    total = np.zeros((len(blocks),len(labels),2,3))
    for r in rows:
        b = blocks.index(tuple(r["block1000"]))
        s = labels.index(r["status_class"])
        total[b,s,0] += measure(r["measurement"])
        total[b,s,1] += np.mean([measure(c) for c in r["controls"]],axis=0)
        count[b,s] += 1
    common = np.all(count>0,axis=1)
    units = np.divide(total,count[:,:,None,None],out=np.zeros_like(total),where=count[:,:,None,None]>0)
    overlap = count.min(axis=1)
    def estimate(ids):
        n = count[ids].sum(axis=0)
        rates = total[ids].sum(axis=0)/n[:,None,None]
        diff = rates[:,0]-rates[:,1]
        d = units[ids,:,0]-units[ids,:,1]
        if not overlap[ids].sum():
            comp = np.full(3,np.nan)
        else:
            comp = np.average(d[:,0]-d[:,1],axis=0,weights=overlap[ids])
        return np.vstack((rates[0],diff[0],rates[1],diff[1],comp))
    est = estimate(np.arange(len(blocks)))
    rng = np.random.default_rng(20261202)
    values = np.stack([estimate(rng.integers(len(blocks),size=len(blocks))) for _ in range(3999)])
    cis = np.nanquantile(values,[.025,.975],axis=0)
    names = [f"{status}_{k}" for status in labels for k in ("on","off","on_minus_off")]
    names.append("first_minus_second_shared_block_excess")
    estimates = {k:{"value":est[i].tolist(),"lower":cis[0,i].tolist(),"upper":cis[1,i].tolist()}
                 for i,k in enumerate(names) if i < 6 or common.sum() >= 20}
    return dict(labels=labels,sites=count.sum(axis=0).astype(int).tolist(),
                on_events=total[:,:,0].sum(axis=0).astype(int).tolist(),
                off_events=(2*total[:,:,1].sum(axis=0)).astype(int).tolist(),
                blocks=(count>0).sum(axis=0).tolist(),common_blocks=int(common.sum()),
                overlap_equivalents=int(overlap.sum()),finite_bootstraps=np.isfinite(values).sum(axis=0).tolist(),
                estimates=estimates)


def run(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==HASH
    with ZipFile(path) as archive:
        source=json.loads(archive.read("global_railkm_local_background.json"))
    eligible = [r for r in source["rows"] if r.get("controls") is not None]
    assert len(eligible)==838 and all(len(r["controls"])==2 for r in eligible)
    assert len({(r["status_class"],r["draw"]) for r in eligible})==838
    forest = [r for r in eligible if all(x["all_open"]["both_forested"]==1
                                         for x in [r["measurement"],*r["controls"]])]
    out = dict(source_artifact=15484409995, source_zip_sha256=HASH,
               definitions=["all_open","shrub_grass_bare","crop_built_dependent"],
               original_counts=dict(Counter(r["status_class"] for r in source["rows"])),
               all=summarize(eligible), all_three_both_forested=summarize(forest))
    (DOCS/"rail_forest_openings.json").write_text(json.dumps(out,indent=2,allow_nan=False),encoding="utf8")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("archive",type=Path)
    run(ap.parse_args().archive)
