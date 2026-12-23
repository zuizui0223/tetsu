"""Find 500-m closure candidates on the existing ten dated non-European routes."""
import argparse
import json
from pathlib import Path
from zipfile import ZipFile

from pyproj import Geod

from analyze_hwi_directional_sites import DOCS, cover_class
from hwi_directional_sources import sample_cover, sha

GEOD=Geod(ellps="WGS84")


def main(cache,out):
    archive=DOCS/"canopy_world"/"satellite_inputs.zip"
    windows={}; samples=set(); prim={}
    with ZipFile(archive) as z:
        for name in sorted(n for n in z.namelist() if n.endswith("_esri.json")):
            r=json.loads(z.read(name))
            if not r["stop"]:
                continue
            key=r["key"]; pts=r["positions"]; years=r["years"]; values=r["classes"]
            initial=[years.index(y) for y in (2017,2018)]
            recent=[years.index(y) for y in (2023,2024)]
            centers=[all(s[t][0]=="O" for t in initial) and all(s[t][0]=="F" for t in recent) for s in values]
            cuts={}
            for i in range(1,len(pts)-1):
                if pts[i+1][0]-pts[i-1][0]!=2:
                    continue
                lon,lat=pts[i][-2:]
                bearing,_,dist=GEOD.inv(*pts[i-1][-2:],*pts[i+1][-2:])
                if dist==0:
                    continue
                cuts[i]=[(lon,lat)]+[tuple(round(v,7) for v in GEOD.fwd(lon,lat,bearing+b,30)[:2]) for b in (-90,90)]
            candidate=[]
            for i in range(len(pts)-4):
                ids=range(i,i+5)
                if sum(centers[i:i+5])<4 or not all(j in cuts for j in ids):
                    continue
                if len({tuple(pts[j][1:3]) for j in ids})!=1 or pts[i+4][0]-pts[i][0]!=4:
                    continue
                samples.update((y,*xy) for j in ids for xy in cuts[j] for y in (2017,2018,2023,2024))
                candidate.append(i)
            prim[key]=(r,cuts,candidate)
    cover,tiles=sample_cover(samples,cache,geographic=True)
    for key,(r,cuts,cand) in prim.items():
        accepted=[]
        for i in cand:
            category,audit=cover_class([cuts[j] for j in range(i,i+5)],cover,2024)
            if category=="closed_former":
                accepted.append(i)
        # Overlapping windows are one search location, not independent closures.
        groups=[]
        for i in accepted:
            if groups and i<=groups[-1][-1]+5:
                groups[-1].append(i)
            else:
                groups.append([i])
        windows[key]={"stop_year":r["stop"],"transects":len(r["positions"]),
                      "center_candidates":len(cand),"eligible_windows":len(accepted),
                      "reaches":[{"start_index":r["positions"][g[0]][0],"windows":len(g),
                                 "centers":[v[-2:] for v in r["positions"][g[0]:g[-1]+5]]} for g in groups]}
    out.write_text(json.dumps({"archive_sha256":sha(archive),"tiles":tiles,"routes":windows},
                              indent=2,allow_nan=False)+"\n",encoding="utf8")
    print([(k,len(r["reaches"])) for k,r in windows.items()])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();main(a.cache,a.out)
