#!/usr/bin/env python3
"""Observation-first corridor support. Fixed November archive; no trait effect fitting."""
import argparse, collections as C, hashlib, json, math, time
from pathlib import Path
from functools import lru_cache
import numpy as np
import shapely
from shapely import wkb
from shapely.geometry import box, LineString
from shapely.ops import transform
from shapely.strtree import STRtree
from pyproj import CRS, Transformer
import audit_global_three_label_biological_nov27 as bio
import audit_global_three_label_overlap_sample as geo
import analyze_global_three_label_overlap_built_center as stage2
from build_global_Overture_physical_connector_components_v361 import validate_files
from sample_entire_global_GERS_railkm_WGS84_v368b import stream_source_rails
from scan_world_railstatus_verified_plant_size import parse_scaled,add_size

LABELS=geo.GROUPS
OTHER="other_or_ineligible"
CLASSES=(*LABELS,OTHER)
NEAR=100.; FAR_LOW=300.; FAR_HIGH=500.; GUARD=2.; MAX_U=25.
SEARCH=FAR_HIGH+MAX_U+GUARD
CELL=10000
BATCH=50000
OBS_SHA="f3f7984f5e67990608e6e596bfc8fe578196c09cb7fb9e8e85f978136258c96e"
TAXA_SHA="5f6da0abd757044c140f82b909aa2dde6bf80bcfec05a96fd8638684fb71d69c"
NOBS=293598420
INV=Transformer.from_crs(6933,4326,always_xy=True)
XMAX=abs(geo.EQ.transform(180.,0.)[0])
YMAX=abs(geo.EQ.transform(0.,75.)[1])
def frame_boxes(chosen):
    out=[]
    for x,y in chosen:
        a,b=max(-XMAX,x*geo.BLOCK),max(-YMAX,y*geo.BLOCK)
        c,d=min(XMAX,(x+1)*geo.BLOCK),min(YMAX,(y+1)*geo.BLOCK)
        if a>=c or b>=d:raise ValueError("Unexpected frozen block domain")
        west,south=INV.transform(a,b);east,north=INV.transform(c,d)
        if not all(map(math.isfinite,(west,south,east,north))):raise ValueError("Frame inverse failed")
        out.append(box(west-.04,south-.02,east+.04,north+.02))
    return out

def index_rails(paths,chosen):
    boxes=frame_boxes(chosen);frame=STRtree(boxes)
    lines=[];labels=[];qa=C.Counter();unsafe_tiles=set()
    for row in stream_source_rails(paths):
        qa["source_rows"]+=1
        g=wkb.loads(bytes(row["geometry"]))
        if g.geom_type!="LineString" or g.is_empty:raise ValueError("Malformed original rail")
        a,b,c,d=g.bounds
        if not all(map(math.isfinite,(a,b,c,d))) or a< -180 or c>180 or b< -90 or d>90:raise ValueError("Invalid source coordinates")
        if c-a>180:
            # Conservatively exclude each intersecting selected degree tile of the
            # original bbox; do not project an antimeridian chord or silently lose it.
            qa["dateline_rows"]+=1
            for j in frame.query(box(a-.04,b-.02,c+.04,d+.02)):
                u,v,w,z=boxes[j].bounds
                for ix in range(math.floor(max(a-.04,u)),math.floor(min(c+.04,w))+1):
                    for iy in range(math.floor(max(b-.02,v)),math.floor(min(d+.02,z))+1):
                        unsafe_tiles.add((ix,iy))
            continue
        if not len(frame.query(g)):continue
        k,block,why=geo.eligible(row,g)
        if k is None or block not in chosen:k=OTHER
        lines.append(g);labels.append(k);qa["indexed_"+k]+=1
    if qa["source_rows"]!=geo.SOURCE_N:raise ValueError("Incomplete rail source")
    if not all(qa["indexed_"+k] for k in LABELS):raise ValueError("Missing target label")
    print(json.dumps({"rail_index":dict(qa),"unsafe_dateline_tiles":len(unsafe_tiles)},allow_nan=False),flush=True)
    return STRtree(lines),np.asarray(labels,dtype=object),unsafe_tiles

class TileIndex:
    def __init__(self,tree,labels,unsafe):
        self.tree,self.labels,self.unsafe=tree,labels,unsafe
    @lru_cache(maxsize=48)
    def tile(self,ix,iy):
        if (ix,iy) in self.unsafe:return None
        # Only |latitude|<=75, longitude not within .05 degrees of dateline.
        # .04/.02-degree margins exceed SEARCH even at the latitude limit.
        envelope=box(ix-.04,iy-.02,ix+1.04,iy+1.02)
        ids=self.tree.query(envelope)
        if not len(ids):return None
        p=Transformer.from_crs(4326,CRS.from_proj4(
            f"+proj=aeqd +lat_0={iy+.5} +lon_0={ix+.5} +datum=WGS84 +units=m +no_defs"),always_xy=True)
        by=C.defaultdict(list)
        for i in ids:
            g=self.tree.geometries[i].intersection(envelope)
            if g.is_empty:continue
            # Projection of stored lon/lat polyline, not exact geodesic segment distance.
            g=transform(p.transform,shapely.segmentize(g,.002))
            if not g.is_empty:by[self.labels[i]].append(g)
        return p,{k:STRtree(v) for k,v in by.items()}
    def distances(self,tile,lon,lat):
        entry=self.tile(*tile)
        ds=np.full((len(lon),len(CLASSES)),np.inf)
        if entry is None:return ds
        p,trees=entry
        x,y=p.transform(lon,lat);pts=shapely.points(x,y)
        for i,k in enumerate(CLASSES):
            if k not in trees:continue
            ij,d=trees[k].query_nearest(pts,max_distance=SEARCH,return_distance=True,all_matches=False)
            ds[ij[0],i]=d
        return ds

def classify(ds,u):
    """Return unique label and distance role, or reject. Guard is a design margin."""
    j=int(np.argmin(ds));d=float(ds[j])
    if j==len(LABELS) or not math.isfinite(d):return None
    if any(v<=FAR_HIGH+u+GUARD for i,v in enumerate(ds) if i!=j):return None
    if d+u+GUARD<=NEAR:return LABELS[j],"near"
    if d-u-GUARD>=FAR_LOW and d+u+GUARD<=FAR_HIGH:return LABELS[j],"control"
    return None

def summarize(data,maps):
    # data[(cell,label,group,year,observer)] = [near bucket, control bucket].
    # Match the same observer-year within a cell and label before summarizing.
    cells=C.defaultdict(lambda:[bio.bucket(),bio.bucket()])
    matched=C.Counter();raw=C.Counter()
    for (cell,k,g,y,o),pair in data.items():
        for i,z in enumerate(pair):raw[g,k,i]+=z[0]
        if not all(z[0] for z in pair):continue
        matched[g,k]+=1
        for i,z in enumerate(pair):
            dst=cells[cell,k,g][i];dst[0]+=z[0];dst[1].update(z[1]);dst[2].add(o)
    ans={}
    for g in bio.GROUPS:
        b=C.defaultdict(C.Counter);per=C.defaultdict(C.Counter)
        for (cell,k,t),pair in cells.items():
            if t!=g:continue
            ss=[bio.summarize(z,g,maps[g]) for z in pair]
            per[k]["matched_cells"]+=1
            per[k]["near_records"]+=ss[0]["records"];per[k]["control_records"]+=ss[1]["records"]
            per[k]["near_gate"]+=ss[0]["pass"];per[k]["control_gate"]+=ss[1]["pass"]
            if all(s["pass"] for s in ss):
                per[k]["both_gate"]+=1
                b[(cell[0]//100,cell[1]//100)][k]+=1
        common=[v for v in b.values() if all(v[k] for k in LABELS)]
        equiv=sum(min(v[k] for k in LABELS) for v in common)
        by={k:{**dict(per[k]),"raw_near":raw[g,k,0],"raw_control":raw[g,k,1],
               "matched_observer_year_cells":matched[g,k],
               "both_gate_blocks":sum(v[k]>0 for v in b.values())} for k in LABELS}
        gate=(len(common)>=20 and equiv>=100 and all(by[k].get("both_gate",0)>=50 and by[k]["both_gate_blocks"]>=20 for k in LABELS))
        ans[g]={"by_label":by,"common_blocks":len(common),"overlap_cell_equivalents":equiv,"gate":gate}
    return ans

def scan_obs(a,idx,chosen):
    ref=json.loads(a.reference.read_text())
    if ref["version"]!="railstatus-disturbance-trait-cells-v1" or not ref["exact_full_and_split_replay"]:raise ValueError("Wrong reference")
    client=bio.traits.source_client();bio.install_source(client)
    canonical,_,sha=bio.traits.taxonomy(client)
    if sha!=TAXA_SHA:raise ValueError("November taxonomy SHA changed")
    names,allowed,fam,roots=bio.traits.taxonomy_metadata(client,canonical,sha)
    if roots!=ref["source"]["target_roots"]:raise ValueError("Taxonomy root drift")
    maps={"plants":bio.traits.load_life(names["plants"],allowed["plants"]),"insects":bio.traits.load_lep(names["insects"],allowed["insects"])}
    scaled,qa_size=parse_scaled(bio.traits.fetch_fig(25600650,45643398,bio.traits.SIZE_SHA))
    qa_size.update(add_size(maps["plants"],scaled,names["plants"],allowed["plants"]))
    pool={g:sum(v.get(bio.AXES[g]) is not None for v in maps[g].values()) for g in bio.GROUPS}
    if pool!={"plants":5505,"insects":2597}:raise ValueError("Trait coverage drift")
    del names,scaled
    # Degree-tile coarse admission from frozen block boxes; exact block/cell from EPSG:6933.
    tiles=set()
    for z in frame_boxes(chosen):
        x,y,w,h=z.bounds
        for i in range(math.floor(x),math.floor(w)+1):
            for j in range(math.floor(y),math.floor(h)+1):tiles.add((i,j))
    pending=C.defaultdict(list);data={};qa=C.Counter();n=0
    def flush():
        nonlocal n
        for tile,v in pending.items():
            lon=np.asarray([r[0] for r in v]);lat=np.asarray([r[1] for r in v])
            ds=idx.distances(tile,lon,lat)
            xx,yy=geo.EQ.transform(lon,lat)
            for r,d,x,y in zip(v,ds,xx,yy):
                if (math.floor(x/geo.BLOCK),math.floor(y/geo.BLOCK)) not in chosen:continue
                qa["in_frame_precise_target"]+=1
                _,_,u,g,t,o,yr=r
                h=classify(d,u)
                if h is None:continue
                k,role=h;cell=(math.floor(x/CELL),math.floor(y/CELL))
                key=(cell,k,g,yr,o)
                if key not in data:data[key]=[bio.bucket(),bio.bucket()]
                bio.add(data[key][0 if role=="near" else 1],t,o)
                qa[g+"|"+k+"|"+role]+=1
        pending.clear();n=0
    rr,raw,stream=bio.traits.open_original_source(client,"observations.csv.gz",bio.traits.OBS_ETAG,bio.traits.OBS_BYTES)
    fields=set(rr.fieldnames or [])
    if not {"observer_id","latitude","longitude","positional_accuracy","taxon_id","quality_grade","observed_on"}<=fields:raise ValueError("Observation schema drift")
    start=time.monotonic()
    try:
        for r in rr:
            qa["rows"]+=1
            if qa["rows"]%bio.traits.PROGRESS_EVERY_SOURCE_ROWS==0:
                print(json.dumps({"scan":dict(qa),"seconds":round(time.monotonic()-start,1)}),flush=True)
            y=r["observed_on"][:4]
            if y not in bio.YEAR_SETS["pooled"] or not r["observed_on"].startswith(y+"-") or r["quality_grade"].strip().lower().replace(" ","_").replace("-","_")!="research":continue
            try:lon,lat=float(r["longitude"]),float(r["latitude"])
            except (ValueError,TypeError):continue
            if not (math.isfinite(lon) and math.isfinite(lat) and -179.95<lon<179.95 and -75<=lat<=75):continue
            tile=(math.floor(lon),math.floor(lat))
            if tile not in tiles or tile in idx.unsafe:continue
            qa["candidate_tile_records"]+=1
            if bio.obscured(r,fields):continue
            try:t=canonical.get(int(r["taxon_id"]))
            except (ValueError,TypeError):continue
            if t is None:continue
            g,t=t
            if g not in bio.GROUPS or t not in allowed[g]:continue
            try:u=float(r["positional_accuracy"]);o=int(r["observer_id"])
            except (ValueError,TypeError):continue
            if not math.isfinite(u) or not 0<=u<=MAX_U:continue
            pending[tile].append((lon,lat,u,g,t,o,y));n+=1
            if n>=BATCH:flush()
        flush()
    finally:stream.close()
    if qa["rows"]!=NOBS or raw.bytes!=bio.PIN["observations.csv.gz"]["bytes"] or raw.hash.hexdigest()!=OBS_SHA:raise ValueError("November observation archive mismatch")
    for key in bio.PIN:bio.verify_head(client,key)
    return summarize(data,maps),dict(qa),{"obs_sha256":OBS_SHA,"taxa_sha256":sha,"trait_known_pool":pool,"trait_audit":qa_size,
        "explicit_geoprivacy_fields":sorted(fields&{"geoprivacy","taxon_geoprivacy","coordinates_obscured"})}

def selftest():
    assert classify([50,np.inf,np.inf,np.inf],25)==("active_candidate","near")
    assert classify([99,np.inf,np.inf,np.inf],0) is None
    assert classify([50,520,np.inf,np.inf],25) is None
    assert classify([np.inf,400,np.inf,np.inf],25)==("disused","control")
    assert classify([np.inf,np.inf,490,np.inf],25) is None
    assert classify([np.inf,np.inf,50,100],0) is None
    tree=STRtree([LineString([(0,0),(.01,0)]),LineString([(0,.005),(.01,.005)])])
    idx=TileIndex(tree,np.asarray([LABELS[0],OTHER],dtype=object),set())
    d=idx.distances((0,0),np.asarray([.005]),np.asarray([.0001]))
    assert 10<d[0,0]<12 and d[0,3]>500
    maps={"plants":{i:{"woody":0.,"height_nonwoody":1.} for i in range(10)},"insects":{}}
    data={}
    for o in range(3):
        pair=[bio.bucket(),bio.bucket()]
        for z in pair:
            for t in range(10):bio.add(z,t,o)
        data[((0,0),LABELS[0],"plants","2024",o)]=pair
    assert summarize(data,maps)["plants"]["by_label"][LABELS[0]]["both_gate"]==1
    assert not summarize(data,maps)["plants"]["gate"]

def main():
    p=argparse.ArgumentParser()
    for k in ("rail-dir","census","geometry","reference","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true");a=p.parse_args();selftest()
    if a.self_test:return
    old=stage2.read_zip(a.geometry,stage2.GEOM_SHA,"global_three_label_overlap_geometry.json")
    paths=validate_files(a.rail_dir,json.loads(a.census.read_text()))
    by,qa=geo.scan(paths);available,chosen=geo.select_blocks(by)
    if qa!=old["population"] or len(available)!=142 or len(chosen)!=48 or geo.digest(chosen)!=stage2.FRAME_SHA:raise ValueError("Frozen map frame mismatch")
    chosen=set(chosen)
    tree,labels,unsafe=index_rails(paths,chosen)
    ss,counts,source=scan_obs(a,TileIndex(tree,labels,unsafe),chosen)
    out={"version":"global-three-label-observation-first-support-v1","frame_sha256":stage2.FRAME_SHA,"source":source,"qa":counts,
         "summary":ss,"limits":["Observation-conditioned new estimand; same 48 macro blocks but full eligible mapped lines, not probability-point replication.",
         "100m near vs 300-500m nearest-rail control; <=25m reported uncertainty plus 2m design margin; projected stored polyline distances, not surveyed or exact geodesic distances.",
         "Different/unknown label within 500m+uncertainty+margin rejected, including excluded/nonconventional mapped lines; conservative dateline exclusions.",
         "10km equal-area cells, same observer and year within label, both distance bands; >=3 observers and prior trait coverage gates per band. >=50 matched supported cells/20 blocks per label and >=100 overlap cells/20 common blocks.",
         "No trait means, contrasts, species absences, population abundance, cessation timing or causality. 2026 map vs 2023-25 observations; no raw coordinates, cells, taxa or observer IDs exported."]}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,allow_nan=False,indent=2))
    print(json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
