#!/usr/bin/env python3
"""Outcome-blind environmental adjustment support on exact UKBMS rail frame."""
import argparse,collections,hashlib,json,math,os,re,sys,urllib.request,urllib.parse,urllib.error,zipfile
from pathlib import Path
import numpy as np
import audit_ukbms_rail_geometry as uk
from audit_local_butterfly_rail_support import trait_source
RADII=(2000,5000)
STEP=100
ROAD_URL="https://api.os.uk/downloads/v1/products/OpenRoads/downloads?area=GB&format=GeoPackage&redirect="
ROAD_CLASSES={"motorway","a road","b road","classified unnumbered","unclassified","not classified","unknown"}
TILES=148
CAP=1_800_000_000

def input_frame(p):
    q=json.loads(p.read_text())
    if q["version"]!="ukbms-rail-geometry-support-v1" or q["result"]["within_block_sites"]!=884:raise ValueError("wrong rail frame")
    path=Path("source/ukbms");path.mkdir(parents=True,exist_ok=True)
    loc,lr=uk.source("locations",path);idx,ir=uk.source("indices",path);known,tr=trait_source()
    rr,qa=uk.select(loc,idx,known)
    if qa!=q["support"] or tr!=q["trait_source"]:raise ValueError("original support changed")
    prior={r["ordinal"]:r for r in q["sites"]}
    assert len(rr)==len(prior)==900
    for r in rr:
        p=prior[r["ordinal"]]
        if {k:v for k,v in r.items() if k not in ("x","y")}!={k:p[k] for k in r if k not in ("x","y")}:
            raise ValueError("site row replay mismatch")
    return rr,q,{"locations":lr["csv_sha256"],"indices":ir["csv_sha256"]}

def download_road(path):
    req=urllib.request.Request(ROAD_URL,headers={"User-Agent":"tetsu-ukbms-road-exposure/1.0","Accept":"application/zip, application/octet-stream, application/json"})
    with urllib.request.urlopen(req,timeout=120) as r:
        final=urllib.parse.urlsplit(r.geturl())
        h=hashlib.sha256();n=0
        with path.open("wb") as f:
            while True:
                b=r.read(2**20)
                if not b:break
                n+=len(b)
                if n>CAP:raise ValueError("road archive cap exceeded")
                f.write(b);h.update(b)
        rec={"catalogue_url":ROAD_URL,"response_host":final.hostname,"response_path":final.path,"content_type":r.headers.get("Content-Type"),
             "content_disposition":r.headers.get("Content-Disposition"),"last_modified":r.headers.get("Last-Modified"),"etag":r.headers.get("ETag"),"bytes":n,"sha256":h.hexdigest()}
    if not zipfile.is_zipfile(path):
        # Metadata responses are not accepted as source geometry.
        raise ValueError("official road endpoint returned non-ZIP: "+json.dumps(rec))
    return rec

def roads(rows):
    import fiona
    from shapely.geometry import shape,Point
    base=Path("source/osroads");base.mkdir(parents=True,exist_ok=True)
    p=base/"openroads.zip";receipt=download_road(p)
    print(json.dumps({"road_archive_receipt":receipt}),flush=True)
    with zipfile.ZipFile(p) as z:
        members=[n for n in z.infolist() if n.filename.lower().endswith(".gpkg")]
        if len(members)!=1 or members[0].file_size>4_000_000_000:raise ValueError("unexpected national GeoPackage archive")
        name=members[0].filename
        target=base/"road.gpkg";hh=hashlib.sha256()
        with z.open(name) as f,target.open("wb") as o:
            for b in iter(lambda:f.read(2**20),b""):hh.update(b);o.write(b)
        receipt.update(member=name,member_sha256=hh.hexdigest(),member_bytes=target.stat().st_size,zip_members=[v.filename for v in z.infolist()][:50])
    layers=fiona.listlayers(target);candidates=[x for x in layers if re.sub("[^a-z]","",x.lower())=="roadlink"]
    if len(candidates)!=1:raise ValueError("RoadLink layer absent/ambiguous "+str(layers))
    out=[];seen=collections.Counter()
    with fiona.open(target,layer=candidates[0]) as ds:
        if ds.crs.to_epsg()!=27700 or not {"id","road_classification"}<=set(ds.schema["properties"]):
            raise ValueError("unexpected source road layer CRS/schema "+str(ds.schema))
        if len(ds)<1_000_000:raise ValueError("not a national road network")
        receipt.update(layers=layers,layer=candidates[0],features=len(ds),crs=27700,schema=dict(ds.schema))
        print(json.dumps({"road_layer":{k:receipt[k] for k in ("layer","features","crs","schema")}}),flush=True)
        for i,r in enumerate(rows):
            x,y=r["x"],r["y"];point=Point(x,y)
            bufs={R:point.buffer(R,quad_segs=32) for R in RADII}
            tot={R:collections.Counter() for R in RADII};ids=set()
            for feature in ds.filter(bbox=(x-5000,y-5000,x+5000,y+5000)):
                fid=feature["properties"]["id"]
                if not fid or fid in ids:raise ValueError("duplicate or absent source link in site query")
                ids.add(fid)
                cls=uk.norm(feature["properties"]["road_classification"] or "unknown")
                if cls not in ROAD_CLASSES:raise ValueError("undocumented road classification "+cls)
                g=shape(feature["geometry"])
                if g.is_empty or g.geom_type not in ("LineString","MultiLineString"):raise ValueError("invalid road geometry")
                seen[cls]+=1
                for R,buf in bufs.items():
                    if g.intersects(buf):tot[R][cls]+=float(g.intersection(buf).length)/1000
            fields={}
            for R in RADII:
                fields[str(R)]={"total_km":sum(tot[R].values()),"major_km":sum(tot[R][c] for c in ("motorway","a road","b road")),
                                "class_km":{c:tot[R][c] for c in sorted(ROAD_CLASSES)}}
            if fields["2000"]["total_km"]>fields["5000"]["total_km"]+1e-8:raise ValueError("road length nesting")
            out.append({"ordinal":r["ordinal"],"roads":fields})
            if (i+1)%100==0:print(json.dumps({"road_sites":i+1}),flush=True)
    return out,{"source":receipt,"queried_class_counts_not_unique":dict(seen),
        "attribution":"Contains OS data © Crown copyright and database right 2026. Open Government Licence."}

def sample_classes(tiles,lon,lat,cover):
    from rasterio.windows import Window
    groups=collections.defaultdict(list);out=np.zeros(len(lon),dtype=np.uint8)
    for i,(x,y) in enumerate(zip(lon,lat)):
        if not (-180<=x<180 and -90<=y<90):raise ValueError("sample outside source domain")
        groups[math.floor(y/3)*3,math.floor(x/3)*3].append(i)
    for (south,west),ii in sorted(groups.items()):
        key=cover.PREFIX+"ESA_WorldCover_10m_2021_v200_"+cover.tile_name(south,west)+"_Map.tif"
        ds=tiles.open(south,west,key);ix=np.array(ii)
        col,row=(~ds.transform)*(lon[ix],lat[ix]);col=np.floor(col).astype(int);row=np.floor(row).astype(int)
        if np.any(row<0) or np.any(row>=ds.height) or np.any(col<0) or np.any(col>=ds.width):raise ValueError("source pixel outside tile")
        r0=int(row.min());c0=int(col.min())
        arr=ds.read(1,window=Window(c0,r0,int(col.max())-c0+1,int(row.max())-r0+1))
        out[ix]=arr[row-r0,col-c0]
    return out
def landcover(rows,cover):
    from pyproj import Transformer
    import rasterio
    rev=Transformer.from_crs(27700,4326,always_xy=True)
    tiles=cover.Tiles();out=[]
    classes=cover.CLASS
    try:
        with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",GDAL_HTTP_TIMEOUT="45",GDAL_HTTP_MAX_RETRY="1",CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif"):
            for i,r in enumerate(sorted(rows,key=lambda r:(r["block"],r["ordinal"]))):
                x,y=r["x"],r["y"]
                gx=(np.arange(math.floor((x-5000)/STEP),math.ceil((x+5000)/STEP))+.5)*STEP
                gy=(np.arange(math.floor((y-5000)/STEP),math.ceil((y+5000)/STEP))+.5)*STEP
                xx,yy=np.meshgrid(gx,gy);d=np.hypot(xx-x,yy-y);inside=d<=5000
                try:
                    lon,lat=rev.transform(xx[inside],yy[inside])
                    vals=sample_classes(tiles,np.asarray(lon),np.asarray(lat),cover)
                    raster=np.zeros(d.shape,dtype=np.uint8);raster[inside]=vals
                    q={}
                    for R in RADII:
                        mask=d<=R
                        valid=mask&np.isin(raster,list(classes))
                        n=int(valid.sum());nn=int(mask.sum())
                        if n<.95*nn:
                            q[str(R)]={"status":"insufficient_valid_pixels","n":n,"n_expected":nn};continue
                        frac={name:float(np.sum(valid&(raster==c))/n) for c,name in classes.items()}
                        if abs(sum(frac.values())-1)>1e-10:raise ValueError("composition sum")
                        edge=0;den=0;nat=0;dependent=0
                        for a,b,v in ((raster[:,:-1],raster[:,1:],valid[:,:-1]&valid[:,1:]),(raster[:-1,:],raster[1:,:],valid[:-1,:]&valid[1:,:])):
                            aa=(a==10)&np.isin(b,[20,30,40,50,60]);bb=(b==10)&np.isin(a,[20,30,40,50,60])
                            a0=(a==10)&np.isin(b,[20,30,60]);b0=(b==10)&np.isin(a,[20,30,60])
                            edge+=int(np.sum(v&(aa|bb)));nat+=int(np.sum(v&(a0|b0)));den+=int(v.sum())
                        q[str(R)]={"status":"complete","n":n,"n_expected":nn,"fractions":frac,"adjacency_pairs":den,
                                   "forest_open_adjacency":edge/den,"natural_open_adjacency":nat/den,"dependent_open_adjacency":(edge-nat)/den}
                    out.append({"ordinal":r["ordinal"],"landcover":q})
                except Exception as e:out.append({"ordinal":r["ordinal"],"landcover":{str(R):{"status":"source_or_geometry_error","error_type":type(e).__name__} for R in RADII}})
                if (i+1)%100==0:print(json.dumps({"cover_sites":i+1,"tiles":len(tiles.receipts)}),flush=True)
    finally:tiles.close()
    return out,{"tiles":tiles.receipts,"tile_count":len(tiles.receipts),"lattice_m":STEP,"source":"ESA WorldCover 2021 v200","DOI":"10.5281/zenodo.7254221"}

def combine(q,rr,cc):
    original={r["ordinal"]:r for r in q["sites"]};roads={r["ordinal"]:r for r in rr["sites"]};cover={r["ordinal"]:r for r in cc["sites"]}
    if not set(original)==set(roads)==set(cover):raise ValueError("source site support mismatch")
    out=[];result={}
    for k,r in sorted(original.items()):
        out.append({**r,**roads[k],**cover[k]})
    for R in map(str,RADII):
        v=[r for r in out if r["landcover"][R]["status"]=="complete"]
        result[R]={"complete_sites":len(v),"cover_status":dict(collections.Counter(r["landcover"][R]["status"] for r in out)),
                   "rail_support":uk.support(v)["by_radius"][R],
                   "within_block_sites":uk.support(v)["within_block_sites"],"within_block_blocks":uk.support(v)["within_block_blocks"]}
    common=[r for r in out if all(r["landcover"][R]["status"]=="complete" for R in map(str,RADII))]
    return {"version":"ukbms-rail-adjustment-support-v1","result":result,"common_radii_support":uk.support(common),"sites":out,
            "limits":"No butterfly trait outcomes fitted. Exact rail support and public site center, 100m lattice sampling original 10m classes (not wall-to-wall fraction or field edge measurement). Road vector lengths; 2021 cover, 2026 rail/road maps, 2023/24 indices. No precise locations or IDs in output.",
            "attribution":q["attribution"]}

def main():
    p=argparse.ArgumentParser();p.add_argument("mode",choices=("roads","cover","join"))
    for k in ("reference","edge-scripts","helper-scripts","roads","cover","out"):p.add_argument("--"+k,type=Path)
    a=p.parse_args()
    if a.mode=="join":
        q=json.loads(a.reference.read_text());rr=json.loads(a.roads.read_text());cc=json.loads(a.cover.read_text())
        z=combine(q,rr,cc);uk.write(a.out,z);print(json.dumps({k:z[k] for k in ("result","common_radii_support")}),flush=True);return
    rows,q,sha=input_frame(a.reference)
    if a.mode=="roads":rr,receipt=roads(rows)
    else:
        sys.path[:0]=[str(a.edge_scripts.resolve()),str(a.helper_scripts.resolve())]
        import analyze_world_railstatus_local_worldcover as cover
        rr,receipt=landcover(rows,cover)
    z={"version":"ukbms-"+a.mode+"-support-v1","source_members":sha,"receipt":receipt,"sites":rr}
    uk.write(a.out,z)
    print(json.dumps({"mode":a.mode,"sites":len(rr),"complete":{str(R):sum(a.mode=="roads" or r["landcover"][str(R)]["status"]=="complete" for r in rr) for R in RADII}}),flush=True)
if __name__=="__main__":main()
