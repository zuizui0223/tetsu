"""Assemble dated rail corridors and active comparison candidates from national linework."""
from pathlib import Path
import json, math, zipfile
from concurrent.futures import ThreadPoolExecutor
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
import networkx as nx
from shapely.geometry import shape, LineString, mapping
from pyproj import Transformer
from scipy.spatial import cKDTree

HERE=Path(__file__).resolve().parent
WORK=HERE.parents[3]
CACHE=WORK/"canopy_world"
CACHE.mkdir(exist_ok=True)
AU="https://services-ap1.arcgis.com/ypkPEy1AmwPKGNNv/arcgis/rest/services/Railway_Lines_vw/FeatureServer/0"
NZ="https://services6.arcgis.com/eqX2HMCD3H8MUs6Q/arcgis/rest/services/NZ_Rail_Network/FeatureServer/0"
BC="https://delivery.maps.gov.bc.ca/arcgis/rest/services/whse/bcgw_pub_whse_basemapping/MapServer/44"
ZA="https://dpmegis.dpme.gov.za/arcgis/rest/services/Geospatial_Data_Layers/MapServer/9"
WC="https://gis.westerncape.gov.za/server2/rest/services/SpatialDataWarehouse/Transportation/MapServer/0"

# Last regular service year, named source subset, endpoint anchors; station anchors snap to linework.
# Bounds restrict the query extent, endpoints delimit the analysed track exactly as saved below.
ROUTES={
 "AU_nsw":(2004,AU,"name='CASINO MURWILLUMBAH RAILWAY'",None,(153.262,-28.807),(153.53,-28.685)),
 "AU_tas":(None,AU,"name='NORTH EAST LINE'","146.9,-41.5,147.9,-41.0",(147.14,-41.27),(147.51,-41.16)),
 "NZ_stratford":(2009,NZ,"upper(LINESECTIO) LIKE '%STRATFORD%'",None,(174.286,-39.338),(175.258,-38.786)),
 "NZ_wairoa":(2012,NZ,"LINESECTIO='Palmerston North - Gisborne Line'",None,(177.418,-39.03),(177.918,-38.816)),
 "CA_courtenay":(2011,BC,"SUBDIVISION1_NAME='Victoria' AND TRACK_CLASSIFICATION='Main'","-125.1,49.29,-124.2,49.75",(-124.31,49.311),(-125.003,49.686)),
 "CA_alberni":(2002,BC,"SUBDIVISION1_NAME='Port Alberni' AND TRACK_CLASSIFICATION='Main'",None,(-124.31,49.311),(-124.847,49.307)),
 "JP_ginga":(2006,"N05","ふるさと銀河線",None,(143.452,42.922),(143.748,43.468)),
 "AU_coast":(0,AU,"name='NORTH COAST RAILWAY'","151.3,-32.8,153.15,-29.55",(151.56,-32.74),(152.97,-29.7)),
 "NZ_main":(0,NZ,"LINESECTIO='North Island Main Trunk'",None,(175.393,-40.082),(175.154,-37.673)),
 "NZ_east":(0,NZ,"LINESECTIO='East Coast Main Trunk'",None,(175.272,-37.789),(176.737,-38.067)),
 "NZ_dargaville":(2014,NZ,"LINESECTIO='Dargaville Branch'",None,(173.8674,-35.9412),(174.1993,-35.9341)),
 "NZ_midland":(0,NZ,"LINESECTIO='Midland Line'",None,(172.3653,-43.5777),(171.3447,-42.4368)),
 "NZ_wairarapa":(0,NZ,"LINESECTIO='Wairarapa Line'",None,(174.7851,-41.2646),(175.8135,-40.4456)),
 "NZ_otago":(1990,"https://services.arcgis.com/CXBb7LAjgIIdcsPt/arcgis/rest/services/TIO_NZCycleTrail/FeatureServer/0","UPPER(cycletrail) LIKE '%OTAGO CENTRAL%'",None,(169.323,-45.179),(170.119,-45.508)),
 "NZ_north":(0,NZ,"LINESECTIO='Main North Line'",None,(172.61,-43.52),(173.68,-42.40)),
 "NZ_south":(0,NZ,"LINESECTIO='Main South Line'",None,(172.61,-43.54),(170.50,-45.88)),
 "CA_yale":(0,BC,"SUBDIVISION1_NAME='Yale' AND TRACK_CLASSIFICATION='Main'",None,(-122.221,49.126),(-121.435,49.849)),
 "ZA_knysna":(2006,ZA,"1=1","22.43,-34.09,23.08,-33.92",(22.472,-33.970),(22.995,-34.040)),
 "ZA_barkly":(2001,ZA,"1=1","26.65,-31.01,27.68,-30.55",(26.70361,-30.69511),(27.0,-30.75835)),
 "ZA_cape":(0,WC,"1=1","18.7,-33.98,21.1,-32.93",(18.97,-33.744),(20.037,-33.34)),
 "ZA_karoo":(1981,WC,"1=1","19.9,-33.70,21.36,-33.18",(20.037,-33.34),(21.267,-33.498)),
 "ZA_bellville":(0,WC,"SAGD_F_DES='Railway Line'","18.39,-34.02,19.08,-33.52",(18.636,-33.90),(18.959,-33.640)),
 "ZA_ore":(0,WC,"SAGD_F_DES='Railway Line'","17.90,-33.11,18.96,-32.22",(17.996,-33.01),(18.65,-32.50)),
 "JP_senmo":(0,"N05","釧網線",None,(144.38,43.00),(144.27,44.02)),
}

def get(u,p):
    s=requests.Session()
    s.mount("https://",HTTPAdapter(max_retries=Retry(total=3,backoff_factor=1,status_forcelist=[429,500,502,503,504])))
    r=s.get(u,params=p,timeout=75);r.raise_for_status();d=r.json()
    if "error" in d: raise ValueError(d["error"])
    return d

def segments(key,info):
    year,url,where,bounds,*_=info
    path=CACHE/(key+"_lines.json")
    if not path.exists():
        if url=="N05":
            with zipfile.ZipFile(WORK/"japan_rail_temporal.zip") as z:
                fs=json.loads(z.read(next(n for n in z.namelist() if "UTF-8/N05-25_RailroadSection2.geojson" in n)))["features"]
            gs=[f["geometry"] for f in fs if f["properties"]["N05_002"]==where and
                (int(f["properties"]["N05_005e"])==year-1 if year else int(f["properties"]["N05_005b"])<=2017 and int(f["properties"]["N05_005e"])>=2024)]
        else:
            p=dict(f="json",where=where,returnIdsOnly="true")
            if bounds:p.update(geometryType="esriGeometryEnvelope",inSR=4326,geometry=bounds)
            ids=sorted(set(get(url+"/query",p)["objectIds"] or []));assert ids,key
            gs=[]
            for i in range(0,len(ids),100):
                d=get(url+"/query",dict(objectIds=",".join(map(str,ids[i:i+100])),f="geojson",outFields="*",outSR=4326,returnGeometry="true"))
                assert len(d["features"])==len(ids[i:i+100]),key
                gs.extend(f["geometry"] for f in d["features"])
        path.write_text(json.dumps(gs,separators=(",",":")))
    return json.loads(path.read_bytes())

def route(key):
    info=ROUTES[key];gs=segments(key,info);start,end=info[-2:]
    epsg=(32600 if start[1]>0 else 32700)+1+int((start[0]+180)//6)
    tf=Transformer.from_crs(4326,epsg,always_xy=True);rev=Transformer.from_crs(epsg,4326,always_xy=True)
    graph=nx.Graph();endpoints=set()
    for g in gs:
        parts=g["coordinates"] if g["type"]=="MultiLineString" else [g["coordinates"]]
        for line in parts:
            pts=[tuple(round(a,1) for a in tf.transform(*p[:2])) for p in line]
            endpoints.update((pts[0],pts[-1]))
            graph.add_weighted_edges_from((a,b,math.dist(a,b)) for a,b in zip(pts,pts[1:]) if a!=b)
    nodes=list(graph);tree=cKDTree(nodes)
    for a in endpoints:
        for i in tree.query_ball_point(a,6):
            b=nodes[i]
            if a!=b:graph.add_edge(a,b,weight=math.dist(a,b))
    ds,ii=tree.query([tf.transform(*p) for p in (start,end)])
    assert max(ds)<3500,(key,ds)
    start_node,end_node=nodes[ii[0]],nodes[ii[1]]
    previous,distances=nx.dijkstra_predecessor_and_distance(graph,start_node,weight="weight")
    if end_node not in previous:raise ValueError("disconnected endpoint anchors for "+key)
    path=[end_node]
    while path[-1]!=start_node:path.append(previous[path[-1]][0])
    path.reverse()
    ln=LineString([rev.transform(*v) for v in path])
    return dict(key=key,stop=info[0],source=info[1],where=info[2],anchor_offsets_m=ds.tolist(),km=LineString(path).length/1000,geometry=mapping(ln))

if __name__=="__main__":
    import sys
    def run(k):
        try:
            d=route(k);(CACHE/(k+".geojson")).write_text(json.dumps(d,separators=(",",":")))
            print(k,round(d["km"],2),d["anchor_offsets_m"],flush=True)
        except Exception as e:print(k,"FAILED",repr(e),flush=True)
    with ThreadPoolExecutor(2) as pool:list(pool.map(run,sys.argv[1:] or ROUTES))
