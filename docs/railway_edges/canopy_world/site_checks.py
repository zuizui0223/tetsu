"""Locate the mapped 2017 fire and mapped tunnels against the sampled track, independently of birds."""
import hashlib,json
from shapely.geometry import Point,shape
from shapely.ops import transform,unary_union
from pyproj import Transformer
from land import transects
from routes import CACHE,HERE,get

FIRE="https://services5.arcgis.com/G8Pqo3DzH8fIDN8F/arcgis/rest/services/GRDM_Viewer_WFL1/FeatureServer/34"
TUNNEL="https://services6.arcgis.com/eqX2HMCD3H8MUs6Q/arcgis/rest/services/KiwiRailTunnels/FeatureServer/0"
def run():
    def data(url,bbox):
        params=dict(f="geojson",where="1=1",geometry=bbox,geometryType="esriGeometryEnvelope",spatialRel="esriSpatialRelIntersects",
                    inSR=4326,outSR=4326,outFields="*",returnGeometry="true")
        d=get(url+"/query",params);assert d["features"] and not d.get("exceededTransferLimit")
        return d
    fire=data(FIRE,"22.43,-34.08,23.02,-33.90")
    forest=unary_union([shape(f["geometry"]) for f in fire["features"]])
    line=json.loads((CACHE/"ZA_knysna.geojson").read_bytes())
    rows,pair,counts=transects(line)
    flags={i:[forest.covers(Point(*p)) for p in pts] for i,c,pts in rows}
    run_flags=[flags[j] for j in range(571,586)]
    nz=json.loads((CACHE/"NZ_stratford_esri.json").read_bytes())
    tubes=data(TUNNEL,"174.50,-39.3,174.8,-39.10")
    tm=Transformer.from_crs(4326,2193,always_xy=True)
    tunnel=transform(tm.transform,unary_union([shape(f["geometry"]) for f in tubes["features"]]))
    dist={p[0]:round(tunnel.distance(Point(*tm.transform(*p[-2:])))) for r,p in zip(nz["classes"],nz["positions"]) if r[:2]==["OFF","OFF"]}
    for key,d in [("ZA_fire_polygon",fire),("NZ_stratford_tunnels",tubes)]:
        (CACHE/(key+".json")).write_text(json.dumps(d,separators=(",",":")))
    receipt=dict(fire_layer=FIRE,fire_feature_ids=[f["properties"].get("FID") for f in fire["features"]],
                 sampled_centres_inside=sum(v[0] for v in flags.values()),sampled_centres_total=len(flags),
                 contiguous_indices=[571,585],inside_counts_centre_and_flanks=list(map(sum,zip(*run_flags))),
                 nominal_open_flanks=0,converted_flanks=0,tunnel_layer=TUNNEL,distance_m_from_tunnel=dist)
    esri=json.loads((CACHE/"ZA_knysna_esri.json").read_bytes())
    receipt["burn_by_initially_open_centre"]={s:dict(initially_open=0,tree_2023_24=0) for s in ("inside","outside")}
    for p,r in zip(esri["positions"],esri["classes"]):
        if r[0][0]==r[1][0]=="O":
            group=receipt["burn_by_initially_open_centre"]["inside" if flags[p[0]][0] else "outside"]
            group["initially_open"]+=1
            group["tree_2023_24"]+=int(r[6][0]==r[7][0]=="F")
        if 571<=p[0]<=585:
            for j in (1,2):
                if r[0][j]==r[1][j]=="O":
                    receipt["nominal_open_flanks"]+=1
                    receipt["converted_flanks"]+=int(r[6][j]==r[7][j]=="F")
    (HERE/"site_checks.json").write_text(json.dumps(receipt,indent=1))
    print(receipt)

if __name__=="__main__":run()
