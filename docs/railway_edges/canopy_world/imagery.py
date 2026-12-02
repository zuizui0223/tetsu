"""Check primary image acquisition dates at fixed points; cache provider imagery locally for inspection."""
import argparse,io,json,math
from concurrent.futures import ThreadPoolExecutor
from PIL import Image,ImageDraw
from community import CACHE,HERE,session

CONFIG="https://s3-us-west-2.amazonaws.com/config.maptiles.arcgis.com/waybackconfig.json"
SITES={"ZA_knysna":[571,578,585],"NZ_stratford":[436,439,527,534],"AU_nsw":[43,171,203,213]}
def audit(detailed=False):
    api=session();all_layers=api.get(CONFIG,timeout=30).json();side=156
    receipts=[]
    sites={"ZA_knysna":list(range(571,586))} if detailed else SITES
    for route,ids in sites.items():
        raw=json.loads((CACHE/(route+"_esri.json")).read_bytes())
        points={p[0]:p[-2:] for p in raw["positions"]}
        years=[2019,2021,2023,2024,2026] if detailed else [2018,2022,2024,2026]
        sheet=Image.new("RGB",(len(years)*side,len(ids)*(side+22)),"white")
        def check(item):
            site,year=item;lon,lat=points[site]
            layer=next(v for v in all_layers.values() if f"Wayback {year}" in v["itemTitle"])
            z=17 if detailed and year in (2019,2021) else 18
            url=layer["metadataLayerUrl"]+f"/{23-z}/query"
            params=dict(f="json",geometry=f"{lon},{lat}",geometryType="esriGeometryPoint",inSR=4326,
                        returnGeometry="false",outFields="SRC_DATE,SRC_RES,SRC_DESC,MinMapLevel,MaxMapLevel,DrawOrder")
            rr=api.get(url,params=params,timeout=40);rr.raise_for_status()
            rows=[a["attributes"] for a in rr.json()["features"]]
            matching=[v for v in rows if v["MinMapLevel"]<=z<=v["MaxMapLevel"]]
            if not matching:return site,year,None,None
            s=sorted(matching,key=lambda v:v["DrawOrder"])[0]
            count=2**z
            x=(lon+180)/360*count*256;y=(1-math.asinh(math.tan(math.radians(lat)))/math.pi)/2*count*256
            left=int(x)-side//2;top=int(y)-side//2;im=Image.new("RGB",(side,side))
            for col in range(left//256,(left+side-1)//256+1):
                for row in range(top//256,(top+side-1)//256+1):
                    tile=layer["itemURL"].format(level=z,col=col,row=row)
                    h=api.get(tile,timeout=40);h.raise_for_status()
                    im.paste(Image.open(io.BytesIO(h.content)).convert("RGB"),(col*256-left,row*256-top))
            rec=dict(route=route,transect=site,lon=lon,lat=lat,edition=layer["itemTitle"],item=layer["itemID"],zoom=z,
                     metadata_query=rr.url,**s)
            return site,year,rec,im
        with ThreadPoolExecutor(4) as ex:
            for site,year,rec,im in ex.map(check,[(i,y) for i in ids for y in years]):
                if rec is None:continue
                receipts.append(rec);idx=ids.index(site);col=years.index(year)
                a=ImageDraw.Draw(im);mid=side//2
                for dx,dy in [(1,0),(-1,0),(0,1),(0,-1)]:
                    a.line((mid+dx*5,mid+dy*5,mid+dx*10,mid+dy*10),fill="yellow",width=1)
                py=idx*(side+22);px=col*side;sheet.paste(im,(px,py))
                ImageDraw.Draw(sheet).text((px+2,py+side+2),f'{site}  {rec["SRC_DATE"]}',fill="black")
        suffix="_detail" if detailed else ""
        sheet.save(CACHE/(route+suffix+"_visual.jpg"),quality=95)
    (HERE/("detail_dates.json" if detailed else "image_dates.json")).write_text(json.dumps(receipts,indent=1))

if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--detailed",action="store_true")
    audit(ap.parse_args().detailed)
