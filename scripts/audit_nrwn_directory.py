#!/usr/bin/env python3
"""Discover official NRWN shapefile packages from the published directory.
No guessed links; no raw source redistribution; no ecological outcomes."""
import argparse,collections,hashlib,io,json,pathlib,re,urllib.parse,zipfile
from html.parser import HTMLParser
from audit_denmark_canada_rail_history import fetch

ROOT='https://ftp.maps.canada.ca/pub/nrcan_rncan/vector/geobase_nrwn_rfn/'
PORTAL='https://open.canada.ca/data/api/action/package_show?id=ac26807e-a1e8-49fa-87bf-451175a859b8'
PROVINCES=('ab','bc','mb','nb','nl','ns','nt','nu','on','pe','qc','sk','yt')

class Links(HTMLParser):
    def __init__(self):
        super().__init__();self.links=[]
    def handle_starttag(self,tag,attrs):
        if tag=='a':
            href=dict(attrs).get('href')
            if href:self.links.append(href)

def directory(url):
    b,rc=fetch(url,2_000_000);p=Links();p.feed(b.decode('utf-8',errors='replace'))
    links=[]
    for h in p.links:
        u=urllib.parse.urljoin(url,h);q=urllib.parse.urlsplit(u)
        if q.scheme!='https' or q.hostname!='ftp.maps.canada.ca' or not u.startswith(ROOT) or q.query or q.fragment or u==url:continue
        if not q.path.startswith(urllib.parse.urlsplit(url).path):continue
        links.append(u)
    return sorted(set(links)),rc

def discover():
    b,rc=fetch(PORTAL,8_000_000);j=json.loads(b)
    if j.get('success') is not True:raise ValueError('Federal catalogue unavailable')
    v=j['result']
    if v.get('id')!='ac26807e-a1e8-49fa-87bf-451175a859b8' or ROOT not in [r.get('url') for r in v.get('resources',[])]:raise ValueError('Official source changed')
    todo=[(ROOT,0)];seen=set();dirs={};zips=[];other=[]
    while todo:
        u,depth=todo.pop(0)
        if u in seen:continue
        if len(seen)>=45:raise ValueError('Bounded directory traversal exceeded')
        seen.add(u)
        try:links,r=directory(u)
        except Exception as e:
            dirs[u]={'error':type(e).__name__,'message':str(e)[:200]};continue
        dirs[u]={'receipt':r,'links':links}
        for x in links:
            low=x.lower()
            if low.endswith('.zip'):
                zips.append(x)
            elif low.endswith('/') and depth<3:
                n=low[len(ROOT):].strip('/').split('/')[-1]
                if not re.search(r'^(doc|docs|documentation|index|kml|gml|kmz|pdf|metadata|xml|fgdb|geodatabase)$',n):
                    todo.append((x,depth+1))
            else:other.append(x)
    zips=sorted(set(zips))
    # Primary inventory: links with explicit shp/shapefile indicators.
    shp=[x for x in zips if re.search(r'(^|[/_\-.])(shp|shapefile)([/_\-.]|$)',x.lower())]
    return {'version':'nrwn-official-directory-inventory-v1','catalogue_receipt':rc,'license':v.get('license_title'),'directory_receipts':dirs,'all_zip_links':zips,'explicit_shapefile_archives':shp,'other_links':sorted(set(other))[:100],'status':'shapefile_inventory_found' if shp else 'no_explicit_shapefile_archive_discovered','limits':['Only published HTTPS directory links followed; no source completeness assumed before archive inventory and schema checks.','No raw data or imagery exported.']}

def main():
    p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args()
    try:r=discover()
    except Exception as e:r={'version':'nrwn-official-directory-inventory-v1','status':'blocked','error':type(e).__name__,'message':str(e)[:300]}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(r,indent=2,ensure_ascii=False));print(json.dumps(r,ensure_ascii=False),flush=True)
if __name__=='__main__':main()
