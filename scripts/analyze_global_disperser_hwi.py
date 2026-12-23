"""Observer-disjoint, three-year HWI contrast within and between worldwide bird guilds."""
import argparse
import json
from pathlib import Path
from zipfile import ZipFile
import duckdb
import numpy as np
import pandas as pd
from analyze_seasonal_rail_resources import ACTIVE,INACTIVE,halves,guild_groups,get_edge,safe_fit


def main(args):
    with ZipFile(args.frame) as z:
        frame=json.loads(z.read(z.namelist()[0]))
    rows=frame['years']['2023']
    assert len(rows)==537
    db=duckdb.connect()
    db.execute("SET threads=3")
    db.read_parquet(str(args.source/'birds.parquet')).create_view('obs')
    db.read_parquet(str(args.source/'traits.parquet')).create_view('traits')
    ids=db.sql("select distinct observer from obs").df()
    ids['half']=[halves(n) for n in ids.observer]
    db.register('splits',ids)
    documented=pd.read_csv(args.links)[['bird']].drop_duplicates()
    db.register('documented',documented)
    db.execute("""create table panel as select cell,sp,observer,half,0 local_season,
          "Hand-Wing.Index"<21 low,"Trophic.Niche" diet,bird is not null documented
          from obs join traits on obs.sp=traits.taxon_id join splits using(observer)
          left join documented on traits.name=documented.bird""")
    sql={"fruit":"diet='Frugivore'","other":"diet IS NOT NULL AND diet<>'Frugivore'",
         "recorded":"documented","unlisted":"NOT documented"}
    groups={g:guild_groups(db,q) for g,q in sql.items()}
    base=[k for k in frame['model_fields'] if not k.startswith(('g0_','g1_')) and
          'log_observ' not in k and 'log_species' not in k]
    results={}
    for focal,comparison in [('fruit','other'),('recorded','unlisted')]:
        usable=[]
        for r in rows:
            u,v=[get_edge(r,0,groups[g]) for g in (focal,comparison)]
            if u is None or v is None:
                continue
            efforts={k:(u[k]+v[k])/2 for k in u if k not in ('outcome','low','high')}
            usable.append(dict(r,**efforts,focal=u['outcome'],comparison=v['outcome'],
                               contrast=u['outcome']-v['outcome']))
        table={}
        if usable:
            for tag,rr in (("all",usable),("outside_Europe",[r for r in usable if r['continent']!='Europe'])):
                table[tag]={k:safe_fit(rr,base+list(efforts),k,{ACTIVE:1,INACTIVE:-1}) for k in ('focal','comparison','contrast')}
        else:
            table["boundaries"]=0
        results[focal]=table
    results['records']=db.sql('select count(*) from panel').fetchone()[0]
    results['coverage']=db.sql("select documented, low, count(*) as records, count(distinct sp) as species from panel group by all order by all").df().to_dict('records')
    args.out.write_text(json.dumps(results,indent=2),encoding='utf8')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ('frame','source','links','out'):
        p.add_argument(k,type=Path)
    main(p.parse_args())
