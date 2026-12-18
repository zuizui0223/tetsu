"""Estimate seasonal low-minus-high HWI and resource contrasts on matched boundaries."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile

import duckdb
import numpy as np
import pandas as pd
from pyproj import Transformer
from scipy.stats import t

ACTIVE = "cross_active_normal"
INACTIVE = "cross_inactive_normal"
SEASONS = ("spring","summer","autumn","winter")
GUILDS = {"all":"TRUE","invertivore":"diet='Invertivore'","fruit_seed":"diet IN ('Granivore','Frugivore')",
          "other_diet":"diet IS NOT NULL AND diet<>'Invertivore'",
          "resident":"migration=1","migrant":"migration=3"}
INVERSE = Transformer.from_crs(6933,4326,always_xy=True)


def latitude(cell):
    return INVERSE.transform(0, -7400000+(cell[1]+.5)*200000)[1]


def season(month, lat):
    return ((month%12)//3 - 1 + (2 if lat<0 else 0))%4


def load_frame(path):
    with ZipFile(path) as z:
        data=json.loads(z.read(z.namelist()[0]))
    frame=data["years"]["2023"]
    assert len(frame)==537
    return [r for r in frame if all(abs(latitude(r[k]))>=23.44 for k in ("a","b"))],data["model_fields"]


def halves(observer):
    return hashlib.blake2b(str(observer).encode(),key=b"tetsu-railstatus-observer-split-v1",digest_size=8).digest()[0]&1


def safe_fit(rows, controls, response, term):
    blocks=np.array([str((r["continent"],tuple(r["block"]))) for r in rows])
    keys,inv,counts=np.unique(blocks,return_inverse=True,return_counts=True)
    support=dict(boundaries=len(rows),blocks=len(keys),continents=dict(Counter(r["continent"] for r in rows)))
    if len(rows)<100 or len(keys)<20:
        return dict(**support,status="insufficient support")
    fields=list(dict.fromkeys([*controls,*term]))
    matrix=np.array([[r[f] for f in fields]+[r[response]] for r in rows],dtype=float)
    for j,n in enumerate(counts):
        mask=inv==j
        matrix[mask]=(matrix[mask]-matrix[mask].mean(axis=0))/np.sqrt(n)
    x,y=matrix[:,:-1],matrix[:,-1]
    varies=sum(np.any(np.abs(x[inv==j,fields.index(ACTIVE)])>1e-9) for j in range(len(keys)))
    support["active_varying_blocks"]=int(varies)
    # Only exposure contrasts require within-block rail-status support.
    limited=varies<20 and any(f in (ACTIVE,INACTIVE) or f.endswith(("_active","_inactive")) for f in term)
    scale=np.linalg.norm(x,axis=0)
    scale[scale<1e-9]=1
    x=x/scale
    contrast=np.array([term.get(f,0.) for f in fields])/scale
    pinv=np.linalg.pinv(x,rcond=1e-9)
    if np.linalg.norm(contrast-contrast@pinv@x)>1e-7:
        return dict(**support,status="unidentified")
    beta=pinv@y
    value=float(contrast@beta)
    scores=np.bincount(inv,weights=(contrast@pinv)*(y-x@beta))
    mult=t.ppf(.975,len(keys)-1)*np.sqrt(len(keys)/(len(keys)-1))
    half=mult*np.linalg.norm(scores)
    return dict(**support,status="exploratory: fewer than 20 active-varying blocks" if limited else "estimated",estimate=value,ci95=[value-half,value+half])


def larval_cells(folder, cells):
    out={}
    for c in cells:
        totals=[]
        for s in ("all","larvae"):
            raw=json.loads((folder/f"{c[0]}_{c[1]}_{s}.json").read_bytes())
            v=np.zeros(4,dtype=int)
            for m,n in raw["months"].items():
                v[season(int(m),latitude(c))]+=n
            totals.append(v)
        all_obs,larvae=totals
        assert (larvae<=all_obs).all()
        for i in range(4):
            if all_obs[i]>=20:
                out[c,i]=int(larvae[i]),int(all_obs[i])
    return out


def guild_groups(db, condition):
    sql="""SELECT cell, local_season, low, half, count(*) n, count(distinct observer) observers,
           list(distinct sp) species FROM panel WHERE """+condition+"""
           GROUP BY ALL HAVING count(*)>=10 AND count(distinct observer)>=3 AND count(distinct sp)>=5"""
    groups={}
    for cell,s,low,half,n,obs,spp in db.execute(sql).fetchall():
        groups[cell,s,low,half]=(set(spp),np.log1p([n,obs,len(spp)]))
    return groups


def get_edge(row,s,groups):
    end=[100*row[k][0]+row[k][1] for k in ("a","b")]
    efforts={}
    outcomes=[]
    for low in (True,False):
        try:
            a,b=[[groups[i,s,low,h] for h in (0,1)] for i in end]
        except KeyError:
            return None
        vals=[]
        for h in (0,1):
            left,right=a[h][0],b[1-h][0]
            vals.append(len(left&right)/len(left|right))
        outcomes.append(np.mean(vals))
        avg=np.mean([u[1] for u in a+b],axis=0)
        gap=np.mean([np.abs(u[1]-v[1]) for u in a for v in b],axis=0)
        for i,name in enumerate(("records","observers","species")):
            efforts[f"{low}_mean_{name}"]=avg[i]
            efforts[f"{low}_diff_{name}"]=gap[i]
    return dict(**efforts,outcome=outcomes[0]-outcomes[1],low=outcomes[0],high=outcomes[1])


def main(args):
    rows,fields=load_frame(args.frame)
    cells={tuple(r[k]) for r in rows for k in ("a","b")}
    resources=larval_cells(args.data/"gbif",cells)
    if args.bird_aggregates and args.bird_aggregates.exists():
        data=json.loads(gzip.decompress(args.bird_aggregates.read_bytes()))
        assert data["edges"]==[[r["a"],r["b"]] for r in rows]
        outcomes={g:{(i,s):v for i,s,v in values} for g,values in data["summaries"].items()}
        record_count=data["record_count"]
        sample=data["temperate_sample"]
    else:
        db=duckdb.connect()
        db.execute("SET memory_limit='1500MB'")
        db.execute("SET threads=3")
        birds=str(args.data/"birds.parquet")
        traits=str(args.data/"traits.parquet")
        db.read_parquet(birds).create_view("birds")
        db.read_parquet(traits).create_view("traits")
        ids=db.sql("select distinct observer from birds").df()
        ids["half"]=[halves(n) for n in ids.observer]
        db.register("splits",ids)
        db.execute("""create table panel as select cell,sp,observer,half, ((month%12)//3+3+
              case when cell%100<37 then 2 else 0 end)%4 local_season,
              "Hand-Wing.Index"<21 low, "Trophic.Niche" diet, Migration migration
              from birds join traits on birds.sp=traits.taxon_id join splits using(observer)""")
        outcomes={}
        for guild,condition in GUILDS.items():
            groups=guild_groups(db,condition)
            by_edge={}
            for i,r in enumerate(rows):
                for s in range(4):
                    e=get_edge(r,s,groups)
                    if e is not None:
                        by_edge[i,s]=e
            outcomes[guild]=by_edge
        record_count=db.sql("select count(*) from panel").fetchone()[0]
        eligible_cells=pd.DataFrame({"cell":[100*c[0]+c[1] for c in cells]})
        db.register("eligible_cells",eligible_cells)
        n,sp,observer=db.sql("select count(*),count(distinct sp),count(distinct observer) from panel join eligible_cells using(cell)").fetchone()
        sample=dict(records=n,species=sp,observers=observer,cells=len(cells))
        if args.bird_aggregates:
            aggregate={"edges":[[r["a"],r["b"]] for r in rows],"record_count":record_count,"temperate_sample":sample,
                       "summaries":{g:[[i,s,v] for (i,s),v in group.items()] for g,group in outcomes.items()}}
            args.bird_aggregates.write_bytes(gzip.compress(json.dumps(aggregate,separators=(",",":")).encode(),mtime=0))
        db.close()
    base=[f for f in fields if not f.startswith(("g0_","g1_")) and not any(v in f for v in ("log_observ","log_species"))]
    contrast={ACTIVE:1,INACTIVE:-1}
    result={"raw_records_on_full_537_frame":record_count,"temperate_sample":sample,"candidate_temperate_boundaries":len(rows),
            "methods":"Pooled 2023-25. Within spatial block, equal block weight, cluster-t intervals. Paired season/guild contrasts use the same boundaries and a common symmetric effort design.","guilds":{}}
    effort=[f for f in next(iter(outcomes["all"].values())) if f not in ("outcome","low","high")]
    def paired(cases,weights):
        records=[]
        for i,r in enumerate(rows):
            if any((i,s) not in outcomes[g] for g,s in cases):
                continue
            obs=[outcomes[g][i,s] for g,s in cases]
            records.append(dict(r,**{k:np.mean([o[k] for o in obs]) for k in effort},
                 y=sum(w*o["outcome"] for w,o in zip(weights,obs))))
        return safe_fit(records,base+effort,"y",contrast)
    for guild in GUILDS:
        cases=[(guild,0),(guild,2)]
        result["guilds"][guild]={name:paired(cases,w) for name,w in
            (("spring",[1,0]),("autumn",[0,1]),("spring_minus_autumn",[1,-1]))}
    for label,g,h in (("diet","invertivore","fruit_seed"),("invertivore_vs_other","invertivore","other_diet"),("migration","resident","migrant")):
        result[label+"_season_interaction"]=paired([(g,0),(g,2),(h,0),(h,2)],[1,-1,-1,1])
    for s in (0,2):
        resource_rows=[]
        for i,r in enumerate(rows):
            a,b=tuple(r["a"]),tuple(r["b"])
            obs=outcomes["all"].get((i,s))
            if obs is None or (a,s) not in resources or (b,s) not in resources:
                continue
            counts=[resources[c,s] for c in (a,b)]
            resource_rows.append(dict(r,**obs,larval_share=min(n/tot for n,tot in counts),
                lepidoptera_effort_mean=np.mean([np.log1p(tot) for n,tot in counts]),
                lepidoptera_effort_gap=abs(np.log1p(counts[0][1])-np.log1p(counts[1][1]))))
        q=np.quantile([r["larval_share"] for r in resource_rows],[.25,.75])
        result[SEASONS[s]+"_larval_fraction"]=dict(quartiles=q.tolist(),
            lower_endpoint_fraction_per_iqr=safe_fit(resource_rows,base+effort+["lepidoptera_effort_mean","lepidoptera_effort_gap"],"outcome",{"larval_share":float(q[1]-q[0])}))
    # Seasonal changes on the same boundary remove constant differences in reporting or habitat.
    changes=[]
    for i,r in enumerate(rows):
        a,b=tuple(r["a"]),tuple(r["b"])
        if any((i,s) not in outcomes["all"] or any((c,s) not in resources for c in (a,b)) for s in (0,2)):
            continue
        spring,autumn=(outcomes["all"][i,s] for s in (0,2))
        pair_counts=[[resources[c,s] for c in (a,b)] for s in (0,2)]
        fraction=[min(n/tot for n,tot in counts) for counts in pair_counts]
        lep=np.log1p([[tot for _,tot in counts] for counts in pair_counts])
        changes.append(dict(r,**{k:spring[k]-autumn[k] for k in effort},
                            fraction_change=fraction[0]-fraction[1],
                            lepidoptera_effort_mean=lep[0].mean()-lep[1].mean(),
                            lepidoptera_effort_gap=abs(lep[0,0]-lep[0,1])-abs(lep[1,0]-lep[1,1]),
                            change=spring["outcome"]-autumn["outcome"]))
    q=np.quantile([r["fraction_change"] for r in changes],[.25,.75])
    result["within_boundary_spring_minus_autumn_resource_change"]=dict(quartiles=q.tolist(),per_iqr=safe_fit(
        changes,base+effort+["lepidoptera_effort_mean","lepidoptera_effort_gap"],"change",{"fraction_change":float(q[1]-q[0])}))
    from build_plant_bird_butterfly import detection,butterfly
    for s in (0,2):
        seasonal_counts={c:json.loads((args.data/"butterflies"/f"{c[0]}_{c[1]}_{s}.json").read_bytes()) for c in cells}
        probabilities={c:detection(v) for c,v in seasonal_counts.items()}
        usable=[]
        for i,r in enumerate(rows):
            obs=outcomes["all"].get((i,s))
            bf=butterfly(tuple(tuple(r[k]) for k in ("a","b")),seasonal_counts,probabilities)
            if obs is not None and bf is not None:
                usable.append(dict(r,**obs,**bf))
        q=np.quantile([r["similarity"] for r in usable],[.25,.75])
        controls=base+effort+["butterfly_"+field+"_"+stat for field in ("records","species") for stat in ("mean","gap")]
        result[SEASONS[s]+"_butterfly_composition"]={"quartiles":q.tolist()}
        for y in ("low","high","outcome"):
            result[SEASONS[s]+"_butterfly_composition"][y]=safe_fit(usable,controls,y,{"similarity":float(q[1]-q[0])})
        group=result[SEASONS[s]+"_butterfly_composition"]
        # Follow-up to the seasonal association: specificity to rail and floristic composition.
        unit=float(q[1]-q[0])
        for r in usable:
            centered=(r["similarity"]-q.mean())/unit
            r["bf_active"]=r[ACTIVE]*centered
            r["bf_inactive"]=r[INACTIVE]*centered
        group["rail_interaction"]=safe_fit(usable,controls+["similarity"],"outcome",{"bf_active":1,"bf_inactive":-1})
        flora_file=Path(__file__).resolve().parents[1]/"docs/railway_edges/plant_bird_bridge_inputs.json.gz"
        plant_rows=json.loads(gzip.decompress(flora_file.read_bytes()))["rows"]
        by_edge={}
        for pr in plant_rows:
            key=tuple(map(tuple,pr["edge"]))
            by_edge.setdefault(key,[]).append(pr["full"]["plant_jaccard"])
        common=[]
        for r in usable:
            measures=by_edge.get((tuple(r["a"]),tuple(r["b"])),[])
            if len(measures)==3:
                common.append(dict(r,annual_flora=np.mean(measures)))
        group["on_floristic_subset"]={label:safe_fit(common,c,"outcome",{"similarity":unit}) for label,c in
                                     (("before",controls),("with_flora",controls+["annual_flora"]))}
    args.output.write_text(json.dumps(result,indent=2),encoding="utf8")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    for name in ("frame","data","output"):
        parser.add_argument(name,type=Path)
    parser.add_argument("--bird-aggregates",type=Path,help="Write or reuse the coarse per-boundary bird summaries")
    main(parser.parse_args())
