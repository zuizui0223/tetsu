"""Exploratory BBS analysis. Run from repo root with the pinned avonet.csv as argv[1]."""
import gzip, json, hashlib, sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t

DOCS = Path("docs/railway_edges")
CONTEXT = ["horizontal", "mean_bio1", "diff_bio1", "mean_tree_consensus_fullcell",
           "diff_tree_consensus_fullcell", "mean_log_road_density", "diff_log_road_density"]
CROSS = ["cross_active_normal", "cross_inactive_normal"]

YEARS = (2023,2024,2025)
def read(name):
    return json.loads(gzip.decompress((DOCS / name).read_bytes()))


def presence(s):
    n = s["routes"]
    assert n >= 2
    out = {}
    for guild in ("low", "high"):
        gap = {name: n-count for name, count in s[guild].items()}
        assert all(0 <= a < n for a in gap.values())
        out[guild] = {name: 1 - a*(a-1)/(n*(n-1)) for name, a in gap.items()}
    return out


def similarity(a, b):
    shared = sum(v * b.get(k, 0) for k, v in a.items())
    union = sum(a.values()) + sum(b.values()) - shared
    return shared / union if union else None


def key(edge):
    return tuple(map(tuple, edge))



def support(df):
    unique = df[df.year == YEARS[0]].copy()
    assert len(df) == 3 * len(unique) and df.groupby("edge").year.nunique().min() == 3
    ix = unique.groupby("block")
    return dict(edges=len(unique), cells=len({c for e in unique.edge for c in e}), blocks=len(ix),
                continents=unique.block.map(lambda b: b[0]).value_counts().to_dict(),
                crossing_combinations={f"{int(a)}active_{int(b)}inactive": len(g)
                                       for (a,b),g in unique.groupby(CROSS)},
                varying_crossing_blocks={k:int((ix[k].nunique()>1).sum()) for k in CROSS},
                informative_blocks=int((ix.size()>1).sum()))


def complete(df, fields):
    d = df.dropna(subset=fields)
    return d.groupby("edge", sort=False).filter(lambda g: len(g)==len(YEARS)).copy()


def estimate(df, controls, terms, targets):
    """Partial slopes using within-region-year variation and equal region-year weights."""
    columns = controls + terms + targets
    grouped = df.groupby(["block","year"], sort=False)
    matrix = (df[columns] - grouped[columns].transform("mean")).to_numpy()
    matrix /= np.sqrt(grouped.year.transform("size").to_numpy())[:, None]
    controls_x = matrix[:, :len(controls)]
    joint = matrix[:, len(controls):]
    adj = joint - controls_x @ np.linalg.lstsq(controls_x, joint, rcond=1e-10)[0]
    x = adj[:, :len(terms)]
    if np.linalg.matrix_rank(x, tol=1e-9) < len(terms):
        return None
    return np.linalg.lstsq(x, adj[:,len(terms):], rcond=1e-10)[0]


def associations(df, controls, terms, targets, transform):
    scale = transform(estimate(df, controls, terms, targets))
    grouped = df[df.year==YEARS[0]].groupby("block").size()
    blocks = [k for k,v in grouped.items() if v>1]
    loo = []
    for b in blocks:
        coef = estimate(df[df.block.map(lambda x:x!=b)], controls, terms, targets)
        if coef is not None:
            loo.append(transform(coef))
    result = {"estimable_omissions": len(loo), "informative_blocks":len(blocks)}
    for i,target in enumerate(targets):
        result[target] = []
        for j,v in enumerate(scale[:,i]):
            record = {"estimate":float(v), "interval":None}
            if len(loo)==len(blocks) and len(loo)>2:
                sample = np.stack(loo)[:,j,i]
                se = np.sqrt((len(sample)-1)*np.mean((sample-sample.mean())**2))
                margin = t.ppf(.975,len(sample)-1)*se
                record["interval"] = [v-margin, v+margin]
            result[target].append(record)
    return result




def main():
    path=Path(sys.argv[1])
    assert hashlib.sha256(path.read_bytes()).hexdigest()=="a8f0e0c889a05485f306029433cd45068836324e2bc6cf5b1ed8e34417f3d5fe"
    traits=pd.read_csv(path).set_index("Species1")
    raw=read("bbs_cell_incidences.json.gz")["rows"]
    det={(tuple(r["cell"]),r["year"]):presence(r) for r in raw}
    frame=[]
    for r in read("bbs_landscape_frame.json.gz")["rows"]:
        edge=key(r["edge"])
        if all((c,r["year"]) in det for c in edge):
            a,b=[det[c,r["year"]] for c in edge]
            j=[similarity(a[g],b[g]) for g in ("low","high")]
            if None not in j:
                frame.append(dict(r,edge=edge,block=tuple(r["block"]),original=j[0]-j[1]))
    df=complete(pd.DataFrame(frame),["original"])
    cells={(c,y) for e,y in zip(df.edge,df.year) for c in e}
    names=sorted({n for k in cells for g in det[k].values() for n in g})
    d=traits.loc[names].copy()
    h=d["Hand-Wing.Index"]
    assert d.index.is_unique and not d[["Family1","Hand-Wing.Index","Migration","Habitat","Trophic.Niche"]].isna().any().any()
    for k in det:
        for g in det[k]:
            assert all((traits.at[n,"Hand-Wing.Index"]<21)==(g=="low") for n in det[k][g])
    # Slopes per 10 HWI units toward rounder wings. Family means use the retained species pool.
    fm=h.groupby(d.Family1).transform("mean")
    between=(h.mean()-fm)/10
    within=(fm-h)/10
    eco=pd.DataFrame(dict(migration1=d.Migration.eq(1),forest=d.Habitat.eq("Forest"),
                          invertivore=d["Trophic.Niche"].eq("Invertivore"))).astype(float)
    X=np.column_stack([np.ones(len(d)),between,within])
    Z=np.column_stack([X,eco,d.Migration.eq(2)])
    p={k:np.array([det[k]["low"].get(n,det[k]["high"].get(n,0)) for n in names]) for k in cells}
    low=(h<21).to_numpy()
    rows=[]
    pairs=[]
    for edge,y,orig in zip(df.edge,df.year,df.original):
        a,b=[p[c,y] for c in edge]
        shared=a*b
        union=a+b-shared
        pairs.append((shared,union))
        # Exact additive partition of the original difference. Same group denominators for each split.
        v=np.where(low,shared/union[low].sum(),-shared/union[~low].sum())
        assert abs(v.sum()-orig)<1e-10
        z={}
        for col in eco:
            val=v@eco[col]
            z[col+"_low"]=v[low]@eco.loc[low,col]
            z[col+"_high"]=-v[~low]@eco.loc[~low,col]
            # Difference of low-high Jaccards within trait strata vs their complements.
            j=[]
            for cat in [1,0]:
                for mask in [low,~low]:
                    m=mask & (eco[col].to_numpy()==cat)
                    j.append(shared[m].sum()/union[m].sum() if union[m].sum()>0 else np.nan)
            z[col+"_withinlow"]=j[0]
            z[col+"_withinhigh"]=j[1]
            z[col+"_stratum"]=j[0]-j[1]
            z[col+"_other"]=j[2]-j[3]
            z[col+"_interaction"]=j[0]-j[1]-j[2]+j[3]
            z[col+"_min_union"]=min(union[mask & (eco[col].to_numpy()==cat)].sum() for mask in [low,~low] for cat in [1,0])
            z[col+"_part"]=val
            z[col+"_rest"]=orig-val
            z[col+"_difference"]=2*val-orig
        for prefix,M in [("base",X),("adjusted",Z)]:
            gram=M.T@(union[:,None]*M)
            assert np.linalg.matrix_rank(gram)==len(gram)
            co=np.linalg.solve(gram,M.T@shared)
            z[prefix+"_between"]=co[1]
            z[prefix+"_within"]=co[2]
            z[prefix+"_difference"]=co[1]-co[2]
            z[prefix+"_condition"]=np.linalg.cond(gram)**.5
        rows.append(z)
    out=pd.DataFrame(rows,index=df.index)
    targets=["original"]+[k for k in out if not k.endswith(("_condition","_union","_interaction","_stratum","_other","_withinlow","_withinhigh"))]
    df=pd.concat([df,out],axis=1)
    def transform(x):
        return np.vstack([x,x[0]-x[1]])
    fits=associations(df,CONTEXT,CROSS,targets,transform)
    assert len(df)==546 and abs(fits["original"][2]["estimate"]-.0326)<.00005
    omits=[]
    for block in sorted(df.block.unique()):
        x=estimate(df[df.block.map(lambda b:b!=block)],CONTEXT,CROSS,targets)
        if x is not None:
            omits.append(transform(x)[2])
    ans=dict(min_union={k:float(out[k].min()) for k in out if k.endswith("_union")},support=support(df),species=len(d),families=d.Family1.nunique(),
             multi_species_families=int((d.Family1.value_counts()>1).sum()),
             guilds={k:[int(low@eco[k]),int((~low)@eco[k])] for k in eco},
             max_design_condition=float(out.adjusted_condition.max()),
             order=["active","inactive","active_minus_inactive"],fits=fits,
             omission_ranges={k:[float(min(v)),float(max(v))] for k,v in zip(targets,zip(*omits))})
    ans["stratified"]={}
    for col in eco:
        for minimum in (0,3):
            cols=["original",col+"_withinlow",col+"_withinhigh",col+"_stratum",col+"_other",col+"_interaction"]
            sample=complete(df[df[col+"_min_union"]>minimum],cols)
            if len(sample)==0: continue
            result=dict(support=support(sample))
            if result["support"]["informative_blocks"]>=10 and all(v>=3 for v in result["support"]["varying_crossing_blocks"].values()):
                result["fits"]=associations(sample,CONTEXT,CROSS,cols,transform)
            ans["stratified"][col+"_gt"+str(minimum)]=result
    focus=complete(df,["forest_interaction"])
    ans["forest_block_omissions"]=[]
    for bl in sorted(focus.block.unique()):
        coef=estimate(focus[focus.block.map(lambda b:b!=bl)],CONTEXT,CROSS,["forest_stratum","forest_interaction"])
        if coef is not None: ans["forest_block_omissions"].append(transform(coef)[2].tolist())
    share,un=np.stack(pairs).transpose(1,0,2)
    forest=eco.forest.to_numpy()>0
    ans["forest_family_omissions"]={}
    for fam in sorted(set(d.Family1[forest & low])):
        keep=forest & (d.Family1.to_numpy()!=fam)
        def ratio(mask):
            denom=un[:,mask].sum(axis=1)
            return share[:,mask].sum(axis=1)/np.where(denom>0,denom,np.nan)
        sample=complete(df.assign(reduced=ratio(keep & low)-ratio(keep & ~low)),["reduced","forest_stratum"])
        co=estimate(sample,CONTEXT,CROSS,["forest_stratum","reduced"])
        if co is not None:
            ans["forest_family_omissions"][fam]=[int(sum(forest & low & ~keep)),len(sample)//3,*transform(co)[2].tolist()]
    print(json.dumps(ans,indent=2,allow_nan=False))

if __name__=="__main__":
    main()
