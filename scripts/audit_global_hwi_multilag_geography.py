"""Geographic influence and matched-survey audit of the frozen global multi-lag HWI result.

All analysis uses saved pair-level outcomes. Fixed distance/environment/effort
design from the previous audit; no model or threshold search. Continent-specific
models require >=100 pairs, >=8 informative blocks and effective information >=5.
Separate continent deletion (influence) from independent within-continent estimates.
"""
import argparse,json,math
from collections import defaultdict
from pathlib import Path
import numpy as np
from scipy.stats import t
from threadpoolctl import threadpool_limits
from analyze_hwi_centre_state_annual_bridge import load,FRAME_SHA,YEARS,CROSS,key,summ
from analyze_hwi_rail_axial_orientation import endpoint_fit,bbs_rows
from analyze_hwi_multilag_context import build
from audit_global_hwi_multilag_effort import (enrich,BASE,EFF_GAP,QUAD,MULTI_SHA,GUILD_SHA,FULL23_SHA,FULL25_SHA)
from audit_bbs_multilag_fixed_effect_bridge import estimate,describe

EFF_SHA="6e747d3fd67dc9ff549abaae4c6378ff3796e1a7a4e152612333b48be3482341"
FIELDS=BASE+EFF_GAP
TARGETS=("low","high","difference")

def counts(rows):
    one=[r for r in rows if r["year"]==2023]
    b={r["block"] for r in one}
    assert len(rows)==len(one)*3
    return {"pairs":len(one),"adjacent":sum(int(r["adjacent"]) for r in one),
            "blocks":len(b),"cells":len({r[k] for r in one for k in ("a","b")})}

def get_fit(rows,fields,target,gate=True):
    qa=counts(rows)
    if gate and (qa["pairs"]<100 or qa["blocks"]<8):
        return None,dict(qa,status="insufficient pair or block support")
    z=estimate(rows,fields,target,endpoint_fit)
    if z is None:return None,dict(qa,status="rank deficient")
    if gate and (min(x[0] for x in z[3])<8 or min(x[1] for x in z[3])<5):
        return None,dict(qa,status="insufficient contrast information",information=z[3])
    return z,dict(qa,**describe(*z))

def difference_fit(a,b):
    # a minus b, align block keys including disjoint support.
    va,sa,ka,ia=a;vb,sb,kb,ib=b
    kk=sorted(set(ka)|set(kb))
    z=np.zeros((len(YEARS),len(kk)))
    ix={k:i for i,k in enumerate(kk)}
    z[:,[ix[k] for k in ka]]+=sa
    z[:,[ix[k] for k in kb]]-=sb
    if not (set(ka)&set(kb)):
        # Preserve each independent sample's own finite-block correction.
        cov=np.array(summ(va,sa,ka)["annual_covariance"])+np.array(summ(vb,sb,kb)["annual_covariance"])
        v=float((va-vb).mean());se=float(np.sqrt(cov.sum())/len(YEARS))
        q={"estimate":v,"se":se,"annual":(va-vb).tolist(),"annual_covariance":cov.tolist(),"interval95":[v-1.96*se,v+1.96*se]}
    else:
        assert ka==kb
        q=summ(va-vb,z,kk)
    n=min(min(v[0] for v in ia),min(v[0] for v in ib))
    h=t.ppf(.975,n-1)*q["se"]
    return dict(q,t_interval95=[q["estimate"]-h,q["estimate"]+h],
                df=n-1,shared_blocks=len(set(ka)&set(kb)))

def one_model(rows,fields):
    ans={};fits={}
    for target in TARGETS:
        fit,ans[target]=get_fit(rows,fields,target)
        if fit is not None:fits[target]=fit
    if len(fits)==3:
        np.testing.assert_allclose(fits["low"][0]-fits["high"][0],fits["difference"][0],atol=1e-10,rtol=0)
    return fits,ans

def run(frame,multilag,guild,annual,split,effort,out):
    f=load(frame,FRAME_SHA,"frozen_hwi_537_frame.json")
    old=load(guild,GUILD_SHA,"bird_avonet_guilds.json")
    d=load(multilag,MULTI_SHA,"global_hwi_multilag_pairs.json")
    p23=load(annual,FULL23_SHA,"observer_annual_beta.json")
    p25=load(split,FULL25_SHA,"observer_split_beta.json")
    previous=load(effort,EFF_SHA,"global_hwi_multilag_effort.json")
    assert all(q["obs_sha256"]==old["obs_sha256"] and q["taxa_sha256"]==old["taxa_sha256"] and q["split_seed"]==old["split_seed"] for q in (p23,p25))
    full={y:p23["pairs"][y]["birds"] for y in YEARS[:2]};full["2025"]=p25["pairs"]["200000"]["birds"]
    rows,qa=build([r for y in YEARS for r in d["years"][y]],f)
    assert qa=={"adjacent":537,"nonadjacent":1330,"ambiguous_environment_gap_excluded":21}
    assert enrich(rows,f,old,full)==28998
    allfit,res=one_model(rows,FIELDS)
    for k in TARGETS:
        oldval=previous["results"]["endpoint_effort"][k]
        assert abs(res[k]["estimate"]-oldval["estimate"])<1e-10
        np.testing.assert_allclose(res[k]["annual_covariance"],oldval["annual_covariance"],atol=1e-10,rtol=0)
    # Block tuple contains continent name then two coordinates.
    continents=sorted({r["block"][0] for r in rows})
    assert set(continents)=={"Africa","Asia","Europe","North America","Oceania","South America"}
    ans={"method":"Exact previous 1867-pair endpoint FE effort model replay. Leave-one-continent and leave-one-block influence; continent-only fits require >=100 pairs, >=8 informative blocks and effective information >=5. Same 3 annual fits, equal block weights; scores clustered across years. BBS/photo paired comparison on exactly common cell pairs and same environmental model without survey-specific effort covariates. No claim of continent-general replication or causal dispersal; exploratory sensitivity.",
         "full":res,"continent_omissions":{},"continent_only":{},"block_omissions":{}}
    for c in continents:
        a=[r for r in rows if r["block"][0]==c]
        b=[r for r in rows if r["block"][0]!=c]
        _,ans["continent_omissions"][c]=one_model(b,FIELDS)
        _,ans["continent_only"][c]=one_model(a,FIELDS)
        ans["continent_only"][c]["support"]=counts(a)
    # Exact deletions; only HWI difference, fixed design.
    for k in sorted({r["block"] for r in rows}):
        a=[r for r in rows if r["block"]!=k]
        fit,e=get_fit(a,FIELDS,"difference")
        ans["block_omissions"][str(k)]=e
    # Geographic contrast between North America and the remainder on the same design.
    na=[r for r in rows if r["block"][0]=="North America"]
    non=[r for r in rows if r["block"][0]!="North America"]
    af,ar=one_model(na,FIELDS);bf,br=one_model(non,FIELDS)
    ans["north_vs_other"]={"north_america":ar,"other_continents":br,
                           "difference":{k:difference_fit(af[k],bf[k]) for k in TARGETS if k in af and k in bf}}
    # The survey comparison is matched by pair and year, not merely continent.
    bbs,bqa=build(bbs_rows(),f)
    assert bqa=={"adjacent":182,"nonadjacent":517}
    idx={(key(r),r["year"]):r for r in rows}
    missing=[(key(r),r["year"]) for r in bbs if (key(r),r["year"]) not in idx]
    assert not missing
    photo=[]
    for r in bbs:
        q=idx[key(r),r["year"]]
        assert q["block"]==r["block"]
        assert all(abs(float(r[k])-float(q[k]))<1e-10 for k in BASE)
        photo.append(q)
    assert counts(photo)==counts(bbs)
    pf,pr=one_model(photo,BASE);sf,sr=one_model(bbs,BASE)
    paired={}
    for k in TARGETS:
        if k not in pf or k not in sf:continue
        z=difference_fit(pf[k],sf[k])
        # With identical regressors, the explicit outcome difference must
        # reproduce the paired coefficient and cluster-score covariance.
        delta=[dict(r,delta=idx[key(r),r["year"]][k]-r[k]) for r in bbs]
        v=estimate(delta,BASE,"delta",endpoint_fit);assert v is not None
        np.testing.assert_allclose(z["annual"],v[0],atol=1e-10,rtol=0)
        np.testing.assert_allclose(z["annual_covariance"],summ(v[0],v[1],v[2])["annual_covariance"],atol=1e-10,rtol=0)
        paired[k]=z
    ans["matched_bbs_photo"]={"support":counts(bbs),"photo":pr,"bbs":sr,"photo_minus_bbs":paired}
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(ans,indent=2,allow_nan=False))
    def slim(x):
        return {k:v for k,v in x.items() if k in ("estimate","t_interval95","annual","information","status","pairs","blocks","adjacent","cells","df","shared_blocks")}
    def sm(x):
        return {k:slim(v) for k,v in x.items()}
    z={"method":ans["method"],"full":sm(ans["full"]),
       "continent_omissions":{k:sm(v) for k,v in ans["continent_omissions"].items()},
       "continent_only":{k:sm(v) for k,v in ans["continent_only"].items()},
       "north_vs_other":{k:sm(v) for k,v in ans["north_vs_other"].items()},
       "matched_bbs_photo":{k:sm(v) if k!="support" else v for k,v in ans["matched_bbs_photo"].items()}}
    q=[v for v in ans["block_omissions"].values() if "estimate" in v]
    z["block_omissions"]={"estimated":len(q),"total":len(ans["block_omissions"]),
                          "positive":int(sum(v["estimate"]>0 for v in q)),
                          "interval_positive":int(sum(v["t_interval95"][0]>0 for v in q)),
                          "range":[min(v["estimate"] for v in q),max(v["estimate"] for v in q)] if q else None}
    print("GEOGRAPHIC_RESULT "+json.dumps(z,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("frame","multilag","guild","annual","split","effort","out"):p.add_argument("--"+k,type=Path,required=True)
    with threadpool_limits(limits=1):run(**vars(p.parse_args()))
