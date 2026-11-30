#!/usr/bin/env python3
"""Exploratory same-species host-family breadth / upper wingspan / edge affinity.
Reuse exact observation and taxonomy replay. No raw records exported.
"""
import json,sys,math,hashlib
from pathlib import Path
from collections import Counter,defaultdict
import scan_world_railstatus_butterfly_edge_annual as s
import scan_world_railstatus_disturbance_traits as t

AXES=("joint_log_host_families","joint_log_wingspan_upper","joint_edge")
POOL={}
old_load=s.load_lep
old_summary=s.one_summary

def extend_load(names,allowed):
    traits=old_load(names,allowed)
    raw=t.request(t.LEP_ROOT+t.LEP_PATH,cap=8_000_000)
    if hashlib.sha256(raw).hexdigest()!=t.LEP_SHA or t.git_blob_sha(raw)!=t.LEP_BLOB:raise ValueError("LepTraits identity changed")
    cols,rows=t.csv_table(raw)
    if "NumberOfHostplantFamilies" not in cols:raise ValueError("Missing documented host family count")
    matched=t.exact(rows,"Species",names,allowed)
    if set(matched)!=set(traits):raise ValueError("Exact match replay differs")
    n=Counter()
    for taxon,r in matched.items():
        h=t.number(r["NumberOfHostplantFamilies"])
        h=h if h is not None and h>=1 and h.is_integer() else None
        w=traits[taxon]["log_wingspan_upper"]
        e=traits[taxon]["edge_affinity"]
        for k,v in zip(("host","wing","edge"),(h,w,e)):
            n[k]+=int(v is not None)
        ok=h is not None and w is not None and e is not None
        n["joint"]+=int(ok)
        traits[taxon].update(zip(AXES,(math.log(h),w,e) if ok else (None,None,None)))
    POOL.update({"matched":len(traits),"known":dict(n),"source_sha256":t.LEP_SHA})
    print(json.dumps({"host_wing_joint_source":POOL}),flush=True)
    return traits

def extend_summary(v,target,traits,fam,refs):
    q=old_summary(v,target,traits,fam,refs)
    for entry,sp in zip([q["target_full"],*q["target_halves"]],[target[1],*target[4]]):
        z=t.summarize(sp,traits,fam,refs,s.G)
        entry["traits"].update({k:z[k] for k in AXES})
        if len({z[k]["known"] for k in AXES})!=1:raise ValueError("Joint denominator mismatch")
    return q

def outfile():
    return Path(sys.argv[sys.argv.index("--out")+1])

def scan():
    t.TRAITS[s.G]=t.TRAITS[s.G]+AXES
    s.load_lep=extend_load
    s.one_summary=extend_summary
    s.main()
    p=outfile();q=json.loads(p.read_text());q["joint_extension"]={"axes":AXES,"pool":POOL,"rule":"all three source traits known; exact names; integer positive host families; original wingspan gate; unknown excluded"}
    p.write_text(json.dumps(q,allow_nan=False))

def model():
    import analyze_world_railstatus_butterfly_edge_annual as a
    import analyze_world_railstatus_disturbance_traits as d
    b=a.b
    original=a.evaluate
    orig_est=a.estimate
    input_path=Path(sys.argv[sys.argv.index("--annual_edge")+1])
    joint=json.loads(input_path.read_text()).get("joint_extension",{})
    if joint.get("axes")!=list(AXES) or joint.get("pool",{}).get("source_sha256")!=t.LEP_SHA:raise ValueError("Missing audited joint trait extension")

    def rows_for(base,maps,gate,axis,side="full",family=False):
        out={}
        for y in a.YEARS:
            available=[r for r in base if r["key"] in maps[y]]
            aa={k:{r["key"]:r for r in d.attach(available,maps[y],k,gate,family=family,side=side)} for k in AXES}
            common=set.intersection(*(set(x) for x in aa.values()))
            out[y]=[]
            for key in sorted(common):
                row=dict(aa[axis][key])
                if len({aa[k][key]["known_trait_n"] for k in AXES})!=1:raise ValueError("Different joint species support")
                row.update({k:aa[k][key]["trait_value"] for k in AXES})
                out[y].append(row)
        return out

    def estimator(axis,conditional):
        def fit(rows,flex=True,share=False,epoch=2024):
            if share and not conditional:return orig_est(rows,flex=flex,share=share,epoch=epoch)
            if share:raise ValueError("Conditional share not predeclared")
            rr=b.with_epoch(b.local_support(rows),epoch)
            fields=d.GEO+d.CORE+d.CLIMATE+(d.EXTRA if flex else ())+(b.BIO,)
            if conditional:fields+=tuple(k for k in AXES if k!=axis)
            terms=(b.ACTIVE,b.INACTIVE,"log_road_density")
            if len(set(fields))!=len(fields) or not set(terms)<=set(fields):raise ValueError("Frozen model columns differ")
            groups=defaultdict(list)
            for r in rr:groups[r["continent"],r["block"]].append(r)
            variation={k:sum(len({r[k] for r in v})>=2 for v in groups.values()) for k in terms}
            qa={"n_cells":len(rr),"n_blocks":len(groups),"n_varying_blocks":variation,"continents":dict(Counter(r["continent"] for r in rr))}
            if any(v<20 for v in variation.values()):return dict(qa,status="insufficient status variation"),None
            fs={k:d.linear(rr,fields,"trait_value",k) for k in terms}
            if any(v is None for v in fs.values()):return dict(qa,status="insufficient rank or support"),None
            fits={"active":fs[terms[0]],"inactive":fs[terms[1]],"road":fs[terms[2]],
                  "active_minus_inactive":d.combine({k:fs[k] for k in terms[:2]},{terms[0]:1.,terms[1]:-1.}),
                  "active_minus_road":d.combine({k:fs[k] for k in (terms[0],terms[2])},{terms[0]:1.,terms[2]:-1.})}
            return dict(qa,status="estimated",effects={k:d.interval(v) for k,v in fits.items()}),fits
        return fit

    def extended(base,maps,gate,prior):
        # Original edge results remain intact, including exact 2025 model checks.
        result=original(base,maps,gate,prior)
        extra={}
        for axis in AXES:
            native=rows_for(base,maps,gate,axis)
            fit=estimator(axis,False)
            try:
                a.estimate=fit
                main,common=a.compare_years(native)
                family=a.compare_years(rows_for(base,maps,gate,axis,family=True))[0]
                share=a.compare_years(native,share=True)[0]
                loo={c:a.compare_years({y:[r for r in common[y] if r["continent"]!=c] for y in a.YEARS})[0]["earlier_mean"] for c in sorted({r["continent"] for r in common["2025"]})}
                half={i:rows_for(base,maps,gate,axis,side=i) for i in (0,1)}
                m={(y,i):{r["key"]:r for r in half[i][y]} for i in (0,1) for y in a.YEARS}
                keys=set.intersection(*(set(v) for v in m.values()))
                rr={k:b.local_support([v[x] for x in sorted(keys)]) for k,v in m.items()}
                if any({r["key"] for r in v}!={r["key"] for r in rr["2025",0]} for v in rr.values()):raise ValueError("Half support mismatch")
                scores={k:fit(v)[1] for k,v in rr.items()}
                ks=[(y,i) for y in a.YEARS[:2] for i in (0,1)]
                hs={k:d.interval(d.combine({j:scores[j][k] for j in ks},{j:.25 for j in ks})) for k in scores[ks[0]]} if all(scores[j] is not None for j in ks) else None
                a.estimate=estimator(axis,True)
                conditional=a.compare_years(native)[0]
            finally:a.estimate=orig_est
            extra[axis]={"main":main,"family_centered":family,"fixed_total_share":share,"observer_half_n":len(rr["2025",0]),"observer_half_earlier":hs,"conditional_other_CWMs":conditional,"leave_continent_out":loo}
        result["joint_host_wing_edge"]=extra
        return result
    a.evaluate=extended
    a.main()
    p=outfile();q=json.loads(p.read_text())
    q["version"]="railstatus-butterfly-host-wing-joint-v1"
    q["joint_protocol"]={"primary_frame":"100km land80 coverage25, 2023-24 equal-year average on common 2023-25 cells","primary_outcomes":list(AXES[:2]),"contrast":"active-minus-inactive; active-minus-road secondary, differing native exposure scales","decision":"exploratory, no forced sign or threshold changes; both primary axes reported even if null; 50/80 coverage, 200km, land50 sensitivities","limitations":["host-family count is documented dietary breadth, not realized local host availability","upper wingspan is a morphological size proxy, not measured dispersal","CWM conditional associations are not individual-level or causal effects","same source as prior studies"]}
    q["joint_source"]=joint
    p.write_text(json.dumps(q,allow_nan=False))

if __name__=="__main__":
    mode=sys.argv.pop(1)
    if mode=="scan":scan()
    elif mode=="model":model()
    else:raise ValueError("Expected scan or model")
