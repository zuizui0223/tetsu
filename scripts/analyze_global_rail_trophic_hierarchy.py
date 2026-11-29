#!/usr/bin/env python3
"""One common-landscape trophic comparison, reusing verified annual diet counts.
Primary: do the two rail status contrasts and road contrast differ in the
conditional insect-richness slope for invertivores relative to granivores?
All insects are a candidate prey-pool proxy, not observed prey or herbivores.
"""
import argparse,json,math,hashlib
from pathlib import Path
from collections import Counter,defaultdict
from analyze_world_railstatus_bird_diet_insect_temporal import *
from analyze_world_railstatus_bird_diet_insect_temporal import annual_model as previous_annual_model
from analyze_world_railstatus_coupling_climate import climate_extra,EXTRA as CLIMATE_EXTRA
import numpy as np
MODS=(b.ACTIVE,b.INACTIVE,"log_road_density")
GUILDS_TO_REPORT=("plants","insects","granivore","invertivore")
MIN_BLOCKS=20

def direct(rr,fields):
    # Identical covariate/effort columns and common support for all levels.
    # Outcome log1p observed richness, not total richness or biomass.
    f={}
    for group in GUILDS_TO_REPORT:
        for m in MODS:
            halves={}
            for i in (0,1):
                target=f"{group}_{i}_species" if group in ("plants","insects") else f"d{int(group=='invertivore')}_{i}_species"
                v=linear(rr,fields,target,m)
                if v is None:return None
                halves[i]=v
            f[group,m]=combine(halves,{0:.5,1:.5})
    ans={}
    for group in GUILDS_TO_REPORT:
        for name,w in contrasts().items():
            ans[group+"__"+name]=combine({m:f[group,m] for m in w},w)
    # Direct comparisons across levels are paired, not a comparison of p values.
    for low,high in (("plants","insects"),("granivore","invertivore"),("insects","invertivore")):
        for k in ("active_minus_inactive","active_minus_road"):
            ans[high+"_minus_"+low+"__"+k]=combine({0:ans[high+"__"+k],1:ans[low+"__"+k]},{0:1.,1:-1.})
    return ans

def contrasts():
    return {"active":{MODS[0]:1.},"inactive":{MODS[1]:1.},"road":{MODS[2]:1.},
            "active_minus_inactive":{MODS[0]:1.,MODS[1]:-1.},
            "active_minus_road":{MODS[0]:1.,MODS[2]:-1.}}

def fits(rows,flex=True,epoch=2024,extra=CLIMATE_EXTRA):
    rr=b.with_epoch(b.local_support(rows),epoch)
    fields=fields_for(("insects",),flex)+DEFF+(DFLEX if flex else ())+extra
    if len(set(fields))!=len(fields) or not set(MODS)<=set(fields):raise ValueError("frozen field mismatch")
    groups=defaultdict(list)
    for r in rr:groups[r["continent"],r["block"]].append(r)
    nvar={m:sum(len({r[m] for r in q})>1 for q in groups.values()) for m in MODS}
    qa={"n_cells":len(rr),"n_blocks":len(groups),"varying_blocks":nvar,
        "continents":dict(Counter(r["continent"] for r in rr))}
    if min(nvar.values(),default=0)<MIN_BLOCKS:return dict(qa,status="insufficient infrastructure variation"),None
    f=direct(rr,fields)
    if f is None:return dict(qa,status="direct model insufficient support or rank"),None
    # All lower-order terms included. Resource counts centered at fixed
    # log1p(50) for numerical stability. Both source resources from one
    # observer side; both consumer outcomes from the opposite side.
    fs={}
    for i,j in ((0,1),(1,0),(0,0),(1,1)):
        z=[]
        for r in rr:
            p=r[f"plants_{i}_species"]-math.log1p(50.)
            q=r[f"insects_{i}_species"]-math.log1p(50.)
            s=dict(r,pc=p,ic=q)
            for m in MODS:
                s["p_x_"+m]=p*r[m];s["i_x_"+m]=q*r[m]
            z.append(s)
        full=fields+("pc","ic")+tuple(k+"x_"+m for k in ("p_","i_") for m in MODS)
        # Keep matched baseline controls and both resource-specific modifiers.
        # No post-outcome choices of nonlinear terms or scales.
        ff={}
        for g in (0,1):
            target=f"d{g}_{j}_species"
            gg={}
            for resource,base in (("plant","pc"),("insect","ic")):
                gg[resource+"__baseline_slope"]=linear(z,full,target,base)
                pref="p_x_" if resource=="plant" else "i_x_"
                mm={m:linear(z,full,target,pref+m) for m in MODS}
                if any(v is None for v in mm.values()):
                    return dict(qa,status="interaction rank or support insufficient",direct_effects={k:interval(v) for k,v in f.items()}),None
                for k,w in contrasts().items():gg[resource+"__"+k]=combine({m:mm[m] for m in w},w)
            if any(v is None for v in gg.values()):return dict(qa,status="interaction rank or support insufficient",direct_effects={k:interval(v) for k,v in f.items()}),None
            ff[g]=gg
        fs[i,j]={}
        for k in ff[0]:
            fs[i,j]["granivore__"+k]=ff[0][k]
            fs[i,j]["invertivore__"+k]=ff[1][k]
            fs[i,j]["invertivore_minus_granivore__"+k]=combine({0:ff[0][k],1:ff[1][k]},{0:-1.,1:1.})
    inter={k+"__"+label:combine({ij:v[k] for ij,v in fs.items()},w) for k in fs[0,1] for label,w in TERMS.items()}
    allfits={"direct__"+k:v for k,v in f.items()}
    allfits.update({"resource__"+k:v for k,v in inter.items()})
    return dict(qa,status="estimated",effects={k:interval(v) for k,v in allfits.items()}),allfits

PRIMARY_KEYS=("resource__invertivore_minus_granivore__insect__active_minus_inactive__cross",
              "resource__invertivore_minus_granivore__insect__active_minus_road__cross")
def summarize_years(rr,flex=True,epoch=2024,extra=CLIMATE_EXTRA):
    yrs={};ss={}
    for y in YEARS:yrs[y],ss[y]=fits(rr[y],flex,epoch,extra)
    early=None
    if all(ss[y] is not None for y in YEARS[:2]):
        early={k:interval(combine({y:ss[y][k] for y in YEARS[:2]},{y:.5 for y in YEARS[:2]})) for k in ss[YEARS[0]]}
    return {"years":yrs,"earlier_mean":early,
            "primary_both_positive":early is not None and all(early[k]["interval95_approx"][0]>0 for k in PRIMARY_KEYS)}

def annual_hierarchy(native,expected,ext):
    maps={y:{r["key"]:r for r in v} for y,v in native.items()}
    keys=set.intersection(*(set(v) for v in maps.values()))
    raw={y:b.local_support([maps[y][k] for k in sorted(keys)]) for y in YEARS}
    if any({r["key"] for r in raw[y]}!={r["key"] for r in raw["2025"]} for y in YEARS):raise ValueError("annual support differs")
    if len(raw["2025"])!=expected:raise ValueError("frozen diet support differs")
    # Reproduce the previously reported early insect guild contrast before
    # adding ANY new infrastructure-by-resource interaction.
    f={y:estimate_scores(raw[y],flex=True)[1] for y in YEARS[:2]}
    if any(v is None for v in f.values()):raise ValueError("original diet model not estimable")
    prev=interval(combine({y:f[y]["insect_richness"][GUILD_NAMES[2]]["cross"] for y in f},{y:.5 for y in f}))
    target={401:.114470,498:.151685}[expected]
    if abs(prev["estimate"]-target)>1e-6:raise ValueError("original early diet estimate not replayed")
    rr={y:b.local_support([dict(r,**ext[r["key"]]) for r in raw[y] if r["key"] in ext]) for y in YEARS}
    if any(len(rr[y])!=len(raw[y]) for y in YEARS):raise ValueError("additional climate changed common support")
    primary=summarize_years(rr)
    return {"n_common_cells":expected,"prior_insect_guild_difference_replay":prev,
            "primary":primary,"original_climate":summarize_years(rr,extra=()),
            "linear_effort":summarize_years(rr,flex=False),
            "AGB2020":summarize_years(rr,epoch=2020),
            "leave_continent_out":{c:summarize_years({y:[r for r in rr[y] if r["continent"]!=c] for y in YEARS}) for c in sorted({r["continent"] for r in rr["2025"]})}}

def compact_new(z):
    out={"land":z["land"],"width_m":z["width_m"]}
    for key in ("n_common_cells","prior_insect_guild_difference_replay"):out[key]=z[key]
    p=z["primary"]
    out["primary_both_positive"]=p["primary_both_positive"]
    def select(q):
        if q is None:return None
        return {k:v for k,v in q.items() if (k.startswith("direct__") and k.endswith(("active_minus_inactive","active_minus_road"))) or k in PRIMARY_KEYS or k.startswith("resource__invertivore_minus_granivore__plant__active_minus") and k.endswith("__cross")}
    out["primary_earlier_mean"]=select(p["earlier_mean"])
    out["annual"]={y:{"status":r["status"],"n_cells":r["n_cells"],"effects":select(r.get("effects"))} for y,r in p["years"].items()}
    out["sensitivity"]={k:select(z[k]["earlier_mean"]) for k in ("original_climate","linear_effort","AGB2020")}
    out["continent_omissions"]={c:{k:v for k,v in (r["earlier_mean"] or {}).items() if k in PRIMARY_KEYS} for c,r in z["leave_continent_out"].items()}
    return out

def selftest():
    assert len(PRIMARY_KEYS)==2 and len(set(MODS))==3
    assert contrasts()["active_minus_road"]=={b.ACTIVE:1.,"log_road_density":-1.}
    assert set(TERMS["cross"])=={(0,1),(1,0)}
    assert fits([])[0]["status"]=="insufficient infrastructure variation"

def main():
    p=argparse.ArgumentParser()
    for n in ("insect_annual","prior_insect","diet","diet_model","disjoint","agb","agb_model","split","annual","taxa","plant","rail","status","built","tree","road","population","ne","climate","out"):p.add_argument("--"+n,type=Path,required=True)
    a=p.parse_args();ia,pi,diet,dm,prior,agb,old,src,annual,taxa,plant,rail,status,tree,road,pop=map(b.read,(a.insect_annual,a.prior_insect,a.diet,a.diet_model,a.disjoint,a.agb,a.agb_model,a.split,a.annual,a.taxa,a.plant,a.rail,a.status,a.tree,a.road,a.population))
    checks=b.verify_original_sources(plant,rail);b.verify_replay(taxa,plant)
    if ia["version"]!="railstatus-annual-insect-disjoint-cells-v1" or not ia["exact_2025_full_and_half_replay"] or ia["width_m"]!=200000 or tuple(ia["years"])!=YEARS or any(ia[k]!=src[k] for k in ("obs_sha256","taxa_sha256","split_seed")) or any(ia["source_sha256"][k]!=hashlib.sha256(getattr(a,k).read_bytes()).hexdigest() for k in ("split","diet")):raise ValueError("Annual insect source mismatch")
    if pi["version"]!="railstatus-avonet-diet-insect-conditional-coupling-v1" or pi["diet_source"]!=diet["source"] or pi["biomass_source_sha256"]!=agb["source_sha256"] or any(pi["source_sha256"][k]!=hashlib.sha256(getattr(a,k).read_bytes()).hexdigest() for k in ("diet","diet_model","split","disjoint","agb","agb_model")):raise ValueError("Previous insect diet model mismatch")
    insect_panels={p["land"]:p for p in pi["panels"] if p["width_m"]==200000}
    if diet['version']!='railstatus-avonet-trophic-disjoint-cell-counts-v1' or not diet['exact_full_and_split_cell_replay'] or diet['source']['source_SHA256']!=SOURCE_SHA or any(diet[k]!=src[k] for k in ('obs_sha256','taxa_sha256','split_seed')):raise ValueError('Wrong trophic source')
    if prior['version']!='railstatus-observer-disjoint-plant-bird-biomass-v1' or prior['biomass_source_sha256']!=agb['source_sha256'] or any(prior['source_artifact_sha256'][k]!=hashlib.sha256(getattr(a,k).read_bytes()).hexdigest() for k in ('agb','agb_model','split','annual')):raise ValueError('Wrong previous disjoint model')
    prior_panels={(p['width_m'],p['land']):p for p in prior['panels']}
    if dm['version']!='railstatus-avonet-diet-plant-biomass-coupling-v1' or dm['diet_source']!=diet['source'] or dm['biomass_source_sha256']!=agb['source_sha256']:raise ValueError('Previous diet model mismatch')
    diet_panels={(p['width_m'],p['land']):p for p in dm['panels']}
    if agb["version"]!="railstatus-ESA-CCI-v7-10km-woody-agb-2020-2024-v1" or old["version"]!="railstatus-plant-bird-woody-biomass-association-v1" or old["biomass_source"]!={k:v for k,v in agb.items() if k!="grids"}:raise ValueError("Frozen biomass replay mismatch")
    if src["version"]!="railstatus-four-taxon-observer-split-beta-v1" or not src["exact_grid_replay"] or not src["exact_plant_beta_replay"] or src["split_seed"]!=SALT.decode() or src["split_gate_observations_observers_species"]!=list(MIN_SPLIT) or src["full_gate_observations_observers_species"]!=list(MIN_FULL):raise ValueError("Frozen observer split invalid")
    if annual["version"]!="railstatus-fixed-2025-observer-split-annual-v1" or annual["width_m"]!=200000 or annual["qa"]["rows"]!=288721938 or any(len({src[k],annual[k],taxa[k]})!=1 for k in ("obs_sha256","taxa_sha256")) or annual["split_seed"]!=src["split_seed"]:raise ValueError("Annual source mismatch")
    cand,_=candidate_support(src)
    if annual["candidate_pairs"]!={g:len(cand[g]) for g in GROUPS}:raise ValueError("Frozen annual candidates changed")
    for y in YEARS[:2]:
        for g in GROUPS:
            if not {pair_key(p) for p in annual["pairs"][y][g]}<=cand[g]:raise ValueError("Annual candidates changed")
    if tree["source_file_SHA256"]!=b.EXPECTED_SHA or road["source_zip_MD5"]!=b.MD5 or road["source_zip_SHA256"]!="782fe4b609befbb294528d2b7abce212df4d8f883c07775134fe9a6372dae7d9":raise ValueError("Frozen road/tree mismatch")
    if b.sha_file(a.ne)!=b.ORIGINAL_NE_SHA or b.sha_file(a.climate)!=b.WORLDCLIM_SHA or pop["source_archive_SHA256"]!=b.POP_SHA or pop["relative_population_sum_difference"]>.01:raise ValueError("Frozen map/climate/pop mismatch")
    built,_=b.read_source_builtup(a.built);land,_=b.source_continents(a.ne);raster,mem,_=b.worldclim_tif(a.climate)
    panels=[]
    try:
        scale,_=b.climate_scale(raster)
        for w in (200000,):
            grid=taxa["grids"][str(w)];yr=YEARS
            ps={y:{g:src["pairs"][str(w)][g] if y=="2025" else annual["pairs"][y][g] for g in GROUPS} for y in yr}
            maps={y:{g:extract(ps[y][g]) for g in GROUPS} for y in yr}
            prior_counts={g:{b.key(x):(x["observations"],x["observers"],x["species"]) for x in grid[g]} for g in GROUPS}
            for g in GROUPS:
                if any(prior_counts[g].get(k)!=v[0] for k,v in maps["2025"][g].items()):raise ValueError("2025 exact source replay failed")
            keys={b.key(z) for g in GROUPS for z in grid[g]}|{k for y in yr for g in GROUPS for k in maps[y][g]}
            clim,_=b.source_climate_lookup(land,raster,scale,keys,w)
            ext,climateqa=climate_extra(a.climate,raster,clim,w)
            print(json.dumps({"trophic_climate":climateqa}),flush=True)
            tr=b.make_lookup(tree["source_global_100km_200km_tree_consensus"][str(w)]);rd=b.make_lookup(road["source_global_GRIP4_road_density_by_grid"][str(w)]);pp=b.make_lookup(pop["source_global_GHS_POP2020_by_grid"][str(w)])
            ag20=b.make_lookup(agb["grids"]["2020"][str(w)]);ag24=b.make_lookup(agb["grids"]["2024"][str(w)])
            geo={}
            for y in yr:
                geo[y]={}
                for g in GROUPS:
                    raw=[b.convert(z) for z in grid[g]] if y=="2025" else cells_from_pairs([p for p in ps[y][g] if "split_similarity" in p])
                    rows,_,_=b.original_cell_rows(raw,rail["source_global_gridded_rail_exposure_km_by_cell_width"][str(w)],clim)
                    rows,_=b.inject_built(rows,built[str(w)]);rows,_=b.inject_status(rows,status,w);geo[y][g]=rows
            for gate in b.LAND_THRESHOLDS:
                by={}
                for y in yr:
                    rows={}
                    for g in GROUPS:
                        m,_=b.enrich_cells(geo[y][g],rd,tr,w,gate);m,_=b.join_population(m,pp,rd)
                        rows[g]=[b.flexible(r) for r in m]
                    joined,_=b.join(rows,ag20,ag24,w,rd)
                    bc={r["key"]:r["species"] for r in rows["birds"]}
                    joined=[dict(r,bird_species=bc[r["key"]]) for r in joined]
                    if y=="2025":
                        n,expected=EXPECTED[w][gate];m=b.models(joined,2024)
                        q=m["bird_plant_richness_association"]["effects"]["plant_richness"]["bird_log_richness"]["estimate"]
                        if m["n"]!=n or abs(q-expected)>5.1e-6:raise ValueError("Prior full-count plant/bird coefficient not replayed")
                    by[y]=attach(joined,maps[y])
                oldp=prior_panels[w,gate]
                replay(one(by["2025"])[0],oldp["2025"]["primary"])
                replay(one(by["2025"],flex=True)[0],oldp["2025"]["flexible_effort"])
                records={y:{tuple(r["key"]):r for r in diet["grids"][str(w)][y]} for y in yr}
                insect_map={"insects":extract(src["pairs"][str(w)]["insects"])}
                insect_full={"insects":{b.key(x):(x["observations"],x["observers"],x["species"]) for x in grid["insects"]}}
                if any(insect_full["insects"].get(k)!=v[0] for k,v in insect_map["insects"].items()):raise ValueError("Full insect census replay failed")
                # Verify the 2025 annual insect source is precisely the original
                # eligible insect endpoints on the diet candidate geography.
                cand_insect,expected_insect=candidate_cells(src,diet)
                ia_maps={y:{tuple(r["key"]):(tuple(r["full"]),tuple(tuple(x) for x in r["halves"])) for r in ia["cells"][y]} for y in YEARS}
                if ia_maps["2025"]!=expected_insect or any(not set(ia_maps[y])<=cand_insect[y] for y in YEARS):raise ValueError("Annual insect geography/2025 replay mismatch")
                z={"width_m":w,"land":gate}
                for gs in (("granivore","invertivore"),):
                    label=gs[0]+"_vs_"+gs[1]
                    native={}
                    for y in YEARS:
                        rr=diet_attach(by[y],records[y],gs)
                        if y=="2025":verify_diet(rr,diet_panels[w,gate]["2025"][label])
                        im={"insects":ia_maps[y]};ic={"insects":{k:v[0] for k,v in ia_maps[y].items()}}
                        native[y]=extra_attach(rr,im,ic,("insects",))
                    # Same native 2025 model, all effect/contrast estimates and intervals.
                    for name,flex in (("primary",False),("flexible_effort",True)):
                        new,_=estimate_scores(native["2025"],flex=flex)
                        verify_previous(new,insect_panels[gate]["2025"][label][name])
                    z.update(annual_hierarchy(native,{.8:401,.5:498}[gate],ext))
                panels.append(z);print(json.dumps({"rail_trophic_hierarchy_panel":compact_new(z)},allow_nan=False),flush=True)
    finally:raster.close();mem.close()
    result={"version":"railstatus-common-trophic-contrast-v1","source_replay":checks,"diet_source":diet["source"],"panels":panels,
        "primary":"200km land80 401 fixed common cells, earlier 2023/24 average, flexible effort and extra climate. Conditional insect-richness slope interaction with active-vs-inactive AND active-vs-road, invertivore minus granivore, paired opposite observer sides. Both direct contrasts must have positive approximate 95% lower bounds. Secondary direct log-richness slopes across four groups and plant-richness interactions, land50 498 cells, annual and sensitivity.",
        "limits":["retrospective exploration of same occurrence data; not independent confirmation","all insect richness is not prey abundance or herbivore richness","bird diet guilds are broad and may differ in habitat and ranges","conditional coefficients and interactions do not establish trophic mediation, rail causation or propagation","mapped active and inactive rail vs road density, not measured traffic, same scale within each infrastructure; different physical units and distributions","common support selected on 2025 coverage, cannot generalize to all land","no eBird or new occurrence scan"]}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(result,allow_nan=False))
if __name__=="__main__":main()
