// Reproduce the 2026-12-13 exploratory common-support decomposition.
// Run at repository root: node scripts/decompose_france_edge_return.mjs
// Input: existing published aggregate rows, not original occurrence records.
// Equal focal, species, year and cell weighting follows compare_france_edge_return.py.
import fs from "node:fs";
import assert from "node:assert/strict";
const root="docs/railway_edges/";
const lines=fs.readFileSync(root+"france_edge_return_observations.csv","utf8").trim().split(/\r?\n/);
function parse(line){let out=[],v="",q=false;for(let c of line){if(c==='"')q=!q;else if(c===","&&!q){out.push(v);v=""}else v+=c}out.push(v);return out}
const cols=parse(lines[0]), ns=["same","other","delta","doy","distance","offset","peer_offset","tree","peer_tree"];
const rows=lines.slice(1).map(l=>{const vals=parse(l);assert.equal(vals.length,cols.length);return Object.fromEntries(vals.map((v,i)=>[cols[i],ns.includes(cols[i])?Number(v):v]))});
assert.equal(rows.length,798);
assert(rows.every(x=>ns.every(k=>Number.isFinite(x[k]))&&x.delta===x.same-x.other&&[0,1].includes(x.same)&&[0,1].includes(x.other)));
function group(a,keys){const m=new Map();for(const x of a){const k=JSON.stringify(keys.map(f=>x[f]));if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return [...m.values()]}
const avg=(a,k)=>a.reduce((s,x)=>s+x[k],0)/a.length;
function agg(a,keys,values){return group(a,keys).map(g=>Object.fromEntries([...keys.map(k=>[k,g[0][k]]),...values.map(k=>[k,avg(g,k)])]))}
const sites=agg(rows,["arm","cell","year","species","focal"],ns);
const blocks=agg(sites,["cell","year","species","arm"],ns);
const common=group(blocks,["cell","year","species"]).filter(g=>g.length===2).map(g=>{const a=g.find(x=>x.arm==="active"),f=g.find(x=>x.arm==="forest_edge");assert(a&&f);return {cell:a.cell,year:a.year,species:a.species,...Object.fromEntries(ns.flatMap(k=>[[k,a[k]-f[k]],["active_"+k,a[k]],["forest_"+k,f[k]]]))}});
const t={1:12.706204736,2:4.30265273,3:3.182446305,4:2.776445105,5:2.570581836,6:2.446911851,7:2.364624252,8:2.306004135,9:2.262157163,10:2.228138852,11:2.20098516,12:2.17881283};
const fields=Object.keys(common[0]).filter(k=>!["cell","year","species"].includes(k));
const cellagg=a=>agg(agg(a,["cell","year"],fields),["cell"],fields);
function summary(a,k){let n=a.length,m=avg(a,k),h=n>1?t[n-1]*Math.sqrt(a.reduce((s,x)=>s+(x[k]-m)**2,0)/(n-1)/n):null;return {n,m,ci:h===null?null:[m-h,m+h]}}
const cell=cellagg(common);
const old=JSON.parse(fs.readFileSync(root+"france_edge_return_comparison.json","utf8"));
const out={nrows:rows.length,sites:sites.length,nCommon:common.length,nCells:cell.length,replay:summary(cell,"delta"),components:Object.fromEntries(["same","other","delta","active_same","active_other","forest_same","forest_other","distance","offset","peer_offset","tree","peer_tree","doy"].map(k=>[k,summary(cell,k)])),species:[...new Set(common.map(x=>x.species))].map(sp=>({sp,blocks:common.filter(x=>x.species===sp).length,...Object.fromEntries(["same","other","delta"].map(k=>[k,summary(cellagg(common.filter(x=>x.species===sp)),k)]))})),leaveOneCell:cell.map(x=>({cell:x.cell,m:summary(cell.filter(y=>y.cell!==x.cell),"delta").m})),leaveOneSpecies:[...new Set(common.map(x=>x.species))].map(sp=>({sp,...summary(cellagg(common.filter(x=>x.species!==sp)),"delta")})),cells:cell.map(x=>({cell:x.cell,same:x.same,other:x.other,delta:x.delta})),fullReplay:Object.fromEntries(["active","forest_edge"].map(arm=>{let a=agg(sites.filter(x=>x.arm===arm),["cell"],ns);return [arm,{sites:sites.filter(x=>x.arm===arm).length,delta:summary(a,"delta"),same:avg(a,"same"),other:avg(a,"other")}]}))};
function near(a,b){assert(Math.abs(a-b)<1e-8)}
assert.equal(out.nCommon,old.common_blocks.blocks);assert.equal(out.nCells,old.common_blocks.cells);near(out.replay.m,old.common_blocks.delta);out.replay.ci.forEach((x,i)=>near(x,old.common_blocks.ci95[i]));
for(const a of ["active","forest_edge"]){const g=out.fullReplay[a];assert.equal(g.sites,old[a].site_species);for(const k of ["same","other"])near(g[k],old[a][k]);near(g.delta.m,old[a].delta);g.delta.ci.forEach((x,i)=>near(x,old[a].ci95[i]));}
near(out.components.same.m-out.components.other.m,out.replay.m);
for(const x of cell)near(x.same-x.other,x.delta);
console.log(JSON.stringify(out,null,2));
