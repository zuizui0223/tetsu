// Exploratory French directional endpoint-cover audit; not actual path continuity.
// Run at repository root: node scripts/audit_france_hwi_endpoint_alignment.mjs
import fs from "node:fs";
function analyze(p){
 const avg=a=>a.reduce((s,x)=>s+x,0)/a.length;
 const group=(a,f)=>{const m=new Map();for(const x of a){const k=f(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return [...m.values()]};
 const tv=cover=>cover[0].reduce((s,x,i)=>s+Math.abs(x-cover[1][i]),0)/2;
 const ts=[null,12.7062,4.30265,3.18245,2.77645,2.57058,2.44691,2.36462,2.306,2.26216,2.22814,2.20099,2.17881,2.16037,2.14479,2.13145,2.11991,2.10982,2.10092,2.09302,2.08596,2.07961,2.07387,2.06866,2.06390,2.05954,2.05553,2.05183,2.04841,2.04523,2.04227];
 const make=(season,rule)=>{const a=p["fr_"+season].crossing_angle_60.arms.active;const b=rule==="endpoint"?a:a.all_points_single_band;const rows=b.observations.filter(r=>r.diff!==null).map(r=>{const A=r.geometry.along,C=r.geometry.across;const x=tv(C.cover)-tv(A.cover);const y=r.diff;const check=d=>r.counts.along[d][0]/r.counts.along[d][1]-r.counts.across[d][0]/r.counts.across[d][1];if(Math.abs(y-(check(0)-check(1)))>1e-10)throw Error("count mismatch");return {cell:r.cell.join(","),year:r.year,season,rule,x,y,low:r.low,high:r.high,local:r.n_locations===3&&r.same_feature===true&&r.same_team===true,mid:r.between_pair_midpoints_km,distgap:(A.distance_m-C.distance_m)/1000}}); const cell=group(rows,r=>r.cell).map(g=>avg(group(g,r=>r.year).map(h=>avg(h.map(r=>r.y)))));if(rows.length!==b.summary.estimable||Math.abs(avg(cell)-b.summary.diff)>1e-10)throw Error("replay mismatch");return rows};
 const raw={};for(const s of ["early","late"])for(const r of ["endpoint","single_band"])raw[s+"_"+r]=make(s,r);
 function fit(rows,byYear=false,k="y"){
  const strata=group(rows,r=>r.cell+"|"+r.season+(byYear?"|"+r.year:"")).map(g=>{const mx=avg(g.map(r=>r.x)),my=avg(g.map(r=>r[k]));return {cell:g[0].cell,n:g.length,xx:avg(g.map(r=>(r.x-mx)**2)),xy:avg(g.map(r=>(r.x-mx)*(r[k]-my)))}});
  const cells=group(strata,r=>r.cell).map(g=>({cell:g[0].cell,xx:avg(g.map(r=>r.xx)),xy:avg(g.map(r=>r.xy))})).filter(r=>r.xx>1e-12);
  const slope=c=>0.1*c.reduce((s,r)=>s+r.xy,0)/c.reduce((s,r)=>s+r.xx,0);
  if(cells.length<3)return {informative_cells:cells.length,beta:null};
  const beta=slope(cells),om=cells.map(r=>slope(cells.filter(v=>v.cell!==r.cell))),n=om.length,m=avg(om),se=Math.sqrt((n-1)/n*om.reduce((s,x)=>s+(x-m)**2,0)),half=(ts[n-1]??1.96)*se;
  return {informative_cells:n,beta,ci95:[beta-half,beta+half],loo_range:[Math.min(...om),Math.max(...om)]}
 }
 function summarize(rows,byYear=false){
  const sign=x=>x>1e-10?"+":x< -1e-10?"-":"0";const signs={};for(const r of rows){const key=sign(r.x)+"/"+sign(r.y);signs[key]=(signs[key]??0)+1}
  const xs=rows.map(r=>r.x).sort((a,b)=>a-b), cells=new Set(rows.map(r=>r.cell)).size;
  return {n:rows.length,cells,local:rows.filter(r=>r.local).length,negative_y:rows.filter(r=>r.y<0).length,positive_y:rows.filter(r=>r.y>0).length,x_range:[xs[0],xs.at(-1)],signs,relative:fit(rows,byYear),low:fit(rows,byYear,"low"),high:fit(rows,byYear,"high")}
 }
 const ep=[...raw.early_endpoint,...raw.late_endpoint],st=[...raw.early_single_band,...raw.late_single_band];
 return {primary:summarize(ep),same_anchor:summarize(ep.filter(r=>r.local)),cell_season_year:summarize(ep,true),single_band:summarize(st),...Object.fromEntries(Object.entries(raw).map(([k,v])=>[k,summarize(v)]))}
}
const p=JSON.parse(fs.readFileSync("docs/railway_edges/hwi_edge_distance_band_observations.json","utf8"));
console.log(JSON.stringify(analyze(p),null,2));
