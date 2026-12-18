// Exact archived data to vector figure; no new ecological analysis.
import fs from 'node:fs';
import path from 'node:path';
import crypto from 'node:crypto';
import {fileURLToPath} from 'node:url';
const dir=path.resolve(path.dirname(fileURLToPath(import.meta.url)),'../docs/railway_edges');
function extract(p,s){
  const field=p.age_by_table_year,spain=s.ES;
  const a=["active","under10","over10"].map(key=>({key,mature:field[key].mature,sites:field[key].sites}));
  const b=["stop","live"].map(role=>({role,points:["pre","early","late"].map(period=>{const q=spain[role][period].traits.scaled_height_nonwoody;if(!q.supported||!Number.isFinite(q.mean)||q.known.length!==2)throw Error("Invalid Spain support");return {period,mean:q.mean,known:q.known}})}));
  if(a.map(x=>`${x.mature}/${x.sites}`).join(",")!=="0/11,4/16,9/14")throw Error("Original Poland support changed");
  return {poland:a,spain:b,scope:"Exact existing plotted values; no new fit, confidence interval or pooled effect. Cross-sectional Polish plots and two Spanish 200-km cells per route group; distinct scales and designs."};
}
function draw(d){
  const ink="#202833",muted="#4d5762",grid="#d7dce0",green="#28745c",blue="#386185";
  const esc=x=>String(x).replaceAll("&","&amp;").replaceAll("<","&lt;").replaceAll(">","&gt;");
  let a=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 980 490" width="980" height="490" role="img" aria-label="Mature woody plants on Polish tracks and nonwoody species stature around service interruption in Spain">','<rect width="980" height="490" fill="white"/>','<g font-family="Liberation Sans, Arial, sans-serif">'];
  const tx=(x,y,s,o={})=>a.push(`<text x="${x}" y="${y}" font-size="${o.size||17}" fill="${o.color||ink}"${o.bold?' font-weight="bold"':''}${o.anchor?` text-anchor="${o.anchor}"`:""}${o.rot?` transform="rotate(${o.rot} ${x} ${y})"`:""}>${esc(s)}</text>`);
  const l=(x,y,X,Y,color=ink,w=1,dash="")=>a.push(`<line x1="${x.toFixed(3)}" y1="${y.toFixed(3)}" x2="${X.toFixed(3)}" y2="${Y.toFixed(3)}" stroke="${color}" stroke-width="${w}"${dash?` stroke-dasharray="${dash}"`:""}/>`);
  const circle=(x,y,color)=>a.push(`<circle cx="${x.toFixed(3)}" cy="${y.toFixed(3)}" r="6" fill="${color}"/>`);
  const square=(x,y,color)=>a.push(`<rect x="${(x-5.5).toFixed(3)}" y="${(y-5.5).toFixed(3)}" width="11" height="11" fill="${color}"/>`);
  tx(18,27,"a  Mature trees or shrubs on track",{size:20,bold:true});
  tx(18,52,"NE Poland, 120 m² per plot",{size:17,color:muted});
  tx(518,27,"b  Stature of recorded nonwoody species",{size:20,bold:true});
  tx(518,52,"Spain, standardized log species mean",{size:17,color:muted});
  const yA=v=>370-v/.9*276;
  for(const v of [0,.2,.4,.6,.8]){const y=yA(v);l(85,y,465,y,grid);tx(73,y+5,`${Math.round(100*v)}%`,{anchor:"end",size:16})}
  l(85,94,85,370);l(85,370,465,370);
  tx(21,232,"Plots with mature woody plants",{rot:-90,anchor:"middle",size:17});
  const ax=[138,275,412],lab=[["Active",""],["Closed","<10 years"],["Closed",">10 years"]];
  d.poland.forEach((q,i)=>{let x=ax[i],y=yA(q.mature/q.sites);l(x,370,x,y,green,4);circle(x,y,green);tx(x,y-14,`${q.mature}/${q.sites}`,{anchor:"middle",bold:true});tx(x,396,lab[i][0],{anchor:"middle"});if(lab[i][1])tx(x,416,lab[i][1],{anchor:"middle"})});
  tx(275,450,"Railway status / time since closure",{anchor:"middle",size:17,color:muted});
  const yB=v=>370-(v+.71)/.12*276;
  for(const v of [-.71,-.69,-.67,-.65,-.63,-.61,-.59]){const y=yB(v);l(592,y,952,y,grid);tx(580,y+5,v.toFixed(2).replace("-","−"),{anchor:"end",size:16})}
  l(592,94,592,370);l(592,370,952,370);
  tx(523,232,"Species mean stature",{rot:-90,anchor:"middle",size:17});
  const bx=[628,772,916],bl=["Before","1–2 years","3–4 years"];
  d.spain.forEach((series,i)=>{let color=i===0?green:blue;const ys=series.points.map(q=>yB(q.mean));for(let k=0;k<2;k++)l(bx[k],ys[k],bx[k+1],ys[k+1],color,2.8,i?"8 5":"");ys.forEach((y,j)=>(i?square:circle)(bx[j],y,color))});
  bx.forEach((x,i)=>tx(x,396,bl[i],{anchor:"middle"}));
  tx(772,421,"Time relative to service interruption",{anchor:"middle",size:17,color:muted});
  l(590,450,624,450,green,2.8);circle(607,450,green);tx(634,455,"Service interrupted",{size:16});
  l(788,450,822,450,blue,2.8,"8 5");square(805,450,blue);tx(832,455,"Active reference",{size:16});
  a.push("</g></svg>");return a.join("\n")+"\n";
}
const sources=[{"path":"poland_woody_recovery.json","git_blob_sha1":"eb2db6cc9542273b31ad290eaef347af2f4fd00f","selector":"age_by_table_year"},{"path":"timed_cessation/full_calendar_flora.json","git_blob_sha1":"2a322041c9446d56799cf0182d46c5cefb6d118a","selector":"ES.{stop,live}.{pre,early,late}.traits.scaled_height_nonwoody"}];
const original_plot_script="scripts/plot_rail_plant_cessation.py";
const loaded=sources.map(s=>{const b=fs.readFileSync(path.join(dir,s.path));const id=crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');if(id!==s.git_blob_sha1)throw Error('Changed pinned source '+s.path);return JSON.parse(b.toString('utf8'));});
const data=extract(...loaded);
const outputs=[['hwi_supp_figS2.svg',draw(data)],['hwi_supp_figS2_values.json',JSON.stringify({...data,sources,original_plot_script},null,2)+'\n']];
for(const [name,content] of outputs){const p=path.join(dir,name);if(process.argv.includes('--check')){if(fs.readFileSync(p,'utf8')!==content)throw Error('S2 source mismatch '+name);}else fs.writeFileSync(p,content);}
console.log('Fig. S2 matches the original plot inputs and pinned data sources.');
