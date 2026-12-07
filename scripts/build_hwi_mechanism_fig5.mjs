// Deterministic rendering from archived summaries only.
import fs from 'node:fs';
import path from 'node:path';
import {fileURLToPath} from 'node:url';
const dir=path.resolve(path.dirname(fileURLToPath(import.meta.url)),'../docs/railway_edges');
function extract(src){
 const read=k=>JSON.parse(src[k]),g=read("bird_curve_terrain_results.json"),t=read("macro_territorial_contributions.json"),d=read("raptor_diet_specificity.json"),p=read("global_raptor_prey_links.json"),s=read("global_seed_partners.json");
 const ci=(o,source,key)=>{if(o.status!=="estimated"||!Number.isFinite(o.estimate)||o.ci95.length!==2||!o.ci95.every(Number.isFinite)||o.estimate<o.ci95[0]||o.estimate>o.ci95[1])throw Error("Invalid result "+key);return {estimate:o.estimate,lower:o.ci95[0],upper:o.ci95[1],n:o.boundaries,blocks:o.blocks,source,key}};
 const geometry=[];for(const group of ["low","high","relative"])for(const model of ["original","adjusted"]){const v=ci(g[model][group],"bird_curve_terrain_results.json",model+"."+group);if(v.n!==340||v.blocks!==63)throw Error("Geometry support changed");geometry.push({group,model,...v})}
 const rows=src["hwi_reach_vegetation_529_ja.md"].split("\n").filter(l=>/^\| 低[−H]/.test(l));
 if(rows.length!==5||!src["hwi_reach_vegetation_529_ja.md"].includes("固定条件を満たした比較は0/4"))throw Error("Prediction support changed");
 const labels=[["Relative HWI","C instead of R (descriptive)"],["Relative HWI","Add C to R"],["Relative HWI","Add R to C"],["Low HWI","Add C to R"],["Low HWI","Add R to C"]];
 const predictions=rows.map((l,i)=>{const v=l.split("|").slice(1,-1).map(x=>x.trim());const values=v.slice(1).map(x=>Number(x.replace("−","-")));if(values.length!==3||!values.every(Number.isFinite))throw Error("Prediction table invalid");return {outcome:labels[i][0],comparison:labels[i][1],values,n:529,blocks:72,source:"hwi_reach_vegetation_529_ja.md",key:v[0]}});
 const tests=[
  {id:"territory",title:"Territoriality",sub:"Strong minus other contribution",rows:[{label:"Annual, n = 537",...ci(t.annual.difference,"macro_territorial_contributions.json","annual.difference")}],domain:[-.03,.03],ticks:[-.03,0,.03],prediction:"Predicted positive contrast"},
  {id:"diet",title:"Raptor diet",sub:"Bird-eating minus mammal-eating",rows:[{label:"Relative HWI, n = 473",...ci(d.global_photo.total.specificity,"raptor_diet_specificity.json","global_photo.total.specificity")}],domain:[-.1,.04],ticks:[-.1,-.05,0,.04],prediction:"Predicted negative contrast"},
  {id:"prey",title:"Known predator–prey links",sub:"Relative HWI × railway status",rows:[{label:"Main change, n = 493",...ci(p.same_continent.rail_contrast.difference,"global_raptor_prey_links.json","same_continent.rail_contrast.difference")},{label:"Post-only (exploratory)",...ci(p.post_only.rail_contrast.difference,"global_raptor_prey_links.json","post_only.rail_contrast.difference")}],domain:[-.06,.18],ticks:[-.06,0,.06,.12,.18],prediction:"Predicted negative contrast"},
  {id:"partner",title:"Plant–bird partners",sub:"Excess co-sharing: active minus inactive",rows:[{label:"Geography-conditioned, n = 498",...ci(s.partner_geography_test.rail_contrast,"global_seed_partners.json","partner_geography_test.rail_contrast")}],domain:[-.03,.035],ticks:[-.03,0,.03],prediction:"Predicted positive contrast"}];
 if(tests.map(x=>x.rows[0].n).join(",")!=="537,473,493,498")throw Error("Ecological support changed");
 return {geometry,predictions,tests,incremental_gate:{passed:0,total:4},prediction_columns:["Spatial blocks","New blocks, 2025","Continents"],limits:"Archived estimates; no pooled effect or new model. Prediction values rounded in source; approximate 95% intervals, no cross-test multiplicity correction."};
}
function draw(data){
 const W=980,H=1116,ink="#202833",muted="#465260",grid="#CBD3D9",accent="#155B73",old="#6B7280",warn="#98451C";
 const esc=s=>String(s).replaceAll("&","&amp;").replaceAll("<","&lt;").replaceAll(">","&gt;").replaceAll('"',"&quot;");
 const f=(v,d=4)=>(v<0?"−":v>0?"+":"")+Math.abs(v).toFixed(d);
 const a=[`<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" role="img" aria-label="Railway mechanism tests with separate estimands">`,`<rect width="${W}" height="${H}" fill="white"/>`,`<g font-family="Liberation Sans, Arial, sans-serif">`];
 const txt=(x,y,s,o={})=>a.push(`<text x="${x}" y="${y}" font-size="${o.size||17}" fill="${o.color||ink}"${o.bold?' font-weight="bold"':''}${o.anchor?` text-anchor="${o.anchor}"`:''}>${esc(s)}</text>`);
 const line=(x1,y1,x2,y2,c=grid,w=1,dash="")=>a.push(`<line x1="${x1.toFixed(3)}" y1="${y1.toFixed(3)}" x2="${x2.toFixed(3)}" y2="${y2.toFixed(3)}" stroke="${c}" stroke-width="${w}"${dash?` stroke-dasharray="${dash}"`:''}/>`);
 const rect=(x,y,w,h,fill,stroke="none",r=0)=>a.push(`<rect x="${x}" y="${y}" width="${w}" height="${h}" rx="${r}" fill="${fill}" stroke="${stroke}"/>`);
 const marker=(x,y,c,square=false)=>square?rect(x-4.5,y-4.5,9,9,c,c,1):a.push(`<circle cx="${x.toFixed(3)}" cy="${y}" r="5" stroke="${c}" stroke-width="2" fill="${c}"/>`);
 const map=(lo,hi,x1,x2)=>v=>{if(v<lo-1e-9||v>hi+1e-9)throw Error("Off-axis value "+v);return x1+(v-lo)/(hi-lo)*(x2-x1)};
 const err=(r,y,scale,c,square=false)=>{line(scale(r.lower),y,scale(r.upper),y,c,2.4);line(scale(r.lower),y-5,scale(r.lower),y+5,c,1.6);line(scale(r.upper),y-5,scale(r.upper),y+5,c,1.6);marker(scale(r.estimate),y,c,square)};
 const axis=(scale,ticks,y,fmt)=>{line(scale(ticks[0]),y,scale(ticks.at(-1)),y,ink,1);for(const v of ticks){line(scale(v),y,scale(v),y+6,ink,1);txt(scale(v),y+23,fmt(v),{size:16,anchor:"middle"})}};
 txt(22,27,"a  Curvature on identical environmental support",{size:22,bold:true});txt(22,50,"340 boundaries / 63 blocks; active-minus-inactive slope per 22.67° km⁻¹",{size:17,color:muted});
 const sc=map(-.02,.01,315,685);line(sc(0),66,sc(0),252,old,1.4,"4 4");
 const groups=["Low HWI","High HWI","Low minus high HWI"];
 for(let i=0;i<3;i++){const y=86+i*60;txt(22,y+12,groups[i],{bold:i===2});for(let j=0;j<2;j++){const r=data.geometry[i*2+j],yy=y+j*24,col=j?accent:old;txt(205,yy+5,j?"Adjusted":"Original",{size:16,color:col});err(r,yy,sc,col,j===0);txt(718,yy+5,`${f(r.estimate)}  [${f(r.lower)}, ${f(r.upper)}]`,{size:16})}if(i<2)line(22,y+42,958,y+42,grid,.7)}
 axis(sc,[-.02,-.01,0,.01],252,v=>v===0?"0":f(v,2));txt(500,294,"Difference in curvature slopes (Jaccard units)",{size:17,anchor:"middle",color:muted});line(22,310,958,310,grid,1);
 txt(22,338,"b  Railway reach (R) versus vegetation configuration (C)",{size:22,bold:true});txt(22,362,"529 boundaries / 72 blocks; positive values = reduction in held-out MSE",{size:17,color:muted});
 const cx=[500,675,850];data.prediction_columns.forEach((s,i)=>txt(cx[i],391,s,{size:16,bold:true,anchor:"middle"}));
 data.predictions.forEach((r,i)=>{const y=418+i*32;txt(22,y+5,r.outcome,{size:16,bold:i===0});txt(165,y+5,r.comparison,{size:16});r.values.forEach((v,j)=>{rect(cx[j]-65,y-15,130,28,v>0?"#E4F0F3":"#F5E8E0","none",3);txt(cx[j],y+5,`${f(v,2)}%`,{size:17,bold:true,anchor:"middle",color:v>0?accent:warn})});if(i===0)line(22,y+17,958,y+17,grid,1.1)});
 txt(22,590,"0/4 prespecified incremental criteria met; C-versus-R comparison is descriptive.",{size:17,bold:true});txt(22,613,"MSE changes are conditional on the archived prediction splits and available predictors.",{size:16,color:muted});line(22,631,958,631,grid,1);
 txt(22,658,"c  Ecological alternatives: direct contrasts, separate axes",{size:22,bold:true});txt(22,681,"Tests use different response definitions; coefficient magnitudes are not comparable across boxes.",{size:16,color:muted});
 data.tests.forEach((t,i)=>{const x=22+(i%2)*476,y=696+Math.floor(i/2)*191,w=460;rect(x,y,w,181,"white",grid,5);txt(x+12,y+24,t.title,{size:19,bold:true});txt(x+12,y+45,t.sub,{size:16,color:muted});txt(x+12,y+64,t.prediction,{size:16,color:muted});const sc=map(t.domain[0],t.domain[1],x+20,x+w-20),ay=y+145;line(sc(0),y+73,sc(0),ay,old,1.2,"4 3");t.rows.forEach((r,j)=>{const ry=t.rows.length===1?y+115:y+88+j*39;txt(x+12,ry-11,r.label,{size:16});txt(x+w-12,ry-11,f(r.estimate),{size:16,anchor:"end",bold:true});err(r,ry+4,sc,j===1?warn:accent,j===1)});axis(sc,t.ticks,ay,v=>v===0?"0":f(v,2))});
 txt(22,1093,"Whiskers: archived approximate 95% intervals. Square in prey panel: exploratory later-year contrast.",{size:16,color:muted});a.push("</g></svg>");return a.join("\n")+"\n";
}
const inputs=["bird_curve_terrain_results.json","hwi_reach_vegetation_529_ja.md","macro_territorial_contributions.json","raptor_diet_specificity.json","global_raptor_prey_links.json","global_seed_partners.json"];
const data=extract(Object.fromEntries(inputs.map(f=>[f,fs.readFileSync(path.join(dir,f),'utf8')])));
const outputs=[['hwi_mechanism_fig5.svg',draw(data)],['hwi_mechanism_fig5_values.json',JSON.stringify(data,null,2)+'\n']];
for(const [name,content] of outputs){const p=path.join(dir,name);if(process.argv.includes('--check')){if(fs.readFileSync(p,'utf8')!==content)throw Error('Source mismatch: '+name);}else fs.writeFileSync(p,content);}
console.log('Figure 5 and value ledger match archived sources.');
