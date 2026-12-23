import fs from 'node:fs';
import path from 'node:path';
function render(cfg){
const W=1100,L=360,R=885,ROW=43,PH=37, topH=cfg.top==="counts"?190:cfg.top==="geometry"?240:0,H=topH+35+cfg.panels.reduce((s,p)=>s+PH+ROW*p.rows.length+12,0)+70;
let [mi,ma]=cfg.range;const X=v=>L+(v-mi)/(ma-mi)*(R-L), esc=s=>String(s).replaceAll("&","&amp;").replaceAll("<","&lt;").replaceAll(">","&gt;"), T=(x,y,s,a="")=>`<text x="${x}" y="${y}" ${a}>${esc(s)}</text>`, line=(x1,y1,x2,y2,c="#5c6871",extra="")=>`<line x1="${x1}" y1="${y1}" x2="${x2}" y2="${y2}" stroke="${c}" ${extra}/>`;
let a=[`<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}">`,`<rect width="${W}" height="${H}" fill="white"/>`,`<g font-family="Arial, sans-serif" font-size="18" fill="#233343">`];
const title=(y,s)=>{a.push(`<rect x="12" y="${y}" width="1076" height="30" rx="2" fill="#e8eef1"/>`,T(24,y+21,s,'font-weight="bold"'))};
if(cfg.top==="counts"){
title(12,"A   Geographic coverage · 537 boundaries across six continents");
for(let i=0;i<cfg.counts.length;i++){let [name,n]=cfg.counts[i],x=24+550*Math.floor(i/3),y=68+39*(i%3),bw=270*n/264;a.push(T(x,y+6,name,'font-size="17"'),`<rect x="${x+152}" y="${y-10}" width="${bw}" height="20" rx="2" fill="#6794a1"/>`,T(x+162+bw,y+6,n,'font-size="17" font-weight="bold"'))}
a.push(T(24,177,"Counts are sampled boundaries, not independent birds or continental replications.",'font-size="15" fill="#546571"'));
}
if(cfg.top==="geometry"){
title(12,"A   Measuring alignment at a railway crossing");
for(const [i,lab,ang] of [[0,"Parallel: alignment = 1",0],[1,"Oblique: alignment = 0.25",60]]){const x=35+i*545,y=58,cx=x+235,cy=y+70,r=ang*Math.PI/180,dx=67*Math.cos(r),dy=67*Math.sin(r);
a.push(`<rect x="${x+65}" y="${y+5}" width="340" height="125" fill="#edf1f0" stroke="#a0acb0"/>`,line(cx,y+5,cx,y+130,"#97a3a7",'stroke-dasharray="5 5"'),line(cx-130,cy,cx+130,cy,"#72818b",'stroke-dasharray="6 4" stroke-width="2"'),line(cx-dx,cy+dy,cx+dx,cy-dy,"#007c83",'stroke-width="6" stroke-linecap="round"'),`<circle cx="${cx}" cy="${cy}" r="4" fill="#263743"/>`,T(cx,y+153,lab,'text-anchor="middle" font-size="18" font-weight="bold"'));
if(i){a.push(`<path d="M ${cx+30} ${cy} A 30 30 0 0 0 ${cx+15} ${cy-26}" fill="none" stroke="#233343" stroke-width="1.5"/>`,T(cx+34,cy-14,"60°",'font-size="15"'))}
}
a.push(T(550,229,"Dashed horizontal: cell-to-cell axis    |    Teal: local railway chord    |    Alignment = cos²(angle)",'text-anchor="middle" font-size="15" fill="#546571"'));
}
let y=topH+35;
a.push(T(996,y-10,cfg.header,'text-anchor="middle" font-size="15" font-weight="bold"'));
for(const p of cfg.panels){
title(y,p.title);y+=PH;
a.push(line(X(0),y-3,X(0),y+ROW*p.rows.length-5,"#75858d",'stroke-dasharray="5 4" stroke-width="1.4"'));
for(const [label,v,l,u,n] of p.rows){
if(l<mi||u>ma)throw Error(label+" outside axis");
let yy=y+18,c=label==="Low HWI"?"#007c83":label==="High HWI"?"#ad694c":"#254d73",em=label==="Low − high"||label.includes("all environment");
a.push(T(24,yy+5,label,`font-size="17" ${em?'font-weight="bold"':""}`),line(X(l),yy,X(u),yy,c,'stroke-width="2.5"'),line(X(l),yy-5,X(l),yy+5,c,'stroke-width="1.5"'),line(X(u),yy-5,X(u),yy+5,c,'stroke-width="1.5"'),`<circle cx="${X(v)}" cy="${yy}" r="${em?6.5:5.5}" fill="${c}" stroke="white" stroke-width="0.7"/>`);
if(cfg.top==="geometry"){const [p1,p2]=n.trim().split(/\s+/);a.push(T(950,yy+5,p1,'text-anchor="middle" font-size="16"'),T(1045,yy+5,p2,'text-anchor="middle" font-size="16"'))}else a.push(T(996,yy+5,n,'text-anchor="middle" font-size="16"'));y+=ROW}
y+=12;
}
a.push(line(L,y,R,y,"#394954",'stroke-width="1.2"'));
for(const v of cfg.ticks){a.push(line(X(v),y,X(v),y+6),T(X(v),y+24,v===0?"0":String(v),'text-anchor="middle" font-size="15"'))}
a.push(T((L+R)/2,y+52,cfg.axis,'text-anchor="middle" font-size="16"'),"</g></svg>\n");return a.join("\n")
}
const base=process.argv[2]||'docs/railway_edges';
const ledger=JSON.parse(fs.readFileSync(path.join(base,'hwi_paper_20261223_figure_ledger.json'),'utf8'));
for(const [k,c] of Object.entries(ledger))fs.writeFileSync(path.join(base,'hwi_paper_20261223_'+k+'.svg'),render(c));
