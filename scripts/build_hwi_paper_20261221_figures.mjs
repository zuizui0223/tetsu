import fs from 'node:fs';
import path from 'node:path';
const base=process.argv[2]||'docs/railway_edges';
const render=function render(cfg){
let w=1100, left=373,right=910,top=30,rowh=34,ph=35,tail=62;let h=top+cfg.panels.reduce((s,p)=>s+ph+rowh*p.rows.length+10,0)+tail;
let [min,max]=cfg.range,X=v=>left+(v-min)/(max-min)*(right-left);
let esc=v=>String(v).replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;');
let F=(x,y,s,attr='')=>`<text x="${x}" y="${y}" ${attr}>${esc(s)}</text>`;
let a=[`<svg xmlns="http://www.w3.org/2000/svg" width="${w}" height="${h}" viewBox="0 0 ${w} ${h}">`,`<rect width="${w}" height="${h}" fill="white"/>`,`<g font-family="Arial, sans-serif" fill="#24303d" font-size="17">`,F(1010,20,'Boundaries','text-anchor="middle" font-size="13" font-weight="bold"')];
let y=top;
for(let p of cfg.panels){
a.push(`<rect x="12" y="${y}" width="${w-24}" height="${ph-6}" fill="#e9eef1" rx="3"/>`,F(24,y+20,p.title,'font-weight="bold" font-size="17"'));
y+=ph;
let start=y-5,end=y+rowh*p.rows.length-6;
a.push(`<line x1="${X(0)}" y1="${start}" x2="${X(0)}" y2="${end}" stroke="#657581" stroke-dasharray="5 4" stroke-width="1.2"/>`);
for(let [label,v,l,u,n] of p.rows){let yy=y+12;let color=label.startsWith('Low HWI')?'#007c83':label.startsWith('High HWI')?'#ac6546': '#244c73';
a.push(F(24,yy+5,label,`font-size="15"`),`<line x1="${X(l)}" y1="${yy}" x2="${X(u)}" y2="${yy}" stroke="${color}" stroke-width="2.5"/>`,`<line x1="${X(l)}" y1="${yy-4}" x2="${X(l)}" y2="${yy+4}" stroke="${color}" stroke-width="1.6"/>`,`<line x1="${X(u)}" y1="${yy-4}" x2="${X(u)}" y2="${yy+4}" stroke="${color}" stroke-width="1.6"/>`,`<circle cx="${X(v)}" cy="${yy}" r="5.5" fill="${color}" stroke="#fff" stroke-width="0.8"/>`,F(1010,yy+5,n,'text-anchor="middle" font-size="13"'));y+=rowh}
y+=10;}
let axisY=y+3;a.push(`<line x1="${left}" y1="${axisY}" x2="${right}" y2="${axisY}" stroke="#3a4852" stroke-width="1.3"/>`);
let step=(max-min)>.25?.05:.04;
for(let i=Math.ceil(min/step);i<=Math.floor(max/step+1e-10);i++){let v=i*step;a.push(`<line x1="${X(v)}" y1="${axisY}" x2="${X(v)}" y2="${axisY+6}" stroke="#3a4852"/>`,F(X(v),axisY+23,v===0?'0':v.toFixed(2),'text-anchor="middle" font-size="13"'))}
a.push(F((left+right)/2,axisY+49,cfg.axis,'text-anchor="middle" font-size="14"'),'</g></svg>\n');return a.join('\n');
};
const ledger=JSON.parse(fs.readFileSync(path.join(base,'hwi_paper_20261221_figure_ledger.json'),'utf8'));
for(const [k,v] of Object.entries(ledger))fs.writeFileSync(path.join(base,'hwi_paper_20261221_'+k+'.svg'),render(v));
