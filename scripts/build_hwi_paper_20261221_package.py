"""Build author-review Word/PDF copies from the exact new Markdown and SVGs."""
from pathlib import Path
import re,json,subprocess,os,shutil,hashlib
from docx import Document
import cairosvg
root=Path.cwd();base=root/'docs/railway_edges';out=root/'results/hwi_paper_20261221';out.mkdir(parents=True,exist_ok=True)
sha=os.environ.get('GITHUB_SHA',subprocess.check_output(['git','rev-parse','HEAD'],text=True).strip())
linkroot='https://github.com/zuizui0223/tetsu/blob/'+sha+'/'
for n in range(1,4):
    name=f'hwi_paper_20261221_fig{n}'
    p=base/(name+'.svg')
    shutil.copyfile(p,out/p.name)
    cairosvg.svg2png(url=str(p),write_to=str(out/(name+'.png')),scale=2.2)
shutil.copyfile(base/'hwi_paper_20261221_figure_ledger.json',out/'hwi_paper_20261221_figure_ledger.json')
receipt={'commit':sha,'documents':{}}
for stem,kind in [('railway_landscape_manuscript_20261221_en','manuscript'),('railway_landscape_supplement_20261221_en','supplement')]:
    src=base/(stem+'.md');raw=src.read_text()
    shutil.copyfile(src,out/src.name)
    verified=[]
    def convert(m):
        image,label,target=m.groups()
        if target.startswith(('https://','http://','#')):return m.group()
        name,sep,anchor=target.partition('#')
        dest=(base/name).resolve()
        assert dest.is_file(),(stem,target)
        verified.append(target)
        if image:return f'![{label}]({Path(name).with_suffix(".png").name})'
        return f'[{label}]({linkroot}{dest.relative_to(root).as_posix()}{sep}{anchor})'
    body=re.sub(r'(!?)\[([^\]]+)\]\(([^)]+)\)',convert,raw)
    render=out/('render_'+kind+'.md');render.write_text(body)
    docx=out/(stem+'.docx')
    subprocess.run(['pandoc',str(render),'-f','markdown','--resource-path='+str(out),'-o',str(docx)],check=True)
    subprocess.run(['libreoffice','-env:UserInstallation=file:///tmp/hwi20261221-'+kind,'--headless','--convert-to','pdf','--outdir',str(out),str(docx)],check=True)
    pdf=out/(stem+'.pdf')
    assert pdf.stat().st_size>10000
    d=Document(docx);ptext='\n'.join(p.text for p in d.paragraphs)
    assert len(ptext)>10000 and ('0.0294' in ptext or kind=='supplement')
    assert len(d.inline_shapes)==(3 if kind=='manuscript' else 0)
    assert len(d.tables)>= (0 if kind=='manuscript' else 8)
    native=subprocess.check_output(['pdftotext',str(pdf),'-'],text=True)
    assert 'frequency' in native.lower()
    stats=subprocess.check_output(['pdfinfo',str(pdf)],text=True)
    receipt['documents'][kind]={'paragraphs':len(d.paragraphs),'tables':len(d.tables),'figures':len(d.inline_shapes),'pdf_pages':int(re.search(r'^Pages:\s+(\d+)',stats,re.M).group(1)),'source_words_whitespace':len(raw.split()),'relative_links_verified':len(verified),'docx_sha256':hashlib.sha256(docx.read_bytes()).hexdigest(),'pdf_sha256':hashlib.sha256(pdf.read_bytes()).hexdigest()}
    render.unlink()
(out/'BUILD_RECEIPT.json').write_text(json.dumps(receipt,indent=2))
print(json.dumps(receipt,indent=2))
