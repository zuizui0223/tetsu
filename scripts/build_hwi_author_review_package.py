#!/usr/bin/env python3
"""Build author-review files from the current pinned manuscript sources; no model fitting."""
import argparse
import base64
from collections import Counter
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile
import re
import shutil
import subprocess
import xml.etree.ElementTree as ET

import cairosvg
from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Mm, Pt, RGBColor
from PIL import Image, ImageOps, ImageDraw

ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / "docs/railway_edges"
REPO = "zuizui0223/tetsu"
MAIN = "railway_landscape_manuscript_en.md"
SUP = "railway_landscape_supplement_en.md"
MAIN_IMAGES = {
    "hwi_integrated_fig1.svg": "Fig1",
    "hwi_directional_paper_fig2.svg": "Fig2",
    "hwi_integrated_fig3.svg": "Fig3",
    "hwi_integrated_fig4.svg": "Fig4",
    "hwi_mechanism_fig5.svg": "Fig5",
}
SUP_IMAGES = {
    "hwi_integrated_fig2.svg": "FigS1",
    "hwi_supp_figS2.svg": "FigS2",
    "figures/figure_S3_bird_selection.svg": "FigS3",
    "figures/figure_S4_habitat_evidence.svg": "FigS4",
}
FONT = "Liberation Serif"

def require(ok, reason):
    if not ok:
        raise ValueError(reason)

def run(*cmd, **kwargs):
    return subprocess.run([str(x) for x in cmd], check=True, **kwargs)

def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def size_svg(p):
    root = ET.fromstring(p.read_bytes())
    _, _, w, h = map(float, root.attrib["viewBox"].split())
    require(w > 0 and h > 0, "Invalid SVG dimensions")
    return w, h

def convert_additional_figures(out, work):
    report = []
    for name, label in list(SUP_IMAGES.items())[1:] + [
            ("hwi_crossing_graphical_abstract.svg", "Graphical_abstract")]:
        source = DOCS / name
        if source.suffix == ".png":
            # Preserve original raster pixels. No upsampling or false native DPI.
            dest = out / (label + ".png")
            shutil.copyfile(source, dest)
            with Image.open(dest) as im:
                w, h = im.size
            report.append({"label":label, "source":name, "source_sha256":sha(source),
                           "native_pixels":[w,h], "native_dpi_at_174mm":w*25.4/174,
                           "note":"Original PNG, not upsampled."})
            continue
        w, h = size_svg(source)
        width_px = round(174 / 25.4 * 600)
        png = out / (label + ".png")
        pdf = out / (label + ".pdf")
        cairosvg.svg2png(url=str(source), output_width=width_px,
                         output_height=round(width_px*h/w), write_to=str(png))
        cairosvg.svg2pdf(url=str(source), output_width=174/25.4*96,
                         output_height=174/25.4*96*h/w, write_to=str(pdf))
        shutil.copyfile(source, out / (label + ".svg"))
        if label.startswith("FigS"):
            eps=out/(label+".eps")
            tif=out/(label+".tif")
            run("gs","-dSAFER","-dBATCH","-dNOPAUSE","-sDEVICE=eps2write",
                "-dAutoRotatePages=/None","-sOutputFile="+str(eps),pdf,capture_output=True)
            with Image.open(png) as im:
                im.convert("RGB").save(tif,compression="tiff_lzw",dpi=(600,600))
            with Image.open(tif) as im:
                require(im.size==(width_px,round(width_px*h/w)) and
                        all(abs(v-600)<.1 for v in im.info["dpi"]), "Incorrect supplemental TIFF")
        report.append({"label":label, "source":name, "source_sha256":sha(source),
                       "raster_pixels":[width_px,round(width_px*h/w)],
                       "vector_pdf_sha256":sha(pdf),
                       "note":"Vector source preserved. Raster dimensions describe rendering, not original measurement resolution."})
    return report

def set_font(style, size, bold=None):
    style.font.name = FONT
    style.font.size = Pt(size)
    style.font.color.rgb = RGBColor(0, 0, 0)
    if bold is not None:
        style.font.bold = bold

def field(paragraph, code):
    f = OxmlElement("w:fldSimple")
    f.set(qn("w:instr"), code)
    paragraph._p.append(f)

def make_reference(work):
    raw = work / "default.docx"
    with raw.open("wb") as f:
        run("pandoc", "--print-default-data-file=reference.docx", stdout=f)
    d = Document(raw)
    s = d.sections[0]
    s.page_width = Mm(210); s.page_height = Mm(297)
    s.left_margin = s.right_margin = Mm(20)
    s.top_margin = s.bottom_margin = Mm(20)
    s.header_distance = s.footer_distance = Mm(9)
    normal = d.styles["Normal"]
    set_font(normal, 11)
    normal.paragraph_format.line_spacing = 1.15
    normal.paragraph_format.space_after = Pt(6)
    normal.paragraph_format.widow_control = True
    for name, size in [("Title",16), ("Heading 1",13), ("Heading 2",12),
                        ("Heading 3",11), ("Heading 4",11)]:
        style = d.styles[name]
        set_font(style, size, True)
        style.paragraph_format.space_before = Pt(12)
        style.paragraph_format.space_after = Pt(6)
        style.paragraph_format.keep_with_next = True
    for name in ["Caption", "Table Caption", "Image Caption"]:
        if name in d.styles:
            st=d.styles[name]; set_font(st,10)
            st.paragraph_format.line_spacing = 1.05
            st.paragraph_format.space_before=Pt(4)
            st.paragraph_format.space_after=Pt(7)
    p = s.footer.paragraphs[0]
    p.alignment = WD_ALIGN_PARAGRAPH.RIGHT
    p.add_run("Page "); field(p, "PAGE")
    dest=work/"reference.docx"; d.save(dest)
    return dest

def make_markdown(src, mapping, figure_dir, ref):
    text = src.read_text(encoding="utf-8")
    title, rest = text.split("\n",1)
    require(title.startswith("# "), "Missing title")
    # Keep scientific text and all table cells; move title to Pandoc metadata.
    # Local evidence links become immutable repository URLs, not broken file paths.
    def link(m):
        label,url=m.groups()
        if re.match(r"^[a-zA-Z][a-zA-Z0-9+.-]*:",url):
            return m.group(0)
        target, sep, anchor = url.partition("#")
        path = (src.parent / target).resolve() if target else src.resolve()
        require(path.is_file() and path.is_relative_to(ROOT),
                "Unresolved evidence link: " + url)
        full=f"https://github.com/{REPO}/blob/{ref}/{path.relative_to(ROOT).as_posix()}"
        return "["+label+"]("+full+(sep+anchor if sep else "")+")"
    rest = re.sub(r"(?<!!)\[([^\]\n]+)\]\(([^)\s]+)\)",link,rest)
    found=[]
    def img(m):
        alt,name=m.groups()
        require(name in mapping, "Unknown embedded figure " + name)
        label=mapping[name]; found.append(name)
        file=figure_dir/(label+".png")
        require(file.is_file(), "Missing exported image "+label)
        with Image.open(file) as im: w,h=im.size
        # Long figure captions remain in the document with the image.
        max_h=138 if label in ("Fig5","FigS3","FigS4") else 165
        width=min(170, max_h*w/h)
        return f'![{alt}]({file.as_posix()}){{width={width:.2f}mm}}'
    rest=re.sub(r"^!\[([^\]\n]*)\]\(([^)\n]+)\)[ \t]*$",img,rest,flags=re.M)
    require(found==list(mapping), "Missing or out-of-order figures")
    rest=re.sub(r"^## (?!#)", "# ", rest, flags=re.M)
    rest=re.sub(r"^### (?!#)", "## ", rest, flags=re.M)
    # Unambiguous placeholders; no affiliation, funding, declarations inferred.
    front = ("**AUTHOR-REVIEW DRAFT — NOT FOR SUBMISSION**\n\n"
             "Authors: [confirm names and order]\n\n"
             "Affiliations and addresses: [confirm institutional affiliations]\n\n"
             "Corresponding author: [confirm name, email and telephone]\n\n"
             "ORCID: [confirm if available]\n\n"
             "Acknowledgments: [confirm contributors and funding organizations]\n\n")
    return "---\ntitle: "+json.dumps(title[2:],ensure_ascii=False)+"\n---\n\n"+front+rest

def set_repeat_header(row):
    p = row._tr.get_or_add_trPr()
    p.append(OxmlElement("w:tblHeader"))

def next_is_table(p):
    # A caption immediately precedes its table at body level. A prose
    # sentence beginning "Table 3 gives..." must not be styled as a caption.
    node=p._p.getnext()
    while node is not None and node.tag==qn("w:p") and not node.xpath(".//w:t"):
        node=node.getnext()
    return node is not None and node.tag==qn("w:tbl")


def style_docx(path, kind, table_count):
    d=Document(path)
    require(len(d.tables)==table_count, f"{kind}: wrong table count {len(d.tables)}")
    if kind in ("Manuscript","Online_Resource_1"):
        for sec in d.sections:
            sp=sec._sectPr
            for old in sp.findall(qn("w:lnNumType")):
                sp.remove(old)
            line=OxmlElement("w:lnNumType")
            line.set(qn("w:countBy"),"1")
            line.set(qn("w:start"),"1")
            line.set(qn("w:restart"),"continuous")
            line.set(qn("w:distance"),"160")
            sp.insert_element_before(line,"w:pgNumType","w:cols","w:formProt",
                                     "w:vAlign","w:noEndnote","w:titlePg",
                                     "w:textDirection","w:bidi","w:rtlGutter","w:docGrid","w:sectPrChange")
    in_references=False
    figure_paragraphs=0
    captions=0
    pending_caption=False
    for p in d.paragraphs:
        val=p.text.strip()
        if val in ("Literature cited and primary data","Additional sources"):
            in_references=True
        if val=="Statements and Declarations":
            in_references=False
        if p._p.xpath(".//w:drawing"):
            require(not pending_caption, f"{kind}: preceding figure has no caption")
            require(not val, f"{kind}: image paragraph contains caption/text")
            pending_caption=True
            figure_paragraphs+=1
            p.alignment=WD_ALIGN_PARAGRAPH.CENTER
            p.paragraph_format.keep_with_next=True
            p.paragraph_format.keep_together=True
            p.paragraph_format.space_before=Pt(8)
            p.paragraph_format.space_after=Pt(4)
        elif pending_caption and val:
            expected_label = ("S" if kind == "Online_Resource_1" else "") + str(figure_paragraphs)
            require(re.match(r"^Fig\. "+re.escape(expected_label)+r"\b", val),
                    f"{kind}: figure {expected_label} has no matching next caption")
            pending_caption=False
            captions+=1
            p.style=d.styles["Caption"]
            p.alignment=WD_ALIGN_PARAGRAPH.LEFT
            p.paragraph_format.keep_together=True
            p.paragraph_format.keep_with_next=False
        elif re.match(r"^Table (S?\d+)\b",val) and next_is_table(p):
            p.style=d.styles["Caption"]
            p.alignment=WD_ALIGN_PARAGRAPH.LEFT
            p.paragraph_format.keep_with_next=True
            p.paragraph_format.keep_together=True
        elif in_references and not p.style.name.startswith("Heading"):
            p.paragraph_format.space_after=Pt(3)
            p.paragraph_format.line_spacing=1.05
            p.paragraph_format.keep_together=True
            for rr in p.runs:
                rr.font.size=Pt(10)
    expected_figures={"Manuscript":5,"Online_Resource_1":4,"Cover letter":0}[kind]
    require(not pending_caption and figure_paragraphs==captions==expected_figures,
            f"{kind}: figure/caption count {figure_paragraphs}/{captions}")
    for t in d.tables:
        t.autofit=False
        n=len(t.columns)
        weights={3:[.31,.32,.37],4:[.28,.22,.23,.27],5:[.32,.17,.17,.17,.17]}.get(n,[1/n]*n)
        head=[c.text.lower() for c in t.rows[0].cells]
        if n==3 and "candidate process" in head[0]: weights=[.33,.27,.40]
        if n==5 and "relative ranking" in head[0]: weights=[.29,.15,.14,.28,.14]
        for i,c in enumerate(t.columns):
            c.width=Mm(170*weights[i])
        for j,row in enumerate(t.rows):
            row._tr.get_or_add_trPr().append(OxmlElement("w:cantSplit"))
            if j==0:set_repeat_header(row)
            for i,cell in enumerate(row.cells):
                cell.width=Mm(170*weights[i])
                if j==0:
                    sh=OxmlElement("w:shd");sh.set(qn("w:fill"),"E9EDF1")
                    cell._tc.get_or_add_tcPr().append(sh)
                for p in cell.paragraphs:
                    p.paragraph_format.space_before=Pt(2)
                    p.paragraph_format.space_after=Pt(2)
                    p.paragraph_format.line_spacing=1.0
                    p.paragraph_format.keep_with_next=False
                    for rr in p.runs:
                        rr.font.name=FONT;rr.font.size=Pt(9.5)
                        if j==0:rr.bold=True
    d.core_properties.author=""
    d.core_properties.subject="Author-review draft; author information pending"
    d.save(path)
    if kind in ("Manuscript","Online_Resource_1"):
        with ZipFile(path) as z:
            root=ET.fromstring(z.read("word/document.xml"))
        w="{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
        secs=list(root.iter(w+"sectPr"))
        require(bool(secs),"Document has no section")
        for sec in secs:
            ln=sec.find(w+"lnNumType")
            require(ln is not None and ln.get(w+"countBy")=="1" and
                    ln.get(w+"restart")=="continuous","Continuous line numbers missing")

def source_visible_paragraphs(ast):
    """Collect rendered source text from the Pandoc AST, not generated plain-list labels."""
    def inline(v):
        if isinstance(v,list): return "".join(inline(x) for x in v)
        if not isinstance(v,dict): return ""
        t=v.get("t"); c=v.get("c")
        if t=="Str": return c
        if t in ("Space","SoftBreak","LineBreak"): return " "
        if t=="Image": return ""  # alternative text is not body text
        if t in ("Link","Span"): return inline(c[1])
        if t in ("Code","Math"): return c[1]
        if t in ("Quoted","Cite"): return inline(c[1])
        if t in ("Note","RawInline"): return ""
        return inline(c)
    def walk(v):
        if isinstance(v,list):
            for x in v: yield from walk(x)
        elif isinstance(v,dict):
            t=v.get("t"); c=v.get("c")
            if t in ("Para","Plain"):
                yield inline(c)
            elif t=="Header":
                yield inline(c[2])
            elif t=="CodeBlock":
                yield c[1]
            elif t=="LineBlock":
                yield " ".join(inline(x) for x in c)
            elif t=="RawBlock":
                require(False,"Unexpected raw block in source")
            else:
                for x in v.values(): yield from walk(x)
    title=ast.get("meta",{}).get("title",{})
    result=[inline(title.get("c",[]))]
    result.extend(walk(ast["blocks"]))
    return [p for p in result if p.strip()]

def docx_visible_paragraphs(path):
    """Read actual visible OOXML including hyperlink runs and table cells."""
    with ZipFile(path) as z:
        root=ET.fromstring(z.read("word/document.xml"))
    w="{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
    m="{http://schemas.openxmlformats.org/officeDocument/2006/math}"
    body=root.find(w+"body")
    result=[]
    for p in body.iter(w+"p"):
        pieces=[]
        for node in p.iter():
            if node.tag in (w+"t",m+"t"):
                pieces.append(node.text or "")
            elif node.tag in (w+"br",w+"tab"):
                pieces.append(" ")
        s="".join(pieces)
        if s.strip():result.append(s)
    return result

def manuscript_word_and_caption_audit(path, kind):
    paragraphs=docx_visible_paragraphs(path)
    count=lambda xs:sum(len(x.split()) for x in xs)
    expected=4 if kind=="Manuscript" else 9
    prefix=r"Table\s+" if kind=="Manuscript" else r"Table\s+S"
    # Audit top-level paragraphs actually attached to each table, rather
    # than scanning prose or cells for a leading table reference.
    doc=Document(path)
    caps=[]
    for p in doc.paragraphs:
        if not next_is_table(p):
            continue
        match=re.match("^"+prefix+r"(\d+)\b",p.text.strip())
        require(match is not None,kind+": table without a numbered preceding caption")
        require(p.style.name=="Caption",kind+": preceding paragraph not styled as Caption")
        caps.append(int(match.group(1)))
    require(caps==list(range(1,expected+1)),
            f"{kind}: table captions not sequential: {caps}")
    result={"table_caption_numbers":caps}
    if kind=="Manuscript":
        ia,ii,ir,ide=[paragraphs.index(x) for x in
                      ("Abstract","Introduction","Literature cited and primary data","Statements and Declarations")]
        kw=[i for i,x in enumerate(paragraphs) if x.startswith("Keywords")]
        require(len(kw)==1 and ia<kw[0]<ii<ir<ide,"Word count section boundaries invalid")
        abstract=count(paragraphs[ia:kw[0]])
        body=count(paragraphs[ii:ir])
        declarations=count(paragraphs[ide:])
        front=count(paragraphs[:ia])
        keywords=count(paragraphs[kw[0]:ii])
        conservative=body+declarations+front+keywords
        result.update(word_count_method="Whitespace count of actual visible Word OOXML; includes table cells and captions; not Microsoft Word's native counter",
                      abstract_including_labels=abstract,main_body_including_tables_captions=body,
                      declarations=declarations,front_placeholders=front,keywords=keywords,
                      conservative_nonreference_nonabstract_total=conservative,
                      abstract_limit_250=abstract<=250,conservative_limit_8500=conservative<=8500,
                      limits_note="Based on previously checked journal instructions; final completed author fields and native Word count still required.")
        require(abstract<=250 and conservative<=8500,"Author-review draft exceeds conservative word-count gate")
    return result

def pandoc_doc(md, dest, reference, kind, table_count):
    run("pandoc", md, "--from=markdown-implicit_figures",
        "--to=docx", "--reference-doc="+str(reference), "-o", dest)
    style_docx(dest,kind,table_count)
    # The prior Pandoc DOCX-to-plain audit miscounted Caption-style cross-references.
    # Compare source AST to actual document.xml instead. Do not waive any number.
    ast=json.loads(run("pandoc",md,"--from=markdown-implicit_figures","--to=json",
                       capture_output=True,text=True).stdout)
    before=source_visible_paragraphs(ast)
    after=docx_visible_paragraphs(dest)
    token=r"(?<![A-Za-z0-9])[-+−]?\d+(?:[.,]\d+)*(?:%|°)?"
    nums=lambda pp:[tuple(re.findall(token,p)) for p in pp if re.search(token,p)]
    a,b=nums(before),nums(after)
    ca=Counter(n for p in a for n in p)
    cb=Counter(n for p in b for n in p)
    missing=ca-cb; extra=cb-ca
    if missing or extra:
        print("NUMERIC_XML_AUDIT_DIAGNOSTIC "+json.dumps({
            "missing":dict(missing),"extra":dict(extra),
            "source_examples":[p[:250] for p in before if set(re.findall(token,p))&set(missing)][:20],
            "word_examples":[p[:250] for p in after if set(re.findall(token,p))&set(extra)][:20]},ensure_ascii=False),flush=True)
    require(not missing and not extra,f"{kind}: actual OOXML numeric mismatch; missing={missing}, extra={extra}")
    # Verify paragraph-level numeric sequences too, allowing no token to move
    # from one paragraph or table cell to another. Word table cells are in source order.
    require(a==b,f"{kind}: numeric paragraph sequences differ; counts agree but placement requires audit")
    return {"source_numeric_tokens":sum(ca.values()),"missing_numeric_tokens":{},
            "extra_numeric_tokens":{},"numeric_paragraph_order":"pass",
            "numeric_audit":"Pandoc source AST vs visible Word XML, including tables and hyperlinks",
            "tables":table_count,"docx_sha256":sha(dest)}

def to_pdf(docx, target_dir, work):
    run("libreoffice","-env:UserInstallation=file://"+str(work/"lo_profile"),
        "--headless","--convert-to","pdf","--outdir",target_dir,docx,
        capture_output=True,text=True)
    p=target_dir/(docx.stem+".pdf")
    require(p.is_file() and p.stat().st_size>5000, "PDF not created "+str(docx))
    return p

def inspect_pdf(pdf, work, previews, log_previews):
    info=run("pdfinfo",pdf,capture_output=True,text=True).stdout
    pages=int(re.search(r"^Pages:\s+(\d+)",info,re.M).group(1))
    require(1<=pages<=100,"Unexpected page count "+str(pages))
    raw=run("pdftotext","-layout",pdf,"-",capture_output=True,text=True).stdout
    require("\ufffd" not in raw,"Replacement glyph in extracted PDF text")
    texts=raw.split("\f")[:pages]
    require(len(texts)==pages and all(len(t.strip())>25 for t in texts),
            "Potential blank or text-free page "+pdf.name)
    folder=previews/pdf.stem; folder.mkdir(parents=True,exist_ok=True)
    run("pdftoppm","-r","95","-png",pdf,folder/"page")
    files=sorted(folder.glob("page-*.png"),key=lambda p:int(p.stem.split("-")[-1]))
    require(len(files)==pages,"Page raster count mismatch")
    # Save all page images for author inspection. Log compact contact sheets
    # (not a replacement for full-scale visual proofreading).
    for start in range(0,pages,6):
        batch=files[start:start+6]; canvas=Image.new("RGB",(900,1320),"#dfe3e7")
        dr=ImageDraw.Draw(canvas)
        for i,p in enumerate(batch):
            with Image.open(p) as im:
                im.thumbnail((286,623))
                x=7+(i%3)*300+(286-im.width)//2
                y=24+(i//3)*660
                canvas.paste(im,(x,y))
            dr.text((8+(i%3)*300,4+(i//3)*660),f"{pdf.stem} / {start+i+1}",fill="black")
        sheet=previews/f"{pdf.stem}_pages_{start+1:02d}-{start+len(batch):02d}.jpg"
        canvas.save(sheet,quality=82)
        if log_previews:
            print("PACKAGE_PREVIEW "+sheet.name+" "+base64.b64encode(sheet.read_bytes()).decode(),flush=True)
    return {"pages":pages,"pdf_sha256":sha(pdf),"all_pages_rasterized":True,
            "text_extraction_nonblank":True}

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--work",type=Path,required=True)
    parser.add_argument("--ref",required=True)
    parser.add_argument("--log-previews",action="store_true")
    a=parser.parse_args()
    out=a.out.resolve();work=a.work.resolve()
    out.mkdir(parents=True,exist_ok=True);work.mkdir(parents=True,exist_ok=True)
    figures=out/"Figures";figures.mkdir(exist_ok=True)
    previews=work/"previews";previews.mkdir(exist_ok=True)
    require(re.fullmatch(r"[0-9a-f]{40}",a.ref),"Expected immutable commit")
    # Original exporter and checked numerical figure ledger are untouched.
    run("node",ROOT/"scripts/build_hwi_mechanism_fig5.mjs","--check")
    run("node",ROOT/"scripts/build_hwi_supp_figS2.mjs","--check")
    run("python",ROOT/"scripts/export_hwi_submission_figures.py","--out",figures)
    additional=convert_additional_figures(figures,work)
    reference=make_reference(work)
    report={"source_revision":a.ref,"scope":"Author-review package; no new analyses, author approval, license clearance, DOI deposit or submission.",
            "source_hashes":{MAIN:sha(DOCS/MAIN),SUP:sha(DOCS/SUP)},
            "additional_figures":additional,"documents":{}}
    for name,source,mapping,ntables in [
            ("Manuscript",MAIN,MAIN_IMAGES,4),
            ("Online_Resource_1",SUP,SUP_IMAGES,9)]:
        md=work/(name+".md")
        md.write_text(make_markdown(DOCS/source,mapping,figures,a.ref),encoding="utf-8")
        docx=out/(name+".docx")
        check=pandoc_doc(md,docx,reference,name,ntables)
        check.update(manuscript_word_and_caption_audit(docx,name))
        pdf=to_pdf(docx,out,work)
        check.update(inspect_pdf(pdf,work,previews,a.log_previews))
        # Inspect the margin labels in the actual PDF in addition to Word XML.
        bbox=run("pdftotext","-bbox",pdf,"-",capture_output=True,text=True).stdout
        br=ET.fromstring(bbox)
        numbers=[]
        for word in br.iter():
            if word.tag.split("}")[-1]!="word": continue
            if (re.fullmatch(r"\d+",word.text or "") and
                float(word.get("xMax","999"))<54 and
                35<float(word.get("yMin","0"))<805):
                numbers.append(int(word.text))
        require(len(numbers)>100 and max(numbers)>100,
                f"{name}: rendered line numbering not detected")
        check["continuous_line_numbering"]="Word section properties and PDF margin labels verified"
        check["rendered_margin_number_count"]=len(numbers)
        report["documents"][name]=check
    cover=DOCS/"landscape_ecology_cover_letter_draft.md"
    letter=out/"Cover_letter_draft.docx"
    run("pandoc",cover,"--from=markdown","--to=docx","--reference-doc="+str(reference),"-o",letter)
    style_docx(letter,"Cover letter",0)
    cover_pdf=to_pdf(letter,work,work)
    report["documents"]["Cover_letter_draft"]=inspect_pdf(cover_pdf,work,previews,a.log_previews)
    shutil.copyfile(DOCS/"HWI_SUBMISSION_PACKAGE_README_20261207.md",out/"READ_ME_FIRST.md")
    shutil.copyfile(DOCS/"HWI_REPRODUCIBILITY_MANIFEST_20261207.json",out/"Reproducibility_manifest.json")
    shutil.copyfile(DOCS/"HWI_SOURCE_IDENTITY_SUCCESS_20261207.json",out/"Source_identity_receipt_summary.json")
    shutil.copyfile(DOCS/"HWI_HISTORICAL_REPLAY_MANIFEST_20261208.json",out/"Historical_replay_manifest.json")
    shutil.copyfile(DOCS/"HWI_HISTORICAL_REPLAY_SUCCESS_20261208.json",out/"Historical_replay_receipt_summary.json")
    shutil.copyfile(DOCS/"HWI_RAW_AGGREGATE_RECONSTRUCTION_MANIFEST_20261208.json",out/"Raw_aggregate_reconstruction_manifest.json")
    shutil.copyfile(DOCS/"HWI_RAW_AGGREGATE_RECONSTRUCTION_SUCCESS_20261208.json",out/"Raw_aggregate_reconstruction_receipt.json")
    shutil.copyfile(DOCS/"HWI_SOURCE_RIGHTS_AUDIT_20261208.json",out/"Source_rights_audit.json")
    shutil.copyfile(DOCS/"HWI_ROAD_FRAME_REPLAY_SUCCESS_20261208.json",out/"Road_frame_replay_receipt.json")
    shutil.copyfile(DOCS/"HWI_FRANCE_PATH_GAP_SUCCESS_20261213.json",out/"France_path_gap_receipt.json")
    shutil.copyfile(DOCS/"HWI_FRANCE_PATH_GAP_FROZEN_20261213.md",out/"France_path_gap_design.md")
    shutil.copyfile(DOCS/"HWI_FRANCE_DIRECTION_REVIEWER_AUDIT_20261213.md",out/"France_direction_reviewer_audit.md")
    shutil.copyfile(DOCS/"HWI_537_SCOPED_STATUS_SUCCESS_20261213.json",out/"Scoped_status_receipt.json")
    shutil.copyfile(DOCS/"HWI_537_SCOPED_STATUS_GATE_20261213.md",out/"Scoped_status_design.md")
    shutil.copyfile(DOCS/"HWI_ROAD_REPLAY_SUCCESS_20261213.json",out/"Road_full_replay_receipt.json")
    # Include only intended documents, figures and provenance; no raw records.
    report["files"]=[{"path":p.relative_to(out).as_posix(),"bytes":p.stat().st_size,"sha256":sha(p)}
                     for p in sorted(out.rglob("*")) if p.is_file()]
    (out/"package_build_report.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
    print("PACKAGE_REPORT "+json.dumps({k:v for k,v in report.items() if k!="files"}),flush=True)

if __name__=="__main__":
    main()
