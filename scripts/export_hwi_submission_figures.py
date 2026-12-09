#!/usr/bin/env python3
"""Render existing vector figures only; no data extraction or statistical fitting."""
import argparse
import base64
import hashlib
import json
import subprocess
from pathlib import Path
import xml.etree.ElementTree as ET

import cairosvg
from PIL import Image
from io import BytesIO

ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / "docs" / "railway_edges"
WIDTH_MM = 174
DPI = 600
SVG = "{http://www.w3.org/2000/svg}"

def require(ok, why):
    if not ok:
        raise ValueError(why)

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--log-previews", action="store_true")
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    report = []
    manuscript = (DOCS / "railway_landscape_manuscript_en.md").read_text(encoding="utf-8")
    supplement = (DOCS / "railway_landscape_supplement_en.md").read_text(encoding="utf-8")
    # Source filenames retain their original archive numbers.
    for name, label, document in [
        ("hwi_integrated_fig1.svg", 1, manuscript),
        ("hwi_directional_paper_fig2.svg", 2, manuscript),
        ("hwi_integrated_fig3.svg", 3, manuscript),
        ("hwi_integrated_fig4.svg", 4, manuscript),
        ("hwi_mechanism_fig5.svg", 5, manuscript),
        ("hwi_integrated_fig2.svg", "S1", supplement),
    ]:
        src = DOCS / name
        raw = src.read_bytes()
        require(f"]({name})" in document and f"**Fig. {label}**" in document, "Figure reference missing")
        root = ET.fromstring(raw)
        view = [float(x) for x in root.attrib["viewBox"].split()]
        w, h = view[2:]
        require(w == 980 and h > 0, "Unexpected viewBox")
        texts = list(root.iter(SVG + "text"))
        # SVG defaults here are explicitly set on a group in Fig. 2.
        inherited = 16 if label in (2, "S1") else None
        sizes = [float(t.attrib.get("font-size", inherited)) for t in texts]
        require(min(sizes) >= 16, "Below frozen minimum lettering")
        require(not list(root.iter(SVG + "image")), "Unexpected embedded raster image")
        require(not list(root.iter(SVG + "script")), "Unexpected script")
        height_mm = WIDTH_MM * h / w
        require(height_mm < 234, "Figure exceeds page height")
        root.attrib.update(width=f"{WIDTH_MM}mm", height=f"{height_mm:.10f}mm")
        content = ET.tostring(root, encoding="utf-8")
        prefix = a.out / f"Fig{label}"
        pdf = prefix.with_suffix(".pdf")
        eps = prefix.with_suffix(".eps")
        tiff = prefix.with_suffix(".tif")
        png = prefix.with_suffix(".png")
        cairosvg.svg2pdf(bytestring=content, write_to=str(pdf))
        subprocess.run(["gs","-dSAFER","-dBATCH","-dNOPAUSE","-sDEVICE=eps2write","-dAutoRotatePages=/None",f"-sOutputFile={eps}",str(pdf)],check=True,capture_output=True)
        pix_w = round(WIDTH_MM / 25.4 * DPI)
        pix_h = round(height_mm / 25.4 * DPI)
        raster = cairosvg.svg2png(bytestring=content, output_width=pix_w, output_height=pix_h)
        with Image.open(BytesIO(raster)) as im:
            im.convert("RGB").save(tiff, compression="tiff_lzw", dpi=(DPI,DPI))
        with Image.open(tiff) as im:
            require(im.size == (pix_w,pix_h) and all(abs(x-DPI) < 0.1 for x in im.info["dpi"]), "Wrong TIFF dimensions or dpi")
        # Render at modest size for human inspection; not the submission file.
        cairosvg.svg2png(bytestring=content, output_width=980, output_height=round(h), write_to=str(png))
        info = subprocess.check_output(["pdfinfo", str(pdf)], text=True)
        import re
        size = re.search(r"Page size:\s+([\d.]+) x ([\d.]+) pts",info)
        require(size is not None and abs(float(size.group(1))-WIDTH_MM/25.4*72)<.05 and abs(float(size.group(2))-height_mm/25.4*72)<.05, "Wrong PDF physical size")
        fonts = subprocess.check_output(["pdffonts",str(pdf)],text=True)
        require(all(re.search(r"\byes\s+(yes|no)\s+(yes|no)\s+\d+\s+\d+\s*$", f) for f in fonts.splitlines()[2:] if f.strip()), "PDF has a nonembedded font")
        require(eps.read_bytes().startswith(b"%!PS-Adobe"), "Invalid EPS output")
        row = {"figure":label,"source":name,"source_sha256":hashlib.sha256(raw).hexdigest(),"width_mm":WIDTH_MM,"height_mm":height_mm,"min_font_pt":min(sizes)*WIDTH_MM/w*72/25.4,"tiff_pixels":[pix_w,pix_h],"tiff_dpi":DPI,"pdf_font_report":fonts,"files":{f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in (pdf,eps,tiff,png)}}
        report.append(row)
        if a.log_previews:
            print(f"FIGURE_PREVIEW_{label} "+base64.b64encode(png.read_bytes()).decode(),flush=True)
    result = {"status":"exported","figures":report,"limits":"Automated render, physical dimensions and file checks; visual and scientific author review separate."}
    (a.out / "figure_export_report.json").write_text(json.dumps(result,indent=2)+"\n")
    print("FIGURE_EXPORT_REPORT "+json.dumps(result),flush=True)

if __name__ == "__main__":
    main()
