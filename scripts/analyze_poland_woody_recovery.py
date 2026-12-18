"""Reconstruct the mature-woody-plant field observation in Galera et al. (2012)."""
import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import re

import pymupdf

URL = "https://apcz.umk.pl/EQ/article/download/v10090-012-0003-5/2369/8684"
SHA256 = "5ab41f5f42f5c554f61b5bd7cab9254abd816810f3bf6676c1379f80ff8e3f56"
DOCS = Path(__file__).resolve().parents[1]/"docs"/"railway_edges"


def aggregate(rows, group):
    groups = defaultdict(list)
    for row in rows:
        groups[group(row)].append(row)
    return {key:dict(sites=len(v),mature=sum(r["mature"] for r in v)) for key,v in sorted(groups.items())}


def run(path):
    content = path.read_bytes()
    assert hashlib.sha256(content).hexdigest()==SHA256
    with pymupdf.open(stream=content,filetype="pdf") as doc:
        table = doc[2].get_text(sort=True)
        result_text = doc[3].get_text(sort=True)
    reported = re.search(r"sites: ([A-K0-9, and\-]+) in Table 1",result_text).group(1)
    mature = set()
    for letter,first,last in re.findall(r"([A-K])(\d+)(?:-(\d+))?",reported):
        mature.update(f"{letter}{i}" for i in range(int(first),int(last or first)+1))
    rows = []
    for ln in table.splitlines():
        site = re.match(r"^\s*([A-HJK]\d+)\s+",ln)
        if not site:
            continue
        site = site[1]
        printed = re.search(r"(abandoned since (\d{4})|(?:not )?intensively used)\s+((?:df|pf|gr|ru)(?:, (?:df|pf|gr|ru))*)\s*$",ln)
        assert printed, site
        year = int(printed[2]) if printed[2] else None
        if year is None:
            age = "active"
        else:
            assert 2008-year<10 or 2007-year>10, "Site crosses the ten-year boundary during fieldwork"
            age = "over10" if 2007-year>10 else "under10"
        author = "over10" if site[0] in "ABCD" else ("under10" if site[0] in "EFGH" else "active")
        surroundings = sorted(printed[3].split(", "))
        rows.append(dict(site=site,closure_year=year,age_by_year=age,author_class=author,
                         surroundings=surroundings,mature=site in mature))
    assert len(rows)==len({r["site"] for r in rows})==41 and len(mature)==13
    assert mature<=set(r["site"] for r in rows)
    result = dict(source=URL,sha256=SHA256,survey_years=[2007,2008],plot_area_m2=120,
                  age_by_table_year=aggregate(rows,lambda r:r["age_by_year"]),
                  author_classes=aggregate(rows,lambda r:r["author_class"]),
                  within_surroundings=aggregate(rows,lambda r:r["age_by_year"]+"/"+",".join(r["surroundings"])),
                  discrepant_sites=[r["site"] for r in rows if r["age_by_year"]!=r["author_class"]],
                  sites=rows)
    (DOCS/"poland_woody_recovery.json").write_text(json.dumps(result,indent=2),encoding="utf8")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("published_pdf",type=Path,help=URL)
    run(parser.parse_args().published_pdf)
