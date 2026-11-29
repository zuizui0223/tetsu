"""Resolve BBL species numbers against the official species table, before AVONET matching."""

import hashlib
import re
from collections import defaultdict
from html.parser import HTMLParser
from pathlib import Path
from urllib.request import Request, urlopen

SPECIES_URL = "https://www.pwrc.usgs.gov/BBL/Bander_Portal/login/speclist.php"
REQUIRED_HEADERS = {"species number", "scientific name", "common name"}
BINOMIAL = re.compile(r"[A-Z][a-z]+ [a-z][a-z-]+")


def species_number(value):
    """BBL codes are four-digit identifiers; some exports use integers."""
    match = re.fullmatch(r"([0-9]{1,4})(?:\.0+)?", str(value).strip())
    return match.group(1).zfill(4) if match else None


class TableReader(HTMLParser):
    """Retain complete HTML table rows and combine nested text inside a cell."""

    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.tables = []
        self.current = None
        self.row = None
        self.cell = None

    def handle_starttag(self, tag, attrs):
        if tag == "table":
            self.current = []
        elif tag == "tr" and self.current is not None:
            self.row = []
        elif tag in {"td", "th"} and self.row is not None:
            self.cell = []
        elif tag == "br" and self.cell is not None:
            self.cell.append(" ")

    def handle_data(self, data):
        if self.cell is not None:
            self.cell.append(data)

    def handle_endtag(self, tag):
        if tag in {"td", "th"} and self.cell is not None:
            self.row.append(" ".join("".join(self.cell).split()))
            self.cell = None
        elif tag == "tr" and self.row is not None:
            self.current.append(self.row)
            self.row = None
        elif tag == "table" and self.current is not None:
            self.tables.append(self.current)
            self.current = self.row = self.cell = None


def parse_species_html(html):
    reader = TableReader()
    reader.feed(html)
    reader.close()
    matches = []
    for table in reader.tables:
        for idx, row in enumerate(table):
            headers = [cell.casefold() for cell in row]
            if REQUIRED_HEADERS <= set(headers):
                matches.append((headers, table[idx + 1:]))
                break
    if len(matches) != 1:
        raise ValueError("Expected one complete BBL species-number and scientific-name table")
    headers, rows = matches[0]
    id_col, name_col, common_col = (headers.index(h) for h in ("species number", "scientific name", "common name"))
    names = defaultdict(set)
    for row in rows:
        if not row or len(row) <= id_col:
            continue
        code = species_number(row[id_col])
        if code is None:
            continue
        if len(row) <= max(name_col, common_col):
            raise ValueError("Incomplete BBL species-number row")
        name, common = row[name_col], row[common_col]
        # Exclude hybrids, complexes, trinomials, blank names and ambiguous duplicate codes.
        unresolved = re.search(r"\b(?:hybrid|intergrade|unidentified|unclassified)\b|/", common, re.I)
        if unresolved or not BINOMIAL.fullmatch(name) or name.split()[-1] in {"sp", "spp"}:
            name = None
        names[code].add(name)
    mapping = {k: next(iter(v)) for k, v in names.items() if len(v) == 1 and None not in v}
    if not mapping:
        raise ValueError("No unambiguous binomials in BBL species table")
    counts = {
        "distinct_species_numbers": len(names),
        "mapped_species_numbers": len(mapping),
        "conflicting_codes": sum(len(v) > 1 for v in names.values()),
        "excluded_unresolved_codes": sum(v == {None} for v in names.values()),
    }
    return mapping, counts


def load_bbl_species(path=None):
    """Load the full public BBL table, or an offline HTML copy, and hash the source."""
    if path is None:
        req = Request(SPECIES_URL, headers={"User-Agent": "tetsu-ecology-research/1.0"})
        with urlopen(req, timeout=90) as response:
            raw = response.read()
            encoding = response.headers.get_content_charset() or "utf-8"
    else:
        raw = Path(path).read_bytes()
        encoding = "utf-8"
    try:
        html = raw.decode(encoding)
    except UnicodeDecodeError:
        html = raw.decode("cp1252")
    mapping, counts = parse_species_html(html)
    return mapping, {
        "source": SPECIES_URL,
        "input": "official web page" if path is None else "local HTML snapshot",
        "bytes": len(raw),
        "sha256": hashlib.sha256(raw).hexdigest(),
        **counts,
    }
