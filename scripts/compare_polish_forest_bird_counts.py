"""Join published railway-distance counts at Puławy to the AVONET HWI definition."""
import argparse
import json
import re
from pathlib import Path

import pandas as pd
import requests
from bs4 import BeautifulSoup


ROOT = Path(__file__).resolve().parents[1]
AVONET = ("https://raw.githubusercontent.com/BrentPease1/alan/"
          "34baf9b9241d3c2d55b92287412294cc128b0f72/data/traits/avonet.csv")
PUBLICATIONS = {
    "breeding": ("https://link.springer.com/article/10.1007/s00267-015-0528-7/tables/3",
                 "breeding3.html", 42, [283, 241, 267]),
    "autumn": ("https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0231301&type=manuscript",
               "forest_rail.xml", 29, [236, 224, 154]),
    "winter": ("https://link.springer.com/article/10.1007/s10342-019-01212-3/tables/3",
               "winter_table.html", 20, [145, 80, 123]),
}
ALIASES = {
    "C. coccothraustes": "Coccothraustes coccothraustes",
    "C . coccothraustes": "Coccothraustes coccothraustes",
    "Aeghitalos caudatus": "Aegithalos caudatus",
    "Carduelis spinus": "Spinus spinus",
    "Dendrocopos minor": "Dryobates minor",
    "Poecile montana": "Poecile montanus",
}
DISTANCES = ["30m", "280m", "530m"]


def fetch(url, path):
    if not path.exists():
        response = requests.get(url, timeout=45)
        response.raise_for_status()
        path.write_bytes(response.content)
    return path


def read_counts(path):
    if path.suffix == ".xml":
        page = BeautifulSoup(path.read_bytes(), "xml")
        table = page.find("table-wrap", id="pone.0231301.t002").table
    else:
        page = BeautifulSoup(path.read_bytes(), "html.parser")
        table = page.select_one("table")
    records = []
    for tr in table.select("tbody tr"):
        cells = [" ".join(" ".join(td.stripped_strings).split()) for td in tr.select("td")]
        if not cells or cells[0] == "Total":
            continue
        total, *counts = [int(re.match(r"\d+", item)[0]) for item in cells[-4:]]
        assert sum(counts) == total, cells
        name = cells[0]
        records.append(dict(source_species=name, species=ALIASES.get(name, name),
                            **dict(zip(DISTANCES, counts))))
    return pd.DataFrame(records)


def main(cache, output):
    cache.mkdir(parents=True, exist_ok=True)
    traits = pd.read_csv(fetch(AVONET, cache / "avonet.csv"),
                         usecols=["Species1", "Hand-Wing.Index"]).rename(
                             columns={"Species1": "species", "Hand-Wing.Index": "hwi"})
    result = {}
    for season, (url, name, n_species, totals) in PUBLICATIONS.items():
        records = read_counts(fetch(url, cache / name)).merge(
            traits, on="species", how="left", validate="one_to_one")
        assert len(records) == n_species and records.hwi.notna().all()
        assert list(records[DISTANCES].sum()) == totals
        lower = records[records.hwi < 21]
        distances = {}
        for d in DISTANCES:
            distances[d] = dict(low_detections=int(lower[d].sum()), all_detections=int(records[d].sum()),
                                low_species=int((lower[d] > 0).sum()), all_species=int((records[d] > 0).sum()))
        result[season] = dict(source=url, distances=distances, species=records.to_dict("records"))
    output.write_text(json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
                      encoding="utf-8")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache", type=Path)
    p.add_argument("--output", type=Path, default=ROOT / "docs/railway_edges/poland_forest_birds.json")
    args = p.parse_args()
    main(args.cache, args.output)
