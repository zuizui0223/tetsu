"""Build new point-count and historical rail frames used in the edge-distance search."""

import argparse
from pathlib import Path
import json
from zipfile import ZipFile

import pandas as pd
from hwi_directional_sources import GRID
from hwi_transfer_frames import france_visits

SOURCE = Path("..")
WORK = SOURCE / "edge_band_hwi"
OLD = SOURCE / "forest_edge_hwi"


def save(frame, name):
    f = frame.copy().reset_index(drop=True)
    assert f.eventID.is_unique
    xx, yy = GRID.transform(f.lon.to_numpy(), f.lat.to_numpy())
    f["cell"] = list(
        zip(
            ((xx + 17400000) // 200000).astype(int),
            ((yy + 7400000) // 200000).astype(int),
        )
    )
    zone = ((f.lon + 180) // 6).astype(int) + 1
    band = ["CDEFGHJKLMNPQRSTUVWX"[int((lat + 80) // 8)] for lat in f.lat]
    f["tile"] = [f"{z:02}{b}_{y}" for z, b, y in zip(zone, band, f.year)]
    f["doy"] = pd.to_datetime(f.date).dt.dayofyear
    f.to_pickle(WORK / (name + "_panel.pkl"))
    print(name, len(f), f.cell.nunique(), f.year.value_counts().to_dict(), flush=True)


def nz_birds():
    from hashlib import sha256

    p = SOURCE / "directional_hwi/transfer/nz5.zip"
    with ZipFile(p) as z:
        d = pd.read_csv(z.open("occurrence.txt"), sep="\t", low_memory=False)
    d = d[
        d.year.between(2020, 2024)
        & d.sampleSizeValue.eq(5)
        & d.sampleSizeUnit.eq("minutes")
        & d.samplingProtocol.eq("5 minute bird count")
        & d.coordinatePrecision.le(0.0003)
        & d.eventDate.str[5:10].between("10-01", "11-30")
    ].copy()
    d["date"] = d.eventDate.str[:10]
    d = d[
        d.eventDate.str.fullmatch(
            r"\d{4}-\d\d-\d\d[ T]\d\d:\d\d:\d\d(?:\.\d+)?", na=False
        )
        & d.recordedBy.notna()
        & d.locationID.notna()
        & d.eventID.notna()
    ]
    keys = ["locationID", "eventDate"]
    removed = d.eventRemarks.fillna("").str.contains(
        r"station not measured:\s*Y", case=False
    )
    no_clock = d.eventDate.str[11:19].eq("00:00:00")
    for n in ("informationWithheld", "dataGeneralizations"):
        if n in d:
            removed |= d[n].notna()
    if "coordinateUncertaintyInMeters" in d:
        removed |= d.coordinateUncertaintyInMeters.gt(100)
    d["exclude"] = removed | no_clock
    d["sp"] = d.scientificName.str.extract(
        r"^([A-Z][a-z-]+ [a-z-]+)", expand=False
    ).where(
        d.occurrenceStatus.eq("present")
        & d.taxonRank.str.lower().isin(["species", "subspecies"])
    )
    records = []
    bad = 0
    lookup = {}
    for key, v in d.groupby(keys, sort=True):
        if (
            v.exclude.any()
            or len(
                v[
                    ["decimalLatitude", "decimalLongitude", "recordedBy"]
                ].drop_duplicates()
            )
            != 1
        ):
            bad += 1
            continue
        r = v.iloc[0]
        ev = "NZ5-" + sha256("|".join(key).encode()).hexdigest()[:18]
        ids = sorted(set(v.eventID))
        lookup[ev] = ids
        records.append(
            dict(
                eventID=ev,
                year=int(r.year),
                date=r.date,
                observer=r.recordedBy,
                lon=r.decimalLongitude,
                lat=r.decimalLatitude,
                species=sorted(set(v.sp.dropna())),
                locationID=key[0],
                timestamp=key[1],
            )
        )
    summary = dict(
        source_event_ids=d.eventID.nunique(),
        station_start_times=d.groupby(keys).ngroups,
        excluded_start_times=bad,
        retained=len(records),
        retained_ids=sum(map(len, lookup.values())),
        multi_id_visits=sum(len(v) > 1 for v in lookup.values()),
        lookup=lookup,
    )
    (WORK / "nz_visits_rebuilt.json").write_text(json.dumps(summary), encoding="utf8")
    save(pd.DataFrame(records), "nz")


def usa():
    p = SOURCE / "birdfirst/nps.csv"
    d = pd.read_csv(p, low_memory=False)
    d = d[
        d.EventYear.between(2020, 2024)
        & d.ExcludeEvent.eq(0)
        & d.IsPointCUI.eq(0)
        & d.XYAccuracy.eq(">=5m and <14m")
        & d.Datum.eq("NAD83")
        & d.UnitCode.isin(
            ["VAFO", "HOFU", "GETT", "BOWA", "COLO", "FRSP", "RICH", "PETE"]
        )
    ].copy()
    e = d.drop_duplicates("EventID")
    e = e[
        e.VisitNumber.eq(1)
        & e.EventDate.str[5:10].between("05-15", "06-15")
        & e.ObserverID.notna()
    ].copy()
    obs = d[
        d.EventID.isin(e.EventID)
        & d.ExcludeObservation.eq(0)
        & d.Incidental.eq(0)
        & d.Juvenile.eq(0)
        & d.FirstObservation.eq(1)
        & d.FirstFiveMinutes.eq(1)
    ].copy()
    e = e[
        ~e.EventID.isin(set(obs.loc[~obs.Distance.isin(["0-50", "> 50"]), "EventID"]))
    ]
    obs = obs[obs.Distance.eq("0-50")].copy()
    obs["binom"] = obs.ScientificName.str.extract(
        r"^([A-Z][a-z-]+ [a-z-]+)", expand=False
    )
    species = (
        obs.groupby("EventID").binom.agg(lambda xs: sorted(set(xs.dropna()))).to_dict()
    )
    e["species"] = [species.get(i, []) for i in e.EventID]
    e["observer"] = e.ObserverID.astype(str)
    e["eventID"] = "NPS-" + e.EventID.astype(str)
    e = e.rename(
        columns=dict(
            EventDate="date", EventYear="year", Longitude="lon", Latitude="lat"
        )
    )
    save(
        e[
            [
                "eventID",
                "date",
                "year",
                "lon",
                "lat",
                "observer",
                "species",
                "UnitCode",
                "PointCode",
            ]
        ],
        "us",
    )


def france():
    for key in ("fr_early", "fr_late"):
        f, _ = france_visits(
            SOURCE / "europe_atlas/stoc.zip", early=key == "fr_early", years=(2019,)
        )
        base = pd.read_pickle(OLD / (key + ".pkl"))
        save(pd.concat([base, f], ignore_index=True), key)


def other():
    for name in ("tw", "au", "fi"):
        f = pd.read_pickle(OLD / (name + ".pkl"))
        if name == "fi":
            f = f[f.complete & f.year.le(2024)]
        save(f, name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("jobs", nargs="+")
    jobs = parser.parse_args().jobs
    WORK.mkdir(parents=True, exist_ok=True)
    for s in jobs:
        {"nz": nz_birds, "us": usa, "fr": france, "other": other}[s]()
