"""Extract dated species records from the iNaturalist Open Data export into the fixed 200-km cells."""
import argparse
import csv
import gzip
import hashlib
import io
import json
import time
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.csv as pacsv
import pyarrow.parquet as pq
from pyproj import Transformer


class Segments(io.RawIOBase):
    """Sequential reader over atomically completed HTTP ranges or the assembled object."""
    def __init__(self, path, size, chunk=32*1024**2):
        self.path, self.size, self.chunk = path, size, chunk
        self.offset, self.handle, self.index = 0, None, -1

    def readable(self):
        return True

    def readinto(self, buf):
        if self.offset == self.size:
            return 0
        index, within = divmod(self.offset, self.chunk)
        if index != self.index:
            if self.handle:
                self.handle.close()
            while True:
                try:
                    if self.path.exists():
                        self.handle = self.path.open("rb")
                        self.handle.seek(self.offset)
                    else:
                        self.handle = (Path(str(self.path)+".parts") / str(index)).open("rb")
                    break
                except FileNotFoundError:
                    time.sleep(1)
            self.index = index
        count = self.handle.readinto(memoryview(buf)[:min(len(buf), self.chunk-within, self.size-self.offset)])
        if not count:
            raise IOError("Unexpected end of observation range")
        self.offset += count
        return count


def taxa_map(taxa, avonet):
    tax = pd.read_csv(taxa, sep="\t", quoting=csv.QUOTE_NONE, low_memory=False)
    tax = tax.loc[tax.active & tax.ancestry.fillna("").str.contains(r"(?:^|/)3(?:/|$)")].copy()
    species = tax[tax["rank"] == "species"]
    traits = pd.read_excel(avonet, sheet_name="AVONET1_BirdLife")
    traits["key"] = traits.Species1.str.strip().str.casefold()
    assert not traits.key.duplicated().any()
    traits = species.assign(key=species.name.str.strip().str.casefold()).merge(traits, on="key")
    traits = traits.dropna(subset=["Hand-Wing.Index"])
    valid = set(traits.taxon_id)
    mapping = {int(t): int(t) for t in valid}
    for r in tax[tax["rank"].isin(["subspecies","variety","form"])].itertuples():
        ancestor = next((int(i) for i in reversed(r.ancestry.split("/")) if int(i) in valid), None)
        if ancestor is not None:
            mapping[r.taxon_id] = ancestor
    return mapping, traits[["taxon_id","name","Hand-Wing.Index","Migration","Habitat.Density","Trophic.Niche"]]


def main(args):
    mapping, traits = taxa_map(args.data/"taxa.csv.gz", args.avonet)
    traits.to_parquet(args.data/"traits.parquet", index=False)
    with ZipFile(args.frame) as archive:
        rows = json.loads(archive.read(archive.namelist()[0]))["years"]["2023"]
    cells = {100*r[k][0]+r[k][1] for r in rows for k in ("a","b")}
    crs = Transformer.from_crs(4326,6933,always_xy=True)
    names = ["observer_id","latitude","longitude","positional_accuracy","taxon_id","quality_grade","observed_on"]
    schema = pa.schema([("cell",pa.int32()),("sp",pa.int32()),("observer",pa.int64()),("month",pa.int8()),("year",pa.int16())])
    raw = Segments(args.data/"observations.csv.gz",args.size)
    n = 0
    with gzip.GzipFile(fileobj=io.BufferedReader(raw)) as src, pq.ParquetWriter(args.data/"birds.partial",schema,compression="zstd") as sink:
        reader = pacsv.open_csv(src,read_options=pacsv.ReadOptions(block_size=16*1024**2),
            parse_options=pacsv.ParseOptions(delimiter="\t",quote_char=False),
            convert_options=pacsv.ConvertOptions(include_columns=names,column_types={k:pa.string() for k in names}))
        valid_tax = pa.array([str(i) for i in mapping])
        for j,batch in enumerate(reader):
            keep = pc.and_(pc.equal(batch["quality_grade"],"research"),pc.is_in(batch["taxon_id"],value_set=valid_tax))
            keep = pc.and_(keep,pc.is_in(pc.utf8_slice_codeunits(batch["observed_on"],0,4),value_set=pa.array(["2023","2024","2025"])))
            df = batch.filter(keep).to_pandas()
            for col in ["observer_id","latitude","longitude","positional_accuracy","taxon_id"]:
                df[col] = pd.to_numeric(df[col],errors="coerce")
            df = df[df.positional_accuracy.between(0,1000)&df.latitude.between(-90,90)&df.longitude.between(-180,180)&df.observer_id.notna()]
            if df.empty:
                continue
            x,y = crs.transform(df.longitude.to_numpy(),df.latitude.to_numpy())
            df["cell"] = np.floor((x+17400000)/200000).astype(int)*100+np.floor((y+7400000)/200000).astype(int)
            df = df[df.cell.isin(cells)].copy()
            date = pd.to_datetime(df.observed_on,format="%Y-%m-%d",errors="coerce")
            df["month"],df["year"] = date.dt.month,date.dt.year
            df = df.dropna(subset=["month"])
            df["sp"],df["observer"] = df.taxon_id.map(mapping),df.observer_id
            if len(df):
                sink.write_table(pa.Table.from_pandas(df[schema.names],schema=schema,preserve_index=False))
                n += len(df)
            if j%250==0:
                print(j,raw.offset,n,flush=True)
    (args.data/"birds.partial").replace(args.data/"birds.parquet")
    print("completed", n, flush=True)


if __name__ == "__main__":
    p=argparse.ArgumentParser()
    p.add_argument("data",type=Path)
    p.add_argument("avonet",type=Path)
    p.add_argument("frame",type=Path)
    p.add_argument("--size",type=int,default=13930099036)
    main(p.parse_args())
