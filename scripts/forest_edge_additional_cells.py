from pathlib import Path
import pandas as pd
from hwi_directional_sources import GRID
from forest_edge_inputs import RAIL
from bird_first_direction import visit_frame


def main(work, src):
    for region in [*RAIL, "us"]:
        if region == "us":
            _, de = visit_frame(src / "birdfirst", "us")
            f = dict(de)["same_team"].copy()
            old = pd.DataFrame({"cell": [], "year": []})
        else:
            old = pd.read_pickle(work / (region + "_panel.pkl"))
            f = pd.read_pickle(work / (region + ".pkl")).copy()
            if region == "fi":
                f = f[f.complete].copy()
        a, b = GRID.transform(f.lon.to_numpy(), f.lat.to_numpy())
        f["cell"] = list(
            zip(
                ((a + 17400000) // 200000).astype(int),
                ((b + 7400000) // 200000).astype(int),
            )
        )
        prev = set(zip(old.cell, old.year))
        f = (
            f[[k not in prev for k in zip(f.cell, f.year)]]
            .copy()
            .reset_index(drop=True)
        )
        f["band"] = ["CDEFGHJKLMNPQRSTUVWX"[int((lat + 80) // 8)] for lat in f.lat]
        f["zone"] = ((f.lon + 180) // 6).astype(int) + 1
        f["tile"] = [f"{z:02}{b}_{y}" for z, b, y in zip(f.zone, f.band, f.year)]
        f["doy"] = pd.to_datetime(f.date).dt.dayofyear
        # 2025 is distributed separately from the pinned annual 2017-2024 COG collection.
        if region == "fi":
            f = f[f.year <= 2024].copy()
        f.to_pickle(work / (region + "_extra.pkl"))
        print(region, len(f), len(f.tile.unique()), flush=True)


if __name__ == "__main__":
    main(Path("../forest_edge_hwi"), Path(".."))
