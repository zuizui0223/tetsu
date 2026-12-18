"""Access exactly the same 10-m raster windows from local tiles or cached native COG blocks."""

from concurrent.futures import ThreadPoolExecutor
import os, threading
from collections import OrderedDict
import numpy as np
import tifffile, fsspec, requests
from affine import Affine
from rasterio.crs import CRS
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry


class SparseTile:
    def __init__(self, name, cache, *, memory_only=False):
        self.compressed = {} if memory_only else None
        self.url = f"https://io-10m-annual-lulc.s3.amazonaws.com/{name}.tif"
        self.sessions = threading.local()
        h = self.session().head(self.url, timeout=55)
        h.raise_for_status()
        self.etag = h.headers["ETag"]
        self.folder = cache / "blocks" / (name + "_" + self.etag.strip('"'))
        self.folder.mkdir(parents=True, exist_ok=True)
        self.raw = fsspec.open(
            self.url, block_size=2**20, headers={"If-Match": self.etag}
        ).open()
        self.tif = tifffile.TiffFile(self.raw)
        self.p = self.tif.pages[0]
        p = self.p
        self.crs = CRS.from_epsg(
            int(self.tif.geotiff_metadata["ProjectedCSTypeGeoKey"])
        )
        x, y = p.tags["ModelTiepointTag"].value[3:5]
        assert p.tags["ModelPixelScaleTag"].value[:2] == (10.0, 10.0)
        self.transform = Affine(10, 0, x, 0, -10, y)
        self.bw = p.tilewidth
        self.bh = p.tilelength
        self.ncols = (p.imagewidth + self.bw - 1) // self.bw
        self.memory = OrderedDict()

    def session(self):
        if not hasattr(self.sessions, "s"):
            s = requests.Session()
            s.mount(
                "https://",
                HTTPAdapter(
                    max_retries=Retry(
                        total=4,
                        backoff_factor=0.4,
                        status_forcelist=[429, 500, 502, 503, 504],
                    )
                ),
            )
            self.sessions.s = s
        return self.sessions.s

    def __enter__(self):
        return self

    def __exit__(self, *_):
        self.tif.close()
        self.raw.close()

    def blocks(self, x0, y0, x1, y1):
        for row in range(
            max(0, y0) // self.bh, (min(self.p.imagelength, y1) - 1) // self.bh + 1
        ):
            for col in range(
                max(0, x0) // self.bw, (min(self.p.imagewidth, x1) - 1) // self.bw + 1
            ):
                yield row, col, row * self.ncols + col

    def prefetch(self, bounds):
        needed = set()
        for x, y, X, Y in bounds:
            c, r = ~self.transform * (x, Y)
            C, R = ~self.transform * (X, y)
            needed.update(
                k
                for _, _, k in self.blocks(
                    int(c) - 6, int(r) - 6, int(C) + 7, int(R) + 7
                )
            )
        self.fetch_blocks(needed)

    def fetch_blocks(self, needed):
        def cached(k):
            path = self.folder / f"{k}.bin"
            return (self.compressed is not None and k in self.compressed) or (
                path.is_file() and path.stat().st_size == self.p.databytecounts[k]
            )

        missing = sorted(
            (self.p.dataoffsets[k], self.p.databytecounts[k], k)
            for k in needed
            if self.p.databytecounts[k] and not cached(k)
        )
        groups = []
        for item in missing:
            if (
                not groups
                or item[0] - sum(groups[-1][-1][:2]) > 120000
                or item[0] + item[1] - groups[-1][0][0] > 2**21
            ):
                groups.append([])
            groups[-1].append(item)

        def get(items):
            start = items[0][0]
            end = sum(items[-1][:2]) - 1
            r = self.session().get(
                self.url,
                headers={"Range": f"bytes={start}-{end}", "If-Match": self.etag},
                timeout=80,
            )
            r.raise_for_status()
            if (
                r.status_code != 206
                or len(r.content) != end - start + 1
                or r.headers["ETag"] != self.etag
            ):
                raise ValueError("COG range")
            for offset, n, k in items:
                if self.compressed is not None:
                    self.compressed[k] = r.content[offset - start : offset - start + n]
                    continue
                dest = self.folder / f"{k}.bin"
                tmp = dest.with_suffix(f".{os.getpid()}.part")
                tmp.write_bytes(r.content[offset - start : offset - start + n])
                os.replace(tmp, dest)

        with ThreadPoolExecutor(max_workers=8) as pool:
            list(pool.map(get, groups))

    def block_bytes(self, k):
        if self.compressed is not None and k in self.compressed:
            return self.compressed[k]
        return (self.folder / f"{k}.bin").read_bytes()

    def sample_pixels(self, x, y):
        from collections import defaultdict

        c, r = ~self.transform * (np.array(x), np.array(y))
        c, r = np.floor(c).astype(int), np.floor(r).astype(int)
        groups = defaultdict(list)
        for i in np.flatnonzero(
            (c >= 0) & (r >= 0) & (c < self.p.imagewidth) & (r < self.p.imagelength)
        ):
            groups[(int(r[i]) // self.bh) * self.ncols + int(c[i]) // self.bw].append(i)
        self.fetch_blocks(groups)
        out = np.zeros(len(c), dtype="u1")
        for k, ix in groups.items():
            if self.p.databytecounts[k]:
                a = self.p.decode(self.block_bytes(k), k)[0].reshape(self.bh, self.bw)
                out[ix] = a[r[ix] % self.bh, c[ix] % self.bw]
        return out

    def read(self, _, window, boundless, fill_value):
        c, r, w, h = map(
            int, (window.col_off, window.row_off, window.width, window.height)
        )
        out = np.zeros((h, w), dtype="u1")
        for by, bx, k in self.blocks(c, r, c + w, r + h):
            if not self.p.databytecounts[k]:
                continue
            if k not in self.memory:
                data = self.block_bytes(k)
                assert len(data) == self.p.databytecounts[k]
                self.memory[k] = self.p.decode(data, k)[0].reshape(self.bh, self.bw)
                if len(self.memory) > 150:
                    self.memory.popitem(last=False)
            block = self.memory[k]
            x = bx * self.bw
            y = by * self.bh
            i, j = max(c, x), max(r, y)
            I, J = min(c + w, x + self.bw), min(r + h, y + self.bh)
            out[j - r : J - r, i - c : I - c] = block[j - y : J - y, i - x : I - x]
        return out
