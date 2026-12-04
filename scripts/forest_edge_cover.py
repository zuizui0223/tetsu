"""Annual forest-to-open interfaces from mapped cover, independently of bird detections."""

from dataclasses import dataclass
import numpy as np
import shapely
from rasterio.windows import Window
from shapely.geometry import LineString
from shapely.ops import substring
from skimage.measure import find_contours

VALID = np.array([1, 2, 4, 5, 7, 8, 9, 11])


@dataclass
class Chip:
    cover: np.ndarray
    x0: float
    y0: float

    @classmethod
    def bounds(cls, ds, bounds):
        xmin, ymin, xmax, ymax = bounds
        # Native UTM tile origin (10 m pixels) fixes the 5x5 lattice.
        c0, r0 = ~ds.transform * (xmin, ymax)
        c1, r1 = ~ds.transform * (xmax, ymin)
        c0, r0 = 5 * np.floor(np.array([c0, r0]) / 5).astype(int)
        c1, r1 = 5 * np.ceil(np.array([c1, r1]) / 5).astype(int)
        arr = ds.read(
            1, window=Window(c0, r0, c1 - c0, r1 - r0), boundless=True, fill_value=0
        )
        x0, y0 = ds.transform * (c0, r0)
        return cls(arr, x0, y0)

    def samples(self, xy):
        xy = np.array(xy)
        x = np.floor((xy[..., 0] - self.x0) / 10).astype(int)
        y = np.floor((self.y0 - xy[..., 1]) / 10).astype(int)
        h, w = self.cover.shape
        return np.where(
            (x >= 0) & (y >= 0) & (x < w) & (y < h),
            self.cover[y.clip(0, h - 1), x.clip(0, w - 1)],
            0,
        )

    def habitat(self, x, y):
        offsets = np.array(
            [
                (i, j)
                for i in range(-200, 201, 100)
                for j in range(-200, 201, 100)
                if i * i + j * j <= 40000
            ]
        )
        vals = self.samples(np.array([x, y]) + offsets)
        vals = vals[np.isin(vals, VALID)]
        if len(vals) < 11:
            return None
        return np.array(
            [(vals == v).mean() for v in [2, 5, 7]]
            + [np.mean(~np.isin(vals, [2, 5, 7]))]
        )

    def margins(self):
        h, w = self.cover.shape
        blocks = self.cover.reshape(h // 5, 5, w // 5, 5)
        valid = np.isin(blocks, VALID).sum(axis=(1, 3))
        tree = (blocks == 2).sum(axis=(1, 3)) / 25
        op = np.isin(blocks, [8, 11]).sum(axis=(1, 3)) / 25

        def coarse_class(xy):
            rr = np.floor((self.y0 - xy[..., 1]) / 50).astype(int)
            cc = np.floor((xy[..., 0] - self.x0) / 50).astype(int)
            mask = (rr >= 0) & (cc >= 0) & (rr < h // 5) & (cc < w // 5)
            rr = rr.clip(0, h // 5 - 1)
            cc = cc.clip(0, w // 5 - 1)
            return np.where(
                mask & (valid[rr, cc] >= 20),
                np.where(tree[rr, cc] > 0.5, 1, np.where(op[rr, cc] > 0.5, 2, 0)),
                0,
            )

        segments = []
        for pts in find_contours(tree, 0.5, mask=valid >= 20):
            if len(pts) < 8:
                continue
            raw = LineString(
                np.c_[
                    self.x0 + (pts[:, 1] + 0.5) * 50, self.y0 - (pts[:, 0] + 0.5) * 50
                ]
            )
            line = raw.simplify(10)
            if line.length < 400:
                continue
            dst = np.arange(25, line.length - 24, 50)
            if len(dst) < 8:
                continue

            def xy(positions):
                return shapely.get_coordinates(
                    shapely.line_interpolate_point(line, positions)
                )

            origin = xy(dst)
            direction = xy(dst + 25) - xy(dst - 25)
            norm = np.linalg.norm(direction, axis=1)
            v = direction / np.maximum(norm[:, None], 0.01)
            perp = np.stack([-v[:, 1], v[:, 0]], axis=1)
            shift = perp[:, None, :] * np.array([60, 100, 140])[None, :, None]
            l, r = (
                coarse_class(origin[:, None, :] + shift),
                coarse_class(origin[:, None, :] - shift),
            )
            ok1 = (
                (np.sum(l == 1, axis=1) >= 2)
                & (np.sum(r == 2, axis=1) >= 2)
                & (norm > 0)
            )
            ok2 = (
                (np.sum(l == 2, axis=1) >= 2)
                & (np.sum(r == 1, axis=1) >= 2)
                & (norm > 0)
            )
            for mask in (ok1, ok2):
                starts = np.flatnonzero(
                    np.diff(np.r_[False, mask, False].astype(int)) == 1
                )
                ends = np.flatnonzero(
                    np.diff(np.r_[False, mask, False].astype(int)) == -1
                )
                for start, end in zip(starts, ends):
                    if end - start >= 8:
                        segments.append(
                            substring(line, dst[start] - 25, dst[end - 1] + 25)
                        )
        return segments
