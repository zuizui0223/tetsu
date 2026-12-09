"""Resume a public source archive without discarding fully received bytes."""

import argparse
import os
import time
from pathlib import Path
import requests


def download(url, dest):
    with requests.Session() as http:
        h = http.head(url, allow_redirects=True, timeout=45)
        h.raise_for_status()
        size = int(h.headers["Content-Length"])
        part = dest.with_suffix(".part")
        if dest.exists() and dest.stat().st_size == size:
            return dest
        for attempt in range(8):
            start = part.stat().st_size if part.exists() else 0
            if start == size:
                break
            headers = {"Range": f"bytes={start}-"} if start else {}
            if h.headers.get("ETag") and not h.headers["ETag"].startswith("W/"):
                headers["If-Match"] = h.headers["ETag"]
            try:
                with http.get(url, headers=headers, stream=True, timeout=(25, 65)) as r:
                    r.raise_for_status()
                    if start and r.status_code == 206:
                        assert r.headers["Content-Range"].startswith(f"bytes {start}-")
                    elif start and r.status_code == 200:
                        start = 0
                    with part.open("ab" if start else "wb") as w:
                        for c in r.iter_content(256 * 1024):
                            w.write(c)
                if part.stat().st_size == size:
                    break
            except (requests.RequestException, OSError):
                if attempt == 7:
                    raise
                time.sleep(3 + 2 * attempt)
        if part.stat().st_size != size:
            raise IOError(f"Incomplete {dest}")
        os.replace(part, dest)
    return dest


if __name__ == "__main__":
    a = argparse.ArgumentParser()
    a.add_argument("url")
    a.add_argument("file", type=Path)
    p = a.parse_args()
    download(p.url, p.file)
