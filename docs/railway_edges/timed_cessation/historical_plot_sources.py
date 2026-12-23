from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
import time
import requests


def fetch(url, params=None):
    for attempt in range(5):
        try:
            r = requests.get(url, params=params, timeout=(15, 90))
            r.raise_for_status()
            return r
        except requests.RequestException:
            if attempt == 4:
                raise
            time.sleep(2**attempt)


def collect(cache, receipt):
    cache.mkdir(parents=True, exist_ok=True)
    for kind, value in receipt.items():
        item = value["receipt"]
        path = cache / (kind + ".json")
        if not path.exists():
            b = fetch(item["url"]).content
            assert hashlib.sha256(b).hexdigest() == item["sha256"]
            path.write_bytes(b)
        assert hashlib.sha256(path.read_bytes()).hexdigest() == item["sha256"]
    url = "https://api.vegbank.org/plot-observations"
    first_page = cache / "vegbank_0.json.gz"
    if first_page.exists():
        count = json.loads(gzip.decompress(first_page.read_bytes()))["count"]
    else:
        count = fetch(url, {"detail": "minimal", "limit": 1}).json()["count"]
    page_size = 2000

    def page(offset):
        path = cache / f"vegbank_{offset}.json.gz"
        if path.exists():
            j = json.loads(gzip.decompress(path.read_bytes()))
        else:
            j = fetch(
                url, {"detail": "minimal", "limit": page_size, "offset": offset}
            ).json()
            assert j["count"] == count and len(j["data"]) == min(
                page_size, count - offset
            )
            temp = path.with_suffix(".tmp")
            temp.write_bytes(
                gzip.compress(json.dumps(j, ensure_ascii=False).encode("utf8"))
            )
            temp.replace(path)
        assert j["count"] == count and len(j["data"]) == min(page_size, count - offset)
        return [r["ob_code"] for r in j["data"]]

    with ThreadPoolExecutor(4) as ex:
        ids = [i for part in ex.map(page, range(0, count, page_size)) for i in part]
    assert len(ids) == len(set(ids)) == count
    return count
