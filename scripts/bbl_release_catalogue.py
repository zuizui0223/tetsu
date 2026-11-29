"""Read the two official alternative distribution records for the pinned NABBP release."""
import hashlib
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.parse import urlsplit
from urllib.request import Request, urlopen
from xml.etree import ElementTree

DOI = "10.5066/P1CCONUX"
ITEM = "6aa98c981ba49b8cd545a29f"
FGDC = f"https://data.usgs.gov/datacatalog/metadata/USGS.{ITEM}.xml"
ATTACHMENTS = f"https://www.sciencebase.gov/catalog/file/get/{ITEM}"


def inspect_distribution(metadata_path=None):
    results = {}
    for name, url in (("published_fgdc", FGDC), ("all_attached_files", ATTACHMENTS)):
        req = Request(url, headers={"User-Agent": "tetsu-ecology-research/1.0"})
        try:
            with urlopen(req, timeout=60) as response:
                if name == "published_fgdc":
                    raw = response.read(15_000_001)
                    if len(raw) > 15_000_000:
                        raise ValueError("oversized metadata")
                    root = ElementTree.fromstring(raw)
                    if DOI.lower() not in raw.decode("utf-8", "replace").lower():
                        raise ValueError("release DOI missing from metadata")
                    if metadata_path is not None:
                        Path(metadata_path).write_bytes(raw)
                    refs = {e.text.strip() for e in root.iter() if e.tag.rsplit("}", 1)[-1]
                            in ("onlink", "networkr") and e.text and e.text.strip().startswith("https://")}
                    results[name] = {"sha256": hashlib.sha256(raw).hexdigest(), "bytes": len(raw),
                                     "distribution_links": sorted(refs)}
                else:
                    prefix = response.read(4)
                    results[name] = {"http_status": response.status,
                                     "zip_signature": prefix == b"PK\x03\x04",
                                     "size_header": response.headers.get("Content-Length"),
                                     "content_type": response.headers.get_content_type(),
                                     "download_host": urlsplit(response.geturl()).hostname}
        except (HTTPError, URLError, OSError, ValueError, ElementTree.ParseError) as err:
            results[name] = {"error": type(err).__name__, "http_status": getattr(err, "code", None)}
    return results
