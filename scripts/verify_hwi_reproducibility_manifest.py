#!/usr/bin/env python3
"""Verify immutable source identities; no data retrieval, no biological model fitting."""
import argparse
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "docs/railway_edges/HWI_REPRODUCIBILITY_MANIFEST_20261207.json"

def require(ok, message):
    if not ok:
        raise ValueError(message)

def verify(archives_dir=None):
    m = json.loads(MANIFEST.read_text(encoding="utf-8"))
    require(m["version"] == "tetsu-hwi-reproducibility-manifest-v1", "Wrong manifest")
    checks = []
    paths = set()
    for row in m["repo_files"]:
        rel = Path(row["path"])
        require(not rel.is_absolute() and ".." not in rel.parts and row["path"] not in paths, "Invalid or repeated path")
        paths.add(row["path"])
        p = ROOT / rel
        require(p.is_file() and p.resolve().is_relative_to(ROOT), f"Missing or external file {rel}")
        data = p.read_bytes()
        require(len(data) == row["bytes"], f"Length mismatch {rel}")
        digest = hashlib.sha1(f"blob {len(data)}\0".encode() + data).hexdigest()
        require(digest == row["git_blob_sha1"], f"Git blob mismatch {rel}")
        if "sha256" in row:
            require(hashlib.sha256(data).hexdigest() == row["sha256"], f"SHA256 mismatch {rel}")
        checks.append({"file":row["path"],"git_blob_sha1":digest,"bytes":len(data)})
    ids = set()
    names = set()
    archive_checks = []
    for row in m["archives"]:
        name = Path(row["filename"])
        require(name.name == str(name) and row["id"] not in ids and str(name) not in names, "Invalid archive identity")
        ids.add(row["id"]); names.add(str(name))
        require(len(row["sha256"]) == 64 and row["bytes"] > 0, "Invalid digest metadata")
        if archives_dir is None:
            continue
        p = archives_dir / name
        raw = p.read_bytes()
        require(len(raw) == row["bytes"], f"ZIP length mismatch: {name}")
        digest = hashlib.sha256(raw).hexdigest()
        require(digest == row["sha256"], f"ZIP SHA256 mismatch: {name}")
        with ZipFile(p) as z:
            require(z.testzip() is None, f"ZIP CRC mismatch: {name}")
            for member in row["members"]:
                require(sum(Path(n).name == member for n in z.namelist()) == 1, f"ZIP member mismatch: {member}")
            if row["role"] == "executed_AVONET_source_audit":
                json_members = [n for n in z.namelist() if n.endswith(".json")]
                require(len(json_members) == 1, "AVONET audit member mismatch")
                av = json.loads(z.read(json_members[0]))
                av = av.get("bird_trait_source_audit", av)
                a = m["raw_sources"]["AVONET"]
                require(av["source"]["source_SHA256"] == a["actual_source_sha256"], "AVONET executed SHA mismatch")
                require(av["source"]["source_bytes"] == a["actual_source_bytes"] and av["source"]["git_blob_sha1"] == a["actual_source_git_blob"], "AVONET source length/blob mismatch")
                require(av["source"]["source_url"] == a["actual_source_url"], "AVONET source route mismatch")
                require(av["source_rows"] == a["actual_source_rows"] and av["match"]["matched"] == a["matched_species"], "AVONET match mismatch")
                require(av["match"]["HWI_median_matched_external_pool"] == a["median"] and av["match"]["guild_species_counts"]["low_HWI"] == a["low"] and av["match"]["guild_species_counts"]["high_HWI"] == a["high"], "AVONET group mismatch")
        archive_checks.append({"artifact":row["id"],"file":str(name),"sha256":digest,"bytes":len(raw),"crc":"pass"})
    require(len(ids) == 6, "Archive support changed")
    return {"status":"pass", "manifest_input_revision":m["input_revision"],"repo_files_verified":len(checks),"archive_bytes_verified":len(archive_checks),"repo_files":checks,"archive_checks":archive_checks,"scope":"File identity only; no raw observation reconstruction, model replay, permanent preservation or rights clearance."}

if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--archives",type=Path)
    p.add_argument("--out",type=Path)
    a = p.parse_args()
    result = verify(a.archives)
    if a.out:
        a.out.parent.mkdir(parents=True,exist_ok=True)
        a.out.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(json.dumps({k:v for k,v in result.items() if k not in ("repo_files","archive_checks")},ensure_ascii=False))
