#!/usr/bin/env python3
"""Download every file of the Gramcianinov et al. (2020) track database from Mendeley Data.

Dataset: "Atlantic extratropical cyclone tracks in 41 years of ERA5 and CFSR/CFSv2
databases", Mendeley Data, V4, doi:10.17632/kwcvfr52hp.4, CC BY 4.0.

All files of the requested version are downloaded untouched (README, ERA5 and
CFSR/CFSv2 folders), keeping the dataset's folder layout. Each file is checked against
the sha256 published by the Mendeley Data public API; a mismatch stops the script.
The API listing is saved next to the files (``_mendeley_api/``) as provenance, and a
manifest ``MANIFEST.sha256.txt`` (``sha256  size  relative/name``) is written at the end.

Usage:
    python scripts/download_gramcianinov.py [--dest data/raw/gramcianinov_v4] [--version 4] [--workers 6]
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from sacatalogue.paths import data_root  # noqa: E402
DATASET = "kwcvfr52hp"
API = "https://data.mendeley.com/public-api/datasets/" + DATASET
# The public API answers 403 to urllib's default User-Agent; use a plain generic one.
HEADERS = {"User-Agent": "sacatalogue-download/1.0"}


def open_url(url: str):
    return urllib.request.urlopen(urllib.request.Request(url, headers=HEADERS), timeout=300)


def get_json(url: str):
    for attempt in range(5):
        try:
            with open_url(url) as r:
                return json.load(r)
        except Exception as exc:  # network hiccup: retry with back-off
            if attempt == 4:
                raise
            print(f"retry {url}: {exc}", file=sys.stderr)
            time.sleep(5 * (attempt + 1))


def sha256_of(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def folder_paths(folders: list[dict]) -> dict[str, str]:
    """Map folder id -> relative path (e.g. 'ERA5/ExSAt')."""
    by_id = {f["id"]: f for f in folders}

    def path(fid):
        f = by_id[fid]
        parent = f.get("parent_id")
        return f["name"] if not parent else path(parent) + "/" + f["name"]

    return {fid: path(fid) for fid in by_id}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dest", default=str(data_root() / "raw" / "gramcianinov_v4"))
    ap.add_argument("--version", default="4")
    ap.add_argument("--workers", type=int, default=6)
    args = ap.parse_args()
    dest = Path(args.dest)
    meta_dir = dest / "_mendeley_api"
    meta_dir.mkdir(parents=True, exist_ok=True)

    dataset = get_json(f"{API}?version={args.version}")
    folders = get_json(f"{API}/folders/{args.version}")
    (meta_dir / "dataset.json").write_text(json.dumps(dataset, indent=1))
    (meta_dir / "folders.json").write_text(json.dumps(folders, indent=1))
    paths = folder_paths(folders)

    listing = []
    for fid, rel in [("root", "")] + sorted(paths.items(), key=lambda kv: kv[1]):
        files = get_json(f"{API}/files?folder_id={fid}&version={args.version}")
        for f in files:
            listing.append((rel, f))
    (meta_dir / "files.json").write_text(
        json.dumps([{"folder": rel, **f} for rel, f in listing], indent=1))
    print(f"{len(listing)} files listed in version {args.version}", flush=True)

    def fetch(item):
        rel, f = item
        cd = f["content_details"]
        target = dest / rel / f["filename"] if rel else dest / f["filename"]
        target.parent.mkdir(parents=True, exist_ok=True)
        expected = cd["sha256_hash"]
        if target.exists() and target.stat().st_size == cd["size"] and sha256_of(target) == expected:
            return f"ok (already present) {target.relative_to(dest)}"
        tmp = target.with_suffix(target.suffix + ".part")
        for attempt in range(5):
            try:
                with open_url(cd["download_url"]) as r, open(tmp, "wb") as out:
                    for chunk in iter(lambda: r.read(1 << 20), b""):
                        out.write(chunk)
                break
            except Exception as exc:
                if attempt == 4:
                    raise
                print(f"retry {target.name}: {exc}", file=sys.stderr, flush=True)
                time.sleep(5 * (attempt + 1))
        digest = sha256_of(tmp)
        if digest != expected or tmp.stat().st_size != cd["size"]:
            raise RuntimeError(f"MISMATCH {target}: {digest} != {expected}")
        tmp.rename(target)
        return f"ok {target.relative_to(dest)} {cd['size']} {digest}"

    # A few parallel downloads (polite to the server, much faster than one at a time).
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        for msg in pool.map(fetch, listing):
            print(msg, flush=True)

    lines = []
    for p in sorted(dest.rglob("*")):
        if p.is_file() and "_mendeley_api" not in p.parts and p.name != "MANIFEST.sha256.txt":
            rel = p.relative_to(dest).as_posix()
            lines.append(f"{sha256_of(p)}  {p.stat().st_size}  {rel}")
    (dest / "MANIFEST.sha256.txt").write_text("\n".join(lines) + "\n")
    print(f"manifest: {len(lines)} files")
    return 0


if __name__ == "__main__":
    sys.exit(main())
