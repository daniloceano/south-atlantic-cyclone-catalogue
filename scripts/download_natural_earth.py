#!/usr/bin/env python3
"""Download the Natural Earth polygons used by the selection masks.

Files come from the pinned release tag in ``config/selection.yaml`` of
https://github.com/nvkelso/natural-earth-vector (public domain) and are checked
against the sha256 recorded below, so a silent upstream change cannot alter the
selection.

Usage: python scripts/download_natural_earth.py [--dest data/external/natural_earth]
"""

import argparse
import hashlib
import sys
import urllib.request
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from sacatalogue.paths import data_root  # noqa: E402
SHA256 = {  # release v5.1.2, checked 2026-12-15
    "ne_50m_land.geojson": "e874b27a51d146452be360cafb3cc50c86001074a67d534113e6534682f9826b",
    "ne_50m_admin_0_countries.geojson": "3e458fc036ad0a66411f2c1e6cac49c5d7bfb81cb1123bc513b22511a2b7fdeb",
}
URL = "https://raw.githubusercontent.com/nvkelso/natural-earth-vector/{tag}/geojson/{name}"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dest", default=str(data_root() / "external" / "natural_earth"))
    args = ap.parse_args()
    cfg = yaml.safe_load((ROOT / "config" / "selection.yaml").read_text())["natural_earth"]
    dest = Path(args.dest)
    dest.mkdir(parents=True, exist_ok=True)
    for name in (cfg["land"], cfg["countries"]):
        target = dest / name
        if not target.exists():
            url = URL.format(tag=cfg["release"], name=name)
            print(f"downloading {url}")
            urllib.request.urlretrieve(url, target)
        digest = hashlib.sha256(target.read_bytes()).hexdigest()
        if digest != SHA256[name]:
            print(f"sha256 mismatch for {target}: {digest}", file=sys.stderr)
            return 1
        print(f"ok {name} {digest}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
