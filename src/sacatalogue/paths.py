"""Where the data are: ``SACAT_DATA`` if set, else ``data_root`` of config/paths.yaml."""
from __future__ import annotations

import os
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[2]


def data_root() -> Path:
    """Folder that holds ``raw/``, ``external/`` and ``processed/``."""
    value = os.environ.get("SACAT_DATA") or yaml.safe_load((ROOT / "config" / "paths.yaml").read_text())["data_root"]
    return ROOT / Path(value).expanduser()  # an absolute path replaces ROOT
