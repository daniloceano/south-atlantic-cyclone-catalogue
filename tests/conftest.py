import os
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="session")
def config():
    return yaml.safe_load((ROOT / "config" / "selection.yaml").read_text())


@pytest.fixture(scope="session")
def masks(config):
    from sacatalogue.masks import Masks
    data_dir = Path(os.environ.get("NATURAL_EARTH_DIR", ROOT / "data" / "external" / "natural_earth"))
    if not (data_dir / config["natural_earth"]["land"]).exists():
        pytest.skip(f"Natural Earth files not found in {data_dir} (run scripts/download_natural_earth.py)")
    return Masks.from_config(config, data_dir)
