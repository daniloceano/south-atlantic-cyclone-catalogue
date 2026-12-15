"""Geographic masks used by the catalogue selection rule.

See ``config/selection.yaml`` and ``docs/selection.md`` for the definitions.
All longitudes are handled in the -180..180 convention; the tracking software
(TRACK) writes 0..360, so call :func:`normalise_lon` first.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import shapely
from shapely.geometry import LineString, shape
from shapely.ops import unary_union


def normalise_lon(lon):
    """Map longitudes to the half-open interval [-180, 180)."""
    lon = np.asarray(lon, dtype=float)
    return ((lon + 180.0) % 360.0) - 180.0


def _load_geojson(path: Path):
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)["features"]


@dataclass
class SouthAtlanticBox:
    lat_min: float
    lat_max: float
    lon_max: float
    cape_horn_lon: float
    cape_horn_lat: float
    coastal_lon_min: float


class Masks:
    """Continent and South Atlantic masks built from Natural Earth polygons."""

    def __init__(self, land, continent, box: SouthAtlanticBox):
        self.land = land
        self.continent = continent
        self.box = box
        shapely.prepare(self.land)
        shapely.prepare(self.continent)

    @classmethod
    def from_files(cls, land_path, countries_path, box: SouthAtlanticBox,
                   continent_attribute="CONTINENT", continent_value="South America"):
        land = unary_union([shape(f["geometry"]) for f in _load_geojson(Path(land_path))])
        continent = unary_union([
            shape(f["geometry"]) for f in _load_geojson(Path(countries_path))
            if f["properties"].get(continent_attribute) == continent_value
        ])
        if continent.is_empty:
            raise ValueError(f"No country with {continent_attribute} == {continent_value!r}")
        return cls(land, continent, box)

    @classmethod
    def from_config(cls, config: dict, data_dir):
        ne = config["natural_earth"]
        data_dir = Path(data_dir)
        return cls.from_files(
            data_dir / ne["land"], data_dir / ne["countries"],
            SouthAtlanticBox(**config["south_atlantic"]),
            ne["continent_attribute"], ne["continent_value"],
        )

    def on_continent(self, lon, lat):
        """True where the point is over the South American continent."""
        lon = np.atleast_1d(normalise_lon(lon))
        return shapely.intersects_xy(self.continent, lon, np.atleast_1d(np.asarray(lat, dtype=float)))

    def over_land(self, lon, lat):
        lon = np.atleast_1d(normalise_lon(lon))
        return shapely.intersects_xy(self.land, lon, np.atleast_1d(np.asarray(lat, dtype=float)))

    def in_south_atlantic(self, lon, lat):
        """True where the point is over the South Atlantic Ocean (see module doc)."""
        b = self.box
        lon = np.atleast_1d(normalise_lon(lon))
        lat = np.atleast_1d(np.asarray(lat, dtype=float))
        in_box = (lat >= b.lat_min) & (lat <= b.lat_max) & (lon <= b.lon_max) & (lon >= b.coastal_lon_min)
        ocean = np.zeros(lon.shape, dtype=bool)
        if in_box.any():
            ocean[in_box] = ~shapely.intersects_xy(self.land, lon[in_box], lat[in_box])
        candidate = in_box & ocean
        result = candidate & (lon >= b.cape_horn_lon)
        # West of the Cape Horn meridian: keep ocean points that have South American
        # land to their west on the same latitude (Atlantic shelf, not Pacific).
        west = np.flatnonzero(candidate & (lon < b.cape_horn_lon) & (lat >= b.cape_horn_lat))
        for i in west:
            ray = LineString([(b.coastal_lon_min - 15.0, lat[i]), (lon[i], lat[i])])
            result[i] = self.continent.intersects(ray)
        return result
