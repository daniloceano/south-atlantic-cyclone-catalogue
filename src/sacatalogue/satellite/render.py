"""Images: coastlines and a light 10° grid over a coloured crop, WebP output.

Images are drawn at twice the final size and reduced by 2 × 2 averaging, which smooths
the nearest-neighbour sampling and anti-aliases the lines. No title and no colour bar
(the site draws the colour bar from the legend). Pixels without satellite data are
transparent.
"""

from __future__ import annotations

import io
import json
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw

COAST = (255, 215, 0, 255)     # gold
GRID = (255, 255, 255, 90)     # light, semi-transparent white
GRID_STEP = 10.0


def load_coastlines(path: str | Path) -> list[np.ndarray]:
    """Rings (lon, lat arrays) of the Natural Earth land polygons (GeoJSON)."""
    geo = json.loads(Path(path).read_text())
    rings = []
    for feat in geo["features"]:
        g = feat["geometry"]
        polys = [g["coordinates"]] if g["type"] == "Polygon" else g["coordinates"]
        for poly in polys:
            for ring in poly:
                rings.append(np.asarray(ring, dtype="float64")[:, :2])
    return rings


def _decorate(img: Image.Image, box: dict, rings, size: float) -> Image.Image:
    n = img.size[0]
    scale = n / size
    overlay = Image.new("RGBA", img.size, (0, 0, 0, 0))
    draw = ImageDraw.Draw(overlay)
    west, north = box["west"], box["north"]
    # grid
    for g in np.arange(np.ceil(west / GRID_STEP) * GRID_STEP, box["east"] + 1e-9, GRID_STEP):
        x = (g - west) * scale
        draw.line([(x, 0), (x, n)], fill=GRID, width=1)
    for g in np.arange(np.ceil(box["south"] / GRID_STEP) * GRID_STEP, north + 1e-9, GRID_STEP):
        y = (north - g) * scale
        draw.line([(0, y), (n, y)], fill=GRID, width=1)
    # coastlines (shifted by ±360° when the crop crosses the antimeridian)
    width = max(1, int(round(n / 512)))
    for ring in rings:
        lo, la = ring[:, 0], ring[:, 1]
        if la.max() < box["south"] or la.min() > north:
            continue
        for shift in (-360.0, 0.0, 360.0):
            if lo.max() + shift < west or lo.min() + shift > box["east"]:
                continue
            xy = np.column_stack(((lo + shift - west) * scale, (north - la) * scale))
            draw.line([tuple(p) for p in xy], fill=COAST, width=width)
    return Image.alpha_composite(img, overlay)


def make_image(rgba: np.ndarray, box: dict, rings, size: float = 30.0,
               quality: int = 75) -> bytes:
    """WebP bytes from an RGBA crop (drawn at 2× and reduced to half size)."""
    img = Image.fromarray(rgba, "RGBA")
    img = _decorate(img, box, rings, size)
    img = img.reduce(2)
    buf = io.BytesIO()
    alpha = np.asarray(img.getchannel("A"))
    if alpha.min() == 255:
        img.convert("RGB").save(buf, "WEBP", quality=quality, method=6)
    else:
        img.save(buf, "WEBP", quality=quality, method=6)
    return buf.getvalue()
