"""Fixed colour tables of the satellite products and the legend the site reads.

The tables are the same for both eras (GOES-16 ABI and GridSat-B1), so a 1995 and a
2019 image read alike. Values are brightness temperatures in °C. Stops are listed in
display order, warm to cold (as the site draws the colour bar); between two stops the
colour is interpolated linearly in RGB; outside the range the end colour is used. Two
stops with the same value make a sharp step (the infrared table changes from greys to
colours at -30 °C).

The true-colour recipe (:func:`true_colour`) is adapted from ``plot_true_color`` in
``produto_plot.py`` of https://github.com/Victorrani/sat_goes (commit 0828382), and the
infrared table follows its idea of greys for warm tops with a colour enhancement for
cold tops. Notice of the original work:

    MIT License

    Copyright (c) 2026 Victor Ranieri

    Permission is hereby granted, free of charge, to any person obtaining a copy
    of this software and associated documentation files (the "Software"), to deal
    in the Software without restriction, including without limitation the rights
    to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
    copies of the Software, and to permit persons to whom the Software is
    furnished to do so, subject to the following conditions:

    The above copyright notice and this permission notice shall be included in all
    copies or substantial portions of the Software.

    THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
    IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
    FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
    AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
    LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
    OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
    SOFTWARE.
"""

from __future__ import annotations

import numpy as np

# Enhanced infrared: greys from warm (black) to -30 °C (light grey), then colours for
# cold cloud tops down to -100 °C.
IR_STOPS: list[tuple[float, str]] = [
    (40.0, "#000000"),
    (-30.0, "#dcdcdc"),
    (-30.0, "#9fe8ff"),
    (-40.0, "#2f8fff"),
    (-50.0, "#00b33c"),
    (-60.0, "#ffee00"),
    (-70.0, "#ff7f00"),
    (-80.0, "#d40000"),
    (-90.0, "#ff4dff"),
    (-100.0, "#ffffff"),
]

# Water vapour: dry (warm) = dark brown, moist (cold) = white then blue.
WV_STOPS: list[tuple[float, str]] = [
    (-5.0, "#2b1600"),
    (-20.0, "#6b3d14"),
    (-30.0, "#b07a40"),
    (-40.0, "#e8d5b5"),
    (-50.0, "#ffffff"),
    (-60.0, "#a6d4f2"),
    (-70.0, "#3d8fd6"),
    (-80.0, "#0b3d91"),
]

PRODUCTS = {
    "ir": {"label": "Enhanced infrared (GOES-16 10.3 µm / GridSat 11 µm)", "units": "°C",
           "stops": IR_STOPS},
    "wv": {"label": "Water vapour (GOES-16 6.9 µm / GridSat 6.7 µm)", "units": "°C",
           "stops": WV_STOPS},
    "tc": {"label": "True colour (GOES-16, 12 UTC)", "units": None, "stops": None},
}

LUT_STEP = 0.05  # °C per entry of the lookup tables


def hex_to_rgb(colour: str) -> tuple[int, int, int]:
    c = colour.lstrip("#")
    return int(c[0:2], 16), int(c[2:4], 16), int(c[4:6], 16)


def check_stops(stops: list[tuple[float, str]]) -> None:
    """Stops must go from warm to cold (values never increasing)."""
    vals = [v for v, _ in stops]
    if any(b > a for a, b in zip(vals, vals[1:])):
        raise ValueError("stops must be in display order, warm to cold")


def build_lut(stops: list[tuple[float, str]], step: float = LUT_STEP):
    """Lookup table (tmin, step, rgb[n, 3] uint8) from colour stops."""
    check_stops(stops)
    tmax, tmin = stops[0][0], stops[-1][0]
    temps = tmin + step * np.arange(int(round((tmax - tmin) / step)) + 1)
    rgb = np.zeros((temps.size, 3), dtype="float64")
    # walk the segments from cold to warm; a step (equal values) is skipped, so the
    # value at a step takes the colour of the warmer side's segment end
    pairs = list(zip(stops[::-1][:-1], stops[::-1][1:]))  # (cold, warmer)
    for (v0, c0), (v1, c1) in pairs:
        if v1 == v0:
            continue
        m = (temps >= v0 - 1e-9) & (temps <= v1 + 1e-9)
        f = ((temps[m] - v0) / (v1 - v0))[:, None]
        rgb[m] = (1 - f) * np.array(hex_to_rgb(c0)) + f * np.array(hex_to_rgb(c1))
    return tmin, step, np.clip(np.rint(rgb), 0, 255).astype("uint8")


def apply_lut(values_c: np.ndarray, lut) -> np.ndarray:
    """RGBA uint8 image from brightness temperatures (°C); NaN → transparent."""
    tmin, step, rgb = lut
    v = np.asarray(values_c, dtype="float64")
    ok = np.isfinite(v)
    idx = np.clip(np.rint((np.where(ok, v, tmin) - tmin) / step), 0, len(rgb) - 1).astype("int64")
    out = np.zeros(v.shape + (4,), dtype="uint8")
    out[..., :3] = rgb[idx]
    out[..., 3] = np.where(ok, 255, 0)
    return out


def true_colour(c01: np.ndarray, c02: np.ndarray, c03: np.ndarray, gamma: float = 2.0) -> np.ndarray:
    """RGBA uint8 true colour from ABI reflectance factors (0–1) of bands 1, 2, 3.

    Adapted from sat_goes ``plot_true_color``: red = band 2, synthetic green =
    0.45·band 2 + 0.1·band 3 + 0.45·band 1, blue = band 1, clipped to 0–1, gamma 2.
    NaN in any band → transparent.
    """
    r = np.asarray(c02, dtype="float64")
    b = np.asarray(c01, dtype="float64")
    g = 0.45 * r + 0.1 * np.asarray(c03, dtype="float64") + 0.45 * b
    ok = np.isfinite(r) & np.isfinite(g) & np.isfinite(b)
    rgb = np.stack([r, g, b], axis=-1)
    rgb = np.clip(np.where(ok[..., None], rgb, 0.0), 0.0, 1.0) ** (1.0 / gamma)
    out = np.zeros(r.shape + (4,), dtype="uint8")
    out[..., :3] = np.rint(rgb * 255).astype("uint8")
    out[..., 3] = np.where(ok, 255, 0)
    return out


def legend() -> dict:
    """The legend the site reads (``data/processed/satellite_legend.json``)."""
    products = {}
    for name, p in PRODUCTS.items():
        entry = {"label": p["label"], "units": p["units"]}
        if p["stops"] is not None:
            check_stops(p["stops"])
            entry["stops"] = [[float(v), c] for v, c in p["stops"]]
        products[name] = entry
    return {"products": products}
