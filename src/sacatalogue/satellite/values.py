"""Brightness-temperature crops stored as values (front CM-10).

Infrared (``ir``) and water vapour (``wv``) crops are stored as the measured
brightness temperature, not as coloured images, so the site can colour them in the
browser (any colour map), read the value under the cursor and draw an exact legend.
True colour (``tc``) is an RGB composite and stays a WebP image (CM-05).

File format (``.u8.gz``), one file per crop, the same crop as CM-05 (30° × 30° plate
carrée centred on the track position, 512 × 512 pixels, row 0 = north):

- body: ``width × height`` unsigned bytes, row-major (row 0 north, column 0 west),
  no header; compressed with gzip (RFC 1952, level 9, ``mtime`` 0);
- byte 0 = no data (outside the disk or the grid, fill values);
- bytes 1–255 = ``vmin + (b - 1) · (vmax - vmin) / 254`` in °C, with
  ``vmin`` = -110 °C and ``vmax`` = +55 °C for both products: a step of
  165 / 254 ≈ 0.65 K, so a stored value is within ±0.33 K of the source value;
  values outside the range are clipped to the end bytes (counted in the index).

The same scheme (8-bit linear brightness temperature, 0 = no data, −110 to +55 °C)
is the one polarwx.com uses for its storm-centred GOES boxes.
"""

from __future__ import annotations

import gzip
from pathlib import Path

import numpy as np

FORMAT = "u8-gzip/1"
NODATA = 0
VMIN_C = -110.0
VMAX_C = 55.0
ENCODING = {
    "ir": {"vmin": VMIN_C, "vmax": VMAX_C},
    "wv": {"vmin": VMIN_C, "vmax": VMAX_C},
}
N = 512  # pixels per side (same crop as CM-05)


def step(product: str) -> float:
    e = ENCODING[product]
    return (e["vmax"] - e["vmin"]) / 254.0


def encode(values_c: np.ndarray, product: str) -> tuple[np.ndarray, dict]:
    """uint8 codes of brightness temperatures (°C, NaN = no data) and counts."""
    e = ENCODING[product]
    v = np.asarray(values_c, dtype="float64")
    ok = np.isfinite(v)
    lo = ok & (v < e["vmin"])
    hi = ok & (v > e["vmax"])
    c = np.clip(np.where(ok, v, e["vmin"]), e["vmin"], e["vmax"])
    b = 1 + np.rint((c - e["vmin"]) / (e["vmax"] - e["vmin"]) * 254.0)
    b = np.where(ok, b, NODATA).astype("uint8")
    stats = {"n_valid": int(ok.sum()), "n_clip_lo": int(lo.sum()), "n_clip_hi": int(hi.sum()),
             "vmin_obs": float(v[ok].min()) if ok.any() else None,
             "vmax_obs": float(v[ok].max()) if ok.any() else None}
    return b, stats


def decode(codes: np.ndarray, product: str) -> np.ndarray:
    """Brightness temperature (°C, float64, NaN = no data) of uint8 codes."""
    e = ENCODING[product]
    b = np.asarray(codes)
    v = e["vmin"] + (b.astype("float64") - 1.0) * (e["vmax"] - e["vmin"]) / 254.0
    return np.where(b == NODATA, np.nan, v)


def to_bytes(codes: np.ndarray) -> bytes:
    """gzip body of a crop (deterministic: level 9, mtime 0)."""
    a = np.ascontiguousarray(codes, dtype="uint8")
    return gzip.compress(a.tobytes(), compresslevel=9, mtime=0)


def from_bytes(data: bytes, n: int = N) -> np.ndarray:
    raw = gzip.decompress(data) if data[:2] == b"\x1f\x8b" else data
    if len(raw) != n * n:
        raise ValueError(f"expected {n * n} bytes, got {len(raw)}")
    return np.frombuffer(raw, dtype="uint8").reshape(n, n)


def read(path: str | Path, product: str, n: int = N) -> np.ndarray:
    return decode(from_bytes(Path(path).read_bytes(), n), product)


def box_mean(values: np.ndarray, k: int = 2) -> np.ndarray:
    """k × k mean ignoring NaN; NaN only where every sample of the block is NaN."""
    v = np.asarray(values, dtype="float64")
    n0, n1 = v.shape[0] // k, v.shape[1] // k
    blocks = v[: n0 * k, : n1 * k].reshape(n0, k, n1, k)
    ok = np.isfinite(blocks)
    cnt = ok.sum(axis=(1, 3))
    tot = np.where(ok, blocks, 0.0).sum(axis=(1, 3))
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(cnt > 0, tot / np.maximum(cnt, 1), np.nan)


def legend_encoding() -> dict:
    """Encoding block written into ``satellite_legend.json`` for ``ir`` and ``wv``."""
    return {p: {"format": FORMAT, "width": N, "height": N, "order": "row-major, row 0 north, column 0 west",
                "nodata": NODATA, "vmin": e["vmin"], "vmax": e["vmax"], "units": "°C",
                "step": round(step(p), 6),
                "value": "vmin + (byte - 1) * (vmax - vmin) / 254"}
            for p, e in ENCODING.items()}
