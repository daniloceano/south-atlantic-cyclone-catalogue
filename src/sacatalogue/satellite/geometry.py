"""Crop grids and the mapping from longitude/latitude to satellite pixels.

A crop is a plate carrée box of ``size`` degrees centred on the cyclone position,
sampled on ``n`` × ``n`` pixel centres (row 0 = north). Longitudes are wrapped to
[-180, 180) for sampling, so a crop across the antimeridian works; the box edges
(``west``, ``east``) are kept unwrapped (``west`` may be below -180 or ``east`` above
180) and are what the index records.

GOES-16 uses the GOES-R ABI fixed grid (scan angles x, y in radians; GOES-R Product
User Guide, section 4.2.8, "Navigating from latitude and longitude to N/S elevation
angle and E/W scanning angle"). GridSat-B1 is a regular latitude-longitude grid.
"""

from __future__ import annotations

import numpy as np

# GRS80 ellipsoid and GOES-R orbit, as in the file's goes_imager_projection attributes.
R_EQ = 6378137.0
R_POL = 6356752.31414
H_SAT = 35786023.0 + R_EQ  # distance satellite – Earth centre (m)
# Pixels seen at a view zenith angle above this are left out: at the limb the full-disk
# image is ragged (fill values mixed with data from about 88°; checked on 2019-07-10 12 UTC).
GOES_MAX_VIEW_ZENITH = 87.0


def crop_box(lon_c: float, lat_c: float, size: float = 30.0) -> dict:
    """West, east, south, north of the crop (west/east unwrapped)."""
    h = size / 2.0
    return {"west": lon_c - h, "east": lon_c + h, "south": lat_c - h, "north": lat_c + h}


def wrap_lon(lon):
    return (np.asarray(lon) + 180.0) % 360.0 - 180.0


def crop_grid(lon_c: float, lat_c: float, n: int, size: float = 30.0):
    """Pixel-centre longitudes and latitudes (n × n, row 0 = north, lon wrapped)."""
    step = size / n
    offs = -size / 2.0 + step * (np.arange(n) + 0.5)
    lon = wrap_lon(lon_c + offs)
    lat = lat_c - offs  # north at row 0
    return np.meshgrid(lon, lat)


def goes_scan_angles(lon, lat, lon0: float = -75.0):
    """GOES-R fixed-grid scan angles (x, y, radians) and visibility of lon/lat (deg)."""
    lam = np.deg2rad(np.asarray(lon, dtype="float64"))
    phi = np.deg2rad(np.asarray(lat, dtype="float64"))
    lam0 = np.deg2rad(lon0)
    e2 = (R_EQ**2 - R_POL**2) / R_EQ**2
    phi_c = np.arctan((R_POL**2 / R_EQ**2) * np.tan(phi))
    r_c = R_POL / np.sqrt(1.0 - e2 * np.cos(phi_c) ** 2)
    s_x = H_SAT - r_c * np.cos(phi_c) * np.cos(lam - lam0)
    s_y = -r_c * np.cos(phi_c) * np.sin(lam - lam0)
    s_z = r_c * np.sin(phi_c)
    visible = H_SAT * (H_SAT - s_x) >= (s_y**2 + (R_EQ**2 / R_POL**2) * s_z**2)
    x = np.arcsin(-s_y / np.sqrt(s_x**2 + s_y**2 + s_z**2))
    y = np.arctan(s_z / s_x)
    return x, y, visible


def view_zenith(lon, lat, lon0: float = -75.0):
    """View zenith angle (degrees) of a geostationary satellite at ``lon0`` (sphere)."""
    lam = np.deg2rad(np.asarray(lon, dtype="float64") - lon0)
    phi = np.deg2rad(np.asarray(lat, dtype="float64"))
    cosg = np.cos(phi) * np.cos(lam)
    d = np.sqrt(H_SAT**2 + R_EQ**2 - 2 * H_SAT * R_EQ * cosg)
    return np.rad2deg(np.arccos(np.clip((H_SAT * cosg - R_EQ) / d, -1.0, 1.0)))


def goes_pixel_index(lon, lat, grid: dict):
    """Row, column (int64) of the GOES full-disk pixel nearest to lon/lat, and validity.

    ``grid``: ``lon0``, ``x_scale``, ``x_offset``, ``y_scale``, ``y_offset`` (packing
    of the file's ``x``/``y`` variables) and ``nx``, ``ny``; optional ``max_vza``
    (default :data:`GOES_MAX_VIEW_ZENITH`).
    """
    x, y, vis = goes_scan_angles(lon, lat, grid["lon0"])
    vis = vis & (view_zenith(lon, lat, grid["lon0"]) <= grid.get("max_vza", GOES_MAX_VIEW_ZENITH))
    col = np.rint((x - grid["x_offset"]) / grid["x_scale"])
    row = np.rint((y - grid["y_offset"]) / grid["y_scale"])
    ok = vis & (col >= 0) & (col < grid["nx"]) & (row >= 0) & (row < grid["ny"])
    col = np.where(ok, col, 0).astype("int64")
    row = np.where(ok, row, 0).astype("int64")
    return row, col, ok


def regular_grid_index(lon, lat, grid: dict):
    """Row, column of the nearest point of a regular lat-lon grid, and validity.

    ``grid``: ``lat0`` (first latitude), ``dlat``, ``nlat``, ``lon0`` (first longitude,
    e.g. -180), ``dlon``, ``nlon``; longitudes wrap around the globe.
    """
    lat = np.asarray(lat, dtype="float64")
    lon = np.asarray(lon, dtype="float64")
    row = np.rint((lat - grid["lat0"]) / grid["dlat"])
    ok = (row >= 0) & (row < grid["nlat"])
    col = np.rint(((lon - grid["lon0"]) % 360.0) / grid["dlon"]) % grid["nlon"]
    return np.where(ok, row, 0).astype("int64"), col.astype("int64"), ok
