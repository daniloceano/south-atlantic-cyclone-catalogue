"""Satellite images centred on the catalogue cyclones (front CM-05).

Every catalogue cyclone gets, at each 00 and 12 UTC point of its track, a
30° × 30° plate carrée crop centred on its position, 512 × 512 px WebP, in up to
three products: ``ir`` (enhanced infrared), ``wv`` (water vapour) and ``tc`` (true
colour, GOES-16 at 12 UTC only). Sources: GOES-16 ABI L2 (2018–2020 cyclones) and
GridSat-B1 v02r01 (1980–2017 cyclones). See ``docs/satellite.md``.

Modules:

- :mod:`.colours`  fixed colour tables, the legend the site reads, true colour.
- :mod:`.geometry` crop grids, GOES fixed-grid projection, GridSat grid indices.
- :mod:`.render`   colouring, coastlines and grid, WebP encoding.
- :mod:`.remote`   HTTP range reads of single HDF5 chunks (no raw file on disk).

The true-colour recipe and the idea of the infrared enhancement are adapted from
`Victorrani/sat_goes <https://github.com/Victorrani/sat_goes>`_ (MIT License,
Copyright (c) 2026 Victor Ranieri); see the notice in :mod:`.colours`.
"""
